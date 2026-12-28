#include "PeleC.H"

#ifdef PELE_USE_TRACERS

#include <AMReX_Amr.H>
#include <AMReX_AmrParticles.H>
#include <AMReX_ParmParse.H>
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <vector>

#include "TracerInterpolation.H"

namespace {
namespace fs = std::filesystem;
namespace pd = amrex::ParallelDescriptor;
using amrex::Real;
using pelec::tracer::Point;
using pelec::tracer::Stencil;
using Container = amrex::AmrParticleContainer<1, 3>;
using Particle = Container::ParticleType;
using Tile = Container::ParticleTileType;
enum WindowData { Trigger, Combustion, PreviousRow };
enum IntData { Batch, Seed, Flags };
enum Flag {
  CrossLevel = 1,
  CNFallback = 2,
  CoarseSample = 4,
  LinearSample = 8,
  Boundary = 16,
  ClippedY = 32
};
constexpr Real never = std::numeric_limits<Real>::infinity();
constexpr Real default_negative_y_tol = 1.e-12;

bool
due(Real event, Real time, Real interval = 0)
{
  if (event <= time) {
    return true;
  }
  if (!std::isfinite(event)) {
    return false;
  }
  // Solver time is accumulated by addition, while events are indexed by
  // multiplication. Allow drift of a tiny fraction of one sampling interval
  // when comparing the two clocks. Keep schedule-only comparisons strict.
  constexpr Real eps = std::numeric_limits<Real>::epsilon();
  const Real scale = std::abs(event);
  const Real tolerance = std::max(
    32 * eps * scale, std::sqrt(eps) * std::min(interval, scale));
  return event - time <= tolerance;
}

struct Schedule
{
  Real start = 0;
  Real interval = 0;
  Real stop = never;
  int count = 0;

  Real next() const
  {
    if (interval == 0 && count != 0) {
      return never;
    }
    const Real t = start + count * interval;
    return due(t, stop) ? t : never;
  }

  void skip_before(Real time)
  {
    if (time <= start) {
      return;
    }
    if (interval == 0) {
      count = 1;
      return;
    }
    const Real index = std::floor((time - start) / interval);
    if (index >= std::numeric_limits<int>::max()) {
      amrex::Abort("Tracer interval too small for start time");
    }
    count = static_cast<int>(index);
    if (!due(time, next())) {
      ++count;
    }
  }

  void advance()
  {
    if (count == std::numeric_limits<int>::max()) {
      amrex::Abort("Tracer schedule exceeded 2^31-1 events");
    }
    ++count;
  }
};

// Runtime particle attributes migrate and restart with the owning particle.
// Allocate them only for pressure-triggered runs.
struct Window
{
  Real p0 = 0;
  Real pressure_rtol = 0.01;
  Real shock_window = 10.e-6;
  Real T_comb = 1700;
  Real comb_window = 5.e-6;
  int pretrigger = 1;

  bool enabled() const { return p0 > 0; }

  Real end(Real trigger, Real hot) const
  {
    if (trigger < 0) {
      return never;
    }
    return std::min(
      trigger + shock_window, hot < 0 ? never : hot + comb_window);
  }
};

// Keep normal and backfilled records separately ordered for streaming reads.
struct History
{
  std::vector<double> pending;
  std::ofstream out;
  fs::path filename;

  void flush()
  {
    if (pending.empty()) {
      return;
    }
    if (!out.is_open()) {
      out.open(filename, std::ios::binary);
    }
    out.write(
      reinterpret_cast<const char*>(pending.data()),
      static_cast<std::streamsize>(pending.size() * sizeof(double)));
    if (!out.flush()) {
      amrex::Abort("Could not write tracer history: " + filename.string());
    }
    pending.clear();
  }

  void append(const double* row, int n)
  {
    pending.insert(pending.end(), row, row + n);
    if (pending.size() * sizeof(double) >= 32 * 1024 * 1024) {
      flush();
    }
  }
};

struct Tracks
{
  std::unique_ptr<Container> pc;
  Schedule seed, sample, output;
  Window window;
  int ny = 1;
  amrex::Vector<Real> xs, ys;
  Real record_delay = 0;
  Real record_duration = never;
  Real max_age = never;
  bool weno = true;
  bool cn = true;
  bool close_eos = true;
  Real negative_y_tol = default_negative_y_tol;
  amrex::Vector<std::string> names;
  amrex::Vector<int> species;
  std::string root = "tracers";
  int run = 0;
  History regular, prior;

  std::string settings() const
  {
    std::ostringstream s;
    s << std::setprecision(std::numeric_limits<Real>::max_digits10)
      << "PeleC-Tracers-1 " << seed.start << ' ' << seed.interval << ' '
      << seed.stop << ' ' << sample.start << ' ' << sample.interval << ' '
      << sample.stop << ' ' << record_delay << ' ' << record_duration << ' '
      << max_age << ' ' << weno << ' ' << cn << " x";
    for (Real x : xs) {
      s << ' ' << x;
    }
    s << " y";
    for (Real y : ys) {
      s << ' ' << y;
    }
    for (const auto& name : names) {
      s << ' ' << name;
    }
    // Keep pre-existing checkpoints usable in explicit independent mode.
    if (close_eos) {
      s << " thermo=pTY";
    }
    // Older histories implicitly used the default. Preserve their restart key.
    if (negative_y_tol != default_negative_y_tol) {
      s << " negative_y_tol=" << negative_y_tol;
    }
    if (window.enabled()) {
      s << " window " << window.p0 << ' ' << window.pressure_rtol << ' '
        << window.shock_window << ' ' << window.T_comb << ' '
        << window.comb_window << ' ' << window.pretrigger;
    }
    return s.str();
  }

  fs::path path(int number) const
  {
    return fs::path(root) / amrex::Concatenate("run_", number, 6);
  }

  void open_run(int previous)
  {
    if (pd::IOProcessor()) {
      fs::create_directories(root);
      if (previous >= 0) {
        std::ifstream header(path(previous) / "Header");
        std::string config;
        if (!std::getline(header, config) || config != settings()) {
          amrex::Abort("Missing or incompatible parent tracer history. "
                       "Restart with the original tracer.output_dir.");
        }
      }
      while (!fs::create_directory(path(run))) {
        ++run;
      }
      std::ofstream header(path(run) / "Header");
      header
        << settings() << '\n'
        << previous << ' ' << sample.count << '\n'
        << "sample time cpu id batch seed birth level flags x y u v rho T p";
      for (const auto& name : names) {
        header << " Y(" << name << ')';
      }
      if (window.enabled()) {
        header << " t_trigger t_combustion window_end";
      }
      header << '\n';
      header.close();
      if (!header) {
        amrex::Abort("Could not write tracer Header");
      }
    }
    pd::Bcast(&run, 1, pd::IOProcessorNumber());
    regular.filename =
      path(run) / (amrex::Concatenate("rank_", pd::MyProc(), 6) + ".bin");
    prior.filename =
      path(run) / (amrex::Concatenate("prior_", pd::MyProc(), 6) + ".bin");
    amrex::Print() << "Tracer history: " << path(run).string() << '\n';
  }

  void flush()
  {
    regular.flush();
    prior.flush();
  }

  bool recording(Real birth, Real time) const
  {
    const Real start = birth + record_delay;
    return due(start, time, sample.interval) &&
           due(time, start + record_duration, sample.interval);
  }

  void inject(Real time)
  {
    // Give every (batch, seed) a deterministic identity across MPI layouts.
    if (pd::IOProcessor()) {
      auto& tile = pc->DefineAndReturnParticleTile(0, 0, 0);
      int index = 0;
      for (Real x : xs) {
        for (Real y : ys) {
          Particle p{};
          p.id() = Particle::NextID();
          p.cpu() = pd::MyProc();
          p.pos(0) = x;
          p.pos(1) = y;
          p.rdata(0) = time;
          p.idata(Batch) = seed.count;
          p.idata(Seed) = index++;
          p.idata(Flags) = 0;
          tile.push_back(p);
          for (int c = 0; c < pc->NumRuntimeRealComps(); ++c) {
            tile.push_back_real(c, -1);
          }
        }
      }
    }
    pc->Redistribute();
    seed.advance();
  }

  void write(
    Particle& p,
    Tile& tile,
    int index,
    Real time,
    int lev,
    const amrex::Geometry& geom,
    const amrex::MultiFab& mf,
    int grid);
};

std::unique_ptr<Tracks> tracks;

template <typename F>
void
each_particle(Container& pc, int lev, F action)
{
  for (auto& entry : pc.GetParticles(lev)) {
    auto& tile = entry.second;
    auto& particles = tile.GetArrayOfStructs();
    for (int i = 0; i < tile.numParticles(); ++i) {
      Particle& p = particles[i];
      if (p.id().is_valid()) {
        action(p, entry.first.first, tile, i);
      }
    }
  }
}

// Skip the level-wide state fill when all active stencils are interior.
// Make the decision collectively: ranks without particles may own neighbours.
enum FieldAccess { Empty, Interior, FillGhosts };

int
field_access(
  int lev, const amrex::BoxArray& boxes, int margin, Real time = never)
{
  auto& pc = *tracks->pc;
  int access = Empty;
  each_particle(pc, lev, [&](Particle& p, int grid, Tile&, int) {
    if (
      access == FillGhosts ||
      (time != never && !tracks->recording(p.rdata(0), time))) {
      return;
    }
    access = amrex::grow(boxes[grid], -margin).contains(pc.Index(p, lev))
               ? Interior
               : FillGhosts;
  });
  pd::ReduceIntMax(access);
  return access;
}

template <class F>
void
with_state(PeleC& mesh, int access, int ng, Real time, bool old, F action)
{
  if (access == Interior) {
    action(old ? mesh.get_old_data(State_Type) : mesh.get_new_data(State_Type));
  } else {
    amrex::FillPatchIterator fill(
      mesh, mesh.get_new_data(State_Type), ng, time, State_Type, 0, NVAR);
    action(fill.get_mf());
  }
}

Point
shift(const Point& x, Real dt, const Point& u, const Point& v)
{
  return {x[0] + 0.5 * dt * (u[0] + v[0]), x[1] + 0.5 * dt * (u[1] + v[1])};
}

Point
velocity(
  const Point& x,
  const amrex::Geometry& geom,
  const amrex::MultiFab& mf,
  int grid,
  int& flags)
{
  const Stencil s(x, geom, mf, grid, tracks->weno);
  if (s.coarse) {
    flags |= CrossLevel;
  }
  if (s.boundary) {
    flags |= Boundary;
  }
  return s.velocity(mf.const_array(grid));
}

struct Predictor
{
  Particle* p;
  int grid;
  Point x, trial, old_u;

  void finish(const amrex::Geometry& geom, const amrex::MultiFab& mf, Real dt)
  {
    int& flags = p->idata(Flags);
    auto next = [&](const Point& pos) {
      return shift(x, dt, old_u, velocity(pos, geom, mf, grid, flags));
    };
    const Point corrected = next(trial);
    Point end = corrected;
    if (tracks->cn) {
      for (int it = 0; it < 10; ++it) {
        const Real error = std::max(
          std::abs(end[0] - trial[0]) * geom.InvCellSize(0),
          std::abs(end[1] - trial[1]) * geom.InvCellSize(1));
        if (error < 1.e-10) {
          break;
        }
        if (it == 9) {
          flags |= CNFallback;
          end = corrected;
          break;
        }
        trial = end;
        end = next(trial);
      }
    }

    for (int d = 0; d < 2; ++d) {
      if (
        !std::isfinite(end[d]) ||
        std::abs(end[d] - x[d]) * geom.InvCellSize(d) > 1.000001) {
        amrex::Abort(
          "Tracer displacement exceeds one cell. Reduce the flow CFL.");
      }
      if (
        !geom.isPeriodic(d) &&
        (end[d] < geom.ProbLo(d) || end[d] >= geom.ProbHi(d))) {
        p->id().make_invalid();
        return;
      }
      p->pos(d) = end[d];
    }
  }
};

// Interpolate the same primitive variables used in plotfiles, evaluating
// pressure with the simulation EOS on each cell of the particle stencil.
struct Sample
{
  Real rho, temperature, pressure;
  std::array<Real, NUM_SPECIES> y;
  bool clipped;
  bool evaluated_rho;

  static bool invalid_y(Real value, Real tol)
  {
    return !std::isfinite(value) || value < -tol;
  }

  bool
  evaluate(
    const Stencil& s, const amrex::Array4<const Real>& q, bool close_eos,
    Real negative_y_tol)
  {
    // Each interpolation attempt owns its flags. Discard rejected WENO values.
    clipped = false;
    temperature =
      s.interpolate([&](int i, int j) { return q(i, j, 0, UTEMP); });
    auto eos = pele::physics::PhysicsType::eos();
    pressure = s.interpolate([&](int i, int j) {
      Real mass[NUM_SPECIES], pres;
      const Real den = q(i, j, 0, URHO);
      for (int n = 0; n < NUM_SPECIES; ++n) {
        mass[n] = q(i, j, 0, UFS + n) / den;
      }
      eos.RTY2P(den, q(i, j, 0, UTEMP), mass, pres);
      return pres;
    });
    Real sum = 0;
    bool valid = true;
    for (int n = 0; n < NUM_SPECIES; ++n) {
      y[n] = s.interpolate(
        [&](int i, int j) { return q(i, j, 0, UFS + n) / q(i, j, 0, URHO); });
      if (invalid_y(y[n], negative_y_tol)) {
        // Keep all offending values unmodified for a possible abort message.
        valid = false;
        continue;
      }
      if (y[n] < 0) {
        clipped = true;
        y[n] = 0;
      }
      sum += y[n];
    }
    evaluated_rho = valid && sum > 0 && temperature > 0 && pressure > 0 &&
                    std::isfinite(sum + temperature + pressure);
    if (!evaluated_rho) {
      return false;
    }
    for (auto& value : y) {
      value /= sum;
    }
    // Preserve the pressure and temperature histories used for triggering.
    // Always use the full composition, even when writing selected species.
    if (close_eos) {
      eos.PYT2R(pressure, y.data(), temperature, rho);
    } else {
      rho = s.interpolate([&](int i, int j) { return q(i, j, 0, URHO); });
    }
    return std::isfinite(rho) && rho > 0;
  }
};

void
Tracks::write(
  Particle& p,
  Tile& tile,
  int index,
  Real time,
  int lev,
  const amrex::Geometry& geom,
  const amrex::MultiFab& mf,
  int grid)
{
  if (!recording(p.rdata(0), time)) {
    return;
  }
  const Point x{p.pos(0), p.pos(1)};
  const Stencil s(x, geom, mf, grid, weno);
  int& flags = p.idata(Flags);
  if (s.coarse) {
    flags |= CoarseSample;
  }
  if (s.boundary) {
    flags |= Boundary;
  }
  const auto q = mf.const_array(grid);
  const Point u = s.velocity(q);
  Sample data;
  if (!data.evaluate(s, q, close_eos, negative_y_tol)) {
    if (
      !weno ||
      !data.evaluate(
        Stencil(x, geom, mf, grid, false), q, close_eos, negative_y_tol)) {
      std::ostringstream msg;
      msg << std::setprecision(std::numeric_limits<Real>::max_digits10)
          << "Nonphysical tracer sample even with linear interpolation"
          << " time=" << time << " sample=" << sample.count
          << " batch=" << p.idata(Batch) << " seed=" << p.idata(Seed)
          << " level=" << lev << " grid=" << grid
          << " x=" << x[0] << " y=" << x[1]
          << " tracer.negative_y_tol=" << negative_y_tol;
      // The output species list may omit the species that failed.
      amrex::Vector<std::string> all_names;
      pele::physics::eos::speciesNames<pele::physics::PhysicsType::eos_type>(
        all_names);
      for (int k = 0; k < NUM_SPECIES; ++k) {
        if (Sample::invalid_y(data.y[k], negative_y_tol)) {
          msg << " Y(" << all_names[k] << ")=" << data.y[k];
        }
      }
      msg << " T=" << data.temperature << " p=" << data.pressure;
      if (data.evaluated_rho) {
        msg << " rho=" << data.rho;
      }
      amrex::Abort(msg.str());
    }
    flags |= LinearSample;
  }
  if (data.clipped) {
    flags |= ClippedY;
  }
  std::array<double, 19 + NUM_SPECIES> row{
    double(sample.count),
    time,
    double(p.cpu()),
    double(p.id()),
    double(p.idata(Batch)),
    double(p.idata(Seed)),
    p.rdata(0),
    double(lev),
    double(flags),
    x[0],
    x[1],
    u[0],
    u[1],
    data.rho,
    data.temperature,
    data.pressure};
  int n = 16;
  for (int k : species) {
    row[n++] = data.y[k];
  }
  flags = 0;
  if (window.enabled()) {
    auto& attrs = tile.GetStructOfArrays();
    auto& trigger = attrs.GetRealData(Trigger)[index];
    auto& hot = attrs.GetRealData(Combustion)[index];
    if (trigger < 0) {
      if (data.pressure <= window.p0 * (1 + window.pressure_rtol)) {
        if (window.pretrigger) {
          for (int k = 0; k < n; ++k) {
            attrs.GetRealData(PreviousRow + k)[index] = row[k];
          }
        }
        return;
      }
      trigger = time;
      // A snapshot saved before the pressure trigger never sets either clock.
      // Its eventual write may happen on a different rank or after restart.
      if (window.pretrigger && attrs.GetRealData(PreviousRow)[index] >= 0) {
        auto backfill = row;
        for (int k = 0; k < n; ++k) {
          backfill[k] = attrs.GetRealData(PreviousRow + k)[index];
        }
        std::fill_n(backfill.data() + n, 3, -1.);
        prior.append(backfill.data(), n + 3);
      }
    }
    if (hot < 0 && window.T_comb > 0 && data.temperature >= window.T_comb) {
      hot = time;
    }
    const Real end = window.end(trigger, hot);
    row[n++] = trigger;
    row[n++] = hot;
    row[n++] = end;
    if (due(end, time, sample.interval)) {
      p.id().make_invalid();
    }
  }
  regular.append(row.data(), n);
}
} // namespace

void
PeleC::tracer_setup()
{
  amrex::ParmParse pp("tracer");
  bool enabled = false;
  pp.query("enabled", enabled);
  if (!enabled) {
    return;
  }
  if (eb_in_domain) {
    amrex::Abort("Tracers require eb2.geom_type=all_regular");
  }

  tracks = std::make_unique<Tracks>();
  auto& t = *tracks;
  pp.getarr("seed_x", t.xs);
  pp.queryarr("seed_y", t.ys);
  pp.query("ny", t.ny);
  pp.query("seed_start", t.seed.start);
  pp.query("seed_stop", t.seed.stop);
  pp.query("seed_interval", t.seed.interval);
  pp.query("sample_start", t.sample.start);
  pp.query("sample_stop", t.sample.stop);
  pp.get("sample_interval", t.sample.interval);
  t.output.interval = 128 * t.sample.interval;
  pp.query("output_interval", t.output.interval);
  t.output.start = t.sample.start + t.output.interval;
  if (
    !std::isfinite(t.output.interval) ||
    t.output.interval < t.sample.interval) {
    amrex::Abort(
      "tracer.output_interval must be finite and >= sample_interval");
  }
  pp.query("record_delay", t.record_delay);
  pp.query("record_duration", t.record_duration);
  pp.query("max_age", t.max_age);
  pp.query("output_dir", t.root);
  pp.queryarr("species", t.names);
  pp.query("negative_y_tol", t.negative_y_tol);
  if (!std::isfinite(t.negative_y_tol) || t.negative_y_tol < 0) {
    amrex::Abort("tracer.negative_y_tol must be finite and nonnegative");
  }
  std::string thermo = "pTY";
  pp.query("thermo", thermo);
  t.close_eos = thermo == "pTY";
  if (!t.close_eos && thermo != "independent") {
    amrex::Abort("Use tracer.thermo=pTY|independent");
  }
  auto& w = t.window;
  if (pp.query("p0", w.p0)) {
    pp.query("pressure_rtol", w.pressure_rtol);
    pp.query("shock_window", w.shock_window);
    pp.query("T_comb", w.T_comb);
    pp.query("comb_window", w.comb_window);
    pp.query("pretrigger", w.pretrigger);
    if (!(w.p0 > 0 && w.pressure_rtol >= 0 && w.shock_window >= 0 &&
          w.T_comb >= 0 && w.comb_window >= 0 &&
          std::isfinite(
            w.p0 * (1 + w.pressure_rtol) + w.shock_window + w.T_comb +
            w.comb_window) &&
          (w.pretrigger == 0 || w.pretrigger == 1))) {
      amrex::Abort(
        "Invalid pressure or temperature window. Use pretrigger=0 or 1.");
    }
    if (t.record_delay != 0 || std::isfinite(t.record_duration)) {
      amrex::Abort(
        "Do not combine tracer.p0 with birth-relative recording windows");
    }
  } else if (
    pp.contains("pressure_rtol") || pp.contains("shock_window") ||
    pp.contains("T_comb") || pp.contains("comb_window") ||
    pp.contains("pretrigger")) {
    amrex::Abort(
      "The pressure-triggered tracer window requires tracer.p0 in CGS");
  }
  std::string interpolation = "weno5", integrator = "cn";
  pp.query("interpolation", interpolation);
  pp.query("integrator", integrator);
  t.weno = interpolation == "weno5";
  t.cn = integrator == "cn";
  if (
    (!t.weno && interpolation != "cic") ||
    (!t.cn && integrator != "midpoint")) {
    amrex::Abort(
      "Use tracer.interpolation=weno5|cic and tracer.integrator=cn|midpoint");
  }
  if (
    t.xs.empty() || t.ny < 1 || (!t.ys.empty() && pp.contains("ny")) ||
    !(std::isfinite(t.sample.interval) && std::isfinite(t.seed.interval) &&
      t.sample.interval > 0 && t.seed.interval >= 0 && t.sample.start >= 0 &&
      t.seed.start >= 0 && t.seed.stop >= t.seed.start &&
      t.sample.stop >= t.sample.start && t.record_delay >= 0 &&
      t.record_duration >= 0 && t.max_age >= t.record_delay)) {
    amrex::Abort(
      "Invalid tracer seed, window or interval. Specify seed_y or ny.");
  }
}

void
PeleC::tracer_cleanup()
{
  if (tracks) {
    tracks->flush();
    tracks.reset();
  }
}

void
PeleC::tracer_init(bool restart)
{
  if (!tracks) {
    return;
  }
  auto& t = *tracks;
  if (!geom.IsCartesian()) {
    amrex::Abort("Tracers require Cartesian geometry");
  }
  if (t.ys.empty()) {
    for (int j = 0; j < t.ny; ++j) {
      t.ys.push_back(geom.ProbLo(1) + (j + 0.5) * geom.ProbLength(1) / t.ny);
    }
  }
  if (t.xs.size() > std::numeric_limits<int>::max() / t.ys.size()) {
    amrex::Abort("Too many tracer seeds in one batch");
  }
  for (int d = 0; d < 2; ++d) {
    for (Real x : (d == 0 ? t.xs : t.ys)) {
      if (!(x >= geom.ProbLo(d) && x < geom.ProbHi(d))) {
        amrex::Abort("Tracer seeds must be in [prob_lo, prob_hi)");
      }
    }
  }
  if (t.names.empty()) {
    t.names = spec_names;
  }
  for (const auto& name : t.names) {
    const auto it = std::find(spec_names.begin(), spec_names.end(), name);
    if (it == spec_names.end()) {
      amrex::Abort("Unknown tracer species: " + name);
    }
    const int index = static_cast<int>(it - spec_names.begin());
    if (
      std::find(t.species.begin(), t.species.end(), index) != t.species.end()) {
      amrex::Abort("Duplicate tracer species: " + name);
    }
    t.species.push_back(index);
  }
  t.pc = std::make_unique<Container>(parent);
  if (t.window.enabled()) {
    const int n = PreviousRow + t.window.pretrigger *
                                  (16 + static_cast<int>(t.species.size()));
    for (int c = 0; c < n; ++c) {
      t.pc->AddRealComp();
    }
  }
  int previous = -1;
  if (restart) {
    const auto& dir = parent->theRestartFile();
    std::ifstream in(fs::path(dir) / "TracerState");
    std::string config;
    if (
      !std::getline(in, config) || config != t.settings() ||
      !(in >> previous >> t.seed.count >> t.sample.count)) {
      amrex::Abort("Missing TracerState or changed tracer settings on restart");
    }
    t.pc->Restart(dir, "Tracers");
  } else {
    const Real now = state[State_Type].curTime();
    t.seed.skip_before(now);
    t.sample.skip_before(std::max(now, t.seed.start + t.record_delay));
  }
  t.open_run(previous);
  t.output.skip_before(state[State_Type].curTime());
  if (!restart) {
    tracer_sync(state[State_Type].curTime());
  }
}

void
PeleC::tracer_checkpoint(const std::string& dir) const
{
  if (!tracks) {
    return;
  }
  auto& t = *tracks;
  t.flush();
  t.pc->Checkpoint(dir, "Tracers");
  if (pd::IOProcessor()) {
    std::ofstream out(fs::path(dir) / "TracerState");
    out << t.settings() << '\n'
        << t.run << ' ' << t.seed.count << ' ' << t.sample.count << '\n';
    out.close();
    if (!out) {
      amrex::Abort("Could not write TracerState");
    }
  }
}

void
PeleC::tracer_limit_dt(Real time, Real& dt)
{
  if (!tracks || !tracks->pc) {
    return;
  }
  // Land on the physical event time, without leaving a tiny remainder that
  // would throttle subsequent steps via PeleC's change_max.
  const Real event = std::min(tracks->seed.next(), tracks->sample.next());
  const Real gap = event - time;
  if (gap <= 0) {
    amrex::Abort("Tracer schedule did not advance");
  }
  // Do not perturb a step already aligned to within roundoff.
  const Real interval = tracks->sample.interval;
  if (due(event, time + dt, interval) && due(time + dt, event, interval)) {
    return;
  }
  if (gap <= dt) {
    dt = gap;
  } else if (gap < 2 * dt && !due(time + 2 * dt, event, interval)) {
    dt = 0.5 * gap;
  }
}

void
PeleC::tracer_advance(int iteration)
{
  if (!tracks) {
    return;
  }
  BL_PROFILE("PeleC::tracer_advance()");
  auto& t = *tracks;
  auto& pc = *t.pc;
  const int ncycle = parent->nCycle(level);
  tracer_pending_grow = (level > 0 && iteration < ncycle) ? iteration : 0;
  if (t.seed.count == 0) {
    return;
  }
  const int stencil_radius = t.weno ? 2 : 1;
  const int access = field_access(level, grids, stencil_radius + 1);
  if (access != Empty) {
    const Real old_time = state[State_Type].prevTime();
    const Real new_time = state[State_Type].curTime();
    const Real dt = new_time - old_time;
    // A particle may already be (iteration - 1) cells outside its valid
    // grids. Allow one more cell for the trial position, plus the stencil.
    const int ng = stencil_radius + iteration;
    std::vector<Predictor> predictors;
    with_state(*this, access, ng, old_time, true, [&](const auto& old) {
      each_particle(
        pc, level, [&](Particle& p, int grid, Tile& tile, int index) {
          Real end = p.rdata(0) + t.max_age;
          if (t.window.enabled()) {
            const auto& attrs = tile.GetStructOfArrays();
            end = std::min(
              end, t.window.end(
                     attrs.GetRealData(Trigger)[index],
                     attrs.GetRealData(Combustion)[index]));
          }
          if (!due(new_time, end, t.sample.interval)) {
            p.id().make_invalid();
            return;
          }
          int& flags = p.idata(Flags);
          const Point x{p.pos(0), p.pos(1)};
          Point u = velocity(x, geom, old, grid, flags);
          const Point trial = shift(x, t.cn ? dt : 0.5 * dt, u, u);
          if (!t.cn) {
            u = velocity(trial, geom, old, grid, flags);
          }
          predictors.push_back({&p, grid, x, trial, u});
        });
    });
    // Do not redistribute or mutate tiles between the two time levels.
    with_state(*this, access, ng, new_time, false, [&](const auto& now) {
      for (auto& pred : predictors) {
        pred.finish(geom, now, dt);
      }
    });
  }
  // As in AMReX Advection_AmrLevel, only redistribute levels that are at
  // the same time. On the last fine step the parent takes care of it.
  if (level == 0 || iteration < ncycle) {
    pc.Redistribute(level, -1, tracer_pending_grow);
  }
}

void
PeleC::tracer_regrid(int lbase)
{
  if (tracks && tracks->pc && level == lbase) {
    // lbase can still be partway through a parent step during a finer regrid.
    tracks->pc->Redistribute(lbase, -1, tracer_pending_grow);
  }
}

void
PeleC::tracer_sync(Real time)
{
  if (!tracks) {
    return;
  }
  BL_PROFILE("PeleC::tracer_sync()");
  auto& t = *tracks;
  if (due(t.seed.next(), time, t.sample.interval)) {
    t.inject(time);
  }
  if (!due(t.sample.next(), time, t.sample.interval)) {
    return;
  }
  for (int lev = 0; lev <= parent->finestLevel(); ++lev) {
    PeleC& mesh = getLevel(lev);
    const int stencil_radius = t.weno ? 2 : 1;
    const int access = field_access(lev, mesh.grids, stencil_radius, time);
    if (access == Empty) {
      continue;
    }
    with_state(mesh, access, stencil_radius, time, false, [&](const auto& now) {
      each_particle(
        *t.pc, lev, [&](Particle& p, int grid, Tile& tile, int index) {
          t.write(p, tile, index, time, lev, mesh.geom, now, grid);
        });
    });
  }
  t.sample.advance();
  // Writes never add a time-step constraint or decimate the sampled history.
  if (t.sample.next() == never) {
    t.flush();
  } else if (due(t.output.next(), time, t.sample.interval)) {
    t.flush();
    t.output.skip_before(time);
    if (due(t.output.next(), time, t.sample.interval)) {
      t.output.advance();
    }
  }
}
#endif
