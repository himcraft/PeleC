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
enum IntData { Batch, Seed, Flags };
enum Flag {
  CrossLevel = 1,
  CNFallback = 2,
  CoarseSample = 4,
  LinearSample = 8,
  Boundary = 16
};
constexpr Real never = std::numeric_limits<Real>::infinity();

bool
due(Real event, Real time)
{
  return event <= time ||
         (std::isfinite(event) &&
          event - time <=
            32 * std::numeric_limits<Real>::epsilon() * std::abs(event));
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

struct Tracks
{
  std::unique_ptr<Container> pc;
  Schedule seed, sample;
  int ny = 1;
  amrex::Vector<Real> xs, ys;
  Real record_delay = 0;
  Real record_duration = never;
  Real max_age = never;
  bool weno = true;
  bool cn = true;
  amrex::Vector<std::string> names;
  amrex::Vector<int> species;
  std::string root = "tracers";
  int run = 0;
  std::ofstream out;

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
      header << '\n';
      header.close();
      if (!header) {
        amrex::Abort("Could not write tracer Header");
      }
    }
    pd::Bcast(&run, 1, pd::IOProcessorNumber());
    amrex::Print() << "Tracer history: " << path(run).string() << '\n';
  }

  void flush()
  {
    if (out.is_open() && !out.flush()) {
      amrex::Abort("Could not flush tracer history");
    }
  }

  bool recording(Real birth, Real time) const
  {
    const Real start = birth + record_delay;
    return due(start, time) && due(time, start + record_duration);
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
        }
      }
    }
    pc->Redistribute();
    seed.advance();
  }

  void write(
    Particle& p,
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
        action(p, entry.first.first);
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
  each_particle(pc, lev, [&](Particle& p, int grid) {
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

  bool evaluate(const Stencil& s, const amrex::Array4<const Real>& q)
  {
    rho = s.interpolate([&](int i, int j) { return q(i, j, 0, URHO); });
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
    for (int n = 0; n < NUM_SPECIES; ++n) {
      y[n] = s.interpolate(
        [&](int i, int j) { return q(i, j, 0, UFS + n) / q(i, j, 0, URHO); });
      if (y[n] < -1.e-12 || !std::isfinite(y[n])) {
        return false;
      }
      y[n] = std::max(Real(0), y[n]);
      sum += y[n];
    }
    if (
      !(sum > 0 && rho > 0 && temperature > 0 && pressure > 0) ||
      !std::isfinite(sum + rho + temperature + pressure)) {
      return false;
    }
    for (auto& value : y) {
      value /= sum;
    }
    return true;
  }
};

void
Tracks::write(
  Particle& p,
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
  if (!data.evaluate(s, q)) {
    if (!weno || !data.evaluate(Stencil(x, geom, mf, grid, false), q)) {
      amrex::Abort("Nonphysical tracer sample even with linear interpolation");
    }
    flags |= LinearSample;
  }
  std::array<double, 16 + NUM_SPECIES> row{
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
  if (!out.is_open()) {
    out.open(
      path(run) / (amrex::Concatenate("rank_", pd::MyProc(), 6) + ".bin"),
      std::ios::binary);
  }
  out.write(reinterpret_cast<const char*>(row.data()), n * sizeof(double));
  if (!out) {
    amrex::Abort("Could not write tracer history");
  }
  flags = 0;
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
  pp.query("record_delay", t.record_delay);
  pp.query("record_duration", t.record_duration);
  pp.query("max_age", t.max_age);
  pp.query("output_dir", t.root);
  pp.queryarr("species", t.names);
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
  if (due(event, time + dt) && due(time + dt, event)) {
    return;
  }
  if (gap <= dt) {
    dt = gap;
  } else if (gap < 2 * dt) {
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
      each_particle(pc, level, [&](Particle& p, int grid) {
        if (!due(new_time, p.rdata(0) + t.max_age)) {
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
  if (due(t.seed.next(), time)) {
    t.inject(time);
  }
  if (!due(t.sample.next(), time)) {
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
      each_particle(*t.pc, lev, [&](Particle& p, int grid) {
        t.write(p, time, lev, mesh.geom, now, grid);
      });
    });
  }
  t.sample.advance();
  if (t.sample.count % 128 == 0) {
    t.flush();
  }
}
#endif
