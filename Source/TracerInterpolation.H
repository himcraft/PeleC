#ifndef PELEC_TRACER_INTERPOLATION_H
#define PELEC_TRACER_INTERPOLATION_H

#include "IndexDefines.H"
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

namespace pelec::tracer {

using amrex::Real;
using Point = std::array<Real, 2>;

inline Real
square(Real x)
{
  return x * x;
}

// Point-value interpolation on equally spaced cell centres. xi is the
// displacement from the middle sample in units of the mesh spacing.
inline Real
weno5(const Real* f, Real xi)
{
  const Real l = 0.5 * (xi + 1) * xi * f[0] - (xi + 2) * xi * f[1] +
                 0.5 * (xi + 2) * (xi + 1) * f[2];
  const Real c = 0.5 * xi * (xi - 1) * f[1] - (xi + 1) * (xi - 1) * f[2] +
                 0.5 * (xi + 1) * xi * f[3];
  const Real r = 0.5 * (xi - 1) * (xi - 2) * f[2] - xi * (xi - 2) * f[3] +
                 0.5 * xi * (xi - 1) * f[4];
  const Real bl = (13.0 / 12) * square(f[0] - 2 * f[1] + f[2]) +
                  0.25 * square(f[0] - 4 * f[1] + 3 * f[2]);
  const Real bc =
    (13.0 / 12) * square(f[1] - 2 * f[2] + f[3]) + 0.25 * square(f[1] - f[3]);
  const Real br = (13.0 / 12) * square(f[2] - 2 * f[3] + f[4]) +
                  0.25 * square(3 * f[2] - 4 * f[3] + f[4]);
  const Real al = (xi - 1) * (xi - 2) / square(bl + 1.e-6);
  const Real ac = -2 * (xi + 2) * (xi - 2) / square(bc + 1.e-6);
  const Real ar = (xi + 2) * (xi + 1) / square(br + 1.e-6);
  return (al * l + ac * c + ar * r) / (al + ac + ar);
}

struct Stencil
{
  amrex::IntVect lo;
  Point offset;
  int width;
  bool coarse;
  bool boundary;

  Stencil(
    const Point& pos,
    const amrex::Geometry& geom,
    const amrex::MultiFab& mf,
    int grid,
    bool weno)
    : width(weno ? 5 : 2)
  {
    for (int d = 0; d < 2; ++d) {
      const Real x = (pos[d] - geom.ProbLo(d)) * geom.InvCellSize(d) +
                     geom.Domain().smallEnd(d) - 0.5;
      if (
        !std::isfinite(x) || x < mf[grid].box().smallEnd(d) - 1 ||
        x > mf[grid].box().bigEnd(d) + 1) {
        amrex::Abort("Invalid tracer position or excessive displacement");
      }
      const int i = static_cast<int>(std::floor(x + (weno ? 0.5 : 0.0)));
      offset[d] = x - i;
      lo[d] = i - (weno ? 2 : 0);
    }
    const amrex::Box box(lo, lo + (width - 1));
    if (!mf[grid].box().contains(box)) {
      amrex::Abort("Tracer left the filled stencil. Reduce the flow CFL.");
    }
    boundary = !geom.Domain().contains(box);
    const auto& grids = mf.boxArray();
    coarse =
      !grids[grid].contains(box) && !grids.contains(box & geom.Domain(), true);
  }

  template <class F>
  Real interpolate(F value) const
  {
    Real col[5];
    for (int j = 0; j < width; ++j) {
      Real row[5];
      for (int i = 0; i < width; ++i) {
        row[i] = value(i + lo[0], j + lo[1]);
      }
      col[j] = width == 5 ? weno5(row, offset[0])
                          : row[0] + offset[0] * (row[1] - row[0]);
    }
    return width == 5 ? weno5(col, offset[1])
                      : col[0] + offset[1] * (col[1] - col[0]);
  }

  Point velocity(const amrex::Array4<const Real>& q) const
  {
    Point u;
    for (int d = 0; d < 2; ++d) {
      u[d] = interpolate(
        [&](int i, int j) { return q(i, j, 0, UMX + d) / q(i, j, 0, URHO); });
    }
    return u;
  }
};

} // namespace pelec::tracer
#endif
