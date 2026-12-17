/*****************************************************************************
 *
 * libdiffpy         Complex Modeling Initiative
 *                   (c) 2026 The Trustees of Columbia University
 *                   in the City of New York.  All rights reserved.
 *
 * See AUTHORS.rst for a list of people who contributed.
 * See LICENSE.rst for license information.
 *
 *****************************************************************************/

#ifndef DIFFPY_KERNELS_PAIRTANGENTS_HPP
#define DIFFPY_KERNELS_PAIRTANGENTS_HPP

#include <diffpy/srreal/kernels/PairGeometry.hpp>

#ifdef __CUDACC__
#define DIFFPY_HOST_DEVICE __host__ __device__
#else
#define DIFFPY_HOST_DEVICE
#endif

namespace diffpy {
namespace srreal {
namespace kernels {

struct PairVector {
  double x, y, z;

  DIFFPY_HOST_DEVICE double operator[](int i) const {
    return i == 0 ? x : i == 1 ? y : z;
  }
};

/// Pair geometry before reducing the direction and the two displacements.
struct PairDetail : Pair {
  int pos1;
  PairVector r;
  double msd0, msd1;
};

/// As in siteMSD, an isotropic tensor contributes only its xx element.
DIFFPY_HOST_DEVICE inline double tensorPartial(PairVector u, int component,
                                               bool anisotropic) {
  if (!anisotropic) return component == 0 ? 1.0 : 0.0;
  constexpr int axes[][2] = {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {0, 2}, {1, 2}};
  const auto [i, j] = axes[component];
  return (i == j ? 1 : 2) * u[i] * u[j];
}

/// Transverse part of U*u for the derivative of the projected displacement.
DIFFPY_HOST_DEVICE inline PairVector transverse(const double* U, PairVector u,
                                                double msd) {
  return {U[0] * u.x + U[3] * u.y + U[4] * u.z - msd * u.x,
          U[3] * u.x + U[1] * u.y + U[5] * u.z - msd * u.y,
          U[4] * u.x + U[5] * u.y + U[2] * u.z - msd * u.z};
}

/// Gradients with respect to the pair vector, shared by all moving columns.
struct PairGradients {
  WidthGradient w;
  PairVector dist, width;
};

/// The host can reuse a width gradient from a group of equal peaks.
DIFFPY_HOST_DEVICE inline PairGradients pairGradients(const PairGeometryArgs& g,
                                                      const PairDetail& p,
                                                      const WidthGradient& w,
                                                      bool moving,
                                                      bool tensors) {
  if (!moving && !tensors) return {w, {}, {}};
  const PairVector u{p.r.x / p.dist, p.r.y / p.dist, p.r.z / p.dist};
  if (!moving) return {w, u, {}};
  PairVector v{w.ddist * u.x, w.ddist * u.y, w.ddist * u.z};
  if (w.dmsd != 0 && (g.anisotropy[p.site0] || g.anisotropy[p.site1])) {
    PairVector a{}, b{};
    if (g.anisotropy[p.site0])
      a = transverse(g.siteuij + 6LL * p.site0, u, p.msd0);
    if (g.anisotropy[p.site1])
      b = transverse(g.posuij + 6LL * p.pos1, u, p.msd1);
    const double f = 2 / p.dist;
    v.x += w.dmsd * (f * (a.x + b.x));
    v.y += w.dmsd * (f * (a.y + b.y));
    v.z += w.dmsd * (f * (a.z + b.z));
  }
  return {w, u, v};
}

/// Changes in distance, width and amplitude for one column.
struct Tangent {
  double dd, dw, da;

  DIFFPY_HOST_DEVICE bool nonzero() const {
    return dd != 0.0 || dw != 0.0 || da != 0.0;
  }

  Tangent& operator+=(const Tangent& other) {
    dd += other.dd;
    dw += other.dw;
    da += other.da;
    return *this;
  }
};

struct DebyeOccupancies {
  const int* typeofsite;
  const double* occ;

  DIFFPY_HOST_DEVICE double occupancy(int site) const {
    return occ[typeofsite[site]];
  }
};

DIFFPY_HOST_DEVICE inline double occupancyPartial(const double* sfsite,
                                                  const PDFDerivativeTerm& c,
                                                  int other) {
  return c.sf * sfsite[other];
}

DIFFPY_HOST_DEVICE inline double occupancyPartial(const DebyeOccupancies& f,
                                                  const PDFDerivativeTerm& c,
                                                  int other) {
  if (f.occupancy(other) == 0.) return 0.;
  const double occ = f.occupancy(c.site);
  return occ == 0. ? 1. : 1. / occ;
}

template <class Factors>
#if defined(__GNUC__) && !defined(__CUDACC__)
[[gnu::always_inline]]
#endif
DIFFPY_HOST_DEVICE inline void addSiteTangents(
  Tangent& t, const PairGeometryArgs& g, const PairDetail& p,
  const PairGradients& grad, const Factors& factors,
  const PDFDerivativeTerm* terms, DerivativeOffset first,
  DerivativeOffset last) {
  // An image of the same site contributes at both ends.
  using Term = PDFDerivativeTerm;
  const int ends = 1 + (p.site0 == p.site1);
  for (DerivativeOffset k = first; k < last; ++k) {
    const auto& c = terms[k];
    switch (c.kind) {
      case Term::Occupancy: {
        const int other = p.site0 == c.site ? p.site1 : p.site0;
        t.da += ends * c.rate * occupancyPartial(factors, c, other);
        break;
      }
      case Term::Uiso:
        t.dw += grad.w.dmsd * ends * c.rate;
        break;
      case Term::Uij:
        t.dw += grad.w.dmsd * ends * c.rate *
                tensorPartial(grad.dist, c.component, g.anisotropy[c.site]);
        break;
      case Term::Position: {
        const int sign = (p.site1 == c.site) - (p.site0 == c.site);
        t.dd += sign * c.rate * grad.dist[c.component];
        t.dw += sign * c.rate * grad.width[c.component];
        break;
      }
    }
  }
}

/// At fixed fractional coordinates the change in the pair vector is r * M.
DIFFPY_HOST_DEVICE inline Tangent latticeTangent(const PairDetail& p,
                                                 const PairGradients& grad,
                                                 const double* m) {
  const auto r = p.r;
  const PairVector dr{r.x * m[0] + r.y * m[3] + r.z * m[6],
                      r.x * m[1] + r.y * m[4] + r.z * m[7],
                      r.x * m[2] + r.y * m[5] + r.z * m[8]};
  auto dot = [&](PairVector v) { return v.x * dr.x + v.y * dr.y + v.z * dr.z; };
  return {dot(grad.dist), dot(grad.width), 0.0};
}

struct WidthTerm {
  double WidthGradient::* partial;
  double rate;

  bool operator==(const WidthTerm& t) const {
    return partial == t.partial && rate == t.rate;
  }
};

/// Apply the rates in the order supplied by the column.
DIFFPY_HOST_DEVICE inline double widthTangent(const WidthGradient& w,
                                              const WidthTerm* terms,
                                              DerivativeOffset count,
                                              double dw = 0.0) {
  for (DerivativeOffset i = 0; i < count; ++i)
    dw += terms[i].rate * (w.*terms[i].partial);
  return dw;
}

}  // namespace kernels
}  // namespace srreal
}  // namespace diffpy

#undef DIFFPY_HOST_DEVICE
#endif
