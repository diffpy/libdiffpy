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

#ifndef DIFFPY_KERNELS_PAIRDERIVATIVES_HPP
#define DIFFPY_KERNELS_PAIRDERIVATIVES_HPP

#include <cmath>
#include <numbers>
#include <optional>
#include <span>
#include <utility>
#include <vector>

#include <diffpy/srreal/Lattice.hpp>
#include <diffpy/srreal/kernels/PairGeometry.hpp>

namespace diffpy {
namespace srreal {
namespace kernels {

/// Contributions to one row of the derivative sum.
struct PDFDerivativeColumn {
  std::vector<PDFDerivativeTerm> terms;
  std::vector<std::pair<double WidthGradient::*, double>> widths;
  /// Combined change of the lattice at fixed fractional coordinates.
  std::optional<R3::Matrix> lattice;
  double slope = 0.0;
  double* row = nullptr;
  /// Nonempty CPU slices after the first, in summation order.
  std::vector<const double*> partials;

  void reduce(size_t npts) const;
  bool allPairs() const { return lattice || !widths.empty(); }
};

struct PairSumState;
void pdfDerivativeSum(PDFPairSumArgs&, std::span<PDFDerivativeColumn>,
                      PairSumState&);

void debyeDerivativeSum(DebyePairSumArgs&, std::span<PDFDerivativeColumn>,
                        PairSumState&);

/// Pair geometry before reducing the direction and the two displacements.
struct PairDetail : Pair {
  int pos1;
  R3::Vector r;
  double msd0, msd1;
};

/// Gradient with respect to the pair vector. Only the transverse part of
/// U*u changes the projection of an anisotropic tensor along the bond.
inline R3::Vector msdGradient(const PairGeometryArgs& g, const PairDetail& p,
                              const R3::Vector& u) {
  auto transverse = [&](const double* U, double msd) {
    const R3::Vector Uu(U[0] * u[0] + U[3] * u[1] + U[4] * u[2],
                        U[3] * u[0] + U[1] * u[1] + U[5] * u[2],
                        U[4] * u[0] + U[5] * u[1] + U[2] * u[2]);
    return Uu - msd * u;
  };
  R3::Vector rv;
  if (g.anisotropy[p.site0])
    rv += transverse(g.siteuij + 6LL * p.site0, p.msd0);
  if (g.anisotropy[p.site1]) rv += transverse(g.posuij + 6LL * p.pos1, p.msd1);
  return (2 / p.dist) * rv;
}

enum class LatticeParameter { A, B, C, Alpha, Beta, Gamma };

/// B^-1 dB/dp at fixed base rotation, with angles in degrees. At fixed
/// fractional coordinates the derivative of a Cartesian row r is r * M.
inline R3::Matrix latticeTangent(const Lattice& L, LatticeParameter p) {
  const double lengths[] = {L.a(), L.b(), L.c()};
  const int k = static_cast<int>(p);
  R3::Matrix dG;
  if (k < 3) {
    // Length k scales both row k and column k of the metric tensor.
    for (int i = 0; i < 3; ++i) {
      const double v = L.metrics()(k, i) / lengths[k];
      dG(k, i) += v;
      dG(i, k) += v;
    }
  } else {
    // Alpha, beta and gamma are opposite a, b and c, respectively.
    const double sines[] = {L.sinalpha(), L.sinbeta(), L.singamma()};
    const int i = (k + 1) % 3, j = (k + 2) % 3;
    dG(i, j) = dG(j, i) =
      -lengths[i] * lengths[j] * sines[k - 3] * (std::numbers::pi / 180);
  }

  // In the standard basis B^-1 dG B^-T = M + M^T and M is upper triangular.
  const auto inv = R3::inverse(L.stdbase());
  auto M = R3::prod(inv, R3::prod(dG, R3::trans(inv)));
  for (int i = 0; i < 3; ++i) {
    M(i, i) *= 0.5;
    for (int j = 0; j < i; ++j) M(i, j) = 0.0;
  }
  const auto& rot = L.baserot();
  return R3::prod(R3::trans(rot), R3::prod(M, rot));
}

}  // namespace kernels
}  // namespace srreal
}  // namespace diffpy

#endif
