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

#include <algorithm>
#include <numbers>

#include <diffpy/srreal/PairQuantity.hpp>
#include <diffpy/srreal/kernels/PairDerivatives.hpp>
#include <diffpy/srreal/kernels/PairTable.hpp>

namespace diffpy {
namespace srreal {
namespace kernels {

namespace {

/// Sum the scaled tangents before evaluating the Gaussian window.
struct Tangents {
  double dd, dw;

  Tangents& operator+=(const Tangents& other) {
    dd += other.dd;
    dw += other.dw;
    return *this;
  }
};

using DerivativeGroups = PairGroupsT<Tangents>;

Tangents pairTangents(const PDFDerivativeColumn& column,
                      const WidthGradient& w) {
  using enum PDFDerivativeColumn::Kind;
  switch (column.kind) {
    case Width:
      return {0, w.*column.width};
  }
  return {};
}

void addPeak(const PDFPairSumArgs& a, GaussianPolyWindow window, double* out,
             const DerivativeGroups::Group& g) {
  const auto [sd, sw] = g.scale;
  if (sd == 0.0 && sw == 0.0) return;
  const double half = a.halfboundrel * g.width;
  const int ilo = gridIndex(g.dist - half, a.rstep, a.rlosteps, 0, a.npts);
  const int ihi = gridIndex(g.dist + half, a.rstep, a.rlosteps, 1, a.npts);
  const GaussianWindowArgs peak{
    out,           ilo,     ihi, a.rlosteps,         a.rstep,
    g.dist,        g.width, 1.0, a.height / g.width, bool(a.cropped),
    a.halfboundrel};
  const double b = 4 * std::numbers::ln2 / (g.width * g.width);
  window({peak, -sd / g.dist - sw / g.width, 2 * b * sd, 2 * b * sw / g.width});
}

void groupPair(const PDFPairSumArgs& a,
               std::span<const PDFDerivativeColumn> columns, long long k,
               ClusterPair cluster, DerivativeGroups& groups) {
  const auto p = pairAt<PairDetail>(a.g, k, cluster);
  if (!p.ok) return;
  if (a.mask && !a.mask->getPairMask(p.site0, p.site1)) return;
  const auto w = widthGradient(a.w, p.dist, p.msd);
  if (w.width <= 0.0) return;
  const double s = a.sfsite[p.site0] * a.sfsite[p.site1] * p.weight;
  for (size_t j = 0; j < columns.size(); ++j) {
    const auto [dd, dw] = pairTangents(columns[j], w);
    if (dd != 0.0 || dw != 0.0)
      groups.add(p.dist, w.width, j, {s * dd, s * dw});
  }
}

}  // namespace

void pdfDerivativeSum(const PDFPairSumArgs& a,
                      std::span<const PDFDerivativeColumn> columns) {
  const long long count = pairCount(a.g);
  if (!count) return;
  const auto window = pairSumKernel(true).gaussianPolyWindow;
  DerivativeGroups groups;
  for (long long begin = 0; begin < count; begin += GROUP_BATCH) {
    groups.clear();
    const auto end = std::min(begin + GROUP_BATCH, count);
    auto cluster = a.g.translations ? ClusterPair{} : ClusterPair::at(begin);
    for (auto k = begin; k < end; ++k) {
      groupPair(a, columns, k, cluster, groups);
      if (!a.g.translations) cluster.next();
    }
    for (const auto& g : groups.groups())
      addPeak(a, window, columns[g.tag].row, g);
  }
}

}  // namespace kernels
}  // namespace srreal
}  // namespace diffpy
