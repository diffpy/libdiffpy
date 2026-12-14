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

/// Gradients with respect to the pair vector, shared by all moving columns.
struct PairGradients {
  R3::Vector dist, width;
};

/// As in siteMSD, an isotropic tensor contributes only its xx element.
double tensorPartial(const R3::Vector& u, int component, bool anisotropic) {
  if (!anisotropic) return component == 0 ? 1.0 : 0.0;
  constexpr int axes[][2] = {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {0, 2}, {1, 2}};
  const auto [i, j] = axes[component];
  return (i == j ? 1 : 2) * u[i] * u[j];
}

Tangents pairTangents(const PDFDerivativeColumn& column,
                      const PairGeometryArgs& g, const PairDetail& p,
                      const WidthGradient& w, const PairGradients& grad) {
  using enum PDFDerivativeColumn::Kind;
  switch (column.kind) {
    case Width:
      return {0, w.*column.width};
    case Uiso:
    case Uij: {
      // An image of the same site contributes at both ends.
      const int ends = (p.site0 == column.site) + (p.site1 == column.site);
      const double partial = column.kind == Uiso
                               ? 1.0
                               : tensorPartial(grad.dist, column.component,
                                               g.anisotropy[column.site]);
      return {0, w.dmsd * ends * partial};
    }
    case Position: {
      const int sign = (p.site1 == column.site) - (p.site0 == column.site);
      return {sign * grad.dist[column.component],
              sign * grad.width[column.component]};
    }
    case Lattice: {
      const auto dr = R3::mxvecproduct(p.r, column.lattice);
      return {R3::dot(grad.dist, dr), R3::dot(grad.width, dr)};
    }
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

struct Columns {
  std::span<const PDFDerivativeColumn> items;
  bool moving = false, tensors = false;
};

void groupPair(const PDFPairSumArgs& a, const Columns& columns, long long k,
               ClusterPair cluster, DerivativeGroups& groups) {
  const auto p = pairAt<PairDetail>(a.g, k, cluster);
  if (!p.ok) return;
  if (a.mask && !a.mask->getPairMask(p.site0, p.site1)) return;
  const auto w = widthGradient(a.w, p.dist, p.msd);
  if (w.width <= 0.0) return;
  PairGradients grad;
  if (columns.moving || columns.tensors) grad.dist = p.r / p.dist;
  if (columns.moving) {
    grad.width = w.ddist * grad.dist;
    if (w.dmsd != 0.0) grad.width += w.dmsd * msdGradient(a.g, p, grad.dist);
  }
  const double s = a.sfsite[p.site0] * a.sfsite[p.site1] * p.weight;
  for (size_t j = 0; j < columns.items.size(); ++j) {
    const int site = columns.items[j].site;
    if (site >= 0 && site != p.site0 && site != p.site1) continue;
    const auto [dd, dw] = pairTangents(columns.items[j], a.g, p, w, grad);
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
  Columns all{columns};
  for (const auto& c : columns) {
    all.tensors |= c.kind == PDFDerivativeColumn::Uij;
    all.moving |= c.kind == PDFDerivativeColumn::Position ||
                  c.kind == PDFDerivativeColumn::Lattice;
  }
  DerivativeGroups groups;
  for (long long begin = 0; begin < count; begin += GROUP_BATCH) {
    groups.clear();
    const auto end = std::min(begin + GROUP_BATCH, count);
    auto cluster = a.g.translations ? ClusterPair{} : ClusterPair::at(begin);
    for (auto k = begin; k < end; ++k) {
      groupPair(a, all, k, cluster, groups);
      if (!a.g.translations) cluster.next();
    }
    for (const auto& g : groups.groups())
      addPeak(a, window, columns[g.tag].row, g);
  }
}

}  // namespace kernels
}  // namespace srreal
}  // namespace diffpy
