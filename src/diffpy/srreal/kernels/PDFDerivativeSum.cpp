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
#include <atomic>
#include <numbers>
#include <numeric>
#include <utility>
#include <vector>

#include <diffpy/srreal/PairQuantity.hpp>
#include <diffpy/srreal/kernels/PairDerivatives.hpp>
#include <diffpy/srreal/kernels/PairTable.hpp>

namespace diffpy {
namespace srreal {
namespace kernels {

namespace {

/// Sum the tangents before evaluating a group.
struct Tangents {
  double dd, dw, da = 0.0;

  bool nonzero() const { return dd != 0.0 || dw != 0.0 || da != 0.0; }

  Tangents& operator+=(const Tangents& other) {
    dd += other.dd;
    dw += other.dw;
    da += other.da;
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
    case Occupancy:
    case Uiso:
    case Uij: {
      // An image of the same site contributes at both ends.
      const int ends = (p.site0 == column.site) + (p.site1 == column.site);
      if (column.kind == Occupancy) return {0, 0, double(ends)};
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

void addGaussianPeak(const PDFPairSumArgs& a, GaussianPolyWindow window,
                     double* out, const DerivativeGroups::Group& g) {
  const auto [sd, sw, sa] = g.scale;
  const double half = a.halfboundrel * g.width;
  const int ilo = gridIndex(g.dist - half, a.rstep, a.rlosteps, 0, a.npts);
  const int ihi = gridIndex(g.dist + half, a.rstep, a.rlosteps, 1, a.npts);
  const GaussianWindowArgs peak{
    out,           ilo,     ihi, a.rlosteps,         a.rstep,
    g.dist,        g.width, 1.0, a.height / g.width, bool(a.cropped),
    a.halfboundrel};
  const double b = 4 * std::numbers::ln2 / (g.width * g.width);
  const double c0 = sa != 0.0 ? sa : -sd / g.dist - sw / g.width;
  window({peak, c0, 2 * b * sd, 2 * b * sw / g.width});
}

}  // namespace

// Stable counting sort by the second site. A pair with its own image
// already gets both contributions when visited from its first end.
void PDFDerivativeIndex::update(const PairGeometryArgs& g) {
  const size_t n = g.cntsites;
  // The index lives with its table. Every new pair list has a new version.
  if (version == g.pairversion) return;
  version = -1;
  first.assign(n + 1, 0);
  second.assign(n + 1, 0);
  for (long long k = 0; k < g.cntpairs; ++k) {
    const int i = g.pairsite0[k], j = g.possite[g.pairpos[k]];
    ++first[i + 1];
    if (i != j) ++second[j + 1];
  }
  std::partial_sum(first.begin(), first.end(), first.begin());
  std::partial_sum(second.begin(), second.end(), second.begin());
  reverse.resize(second.back());
  auto next = second;
  for (long long k = 0; k < g.cntpairs; ++k) {
    const int j = g.possite[g.pairpos[k]];
    if (j != g.pairsite0[k]) reverse[next[j]++] = k;
  }
  version = g.pairversion;
}

namespace {

// Visit a site's pairs in list order regardless of the number of workers.
template <class Visit>
void visitSite(const PairGeometryArgs& g, const PDFDerivativeIndex& idx,
               int site, const Visit& visit) {
  if (g.translations) {
    for (size_t k = idx.first[site]; k < idx.first[site + 1]; ++k)
      visit(k, ClusterPair{});
    for (size_t k = idx.second[site]; k < idx.second[site + 1]; ++k)
      visit(idx.reverse[k], ClusterPair{});
  } else {
    // For the implicit triangle only the two sites matter.
    for (int j = 0; j < site; ++j) visit(0, ClusterPair{site, j});
    for (int i = site + 1; i < g.cntsites; ++i) visit(0, ClusterPair{i, site});
  }
}

/// Distinct columns for a single site or for the global parameters.
struct Columns {
  std::vector<const PDFDerivativeColumn*> items;
  bool moving = false, tensors = false;

  // Return the existing row for duplicate requests. Only distinct globals
  // need worker buffers.
  double* add(const PDFDerivativeColumn& c) {
    for (auto* item : items)
      if (item->kind == c.kind && item->component == c.component &&
          item->width == c.width)
        return item->row;
    items.push_back(&c);
    tensors |= c.kind == PDFDerivativeColumn::Uij;
    moving |= c.kind == PDFDerivativeColumn::Position ||
              c.kind == PDFDerivativeColumn::Lattice;
    return nullptr;
  }
};

template <class GroupPair>
void groupTangents(const PairSumArgs& a, const Columns& columns, long long k,
                   ClusterPair cluster, std::vector<DerivativeGroups>& groups,
                   const GroupPair& groupPair) {
  const auto p = pairAt<PairDetail>(a.g, k, cluster);
  if (!p.ok) return;
  if (a.mask && !a.mask->getPairMask(p.site0, p.site1)) return;
  const auto w = widthGradient(a.w, p.dist, p.msd);
  PairGradients grad;
  if (columns.moving || columns.tensors) grad.dist = p.r / p.dist;
  if (columns.moving) {
    grad.width = w.ddist * grad.dist;
    if (w.dmsd != 0.0) grad.width += w.dmsd * msdGradient(a.g, p, grad.dist);
  }
  for (size_t j = 0; j < columns.items.size(); ++j) {
    const auto& c = *columns.items[j];
    const auto t = pairTangents(c, a.g, p, w, grad);
    if (t.nonzero()) groupPair(groups[j], p, w.width, c, t);
  }
}

template <class GroupPair, class AddPeak>
void sumDerivatives(const PairSumArgs& a, int npts,
                    std::span<const PDFDerivativeColumn> columns,
                    PDFDerivativeIndex& index, const GroupPair& groupPair,
                    const AddPeak& addPeak) {
  const long long count = pairCount(a.g);
  if (!count || !npts) return;
  Columns global;
  std::vector<Columns> sites;
  std::vector<std::pair<double*, double*>> repeats;
  for (const auto& c : columns) {
    if (c.site >= 0 && sites.empty()) sites.resize(a.g.cntsites);
    auto& list = c.site < 0 ? global : sites[c.site];
    if (double* row = list.add(c)) repeats.emplace_back(c.row, row);
  }
  std::erase_if(sites, [](const Columns& c) { return c.items.empty(); });
  if (a.g.translations && !sites.empty()) index.update(a.g);
  int workers = workerCount(count);
  if (global.items.empty()) workers = std::min(workers, int(sites.size()));
  std::vector<std::vector<double>> partial(workers);
  std::atomic<size_t> next{0};
  runWorkers(workers, [&](int worker) {
    // Separate tables per column keep the value's group key intact.
    std::vector<DerivativeGroups> groups;
    auto flush = [&](const Columns& list, const auto& output) {
      for (size_t j = 0; j < list.items.size(); ++j) {
        double* out = output(j);
        for (const auto& g : groups[j].groups())
          if (g.scale.nonzero()) addPeak(out, g);
        groups[j].clear();
      }
    };
    // A worker owns a whole site. Scheduling cannot change its sum order.
    for (;;) {
      const auto i = next.fetch_add(1, std::memory_order_relaxed);
      if (i >= sites.size()) break;
      const auto& local = sites[i];
      if (groups.size() < local.items.size()) groups.resize(local.items.size());
      auto row = [&](size_t j) { return local.items[j]->row; };
      long long batch = 0;
      visitSite(a.g, index, local.items.front()->site,
                [&](long long k, ClusterPair cluster) {
                  groupTangents(a, local, k, cluster, groups, groupPair);
                  if (++batch == GROUP_BATCH) {
                    flush(local, row);
                    batch = 0;
                  }
                });
      flush(local, row);
    }

    if (global.items.empty()) return;
    groups.resize(global.items.size());
    if (worker) partial[worker].resize(global.items.size() * npts);
    auto output = [&](size_t j) {
      return worker ? partial[worker].data() + j * npts : global.items[j]->row;
    };
    // Global columns have a fixed partition even in a mixed request.
    const auto stride = count / workers, rest = count % workers;
    const auto first = worker * stride + std::min<long long>(worker, rest);
    const auto last = first + stride + (worker < rest);
    for (auto begin = first; begin < last; begin += GROUP_BATCH) {
      const auto end = std::min(begin + GROUP_BATCH, last);
      auto cluster = a.g.translations ? ClusterPair{} : ClusterPair::at(begin);
      for (auto k = begin; k < end; ++k) {
        groupTangents(a, global, k, cluster, groups, groupPair);
        if (!a.g.translations) cluster.next();
      }
      flush(global, output);
    }
  });
  for (int w = 1; w < workers; ++w) {
    for (size_t j = 0; j < global.items.size(); ++j) {
      double* out = global.items[j]->row;
      const double* row = partial[w].data() + j * npts;
      for (int i = 0; i < npts; ++i) out[i] += row[i];
    }
  }
  for (auto [to, from] : repeats) std::copy_n(from, npts, to);
}

}  // namespace

void pdfDerivativeSum(const PDFPairSumArgs& a,
                      std::span<const PDFDerivativeColumn> columns,
                      PDFDerivativeIndex& index) {
  const auto window = pairSumKernel(true).gaussianPolyWindow;
  auto group = [&](DerivativeGroups& groups, const Pair& p, double width,
                   const PDFDerivativeColumn& c, Tangents t) {
    if (width <= 0.0) return;
    if (c.kind == PDFDerivativeColumn::Occupancy) {
      const int other = p.site0 == c.site ? p.site1 : p.site0;
      t.da *= c.sf * a.sfsite[other] * p.weight;
      groups.add(p.dist, width, 0, t);
      return;
    }
    const double s = a.sfsite[p.site0] * a.sfsite[p.site1] * p.weight;
    groups.add(p.dist, width, 0, {s * t.dd, s * t.dw});
  };
  auto peak = [&](double* out, const DerivativeGroups::Group& g) {
    addGaussianPeak(a, window, out, g);
  };
  sumDerivatives(a, a.npts, columns, index, group, peak);
}

void debyeDerivativeSum(const DebyePairSumArgs& a,
                        std::span<const PDFDerivativeColumn> columns,
                        PDFDerivativeIndex& index) {
  const auto debye = pairSumKernel(true).debyeDerivative;
  auto group = [&](DerivativeGroups& groups, const Pair& p, double width,
                   const PDFDerivativeColumn& c, Tangents t) {
    if (c.kind == PDFDerivativeColumn::Occupancy) {
      const int other = p.site0 == c.site ? p.site1 : p.site0;
      if (a.occupancy[a.typeofsite[other]] == 0.0) return;
      const double occ = a.occupancy[a.typeofsite[c.site]];
      if (occ != 0.0) t.da /= occ;
    }
    // Even a pair of zero width contributes when its distance changes.
    groupDebyePair(a, groups, p, width, t);
  };
  auto peak = [&](double* out, const DerivativeGroups::Group& g) {
    const auto [sd, sw, sa] = g.scale;
    auto sum = debyeSumArgs(a, out, g, 1.0);
    // Keep the value's cutoff unless the differentiated end is empty.
    // The other end has already been checked for nonzero occupancy.
    if (sa != 0.0) {
      if (sum.occ0 == 0.0) sum.occ0 = 1.0;
      if (sum.occ1 == 0.0) sum.occ1 = 1.0;
    }
    debye({sum, sa != 0.0 ? sa : -sd / g.dist, sd,
           -g.width * sw / PAIR_SIGMA_TO_FWHM});
  };
  sumDerivatives(a, a.nq, columns, index, group, peak);
}

}  // namespace kernels
}  // namespace srreal
}  // namespace diffpy
