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
#include <map>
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

using Term = PDFDerivativeTerm;
using Terms = std::span<const Term>;

double occupancyPartial(const PDFPairSumArgs& a, const Term& c, int other) {
  return c.sf * a.sfsite[other];
}

double occupancyPartial(const DebyePairSumArgs& a, const Term& c, int other) {
  if (a.occupancy[a.typeofsite[other]] == 0.0) return 0.0;
  const double occ = a.occupancy[a.typeofsite[c.site]];
  return occ == 0.0 ? 1.0 : 1.0 / occ;
}

#ifdef __GNUC__
[[gnu::always_inline]]
#endif
inline void addSiteTangents(Tangents& t, Terms terms, const auto& a,
                            const PairDetail& p, const WidthGradient& w,
                            const PairGradients& grad) {
  // An image of the same site contributes at both ends.
  const int ends = 1 + (p.site0 == p.site1);
  for (const auto& c : terms) {
    switch (c.kind) {
      case Term::Occupancy: {
        const int other = p.site0 == c.site ? p.site1 : p.site0;
        t.da += ends * c.rate * occupancyPartial(a, c, other);
        break;
      }
      case Term::Uiso:
        t.dw += w.dmsd * ends * c.rate;
        break;
      case Term::Uij:
        t.dw += w.dmsd * ends * c.rate *
                tensorPartial(grad.dist, c.component, a.g.anisotropy[c.site]);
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
  const double c0 = sa - sd / g.dist - sw / g.width;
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

/// Columns that visit the same pairs. Local site indices are offsets in
/// the sorted site set. In the all-pairs pass they are structure indices.
struct Columns {
  struct Site {
    size_t column;
    Terms terms;
  };
  struct Common {
    size_t column;
    std::vector<Terms> bySite;
  };
  std::vector<const PDFDerivativeColumn*> items;
  std::vector<std::vector<Site>> bySite;
  std::vector<Common> common;
  bool moving = false, tensors = false, tied = false;
  bool occupancyOnly = true, widthParameters = false;

  double* add(const PDFDerivativeColumn& c) {
    for (const auto* item : items)
      if (item->terms == c.terms && item->lattice == c.lattice &&
          item->widths == c.widths)
        return item->row;
    items.push_back(&c);
    return nullptr;
  }

  void index(size_t j, size_t siteCount, int nsites = 0) {
    const auto& c = *items[j];
    const bool dense = c.allPairs() || siteCount == size_t(nsites);
    moving |= c.lattice.has_value();
    occupancyOnly &= !c.allPairs();
    widthParameters |= !c.widths.empty();
    for (const auto& term : c.terms) {
      moving |= term.kind == Term::Position;
      tensors |= term.kind == Term::Uij;
      occupancyOnly &= term.kind == Term::Occupancy;
    }
    tied |= nsites && !c.allPairs();
    // Only columns touching every pair need a direct lookup by both ends.
    if (dense) {
      common.push_back({j, {}});
      if (!c.terms.empty()) common.back().bySite.resize(nsites);
    } else if (bySite.empty())
      bySite.resize(nsites ? nsites : siteCount);
    size_t pos = 0;
    Terms rest = c.terms;
    while (!rest.empty()) {
      const int site = rest.front().site;
      const auto end = std::ranges::find_if(
        rest, [site](const Term& t) { return t.site != site; });
      Terms terms(rest.begin(), end);
      rest = {end, rest.end()};
      if (dense) {
        common.back().bySite[site] = terms;
      } else {
        const size_t index = nsites ? site : pos++;
        bySite[index].push_back({j, terms});
      }
    }
  }
};

/// A column's owner depends only on its sites, never on the other columns.
struct ColumnGroups {
  using SiteGroups = std::map<std::vector<int>, Columns>;
  SiteGroups local;
  Columns global;
  std::vector<std::pair<double*, double*>> repeats;

  ColumnGroups(std::span<const PDFDerivativeColumn> columns, size_t maxSites,
               int cpuSites = 0) {
    for (const auto& c : columns) {
      std::vector<int> sites;
      for (const auto& t : c.terms)
        if (sites.empty() || sites.back() != t.site) sites.push_back(t.site);
      const bool shared = c.allPairs() || sites.size() > maxSites;
      auto& group = shared ? global : local[sites];
      if (double* row = group.add(c))
        repeats.emplace_back(c.row, row);
      else if (cpuSites)
        group.index(group.items.size() - 1, sites.size(),
                    shared ? cpuSites : 0);
    }
  }

  void copyRepeats(int npts) const {
    for (auto [to, from] : repeats) std::copy_n(from, npts, to);
  }
};

/// Consecutive rows for the device and their destinations on the host.
struct FlatColumns {
  std::vector<DerivativeItem> items;
  std::vector<int> sites;
  std::vector<size_t> starts;
  std::vector<Term> terms;
  std::vector<DerivativeCommon> common;
  std::vector<unsigned> active;
  std::vector<double*> rows;
  int maxcolumns = 0;

  void add(const PDFDerivativeColumn& c, std::span<const int> group,
           int nsites) {
    auto& item = items.back();
    const unsigned bit = 1u << item.columns++;
    maxcolumns = std::max(maxcolumns, item.columns);
    rows.push_back(c.row);
    if (group.empty()) {
      auto& d = common.emplace_back();
      active.resize(nsites);
      d.hasLattice = c.lattice.has_value();
      item.moving |= d.hasLattice;
      if (c.lattice)
        for (int i = 0; i < 3; ++i)
          for (int j = 0; j < 3; ++j) d.lattice[3 * i + j] = (*c.lattice)(i, j);
      d.hasWidths = !c.widths.empty();
      item.widths |= d.hasWidths;
      WidthGradient rates{};
      for (auto [width, rate] : c.widths) rates.*width += rate;
      d.delta1 = rates.ddelta1;
      d.delta2 = rates.ddelta2;
      d.qbroad = rates.dqbroad;
      d.qbroadsep = rates.dqbroadsep;
      d.width = rates.dwidth;
    }
    auto it = c.terms.begin();
    for (int i = 0; i < nsites; ++i) {
      const int site = group.empty() ? i : group[i];
      starts.push_back(terms.size());
      while (it != c.terms.end() && it->site == site) {
        item.moving |= it->kind == Term::Position;
        item.tensors |= it->kind == Term::Uij;
        terms.push_back(*it++);
      }
      if (group.empty() && (c.allPairs() || terms.size() != starts.back()))
        active[i] |= bit;
    }
    starts.push_back(terms.size());
  }

  void flush(DerivativeIndex index, int slices, const auto& sum) {
    if (rows.empty()) return;
    const DerivativeData data{items.data(),
                              sites.data(),
                              starts.data(),
                              terms.data(),
                              common.empty() ? nullptr : common.data(),
                              active.data(),
                              index};
    sum(DerivativeBatch{data, int(items.size()), int(sites.size()),
                        int(rows.size()), maxcolumns, slices, starts.size(),
                        terms.size(), rows.data()});
    items.clear();
    sites.clear();
    starts.clear();
    terms.clear();
    common.clear();
    active.clear();
    rows.clear();
    maxcolumns = 0;
  }
};

template <class Sum>
void sumDeviceDerivatives(const PairGeometryArgs& g, int npts, int maxSites,
                          std::span<const PDFDerivativeColumn> columns,
                          PDFDerivativeIndex& index, const Sum& sum) {
  const auto count = pairCount(g);
  if (!count || !npts) return;
  // Visit a few sites directly. Spread larger sets over slices.
  ColumnGroups groups(columns, maxSites);
  DerivativeIndex ranges{};
  if (g.translations && !groups.local.empty()) {
    index.update(g);
    ranges = {index.first.data(), index.second.data(), index.reverse.data()};
  }
  // Up to 64 MiB of results and 192 MiB of partial rows, or one long row.
  // Fix the partition even for a request of just one all-pairs column.
  // Twelve quadratics and a peak per lane fit in 48 KiB per block.
  constexpr int capacity = DERIVATIVE_COLUMNS;
  const int rowLimit = std::clamp((8 << 20) / npts, 1, 8192);
  const int partialLimit = std::max(1, (24 << 20) / npts);
  const int slices = int(std::min<long long>(
    (count + 31) / 32, std::clamp(partialLimit / capacity, 1, 1024)));
  FlatColumns batch;
  auto append = [&](std::span<const int> sites, const Columns& list) {
    const bool global = sites.empty();
    const int nsites = global ? g.cntsites : int(sites.size());
    const int limit =
      global ? std::min({capacity, rowLimit, partialLimit / slices}) : rowLimit;
    bool newItem = true;
    for (const auto* c : list.items) {
      // Bound metadata too, allowing at least one column of any size.
      constexpr size_t maxEntries = 1 << 20;
      if (!batch.rows.empty() &&
          (int(batch.rows.size()) == limit ||
           batch.terms.size() + c->terms.size() > maxEntries ||
           batch.starts.size() + nsites + 1 > maxEntries)) {
        batch.flush(ranges, global ? slices : 1, sum);
        newItem = true;
      }
      if (newItem || batch.items.back().columns == capacity) {
        batch.items.push_back({int(batch.rows.size()), 0,
                               int(batch.sites.size()), int(sites.size()),
                               batch.starts.size()});
        batch.sites.insert(batch.sites.end(), sites.begin(), sites.end());
        newItem = false;
      }
      batch.add(*c, sites, nsites);
    }
  };
  for (const auto& [sites, list] : groups.local) append(sites, list);
  batch.flush(ranges, 1, sum);
  append({}, groups.global);
  batch.flush({}, slices, sum);
  groups.copyRepeats(npts);
}

ClusterPair pairSites(const PairGeometryArgs& g, long long k,
                      ClusterPair cluster) {
  if (!g.translations) return cluster;
  return {g.pairsite0[k], g.possite[g.pairpos[k]]};
}

template <bool Global, class Args, class GroupPair>
void groupTangents(const Args& a, const Columns& columns, long long k,
                   ClusterPair cluster, std::vector<DerivativeGroups>& groups,
                   const GroupPair& groupPair, int first = -1,
                   int second = -1) {
  if constexpr (Global) {
    if (columns.common.empty()) {
      const auto [i, j] = pairSites(a.g, k, cluster);
      if (columns.bySite[i].empty() && columns.bySite[j].empty()) return;
    }
  }
  const auto p = pairAt<PairDetail>(a.g, k, cluster);
  if (!p.ok) return;
  if (a.mask && !a.mask->getPairMask(p.site0, p.site1)) return;
  const auto w = columns.occupancyOnly
                   ? WidthGradient{widthOf(a.w, p.dist, p.msd)}
                   : widthGradient(a.w, p.dist, p.msd, columns.moving,
                                   columns.widthParameters);
  PairGradients grad;
  if (columns.moving || columns.tensors) grad.dist = p.r / p.dist;
  if (columns.moving) {
    grad.width = w.ddist * grad.dist;
    if (w.dmsd != 0.0 && (a.g.anisotropy[p.site0] || a.g.anisotropy[p.site1]))
      grad.width += w.dmsd * msdGradient(a.g, p, grad.dist);
  }
  if constexpr (Global) {
    first = p.site0;
    second = p.site0 == p.site1 ? -1 : p.site1;
    for (const auto& [j, bySite] : columns.common) {
      const auto& c = *columns.items[j];
      Tangents t{};
      if (c.lattice) {
        const auto dr = R3::mxvecproduct(p.r, *c.lattice);
        t = {R3::dot(grad.dist, dr), R3::dot(grad.width, dr)};
      }
      for (auto [width, rate] : c.widths) t.dw += rate * (w.*width);
      if (!bySite.empty()) {
        addSiteTangents(t, bySite[first], a, p, w, grad);
        if (second >= 0) addSiteTangents(t, bySite[second], a, p, w, grad);
      }
      if (t.nonzero()) groupPair(groups[j], p, w.width, t);
    }
    if (columns.bySite.empty()) return;
  }
  // The two lists are in column order. For a local group they coincide.
  const auto& left = columns.bySite[first];
  if (second < 0) {
    for (const auto& [j, terms] : left) {
      Tangents t{};
      addSiteTangents(t, terms, a, p, w, grad);
      // A zero scattering factor can still set the order of the peaks
      // when another pair adds to this occupancy group.
      if (t.nonzero() || terms.front().kind == Term::Occupancy)
        groupPair(groups[j], p, w.width, t);
    }
    return;
  }
  const auto& right = columns.bySite[second];
  size_t l = 0, r = 0;
  while (l < left.size() || r < right.size()) {
    size_t j = l < left.size() ? left[l].column : right[r].column;
    if (r < right.size()) j = std::min(j, right[r].column);
    Tangents t{};
    if (l < left.size() && left[l].column == j)
      addSiteTangents(t, left[l++].terms, a, p, w, grad);
    if (r < right.size() && right[r].column == j)
      addSiteTangents(t, right[r++].terms, a, p, w, grad);
    if (t.nonzero()) groupPair(groups[j], p, w.width, t);
  }
}

template <class Args, class GroupPair, class AddPeak>
void sumDerivatives(const Args& a, int npts,
                    std::span<const PDFDerivativeColumn> columns,
                    PDFDerivativeIndex& index, const GroupPair& groupPair,
                    const AddPeak& addPeak) {
  const long long count = pairCount(a.g);
  if (!count || !npts) return;
  int workers = workerCount(count);
  ColumnGroups columnsBySite(columns, std::max(1, a.g.cntsites / workers),
                             a.g.cntsites);
  auto& global = columnsBySite.global;
  std::vector<const ColumnGroups::SiteGroups::value_type*> local;
  for (const auto& group : columnsBySite.local) local.push_back(&group);
  if (a.g.translations && !local.empty()) index.update(a.g);
  if (global.items.empty()) workers = std::min(workers, int(local.size()));
  using PartialRows = std::vector<std::vector<double>>;
  std::vector<PartialRows> partial(workers);
  auto flush = [&](DerivativeGroups& table, double* out) {
    for (const auto& g : table.groups())
      if (g.scale.nonzero()) addPeak(out, g);
    table.clear();
  };
  // Tied sites can keep merging repeated peaks. Limit the size of their
  // tables when most peaks are distinct.
  constexpr int chunk = 2048, maxGroups = 512;
  std::atomic<size_t> next{0};
  runWorkers(workers, [&](int worker) {
    // Separate tables per column keep the value's group key intact.
    std::vector<DerivativeGroups> groups;
    // One worker owns a site set. Internal pairs are visited from their
    // first end only. An image of the same site is already counted twice.
    std::vector<int> member;
    for (;;) {
      const auto i = next.fetch_add(1, std::memory_order_relaxed);
      if (i >= local.size()) break;
      const auto& [sites, list] = *local[i];
      if (groups.size() < list.items.size()) groups.resize(list.items.size());
      auto flushLocal = [&](bool full) {
        for (size_t j = 0; j < list.items.size(); ++j)
          if (full || groups[j].groups().size() >= maxGroups)
            flush(groups[j], list.items[j]->row);
      };
      long long batch = 0;
      if (sites.size() > 1) {
        if (member.empty()) member.resize(a.g.cntsites, -1);
        for (size_t j = 0; j < sites.size(); ++j) member[sites[j]] = j;
      }
      for (size_t j = 0; j < sites.size(); ++j) {
        const int site = sites[j];
        visitSite(a.g, index, site, [&](long long k, ClusterPair cluster) {
          int other = -1;
          if (sites.size() > 1) {
            const auto [s0, s1] = pairSites(a.g, k, cluster);
            if (s0 != site && member[s0] >= 0) return;
            if (s0 == site && s1 != site) other = member[s1];
          }
          groupTangents<false>(a, list, k, cluster, groups, groupPair, j,
                               other);
          ++batch;
          if (batch % GROUP_BATCH == 0)
            flushLocal(true);
          else if (sites.size() > 1 && batch % chunk == 0)
            flushLocal(false);
        });
      }
      if (sites.size() > 1)
        for (int site : sites) member[site] = -1;
      flushLocal(true);
    }

    if (global.items.empty()) return;
    groups.resize(global.items.size());
    auto& sums = partial[worker];
    sums.resize(global.items.size());
    auto flushGlobal = [&](bool full) {
      for (size_t j = 0; j < global.items.size(); ++j) {
        const auto size = groups[j].groups().size();
        if (!size) continue;
        const auto* item = global.items[j];
        if (!full && (item->allPairs() || size < maxGroups)) continue;
        auto& row = sums[j];
        if (worker && row.empty()) row.resize(npts);
        flush(groups[j], worker ? row.data() : item->row);
      }
    };
    // Global columns have a fixed partition even in a mixed request.
    const auto stride = count / workers, rest = count % workers;
    const auto first = worker * stride + std::min<long long>(worker, rest);
    const auto last = first + stride + (worker < rest);
    for (auto begin = first; begin < last; begin += GROUP_BATCH) {
      const auto end = std::min(begin + GROUP_BATCH, last);
      auto cluster = a.g.translations ? ClusterPair{} : ClusterPair::at(begin);
      for (auto k = begin; k < end; ++k) {
        groupTangents<true>(a, global, k, cluster, groups, groupPair);
        if (!a.g.translations) cluster.next();
        if (global.tied && (k - begin + 1) % chunk == 0) flushGlobal(false);
      }
      flushGlobal(true);
    }
  });
  auto reduce = [&](size_t j) {
    double* out = global.items[j]->row;
    for (int w = 1; w < workers; ++w) {
      const auto& row = partial[w][j];
      for (size_t i = 0; i < row.size(); ++i) out[i] += row[i];
    }
  };
  // Share the reduction across workers only for many columns.
  const int n = std::min(workers, 1 + int(global.items.size()) / 8);
  if (workers > 1 && !global.items.empty())
    runWorkers(n, [&](int worker) {
      for (size_t j = worker; j < global.items.size(); j += n) reduce(j);
    });
  columnsBySite.copyRepeats(npts);
}

}  // namespace

void pdfDerivativeSum(PDFPairSumArgs& a,
                      std::span<const PDFDerivativeColumn> columns,
                      PairSumState& state) {
  const auto& kernel = pairSumKernel(a.mask != nullptr);
  if (kernel.pdfDerivativeSum) {
    a.workspace = state.workspaceFor(kernel);
    const int maxSites = std::clamp(a.g.cntsites / 256, 2, 8);
    sumDeviceDerivatives(
      a.g, a.npts, maxSites, columns, state.derivatives,
      [&](const DerivativeBatch& batch) { kernel.pdfDerivativeSum(a, batch); });
    return;
  }
  const auto window = kernel.gaussianPolyWindow;
  auto group = [&](DerivativeGroups& groups, const Pair& p, double width,
                   Tangents t) {
    if (width <= 0.0) return;
    const double s = a.sfsite[p.site0] * a.sfsite[p.site1] * p.weight;
    groups.add(p.dist, width, 0, {s * t.dd, s * t.dw, p.weight * t.da});
  };
  auto peak = [&](double* out, const DerivativeGroups::Group& g) {
    addGaussianPeak(a, window, out, g);
  };
  sumDerivatives(a, a.npts, columns, state.derivatives, group, peak);
}

void debyeDerivativeSum(DebyePairSumArgs& a,
                        std::span<const PDFDerivativeColumn> columns,
                        PairSumState& state) {
  const auto& kernel = pairSumKernel(a.mask != nullptr);
  if (kernel.debyeDerivativeSum) {
    a.workspace = state.workspaceFor(kernel);
    const int sites = a.g.cntsites;
    if (!sites) return;
    // One thread walks the group's pairs for each Q point. Limit both
    // the fraction of sites in a group and its estimated pair count.
    const auto pairsPerSite = std::max(1LL, 2 * pairCount(a.g) / sites);
    const int maxSites =
      std::max(2, std::min(sites / 64, int(131072 / pairsPerSite)));
    sumDeviceDerivatives(a.g, a.nq, maxSites, columns, state.derivatives,
                         [&](const DerivativeBatch& batch) {
                           kernel.debyeDerivativeSum(a, batch);
                         });
    return;
  }
  const auto debye = kernel.debyeDerivative;
  auto group = [&](DerivativeGroups& groups, const Pair& p, double width,
                   Tangents t) {
    // Even a pair of zero width contributes when its distance changes.
    groupDebyePair(a, groups, p, width, t);
  };
  auto peak = [&](double* out, const DerivativeGroups::Group& g) {
    const auto [sd, sw, sa] = g.scale;
    auto sum = debyeSumArgs(a, out, g, 1.0);
    // Only the occupancy derivative survives at an empty end. Its cutoff
    // is the one for unit occupancy, common to this whole type pair.
    if (sum.occ0 == 0.0 || sum.occ1 == 0.0) {
      if (sa == 0.0) return;
      if (sum.occ0 == 0.0) sum.occ0 = 1.0;
      if (sum.occ1 == 0.0) sum.occ1 = 1.0;
      debye({sum, sa, 0.0, 0.0});
      return;
    }
    debye({sum, sa - sd / g.dist, sd, -g.width * sw / PAIR_SIGMA_TO_FWHM});
  };
  sumDerivatives(a, a.nq, columns, state.derivatives, group, peak);
}

}  // namespace kernels
}  // namespace srreal
}  // namespace diffpy
