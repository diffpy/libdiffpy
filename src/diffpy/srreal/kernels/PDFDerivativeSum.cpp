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
#include <memory>
#include <numbers>
#include <numeric>
#include <type_traits>
#include <unordered_map>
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

/// Distance and width in the units of the width model. The type pair and
/// multiplicity distinguish Debye terms with different precision cutoffs.
struct Peak {
  double dist, width;
  std::int64_t tag;
  unsigned weight;
};

/// An offset into a block of tangents or the head of a sparse list.
/// List links use one-based indices so zero ends the list.
struct PeakRows {
  WidthGradient gradient;
  size_t head = 0;
  using Index = std::unordered_map<size_t, size_t>;
  std::unique_ptr<Index> index;
};

struct PeakTable {
  struct Entry {
    Tangents sum;
    size_t column, next;
  };

  explicit PeakTable(size_t capacity) : groups(capacity), initial(capacity) {}

  PairGroupsT<PeakRows> groups;
  const size_t initial;
  size_t slots = 0;
  std::vector<Tangents> blocks;
  std::vector<Entry> entries;
  // The three sums become the window coefficients when the peak renders.
  std::vector<DerivativeRow> rows;
  int pairs = 0;
  bool direct = false;
  Peak single{};

  // Small passes can index the tangents by column directly. A wide pass
  // only stores the columns each shell touches.
  void start(size_t columns) {
    slots = columns <= 8 ? columns : 0;
    if (slots)
      blocks.reserve(initial * slots);
    else
      entries.reserve(initial);
  }

  // For shells shared by many sites, index the list so the cost of a
  // lookup stays independent of the number of other columns in the shell.
  void addIndexed(PeakRows& peak, size_t j, Tangents t) {
    if (!peak.index) {
      peak.index = std::make_unique<PeakRows::Index>();
      for (size_t k = peak.head; k; k = entries[k - 1].next)
        peak.index->emplace(entries[k - 1].column, k);
    }
    auto [it, inserted] = peak.index->try_emplace(j, entries.size() + 1);
    if (inserted) {
      entries.push_back({t, j, peak.head});
      peak.head = entries.size();
    } else {
      entries[it->second - 1].sum += t;
    }
  }

  void add(PeakRows& peak, size_t j, Tangents t) {
    if (peak.index) return addIndexed(peak, j, t);
    int scanned = 0;
    for (size_t k = peak.head; k; k = entries[k - 1].next) {
      auto& row = entries[k - 1];
      if (row.column == j) {
        row.sum += t;
        return;
      }
      if (++scanned == 8) return addIndexed(peak, j, t);
    }
    entries.push_back({t, j, peak.head});
    peak.head = entries.size();
  }

  void flush(const auto& output, const auto& render) {
    for (const auto& g : groups.groups()) {
      rows.clear();
      auto collect = [&](size_t j, const Tangents& sum) {
        if (sum.nonzero()) rows.push_back({output(j), sum.dd, sum.dw, sum.da});
      };
      if (slots) {
        for (size_t j = 0; j < slots; ++j) collect(j, blocks[g.scale.head + j]);
      } else {
        for (size_t k = g.scale.head; k; k = entries[k - 1].next) {
          const auto& entry = entries[k - 1];
          collect(entry.column, entry.sum);
        }
      }
      if (!rows.empty())
        render(Peak{g.dist, g.scale.gradient.width, g.tag, g.weight},
               std::span(rows));
    }
    groups.clear();
    blocks.clear();
    entries.clear();
    rows.clear();
    pairs = 0;
    direct = false;
  }

  // Sample accepted pairs, so a sparse column or a mask cannot hide misses.
  // When most peaks are distinct, stream the rest of the batch directly.
  void finishPair(const auto& output, const auto& render) {
    constexpr int sample = 512;
    if (direct) {
      if (!rows.empty()) render(single, std::span(rows));
      rows.clear();
    } else if (pairs == sample && groups.groups().size() >= 3 * sample / 4) {
      flush(output, render);
      direct = true;
    } else if (blocks.size() + entries.size() >= GROUP_BATCH) {
      flush(output, render);
    }
  }
};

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
                     const Peak& g, std::span<DerivativeRow> rows) {
  const double width = g.width;
  const double half = a.halfboundrel * width;
  const int ilo = gridIndex(g.dist - half, a.rstep, a.rlosteps, 0, a.npts);
  const int ihi = gridIndex(g.dist + half, a.rstep, a.rlosteps, 1, a.npts);
  const GaussianWindowArgs peak{
    nullptr,       ilo,   ihi, a.rlosteps,       a.rstep,
    g.dist,        width, 1.0, a.height / width, bool(a.cropped),
    a.halfboundrel};
  const double b = 4 * std::numbers::ln2 / (width * width);
  for (auto& row : rows) {
    const auto [out, sd, sw, sa] = row;
    row = {out, sa - sd / g.dist - sw / width, 2 * b * sd, 2 * b * sw / width};
  }
  window({peak, rows.data(), int(rows.size())});
}

}  // namespace

void PDFDerivativeColumn::reduce(size_t npts) const {
  for (const auto* partial : partials)
    for (size_t i = 0; i < npts; ++i) row[i] += partial[i];
}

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
    // A rate at every site for a common position or isotropic column.
    std::vector<double> rates;
  };
  std::vector<const PDFDerivativeColumn*> items;
  std::vector<std::vector<Site>> bySite;
  std::vector<Common> common;
  bool moving = false, tensors = false;
  bool occupancyOnly = true, widthParameters = false;

  const PDFDerivativeColumn* add(const PDFDerivativeColumn& c) {
    for (const auto* item : items)
      if (item->terms == c.terms && item->lattice == c.lattice &&
          item->widths == c.widths)
        return item;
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
    // Only columns touching every pair need a direct lookup by both ends.
    if (dense) {
      common.push_back({j, {}, {}});
      if (c.terms.empty()) return;
      const auto& first = c.terms.front();
      if (!c.allPairs() && c.terms.size() == siteCount &&
          (first.kind == Term::Uiso || first.kind == Term::Position) &&
          std::ranges::all_of(c.terms, [&](const Term& t) {
            return t.kind == first.kind && t.component == first.component;
          })) {
        auto& rates = common.back().rates;
        rates.reserve(siteCount);
        for (const auto& term : c.terms) rates.push_back(term.rate);
        return;
      }
      common.back().bySite.resize(nsites);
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

/// Collect repeated columns and partition the rest by site set.
struct ColumnGroups {
  using SiteGroups = std::map<std::vector<int>, Columns>;
  SiteGroups local;
  Columns global;
  using Column = const PDFDerivativeColumn*;
  std::vector<std::pair<Column, Column>> repeats;

  ColumnGroups(std::span<const PDFDerivativeColumn> columns, size_t maxSites,
               int cpuSites = 0) {
    for (const auto& c : columns) {
      std::vector<int> sites;
      for (const auto& t : c.terms)
        if (sites.empty() || sites.back() != t.site) sites.push_back(t.site);
      const bool shared = c.allPairs() || sites.size() > maxSites;
      auto& group = shared ? global : local[sites];
      if (const auto* source = group.add(c))
        repeats.emplace_back(&c, source);
      else if (cpuSites)
        group.index(group.items.size() - 1, sites.size(),
                    shared ? cpuSites : 0);
    }
  }

  void copyRepeats(int npts) const {
    for (auto [to, from] : repeats) std::copy_n(from->row, npts, to->row);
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

template <bool Global, class Args>
void groupTangents(const Args& a, const Columns& columns, long long k,
                   ClusterPair cluster, PeakTable& table, const auto& output,
                   int first = -1, int second = -1) {
  if constexpr (Global) {
    if (columns.common.empty()) {
      const auto [i, j] = pairSites(a.g, k, cluster);
      if (columns.bySite[i].empty() && columns.bySite[j].empty()) return;
    }
  }
  const auto p = pairAt<PairDetail>(a.g, k, cluster);
  if (!p.ok) return;
  if (a.mask && !a.mask->getPairMask(p.site0, p.site1)) return;
  constexpr bool debye = std::is_same_v<Args, DebyePairSumArgs>;
  double scale = 1.0;
  std::int64_t tag = 0;
  unsigned weight = 1;
  if constexpr (debye) {
    tag =
      std::int64_t(a.typeofsite[p.site0]) * a.ntypes + a.typeofsite[p.site1];
    weight = p.weight;
  }
  // Key the width by its inputs. The width and all its partial derivatives
  // are identical for equal distance and projected displacement.
  const double msd = a.w.kind == PairWidthArgs::Constant ? 0.0 : p.msd;
  auto gradient = [&] {
    return columns.occupancyOnly
             ? WidthGradient{widthOf(a.w, p.dist, msd)}
             : widthGradient(a.w, p.dist, msd, columns.moving,
                             columns.widthParameters);
  };
  PeakRows* peak = nullptr;
  WidthGradient single;
  if (table.direct) {
    single = gradient();
    table.single = {p.dist, single.width, tag, weight};
  } else {
    ++table.pairs;
    auto [group, inserted] = table.groups.findOrAdd(p.dist, msd, tag, weight);
    if (inserted) {
      group.gradient = gradient();
      if (table.slots) {
        group.head = table.blocks.size();
        table.blocks.resize(group.head + table.slots);
      }
    }
    peak = &group;
  }
  const auto& w = peak ? peak->gradient : single;
  if constexpr (!debye) {
    if (w.width <= 0.0) return;
    scale = a.sfsite[p.site0] * a.sfsite[p.site1] * p.weight;
  }
  Tangents* block =
    peak && table.slots ? table.blocks.data() + peak->head : nullptr;
  auto add = [&](size_t j, Tangents t) {
    if constexpr (!debye) t = {scale * t.dd, scale * t.dw, p.weight * t.da};
    if (block)
      block[j] += t;
    else if (t.nonzero()) {
      if (peak)
        table.add(*peak, j, t);
      else
        table.rows.push_back({output(j), t.dd, t.dw, t.da});
    }
  };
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
    for (const auto& [j, bySite, rates] : columns.common) {
      const auto& c = *columns.items[j];
      Tangents t{};
      if (!rates.empty()) {
        const auto& term = c.terms.front();
        const double r0 = rates[first], r1 = rates[p.site1];
        if (term.kind == Term::Uiso) {
          t.dw = w.dmsd * r0 + w.dmsd * r1;
        } else {
          const int axis = term.component;
          t.dd = r1 * grad.dist[axis] - r0 * grad.dist[axis];
          t.dw = r1 * grad.width[axis] - r0 * grad.width[axis];
        }
        add(j, t);
        continue;
      }
      if (c.lattice) {
        const auto dr = R3::mxvecproduct(p.r, *c.lattice);
        t = {R3::dot(grad.dist, dr), R3::dot(grad.width, dr)};
      }
      for (auto [width, rate] : c.widths) t.dw += rate * (w.*width);
      if (!bySite.empty()) {
        addSiteTangents(t, bySite[first], a, p, w, grad);
        if (second >= 0) addSiteTangents(t, bySite[second], a, p, w, grad);
      }
      add(j, t);
    }
    if (columns.bySite.empty()) return;
  }
  // The two lists are in column order. For a local group they coincide.
  const auto& left = columns.bySite[first];
  if (second < 0) {
    for (const auto& [j, terms] : left) {
      Tangents t{};
      addSiteTangents(t, terms, a, p, w, grad);
      add(j, t);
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
    add(j, t);
  }
}

template <class Args, class AddPeak>
void sumDerivatives(const Args& a, int npts,
                    std::span<PDFDerivativeColumn> columns, PairSumState& state,
                    const AddPeak& addPeak, bool vectorGaussian = false) {
  auto& index = state.derivatives;
  long long count = pairCount(a.g);
  if (!count || !npts || columns.empty()) return;
  int workers = workerCount(count);
  // Slice site sets that touch a substantial fraction of a worker's
  // share of the pairs. In a serial pass, visit a lone sparse column
  // by site and share the geometry for a request of several columns.
  // Allow different workers to update both ends of a row without
  // sharing a cache line with another row.
  const size_t rowSize = size_t(npts) + 64 / sizeof(double);
  const size_t partialLimit = (32u << 20) / rowSize;
  const int sites = a.g.cntsites;
  const bool fits =
    workers == 1 || columns.size() <= partialLimit / (workers - 1);
  int maxSites = sites;
  if (workers == 1)
    maxSites = columns.size() == 1 ? sites / 2 : 0;
  else if (fits)
    maxSites = sites / workers / 4;
  ColumnGroups columnsBySite(columns, maxSites, sites);
  std::vector<const ColumnGroups::SiteGroups::value_type*> local;
  for (const auto& group : columnsBySite.local) local.push_back(&group);
  if (a.g.translations && !local.empty()) index.update(a.g);
  // An isolated site has no neighboring tasks to keep other workers
  // busy. Slice its two indexed ranges without scanning unrelated pairs.
  int solo = -1;
  if (a.g.translations && workers > 1 && columnsBySite.global.items.empty() &&
      local.size() == 1 && local.front()->first.size() == 1) {
    const int site = local.front()->first.front();
    const auto size = (index.first[site + 1] - index.first[site]) +
                      (index.second[site + 1] - index.second[site]);
    const auto perWorker =
      std::max<size_t>(512, 2048 / local.front()->second.items.size());
    if (size >= 2 * perWorker) {
      solo = site;
      count = size;
      workers = int(std::min<size_t>(workers, size / perWorker));
    }
  }
  const auto& global = solo >= 0 ? local.front()->second : columnsBySite.global;
  if (solo >= 0) local.clear();
  // Worker zero writes to the result. Limit the other rows to 256 MiB,
  // even when all columns have lattice or width terms.
  if (!global.items.empty())
    workers = std::min(workers, 1 + int(partialLimit / global.items.size()));
  else
    workers = std::min(workers, int(local.size()));
  // With one SIMD Gaussian row, launching more than 16 workers only
  // pays off for longer slices. Keep the usual limit for costly windows.
  if (vectorGaussian && workers > 16 && columns.size() == 1 &&
      !global.common.empty())
    workers = std::min(workers, std::max(16, workerCount(count / 3)));
  if (solo < 0 && workers > 1 && local.empty() && global.common.empty()) {
    // Estimate the active fraction from the number of site columns.
    // Each site occurs at either end. Allow for skew and give the
    // more expensive Debye windows twice the parallelism.
    long long terms = 0;
    for (const auto& site : global.bySite) terms += site.size();
    constexpr int factor = std::is_same_v<Args, DebyePairSumArgs> ? 8 : 4;
    const auto busy = std::min<long long>(sites, factor * terms);
    workers = int((workers * busy + sites - 1) / sites);
  }
  const size_t ncols = global.items.size();
  state.derivativeBuffer.prepare(ncols ? workers : 0, npts);
  auto& partial = state.derivativeBuffer.workers;
  std::atomic<size_t> next{0};
  runWorkers(workers, [&](int worker) {
    // Reserve a fraction of one slice to avoid growing the hash table
    // repeatedly for common shells. Distinct peaks use only the sample.
    PeakTable table(std::min<long long>(4096, count / workers / 8 + 1));
    // One worker owns a site set. Internal pairs are visited from their
    // first end only. An image of the same site is already counted twice.
    std::vector<int> member;
    for (;;) {
      const auto i = next.fetch_add(1, std::memory_order_relaxed);
      if (i >= local.size()) break;
      const auto& [sites, list] = *local[i];
      table.start(list.items.size());
      auto output = [&](size_t j) { return list.items[j]->row; };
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
          groupTangents<false>(a, list, k, cluster, table, output, j, other);
          table.finishPair(output, addPeak);
          if (++batch % GROUP_BATCH == 0) table.flush(output, addPeak);
        });
      }
      if (sites.size() > 1)
        for (int site : sites) member[site] = -1;
      table.flush(output, addPeak);
    }

    if (global.items.empty()) return;
    table.start(global.items.size());
    auto& sums = partial[worker];
    // Worker zero adds to the result. Other workers initialize only
    // the rows they touch and keep the pointers for subsequent peaks.
    std::vector<double*> outputs(ncols);
    if (worker) {
      sums.resize(ncols);
      for (auto& row : sums) row.clear();
    } else {
      for (size_t j = 0; j < ncols; ++j) outputs[j] = global.items[j]->row;
    }
    auto output = [&](size_t j) {
      if (!outputs[j]) {
        sums[j].resize(rowSize);
        outputs[j] = sums[j].data();
      }
      return outputs[j];
    };
    // Each worker owns one contiguous slice of the list.
    const auto stride = count / workers, rest = count % workers;
    const auto first = worker * stride + std::min<long long>(worker, rest);
    const auto last = first + stride + (worker < rest);
    for (auto begin = first; begin < last; begin += GROUP_BATCH) {
      const auto end = std::min(begin + GROUP_BATCH, last);
      if (solo >= 0) {
        const auto nfirst = index.first[solo + 1] - index.first[solo];
        for (size_t k = begin; k < size_t(end); ++k) {
          const auto at = k < nfirst
                            ? index.first[solo] + k
                            : index.reverse[index.second[solo] + k - nfirst];
          groupTangents<false>(a, global, at, {}, table, output, 0);
          table.finishPair(output, addPeak);
        }
      } else {
        auto cluster =
          a.g.translations ? ClusterPair{} : ClusterPair::at(begin);
        for (auto k = begin; k < end; ++k) {
          groupTangents<true>(a, global, k, cluster, table, output);
          if (!a.g.translations) cluster.next();
          table.finishPair(output, addPeak);
        }
      }
      table.flush(output, addPeak);
    }
  });
  // The workers that transform the rows can reduce them first. Repeated
  // columns start with a copy of slice zero and read the same partials.
  auto slices = [&](const PDFDerivativeColumn* c) -> auto& {
    return columns[c - columns.data()].partials;
  };
  for (size_t j = 0; j < global.items.size(); ++j) {
    auto& dest = slices(global.items[j]);
    dest.reserve(workers - 1);
    for (int w = 1; w < workers; ++w) {
      const auto& row = partial[w][j];
      if (!row.empty()) dest.push_back(row.data());
    }
  }
  for (auto [to, from] : columnsBySite.repeats) slices(to) = slices(from);
  columnsBySite.copyRepeats(npts);
}

}  // namespace

void pdfDerivativeSum(PDFPairSumArgs& a, std::span<PDFDerivativeColumn> columns,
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
  auto peak = [&](const Peak& g, std::span<DerivativeRow> rows) {
    addGaussianPeak(a, window, g, rows);
  };
  sumDerivatives(a, a.npts, columns, state, peak,
                 window != scalarCalculationKernel().gaussianPolyWindow);
}

void debyeDerivativeSum(DebyePairSumArgs& a,
                        std::span<PDFDerivativeColumn> columns,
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
  auto peak = [&](Peak g, std::span<DerivativeRow> rows) {
    g.width = fwhmToSigma(g.width);
    auto sum = debyeSumArgs(a, nullptr, g, 1.0);
    // Only the occupancy derivative survives at an empty end. Its cutoff
    // is the one for unit occupancy, common to this whole type pair.
    const bool empty = sum.occ0 == 0.0 || sum.occ1 == 0.0;
    if (sum.occ0 == 0.0) sum.occ0 = 1.0;
    if (sum.occ1 == 0.0) sum.occ1 = 1.0;
    int n = 0;
    for (auto [out, sd, sw, sa] : rows) {
      if (empty) {
        if (sa != 0.0) rows[n++] = {out, sa, 0.0, 0.0};
      } else {
        rows[n++] = {out, sa - sd / g.dist, sd,
                     -sum.dwsigma * sw / PAIR_SIGMA_TO_FWHM};
      }
    }
    if (n) debye({sum, rows.data(), n});
  };
  sumDerivatives(a, a.nq, columns, state, peak);
}

}  // namespace kernels
}  // namespace srreal
}  // namespace diffpy
