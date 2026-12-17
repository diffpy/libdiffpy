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
#include <cassert>
#include <map>
#include <numbers>
#include <numeric>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>

#include <diffpy/srreal/PairQuantity.hpp>
#include <diffpy/srreal/kernels/PairDerivatives.hpp>
#include <diffpy/srreal/kernels/PairTable.hpp>

namespace diffpy {
namespace srreal {
namespace kernels {

namespace {

/// Distance and width in the units of the width model. The type pair and
/// multiplicity distinguish Debye terms with different precision cutoffs.
struct Peak {
  double dist, width;
  std::int64_t tag;
  unsigned weight;
};

// Each distinct peak has one dense block in column order. In streaming
// mode only the rows for the current pair are present.
struct PeakTable {
  struct Block {
    WidthGradient gradient;
    size_t offset;
  };

  PairGroupsT<Block> groups;
  std::vector<Tangent> blocks;
  std::vector<DerivativeRow> rows;

  Block& open(double dist, double msd, std::int64_t tag, unsigned weight,
              size_t columns, const auto& gradient) {
    auto [peak, inserted] = groups.findOrAdd(dist, msd, tag, weight);
    if (inserted) {
      peak.gradient = gradient();
      peak.offset = blocks.size();
      blocks.resize(peak.offset + columns);
    }
    return peak;
  }

  void collect(size_t j, const Tangent& t, const auto& output) {
    if (t.nonzero()) rows.push_back({output(j), t.dd, t.dw, t.da});
  }

  void render(const Peak& peak, const auto& addPeak) {
    if (!rows.empty()) addPeak(peak, std::span(rows));
    rows.clear();
  }

  void flush(size_t columns, const auto& output, const auto& addPeak) {
    for (const auto& g : groups.groups()) {
      for (size_t j = 0; j < columns; ++j)
        collect(j, blocks[g.scale.offset + j], output);
      render({g.dist, g.scale.gradient.width, g.tag, g.weight}, addPeak);
    }
    groups.clear();
    blocks.clear();
  }
};

using Term = PDFDerivativeTerm;
using Terms = std::span<const Term>;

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

void PDFDerivativeOutput::reduce(size_t npts) {
  for (const auto& partial : partials)
    for (size_t i = 0; i < npts; ++i) row[i] += partial[i];
  partials.clear();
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

/// Columns that visit the same pairs. Common columns touch every pair.
struct Columns {
  struct Item {
    const PDFDerivativeColumn& input;
    PDFDerivativeOutput& output;
  };
  struct Site {
    size_t column;
    Terms terms;
  };
  struct Common {
    size_t column;
    std::vector<Terms> bySite;
  };
  std::vector<Item> items;
  std::map<int, std::vector<Site>> bySite;
  std::vector<Common> common;
  bool moving = false, tensors = false;
  bool occupancyOnly = true, widthParameters = false;

  PDFDerivativeOutput* add(const PDFDerivativeColumn& c,
                           PDFDerivativeOutput& out) {
    for (const auto& [input, output] : items)
      if (input.terms == c.terms && input.lattice == c.lattice &&
          input.widths == c.widths)
        return &output;
    items.push_back({c, out});
    return nullptr;
  }

  void index(size_t j, size_t siteCount, int nsites) {
    const auto& c = items[j].input;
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
      common.push_back({j, std::vector<Terms>(c.terms.empty() ? 0 : nsites)});
    }
    Terms rest = c.terms;
    while (!rest.empty()) {
      const int site = rest.front().site;
      const auto end = std::ranges::find_if(
        rest, [site](const Term& t) { return t.site != site; });
      Terms terms(rest.begin(), end);
      rest = {end, rest.end()};
      if (dense)
        common.back().bySite[site] = terms;
      else
        bySite[site].push_back({j, terms});
    }
  }
};

/// Collect repeated columns and partition the rest by site set.
struct ColumnGroups {
  using SiteGroups = std::map<std::vector<int>, Columns>;
  SiteGroups local;
  Columns global;
  std::vector<std::pair<PDFDerivativeOutput*, PDFDerivativeOutput*>> repeats;

  ColumnGroups(std::span<const PDFDerivativeColumn> columns,
               std::span<PDFDerivativeOutput> outputs, size_t maxSites,
               int cpuSites = 0) {
    assert(columns.size() == outputs.size());
    for (size_t i = 0; i < columns.size(); ++i) {
      const auto& c = columns[i];
      std::vector<int> sites;
      for (const auto& t : c.terms)
        if (sites.empty() || sites.back() != t.site) sites.push_back(t.site);
      const bool shared = c.shared(sites.size(), maxSites);
      auto& group = shared ? global : local[sites];
      if (auto* source = group.add(c, outputs[i]))
        repeats.emplace_back(&outputs[i], source);
      else if (cpuSites)
        group.index(group.items.size() - 1, sites.size(), cpuSites);
    }
  }

  void copyRepeats(int npts) const {
    for (auto [to, from] : repeats) {
      // Reduce the source once before its copies transform independently.
      from->reduce(npts);
      std::copy_n(from->row, npts, to->row);
    }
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

  void add(const PDFDerivativeColumn& c, double* row,
           std::span<const int> group, int nsites) {
    auto& item = items.back();
    const unsigned bit = 1u << item.columns++;
    maxcolumns = std::max(maxcolumns, item.columns);
    rows.push_back(row);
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
                          std::span<PDFDerivativeOutput> outputs,
                          PDFDerivativeIndex& index, const Sum& sum) {
  const auto count = pairCount(g);
  if (!count || !npts) return;
  // Visit a few sites directly. Spread larger sets over slices.
  ColumnGroups groups(columns, outputs, maxSites);
  DerivativeIndex ranges{};
  if (g.translations && !groups.local.empty()) {
    index.update(g);
    ranges = {index.first.data(), index.second.data(), index.reverse.data()};
  }
  // Fix the partition even for a request of just one all-pairs column.
  // Twelve quadratics and a peak per lane fit in 48 KiB per block.
  constexpr int capacity = DERIVATIVE_COLUMNS;
  const int rowLimit = std::clamp(
    int(DEVICE_RESULT_BYTES / sizeof(double)) / npts, 1, DEVICE_ROW_LIMIT);
  const int partialLimit =
    std::max(1, int(DEVICE_PARTIAL_BYTES / sizeof(double)) / npts);
  const int slices = int(std::min<long long>(
    (count + (DEVICE_SLICE_PAIRS - 1)) / DEVICE_SLICE_PAIRS,
    std::clamp(partialLimit / capacity, 1, DEVICE_SLICE_LIMIT)));
  FlatColumns batch;
  auto append = [&](std::span<const int> sites, const Columns& list) {
    const bool global = sites.empty();
    const int nsites = global ? g.cntsites : int(sites.size());
    const int limit =
      global ? std::min({capacity, rowLimit, partialLimit / slices}) : rowLimit;
    bool newItem = true;
    for (const auto& [c, output] : list.items) {
      // Bound metadata too, allowing at least one column of any size.
      if (!batch.rows.empty() &&
          (int(batch.rows.size()) == limit ||
           batch.terms.size() + c.terms.size() > DEVICE_ENTRY_LIMIT ||
           batch.starts.size() + nsites + 1 > DEVICE_ENTRY_LIMIT)) {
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
      batch.add(c, output.row, sites, nsites);
    }
  };
  for (const auto& [sites, list] : groups.local) append(sites, list);
  batch.flush(ranges, 1, sum);
  append({}, groups.global);
  batch.flush({}, slices, sum);
  groups.copyRepeats(npts);
}

using SiteColumns = std::span<const Columns::Site>;

template <bool Merge, class Args>
void groupTangents(const Args& a, const Columns& columns,
                   std::span<const SiteColumns> bySite, long long k,
                   ClusterPair cluster, PeakTable& table, const auto& output,
                   const auto& addPeak) {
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
  auto* peak = Merge ? &table.open(p.dist, msd, tag, weight,
                                   columns.items.size(), gradient)
                     : nullptr;
  const auto w = Merge ? peak->gradient : gradient();
  if constexpr (!debye) {
    if (w.width <= 0.0) return;
    scale = a.sfsite[p.site0] * a.sfsite[p.site1] * p.weight;
  }
  auto add = [&](size_t j, Tangent t) {
    if constexpr (!debye) t = {scale * t.dd, scale * t.dw, p.weight * t.da};
    if constexpr (Merge)
      table.blocks[peak->offset + j] += t;
    else
      table.collect(j, t, output);
  };
  const auto grad = pairGradients(a.g, p, w, columns.moving, columns.tensors);
  const auto factors = [&] {
    if constexpr (debye)
      return DebyeOccupancies{a.typeofsite, a.occupancy};
    else
      return a.sfsite;
  }();
  auto addSite = [&](Tangent& t, Terms terms) {
    addSiteTangents(t, a.g, p, grad, factors, terms.data(), 0, terms.size());
  };
  for (const auto& [j, terms] : columns.common) {
    const auto& c = columns.items[j].input;
    Tangent t{};
    if (c.lattice) t = latticeTangent(p, grad, c.lattice->data().data());
    t.dw = widthTangent(w, c.widths.data(), c.widths.size(), t.dw);
    if (!terms.empty()) {
      addSite(t, terms[p.site0]);
      if (p.site1 != p.site0) addSite(t, terms[p.site1]);
    }
    add(j, t);
  }
  if (!columns.bySite.empty()) {
    // Merge the two lists in column order. A self image contributes at
    // both ends in a single call to addSiteTangents.
    const auto left = bySite[p.site0];
    const auto right = p.site0 == p.site1 ? SiteColumns{} : bySite[p.site1];
    size_t l = 0, r = 0;
    while (l < left.size() || r < right.size()) {
      const size_t end = columns.items.size();
      const size_t jl = l < left.size() ? left[l].column : end;
      const size_t jr = r < right.size() ? right[r].column : end;
      Tangent t{};
      if (jl <= jr) addSite(t, left[l++].terms);
      if (jr <= jl) addSite(t, right[r++].terms);
      add(std::min(jl, jr), t);
    }
  }
  if constexpr (!Merge) table.render({p.dist, w.width, tag, weight}, addPeak);
}

// The full list or one end of a site's pairs, in work-list coordinates.
struct Segment {
  long long first, last;
  int site;
  bool second;

  void visit(const PairGeometryArgs& g, const PDFDerivativeIndex& index,
             DerivativeShare share, std::span<const SiteColumns> bySite,
             const auto& sum) const {
    const auto lo = std::max(share.first, first) - first;
    const auto hi = std::min(share.last, last) - first;
    if (lo >= hi) return;
    // The full cluster traverses the triangle in row order. A site
    // traverses just its row and the column below it.
    const bool triangle = !g.translations && site < 0;
    auto cluster = triangle ? ClusterPair::at(lo) : ClusterPair{};
    for (auto i = lo; i < hi; ++i) {
      long long k = i;
      if (site >= 0) {
        if (g.translations)
          k = second ? index.reverse[index.second[site] + i]
                     : index.first[site] + i;
        else
          cluster = second ? ClusterPair{site + 1 + int(i), site}
                           : ClusterPair{site, int(i)};
        // Internal pairs already contribute from their first end.
        if (second) {
          const int anchor = g.translations ? g.pairsite0[k] : cluster.site0;
          if (!bySite[anchor].empty()) continue;
        }
      }
      sum(k, cluster);
      if (triangle) cluster.next();
    }
  }
};

struct Group {
  const Columns& columns;
  std::vector<Segment> segments;
};

struct PartialRows {
  const Columns* group = nullptr;
  std::vector<std::vector<double>> rows;
};

template <class Args, class AddPeak>
void sumDerivatives(const Args& a, int npts,
                    std::span<const PDFDerivativeColumn> columns,
                    std::span<PDFDerivativeOutput> outputs, PairSumState& state,
                    bool merge, double peaks, const AddPeak& addPeak) {
  const auto& g = a.g;
  const auto count = pairCount(g);
  if (!count || !npts || columns.empty()) return;
  const auto limit = localSiteLimit(g.cntsites, columns.size(), merge);
  ColumnGroups groups(columns, outputs, limit, g.cntsites);
  auto& index = state.derivatives;
  std::vector<Group> list;
  long long items = 0;
  size_t widest = 0;
  double work = 0;
  // Each site contributes its first range followed by its reverse range.
  // Both ranges count toward the share even when a pair is internal.
  auto append = [&](const Columns& group) {
    const auto start = items;
    Group entry{group, {}};
    auto segment = [&](long long n, int site, bool second) {
      if (n) entry.segments.push_back({items, items + n, site, second});
      items += n;
    };
    if (!group.common.empty() || group.bySite.size() == size_t(g.cntsites)) {
      segment(count, -1, false);
    } else {
      if (g.translations) index.update(g);
      for (const auto& [site, terms] : group.bySite) {
        if (g.translations) {
          segment(index.first[site + 1] - index.first[site], site, false);
          segment(index.second[site + 1] - index.second[site], site, true);
        } else {
          segment(site, site, false);
          segment(g.cntsites - site - 1, site, true);
        }
      }
    }
    if (items == start) return;
    list.push_back(std::move(entry));
    widest = std::max(widest, group.items.size());
    work += pairWork(items - start, group.items.size(), merge, peaks);
  };
  if (!groups.global.items.empty()) append(groups.global);
  for (const auto& [sites, group] : groups.local) append(group);
  if (!items) return;

  const int workers = derivativeWorkers(
    work, std::thread::hardware_concurrency(),
    std::min<size_t>(items, partialWorkerLimit(npts, widest)));
  std::vector<PartialRows> partials(workers);
  // Specialize the pair loop so each worker uses just one peak mode.
  auto run = [&]<bool Merge>(std::bool_constant<Merge>, int worker) {
    const auto share = derivativeShare(items, workers, worker);
    auto& partial = partials[worker];
    PeakTable table;
    std::vector<SiteColumns> bySite(g.cntsites);
    std::vector<double*> rows;
    for (const auto& [group, segments] : list) {
      const auto first = segments.front().first;
      if (first >= share.last) break;
      if (segments.back().last <= share.first) continue;
      const auto width = group.items.size();
      rows.assign(width, nullptr);
      if (share.owns(first)) {
        for (size_t j = 0; j < width; ++j) rows[j] = group.items[j].output.row;
      } else {
        partial.group = &group;
        partial.rows.resize(width);
      }
      auto output = [&](size_t j) {
        if (!rows[j]) {
          partial.rows[j].resize(npts);
          rows[j] = partial.rows[j].data();
        }
        return rows[j];
      };
      // Index just this group's site lists for constant-time endpoint lookups.
      for (const auto& [site, terms] : group.bySite) bySite[site] = terms;
      long long batch = 0;
      auto sum = [&](long long k, ClusterPair cluster) {
        groupTangents<Merge>(a, group, bySite, k, cluster, table, output,
                             addPeak);
        if constexpr (Merge) {
          if (++batch == GROUP_BATCH || table.blocks.size() >= GROUP_BATCH) {
            table.flush(width, output, addPeak);
            batch = 0;
          }
        }
      };
      for (const auto& segment : segments)
        segment.visit(g, index, share, bySite, sum);
      if constexpr (Merge) table.flush(width, output, addPeak);
      for (const auto& [site, terms] : group.bySite) bySite[site] = {};
    }
  };
  if (merge)
    runWorkers(workers, [&](int i) { run(std::true_type{}, i); });
  else
    runWorkers(workers, [&](int i) { run(std::false_type{}, i); });
  // Publish partials only after all workers succeed, in summation order.
  for (auto& [group, rows] : partials)
    for (size_t j = 0; j < rows.size(); ++j)
      if (!rows[j].empty())
        group->items[j].output.partials.push_back(std::move(rows[j]));
  groups.copyRepeats(npts);
}

}  // namespace

void pdfDerivativeSum(PDFPairSumArgs& a,
                      std::span<const PDFDerivativeColumn> columns,
                      std::span<PDFDerivativeOutput> outputs,
                      PairSumState& state, bool merge, double peaks) {
  const auto& kernel = pairSumKernel(a.mask != nullptr);
  if (kernel.pdfDerivativeSum) {
    a.workspace = state.workspaceFor(kernel);
    const int maxSites = std::clamp(a.g.cntsites / DEVICE_PDF_SITE_DIVISOR,
                                    DEVICE_MIN_SITES, DEVICE_PDF_MAX_SITES);
    sumDeviceDerivatives(
      a.g, a.npts, maxSites, columns, outputs, state.derivatives,
      [&](const DerivativeBatch& batch) { kernel.pdfDerivativeSum(a, batch); });
    return;
  }
  const auto window = kernel.gaussianPolyWindow;
  auto peak = [&](const Peak& g, std::span<DerivativeRow> rows) {
    addGaussianPeak(a, window, g, rows);
  };
  sumDerivatives(a, a.npts, columns, outputs, state, merge, peaks, peak);
}

void debyeDerivativeSum(DebyePairSumArgs& a,
                        std::span<const PDFDerivativeColumn> columns,
                        std::span<PDFDerivativeOutput> outputs,
                        PairSumState& state, bool merge, double peaks) {
  const auto& kernel = pairSumKernel(a.mask != nullptr);
  if (kernel.debyeDerivativeSum) {
    a.workspace = state.workspaceFor(kernel);
    const int sites = a.g.cntsites;
    if (!sites) return;
    // One thread walks the group's pairs for each Q point. Limit both
    // the fraction of sites in a group and its estimated pair count.
    const auto pairsPerSite = std::max(1LL, 2 * pairCount(a.g) / sites);
    const int maxSites = std::max(
      DEVICE_MIN_SITES, std::min(sites / DEVICE_DEBYE_SITE_DIVISOR,
                                 int(DEVICE_DEBYE_PAIR_LIMIT / pairsPerSite)));
    sumDeviceDerivatives(a.g, a.nq, maxSites, columns, outputs,
                         state.derivatives, [&](const DerivativeBatch& batch) {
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
  sumDerivatives(a, a.nq, columns, outputs, state, merge, peaks, peak);
}

}  // namespace kernels
}  // namespace srreal
}  // namespace diffpy
