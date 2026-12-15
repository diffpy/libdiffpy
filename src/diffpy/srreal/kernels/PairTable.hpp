/*****************************************************************************
 *
 * libdiffpy         Complex Modeling Initiative
 *                   (c) 2026 The Trustees of Columbia University
 *                   in the City of New York.  All rights reserved.
 *
 * See AUTHORS.rst for a list of people who contributed.
 * See LICENSE.rst for license information.
 *
 ******************************************************************************
 *
 * class PairTable -- all pairs of a structure for a sum over them
 * class PairGroups -- pairs that add the same peak
 *
 * Internal header, not installed.
 *
 * PairTable remembers the pairs of a periodic structure and only updates
 * their distances while the structure stays close to that of the search,
 * as in a refinement.  PairGroups merges pairs of the same distance and
 * width, so that each kind of peak is added once.
 *
 *****************************************************************************/

#ifndef KERNELS_PAIRTABLE_HPP_INCLUDED
#define KERNELS_PAIRTABLE_HPP_INCLUDED

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <utility>
#include <vector>

#include <diffpy/Export.hpp>
#include <diffpy/srreal/R3linalg.hpp>
#include <diffpy/srreal/forwardtypes.hpp>
#include <diffpy/srreal/kernels/PairGeometry.hpp>

namespace diffpy {
namespace srreal {

class Lattice;
class PeriodicStructureAdapter;
class PeakWidthModel;
class PeakProfile;

namespace kernels {

// Exported for the unit tests.
class DLL_EXPORT PairTable {
 public:
  /// True when the table can give the pairs of the structure.  These are
  /// the structures of the classes AtomicStructureAdapter,
  /// PeriodicStructureAdapter and CrystalStructureAdapter, not of classes
  /// derived from them, also within the nometa and nosymmetry wrappers.
  static bool supports(const StructureAdapter& stru);
  /// Compare the sites in order, including lattice and symmetry.
  static bool matches(const StructureAdapter&, const StructureAdapter&);
  /// Whether the table expands sites into symmetry-equivalent positions.
  static bool usesSymmetry(const StructureAdapter& stru);
  /// Lattice of the periodic source even under nosymmetry, null for a cluster.
  static const Lattice* sourceLattice(const StructureAdapter& stru);

  /// Number of searches for the pairs of periodic structures so far.
  int countSearches() const { return msearches; }

  /// The geometry for a kernel that adds all pairs of the structure in
  /// the range.  Its arrays are those of this table, they are valid until
  /// the next call.
  PairGeometryArgs geometryArgs(const StructureAdapter& stru, double rmin,
                                double rmax);

 private:
  /// Sources of the sites and lattice translations.
  struct View {
    /// The structure within any nometa and nosymmetry wrappers.
    const StructureAdapter* source;
    /// The outermost nosymmetry wrapper or null.  Its pairs are those of
    /// the sites alone, without symmetry positions and lattice
    /// translations.
    const StructureAdapter* cluster;
    /// The source when it has a lattice, also for a cluster of its sites.
    const PeriodicStructureAdapter* periodic;
    /// True for the pairs of symmetry positions and lattice translations.
    bool hasTranslations() const { return periodic && !cluster; }
    /// The structure whose sites are those of the pairs.
    const StructureAdapter& sites() const {
      return cluster ? *cluster : *source;
    }
  };
  static View view(const StructureAdapter& stru);

  /// Contiguous storage for the arrays read by both CPU and CUDA kernels.
  struct Geometry {
    std::vector<double> pos, posuij, siteuij, trans;
    std::array<std::uint64_t, 9> transbase{};
    std::vector<unsigned char> anisotropy;
    std::vector<int> multiplicity;
  };

  /// Positions and displacement tensors of a periodic structure as its
  /// bond generator has them.
  struct Cell {
    /// Positions of site i are [sitebegin[i], sitebegin[i + 1]), the anchor
    /// of the site is the first one.
    std::vector<int> sitebegin;
    std::vector<R3::Vector> pos;
    std::vector<R3::Matrix> uij;
  };

  // methods
  void preparePeriodic(const PeriodicStructureAdapter& stru, double rmin,
                       double rmax);
  static void fillCell(const PeriodicStructureAdapter& stru, Cell& cell);
  bool hasPairsFor(const PeriodicStructureAdapter& stru, const Cell& cell,
                   double rmin, double rmax) const;
  void searchPairs(const PeriodicStructureAdapter& stru, const Cell& cell,
                   double rmin, double rmax);

  // data
  Cell mcell;
  // Pairs of a periodic structure and what they were searched for.
  /// Positions and lattice basis at the search.
  std::vector<int> msitebegin0;
  std::vector<R3::Vector> mpos0;
  R3::Matrix mbase0;
  /// Range of the distances at the search.
  double mrlo0 = 0.0;
  double mrhi0 = -1.0;
  /// Lattice translations of the pairs in lattice coordinates.
  std::vector<std::array<int, 3>> mmno;
  /// Anchor site, position of the other site and lattice translation of
  /// each pair, ordered by the anchor site.
  std::vector<int> mpairsite0;
  std::vector<int> mpairpos;
  std::vector<int> mpairtrans;
  int msearches = 0;
  // work arrays
  std::vector<int> mpossite;
  Geometry mgeometry;
};

// Bound the number of pairs grouped before running the windows.
constexpr long long GROUP_BATCH = 65536;
int workerCount(long long pairs);
void runWorkers(int nworkers, const std::function<void(int)>& run);

/// Sums of the scales of the pairs that have the same distance and width.
///
/// Even adjacent floating-point values can straddle a peak or Debye cutoff.
template <class Scale>
class PairGroupsT {
 public:
  struct Group {
    double dist;
    double width;
    /// Tells apart pairs that the distance and the width do not, for
    /// example by their scattering factors.
    std::int64_t tag;
    /// Sum of the scales of the pairs.
    Scale scale;
    /// Multiplicity scale of a single Debye pair, before its precision cutoff.
    unsigned weight;
  };

  PairGroupsT() = default;
  explicit PairGroupsT(std::size_t capacity)
      : mslots(std::bit_ceil(2 * capacity), -1) {
    mgroups.reserve(capacity);
  }

  void clear() {
    mgroups.clear();
    mslots.assign(mslots.size(), -1);
  }

  void add(double dist, double width, std::int64_t tag, Scale scale,
           unsigned weight = 1) {
    auto [sum, inserted] = findOrAdd(dist, width, tag, weight);
    if (inserted)
      sum = scale;
    else
      sum += scale;
  }

  /// Return the accumulator and whether this pair starts a group.
  /// Derivatives use the projected displacement as the width key so
  /// they can compute the width and its gradient once per group.
  std::pair<Scale&, bool> findOrAdd(double dist, double width, std::int64_t tag,
                                    unsigned weight = 1) {
    const std::uint64_t kd = key(dist);
    const std::uint64_t kw = key(width);
    if (2 * (mgroups.size() + 1) > mslots.size()) this->grow();
    const std::size_t mask = mslots.size() - 1;
    std::size_t i = hash(kd, kw, tag, weight) & mask;
    for (;; i = (i + 1) & mask) {
      const int g = mslots[i];
      if (g < 0) break;
      Group& group = mgroups[g];
      if (key(group.dist) == kd && key(group.width) == kw && group.tag == tag &&
          group.weight == weight) {
        return {group.scale, false};
      }
    }
    mslots[i] = int(mgroups.size());
    mgroups.push_back({dist, width, tag, {}, weight});
    return {mgroups.back().scale, true};
  }

  const std::vector<Group>& groups() const { return mgroups; }

 private:
  static std::uint64_t key(double x) { return std::bit_cast<std::uint64_t>(x); }

  static std::size_t hash(std::uint64_t kd, std::uint64_t kw, std::int64_t tag,
                          unsigned weight) {
    std::uint64_t h = kd * 0x9e3779b97f4a7c15ull;
    h ^= (h >> 29) ^ (kw * 0xbf58476d1ce4e5b9ull);
    h ^= (h >> 31) ^ (std::uint64_t(tag) * 0x94d049bb133111ebull);
    return std::size_t((h ^ (h >> 32)) + weight);
  }

  void grow() {
    const std::size_t n = std::max<std::size_t>(1024, 2 * mslots.size());
    mslots.assign(n, -1);
    const std::size_t mask = n - 1;
    for (std::size_t g = 0; g < mgroups.size(); ++g) {
      const Group& group = mgroups[g];
      std::size_t i =
        hash(key(group.dist), key(group.width), group.tag, group.weight) & mask;
      while (mslots[i] >= 0) i = (i + 1) & mask;
      mslots[i] = int(g);
    }
  }

  std::vector<Group> mgroups;
  /// Open addressing table of the group indices, -1 for a free slot.
  std::vector<int> mslots;
};

using PairGroups = PairGroupsT<double>;

/// Group at the precision cutoff of one pair, both for values and tangents.
template <class Scale>
void groupDebyePair(const DebyePairSumArgs& a, PairGroupsT<Scale>& groups,
                    const Pair& p, double width, Scale scale) {
  const int t0 = a.typeofsite[p.site0], t1 = a.typeofsite[p.site1];
  const auto typepair = std::int64_t(t0) * a.ntypes + t1;
  groups.add(p.dist, fwhmToSigma(width), typepair, scale, p.weight);
}

inline DebyeSumArgs debyeSumArgs(const DebyePairSumArgs& a, double* out,
                                 const auto& g, double count) {
  const int t0 = int(g.tag / a.ntypes), t1 = int(g.tag % a.ntypes);
  return {out,
          a.kqlo,
          a.kqhi,
          a.qstep,
          g.dist,
          g.width,
          double(g.weight),
          a.prec,
          a.sf + std::size_t(a.curve[t0]) * a.nq,
          a.sf + std::size_t(a.curve[t1]) * a.nq,
          count,
          a.occupancy[t0],
          a.occupancy[t1]};
}

/// Peak width of the built-in models from the values of a bond.
bool assignPairWidth(PairWidthArgs&, const PeakWidthModel&);

/// Add a peak with the bounds and values supplied by the profile.
void addProfilePeak(const PeakProfile&, double* out, int npts, int rlosteps,
                    double rstep, double dist, double fwhm, double scale);

/// Pair ranges by site. For periodic structures only the first end is
/// already in site order. The second range indexes the list via reverse.
struct PDFDerivativeIndex {
  void update(const PairGeometryArgs&);
  std::vector<std::size_t> first, second, reverse;
  int version = -1;
};

/// Storage for partial derivative rows. Each worker initializes the rows
/// it touches before adding to them.
struct DerivativeBuffer {
  using Rows = std::vector<std::vector<double>>;
  std::vector<Rows> workers;
  int length = 0;

  void prepare(int count, int npts) {
    if (length != npts) workers.clear();
    length = npts;
    workers.resize(count);
  }

  // Reuse small buffers without retaining a wide request's allocations
  // for the life of the calculator. Capacity includes padding and unused space.
  void trim(std::size_t maxBytes) {
    std::size_t capacity = 0;
    for (const auto& rows : workers)
      for (const auto& row : rows) capacity += row.capacity();
    if (capacity > maxBytes / sizeof(double)) *this = {};
  }
};

/// What a calculator keeps for its sums over all pairs.
struct PairSumState {
  PairTable table;
  PDFDerivativeIndex derivatives;
  DerivativeBuffer derivativeBuffer;
  /// Immutable source for checking derivatives after in-place edits.
  StructureAdapterConstPtr evaluated;
  PairSumWorkspace* workspaceFor(const CalculationKernel& kernel);
  /// Inspect the current workspace without selecting a backend.
  const PairSumWorkspace* workspace() const { return mworkspace.get(); }

 private:
  MakeWorkspace mfactory = nullptr;
  std::unique_ptr<PairSumWorkspace> mworkspace;
};

}  // namespace kernels
}  // namespace srreal
}  // namespace diffpy

#endif  // KERNELS_PAIRTABLE_HPP_INCLUDED
