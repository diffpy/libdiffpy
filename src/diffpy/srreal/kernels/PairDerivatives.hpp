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

#include <algorithm>
#include <cmath>
#include <numbers>
#include <optional>
#include <span>
#include <utility>
#include <vector>

#include <diffpy/srreal/Lattice.hpp>
#include <diffpy/srreal/kernels/PairTable.hpp>
#include <diffpy/srreal/kernels/PairTangents.hpp>

namespace diffpy {
namespace srreal {
namespace kernels {

// CPU groups and worker selection.
constexpr int SITE_DIVISOR = 8;        // Share sets above 1/8 of all sites.
constexpr size_t MERGED_COLUMNS = 16;  // Share requests through this many rows.
constexpr size_t STREAMED_COLUMNS = 128;

constexpr double PEAK_COLUMNS = 512;  // Windows times columns per work unit.
constexpr double TRANSFORM_POINTS = 8192;         // Grid points per work unit.
constexpr size_t PARTIAL_ROW_BYTES = 256u << 20;  // Budget across all workers.

// Host limits for device batches. Always allow one row of any length.
constexpr size_t DEVICE_RESULT_BYTES = 64u << 20;    // Completed rows.
constexpr size_t DEVICE_PARTIAL_BYTES = 192u << 20;  // Rows across slices.
constexpr int DEVICE_ROW_LIMIT = 8192;           // Cap batches on short grids.
constexpr int DEVICE_SLICE_PAIRS = 32;           // Target pairs per slice.
constexpr int DEVICE_SLICE_LIMIT = 1024;         // Bound the final reduction.
constexpr size_t DEVICE_ENTRY_LIMIT = 1u << 20;  // Terms or offsets per batch.
constexpr int DEVICE_MIN_SITES = 2;            // Keep small site sets together.
constexpr int DEVICE_PDF_MAX_SITES = 8;        // Cap direct PDF visits.
constexpr int DEVICE_PDF_SITE_DIVISOR = 256;   // Direct share of PDF sites.
constexpr int DEVICE_DEBYE_SITE_DIVISOR = 64;  // Direct share of Debye sites.
constexpr int DEVICE_DEBYE_PAIR_LIMIT = 131072;  // Pair visits per Q point.

/// Contributions to one row of the derivative sum.
struct PDFDerivativeColumn {
  std::vector<PDFDerivativeTerm> terms;
  std::vector<WidthTerm> widths;
  /// Combined change of the lattice at fixed fractional coordinates.
  std::optional<R3::Matrix> lattice;
  bool allPairs() const { return lattice || !widths.empty(); }
  bool shared(size_t sites, size_t localLimit) const {
    return allPairs() || sites > localLimit;
  }
};

struct PDFDerivativeOutput {
  double* row = nullptr;
  /// Guest contributions in worker order. Each owns one full grid.
  std::vector<std::vector<double>> partials;

  void reduce(size_t npts);
};

void pdfDerivativeSum(PDFPairSumArgs&, std::span<const PDFDerivativeColumn>,
                      std::span<PDFDerivativeOutput>, PairSumState&, bool merge,
                      double peaks);

void debyeDerivativeSum(DebyePairSumArgs&, std::span<const PDFDerivativeColumn>,
                        std::span<PDFDerivativeOutput>, PairSumState&,
                        bool merge, double peaks);

// Without statistics from a full pair sum, assume peaks coincide.
inline bool mergePeaks(double pairs, double peaks) {
  return !pairs || peaks < 0.75 * pairs;
}

// A narrow request shares all its columns, even single-site ones.
inline size_t localSiteLimit(size_t sites, size_t columns, bool merge) {
  return columns <= (merge ? MERGED_COLUMNS : STREAMED_COLUMNS)
           ? 0
           : sites / SITE_DIVISOR;
}

// Streaming renders each pair. For merging, use the full evaluation's
// peak count as an estimate per batch, bounded by the number of visits.
// Without statistics, budget for one window per visit.
inline double pairWork(long long visits, size_t columns, bool merge,
                       double peaks) {
  double windows = visits;
  if (merge && peaks > 0) {
    const auto batches = 1 + (visits - 1) / GROUP_BATCH;
    windows = std::min(windows, batches * peaks);
  }
  return windows * columns / PEAK_COLUMNS;
}

// Launch cost grows with the worker count, while each share shrinks inversely.
inline int derivativeWorkers(double work, unsigned hardware, size_t limit) {
  const auto available = std::min<size_t>(hardware, limit);
  return int(std::clamp(std::round(std::sqrt(work)), 1.0,
                        double(std::max<size_t>(1, available))));
}

// Each worker can start inside at most one group. Its partial rows fit
// even if every worker after the first starts inside the widest group.
inline size_t partialWorkerLimit(size_t npts, size_t widest) {
  return 1 + PARTIAL_ROW_BYTES / sizeof(double) / npts / widest;
}

struct DerivativeShare {
  long long first, last;

  bool owns(long long groupStart) const {
    return first <= groupStart && groupStart < last;
  }
};

inline DerivativeShare derivativeShare(long long count, int workers, int i) {
  // Divide before multiplying so even a large implicit triangle fits.
  const auto stride = count / workers, rest = count % workers;
  const auto first = i * stride + std::min<long long>(i, rest);
  return {first, first + stride + (i < rest)};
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
