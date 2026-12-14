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
 * CUDA calculation kernels, which add all pairs of a structure on a device
 *
 * The device computes the distance and width of every PairTable pair in
 * double precision.  A periodic pair list stays on the device while its
 * neighbor search remains valid.  Each output point is summed in a fixed
 * order: PDF peaks in per-warp rows, Debye terms in blocks of pairs, then
 * the rows or blocks in order.  The mixed kernel evaluates peaks and Debye
 * terms in single precision from arguments reduced in double precision.
 *
 *****************************************************************************/

#include <cuda_runtime.h>

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include <diffpy/srreal/kernels/PairGeometry.hpp>

namespace diffpy {
namespace srreal {
namespace kernels {

namespace {

// Device ----------------------------------------------------------------------

const char* errorDescription(cudaError_t err) {
  // The Windows runtime can return nullptr when the driver is unavailable.
  const char* description = cudaGetErrorString(err);
  return description ? description
                     : "CUDA runtime error (no description available)";
}

void check(cudaError_t err, const char* what) {
  if (err == cudaSuccess) return;
  throw std::runtime_error(std::string("the CUDA device failed in ") + what +
                           " with '" + errorDescription(err) + "'");
}

int currentDevice() {
  int device;
  check(cudaGetDevice(&device), "the current device lookup");
  return device;
}

/// Memory on the device that grows as needed.
template <class T>
class Buffer {
 public:
  Buffer() {}
  Buffer(const Buffer&) = delete;
  Buffer& operator=(const Buffer&) = delete;
  ~Buffer() {
    if (mptr) cudaFree(mptr);
  }

  T* reserve(size_t n) {
    if (n > mcapacity) {
      if (mptr) cudaFree(mptr);
      mptr = nullptr;
      mcapacity = 0;
      void* p = nullptr;
      check(cudaMalloc(&p, n * sizeof(T)), "the allocation of memory");
      mptr = static_cast<T*>(p);
      mcapacity = n;
    }
    return mptr;
  }

  T* upload(const T* src, size_t n) {
    this->reserve(n);
    if (n) {
      check(cudaMemcpy(mptr, src, n * sizeof(T), cudaMemcpyHostToDevice),
            "the copy of data to it");
    }
    return mptr;
  }

  T* zero(size_t n) {
    this->reserve(n);
    if (n) check(cudaMemset(mptr, 0, n * sizeof(T)), "the reset of memory");
    return mptr;
  }

  void download(T* dst, size_t n) const {
    if (n) {
      check(cudaMemcpy(dst, mptr, n * sizeof(T), cudaMemcpyDeviceToHost),
            "the copy of data from it");
    }
  }

  T* get() const { return mptr; }

 private:
  T* mptr = nullptr;
  size_t mcapacity = 0;
};

// Pairs -----------------------------------------------------------------------

/// Maximum pairs in a Debye chunk.
const long long CHUNK = 1LL << 20;
/// Threads of a block.
const int THREADS = 128;
/// Pairs that one thread of the Debye sum adds for its Q point.
const int SUBCHUNK = 1024;

constexpr double FOUR_LN2 = 2.7725887222397811;
constexpr double TWO_PI = 6.2831853071795865;

// Peaks of the PDF
// --------------------------------------------------------------

struct PeakGrid {
  int npts;
  int rlosteps;
  double rstep;
  double height;
  int cropped;
  double halfboundrel;
};

// Keep the original lower grid index as the origin for sampling the peak.
struct PeakWindow {
  int origin, first, last;
  double xlo;

  __device__ double x(int i, double step) const {
    return xlo + (i - origin) * step;
  }
};

__device__ PeakWindow peakWindow(const PeakGrid& grid, double dist,
                                 double fwhm) {
  const double half = grid.halfboundrel * fwhm;
  const int lo =
    gridIndex(dist - half, grid.rstep, grid.rlosteps, 0, grid.npts);
  const int hi =
    gridIndex(dist + half, grid.rstep, grid.rlosteps, 1, grid.npts);
  PeakWindow win{lo, lo, hi, (double(grid.rlosteps) + lo) * grid.rstep - dist};
  if (grid.cropped)
    cropGaussianWindow(win.first, win.last, grid.rlosteps, grid.rstep, dist,
                       fwhm, grid.halfboundrel);
  return win;
}

__device__ double samplePeak(double x, double dist, double fwhm,
                             double amplitude) {
  const double xrel = x / fwhm;
  return amplitude * exp(-FOUR_LN2 * xrel * xrel) * (x / dist + 1.0);
}

constexpr int WARP = 32;
struct Peak {
  PeakWindow win;
  double dist, fwhm, amplitude, invdist, invwidth;
};

__device__ unsigned matchingPeaks(const Peak& pk) {
  const unsigned valid = __ballot_sync(0xffffffffu, pk.fwhm > 0.);
  const unsigned distMask =
    __match_any_sync(0xffffffffu, __double_as_longlong(pk.dist));
  const unsigned widthMask =
    __match_any_sync(0xffffffffu, __double_as_longlong(pk.fwhm));
  return valid & distMask & widthMask;
}

template <class Real>
__device__ Real samplePeak(Real x, Real xr, const Peak& p) {
  const Real correction = x * Real(p.invdist) + Real(1);
  return Real(p.amplitude) * exp(-Real(FOUR_LN2) * xr * xr) * correction;
}

template <class Real>
__device__ Real samplePeak(double x, const Peak& p) {
  return samplePeak(Real(x), Real(x * p.invwidth), p);
}

/// Each warp groups bit-identical distances and widths, adds their weights
/// in lane order, and accumulates the resulting peaks in its own output row.
template <bool Mixed>
__global__ void pdfPeaks(PairGeometryArgs g, PairWidthArgs w,
                         const double* sfsite, PeakGrid grid, long long count,
                         double* rows) {
  __shared__ Peak peaks[THREADS];
  __shared__ double scales[THREADS];
  const int lane = threadIdx.x % WARP;
  const int warp = (blockIdx.x * THREADS + threadIdx.x) / WARP;
  double* row = rows + (size_t)warp * grid.npts;
  Peak* batch = peaks + threadIdx.x - lane;
  double* weights = scales + threadIdx.x - lane;
  for (long long first = (long long)warp * WARP; first < count;
       first += (long long)gridDim.x * THREADS) {
    Peak pk{};
    double scale = 0.;
    if (first + lane < count) {
      const Pair p = pairAt(g, first + lane);
      if (p.ok) {
        pk.dist = p.dist;
        pk.fwhm = widthOf(w, p.dist, p.msd);
        scale = sfsite[p.site0] * sfsite[p.site1] * p.weight;
      }
    }
    const unsigned same = matchingPeaks(pk);
    const bool leader = lane == __ffs(same) - 1;
    unsigned leaders = __ballot_sync(0xffffffffu, leader);
    weights[lane] = scale;
    __syncwarp();
    if (leader) {
      for (unsigned others = same & (same - 1); others; others &= others - 1)
        scale += weights[__ffs(others) - 1];
      pk.win = peakWindow(grid, pk.dist, pk.fwhm);
      pk.invdist = 1.0 / pk.dist;
      pk.invwidth = 1.0 / pk.fwhm;
      pk.amplitude = scale * grid.height / pk.fwhm;
      batch[lane] = pk;
    }
    __syncwarp();
    for (; leaders; leaders &= leaders - 1) {
      const Peak p = batch[__ffs(leaders) - 1];
      const int offset = (lane - p.win.first) & (WARP - 1);
      for (long long i = (long long)p.win.first + offset; i < p.win.last;
           i += WARP) {
        const double x = p.win.x(int(i), grid.rstep);
        // An unresolved peak can have an unrepresentable inverse width.
        if (p.win.last - p.win.first <= 2) {
          row[i] += samplePeak(x, p.dist, p.fwhm, p.amplitude);
        } else {
          using Real = std::conditional_t<Mixed, float, double>;
          row[i] += samplePeak<Real>(x, p);
        }
      }
    }
    __syncwarp();
  }
}

// Pair derivatives ------------------------------------------------------------

struct PairDetail : Pair {
  int pos1;
  double3 r;
  double msd0, msd1;
};

__device__ double component(double3 u, int i) {
  return i == 0 ? u.x : i == 1 ? u.y : u.z;
}

__device__ double tensorPartial(double3 u, int i, bool anisotropic) {
  if (!anisotropic) return i == 0 ? 1.0 : 0.0;
  if (i < 3) {
    const double v = component(u, i);
    return v * v;
  }
  return 2 * (i == 5 ? u.y : u.x) * (i == 3 ? u.y : u.z);
}

/// Transverse part of U*u for the derivative of the projected displacement.
__device__ double3 transverse(const double* U, double3 u, double msd) {
  return {U[0] * u.x + U[3] * u.y + U[4] * u.z - msd * u.x,
          U[3] * u.x + U[1] * u.y + U[5] * u.z - msd * u.y,
          U[4] * u.x + U[5] * u.y + U[2] * u.z - msd * u.z};
}

struct Gradients {
  WidthGradient w;
  double3 dist, width;
};

__device__ Gradients gradients(const PairGeometryArgs& g,
                               const PairWidthArgs& w, const PairDetail& p,
                               const DerivativeItem& item) {
  const auto dw = widthGradient(w, p.dist, p.msd, item.moving, item.widths);
  if (!item.moving && !item.tensors) return {dw, {}, {}};
  const double3 u{p.r.x / p.dist, p.r.y / p.dist, p.r.z / p.dist};
  if (!item.moving) return {dw, u, {}};
  double3 v{dw.ddist * u.x, dw.ddist * u.y, dw.ddist * u.z};
  if (dw.dmsd != 0 && (g.anisotropy[p.site0] || g.anisotropy[p.site1])) {
    double3 a{}, b{};
    if (g.anisotropy[p.site0])
      a = transverse(g.siteuij + 6LL * p.site0, u, p.msd0);
    if (g.anisotropy[p.site1])
      b = transverse(g.posuij + 6LL * p.pos1, u, p.msd1);
    const double f = 2 / p.dist;
    v.x += dw.dmsd * (f * (a.x + b.x));
    v.y += dw.dmsd * (f * (a.y + b.y));
    v.z += dw.dmsd * (f * (a.z + b.z));
  }
  return {dw, u, v};
}

struct Tangent {
  double dd, dw, da;
};

__device__ void addSiteTangents(Tangent& t, const PairGeometryArgs& g,
                                const PairDetail& p, const Gradients& grad,
                                const double* sfsite,
                                const PDFDerivativeTerm* terms,
                                const size_t* starts, int i) {
  const int ends = 1 + (p.site0 == p.site1);
  for (size_t k = starts[i]; k < starts[i + 1]; ++k) {
    const auto& c = terms[k];
    switch (c.kind) {
      case PDFDerivativeTerm::Occupancy: {
        const int other = p.site0 == c.site ? p.site1 : p.site0;
        t.da += ends * c.rate * (c.sf * sfsite[other]);
        break;
      }
      case PDFDerivativeTerm::Uiso:
        t.dw += grad.w.dmsd * ends * c.rate;
        break;
      case PDFDerivativeTerm::Uij:
        t.dw += grad.w.dmsd * ends * c.rate *
                tensorPartial(grad.dist, c.component, g.anisotropy[c.site]);
        break;
      case PDFDerivativeTerm::Position: {
        const int sign = (p.site1 == c.site) - (p.site0 == c.site);
        t.dd += sign * c.rate * component(grad.dist, c.component);
        t.dw += sign * c.rate * component(grad.width, c.component);
        break;
      }
    }
  }
}

__device__ double dot(double3 a, double3 b) {
  return a.x * b.x + a.y * b.y + a.z * b.z;
}

__device__ Tangent pairTangent(const PairGeometryArgs& g, const PairDetail& p,
                               const Gradients& grad, const double* sfsite,
                               const DerivativeData& data,
                               const DerivativeItem& item, int j, int first,
                               int second) {
  Tangent t{};
  if (data.common) {
    const auto& c = data.common[j];
    if (c.hasLattice) {
      const double* m = c.lattice;
      const auto r = p.r;
      const double3 dr{r.x * m[0] + r.y * m[3] + r.z * m[6],
                       r.x * m[1] + r.y * m[4] + r.z * m[7],
                       r.x * m[2] + r.y * m[5] + r.z * m[8]};
      t.dd = dot(grad.dist, dr);
      t.dw = dot(grad.width, dr);
    }
    if (c.hasWidths) {
      const auto& w = grad.w;
      t.dw += c.delta1 * w.ddelta1 + c.delta2 * w.ddelta2 +
              c.qbroad * w.dqbroad + c.qbroadsep * w.dqbroadsep +
              c.width * w.dwidth;
    }
  }
  const size_t n = item.sites ? item.sites : g.cntsites;
  const auto* starts = data.starts + item.offset + j * (n + 1);
  addSiteTangents(t, g, p, grad, sfsite, data.terms, starts, first);
  if (second >= 0)
    addSiteTangents(t, g, p, grad, sfsite, data.terms, starts, second);
  return t;
}

/// One site's pairs, or the full list for a sliced item.
struct PairRange {
  int site;
  long long count;
  size_t left, right, split;
};

__device__ PairRange pairRange(const PairGeometryArgs& g, DerivativeIndex index,
                               int site, long long count) {
  if (site < 0) return {site, count, 0, 0, 0};
  if (!g.translations) return {site, g.cntsites - 1, 0, 0, 0};
  const size_t left = index.first[site], right = index.second[site];
  const size_t split = index.first[site + 1] - left;
  return {site, (long long)(split + index.second[site + 1] - right), left,
          right, split};
}

/// Look up the columns of a sliced item before computing the geometry.
__device__ unsigned pairColumns(const PairGeometryArgs& g,
                                const DerivativeData& data, long long k,
                                ClusterPair& cluster) {
  if (g.translations)
    return data.active[g.pairsite0[k]] | data.active[g.possite[g.pairpos[k]]];
  cluster = ClusterPair::at(k);
  return data.active[cluster.site0] | data.active[cluster.site1];
}

/// Return the indices for term lookup too. Visit internal pairs from their
/// first end only, and count a self image at both ends in addSiteTangents.
__device__ PairDetail itemPair(const PairGeometryArgs& g,
                               const DerivativeData& data,
                               const DerivativeItem& item, PairRange range,
                               long long k, ClusterPair cluster, int& first,
                               int& second) {
  if (item.sites && g.translations) {
    k = size_t(k) < range.split
          ? range.left + k
          : data.index.reverse[range.right + k - range.split];
  } else if (item.sites) {
    cluster = k < range.site ? ClusterPair{range.site, int(k)}
                             : ClusterPair{int(k) + 1, range.site};
  }
  auto p = pairAt<PairDetail>(g, k, cluster);
  if (!p.ok) return p;
  if (!item.sites) {
    first = p.site0;
    second = p.site0 != p.site1 ? p.site1 : -1;
  } else if (item.sites > 1 && p.site0 != p.site1) {
    const int other = p.site0 == range.site ? p.site1 : p.site0;
    for (int j = 0; j < item.sites; ++j) {
      if (data.sites[item.firstSite + j] != other) continue;
      if (p.site0 != range.site) p.ok = false;
      second = j;
      break;
    }
  }
  return p;
}

// Peaks of the PDF derivatives ------------------------------------------------

// The leader reuses the same storage after merging in double precision.
union Quadratic {
  struct {
    double c0, c1, c2;
  } full;
  struct {
    float c0, c1, c2;
  } single;

  __device__ void toFloat() {
    single = {float(full.c0), float(full.c1), float(full.c2)};
  }

  template <class Real>
  __device__ auto get() const {
    if constexpr (std::is_same_v<Real, float>)
      return single;
    else
      return full;
  }
};

__device__ unsigned peakCoefficients(
  const PairGeometryArgs& g, const PairWidthArgs& w, const PairDetail& p,
  const double* sfsite, const DerivativeData& data, const DerivativeItem& item,
  int first, int second, unsigned columns, Peak& pk, Quadratic* poly) {
  pk.dist = p.dist;
  if (!columns) {
    pk.fwhm = widthOf(w, p.dist, p.msd);
    return 0;
  }
  const auto grad = gradients(g, w, p, item);
  pk.fwhm = grad.w.width;
  if (!(pk.fwhm > 0.)) return 0;
  const double scale = sfsite[p.site0] * sfsite[p.site1] * p.weight;
  const double b2 = 2 * FOUR_LN2 / (pk.fwhm * pk.fwhm);
  const double invdist = 1.0 / pk.dist, invwidth = 1.0 / pk.fwhm;
  unsigned active = 0;
  for (; columns; columns &= columns - 1) {
    const int j = __ffs(columns) - 1;
    const auto t =
      pairTangent(g, p, grad, sfsite, data, item, j, first, second);
    const double sd = scale * t.dd, sw = scale * t.dw;
    if (sd == 0 && sw == 0 && t.da == 0) continue;
    poly[j * THREADS].full = {p.weight * t.da - sd * invdist - sw * invwidth,
                              b2 * sd, b2 * sw * invwidth};
    active |= 1u << j;
  }
  return active;
}

template <class Real>
__device__ void addSample(double* rows, int npts, int i, Real x, Real peak,
                          const Quadratic* poly, unsigned active) {
  for (; active; active &= active - 1) {
    const int j = __ffs(active) - 1;
    const auto c = poly[j * THREADS].get<Real>();
    const Real y = c.c0 + x * (c.c1 + x * c.c2);
    rows[size_t(j) * npts + i] += peak * y;
  }
}

// The Q filter can magnify rounding errors in a poorly resolved width
// derivative. Use the same precision for its coefficients and samples.
template <bool Mixed>
__device__ bool narrowPeak(const Peak& p, double step) {
  return p.win.last - p.win.first <= 2 || (Mixed && p.fwhm <= 3 * step);
}

template <bool Mixed>
__device__ void addDerivativePeak(double* rows, const PeakGrid& grid,
                                  const Peak& p, int lane,
                                  const Quadratic* poly, unsigned active) {
  const int offset = (lane - p.win.first) & (WARP - 1);
  const long long first = (long long)p.win.first + offset;
  if (first >= p.win.last) return;
  const bool narrow = narrowPeak<Mixed>(p, grid.rstep);
  if (Mixed && !narrow) {
    const double x0 = p.win.x(int(first), grid.rstep);
    const double step = WARP * grid.rstep;
    double xr = x0 * p.invwidth;
    const double dr = step * p.invwidth;
    // Step only the double argument. Rebuild x to avoid drift in float.
    int n = 0;
    for (long long i = first; i < p.win.last; i += WARP, ++n, xr += dr) {
      const float x = float(x0) + float(n) * float(step);
      addSample(rows, grid.npts, i, x, samplePeak(x, float(xr), p), poly,
                active);
    }
  } else {
    for (long long i = first; i < p.win.last; i += WARP) {
      const double x = p.win.x(int(i), grid.rstep);
      const double y = narrow ? samplePeak(x, p.dist, p.fwhm, p.amplitude)
                              : samplePeak<double>(x, p);
      addSample(rows, grid.npts, i, x, y, poly, active);
    }
  }
}

/// Each lane supplies one pair. Sum identical peaks in lane order, then
/// share each Gaussian sample across all the columns of the warp.
template <bool Mixed>
__global__ void pdfDerivativePeaks(PairGeometryArgs g, PairWidthArgs w,
                                   const double* sfsite, PeakGrid grid,
                                   long long count, DerivativeData data,
                                   int warps, double* rows) {
  __shared__ Peak peaks[THREADS];
  __shared__ unsigned masks[THREADS];
  extern __shared__ Quadratic coefficients[];
  const int warp = (blockIdx.x * THREADS + threadIdx.x) / WARP;
  if (warp >= warps) return;
  const int lane = threadIdx.x % WARP;
  const int base = threadIdx.x - lane;
  const bool global = data.common != nullptr;
  const auto item = data.items[global ? 0 : warp];
  const int slice = global ? warp : 0;
  rows += size_t(item.row + slice * item.columns) * grid.npts;
  const long long stride = (global ? warps : 1) * WARP;
  for (int s = 0; s < (global ? 1 : item.sites); ++s) {
    const int site = global ? -1 : data.sites[item.firstSite + s];
    const auto range = pairRange(g, data.index, site, count);
    for (long long begin = slice * WARP; begin < range.count; begin += stride) {
      Peak pk{};
      unsigned active = 0;
      const long long pair = begin + lane;
      bool visit = pair < range.count;
      ClusterPair cluster{};
      unsigned columns = (1u << item.columns) - 1;
      if (global) {
        columns = visit ? pairColumns(g, data, pair, cluster) : 0;
        const unsigned used = __ballot_sync(0xffffffffu, columns);
        if (!used) continue;
        // An unused lane can lead a matching peak and move it ahead of
        // another peak. This needs at least two later contributing lanes.
        visit = columns || __popc(used >> lane) > 1;
      }
      if (visit) {
        int first = s, second = -1;
        const auto p =
          itemPair(g, data, item, range, pair, cluster, first, second);
        if (p.ok)
          active = peakCoefficients(g, w, p, sfsite, data, item, first, second,
                                    columns, pk, coefficients + threadIdx.x);
      }
      masks[threadIdx.x] = active;
      const unsigned same = matchingPeaks(pk);
      const bool leader = lane == __ffs(same) - 1;
      __syncwarp();
      if (leader) {
        // A leader may have no terms in a column that a later pair uses.
        for (unsigned others = same & (same - 1); others;
             others &= others - 1) {
          const int other = base + __ffs(others) - 1;
          for (unsigned bits = masks[other]; bits; bits &= bits - 1) {
            const int j = __ffs(bits) - 1;
            auto& c = coefficients[threadIdx.x + j * THREADS].full;
            const auto v = coefficients[other + j * THREADS].full;
            if (active & (1u << j)) {
              c.c0 += v.c0;
              c.c1 += v.c1;
              c.c2 += v.c2;
            } else
              c = v;
          }
          active |= masks[other];
        }
      }
      if (leader && active) {
        pk.win = peakWindow(grid, pk.dist, pk.fwhm);
        pk.invdist = 1.0 / pk.dist;
        pk.invwidth = 1.0 / pk.fwhm;
        pk.amplitude = grid.height / pk.fwhm;
        if (Mixed && !narrowPeak<Mixed>(pk, grid.rstep))
          for (unsigned bits = active; bits; bits &= bits - 1)
            coefficients[threadIdx.x + (__ffs(bits) - 1) * THREADS].toFloat();
        peaks[threadIdx.x] = pk;
        masks[threadIdx.x] = active;
      }
      unsigned leaders = __ballot_sync(0xffffffffu, leader && active);
      __syncwarp();
      for (; leaders; leaders &= leaders - 1) {
        const int k = base + __ffs(leaders) - 1;
        addDerivativePeak<Mixed>(rows, grid, peaks[k], lane, coefficients + k,
                                 masks[k]);
      }
      __syncwarp();
    }
  }
}

// Terms of the Debye sum
// --------------------------------------------------------

struct QGrid {
  int nq;
  int kqlo;
  int kqhi;
  double qstep;
  double prec;
};

/// The double kernel stores distance in angstroms. The mixed kernel stores
/// the phase step as a fraction of a turn in units of 2^-64.
template <class Real>
struct DebyePair {
  using Phase = std::conditional_t<std::is_same_v<Real, double>, double,
                                   unsigned long long>;
  Phase phase;
  Real sigma, amplitude;
  int type0, type1, kqstop;
};

template <class Real>
struct DebyeBuffers {
  Buffer<DebyePair<Real>> pairs;
  Buffer<Real> factors;
};

/// Set up the pairs of a chunk. logsf contains log(|sf|) for each type.
template <class Real>
__global__ void debyePairs(PairGeometryArgs g, PairWidthArgs w,
                           const int* typeofsite, const int* curve,
                           const double* occ, const double* sf,
                           const float* logsf, QGrid grid, long long first,
                           long long count, DebyePair<Real>* pairs) {
  const long long j = (long long)blockIdx.x * blockDim.x + threadIdx.x;
  if (j >= count) return;
  const Pair p = pairAt(g, first + j);
  if (!p.ok) {
    pairs[j].kqstop = grid.kqlo;
    return;
  }
  const double sigma = fwhmToSigma(widthOf(w, p.dist, p.msd));
  const int tp0 = typeofsite[p.site0];
  const int tp1 = typeofsite[p.site1];
  const double amplitude = p.weight / p.dist;
  DebyePair<Real> out;
  if constexpr (std::is_same_v<Real, double>) {
    out.phase = p.dist;
  } else {
    const double turns = p.dist * grid.qstep / TWO_PI;
    out.phase =
      (unsigned long long)((turns - floor(turns)) * 18446744073709551616.0);
  }
  out.sigma = Real(sigma);
  out.amplitude = Real(amplitude);
  out.type0 = tp0;
  out.type1 = tp1;
  // The sum of a pair stops at the first kq with
  //     |amplitude * exp(-(sigma q)^2 / 2) * sf0 * sf1| <= prec.
  // Its logarithm in single precision finds where that may be, then the
  // terms themselves decide.
  const double* sf0 = sf + (size_t)curve[tp0] * grid.nq;
  const double* sf1 = sf + (size_t)curve[tp1] * grid.nq;
  const float* lsf0 = logsf + (size_t)curve[tp0] * grid.nq;
  const float* lsf1 = logsf + (size_t)curve[tp1] * grid.nq;
  const float decay = (float)(0.5 * sigma * sigma * grid.qstep * grid.qstep);
  const float limit = (grid.prec > 0.0)
                        ? (float)(log(grid.prec / fabs(amplitude)) -
                                  log(fabs(occ[tp0])) - log(fabs(occ[tp1])))
                        : -800.0f;
  int kq = grid.kqlo;
  for (; kq < grid.kqhi; ++kq) {
    const float lterm = lsf0[kq] + lsf1[kq] - decay * (float)kq * (float)kq;
    if (!(lterm > limit + 0.01f)) break;
  }
  for (; kq < grid.kqhi; ++kq) {
    const double sq = sigma * (kq * grid.qstep);
    const double term = amplitude * exp(-0.5 * sq * sq) * (sf0[kq] * occ[tp0]) *
                        (sf1[kq] * occ[tp1]);
    if (fabs(term) <= grid.prec) break;
  }
  out.kqstop = kq;
  pairs[j] = out;
}

/// Apply each occupancy once per Q tile in the selected precision.
template <class Real>
__global__ void occupiedFactors(const double* sf, const int* curve,
                                const double* occupancy, QGrid tile, int ntypes,
                                Real* out) {
  const int span = tile.kqhi - tile.kqlo;
  const int q = blockIdx.x * blockDim.x + threadIdx.x;
  if (q >= span) return;
  for (int t = blockIdx.y; t < ntypes; t += gridDim.y) {
    out[(size_t)t * span + q] =
      Real(sf[(size_t)curve[t] * tile.nq + tile.kqlo + q] * occupancy[t]);
  }
}

__device__ double debyeSine(double distance, double q, int) {
  return sin(q * distance);
}

__device__ float debyeSine(unsigned long long turns, float, int kq) {
  // Fold the phase to a quarter turn before converting to single precision.
  const long long phase = (long long)((unsigned long long)kq * turns);
  const long long quarter = 1LL << 62;
  const long long folded = (phase > quarter || phase < -quarter)
                             ? (long long)(0x8000000000000000ULL - phase)
                             : phase;
  return sinpif((float)folded * 0x1p-63f);
}

/// Each thread adds one Q point for a contiguous subchunk of pairs.
template <class Real>
__global__ void debyeTerms(const DebyePair<Real>* pairs, const Real* sf,
                           QGrid grid, int count, double* partial) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  const int span = grid.kqhi - grid.kqlo;
  if (i >= span) return;
  const int kq = grid.kqlo + i;
  const Real q = Real(kq * grid.qstep);
  const int first = blockIdx.y * SUBCHUNK;
  const int end = min(first + SUBCHUNK, count);
  double sum = 0.0;
  for (int j = first; j < end; ++j) {
    if (kq >= pairs[j].kqstop) continue;
    const auto& p = pairs[j];
    const Real sq = p.sigma * q;
    sum += p.amplitude * exp(Real(-0.5) * sq * sq) *
           sf[(size_t)p.type0 * span + i] * sf[(size_t)p.type1 * span + i] *
           debyeSine(p.phase, q, kq);
  }
  partial[(size_t)blockIdx.y * span + i] = sum;
}

/// Add the sums of the blocks of pairs in their order.
__global__ void finishRows(const double* partial, int cntsub, int span,
                           double* total) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= span) return;
  double sum = 0.0;
  for (int sub = 0; sub < cntsub; ++sub) sum += partial[(size_t)sub * span + i];
  total[i] += sum;
}

int blocksFor(long long n) { return (int)((n + THREADS - 1) / THREADS); }

// Sums ------------------------------------------------------------------------

/// Workspace kept between the sums of a calculator.
struct DeviceState : PairSumWorkspace {
  const int device = currentDevice();
  bool isCurrentDevice() const override { return device == currentDevice(); }

  // structure
  Buffer<int> sitebegin;
  Buffer<int> possite;
  Buffer<double> pos;
  Buffer<double> posuij;
  Buffer<double> siteuij;
  Buffer<unsigned char> anisotropy;
  Buffer<int> multiplicity;
  Buffer<double> trans;
  Buffer<int> pairsite0;
  Buffer<int> pairpos;
  Buffer<int> pairtrans;
  // the list of pairs on the device
  const int* listowner = nullptr;
  int listversion = -1;
  long long listsize = -1;
  // derivative columns and the index of the current pair list
  Buffer<DerivativeItem> items;
  Buffer<DerivativeCommon> common;
  Buffer<PDFDerivativeTerm> terms;
  Buffer<int> sites;
  Buffer<unsigned> active;
  Buffer<size_t> starts, first, second, reverse;
  bool indexed = false;
  // host storage for one batch of derivative rows
  std::unique_ptr<double[]> result;
  int resultSize = 0;
  // peaks
  Buffer<double> sfsite;
  Buffer<double> total;
  // Debye sum
  Buffer<int> typeofsite, curve;
  Buffer<double> occupancy;
  Buffer<double> sf;
  Buffer<float> logsf;
  DebyeBuffers<double> debye;
  DebyeBuffers<float> debyeMixed;
  Buffer<double> partial;

  /// Copy the structure to the device.  Return the number of its pairs.
  long long upload(const PairGeometryArgs& v, PairGeometryArgs& g) {
    g = v;
    g.sitebegin = sitebegin.upload(v.sitebegin, v.cntsites + 1);
    g.possite = possite.upload(v.possite, v.cntpositions);
    g.pos = pos.upload(v.pos, 3 * (size_t)v.cntpositions);
    g.posuij = posuij.upload(v.posuij, 6 * (size_t)v.cntpositions);
    g.siteuij = siteuij.upload(v.siteuij, 6 * (size_t)v.cntsites);
    g.anisotropy = anisotropy.upload(v.anisotropy, v.cntsites);
    g.multiplicity = multiplicity.upload(v.multiplicity, v.cntsites);
    g.trans = trans.upload(v.trans, 3 * (size_t)v.cnttrans);
    if (!v.translations) {
      listversion = -1;
      g.pairsite0 = g.pairpos = g.pairtrans = nullptr;
      return pairCount(v);
    }
    // The list stays on the device for the structures that keep it.
    const bool same = (listowner == v.pairsite0) &&
                      (listversion == v.pairversion) &&
                      (listsize == v.cntpairs);
    if (!same) {
      listversion = -1;
      indexed = false;
      pairsite0.upload(v.pairsite0, v.cntpairs);
      pairpos.upload(v.pairpos, v.cntpairs);
      pairtrans.upload(v.pairtrans, v.cntpairs);
      listowner = v.pairsite0;
      listversion = v.pairversion;
      listsize = v.cntpairs;
    }
    g.pairsite0 = pairsite0.get();
    g.pairpos = pairpos.get();
    g.pairtrans = pairtrans.get();
    return v.cntpairs;
  }

  DerivativeData upload(const DerivativeBatch& batch, int nsites) {
    const auto& d = batch.data;
    DerivativeIndex index{};
    if (d.index.first && !d.common) {
      if (!indexed) {
        first.upload(d.index.first, size_t(nsites) + 1);
        second.upload(d.index.second, size_t(nsites) + 1);
        reverse.upload(d.index.reverse, d.index.second[nsites]);
        indexed = true;
      }
      index = {first.get(), second.get(), reverse.get()};
    }
    return {items.upload(d.items, batch.nitems),
            sites.upload(d.sites, batch.nsites),
            starts.upload(d.starts, batch.nstarts),
            terms.upload(d.terms, batch.nterms),
            d.common ? common.upload(d.common, batch.nrows) : nullptr,
            d.common ? active.upload(d.active, nsites) : nullptr,
            index};
  }
};

template <bool Mixed>
void addPDFPairs(const PDFPairSumArgs& job) {
  if (job.npts <= 0 || !pairCount(job.g)) return;
  auto& m = static_cast<DeviceState&>(*job.workspace);
  PairGeometryArgs g;
  const long long cntpairs = m.upload(job.g, g);
  const double* sfsite = m.sfsite.upload(job.sfsite, job.g.cntsites);
  const PeakGrid grid = {job.npts,   job.rlosteps, job.rstep,
                         job.height, job.cropped,  job.halfboundrel};
  // Bound temporary storage to 32 MiB or four rows for a very long grid.
  const int rowLimit = std::max(4, std::min(4096, (4 << 20) / job.npts));
  const int blocks = int(std::min<long long>((cntpairs + THREADS - 1) / THREADS,
                                             rowLimit / (THREADS / WARP)));
  const int rows = blocks * (THREADS / WARP);
  double* partial = m.partial.zero((size_t)rows * job.npts);
  double* total = m.total.zero(job.npts);
  pdfPeaks<Mixed>
    <<<blocks, THREADS>>>(g, job.w, sfsite, grid, cntpairs, partial);
  check(cudaGetLastError(), "the start of a PDF kernel");
  finishRows<<<blocksFor(job.npts), THREADS>>>(partial, rows, job.npts, total);
  check(cudaGetLastError(), "the reduction of the PDF");
  std::vector<double> result(job.npts);
  m.total.download(result.data(), job.npts);
  if (std::any_of(result.begin(), result.end(),
                  [](double x) { return !std::isfinite(x); }))
    throw std::runtime_error("nonfinite PDF sum on the CUDA device");
  for (int i = 0; i < job.npts; ++i) job.out[i] += result[i];
}

template <bool Mixed>
void addPDFDerivatives(const PDFPairSumArgs& job,
                       const DerivativeBatch& batch) {
  auto& m = static_cast<DeviceState&>(*job.workspace);
  PairGeometryArgs g;
  const long long count = m.upload(job.g, g);
  const double* sfsite = m.sfsite.upload(job.sfsite, g.cntsites);
  const PeakGrid grid = {job.npts,   job.rlosteps, job.rstep,
                         job.height, job.cropped,  job.halfboundrel};
  const auto data = m.upload(batch, g.cntsites);
  const int span = batch.nrows * job.npts;
  double* total = m.total.zero(span);
  double* rows =
    batch.slices == 1 ? total : m.partial.zero(size_t(batch.slices) * span);
  const int warps = batch.nitems * batch.slices;
  const size_t shared = batch.maxcolumns * THREADS * sizeof(Quadratic);
  pdfDerivativePeaks<Mixed><<<blocksFor(warps * WARP), THREADS, shared>>>(
    g, job.w, sfsite, grid, count, data, warps, rows);
  check(cudaGetLastError(), "the start of a PDF derivative kernel");
  if (batch.slices > 1) {
    finishRows<<<blocksFor(span), THREADS>>>(rows, batch.slices, span, total);
    check(cudaGetLastError(), "the reduction of the PDF derivatives");
  }
  if (span > m.resultSize) {
    m.result.reset(new double[span]);
    m.resultSize = span;
  }
  m.total.download(m.result.get(), span);
  bool finite = true;
  for (int j = 0; j < batch.nrows; ++j) {
    const double* src = m.result.get() + j * job.npts;
    double* dst = batch.rows[j];
    for (int i = 0; i < job.npts; ++i) {
      finite &= std::isfinite(src[i]);
      dst[i] = src[i];
    }
  }
  if (!finite)
    throw std::runtime_error("nonfinite PDF derivative sum on the CUDA device");
}

template <class Real>
void addDebyePairs(const DebyePairSumArgs& job, DeviceState& m,
                   DebyeBuffers<Real>& work) {
  const int span = job.kqhi - job.kqlo;
  if (span <= 0) return;
  PairGeometryArgs g;
  const long long cntpairs = m.upload(job.g, g);
  if (!cntpairs) return;
  const QGrid grid = {job.nq, job.kqlo, job.kqhi, job.qstep, job.prec};
  const int* typeofsite = m.typeofsite.upload(job.typeofsite, job.g.cntsites);
  const int* curve = m.curve.upload(job.curve, job.ntypes);
  const double* occ = m.occupancy.upload(job.occupancy, job.ntypes);
  const size_t sfsize = (size_t)job.ncurves * job.nq;
  const double* sf = m.sf.upload(job.sf, sfsize);
  std::vector<float> logsf(sfsize);
  for (size_t i = 0; i < sfsize; ++i) {
    logsf[i] = (float)std::log(std::fabs(job.sf[i]));
  }
  const float* dlogsf = m.logsf.upload(logsf.data(), logsf.size());
  const size_t chunk = (size_t)std::min(CHUNK, std::max(cntpairs, 1LL));
  auto* pairs = work.pairs.reserve(chunk);
  const size_t maxsub = (chunk + SUBCHUNK - 1) / SUBCHUNK;
  // Scratch is bounded even when each site has its own occupancy.
  const int tileSize = std::min(span, std::max(1, (1 << 20) / job.ntypes));
  Real* weighted = work.factors.reserve((size_t)tileSize * job.ntypes);
  double* partial = m.partial.reserve(maxsub * tileSize);
  double* total = m.total.zero(span);
  for (long long first = 0; first < cntpairs; first += CHUNK) {
    const long long count = std::min(CHUNK, cntpairs - first);
    const int cntsub = (int)((count + SUBCHUNK - 1) / SUBCHUNK);
    debyePairs<<<blocksFor(count), THREADS>>>(
      g, job.w, typeofsite, curve, occ, sf, dlogsf, grid, first, count, pairs);
    check(cudaGetLastError(), "the start of a kernel");
    for (int lo = grid.kqlo; lo < grid.kqhi;) {
      const int n = std::min(tileSize, grid.kqhi - lo);
      QGrid tile = grid;
      tile.kqlo = lo;
      tile.kqhi = lo + n;
      const dim3 factorBlocks(blocksFor(n), std::min(job.ntypes, 65535));
      occupiedFactors<<<factorBlocks, THREADS>>>(sf, curve, occ, tile,
                                                 job.ntypes, weighted);
      check(cudaGetLastError(), "the occupied scattering factors");
      const dim3 blocks(blocksFor(n), cntsub);
      debyeTerms<<<blocks, THREADS>>>(pairs, weighted, tile, (int)count,
                                      partial);
      check(cudaGetLastError(), "the start of a kernel");
      finishRows<<<blocksFor(n), THREADS>>>(partial, cntsub, n,
                                            total + (lo - grid.kqlo));
      check(cudaGetLastError(), "the reduction of the Debye sum");
      lo += n;
    }
  }
  check(cudaDeviceSynchronize(), "the Debye sum");
  std::vector<double> result(span);
  m.total.download(result.data(), span);
  for (int i = 0; i < span; ++i) job.out[job.kqlo + i] += result[i];
}

}  // namespace

// Public Functions ------------------------------------------------------------

const char* cudaKernelUnavailable() {
  // Loading an actual kernel checks the binary or PTX image against the
  // calling thread's current device and driver without launching any work.
  cudaFuncAttributes attributes;
  const cudaError_t err = cudaFuncGetAttributes(&attributes, pdfPeaks<false>);
  return err == cudaSuccess ? nullptr : errorDescription(err);
}

PairSumStats cudaPDFPairSum(const PDFPairSumArgs& a) {
  addPDFPairs<false>(a);
  return {};
}

PairSumStats cudaPDFPairSumMixed(const PDFPairSumArgs& a) {
  addPDFPairs<true>(a);
  return {};
}

void cudaPDFDerivativeSum(const PDFPairSumArgs& a,
                          const DerivativeBatch& batch) {
  addPDFDerivatives<false>(a, batch);
}

void cudaPDFDerivativeSumMixed(const PDFPairSumArgs& a,
                               const DerivativeBatch& batch) {
  addPDFDerivatives<true>(a, batch);
}

PairSumStats cudaDebyePairSum(const DebyePairSumArgs& a) {
  auto& state = static_cast<DeviceState&>(*a.workspace);
  addDebyePairs(a, state, state.debye);
  return {};
}

PairSumStats cudaDebyePairSumMixed(const DebyePairSumArgs& a) {
  auto& state = static_cast<DeviceState&>(*a.workspace);
  addDebyePairs(a, state, state.debyeMixed);
  return {};
}

PairSumWorkspace* makeCudaWorkspace() { return new DeviceState; }

}  // namespace kernels
}  // namespace srreal
}  // namespace diffpy

// End of file
