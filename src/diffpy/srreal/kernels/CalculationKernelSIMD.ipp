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
 * SIMD calculation kernel shared by the SSE2, AVX2, AVX-512 and NEON files.
 *
 * On the uniform grid exp and sin are advanced by recurrences instead of
 * being called per point:
 *   g = exp(-b x^2): g(x + h) = g(x) rho(x), rho(x + h) = rho(x) exp(-2 b h^2)
 *   sin, cos of x+d: s' = s cos(d) + c sin(d),  c' = c cos(d) - s sin(d)
 *   fixed distances: sin(x + 2d) = 2 cos(d) sin(x + d) - sin(x)
 * The vector math functions reseed them every RESEED_STEPS vector steps
 * to limit the rounding error.  Windows too far from the peak for the
 * recurrence go to the scalar kernel.
 *
 * The linker keeps one copy of each inline function for the whole library,
 * so a copy compiled here could run AVX-512 code on a CPU without it.  To
 * avoid that, each file renames the xsimd namespace to
 * LIBDIFFPY_XSIMD_NAMESPACE and is compiled without link-time optimization.
 * GCC and Clang inline the few stl functions used here, so
 * use only C math functions.  MSVC compiles these files for SSE2,
 * see CalculationKernelMSVC.hpp.
 *
 * Keep scalar floating point code out of the vector loops, there it makes
 * MSVC pass the batches of the loop through the stack.
 *
 *****************************************************************************/

#if defined(__FAST_MATH__) || defined(_M_FP_FAST)
#error "The xsimd math functions give wrong results with fast-math."
#endif

#if (defined(__GNUC__) || defined(__clang__)) && !defined(__OPTIMIZE__)
#error "Compile the SIMD kernels with optimization, see the comment above."
#endif

#ifndef LIBDIFFPY_XSIMD_NAMESPACE
#error "Define LIBDIFFPY_XSIMD_NAMESPACE, see the comment above."
#endif

#include <math.h>
#include <stdint.h>

#include <diffpy/srreal/kernels/PairGeometry.hpp>

// The xsimd headers and all code below use the renamed namespace.
#define xsimd LIBDIFFPY_XSIMD_NAMESPACE
#if defined(_MSC_VER) && !defined(__clang__) && defined(_M_X64)
#include "CalculationKernelMSVC.hpp"
#endif
#include <xsimd/xsimd.hpp>

// Inlines a helper at every call.
#if defined(_MSC_VER)
#define LIBDIFFPY_KERNEL_INLINE __forceinline
#else
#define LIBDIFFPY_KERNEL_INLINE inline __attribute__((always_inline))
#endif

namespace diffpy {
namespace srreal {
namespace kernels {

namespace {

/// Vector steps in one block of the recurrences.
constexpr int RESEED_STEPS = 32;

/// Extra vector steps allowed in the last block.
constexpr int RESEED_SLACK = 8;

/// Limit of b x^2 at the seeds and of |log(rho)|, which keeps the seeds
/// normal and rho finite.  exp(-SAFE_EXPONENT) is about 1e-261.
constexpr double SAFE_EXPONENT = 600.0;

/// Lane numbers of the widest batch.
constexpr double LANE_INDEX[8] = {0, 1, 2, 3, 4, 5, 6, 7};

template <class Arch>
struct SIMDKernel {
  using B = xsimd::batch<double, Arch>;
  using BB = xsimd::batch_bool<double, Arch>;
  static constexpr int W = static_cast<int>(B::size);

  /// The batch {0, 1, ..., W - 1}.
  static B laneIndex() {
    static_assert(W <= 8, "LANE_INDEX is too short.");
    return B::load_unaligned(LANE_INDEX);
  }

  /// End of the block that starts at i, the last block ends at hi.
  static int blockEnd(int i, int hi) {
    const bool last = (hi - i <= (RESEED_STEPS + RESEED_SLACK) * W);
    return last ? hi : i + RESEED_STEPS * W;
  }

  /// End of the whole vectors in [i, iend), only the last block has a rest.
  static int wholeEnd(int i, int iend) { return iend - (iend - i) % W; }

  // Batches go by value, MSVC keeps them in memory when passed by reference.

  /// Load the first n < W lanes from p, the other lanes are zero.
  static LIBDIFFPY_KERNEL_INLINE B loadPartial(const double* p, int n) {
    double v[W] = {};
    for (int j = 0; j < n; ++j) v[j] = p[j];
    return B::load_unaligned(v);
  }

  /// Add u * v to out.
  static void addProduct(double* out, B u, B v) {
    xsimd::fma(u, v, B::load_unaligned(out)).store_unaligned(out);
  }

  /// Add the first n < W lanes of u * v to out.
  static LIBDIFFPY_KERNEL_INLINE void addProductPartial(double* out, B u, B v,
                                                        int n) {
    double uv[W];
    (u * v).store_unaligned(uv);
    for (int j = 0; j < n; ++j) out[j] += uv[j];
  }

  /// Zero t from the first set lane of small on, small must have one.
  static B truncated(B t, BB small) {
    const uint64_t m = small.mask();
    return xsimd::select(BB::from_mask((m ^ (m - 1)) >> 1), t, B(0.0));
  }

  template <bool Partial>
  static LIBDIFFPY_KERNEL_INLINE void addPolynomials(
    const GaussianPolyWindowArgs& a, int i, B peak, B x, int n = 0) {
    for (int j = 0; j < a.nrows; ++j) {
      const auto& row = a.rows[j];
      const B poly =
        xsimd::fma(x, xsimd::fma(x, B(row.c2), B(row.c1)), B(row.c0));
      if constexpr (Partial)
        addProductPartial(row.out + i, peak, poly, n);
      else
        addProduct(row.out + i, peak, poly);
    }
  }

  template <bool Polynomial, bool Single = false, class Args>
  static void addGaussianWindow(const Args& args) {
    // Vector stores may alias anything, work on a copy of the arguments.
    const Args a = args;
    if (a.fwhm <= 0.0) return;
    // exp(-b x^2) and its ratio over one vector step.
    const double b = 4 * M_LN2 / (a.fwhm * a.fwhm);
    const double wh = W * a.rstep;
    // Use the scalar kernel for NaN and for windows too far from the peak,
    // where b * x^2 or 2 * b * wh * |x| reach SAFE_EXPONENT.
    const double xlo = (double(a.rlosteps) + a.ilo) * a.rstep - a.dist;
    const double xhi = (double(a.rlosteps) + a.ihi) * a.rstep - a.dist;
    const double xfar = (-xlo > xhi) ? -xlo : xhi;
    const double reach = (xfar > 2 * wh) ? xfar : 2 * wh;
    if (!(b * xfar * reach < SAFE_EXPONENT)) {
      if constexpr (Polynomial)
        scalarCalculationKernel().gaussianPolyWindow(args);
      else
        scalarCalculationKernel().gaussianWindow(args);
      return;
    }
    const B negb(-b);
    const B twowh(2 * wh);
    const B whwh(wh * wh);
    const B ratiostep(exp(-2 * b * wh * wh));
    const B vrstep(a.rstep);
    const B vxlo(xlo);
    const B vinvdist(1.0 / a.dist);
    const B vnorm(a.scale * a.peakheight);
    const B one(1.0);
    const B xstep(wh);
    B c0, c1, c2;
    if constexpr (Single) {
      c0 = B(a.rows[0].c0);
      c1 = B(a.rows[0].c1);
      c2 = B(a.rows[0].c2);
    }
    int first = a.ilo, last = a.ihi;
    if (a.cropped)
      cropGaussianWindow(first, last, a.rlosteps, a.rstep, a.dist, a.fwhm,
                         a.halfboundrel);
    B steps = B(double(first - a.ilo)) + laneIndex();
    // x / dist + 1 grows by a constant per vector step.
    const B vrscalestep(wh / a.dist);
    for (int i = first; i < last;) {
      const int iend = blockEnd(i, last);
      const int ivec = wholeEnd(i, iend);
      // Reseed x with the Gaussian to bound drift in the polynomial.
      B x = steps * vrstep + vxlo;
      B g = vnorm * xsimd::exp(negb * x * x);
      B ratio = xsimd::exp(negb * (twowh * x + whwh));
      B rscaled = xsimd::fma(x, vinvdist, one);
      // Advance before the loop, the next seeds then do not wait for it.
      steps += B(double(ivec - i));
      if constexpr (Polynomial && !Single) {
        // Reuse each row's coefficients across two adjacent vectors.
        constexpr int count = 2;
        for (; ivec - i >= count * W; i += count * W) {
          B offset[count], peak[count];
          for (int k = 0; k < count; ++k) {
            offset[k] = x;
            peak[k] = g * rscaled;
            g *= ratio;
            ratio *= ratiostep;
            rscaled += vrscalestep;
            x += xstep;
          }
          for (int j = 0; j < a.nrows; ++j) {
            const auto& row = a.rows[j];
            const B p0(row.c0), p1(row.c1), p2(row.c2);
            for (int k = 0; k < count; ++k) {
              const B u = offset[k];
              const B poly = xsimd::fma(u, xsimd::fma(u, p2, p1), p0);
              addProduct(row.out + i + k * W, peak[k], poly);
            }
          }
        }
      }
      for (; i < ivec; i += W) {
        if constexpr (Single) {
          const B poly = xsimd::fma(x, xsimd::fma(x, c2, c1), c0);
          addProduct(a.rows[0].out + i, g * rscaled, poly);
        } else if constexpr (Polynomial) {
          addPolynomials<false>(a, i, g * rscaled, x);
        } else {
          addProduct(a.out + i, g, rscaled);
        }
        g *= ratio;
        ratio *= ratiostep;
        rscaled += vrscalestep;
        if constexpr (Polynomial) x += xstep;
      }
      if (i < iend) {
        if constexpr (Single) {
          const B poly = xsimd::fma(x, xsimd::fma(x, c2, c1), c0);
          addProductPartial(a.rows[0].out + i, g * rscaled, poly, iend - i);
        } else if constexpr (Polynomial) {
          addPolynomials<true>(a, i, g * rscaled, x, iend - i);
        } else {
          addProductPartial(a.out + i, g, rscaled, iend - i);
        }
        return;
      }
    }
  }

  static constexpr GaussianWindow gaussianWindow = addGaussianWindow<false>;
  static void gaussianPolyWindow(const GaussianPolyWindowArgs& a) {
    if (a.nrows == 1)
      addGaussianWindow<true, true>(a);
    else
      addGaussianWindow<true>(a);
  }

  template <bool Derivative, bool FixedDistance = false, bool Multi = false,
            class Args>
  static void addDebyeSum(const Args& args) {
    // Vector stores may alias the arguments. Keep the window parameters local.
    const Args a = args;
    // Debye-Waller factor exp(-alpha kq^2) and its ratio over W steps.
    const double dwstep = a.dwsigma * a.qstep;
    const double alpha = 0.5 * dwstep * dwstep;
    const B negalpha(-alpha);
    const B twow(2.0 * W);
    const B ww(1.0 * W * W);
    const B ratiostep(exp(-2 * alpha * W * W));
    // Rotation of (sin, cos) of q * dist over W steps.
    const double wangle = W * a.qstep * a.dist;
    const B cosw(cos(wangle));
    const B sinw(FixedDistance ? 0.0 : sin(wangle));
    const B vqstep(a.qstep);
    const B vdist(a.dist);
    const B vdwsigma(a.dwsigma);
    const B vsinescale(a.scale / a.dist);
    const B vprec(a.prec);
    const B vcount(a.count);
    const B neghalf(-0.5);
    const B lanes = laneIndex();
    B c0, c1, c2, qstep;
    double* out = a.out;
    if constexpr (Derivative) {
      if constexpr (!Multi) {
        const auto& row = a.rows[0];
        c0 = B(row.c0);
        c1 = B(row.c1);
        c2 = B(row.c2);
        out = row.out;
      }
      qstep = B(W * a.qstep);
    }
    // Unit occupancies need no scaling. For other occupancies keep the
    // multiplication order of the one-pair precision cutoff.
    const bool unit = Derivative && a.occ0 == 1.0 && a.occ1 == 1.0;
    auto amplitude = [&](B g, B f0, B f1) {
      if (unit) return g * f0 * f1;
      return g * (f0 * B(a.occ0)) * (f1 * B(a.occ1));
    };
    auto term = [](B q, B s, B c, B p0, B p1, B p2) {
      if constexpr (FixedDistance)
        return xsimd::fma(p2 * q, q, p0) * s;
      else
        return xsimd::fma(xsimd::fma(p2 * q, q, p0), s, p1 * q * c);
    };
    auto add = [&](int k, B t, B q, B s, B c, int n = W) {
      auto store = [&](double* dest, B v) {
        if (n == W)
          addProduct(dest + k, t, v);
        else
          addProductPartial(dest + k, t, v, n);
      };
      if constexpr (Multi) {
        for (int j = 0; j < a.nrows; ++j) {
          const auto& row = a.rows[j];
          store(row.out, term(q, s, c, B(row.c0), B(row.c1), B(row.c2)));
        }
      } else if constexpr (Derivative)
        store(out, term(q, s, c, c0, c1, c2));
      else
        store(out, s);
    };
    for (int kq = a.kqlo; kq < a.kqhi;) {
      const int kqend = blockEnd(kq, a.kqhi);
      const int kqvec = wholeEnd(kq, kqend);
      const B k = B(double(kq)) + lanes;
      B q = k * vqstep;
      const B dwq = vdwsigma * q;
      // g includes the sine scale.
      B g = vsinescale * xsimd::exp(neghalf * dwq * dwq);
      B ratio = xsimd::exp(negalpha * (twow * k + ww));
      B s, c;
      if constexpr (FixedDistance) {
        // For fixed distances c holds the next sine instead of a cosine.
        s = xsimd::sin(q * vdist);
        c = xsimd::sin(q * vdist + B(wangle));
      } else {
        auto sc = xsimd::sincos(q * vdist);
        s = sc.first;
        c = sc.second;
      }
      // Scale the seeds by the pair count so the cutoff uses the
      // damping and scattering factors of a single pair.
      s *= vcount;
      c *= vcount;
      for (; kq < kqvec; kq += W) {
        const B t = amplitude(g, B::load_unaligned(a.sf0 + kq),
                              B::load_unaligned(a.sf1 + kq));
        const BB small = xsimd::abs(t) <= vprec;
        if (xsimd::any(small)) {
          // Keep the lanes before the first small term.
          add(kq, truncated(t, small), q, s, c);
          return;
        }
        add(kq, t, q, s, c);
        if constexpr (Derivative) q += qstep;
        g *= ratio;
        ratio *= ratiostep;
        if constexpr (FixedDistance) {
          const B snext = xsimd::fms(c, cosw + cosw, s);
          s = c;
          c = snext;
        } else {
          const B snext = xsimd::fma(s, cosw, c * sinw);
          c = xsimd::fms(c, cosw, s * sinw);
          s = snext;
        }
      }
      if (kq < kqend) {
        const int n = kqend - kq;
        // Unused lanes have zero t and do not reach the output.
        B t =
          amplitude(g, loadPartial(a.sf0 + kq, n), loadPartial(a.sf1 + kq, n));
        const BB small = xsimd::abs(t) <= vprec;
        if (xsimd::any(small)) t = truncated(t, small);
        add(kq, t, q, s, c, n);
        return;
      }
    }
  }

  static constexpr DebyeSum debyeSum = addDebyeSum<false>;
  static void debyeDerivative(const DebyeDerivativeArgs& a) {
    if (a.nrows == 1) {
      if (a.rows[0].c1 == 0.0)
        addDebyeSum<true, true>(a);
      else
        addDebyeSum<true>(a);
    } else if (a.fixedDistance())
      addDebyeSum<true, true, true>(a);
    else
      addDebyeSum<true, false, true>(a);
  }

  static int bondCandidates(const BondCandidatesArgs& a) {
    const B vox(a.ox);
    const B voy(a.oy);
    const B voz(a.oz);
    const B vlo(a.d2lo);
    const B vhi(a.d2hi);
    int m = 0;
    int i = 0;
    for (; i + W <= a.n; i += W) {
      const B dx = B::load_unaligned(a.x + i) + vox;
      const B dy = B::load_unaligned(a.y + i) + voy;
      const B dz = B::load_unaligned(a.z + i) + voz;
      const B d2 = xsimd::fma(dz, dz, xsimd::fma(dy, dy, dx * dx));
      // NaN fails both comparisons and stays a candidate.
      const uint64_t bits = (!((d2 < vlo) || (d2 > vhi))).mask();
      if (!bits) continue;
      for (int j = 0; j < W; ++j) {
        a.idx[m] = i + j;
        m += int((bits >> j) & 1);
      }
    }
    // The last points go one by one, a partial vector load would be much
    // slower.
    for (; i < a.n; ++i) {
      const double dx = a.x[i] + a.ox;
      const double dy = a.y[i] + a.oy;
      const double dz = a.z[i] + a.oz;
      const double d2 = dx * dx + dy * dy + dz * dz;
      a.idx[m] = i;
      m += int(!(d2 < a.d2lo || d2 > a.d2hi));
    }
    return m;
  }
};

/// Kernel table for the Arch instruction set.
template <class Arch>
constexpr CalculationKernel makeSIMDKernel(const char* name) {
  using K = SIMDKernel<Arch>;
  return makeCPUKernel<K::gaussianWindow, K::gaussianPolyWindow, K::debyeSum,
                       K::debyeDerivative>(name, K::bondCandidates);
}

}  // namespace

}  // namespace kernels
}  // namespace srreal
}  // namespace diffpy
