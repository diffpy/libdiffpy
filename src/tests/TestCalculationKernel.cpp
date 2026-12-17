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
 * Tests of the calculation kernels against the scalar kernel
 *
 *****************************************************************************/

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <diffpy/srreal/AtomicStructureAdapter.hpp>
#include <diffpy/srreal/CalculationKernel.hpp>
#include <diffpy/srreal/CroppedGaussianProfile.hpp>
#include <diffpy/srreal/GaussianProfile.hpp>
#include <diffpy/srreal/DebyePDFCalculator.hpp>
#include <diffpy/srreal/PDFCalculator.hpp>

#include "test_helpers.hpp"

// The internal kernel header is missing when testing an installed library.
#if __has_include(<diffpy/srreal/kernels/CalculationKernelImpl.hpp>)
#include <diffpy/srreal/kernels/CalculationKernelImpl.hpp>
#include <diffpy/srreal/kernels/PairDerivatives.hpp>
#define LIBDIFFPY_TEST_KERNEL_INTERNALS 1
#endif

using namespace diffpy::srreal;

namespace {

const double KERNEL_TOLERANCE = 1e-12;

/// One calculation that is repeated with every kernel.
struct KernelCase {
  std::string name;
  std::string calculator;  // "pdf" or "debye"
  std::string structure;   // .stru file in testdata
  std::string profile;     // peak profile, PDFCalculator only
  std::vector<std::pair<std::string, double>> attributes;
};

const std::vector<KernelCase> KERNEL_CASES = {
  {"pdf_LiTaO3", "pdf", "LiTaO3.stru", "gaussian", {{"rmax", 15.0}}},
  {"pdf_LiTaO3_qmax",
   "pdf",
   "LiTaO3.stru",
   "gaussian",
   {{"rmin", 1.0}, {"qmax", 25.0}, {"delta2", 1.0}}},
  {"pdf_K2Bi8Se13_cropped",
   "pdf",
   "alpha_K2Bi8Se13.stru",
   "croppedgaussian",
   {{"rmax", 12.0}}},
  {"debye_LiTaO3",
   "debye",
   "LiTaO3.stru",
   "",
   {{"qmin", 1.0}, {"qmax", 20.0}, {"debyeprecision", 1e-8}}},
};

template <class Calc>
void setAttributes(Calc& calc, const KernelCase& kc) {
  for (const auto& [name, value] : kc.attributes) {
    calc.setDoubleAttr(name, value);
  }
}

/// PDF and the second result array (RDF or F) for the active kernel.
std::vector<QuantityType> computeCase(const KernelCase& kc) {
  StructureAdapterPtr stru = loadTestPeriodicStructure(kc.structure);
  if (kc.calculator == "pdf") {
    PDFCalculator calc;
    calc.setPeakProfileByType(kc.profile);
    setAttributes(calc, kc);
    calc.eval(stru);
    return {calc.getPDF(), calc.getRDF()};
  }
  DebyePDFCalculator calc;
  setAttributes(calc, kc);
  calc.eval(stru);
  return {calc.getPDF(), calc.getF()};
}

}  // namespace

TEST_CASE("TestCalculationKernel::test_nonfinite_error",
          "[CalculationKernel]") {
  const double inf = std::numeric_limits<double>::infinity();
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const QuantityType reference(2, 1.0);
  for (double invalid : {nan, inf, -inf}) {
    QuantityType actual(reference);
    actual[0] = invalid;
    CHECK(maxRelativeError(actual, reference) == inf);
    CHECK(maxRelativeError(reference, actual) == inf);
    CHECK(maxRelativeError(actual, actual) == inf);
  }
}

TEST_CASE("TestCalculationKernel::test_narrow_peaks", "[CalculationKernel]") {
  KernelGuard guard;
  for (double distance : {2.123, 100.123, 1000.123}) {
    auto stru = std::make_shared<AtomicStructureAdapter>();
    Atom atom;
    atom.atomtype = "C";
    stru->append(atom);
    atom.xyz_cartn[0] = distance;
    stru->append(atom);
    for (const char* profile : {"gaussian", "croppedgaussian"}) {
      for (double width : {0.001, 0.01, 0.1}) {
        PDFCalculator calc;
        calc.setEvaluatorType(BASIC);
        calc.setRmin(distance - 0.25);
        calc.setRmax(distance + 0.25);
        calc.setRstep(0.001);
        calc.setPeakProfileByType(profile);
        calc.setDoubleAttr("peakprecision", 1e-16);
        calc.setPeakWidthModelByType("constant");
        calc.setDoubleAttr("width", width);
        setCalculationKernel("scalar");
        calc.eval(stru);
        const QuantityType reference = calc.getPDF();
        INFO("profile " << profile << ", distance " << distance << ", width "
                        << width);
        testAllKernels([&] {
          calc.eval(stru);
          CHECK(maxRelativeError(calc.getPDF(), reference) <= KERNEL_TOLERANCE);
        });
      }
    }
  }
}

TEST_CASE("TestCalculationKernel::test_wide_windows", "[CalculationKernel]") {
  // addRDFPeak over windows that reach far beyond the peak, where the
  // Gaussian underflows to zero, must match the scalar kernel.
  KernelGuard guard;
  const int npts = 2000;
  const double rstep = 0.01;
  const double dist = 10.0;
  const double fwhm = 0.05;
  GaussianProfile gaussian;
  CroppedGaussianProfile cropped;
  const std::pair<int, int> windows[] = {{0, npts},   {900, npts},  {0, 1010},
                                         {995, 1005}, {1500, npts}, {0, 600}};
  const PeakProfile* profiles[] = {&gaussian, &cropped};
  for (const PeakProfile* pk : profiles) {
    for (const auto& [ilo, ihi] : windows) {
      setCalculationKernel("scalar");
      QuantityType reference(npts, 0.0);
      pk->addRDFPeak(reference.data(), ilo, ihi, 0, rstep, dist, fwhm, 1.0);
      if (ilo <= 1000 && 1000 < ihi) {
        // x is zero at the point 1000, where y equals the peak height
        CHECK(reference[1000] == (*pk)(0.0, fwhm));
      }
      INFO("profile " << pk->type() << ", window [" << ilo << ", " << ihi
                      << ")");
      testAllKernels([&] {
        QuantityType actual(npts, 0.0);
        pk->addRDFPeak(actual.data(), ilo, ihi, 0, rstep, dist, fwhm, 1.0);
        // relative to the peak height, the reference may be all zero
        CHECK(maxRelativeError(actual, reference, (*pk)(0.0, fwhm)) <=
              KERNEL_TOLERANCE);
      });
    }
  }
}

namespace {

/// Gaussian profile with a changed operator(), which must not use the kernel.
class DoubledGaussianProfile : public GaussianProfile {
 public:
  double operator()(double x, double fwhm) const override {
    return 2 * this->GaussianProfile::operator()(x, fwhm);
  }
};

/// Cropped profile with a changed operator(), which must not use the kernel.
class DoubledCroppedGaussianProfile : public CroppedGaussianProfile {
 public:
  double operator()(double x, double fwhm) const override {
    return 2 * this->CroppedGaussianProfile::operator()(x, fwhm);
  }
};

/// Gaussian profile that keeps operator() and asks for the kernel.
class KernelGaussianProfile : public GaussianProfile {
 protected:
  KernelShape kernelShape() const override { return KernelShape::Gaussian; }
};

QuantityType rdfPeak(const PeakProfile& pk) {
  QuantityType rv(300, 0.0);
  pk.addRDFPeak(rv.data(), 50, 250, 900, 0.01, 10.5, 0.37, 1.5);
  return rv;
}

}  // namespace

TEST_CASE("TestCalculationKernel::test_derived_profiles",
          "[CalculationKernel]") {
  testAllKernels([] {
    const QuantityType gaussian = rdfPeak(GaussianProfile());
    const QuantityType cropped = rdfPeak(CroppedGaussianProfile());
    QuantityType doubled(gaussian);
    for (double& y : doubled) y *= 2;
    QuantityType doubledcropped(cropped);
    for (double& y : doubledcropped) y *= 2;
    CHECK(maxRelativeError(rdfPeak(DoubledGaussianProfile()), doubled) <=
          KERNEL_TOLERANCE);
    CHECK(maxRelativeError(rdfPeak(DoubledCroppedGaussianProfile()),
                           doubledcropped) <= KERNEL_TOLERANCE);
    CHECK(rdfPeak(KernelGaussianProfile()) == gaussian);
  });
}

TEST_CASE("TestCalculationKernel::test_available", "[CalculationKernel]") {
  const std::vector<std::string> names = availableCalculationKernels();
  const auto has = [&](const char* name) {
    return std::ranges::find(names, name) != names.end();
  };
  REQUIRE(!names.empty());
  // The scalar kernel is the last resort of the CPU.  The CUDA kernels
  // follow it, so that they are never the default.
  const size_t cntcpu = names.size() - (has("cuda") ? 2 : 0);
  CHECK(names[cntcpu - 1] == "scalar");
  CHECK(has("cuda") == has("cuda-mixed"));
  if (has("cuda")) {
    CHECK(names[cntcpu] == "cuda");
    CHECK(names[cntcpu + 1] == "cuda-mixed");
  }
  const std::vector<std::string> known = {"avx512", "avx2", "sse2",      "neon",
                                          "scalar", "cuda", "cuda-mixed"};
  for (const std::string& kname : names) {
    INFO("kernel " << kname);
    CHECK(std::ranges::count(names, kname) == 1);
    CHECK(std::ranges::find(known, kname) != known.end());
  }
  // The x86-64 kernels are built together and wider ones need newer CPUs.
  if (has("avx512")) {
    CHECK(has("avx2"));
  }
  if (has("avx2")) {
    CHECK(has("sse2"));
  }
  CHECK(!(has("sse2") && has("neon")));
}

TEST_CASE("TestCalculationKernel::test_selection", "[CalculationKernel]") {
  KernelGuard guard;
  const std::vector<std::string> names = availableCalculationKernels();
  CHECK(std::ranges::find(names, getCalculationKernel()) != names.end());
  for (const std::string& kname : names) {
    setCalculationKernel(kname);
    CHECK(kname == getCalculationKernel());
  }
  // Names are lowercase and kernels of other CPUs are not available.
  const std::string active = getCalculationKernel();
  for (const char* invalid : {"", "sse", "avx", "AVX2", "Scalar", "sve"}) {
    INFO("kernel '" << invalid << "'");
    CHECK_THROWS_AS(setCalculationKernel(invalid), std::invalid_argument);
    CHECK(active == getCalculationKernel());
  }
  if (std::ranges::find(names, "sse2") != names.end()) {
    CHECK_THROWS_AS(setCalculationKernel("neon"), std::invalid_argument);
  } else {
    CHECK_THROWS_AS(setCalculationKernel("sse2"), std::invalid_argument);
  }
  // The CUDA kernels tell why they are not available.
  if (std::ranges::find(names, "cuda") == names.end()) {
    for (const char* cuda : {"cuda", "cuda-mixed"}) {
      INFO("kernel '" << cuda << "'");
      try {
        setCalculationKernel(cuda);
        FAIL("The kernel was taken without a device.");
      } catch (const std::invalid_argument& e) {
        const std::string what = e.what();
        INFO(what);
        CHECK(what.find("is not available: ") != std::string::npos);
        CHECK(what.find("use one of") == std::string::npos);
      }
      CHECK(active == getCalculationKernel());
    }
  }
}

TEST_CASE("TestCalculationKernel::test_match_scalar", "[CalculationKernel]") {
  KernelGuard guard;
  for (const KernelCase& kc : KERNEL_CASES) {
    setCalculationKernel("scalar");
    const std::vector<QuantityType> reference = computeCase(kc);
    INFO("case " << kc.name);
    testAllKernels([&] {
      const std::vector<QuantityType> actual = computeCase(kc);
      REQUIRE(actual.size() == reference.size());
      for (size_t i = 0; i < actual.size(); ++i) {
        INFO("array " << i);
        CHECK(maxRelativeError(actual[i], reference[i]) <= KERNEL_TOLERANCE);
      }
    });
  }
}

#ifdef LIBDIFFPY_TEST_KERNEL_INTERNALS
namespace {

/// True when both arrays keep the fill value at the same indices.
bool sameUntouched(const QuantityType& actual, const QuantityType& reference,
                   double fill) {
  if (actual.size() != reference.size()) return false;
  for (size_t i = 0; i < actual.size(); ++i) {
    if ((actual[i] == fill) != (reference[i] == fill)) return false;
  }
  return true;
}

}  // namespace

TEST_CASE("TestCalculationKernel::test_gaussian_poly_window",
          "[CalculationKernel]") {
  using namespace diffpy::srreal::kernels;
  KernelGuard guard;
  setCalculationKernel("scalar");
  const auto& scalar = activeCalculationKernel();
  GaussianProfile gaussian;
  CroppedGaussianProfile cropped;
  cropped.setPrecision(1e-3);
  const PeakProfile* profiles[] = {&gaussian, &cropped};
  const std::pair<double, double> peaks[] = {
    {2.153, 0.086}, {5.719, 0.22}, {101.123, 0.357}};
  for (const auto* profile : profiles) {
    for (const auto& [d, w] : peaks) {
      INFO("profile " << profile->type() << ", dist " << d << ", fwhm " << w);
      const double step = 0.005;
      const int n = 625;
      const int offset = int(d / step) - n / 2;
      const GaussianWindowArgs args{nullptr,
                                    3,
                                    n - 4,
                                    offset,
                                    step,
                                    d,
                                    w,
                                    -1.5,
                                    (*profile)(0.0, w),
                                    profile == &cropped,
                                    profile->xboundhi(1.0)};
      auto window = [&](double dist, double fwhm) {
        QuantityType out(n);
        profile->addRDFPeak(out.data(), args.ilo, args.ihi, offset, step, dist,
                            fwhm, args.scale);
        return out;
      };
      const double h = 1e-5 * w;
      auto difference = [&](double dd, double dw) {
        auto plus = window(d + dd, w + dw);
        const auto minus = window(d - dd, w - dw);
        for (int i = 0; i < n; ++i) plus[i] = (plus[i] - minus[i]) / (2 * h);
        return plus;
      };
      auto poly = [&](double c0, double c1, double c2) {
        QuantityType out(n, 0.0);
        const DerivativeRow row{out.data(), c0, c1, c2};
        scalar.gaussianPolyWindow({args, &row, 1});
        return out;
      };
      const double b = 4 * std::numbers::ln2 / (w * w);
      const auto value = poly(1, 0, 0);
      const auto ddist = poly(-1 / d, 2 * b, 0);
      const auto dfwhm = poly(-1 / w, 0, 2 * b / w);
      CHECK(value == window(d, w));
      CHECK(maxRelativeError(ddist, difference(h, 0)) <= 1e-8);
      CHECK(maxRelativeError(dfwhm, difference(0, h)) <= 1e-8);
      if (args.cropped) {
        const double bound = profile->xboundhi(w);
        for (int i = 0; i < n; ++i) {
          const double x = std::abs((args.rlosteps + i) * step - d);
          // The cutoff must stay between the same grid points for both steps.
          REQUIRE(std::abs(x - bound) > 2 * h);
          if (x < bound) continue;
          CHECK(value[i] == 0.0);
          CHECK(ddist[i] == 0.0);
          CHECK(dfwhm[i] == 0.0);
        }
      }
    }
  }
}

TEST_CASE("TestCalculationKernel::test_gaussian_poly_kernels",
          "[CalculationKernel]") {
  using namespace diffpy::srreal::kernels;
  KernelGuard guard;
  setCalculationKernel("scalar");
  const auto& scalar = activeCalculationKernel();
  const double fill = 0.25;
  for (const auto& name : availableCalculationKernels()) {
    INFO("kernel " << name);
    setCalculationKernel(name);
    const auto& kernel = activeCalculationKernel();
    auto check = [&](int lo, int hi, double d, double w, bool cropped) {
      INFO("window [" << lo << ", " << hi << "), dist " << d << ", fwhm " << w
                      << ", cropped " << cropped);
      const GaussianWindowArgs peak{nullptr, lo,   hi,  100,     0.01, d,
                                    w,       -1.5, 2.0, cropped, 1.5};
      QuantityType a(hi + 11, fill), b = a, c = a;
      const DerivativeRow rows[] = {{a.data(), 0.4, -1.3, 2.5},
                                    {b.data(), -3.5, 2.1, 0},
                                    {c.data(), 0, 0, -0.7}};
      kernel.gaussianPolyWindow({peak, rows, 3});
      for (auto row : rows) {
        const QuantityType actual(row.out, row.out + a.size());
        QuantityType expected(a.size(), 0.0);
        row.out = expected.data();
        if (w > 0.0) scalar.gaussianPolyWindow({peak, &row, 1});
        // A nonzero starting value reveals whether the kernel adds to it.
        for (double& y : expected) y += fill;
        CHECK(maxRelativeError(actual, expected) <= KERNEL_TOLERANCE);
        CHECK(sameUntouched(actual, expected, fill));
        QuantityType single(a.size(), fill);
        row.out = single.data();
        kernel.gaussianPolyWindow({peak, &row, 1});
        CHECK(maxRelativeError(single, expected) <= KERNEL_TOLERANCE);
      }
    };
    for (bool cropped : {false, true}) {
      for (double w : {-0.5, 0.0, 0.12, 0.68}) check(3, 528, 3.657, w, cropped);
      // Every window length up to 641 points.
      for (int n = 0; n <= 641; ++n) {
        const int lo = n % 5;
        check(lo, lo + n, (100 + lo + n * 0.5 + 0.37) * 0.01,
              std::max(8, n) * 0.01 / 4, cropped);
      }
      // Windows that extend far from the peak.
      check(0, 2000, 11.0, 0.05, cropped);
      check(0, 1010, 11.0, 0.05, cropped);
      check(990, 2000, 11.0, 0.05, cropped);
      check(1500, 2000, 11.0, 0.05, cropped);
    }
    QuantityType out(24, fill);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const DerivativeRow row{out.data(), 1.0, 1.0, 1.0};
    kernel.gaussianPolyWindow(
      {{nullptr, 1, 23, 0, 0.01, 0.1, nan, 1.0, 1.0, false, 1.5}, &row, 1});
    CHECK(out.front() == fill);
    CHECK(out.back() == fill);
    for (int i = 1; i < 23; ++i) CHECK(std::isnan(out[i]));
  }
}

TEST_CASE("TestCalculationKernel::test_width_gradient", "[CalculationKernel]") {
  using namespace diffpy::srreal::kernels;
  using Catch::Matchers::WithinRel;
  for (const auto kind : {PairWidthArgs::Jeong, PairWidthArgs::DebyeWaller,
                          PairWidthArgs::Constant}) {
    INFO("model " << int(kind));
    const PairWidthArgs w{kind, 0.3, 1.2, 0.07, 0.04, 0.21};
    const double d = 3.2, msd = 0.017;
    const auto g = widthGradient(w, d, msd);
    CHECK(g.width == widthOf(w, d, msd));
    const double h = 1e-6;
    auto partial = [&](double PairWidthArgs::* member) {
      auto plus = w, minus = w;
      plus.*member += h;
      minus.*member -= h;
      return (widthOf(plus, d, msd) - widthOf(minus, d, msd)) / (2 * h);
    };
    const double ddist =
      (widthOf(w, d + h, msd) - widthOf(w, d - h, msd)) / (2 * h);
    const double dmsd =
      (widthOf(w, d, msd + h) - widthOf(w, d, msd - h)) / (2 * h);
    const double tol = 1e-8;
    CHECK_THAT(g.ddist, WithinRel(ddist, tol));
    CHECK_THAT(g.dmsd, WithinRel(dmsd, tol));
    CHECK_THAT(g.ddelta1, WithinRel(partial(&PairWidthArgs::delta1), tol));
    CHECK_THAT(g.ddelta2, WithinRel(partial(&PairWidthArgs::delta2), tol));
    CHECK_THAT(g.dqbroad, WithinRel(partial(&PairWidthArgs::qbroad), tol));
    CHECK_THAT(g.dqbroadsep,
               WithinRel(partial(&PairWidthArgs::qbroadsep), tol));
    CHECK_THAT(g.dwidth, WithinRel(partial(&PairWidthArgs::width), tol));
  }
}

TEST_CASE("TestCalculationKernel::test_width_gradient_limits",
          "[CalculationKernel]") {
  using namespace diffpy::srreal::kernels;
  auto check = [](const PairWidthArgs& w, double d, double msd, double ddist,
                  double dqbroadsep) {
    INFO("model " << int(w.kind) << ", dist " << d << ", msd " << msd);
    const auto g = widthGradient(w, d, msd);
    CHECK(g.width == widthOf(w, d, msd));
    CHECK(g.ddist == ddist);
    CHECK(g.dmsd == 0.0);
    CHECK(g.ddelta1 == 0.0);
    CHECK(g.ddelta2 == 0.0);
    CHECK(g.dqbroad == 0.0);
    CHECK(g.dqbroadsep == dqbroadsep);
    CHECK(g.dwidth == 0.0);
  };
  const PairWidthArgs jeong{PairWidthArgs::Jeong, 0, 4, 0, 0.125, 0};
  // Where the Jeong sharpening factor is not positive the width is zero
  // and so is every derivative.
  for (double d : {0.0, 1.0, 2.0}) check(jeong, d, 0.02, 0, 0);
  for (double msd : {-0.01, 0.0}) {
    check(jeong, 4.0, msd, 0.125, 4.0);
    check({PairWidthArgs::DebyeWaller}, 4.0, msd, 0, 0);
  }
}

TEST_CASE("TestCalculationKernel::test_lattice_tangent",
          "[CalculationKernel]") {
  using namespace diffpy::srreal::kernels;
  using Catch::Matchers::WithinAbs;
  using enum LatticeParameter;
  const LatticeParameter parameters[] = {A, B, C, Alpha, Beta, Gamma};
  for (bool rotated : {false, true}) {
    Lattice L;
    if (rotated) L.setLatBase({2, -2, 1}, {1, 2, 2}, {-2, -1, 2});
    L.setLatPar(3.2, 4.6, 5.7, 81, 103, 72);
    for (int k = 0; k < 6; ++k) {
      INFO("rotated " << rotated << ", parameter " << k);
      auto shifted = [&](double step) {
        Lattice rv = L;
        double p[] = {L.a(), L.b(), L.c(), L.alpha(), L.beta(), L.gamma()};
        p[k] += step;
        rv.setLatPar(p[0], p[1], p[2], p[3], p[4], p[5]);
        return rv;
      };
      const double h = 1e-4;
      const auto plus = shifted(h), minus = shifted(-h);
      const auto dB = (plus.base() - minus.base()) / (2 * h);
      const auto expected = R3::prod(L.recbase(), dB);
      const auto M = latticeTangent(L, parameters[k]);
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
          CHECK_THAT(M(i, j), WithinAbs(expected(i, j), 1e-10));
      const double dlogv =
        (std::log(plus.volume()) - std::log(minus.volume())) / (2 * h);
      CHECK_THAT(M(0, 0) + M(1, 1) + M(2, 2), WithinAbs(dlogv, 2e-10));
    }
  }
}

TEST_CASE("TestCalculationKernel::test_window_lengths", "[CalculationKernel]") {
  using namespace diffpy::srreal::kernels;
  KernelGuard guard;
  setCalculationKernel("scalar");
  const CalculationKernel& scalar = activeCalculationKernel();
  // around the vector and the reseed block sizes of all kernels,
  // including the longest last block of 80, 160 or 320 points
  const std::vector<int> lengths = {0,   1,   2,   3,   4,   5,   7,   8,   9,
                                    15,  16,  17,  63,  64,  65,  79,  80,  81,
                                    127, 128, 129, 159, 160, 161, 255, 256, 257,
                                    300, 319, 320, 321, 511, 512, 513, 600};
  const double fill = 0.25;
  const int padding = 20;
  testAllKernels([&] {
    const CalculationKernel& kernel = activeCalculationKernel();
    for (int n : lengths) {
      for (int lo : {0, 1, 3}) {
        const int hi = lo + n;
        // one Gaussian peak across the window
        for (bool cropped : {false, true}) {
          INFO("lo " << lo << ", n " << n << ", cropped " << cropped);
          QuantityType reference(hi + padding, fill);
          QuantityType actual(reference);
          const int rlosteps = 100;
          const double rstep = 0.01;
          GaussianWindowArgs args = {
            .out = reference.data(),
            .ilo = lo,
            .ihi = hi,
            .rlosteps = rlosteps,
            .rstep = rstep,
            .dist = (rlosteps + lo + 0.5 * n + 0.37) * rstep,
            .fwhm = std::max(n, 8) * rstep / 4,
            .scale = -1.5,
            .peakheight = 1.0,
            .cropped = cropped,
            .halfboundrel = 1.5,
          };
          scalar.gaussianWindow(args);
          args.out = actual.data();
          kernel.gaussianWindow(args);
          CHECK(maxRelativeError(actual, reference) <= KERNEL_TOLERANCE);
          CHECK(sameUntouched(actual, reference, fill));
        }
        // Debye sum over the whole range and stopped at kq = 298 or 115.
        // The scale is negative when a calculator removes a pair.
        std::vector<double> sf(hi);
        for (int kq = 0; kq < hi; ++kq) sf[kq] = std::exp(-0.01 * kq);
        // Several equal pairs add what one pair adds that many times.
        for (double scale : {2.0, -2.0}) {
          for (double prec : {0.0, 1e-3, 0.1}) {
            for (int count : {1, 3}) {
              INFO("lo " << lo << ", n " << n << ", scale " << scale
                         << ", prec " << prec << ", count " << count);
              QuantityType reference(hi + padding, fill);
              QuantityType actual(reference);
              DebyeSumArgs args = {
                .out = reference.data(),
                .kqlo = lo,
                .kqhi = hi,
                .qstep = 0.05,
                .dist = 1.7,
                .dwsigma = 0.1,
                .scale = scale,
                .prec = prec,
                .sf0 = sf.data(),
                .sf1 = sf.data(),
              };
              for (int k = 0; k < count; ++k) scalar.debyeSum(args);
              args.out = actual.data();
              args.count = count;
              kernel.debyeSum(args);
              CHECK(maxRelativeError(actual, reference) <= KERNEL_TOLERANCE);
              CHECK(sameUntouched(actual, reference, fill));

              // Check both a fixed-distance peak and one with mixed rows.
              for (double c1 : {0.0, -1.3}) {
                QuantityType first(hi + padding, fill), second(first);
                const DerivativeRow rows[] = {{first.data(), 0.4, 0.0, 0.17},
                                              {second.data(), -0.3, c1, -0.04}};
                kernel.debyeDerivative({args, rows, 2});
                for (auto row : rows) {
                  const QuantityType derivative(row.out,
                                                row.out + first.size());
                  std::ranges::fill(reference, fill);
                  for (int k = lo; k < hi; ++k) {
                    const double q = k * args.qstep;
                    const double x = q * args.dist, dwq = args.dwsigma * q;
                    const double t =
                      (scale / args.dist) * std::exp(-0.5 * dwq * dwq) *
                      (args.sf0[k] * args.occ0) * (args.sf1[k] * args.occ1);
                    if (std::abs(t) <= prec) break;
                    reference[k] += count * t *
                                    ((row.c0 + row.c2 * q * q) * std::sin(x) +
                                     row.c1 * q * std::cos(x));
                  }
                  CHECK(maxRelativeError(derivative, reference) <=
                        KERNEL_TOLERANCE);
                  CHECK(sameUntouched(derivative, reference, fill));
                  CHECK(sameUntouched(derivative, actual, fill));
                  QuantityType single(first.size(), fill);
                  row.out = single.data();
                  kernel.debyeDerivative({args, &row, 1});
                  CHECK(maxRelativeError(single, reference) <=
                        KERNEL_TOLERANCE);
                }
              }
            }
          }
        }
      }
    }
  });
}

TEST_CASE("TestCalculationKernel::test_long_distance_debye_sine_rows",
          "[CalculationKernel]") {
  using namespace diffpy::srreal::kernels;
  constexpr double dq = std::numbers::pi / 112;
  constexpr int nq = int(32 / dq) + 1;
  const QuantityType sf(nq, 1.0);
  testAllKernels([&] {
    // A step of 2, 4 or 8 lanes is close to a multiple of pi.
    for (double dist : {56.0056, 84.0, 98.02}) {
      const DebyeSumArgs args{nullptr, 1,   nq,  dq,        dist,
                              0.02,    1.0, 0.0, sf.data(), sf.data()};
      for (int nrows : {1, 2}) {
        CAPTURE(dist, nrows);
        QuantityType first(nq), second(nq);
        const DerivativeRow rows[] = {{first.data(), 0.4, 0.0, 0.17},
                                      {second.data(), -0.3, 0.0, -0.04}};
        activeCalculationKernel().debyeDerivative({args, rows, nrows});
        // Scale by the amplitude so the bound also holds at sine zeros.
        long double worst = 0;
        for (int k = 1; k < nq; ++k) {
          const long double q = k * static_cast<long double>(dq);
          const long double dwq = args.dwsigma * q;
          const auto t = std::exp(-0.5L * dwq * dwq) / dist;
          const auto sine = std::sin(q * dist);
          for (int j = 0; j < nrows; ++j) {
            const auto& row = rows[j];
            const auto amp = t * (row.c0 + row.c2 * q * q);
            const auto error =
              std::abs(row.out[k] - amp * sine) / std::abs(amp);
            if (!std::isfinite(error)) FAIL("Nonfinite error at Q index " << k);
            worst = std::max(worst, error);
          }
        }
        CHECK(worst <= KERNEL_TOLERANCE);
      }
    }
  });
}

TEST_CASE("TestCalculationKernel::test_bond_candidates",
          "[CalculationKernel]") {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  const double d2lo = 0.25;
  const double d2hi = 4.0;
  // squares of 0.5 and 2.0 are the exact bounds
  const std::vector<double> pattern = {0.5,
                                       std::nextafter(0.5, 0.0),
                                       std::nextafter(0.5, 1.0),
                                       2.0,
                                       std::nextafter(2.0, 1.0),
                                       std::nextafter(2.0, 3.0),
                                       nan,
                                       -1.0,
                                       0.0,
                                       3.0,
                                       inf,
                                       -0.5,
                                       nan};
  const std::vector<int> lengths = {0, 1, 2,  3,  4,  5,  7,
                                    8, 9, 15, 16, 17, 31, 100};
  testAllKernels([&] {
    const diffpy::srreal::kernels::CalculationKernel& kernel =
      diffpy::srreal::kernels::activeCalculationKernel();
    for (int n : lengths) {
      for (int shift = 0; shift < 3; ++shift) {
        for (int axis = 0; axis < 3; ++axis) {
          INFO("n = " << n << ", shift " << shift << ", axis " << axis);
          std::vector<double> xyz[3];
          for (std::vector<double>& c : xyz) c.assign(n, 0.0);
          std::vector<int> expected;
          for (int i = 0; i < n; ++i) {
            const double v = pattern[(i + shift) % pattern.size()];
            xyz[axis][i] = v;
            const double d2 = v * v;
            if (std::isnan(d2) || (d2lo <= d2 && d2 <= d2hi)) {
              expected.push_back(i);
            }
          }
          std::vector<int> idx(n + 1, -1);
          diffpy::srreal::kernels::BondCandidatesArgs args;
          args.x = xyz[0].data();
          args.y = xyz[1].data();
          args.z = xyz[2].data();
          args.n = n;
          args.ox = 0.0;
          args.oy = 0.0;
          args.oz = 0.0;
          args.d2lo = d2lo;
          args.d2hi = d2hi;
          args.idx = idx.data();
          const int m = kernel.bondCandidates(args);
          REQUIRE(m == int(expected.size()));
          CHECK(std::vector<int>(idx.begin(), idx.begin() + m) == expected);
          CHECK(-1 == idx[n]);
        }
      }
    }
    std::vector<double> x(9, 1.0), y(9, -2.0), z(9, 2.0);
    std::vector<int> idx(9);
    diffpy::srreal::kernels::BondCandidatesArgs args = {
      x.data(), y.data(), z.data(), 9, -1.0, 2.0, 0.0, d2lo, d2hi, idx.data()};
    CHECK(9 == kernel.bondCandidates(args));
    // z + oz is exactly the next double above 2
    args.oz = std::nextafter(2.0, 3.0) - 2.0;
    CHECK(0 == kernel.bondCandidates(args));
  });
}
#endif  // LIBDIFFPY_TEST_KERNEL_INTERNALS
