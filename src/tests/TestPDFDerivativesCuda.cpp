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

#include <catch2/catch_template_test_macros.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <tuple>
#include <type_traits>

#if __has_include(<diffpy/srreal/kernels/PairTable.hpp>)
#include <diffpy/srreal/kernels/PairTable.hpp>
#define LIBDIFFPY_TEST_PAIR_TABLE
#endif

#include "pdf_derivative_test_helpers.hpp"

using namespace derivtests;

namespace {

void skipWithoutDevice() {
  KernelGuard guard;
  try {
    setCalculationKernel("cuda");
  } catch (const std::invalid_argument& e) {
    SKIP(e.what());
  }
}

// Read the protected pair statistics without deriving from the calculator.
struct Inspect : PairQuantity {
  static const auto& state(const PairQuantity& calc) {
    return calc.*&Inspect::mallpairs;
  }
};

auto statistics(const PairQuantity& calc) {
  const auto& s = Inspect::state(calc);
  return std::tuple{s.ondevice, s.pairs, s.peaks, calc.getEvaluatorType(),
                    calc.getEvaluatorTypeUsed()};
}

void checkBits(const Rows& actual, const Rows& reference) {
  REQUIRE(actual.size() == reference.size());
  for (size_t i = 0; i < actual.size(); ++i) {
    INFO("row " << i);
    CHECK(sameBits(actual[i], reference[i]));
  }
}

// Keep the value fixed so the envelope and occupancy terms agree exactly.
void compare(auto& calc, const auto& request) {
  KernelGuard guard;
  setCalculationKernel(availableCalculationKernels().front());
  const auto expected = calc.getPDFDerivatives(request);
  REQUIRE(expected.size() == request.size());
  const auto value = calc.value(), pdf = calc.getPDF();
  const auto before = statistics(calc);
  for (const std::string kernel : {"cuda", "cuda-mixed"}) {
    INFO(kernel);
    setCalculationKernel(kernel);
    const auto rows = calc.getPDFDerivatives(request);
    REQUIRE(rows.size() == request.size());
    double worst = 0.0, neighbor = 0.0;
    size_t worstRow = 0;
    for (size_t i = 0; i < rows.size(); ++i) {
      double scale = 0;
      for (double x : expected[i]) scale = std::max(scale, std::abs(x));
      // For a vanishing tensor component or translation, use the last
      // nonzero row as an absolute scale.
      if (scale > 0) neighbor = scale;
      const double error = maxRelativeError(rows[i], expected[i], neighbor);
      if (error > worst) {
        worst = error;
        worstRow = i;
      }
    }
    {
      INFO("largest error " << worst << " in row " << worstRow);
      CHECK(worst <= (kernel == "cuda" ? 1e-11 : 1e-5));
    }
    checkBits(calc.getPDFDerivatives(request), rows);
    // The large dimer request only needs one check on each side of a batch.
    for (size_t i = 0; i < rows.size(); ++i) {
      if (rows.size() > 128 && i && i + 1 < rows.size()) continue;
      INFO("row " << i);
      CHECK(sameBits(rows[i], calc.getPDFDerivatives({request[i]}).at(0)));
    }
    CHECK(sameBits(calc.value(), value));
    CHECK(sameBits(calc.getPDF(), pdf));
    CHECK(statistics(calc) == before);
  }
}

}  // namespace

TEMPLATE_TEST_CASE("TestPDFDerivativesCuda::test_parameters", "[cuda]",
                   PDFCalculator, DebyePDFCalculator) {
  skipWithoutDevice();
  KernelGuard guard;
  setCalculationKernel(availableCalculationKernels().front());
  const auto s = triclinic();
  s->at(0).occupancy = 0.41;
  const auto crystal = asCrystal(*s);
  for (auto& a : *crystal) makeIsotropic(a);
  REQUIRE(crystal->siteMultiplicity(0) > 1);
  const Form forms[] = {
    {"cluster", asCluster(*s)}, {"periodic", s}, {"crystal", crystal}};
  for (const auto& [name, form] : forms) {
    INFO(name);
    for (const std::string model : {"jeong", "constant", "debye-waller"}) {
      INFO(model);
      TestType calc;
      setupEnvelopes(calc);
      Parameters params = {{"occupancy", 0}, {"uiso", 5}, {"occupancy", 5}};
      auto append = [&](const Parameters& more) {
        params.insert(params.end(), more.begin(), more.end());
      };
      if (model == "constant") {
        setupConstant(calc);
        if constexpr (std::is_same_v<TestType, PDFCalculator>)
          calc.setPeakProfileByType("croppedgaussian");
        params.push_back({"width"});
      } else if (model == "debye-waller")
        setupDebyeWaller(calc);
      else
        append(JEONG);
      if (name != "cluster") append(LATTICE);
      if (name != "crystal") {
        append(siteParameters(POSITIONS, 0, 5));
        append(siteParameters(DISPLACEMENTS, 0, 5));
      }
      append(ENVELOPES);
      calc.eval(form);
      compare(calc, params);
    }
  }
}

TEMPLATE_TEST_CASE("TestPDFDerivativesCuda::test_shared_variables", "[cuda]",
                   PDFCalculator, DebyePDFCalculator) {
  skipWithoutDevice();
  const auto s = largeCell();
  const Form forms[] = {{"cluster", asCluster(*s)}, {"periodic", s}};
  for (const auto& [name, form] : forms) {
    INFO(name);
    TestType calc;
    setupLarge(calc);
    const auto original = calc.eval(form);
    auto moved = form->clone();
    sourceSites(*moved)[0].xyz_cartn[0] += 0.012;
    calc.eval(moved);
    REQUIRE(calc.getEvaluatorTypeUsed() == OPTIMIZED);
    PDFVariable all, translation, even;
    Variables vars;
    for (int i = 0; i < form->countSites(); ++i) {
      all.push_back({{"uiso", i}, 1.0});
      translation.push_back({{"x", i}, 1.0});
      if (i % 2) continue;
      even.push_back(all.back());
      vars.push_back({{{"x", i}, 0.5}, {{"x", i + 1}, 1.0}});
      vars.push_back({{{"uiso", i + 1}, 0.2}, {{"occupancy", i}, -0.4}});
    }
    PDFVariable mixed = {{{"delta2"}, 0.7}, {{"u12", 0}, -0.01},
                         {{"scale"}, 0.2},  {{"occupancy", 5}, 0.3},
                         {{"z", 5}, -0.4},  {{"delta2"}, 0.4}};
    if (name == "periodic") {
      mixed.push_back({{"a"}, 0.5});
      mixed.push_back({{"gamma"}, -0.3});
    }
    vars.insert(vars.end(), {all, translation, even, mixed, mixed, {}});
    // Split both an all-pairs item and a group with the same two sites.
    for (int k = 1; k <= 15; ++k) {
      vars.push_back({{{"uiso", 0}, 0.1 * k}, {{"z", 1}, 0.3}});
      vars.push_back({{{"delta1"}, 0.1 * k}, {{"qbroad"}, -0.03}});
    }
    compare(calc, vars);
    CHECK(maxRelativeError(calc.eval(form), original) <= 1e-11);
    CHECK(calc.getEvaluatorTypeUsed() == OPTIMIZED);
  }
}

TEMPLATE_TEST_CASE("TestPDFDerivativesCuda::test_coincident_peak_order",
                   "[cuda]", PDFCalculator, DebyePDFCalculator) {
  skipWithoutDevice();
  auto s = std::make_shared<AtomicStructureAdapter>();
  Atom a;
  a.atomtype = "Ni";
  a.uij_cartn = 0.005 * R3::identity();
  for (int i = 0; i < 6; ++i) {
    a.xyz_cartn[0] = 0.125 * i;
    s->append(a);
  }
  TestType calc;
  calc.setRmax(2.0);
  calc.eval(s);
  // The first three pairs set the order of overlapping peaks even when
  // only the last three sites contribute to the requested row.
  const PDFVariable tied = {
    {{"uiso", 3}, 1.0}, {{"uiso", 4}, 1.0}, {{"uiso", 5}, 1.0}};
  compare(calc, Variables{tied, {{{"delta2"}, 1.0}}});
}

TEMPLATE_TEST_CASE("TestPDFDerivativesCuda::test_row_batches", "[cuda]",
                   PDFCalculator, DebyePDFCalculator) {
  skipWithoutDevice();
  auto s = std::make_shared<AtomicStructureAdapter>();
  Atom a;
  a.atomtype = "Ni";
  a.uij_cartn = 0.005 * R3::identity();
  Parameters params;
  for (int i = 0; i < 1026; ++i) {
    a.xyz_cartn[0] = 10 * (i / 2) + 2 * (i % 2);
    // Distinct occupancies also split the Debye factors into Q tiles.
    if constexpr (std::is_same_v<TestType, DebyePDFCalculator>)
      a.occupancy = 0.5 + i * 0.0004;
    s->append(a);
    params.push_back({"x", i});
    params.push_back({"uiso", i});
  }
  TestType calc;
  calc.setRmax(4.1);
  if constexpr (std::is_same_v<TestType, DebyePDFCalculator>) {
    calc.setRstep(0.1);
    calc.setQmax(25);
    calc.setQstep(0.006);
  } else
    calc.setRstep(0.001);
  calc.setMaxExtension(0);
  calc.eval(s);
  REQUIRE(params.size() * calc.value().size() > (8 << 20));
  compare(calc, params);
}

TEMPLATE_TEST_CASE("TestPDFDerivativesCuda::test_kernel_switch_and_mask",
                   "[cuda]", PDFCalculator, DebyePDFCalculator) {
  skipWithoutDevice();
  KernelGuard guard;
  const auto cpu = availableCalculationKernels().front();
  const auto s = largeCell();
  const Parameters params = {{"x", 0}, {"uiso", 5}, {"delta2"}, {"a"}};
  for (const std::string kernel : {"cuda", "cuda-mixed"}) {
    INFO(kernel);
    for (bool mask : {false, true}) {
      INFO("mask " << mask);
      TestType calc;
      setupLarge(calc);
      if (mask) calc.setPairMask(0, 5, false);
      setCalculationKernel(cpu);
      const auto value = calc.eval(s);
      const auto reference = calc.getPDFDerivatives(params);
      const auto before = statistics(calc);
#ifdef LIBDIFFPY_TEST_PAIR_TABLE
      auto workspace = [&] {
        return Inspect::state(calc).pairsum->workspace();
      };
      const auto* initial = workspace();
#endif
      setCalculationKernel(kernel);
      const auto device = calc.getPDFDerivatives(params);
      CHECK(statistics(calc) == before);
      CHECK(sameBits(value, calc.value()));
#ifdef LIBDIFFPY_TEST_PAIR_TABLE
      CHECK((workspace() == initial) == mask);
#endif
      if (mask)
        checkBits(device, reference);
      else if (kernel == "cuda-mixed")
        CHECK(device != reference);
      const auto updated = calc.eval(s);
      CHECK(Inspect::state(calc).ondevice == !mask);
      CHECK(maxRelativeError(updated, value) <=
            (kernel == "cuda" ? 1e-11 : 1e-5));
      checkBits(calc.getPDFDerivatives(params), device);
      // A new periodic list also needs a new reverse index.
      if (!mask) {
        calc.eval(triclinic());
        compare(calc, params);
        calc.eval(s);
        checkBits(calc.getPDFDerivatives(params), device);
      }
      const auto after = statistics(calc);
#ifdef LIBDIFFPY_TEST_PAIR_TABLE
      const auto* current = workspace();
#endif
      setCalculationKernel(cpu);
      checkBits(calc.getPDFDerivatives(params), reference);
      CHECK(statistics(calc) == after);
      CHECK(sameBits(calc.value(), updated));
#ifdef LIBDIFFPY_TEST_PAIR_TABLE
      CHECK(workspace() == current);
#endif
      CHECK(sameBits(calc.eval(s), value));
      CHECK_FALSE(Inspect::state(calc).ondevice);
    }
  }
}

TEMPLATE_TEST_CASE("TestPDFDerivativesCuda::test_narrow_peaks_and_recovery",
                   "[cuda]", PDFCalculator, DebyePDFCalculator) {
  skipWithoutDevice();
  KernelGuard guard;
  auto s = std::make_shared<AtomicStructureAdapter>();
  Atom a;
  a.atomtype = "Ni";
  s->append(a);
  a.xyz_cartn[0] = 1.33345;
  s->append(a);
  TestType calc;
  setupConstant(calc);
  calc.setRstep(0.013);
  calc.setQmax(21);
  calc.setEvaluatorType(BASIC);
  const Parameters params = {{"x", 1}, {"width"}};
  if constexpr (std::is_same_v<TestType, PDFCalculator>) {
    // The positive and negative lobes nearly cancel in the Q filter.
    calc.setDoubleAttr("width", 0.019);
    calc.eval(s);
    compare(calc, params);
    // A single grid point in the peak window.
    s->at(1).xyz_cartn[0] = 1.3;
    calc.setDoubleAttr("width", 0.0001);
  } else {
    // A pair of zero width still contributes when its distance changes.
    calc.setDoubleAttr("width", 0.);
    calc.eval(s);
    compare(calc, params);
    calc.setDoubleAttr("width", 0.21);
  }
  calc.eval(s);
  compare(calc, params);
  for (const std::string kernel : {"cuda", "cuda-mixed"}) {
    setCalculationKernel(kernel);
    const auto value = calc.eval(s);
    const auto rows = calc.getPDFDerivatives(params);
    const Variables overflow = {{{{"width"}, 1e308}}};
    CHECK_THROWS_AS(calc.getPDFDerivatives(overflow), std::runtime_error);
    CHECK(sameBits(value, calc.value()));
    checkBits(calc.getPDFDerivatives(params), rows);
    CHECK(sameBits(value, calc.eval(s)));
  }
}

TEST_CASE("TestPDFDerivativesCuda::test_debye_empty_sites_and_cutoff",
          "[cuda]") {
  skipWithoutDevice();
  const auto s = triclinic();
  s->at(0).occupancy = s->at(1).occupancy = 0.;
  s->at(5).occupancy = 0.41;
  DebyePDFCalculator calc;
  setJeongAttributes(calc);
  calc.setRmax(9.);
  calc.setQmax(25.);
  const Variables vars = {
    {{{"occupancy", 0}, 1.}},
    {{{"x", 0}, 1.}},
    {{{"uiso", 1}, 1.}},
    {{{"occupancy", 0}, 0.5}, {{"x", 0}, 0.4}, {{"occupancy", 5}, -0.2}},
    {{{"occupancy", 1}, 0.7}, {{"delta2"}, 0.3}, {{"a"}, -0.1}},
    {{{"delta2"}, 1.}}};
  Rows uncut;
  for (double precision : {calc.getDebyePrecision(), 0., 1.}) {
    INFO("precision " << precision);
    calc.setDebyePrecision(precision);
    calc.eval(s);
    compare(calc, vars);
    if (precision == 0.) uncut = calc.getPDFDerivatives(vars);
    if (precision == 1.) CHECK(calc.getPDFDerivatives(vars) != uncut);
  }
}

TEST_CASE("TestPDFDerivativesCuda::test_debye_pair_batches", "[cuda]") {
  skipWithoutDevice();
  // Over a million pairs, with a different number per pass for one and
  // five columns. Keep the Q grid short.
  auto s = std::make_shared<AtomicStructureAdapter>();
  Atom a;
  a.atomtype = "Ni";
  a.uij_cartn = 0.005 * R3::identity();
  // At 1500 sites the limit is 23. Sum 16 tied sites directly and
  // slice 30 tied sites with the four Jeong parameters.
  PDFVariable tied, sliced;
  for (int i = 0; i < 1500; ++i) {
    a.xyz_cartn = R3::Vector(i % 10, (i / 10) % 10, i / 100);
    s->append(a);
    if (i < 16) tied.push_back({{"uiso", i}, 1.});
    if (i % 50 == 0) sliced.push_back({{"uiso", i}, 1.});
  }
  DebyePDFCalculator calc;
  setJeongAttributes(calc);
  calc.setRmax(20.);
  calc.setQmax(2.);
  calc.eval(s);
  Variables vars{tied, sliced};
  for (const auto& p : JEONG) vars.push_back({{p, 1.}});
  compare(calc, vars);
}
