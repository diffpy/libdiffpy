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
 * TestDebyePDFDerivatives -- analytic derivatives of
 * DebyePDFCalculator::getPDF()
 *
 *****************************************************************************/

#include <catch2/catch_test_macros.hpp>

#include <diffpy/serialization.hpp>
#include <diffpy/srreal/DebyePDFCalculator.hpp>
#include <diffpy/srreal/JeongPeakWidth.hpp>

#include "pdf_derivative_test_helpers.hpp"

using namespace diffpy::srreal;
using namespace pairtests;
using namespace derivtests;

namespace {

using DebyeSetup = std::function<void(DebyePDFCalculator&)>;

void checkDerivatives(const StructureAdapterPtr& s, const Parameters& params,
                      const DebyeSetup& setup = setupJeong,
                      const DebyeSetup& after = {}) {
  checkCalculatorDerivatives<DebyePDFCalculator>(s, params, setup, false,
                                                 after);
}

}  // namespace

TEST_CASE("TestDebyePDFDerivatives::test_widths", "[DebyePDFDerivatives]") {
  for (const auto& [name, s] : allStructures()) {
    INFO(name);
    checkDerivatives(s, JEONG);
    checkDerivatives(s, {{"width"}}, setupConstant);
  }
}

TEST_CASE("TestDebyePDFDerivatives::test_sites", "[DebyePDFDerivatives]") {
  const auto s = mixedSites();
  const auto displacement = siteParameters(DISPLACEMENTS, 0, 5);
  const auto position = siteParameters(POSITIONS, 0, 5);
  const DebyeSetup models[] = {setupJeong, setupDebyeWaller};
  auto forms = siteForms(s);
  forms.emplace_back("periodic", s);
  for (const auto& [name, form] : forms) {
    INFO(name);
    for (const auto& setup : models) {
      checkDerivatives(form, displacement, setup);
      checkDerivatives(form, position, setup);
    }
  }
  const auto crystal = asCrystal(*s);
  for (const auto& setup : models) {
    for (const auto& form : {StructureAdapterPtr(crystal), nometa(crystal)})
      checkDerivatives(form, {{"uiso", 0}, {"uiso", 5}}, setup);
  }
  checkDerivatives(singleSite(), {{"uiso", 0}, {"u11", 0}});
}

TEST_CASE("TestDebyePDFDerivatives::test_lattice", "[DebyePDFDerivatives]") {
  const auto s = triclinic();
  checkDerivatives(s, LATTICE);
  checkDerivatives(nometa(s), LATTICE);
  checkDerivatives(nosymmetry(s), LATTICE);
  const auto crystal = asCrystal(*mixedSites());
  for (auto& atom : *crystal) makeIsotropic(atom);
  checkDerivatives(crystal, LATTICE);
}

TEST_CASE("TestDebyePDFDerivatives::test_occupancy", "[DebyePDFDerivatives]") {
  checkOccupancyDerivatives<DebyePDFCalculator>();
}

TEST_CASE("TestDebyePDFDerivatives::test_occupancy_update",
          "[DebyePDFDerivatives]") {
  checkOccupancyUpdate<DebyePDFCalculator>();
}

TEST_CASE("TestDebyePDFDerivatives::test_occupancy_availability",
          "[DebyePDFDerivatives]") {
  checkOccupancyAvailability<DebyePDFCalculator>();
}

TEST_CASE("TestDebyePDFDerivatives::test_occupancy_cutoff",
          "[DebyePDFDerivatives]") {
  // For two like atoms with occupancies a and b, the PDF is proportional
  // to a*b/(a+b). At a fixed cutoff its derivative in a is proportional
  // to (b/(a+b))^2.
  auto s = asCluster(*loadPeriodic("Ni.stru"));
  s->erase(s->begin() + 2, s->end());
  for (auto& atom : *s) atom.uij_cartn = 0.06 * R3::identity();
  const double b = 0.73;
  s->at(1).occupancy = b;
  size_t unitSupport = 0;
  for (double a : {0.0, 0.003}) {
    // At a = 0 the derivative uses the cutoff for a = 1.
    const double ref = a == 0.0 ? 1.0 : a;
    s->at(0).occupancy = ref;
    DebyePDFCalculator calc;
    calc.eval(s);
    REQUIRE(calc.getDebyePrecision() > 0.0);
    const auto& v = calc.value();
    const size_t support =
      std::ranges::count_if(v, [](double x) { return x != 0; });
    REQUIRE(support > 0);
    REQUIRE(support < v.size() - 1);
    // The sum for the small occupancy ends at a lower Q than for a = 1.
    if (a == 0.0)
      unitSupport = support;
    else
      REQUIRE(support < unitSupport);
    auto expected = calc.getPDF();
    for (double& x : expected) x *= (ref + b) * b / (ref * (a + b) * (a + b));
    if (a == 0.0) {
      s->at(0).occupancy = a;
      calc.eval(s);
    } else {
      checkOccupancyIdentity(calc);
    }
    testAllKernels([&] {
      const PDFVariable occupancy = {{{"occupancy", 0}, 1.0}};
      const PDFVariable mixed = {{{"x", 0}, 0.5}, {{"occupancy", 0}, -2.0}};
      const auto rows =
        calc.getPDFDerivatives(Variables{occupancy, mixed, {{{"x", 0}, 1.0}}});
      CHECK(maxRelativeError(rows.at(0), expected) <= KERNEL_TOLERANCE);
      // At an empty end the distance term drops out of both rows.
      if (a == 0.0) {
        auto scaled = expected;
        for (double& x : scaled) x *= -2.0;
        CHECK(maxRelativeError(rows.at(1), scaled) <= KERNEL_TOLERANCE);
        CHECK(rows.at(2) == QuantityType(expected.size(), 0.0));
      }
    });
  }
}

TEST_CASE("TestDebyePDFDerivatives::test_settings", "[DebyePDFDerivatives]") {
  const auto s = triclinic();
  for (int i = 0; i < s->countSites(); ++i)
    s->at(i).occupancy = 1.0 - 0.1 * (i % 3);
  const Parameters params = {{"delta2"}, {"x", 5},  {"uiso", 5},
                             {"u13", 2}, {"gamma"}, {"b"}};
  checkDerivatives(s, params, [](auto& c) {
    setupJeong(c);
    c.setQmin(1.7);
    c.setQstep(0.065);
    c.setDoubleAttr("scale", 1.7);
    c.setDoubleAttr("qdamp", 0.07);
    c.setPairMask(0, 5, false);
    c.setPairMask(2, 2, false);
  });
  checkDerivatives(s, params, [](auto& c) {
    setupJeong(c);
    c.setPairMask(0, PairQuantity::ALLATOMSINT, false);
  });
}

TEST_CASE("TestDebyePDFDerivatives::test_precision", "[DebyePDFDerivatives]") {
  // One pair whose sum ends inside the Q grid at the default debyeprecision.
  // All three evaluations must end at the same Q for the finite difference
  // to hold.
  auto s = asCluster(*loadPeriodic("Ni.stru"));
  s->erase(s->begin() + 2, s->end());
  for (auto& atom : *s) atom.uij_cartn = 0.06 * R3::identity();
  std::vector<bool> support;
  auto checkStop = [&](auto& c) {
    REQUIRE(c.getDebyePrecision() > 0.0);
    std::vector<bool> nonzero;
    for (double v : c.value()) nonzero.push_back(v != 0.0);
    REQUIRE(nonzero.size() > 2);
    REQUIRE(nonzero[1]);
    REQUIRE_FALSE(nonzero.back());
    if (support.empty()) support = nonzero;
    REQUIRE(nonzero == support);
  };
  checkDerivatives(
    s, {{"y", 1}, {"uiso", 0}, {"delta2"}},
    [](auto& c) {
      c.setMaxExtension(0.61);
      c.setRmax(8.731);
      setJeongAttributes(c);
    },
    checkStop);
}

TEST_CASE("TestDebyePDFDerivatives::test_rstep", "[DebyePDFDerivatives]") {
  auto resample = [](auto& c) {
    const auto n = c.getRgrid().size();
    const auto upper = c.getDoubleAttr("extendedrmax");
    const auto qstep = c.getQstep();
    c.setRstep(0.0104);
    REQUIRE(c.getRgrid().size() != n);
    REQUIRE(c.getDoubleAttr("extendedrmax") != upper);
    REQUIRE(c.getQstep() == qstep);
  };
  checkDerivatives(triclinic(), {{"x", 0}, {"u11", 5}, {"a"}, {"delta1"}},
                   setupJeong, resample);
}

TEST_CASE("TestDebyePDFDerivatives::test_translation",
          "[DebyePDFDerivatives]") {
  const auto s = asCluster(*mixedSites());
  DebyePDFCalculator calc;
  setupJeong(calc);
  calc.eval(s);
  checkTranslation(calc, s);
}

TEST_CASE("TestDebyePDFDerivatives::test_workers", "[DebyePDFDerivatives]") {
  checkParallelColumns<DebyePDFCalculator>(setupLarge);
  DebyePDFCalculator calc;
  setupLarge(calc);
  const auto envelope = std::make_shared<CallerEnvelope>();
  calc.addEnvelope(envelope);
  calc.eval(largeCell());
  envelope->calls = 0;
  CHECK(calc.getPDFDerivatives(LATTICE).size() == LATTICE.size());
  CHECK(envelope->calls == calc.getRgrid().size());
}

TEST_CASE("TestDebyePDFDerivatives::test_update", "[DebyePDFDerivatives]") {
  const Parameters params = {{"x", 0},    {"gamma"}, {"u13", 0}, {"delta2"},
                             {"uiso", 5}, {"a"},     {"qbroad"}, {"u13", 0}};
  checkUpdate<DebyePDFCalculator>(triclinic(), 0, params, setupJeong);
  DebyePDFCalculator calc;
  setupJeong(calc);
  calc.setEvaluatorType(BASIC);
  const auto s = triclinic();
  calc.eval(s);
  for (const auto& p : params) CHECK(calc.hasPDFDerivative(p));
  const auto value = calc.value(), pdf = calc.getPDF();
  const auto rows = calc.getPDFDerivatives(params);
  CHECK(rows == DebyePDFCalculator(calc).getPDFDerivatives(params));
  CHECK(calc.getEvaluatorTypeUsed() == BASIC);
  CHECK(calc.value() == value);
  CHECK(calc.getPDF() == pdf);
  s->at(5).xyz_cartn[0] += 0.01;
  checkUnavailable(calc, {"x", 5}, "modifying the structure");
}

TEST_CASE("TestDebyePDFDerivatives::test_displacement_limits",
          "[DebyePDFDerivatives]") {
  // With zero displacements the Debye-Waller width is zero and the Debye
  // sum still depends on the positions.
  checkDisplacementLimits<DebyePDFCalculator>(setupDebyeWaller);
}

TEST_CASE("TestDebyePDFDerivatives::test_unavailable",
          "[DebyePDFDerivatives]") {
  const auto s = mixedSites();
  const PDFParameter p{"delta1"};
  DebyePDFCalculator calc;
  CHECK(calc.getPDFDerivatives(Parameters{}).empty());
  checkUnavailable(calc, p, "eval()");
  calc.eval(s);
  checkUnavailable(calc, {"unknown"}, "unknown PDF parameter");
  for (const auto& bad : Parameters{{"x"},
                                    {"uiso", s->countSites()},
                                    {"u12", -2},
                                    {"delta2", 0},
                                    {"a", 1}})
    checkUnavailable(calc, bad, "site index");
  checkUnavailable(calc, {"width"}, "not an attribute");
  s->at(0).xyz_cartn[0] += 0.01;
  checkUnavailable(calc, p, "modifying the structure");
  calc.eval();
  calc.setDoubleAttr("delta2", 0.12);
  checkUnavailable(calc, p, "current configuration");
  calc.eval();
  calc.setupParallelRun(0, 2);
  calc.eval();
  checkUnavailable(calc, p, "partitioned parallel evaluation");

  DebyePDFCalculator forms;
  forms.eval(asCluster(*s));
  for (const auto& param : LATTICE)
    checkUnavailable(forms, param, "no lattice");
  forms.eval(asCrystal(*s));
  for (const auto& param : LATTICE)
    checkUnavailable(forms, param, "isotropic sites");
  for (const auto& axis : POSITIONS)
    checkUnavailable(forms, {axis, 0}, "symmetry expansion");
  for (const auto& u : DISPLACEMENTS)
    if (u != "uiso") checkUnavailable(forms, {u, 0}, "symmetry expansion");

  struct DerivedCalculator : DebyePDFCalculator {};
  struct DerivedWidth : JeongPeakWidth {};
  struct DerivedAdapter : AtomicStructureAdapter {};
  DerivedCalculator derived;
  derived.eval(s);
  checkUnavailable(derived, p, "derived DebyePDFCalculator");
  DebyePDFCalculator width;
  width.setPeakWidthModel(std::make_shared<DerivedWidth>());
  width.eval(s);
  checkUnavailable(width, p, "unsupported peak width model");
  DebyePDFCalculator adapter;
  auto cluster = std::make_shared<DerivedAdapter>();
  cluster->assign(s->begin(), s->end());
  adapter.eval(cluster);
  checkUnavailable(adapter, p, "unsupported structure adapter");
}

TEST_CASE("TestDebyePDFDerivatives::test_envelope_derivatives",
          "[DebyePDFDerivatives]") {
  checkEnvelopeDerivatives<DebyePDFCalculator>();
}

TEST_CASE("TestDebyePDFDerivatives::test_mixed_envelopes",
          "[DebyePDFDerivatives]") {
  checkMixedEnvelopes<DebyePDFCalculator>();
}

TEST_CASE("TestDebyePDFDerivatives::test_envelope_availability",
          "[DebyePDFDerivatives]") {
  checkEnvelopeAvailability<DebyePDFCalculator>();
}

TEST_CASE("TestDebyePDFDerivatives::test_variables", "[DebyePDFDerivatives]") {
  checkMixedVariables<DebyePDFCalculator>();
}

TEST_CASE("TestDebyePDFDerivatives::test_variable_fd",
          "[DebyePDFDerivatives]") {
  checkVariableFD<DebyePDFCalculator>();
}

TEST_CASE("TestDebyePDFDerivatives::test_small_cell_columns",
          "[DebyePDFDerivatives]") {
  checkSmallCellColumns<DebyePDFCalculator>();
}

TEST_CASE("TestDebyePDFDerivatives::test_variable_groups",
          "[DebyePDFDerivatives]") {
  checkVariableGroups<DebyePDFCalculator>();
}

TEST_CASE("TestDebyePDFDerivatives::test_variable_availability",
          "[DebyePDFDerivatives]") {
  checkVariableAvailability<DebyePDFCalculator>();
}

TEST_CASE("TestDebyePDFDerivatives::test_variable_cutoff",
          "[DebyePDFDerivatives]") {
  auto s = asCluster(*loadPeriodic("Ni.stru"));
  for (auto& atom : *s) atom.uij_cartn = 0.06 * R3::identity();
  s->at(0).occupancy = 0.0;
  s->at(1).occupancy = 0.73;
  const PDFVariable mixed = {{{"x", 0}, 0.5},
                             {{"occupancy", 0}, 1.0},
                             {{"uiso", 1}, 0.4},
                             {{"occupancy", 1}, -0.2}};
  DebyePDFCalculator calc;
  for (double precision : {calc.getDebyePrecision(), 0.0}) {
    INFO(precision);
    calc.setDebyePrecision(precision);
    calc.eval(s);
    auto global = mixed;
    global.push_back({{"delta2"}, 0.4});
    checkVariableSums(calc, {mixed, global});
  }
}

TEST_CASE("TestDebyePDFDerivatives::test_empty", "[DebyePDFDerivatives]") {
  DebyePDFCalculator calc;
  setupJeong(calc);
  calc.eval(emptyStructureAdapter());
  const QuantityType zero(calc.getPDF().size(), 0.0);
  for (const auto& row : calc.getPDFDerivatives(JEONG)) CHECK(row == zero);
  calc.setRmin(calc.getRmax());
  calc.eval(mixedSites());
  REQUIRE(calc.getPDF().empty());
  CHECK(calc.getPDFDerivatives(JEONG) == Rows(JEONG.size()));
}

TEST_CASE("TestDebyePDFDerivatives::test_archive", "[DebyePDFDerivatives]") {
  DebyePDFCalculator calc;
  setupJeong(calc);
  calc.eval(mixedSites());
  const auto rows = calc.getPDFDerivatives(JEONG);
  DebyePDFCalculator restored;
  diffpy::serialization_fromstring(restored,
                                   diffpy::serialization_tostring(calc));
  checkUnavailable(restored, JEONG.front(), "eval()");
  restored.eval();
  CHECK(restored.getPDFDerivatives(JEONG) == rows);
}
