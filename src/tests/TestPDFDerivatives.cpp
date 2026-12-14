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
 * TestPDFDerivatives -- analytic derivatives of PDFCalculator::getPDF()
 *
 *****************************************************************************/

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include <diffpy/srreal/GaussianProfile.hpp>
#include <diffpy/srreal/JeongPeakWidth.hpp>
#include <diffpy/srreal/PDFCalculator.hpp>
#if __has_include(<diffpy/srreal/kernels/PairDerivatives.hpp>)
#include <diffpy/srreal/kernels/PairDerivatives.hpp>
#include <diffpy/srreal/kernels/PairTable.hpp>
#define LIBDIFFPY_TEST_PAIR_DERIVATIVES
#endif

#include "pair_test_helpers.hpp"

using namespace diffpy::srreal;
using namespace pairtests;

namespace {

using Parameters = std::vector<PDFParameter>;
using Rows = std::vector<QuantityType>;
const double KERNEL_TOLERANCE = 1e-12;
const double FD_TOLERANCE = 1e-7;
const Parameters JEONG = {
  {"delta1"}, {"delta2"}, {"qbroad"}, {"qbroad_seperable"}};

void setupJeong(PDFCalculator& calc) {
  // Keep the range off pair shells and the moving tails below FD precision.
  calc.setRmax(8.731);
  calc.setDoubleAttr("peakprecision", 1e-16);
  calc.setDoubleAttr("delta1", 0.3);
  calc.setDoubleAttr("delta2", 1.2);
  calc.setDoubleAttr("qbroad", 0.03);
  calc.setDoubleAttr("qbroad_seperable", 0.02);
}

void setupConstant(PDFCalculator& calc) {
  calc.setRmax(8.731);
  calc.setDoubleAttr("peakprecision", 1e-16);
  calc.setPeakWidthModelByType("constant");
  calc.setDoubleAttr("width", 0.21);
}

void setupDebyeWaller(PDFCalculator& calc) {
  setupJeong(calc);
  calc.setPeakWidthModelByType("debye-waller");
}

using PDFSetup = std::function<void(PDFCalculator&)>;

PDFSetup withJeong(PDFSetup change) {
  return [change](PDFCalculator& c) {
    setupJeong(c);
    change(c);
  };
}

const std::pair<const char*, PDFSetup> MOTION_CASES[] = {
  {"Debye-Waller", setupDebyeWaller},
  {"constant", setupConstant},
  {"cropped",
   withJeong([](auto& c) { c.setPeakProfileByType("croppedgaussian"); })},
  {"rmin", withJeong([](auto& c) { c.setRmin(3.12); })},
  {"qmax", withJeong([](auto& c) { c.setQmax(25); })},
  {"Q range", withJeong([](auto& c) {
     c.setQmin(1.2);
     c.setQmax(23);
   })},
};

void checkFD(const std::string& name, const QuantityType& actual,
             const QuantityType& fd) {
  // Relative to the largest absolute derivative, rejecting nonfinite values.
  const double error = maxRelativeError(actual, fd);
  INFO("FD " << name << " " << error);
  CHECK(error <= FD_TOLERANCE);
}

void makeIsotropic(Atom& atom) {
  const auto& u = atom.uij_cartn;
  atom.uij_cartn = ((u(0, 0) + u(1, 1) + u(2, 2)) / 3) * R3::identity();
  atom.anisotropy = false;
}

PeriodicStructureAdapterPtr mixedSites() {
  auto s = loadPeriodic("CaTiO3.stru");
  // All sites in the file are anisotropic. Break the special positions too.
  makeIsotropic(s->at(5));
  s->at(0).xyz_cartn += R3::Vector(0.13, 0.21, 0.17);
  s->at(5).xyz_cartn += R3::Vector(-0.17, 0.08, 0.15);
  REQUIRE(s->siteAnisotropy(0));
  REQUIRE_FALSE(s->siteAnisotropy(5));
  return s;
}

// A fresh calculator avoids sharing models between the two perturbations.
QuantityType centralDifference(const StructureAdapterPtr& s,
                               const PDFSetup& setup, double h, auto shift) {
  auto pdfAt = [&](double step) {
    PDFCalculator other;
    setup(other);
    shift(other, step);
    other.eval(s);
    return other.getPDF();
  };
  auto plus = pdfAt(h);
  const auto minus = pdfAt(-h);
  REQUIRE(plus.size() == minus.size());
  for (size_t j = 0; j < plus.size(); ++j)
    plus[j] = (plus[j] - minus[j]) / (2 * h);
  return plus;
}

void checkDerivatives(const StructureAdapterPtr& s,
                      const Parameters& parameters,
                      const PDFSetup& setup = setupJeong) {
  PDFCalculator calc;
  setup(calc);
  calc.eval(s);
  for (const auto& p : parameters) REQUIRE(calc.hasPDFDerivative(p));
  const auto rows = calc.getPDFDerivatives(parameters);
  REQUIRE(rows.size() == parameters.size());
  for (size_t i = 0; i < rows.size(); ++i) {
    const auto& p = parameters[i];
    INFO("parameter " << p.name << ", site " << p.site);
    const double h = 5e-5 * std::min(1.0, std::abs(calc.getDoubleAttr(p.name)));
    const auto fd =
      centralDifference(s, setup, h, [&](auto& other, double step) {
        other.setDoubleAttr(p.name, calc.getDoubleAttr(p.name) + step);
      });
    REQUIRE(fd.size() == calc.getRgrid().size());
    REQUIRE(std::ranges::any_of(rows[i], [](double x) { return x != 0.0; }));
    checkFD(p.name, rows[i], fd);
  }
}

void checkUnavailable(PDFCalculator& calc, const PDFParameter& p,
                      const std::string& reason) {
  INFO("parameter " << p.name << ", site " << p.site << ", reason " << reason);
  CHECK_FALSE(calc.hasPDFDerivative(p));
  try {
    calc.getPDFDerivatives({p});
    FAIL("Unavailable derivative accepted");
  } catch (const std::invalid_argument& e) {
    const std::string message = e.what();
    INFO(message);
    CHECK(message.find(p.name) != std::string::npos);
    CHECK(message.find(reason) != std::string::npos);
  }
}

}  // namespace

TEST_CASE("TestPDFDerivatives::test_jeong", "[PDFDerivatives]") {
  for (const auto& [name, stru] : allStructures()) {
    INFO(name);
    checkDerivatives(stru, JEONG);
  }
}

namespace {

void checkRows(const Rows& rows, const Rows& expected) {
  REQUIRE(rows.size() == expected.size());
  for (size_t i = 0; i < rows.size(); ++i) {
    INFO("column " << i);
    CHECK(maxRelativeError(rows[i], expected[i]) <= KERNEL_TOLERANCE);
  }
}

// Compare a fast update with a full calculation on this kernel and on scalar.
// Differentiation must leave the value and the next fast update intact.
void checkUpdate(const PeriodicStructureAdapterPtr& s, int site,
                 const Parameters& params, const PDFSetup& setup) {
  KernelGuard guard;
  auto moved = std::static_pointer_cast<PeriodicStructureAdapter>(s->clone());
  moved->at(site).xyz_cartn[2] += 0.023;
  auto full = [&] {
    PDFCalculator fresh;
    setup(fresh);
    fresh.eval(moved);
    return fresh.getPDFDerivatives(params);
  };
  setCalculationKernel("scalar");
  const auto reference = full();
  REQUIRE(reference.size() == params.size());
  testAllKernels([&] {
    PDFCalculator calc;
    setup(calc);
    calc.eval(s);
    calc.eval(moved);
    REQUIRE(calc.getEvaluatorTypeUsed() == OPTIMIZED);
    const auto value = calc.value(), pdf = calc.getPDF();
    const auto rows = calc.getPDFDerivatives(params);
    checkRows(rows, full());
    checkRows(rows, reference);
    CHECK(rows == calc.getPDFDerivatives(params));
    for (size_t i = 0; i < params.size(); ++i)
      CHECK(rows[i] == calc.getPDFDerivatives({params[i]}).at(0));
    CHECK(calc.value() == value);
    CHECK(calc.getPDF() == pdf);
    CHECK(calc.getEvaluatorType() == OPTIMIZED);
    CHECK(calc.getEvaluatorTypeUsed() == OPTIMIZED);
    calc.eval(s);
    CHECK(calc.getEvaluatorTypeUsed() == OPTIMIZED);
  });
}

}  // namespace

TEST_CASE("TestPDFDerivatives::test_width_models", "[PDFDerivatives]") {
  const auto stru = loadPeriodic("CaTiO3.stru");
  checkDerivatives(stru, {{"width"}}, setupConstant);
  PDFCalculator calc;
  calc.setPeakWidthModelByType("debye-waller");
  calc.eval(stru);
  for (const auto& p : JEONG) checkUnavailable(calc, p, "not an attribute");
  checkUnavailable(calc, {"width"}, "not an attribute");
  setupConstant(calc);
  calc.eval(stru);
  checkUnavailable(calc, {"delta1"}, "not an attribute");
  calc.setDoubleAttr("width", 0.0);
  calc.eval(stru);
  CHECK(calc.getPDFDerivatives({{"width"}}).at(0) ==
        QuantityType(calc.getRgrid().size(), 0.0));
}

TEST_CASE("TestPDFDerivatives::test_pdf_settings", "[PDFDerivatives]") {
  const auto stru = loadPeriodic("CaTiO3.stru");
  const std::pair<const char*, PDFSetup> cases[] = {
    {"Q range",
     [](PDFCalculator& c) {
       c.setRmin(2.45);
       c.setQmin(1.2);
       c.setQmax(23.0);
     }},
    {"multiple batches", [](PDFCalculator& c) { c.setRmax(25.731); }},
    {"neutron",
     [](PDFCalculator& c) { c.setScatteringFactorTableByType("neutron"); }},
    {"type mask",
     [](PDFCalculator& c) { c.setTypeMask("Ti4+", "O2-", false); }},
    {"pair mask",
     [](PDFCalculator& c) {
       c.setPairMask(0, 5, false);
       c.setPairMask(2, 2, false);
     }},
    {"envelopes",
     [](PDFCalculator& c) {
       c.setDoubleAttr("qdamp", 0.04);
       c.setDoubleAttr("scale", 1.7);
     }},
    // The shortest Ti-O pairs have corr < 0 on both sides of the FD step.
    {"sharpened peaks",
     [](PDFCalculator& c) { c.setDoubleAttr("delta2", 5.0); }},
  };
  for (const auto& [name, change] : cases) {
    INFO(name);
    checkDerivatives(stru, JEONG, withJeong(change));
  }
  for (const auto& [name, setup] : MOTION_CASES) {
    INFO(name);
    PDFCalculator c;
    setup(c);
    if (c.hasDoubleAttr("delta1")) checkDerivatives(stru, JEONG, setup);
  }
  checkDerivatives(loadPeriodic("CaTiO3.stru", true), JEONG);
}

TEST_CASE("TestPDFDerivatives::test_fast_update", "[PDFDerivatives]") {
  auto s = loadPeriodic("CaTiO3.stru");
  checkUpdate(s, 5, JEONG, setupJeong);
  checkUpdate(s, 5, JEONG, withJeong([](auto& c) { c.setQmax(22); }));
  checkUpdate(s, 5, {{"width"}}, [](auto& c) {
    setupConstant(c);
    c.setQmax(22);
  });
}

TEST_CASE("TestPDFDerivatives::test_stale", "[PDFDerivatives]") {
  for (auto mode : {BASIC, OPTIMIZED, PQEvaluatorType::CHECK}) {
    PDFCalculator c;
    c.setEvaluatorType(mode);
    auto s = mixedSites();
    c.eval(s);
    auto stale = [&] { checkUnavailable(c, {"delta1"}, "eval()"); };
    s->at(0).xyz_cartn[0] += 0.01;
    stale();
    c.eval();
    CHECK(c.hasPDFDerivative({"delta1"}));
    std::swap(s->at(0), s->at(1));
    stale();
    std::swap(s->at(0), s->at(1));
    s->append(s->at(0));
    stale();
    s->erase(s->countSites() - 1);
    const auto pdf = c.getPDF();
    PDFCalculator copy(c);
    CHECK(copy.getPDFDerivatives(JEONG) == c.getPDFDerivatives(JEONG));
    c.setStructure(s);
    stale();
    c.eval();
    CHECK(maxRelativeError(c.getPDF(), pdf) <= KERNEL_TOLERANCE);
    c.setupParallelRun(1, 2);
    c.eval();
    c.setupParallelRun(0, 1);
    stale();
    c.eval();
    CHECK(maxRelativeError(c.getPDF(), pdf) <= KERNEL_TOLERANCE);
    c.setEvaluatorType(mode == BASIC ? OPTIMIZED : BASIC);
    stale();
  }
}

TEST_CASE("TestPDFDerivatives::test_requests", "[PDFDerivatives]") {
  PDFCalculator calc;
  CHECK(calc.getPDFDerivatives({}).empty());
  setupJeong(calc);
  calc.setEvaluatorType(BASIC);
  calc.eval(loadPeriodic("CaTiO3.stru"));
  const auto value = calc.value();
  const auto pdf = calc.getPDF();
  const auto result =
    calc.getPDFDerivatives({{"qbroad"}, {"delta2"}, {"qbroad"}});
  REQUIRE(result.size() == 3);
  CHECK(result[0] == result[2]);
  CHECK(result[0] == calc.getPDFDerivatives({{"qbroad"}}).at(0));
  CHECK(result[1] == calc.getPDFDerivatives({{"delta2"}}).at(0));
  CHECK(calc.value() == value);
  CHECK(calc.getPDF() == pdf);
  CHECK(calc.getEvaluatorTypeUsed() == BASIC);
  // Copies preserve the value and snapshot but start with an empty table.
  PDFCalculator copy(calc);
  CHECK(copy.getPDFDerivatives({{"delta2"}}).at(0) == result[1]);
  CHECK_THROWS_AS(calc.getPDFDerivatives({{"delta2"}, {"bad"}}),
                  std::invalid_argument);
}

TEST_CASE("TestPDFDerivatives::test_unavailable", "[PDFDerivatives]") {
  const auto stru = loadPeriodic("Ni.stru");
  const PDFParameter p{"delta1"};
  PDFCalculator calc;
  checkUnavailable(calc, p, "eval()");
  calc.eval(stru);
  CHECK(calc.hasPDFDerivative(p));
  checkUnavailable(calc, {"unknown"}, "unknown PDF parameter");
  checkUnavailable(calc, {"x", 0}, "unknown PDF parameter");
  checkUnavailable(calc, {"a"}, "unknown PDF parameter");
  checkUnavailable(calc, {"delta1", 0}, "site index");
  checkUnavailable(calc, {"width"}, "not an attribute");
  calc.setDoubleAttr("delta2", 1.2);
  checkUnavailable(calc, p, "eval()");
  calc.eval(stru);
  CHECK(calc.hasPDFDerivative(p));
  calc.setupParallelRun(0, 2);
  checkUnavailable(calc, p, "parallel");

  struct DerivedCalculator : PDFCalculator {};
  struct DerivedWidth : JeongPeakWidth {};
  struct DerivedProfile : GaussianProfile {};
  struct DerivedAdapter : AtomicStructureAdapter {};
  DerivedCalculator derived;
  derived.eval(stru);
  checkUnavailable(derived, p, "derived PDFCalculator");
  PDFCalculator width;
  width.setPeakWidthModel(std::make_shared<DerivedWidth>());
  width.eval(stru);
  checkUnavailable(width, p, "unsupported peak width model");
  PDFCalculator profile;
  profile.setPeakProfile(std::make_shared<DerivedProfile>());
  profile.eval(stru);
  checkUnavailable(profile, p, "unsupported peak profile");
  PDFCalculator adapter;
  auto cluster = std::make_shared<DerivedAdapter>();
  cluster->assign(stru->begin(), stru->end());
  adapter.eval(cluster);
  checkUnavailable(adapter, p, "unsupported structure adapter");
}

TEST_CASE("TestPDFDerivatives::test_empty", "[PDFDerivatives]") {
  PDFCalculator calc;
  setupJeong(calc);
  calc.setQmax(23);
  auto check = [&](const StructureAdapterPtr& stru) {
    calc.eval(stru);
    const auto size = calc.getPDF().size();
    CHECK(size == calc.getRgrid().size());
    for (const auto& p : JEONG) REQUIRE(calc.hasPDFDerivative(p));
    const auto rows = calc.getPDFDerivatives(JEONG);
    REQUIRE(rows.size() == JEONG.size());
    for (const auto& row : rows) CHECK(row == QuantityType(size, 0.0));
  };
  check(emptyStructureAdapter());
  check(std::make_shared<AtomicStructureAdapter>());
  const auto stru = loadPeriodic("Ni.stru");
  calc.setRmin(calc.getRmax());
  check(stru);
  calc.setRmin(calc.getRmax() + 1);
  check(stru);
}

#ifdef LIBDIFFPY_TEST_PAIR_DERIVATIVES
TEST_CASE("TestPDFDerivatives::test_pair_detail", "[PDFDerivatives]") {
  using namespace diffpy::srreal::kernels;
  auto bits = [](double x) { return std::bit_cast<std::uint64_t>(x); };
  for (const auto& [name, stru] : allStructures()) {
    INFO(name);
    PairTable table;
    const auto g = table.geometryArgs(*stru, 1.1, 8.731);
    ClusterPair cluster = ClusterPair::at(0);
    for (long long k = 0; k < pairCount(g); ++k) {
      const auto p = pairAt(g, k);
      const auto detail = pairAt<PairDetail>(g, k, cluster);
      if (!g.translations) cluster.next();
      REQUIRE(p.ok == detail.ok);
      REQUIRE(p.site0 == detail.site0);
      REQUIRE(p.site1 == detail.site1);
      REQUIRE(bits(p.dist) == bits(detail.dist));
      REQUIRE(bits(p.msd) == bits(detail.msd));
      REQUIRE(bits(p.msd) == bits(detail.msd0 + detail.msd1));
      REQUIRE(p.weight == detail.weight);
    }
  }
}
#endif
