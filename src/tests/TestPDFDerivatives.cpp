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
#include <future>
#include <latch>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include <diffpy/srreal/GaussianProfile.hpp>
#include <diffpy/srreal/JeongPeakWidth.hpp>
#include <diffpy/srreal/LinearBaseline.hpp>
#include <diffpy/srreal/PDFCalculator.hpp>
#if __has_include(<diffpy/srreal/kernels/PairDerivatives.hpp>)
#include <diffpy/srreal/kernels/PairDerivatives.hpp>
#include <diffpy/srreal/kernels/PairTable.hpp>
#define LIBDIFFPY_TEST_PAIR_DERIVATIVES
#endif

#include "pdf_derivative_test_helpers.hpp"

using namespace diffpy::srreal;
using namespace pairtests;
using namespace derivtests;

namespace {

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

void checkDerivatives(const StructureAdapterPtr& s,
                      const Parameters& parameters,
                      const PDFSetup& setup = setupJeong,
                      bool zeroAngles = false) {
  checkCalculatorDerivatives<PDFCalculator>(s, parameters, setup, zeroAngles);
}

}  // namespace

TEST_CASE("TestPDFDerivatives::test_jeong", "[PDFDerivatives]") {
  for (const auto& [name, stru] : allStructures()) {
    INFO(name);
    checkDerivatives(stru, JEONG);
  }
}

TEST_CASE("TestPDFDerivatives::test_displacements", "[PDFDerivatives]") {
  const auto s = mixedSites();
  const auto params = siteParameters(DISPLACEMENTS, 0, 5);
  checkDerivatives(s, params);
  checkDerivatives(s, params, setupDebyeWaller);
  for (const auto& [name, form] : siteForms(s)) {
    INFO(name);
    checkDerivatives(form, params);
  }
  checkDerivatives(singleSite(), {{"uiso", 0}, {"u11", 0}});
  PDFCalculator calc;
  setupConstant(calc);
  calc.eval(s);
  for (const auto& p : params) REQUIRE(calc.hasPDFDerivative(p));
  const QuantityType zero(calc.getRgrid().size(), 0.0);
  for (const auto& row : calc.getPDFDerivatives(params)) CHECK(row == zero);
}

TEST_CASE("TestPDFDerivatives::test_displacement_limits", "[PDFDerivatives]") {
  // Keep the peaks wide enough for finite differences at zero displacement.
  auto setup =
    withJeong([](auto& c) { c.setDoubleAttr("qbroad_seperable", 0.1); });
  checkDisplacementLimits<PDFCalculator>(setup);
}

TEST_CASE("TestPDFDerivatives::test_occupancy", "[PDFDerivatives]") {
  checkOccupancyDerivatives<PDFCalculator>();
  auto s = triclinic();
  s->at(5).occupancy = 0.0;
  checkOccupancyFD<PDFCalculator>(s, withJeong([](auto& c) {
                                    c.setBaselineByType("zero");
                                    c.setPeakProfileByType("croppedgaussian");
                                    c.setQmin(1.2);
                                    c.setQmax(23);
                                    c.setPairMask(0, 5, false);
                                  }));
}

TEST_CASE("TestPDFDerivatives::test_occupancy_update", "[PDFDerivatives]") {
  checkOccupancyUpdate<PDFCalculator>();
}

TEST_CASE("TestPDFDerivatives::test_occupancy_availability",
          "[PDFDerivatives]") {
  checkOccupancyAvailability<PDFCalculator>();
}

TEST_CASE("TestPDFDerivatives::test_crystal_displacements",
          "[PDFDerivatives]") {
  const auto crystal = asCrystal(*loadPeriodic("CaTiO3.stru"));
  Parameters params;
  for (int i = 0; i < crystal->countSites(); ++i) params.push_back({"uiso", i});
  checkDerivatives(crystal, params);
  PDFCalculator calc;
  setupJeong(calc);
  for (const auto& form : {StructureAdapterPtr(crystal), nometa(crystal)}) {
    calc.eval(form);
    for (const auto& name : DISPLACEMENTS)
      if (name != "uiso")
        checkUnavailable(calc, {name, 0}, "symmetry expansion");
  }
}

TEST_CASE("TestPDFDerivatives::test_tied_uiso", "[PDFDerivatives]") {
  const auto s = mixedSites();
  PDFCalculator calc;
  setupJeong(calc);
  calc.eval(s);
  Parameters params;
  for (int i = 0; i < s->countSites(); ++i) params.push_back({"uiso", i});
  QuantityType sum(calc.getRgrid().size(), 0.0);
  for (const auto& row : calc.getPDFDerivatives(params))
    addScaled(sum, row, 1.0);
  auto fd =
    centralDifference(s, setupJeong, 2e-7, [](auto&, auto& source, double h) {
      for (auto& atom : source) atom.uij_cartn += h * R3::identity();
    });
  checkFD("tied_uiso", sum, fd);
}

TEST_CASE("TestPDFDerivatives::test_positions", "[PDFDerivatives]") {
  const auto s = mixedSites();
  const auto params = siteParameters(POSITIONS, 0, 5);
  checkDerivatives(s, params);
  for (const auto& [name, setup] : MOTION_CASES) {
    INFO(name);
    checkDerivatives(s, params, setup);
  }
  for (const auto& [name, form] : siteForms(s)) {
    INFO(name);
    checkDerivatives(form, params);
  }
  const auto alpha = loadPeriodic("alpha_K2Bi8Se13.stru");
  checkDerivatives(alpha, siteParameters(POSITIONS, 0, 2));

  PDFCalculator calc;
  setupJeong(calc);
  calc.eval(asCrystal(*s));
  for (const auto& name : POSITIONS)
    checkUnavailable(calc, {name, 0}, "symmetry expansion");
}

TEST_CASE("TestPDFDerivatives::test_translation", "[PDFDerivatives]") {
  const auto s = mixedSites();
  PDFCalculator calc;
  setupJeong(calc);
  calc.eval(s);
  checkTranslation(calc, s);
  calc.eval(singleSite());
  const auto rows = calc.getPDFDerivatives({{"x", 0}, {"y", 0}, {"z", 0}});
  REQUIRE(rows.size() == 3);
  for (const auto& row : rows)
    CHECK(row == QuantityType(calc.getRgrid().size(), 0.0));
}

TEST_CASE("TestPDFDerivatives::test_lattice", "[PDFDerivatives]") {
  const auto general = triclinic();
  checkDerivatives(general, LATTICE);
  checkDerivatives(nometa(general), LATTICE);
  checkDerivatives(nosymmetry(general), LATTICE);
  checkDerivatives(general, LATTICE, [](PDFCalculator& c) {
    setupJeong(c);
    c.setQmin(0.9);
    c.setQmax(23);
    c.setPairMask(0, PairQuantity::ALLATOMSINT, false);
  });
  const auto s = loadPeriodic("CaTiO3.stru");
  const auto displaced = mixedSites();
  for (const auto& [name, setup] : MOTION_CASES) {
    INFO(name);
    checkDerivatives(s, LATTICE, setup, true);
    checkDerivatives(displaced, {{"alpha"}, {"beta"}, {"gamma"}}, setup);
  }
}

TEST_CASE("TestPDFDerivatives::test_crystal_lattice", "[PDFDerivatives]") {
  const auto crystal = asCrystal(*mixedSites());
  PDFCalculator calc;
  setupJeong(calc);
  calc.eval(crystal);
  for (const auto& p : LATTICE) checkUnavailable(calc, p, "isotropic sites");
  checkDerivatives(nometa(nosymmetry(crystal)), LATTICE);
  for (auto& atom : *crystal) makeIsotropic(atom);
  checkDerivatives(crystal, LATTICE);
}

TEST_CASE("TestPDFDerivatives::test_threefold", "[PDFDerivatives]") {
  auto s = std::make_shared<CrystalStructureAdapter>();
  s->setLatPar(5, 5, 7, 90, 90, 120);
  Atom a;
  a.atomtype = "Ni";
  a.xyz_cartn = s->getLattice().cartesian(R3::Vector(0.15, 0.26, 0.31));
  a.uij_cartn = 0.01 * R3::identity();
  s->append(a);
  const R3::Matrix rot(0, -1, 0, 1, -1, 0, 0, 0, 1);
  for (const auto& r : {R3::identity(), rot, R3::prod(rot, rot)})
    s->addSymOp(r, R3::zerovector);
  checkDerivatives(s, {{"gamma"}, {"uiso", 0}});
  PDFCalculator c;
  c.eval(s);
  s->clearSymOps();
  checkUnavailable(c, {"gamma"}, "eval()");
}

TEST_CASE("TestPDFDerivatives::test_lattice_baseline", "[PDFDerivatives]") {
  const auto s = triclinic();
  auto setup = [](PDFCalculator& c) {
    setupJeong(c);
    c.setDoubleAttr("qdamp", 0.08);
    c.setDoubleAttr("scale", 1.7);
    c.setTypeMask("Ti4+", "O2-", false);
  };
  auto setupZero = [&](PDFCalculator& c) {
    setup(c);
    c.setBaselineByType("zero");
  };
  checkDerivatives(s, LATTICE, setupZero);
  PDFCalculator linear, zero;
  setup(linear);
  setupZero(zero);
  linear.eval(s);
  zero.eval(s);
  const auto a = linear.getPDFDerivatives(LATTICE);
  const auto b = zero.getPDFDerivatives(LATTICE);
  const auto grid = linear.getRgrid();
  const double slope = linear.getBaseline()->getDoubleAttr("slope");
  // Independent traces from d log(volume) / dp.
  const auto& l = s->getLattice();
  const double ca = l.cosalpha(), cb = l.cosbeta(), cg = l.cosgamma();
  const double k =
    std::numbers::pi / (180 * l.volumeNormal() * l.volumeNormal());
  const Cell trace = {1 / l.a(),
                      1 / l.b(),
                      1 / l.c(),
                      k * l.sinalpha() * (ca - cb * cg),
                      k * l.sinbeta() * (cb - ca * cg),
                      k * l.singamma() * (cg - ca * cb)};
  for (size_t i = 0; i < LATTICE.size(); ++i) {
    INFO(LATTICE[i].name);
    QuantityType diff = a[i];
    addScaled(diff, b[i], -1);
    QuantityType baseline = grid;
    for (auto& y : baseline) y *= -slope * trace[i];
    const auto expected = linear.applyEnvelopes(grid, baseline);
    CHECK(maxRelativeError(diff, expected) <= KERNEL_TOLERANCE);
  }
}

TEST_CASE("TestPDFDerivatives::test_cubic_scaling", "[PDFDerivatives]") {
  checkCubicScaling<PDFCalculator>();
}

TEST_CASE("TestPDFDerivatives::test_lengths_from_positions",
          "[PDFDerivatives]") {
  const auto s = mixedSites();
  const auto cell = cellOf(*s);
  PDFCalculator calc;
  setupJeong(calc);
  calc.eval(nosymmetry(s));
  CHECK(calc.getBaseline()->getDoubleAttr("slope") == 0.0);
  const auto lengths = calc.getPDFDerivatives({{"a"}, {"b"}, {"c"}});
  for (int axis = 0; axis < 3; ++axis) {
    INFO(POSITIONS[axis]);
    Parameters params;
    for (int i = 0; i < s->countSites(); ++i)
      params.push_back({POSITIONS[axis], i});
    const auto rows = calc.getPDFDerivatives(params);
    QuantityType sum(calc.getRgrid().size(), 0.0);
    for (int i = 0; i < s->countSites(); ++i)
      addScaled(sum, rows[i], s->at(i).xyz_cartn[axis] / cell[axis]);
    CHECK(maxRelativeError(sum, lengths[axis]) <= KERNEL_TOLERANCE);
  }
}

TEST_CASE("TestPDFDerivatives::test_site_mask", "[PDFDerivatives]") {
  const auto s = mixedSites();
  auto setup = [](PDFCalculator& c) {
    setupJeong(c);
    c.setPairMask(0, PairQuantity::ALLATOMSINT, false);
  };
  PDFCalculator calc;
  setup(calc);
  calc.eval(s);
  const auto rows = calc.getPDFDerivatives({{"uiso", 0}, {"u12", 0}, {"z", 0}});
  REQUIRE(rows.size() == 3);
  for (const auto& row : rows)
    CHECK(row == QuantityType(calc.getRgrid().size(), 0.0));
  checkDerivatives(
    s,
    {{"uiso", 5}, {"u11", 5}, {"y", 5}, {"uiso", 12}, {"u23", 12}, {"x", 12}},
    setup);
}

TEST_CASE("TestPDFDerivatives::test_parallel_columns", "[PDFDerivatives]") {
  checkParallelColumns<PDFCalculator>(setupLarge);
}

TEST_CASE("TestPDFDerivatives::test_parallel_mask", "[PDFDerivatives]") {
  const auto s = largeCell();
  const Parameters params = {{"x", 3},   {"delta2"},  {"u13", 17},
                             {"gamma"},  {"uiso", 0}, {"a"},
                             {"qbroad"}, {"y", 38},   {"gamma"}};
  PDFCalculator calc;
  setupLarge(calc);
  calc.setTypeMask("Ti4+", "O2-", false);
  calc.eval(s);
  const auto rows = calc.getPDFDerivatives(params);
  const auto again = calc.getPDFDerivatives(params);
  REQUIRE(rows.size() == params.size());
  REQUIRE(again.size() == params.size());
  for (size_t i = 0; i < params.size(); ++i) {
    INFO("column " << i);
    CHECK(sameBits(rows[i], again[i]));
    CHECK(sameBits(rows[i], calc.getPDFDerivatives({params[i]}).at(0)));
  }
  // A change beyond the pair-table skin must rebuild the reverse ranges.
  s->at(17).xyz_cartn[0] += 0.5;
  calc.eval(s);
  PDFCalculator fresh;
  setupLarge(fresh);
  fresh.setTypeMask("Ti4+", "O2-", false);
  fresh.eval(s);
  CHECK(calc.getPDFDerivatives(params) == fresh.getPDFDerivatives(params));
}

TEST_CASE("TestPDFDerivatives::test_parallel_cluster", "[PDFDerivatives]") {
  // A triangle with more than two workers' worth of pairs. Its first and
  // last sites each have pairs at only one end.
  const auto cell = largeCell();
  auto s = std::make_shared<AtomicStructureAdapter>();
  for (int i = 0; i < 5; ++i) {
    for (auto atom : *cell) {
      atom.xyz_cartn[1] += i * cell->getLattice().b();
      s->append(atom);
    }
  }
  PDFCalculator calc;
  setupLarge(calc);
  calc.eval(s);
  const Parameters params = {
    {"x", 0}, {"uiso", 79}, {"delta2"}, {"u12", s->countSites() - 1}};
  const auto rows = calc.getPDFDerivatives(params);
  REQUIRE(rows.size() == params.size());
  for (size_t i = 0; i < params.size(); ++i)
    CHECK(sameBits(rows[i], calc.getPDFDerivatives({params[i]}).at(0)));
}

TEST_CASE("TestPDFDerivatives::test_shared_structure", "[PDFDerivatives]") {
  const auto s = largeCell();
  const Parameters params = {{"uiso", 2}, {"b"},       {"delta2"},
                             {"y", 19},   {"u11", 37}, {"z", 0}};
  PDFCalculator a, b;
  setupLarge(a);
  setupLarge(b);
  b.setDoubleAttr("delta2", 0.7);
  a.eval(s);
  b.eval(s);
  const auto first = a.getPDFDerivatives(params);
  const auto second = b.getPDFDerivatives(params);
  std::latch start(2);
  auto pending = std::async(std::launch::async, [&] {
    start.arrive_and_wait();
    return a.getPDFDerivatives(params);
  });
  start.arrive_and_wait();
  const auto other = b.getPDFDerivatives(params);
  CHECK(pending.get() == first);
  CHECK(other == second);
}

TEST_CASE("TestPDFDerivatives::test_caller_thread", "[PDFDerivatives]") {
  struct Baseline : LinearBaseline {
    double operator()(const double& r) const override {
      return 2 * LinearBaseline::operator()(r);
    }
    const std::thread::id owner = std::this_thread::get_id();
    const std::string& type() const override {
      if (owner != std::this_thread::get_id())
        throw std::logic_error("baseline on worker");
      return LinearBaseline::type();
    }
  };
  PDFCalculator calc;
  setupLarge(calc);
  const auto envelope = std::make_shared<CallerEnvelope>();
  calc.addEnvelope(envelope);
  calc.eval(largeCell());
  envelope->calls = 0;
  CHECK(calc.getPDFDerivatives(LATTICE).size() == LATTICE.size());
  CHECK(envelope->calls == calc.getExtendedRgrid().size());
  calc.setBaseline(std::make_shared<Baseline>());
  calc.eval();
  checkUnavailable(calc, {"a"}, "baseline");
  CHECK(calc.hasPDFDerivative({"x", 0}));
}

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

TEST_CASE("TestPDFDerivatives::test_mixed_columns", "[PDFDerivatives]") {
  const Parameters params = {{"y", 5},  {"delta2"}, {"u13", 0},
                             {"gamma"}, {"x", 0},   {"uiso", 5},
                             {"a"},     {"qbroad"}, {"u13", 0}};
  checkUpdate(triclinic(), 0, params, withJeong([](auto& c) {
                c.setQmax(22);
                c.setDoubleAttr("qdamp", 0.03);
              }));
}

TEST_CASE("TestPDFDerivatives::test_stale", "[PDFDerivatives]") {
  for (auto mode : {BASIC, OPTIMIZED, PQEvaluatorType::CHECK}) {
    PDFCalculator c;
    c.setEvaluatorType(mode);
    auto s = mixedSites();
    c.eval(s);
    auto stale = [&] { checkUnavailable(c, {"x", 0}, "eval()"); };
    s->at(0).xyz_cartn[0] += 0.01;
    stale();
    c.eval();
    CHECK(c.hasPDFDerivative({"x", 0}));
    std::swap(s->at(0), s->at(1));
    stale();
    std::swap(s->at(0), s->at(1));
    s->append(s->at(0));
    checkUnavailable(c, {"x", s->countSites() - 1}, "eval()");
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
  const int n = stru->countSites();
  const Parameters invalid = {{"uiso", n}, {"u12", -2},   {"uiso"},
                              {"x"},       {"y", n},      {"z", n},
                              {"a", 0},    {"gamma", -2}, {"delta1", 0}};
  for (const auto& p : invalid) checkUnavailable(calc, p, "site index");
  checkUnavailable(calc, {"width"}, "not an attribute");
  calc.setDoubleAttr("delta2", 1.2);
  checkUnavailable(calc, p, "eval()");
  calc.eval(stru);
  CHECK(calc.hasPDFDerivative(p));
  calc.setupParallelRun(0, 2);
  checkUnavailable(calc, p, "parallel");

  PDFCalculator atomic;
  atomic.eval(asCluster(*stru));
  for (const auto& parameter : LATTICE)
    checkUnavailable(atomic, parameter, "no lattice");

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

TEST_CASE("TestPDFDerivatives::test_envelope_derivatives", "[PDFDerivatives]") {
  checkEnvelopeDerivatives<PDFCalculator>();
}

TEST_CASE("TestPDFDerivatives::test_mixed_envelopes", "[PDFDerivatives]") {
  checkMixedEnvelopes<PDFCalculator>();
}

TEST_CASE("TestPDFDerivatives::test_envelope_availability",
          "[PDFDerivatives]") {
  checkEnvelopeAvailability<PDFCalculator>();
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
