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
 * TestPDFDerivatives -- analytic derivatives of getPDF() for both calculators
 *
 *****************************************************************************/

#include <algorithm>
#include <cmath>
#include <functional>
#include <future>
#include <latch>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>

#include <catch2/catch_template_test_macros.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_exception.hpp>

#include <diffpy/srreal/DebyePDFCalculator.hpp>
#include <diffpy/srreal/GaussianProfile.hpp>
#include <diffpy/srreal/JeongPeakWidth.hpp>
#include <diffpy/srreal/LinearBaseline.hpp>
#include <diffpy/srreal/PDFCalculator.hpp>
#if __has_include(<diffpy/srreal/kernels/PairDerivatives.hpp>)
#include <diffpy/srreal/kernels/PairDerivatives.hpp>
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

TEMPLATE_TEST_CASE("TestPDFDerivatives::test_displacement_limits",
                   "[PDFDerivatives]", PDFCalculator, DebyePDFCalculator) {
  const auto s = asCluster(*mixedSites());
  for (auto& atom : *s) {
    atom.uij_cartn = R3::zeromatrix();
    atom.anisotropy = false;
  }
  const std::string reason = "site displacement is not positive";
  const std::function<void(TestType&)> models[] = {setupJeong,
                                                   setupDebyeWaller};
  for (const auto& setup : models) {
    TestType calc;
    setup(calc);
    calc.eval(s);
    for (const auto& name : DISPLACEMENTS)
      checkUnavailable(calc, {name, 0}, reason);
    for (const auto& name : POSITIONS) CHECK(calc.hasPDFDerivative({name, 0}));
  }
  const auto positions = siteParameters(POSITIONS, 0, 5);
  if constexpr (std::is_same_v<TestType, PDFCalculator>) {
    // The peaks need a nonzero width for finite differences at zero
    // displacement.
    auto setup =
      withJeong([](auto& c) { c.setDoubleAttr("qbroad_seperable", 0.1); });
    checkCalculatorDerivatives<TestType>(s, positions, setup);
  } else {
    // With zero displacements the Debye-Waller width is zero and the Debye
    // sum still depends on the positions.
    checkCalculatorDerivatives<TestType>(s, positions, setupDebyeWaller);
  }
  TestType calc;
  setupConstant(calc);
  calc.eval(s);
  const auto params = siteParameters(DISPLACEMENTS, 0, 5);
  for (const auto& p : params) REQUIRE(calc.hasPDFDerivative(p));
  const auto rows = calc.getPDFDerivatives(params);
  REQUIRE(rows.size() == params.size());
  for (const auto& row : rows)
    CHECK(row == QuantityType(calc.getRgrid().size(), 0.0));

  // A site marked isotropic takes its displacement from Uxx alone.
  // Evaluate from scratch because the fast update requires equal diagonal
  // entries for an isotropic site.
  calc.setEvaluatorType(BASIC);
  auto& atom = s->at(0);
  atom.uij_cartn = 0.01 * R3::identity();
  auto& u = atom.uij_cartn;
  u(0, 0) = -0.01;
  calc.setPeakWidthModelByType("jeong");
  calc.eval(s);
  checkUnavailable(calc, {"uiso", 0}, reason);
  CHECK(calc.hasPDFDerivative({"x", 0}));
  u(0, 0) = 0.01;
  u(0, 2) = u(2, 0) = 0.02;
  calc.eval(s);
  CHECK(calc.hasPDFDerivative({"uiso", 0}));
  atom.anisotropy = true;
  for (double offdiag : {0.01, 0.02}) {
    u(0, 2) = u(2, 0) = offdiag;
    calc.eval(s);
    checkUnavailable(calc, {"uiso", 0}, reason);
    checkUnavailable(calc, {"u13", 0}, reason);
    CHECK(calc.hasPDFDerivative({"x", 0}));
  }
}

TEMPLATE_TEST_CASE("TestPDFDerivatives::test_occupancy", "[PDFDerivatives]",
                   PDFCalculator, DebyePDFCalculator) {
  auto check = [](const StructureAdapterPtr& s,
                  const std::function<void(TestType&)>& setup) {
    TestType calc;
    setup(calc);
    calc.eval(s);
    const auto rows = checkOccupancyIdentity(calc);
    for (int i = 0; i < s->countSites(); ++i) {
      const auto fd = centralDifference<TestType>(
        s, setup, 5e-6,
        [i](auto&, auto& source, double h) { source[i].occupancy += h; });
      INFO("site " << i << ", occupancy " << s->siteOccupancy(i));
      INFO("Max absolute error " << maxRelativeError(rows[i], fd, 1.0));
      checkFD("occupancy", rows[i], fd);
    }
  };

  // Four sites: two Ti, one of them on a special position, Ca and O.
  auto s = mixedSites();
  s->at(2) = s->at(5);
  s->at(3) = s->at(8);
  for (int i = 0; i < 4; ++i) s->at(i).occupancy = 0.31 + 0.19 * i;
  auto crystal = asCrystal(*s);
  crystal->erase(crystal->begin() + 4, crystal->end());
  s->erase(s->begin() + 4, s->end());
  REQUIRE(crystal->siteMultiplicity(0) > 1);
  REQUIRE(crystal->siteMultiplicity(0) != crystal->siteMultiplicity(1));
  const Form forms[] = {
    {"cluster", asCluster(*s)},
    {"periodic", s},
    {"crystal", crystal},
    {"nometa", std::make_shared<NoMetaStructureAdapter>(crystal)},
    {"nosymmetry", nosymmetry(crystal)}};
  const std::function<void(TestType&)> models[] = {setupJeong, setupDebyeWaller,
                                                   setupConstant};
  for (const auto& [name, form] : forms) {
    INFO(name);
    for (const auto& model : models) {
      check(form, model);
      for (bool mask : {true, false}) {
        INFO("default mask " << mask);
        check(form, [&](TestType& c) {
          model(c);
          c.setScatteringFactorTableByType("neutron");
          c.maskAllPairs(mask);
          c.setPairMask(0, 2, !mask);
          c.setPairMask(2, 2, !mask);
          c.setQmin(1.7);
          c.setQmax(23);
          if constexpr (requires { c.setQstep(0.065); }) c.setQstep(0.065);
        });
      }
    }
  }
  // Two sites with zero occupancy.
  crystal->at(0).occupancy = crystal->at(3).occupancy = 0.0;
  check(crystal, setupJeong);
  // With zero displacements PDFCalculator adds no peaks, only its baseline.
  for (auto& atom : *s) atom.uij_cartn = R3::zeromatrix();
  check(s, setupDebyeWaller);

  if constexpr (std::is_same_v<TestType, PDFCalculator>) {
    auto cell = triclinic();
    cell->at(5).occupancy = 0.0;
    check(cell, withJeong([](auto& c) {
            c.setBaselineByType("zero");
            c.setPeakProfileByType("croppedgaussian");
            c.setQmin(1.2);
            c.setQmax(23);
            c.setPairMask(0, 5, false);
          }));
  }
}

TEMPLATE_TEST_CASE("TestPDFDerivatives::test_occupancy_update",
                   "[PDFDerivatives]", PDFCalculator, DebyePDFCalculator) {
  const auto s = largeCell();
  const auto changed =
    std::static_pointer_cast<PeriodicStructureAdapter>(s->clone());
  changed->at(17).occupancy = 0.37;
  const int last = s->countSites() - 1;
  const Parameters params = {{"occupancy", 17}, {"x", 17},
                             {"scale"},         {"a"},
                             {"uiso", 17},      {"occupancy", 0},
                             {"u13", 17},       {"delta2"},
                             {"qdamp"},         {"spdiameter"},
                             {"occupancy", 17}, {"occupancy", last}};
  TestType calc, fresh;
  for (auto* c : {&calc, &fresh}) {
    setupLarge(*c);
    c->addEnvelopeByType("sphericalshape");
    c->setDoubleAttr("spdiameter", 14.75);
    c->setPairMask(0, 17, false);
  }
  calc.eval(s);
  calc.eval(changed);
  REQUIRE(calc.getEvaluatorTypeUsed() == OPTIMIZED);
  const auto value = calc.value(), pdf = calc.getPDF();
  const auto rows = calc.getPDFDerivatives(params);
  REQUIRE(rows.size() == params.size());
  fresh.eval(changed);
  checkRows(rows, fresh.getPDFDerivatives(params));
  // A request for one column gives the same row as the full request.
  for (size_t i = 0; i < params.size(); ++i) {
    INFO(params[i].name);
    checkColumn(rows[i], calc.getPDFDerivatives({params[i]}).at(0));
  }
  CHECK(sameBits(calc.value(), value));
  CHECK(sameBits(calc.getPDF(), pdf));
  CHECK(calc.getEvaluatorType() == OPTIMIZED);
  CHECK(calc.getEvaluatorTypeUsed() == OPTIMIZED);
  calc.eval(s);
  CHECK(calc.getEvaluatorTypeUsed() == OPTIMIZED);
}

TEMPLATE_TEST_CASE("TestPDFDerivatives::test_occupancy_availability",
                   "[PDFDerivatives]", PDFCalculator, DebyePDFCalculator) {
  TestType calc;
  const PDFParameter p{"occupancy", 0};
  const auto s = asCluster(*loadPeriodic("Ni.stru"));
  s->erase(s->begin() + 2, s->end());
  calc.eval(s);
  checkUnavailable(calc, {"occupancy"}, "site index out of range");
  checkUnavailable(calc, {"occupancy", 2}, "site index out of range");
  s->at(0).occupancy = 0.0;
  checkUnavailable(calc, p, "call eval() after modifying the structure");
  s->at(1).occupancy = 0.0;
  calc.eval(s);
  checkUnavailable(calc, p, "total occupancy is not positive");
  s->at(1).occupancy = 1e-10;
  calc.eval(s);
  if constexpr (requires { calc.getBaseline(); })
    CHECK(calc.hasPDFDerivative(p));
  else
    checkUnavailable(calc, p, "total occupancy is not positive");

  // Opposite scattering factors give zero average but a nonzero pair term.
  s->at(0).occupancy = s->at(1).occupancy = 1.0;
  s->at(1).atomtype = "Cu";
  const auto& table = calc.getScatteringFactorTable();
  table->setCustomAs("Cu", "Ni", -table->lookup("Ni"));
  calc.eval(s);
  if constexpr (requires { calc.getBaseline(); }) {
    checkUnavailable(calc, p, "average scattering factor is zero");
    struct CustomLinear : LinearBaseline {};
    table->resetAll();
    calc.setBaseline(std::make_shared<CustomLinear>());
    calc.eval(s);
    checkUnavailable(calc, p, "unsupported custom linear baseline");
  } else {
    REQUIRE(calc.hasPDFDerivative(p));
    REQUIRE(std::ranges::any_of(calc.value(), [](double v) { return v != 0; }));
    CHECK(calc.getF() == QuantityType(calc.value().size(), 0.0));
    const QuantityType zero(calc.getRgrid().size(), 0.0);
    CHECK(calc.getPDFDerivatives({p}).at(0) == zero);
    const PDFVariable mixed = {{p, 1.0}, {{"uiso", 1}, 0.5}};
    CHECK(calc.getPDFDerivatives(std::vector<PDFVariable>{mixed}).at(0) ==
          zero);
  }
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

TEMPLATE_TEST_CASE("TestPDFDerivatives::test_translation", "[PDFDerivatives]",
                   PDFCalculator, DebyePDFCalculator) {
  const auto s = std::is_same_v<TestType, PDFCalculator>
                   ? mixedSites()
                   : asCluster(*mixedSites());
  TestType calc;
  setupJeong(calc);
  calc.eval(s);
  for (const auto& axis : POSITIONS) {
    INFO(axis);
    Parameters params;
    for (int i = 0; i < s->countSites(); ++i) params.push_back({axis, i});
    const QuantityType zero(calc.getRgrid().size(), 0.0);
    QuantityType sum(zero);
    double largest = 0;
    for (const auto& row : calc.getPDFDerivatives(params)) {
      addScaled(sum, row, 1.0);
      for (double x : row) largest = std::max(largest, std::abs(x));
    }
    REQUIRE(largest > 0.0);
    CHECK(maxRelativeError(sum, zero, largest) <= KERNEL_TOLERANCE);
  }
  if constexpr (std::is_same_v<TestType, PDFCalculator>) {
    calc.eval(singleSite());
    const auto rows = calc.getPDFDerivatives({{"x", 0}, {"y", 0}, {"z", 0}});
    REQUIRE(rows.size() == 3);
    for (const auto& row : rows)
      CHECK(row == QuantityType(calc.getRgrid().size(), 0.0));
  }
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
  checkDerivatives(s, LATTICE, setup);
  checkDerivatives(s, LATTICE, setupZero);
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

TEMPLATE_TEST_CASE("TestPDFDerivatives::test_parallel_columns",
                   "[PDFDerivatives]", PDFCalculator, DebyePDFCalculator) {
  {
    KernelGuard guard;
    const auto s = largeCell();
    Parameters params;
    for (int i = 0; i < s->countSites(); ++i) {
      for (const char* name : {"x", "y", "z", "uiso"})
        params.push_back({name, i});
    }
    setCalculationKernel("scalar");
    TestType calc;
    setupLarge(calc);
    calc.eval(s);
    const auto reference = calc.getPDFDerivatives(params);
    REQUIRE(reference.size() == params.size());
    testAllKernels([&] {
      const auto rows = calc.getPDFDerivatives(params);
      checkRows(rows, reference);
      // A request for the columns of one site gives the same rows as the
      // full request.
      for (int site : {0, 17, s->countSites() - 1}) {
        const size_t first = 4 * site;
        const auto one =
          calc.getPDFDerivatives({params[first], params[first + 1],
                                  params[first + 2], params[first + 3]});
        REQUIRE(one.size() == 4);
        for (size_t k = 0; k < one.size(); ++k)
          checkColumn(rows[first + k], one[k]);
      }
    });
  }
  if constexpr (std::is_same_v<TestType, DebyePDFCalculator>) {
    TestType calc;
    setupLarge(calc);
    const auto envelope = std::make_shared<CallerEnvelope>();
    calc.addEnvelope(envelope);
    calc.eval(largeCell());
    envelope->calls = 0;
    CHECK(calc.getPDFDerivatives(LATTICE).size() == LATTICE.size());
    CHECK(envelope->calls == calc.getRgrid().size());
  }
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
  REQUIRE(rows.size() == params.size());
  for (size_t i = 0; i < params.size(); ++i) {
    INFO("column " << i);
    checkColumn(rows[i], calc.getPDFDerivatives({params[i]}).at(0));
  }
  // After a large move the pairs are searched again. The derivatives equal
  // those of a new calculator.
  s->at(17).xyz_cartn[0] += 0.5;
  calc.eval(s);
  PDFCalculator fresh;
  setupLarge(fresh);
  fresh.setTypeMask("Ti4+", "O2-", false);
  fresh.eval(s);
  const auto updated = calc.getPDFDerivatives(params);
  const auto expected = fresh.getPDFDerivatives(params);
  REQUIRE(updated.size() == params.size());
  REQUIRE(expected.size() == params.size());
  for (size_t i = 0; i < params.size(); ++i) {
    INFO("column " << i);
    checkColumn(updated[i], expected[i]);
  }
}

TEST_CASE("TestPDFDerivatives::test_parallel_cluster", "[PDFDerivatives]") {
  // A cluster with many pairs. Its first and last sites appear at one end
  // of their pairs only.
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
    checkColumn(rows[i], calc.getPDFDerivatives({params[i]}).at(0));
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
  checkRows(pending.get(), first);
  checkRows(other, second);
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

TEMPLATE_TEST_CASE("TestPDFDerivatives::test_reentrant_envelope",
                   "[PDFDerivatives]", PDFCalculator, DebyePDFCalculator) {
  struct ReentrantScale : ScaleEnvelope {
    explicit ReentrantScale(TestType& c) : calc(c) {}
    TestType& calc;
    mutable bool called = false;
    mutable Rows nested;
    mutable QuantityType pdf;
    double operator()(const double& r) const override {
      if (!called) {
        called = true;
        // A different all-pairs request reuses the partial row storage.
        nested = calc.getPDFDerivatives(JEONG);
        pdf = calc.getPDF();
      }
      return ScaleEnvelope::operator()(r);
    }
  };
  KernelGuard guard;
  setCalculationKernel("scalar");
  TestType calc;
  setupLarge(calc);
  calc.eval(largeCell());
  const auto pdf = calc.getPDF();
  const auto widths = calc.getPDFDerivatives(JEONG);
  const auto expected = calc.getPDFDerivatives(LATTICE);
  const auto envelope = std::make_shared<ReentrantScale>(calc);
  envelope->setScale(calc.getDoubleAttr("scale"));
  calc.addEnvelope(envelope);
  const auto rows = calc.getPDFDerivatives(LATTICE);
  REQUIRE(envelope->called);
  CHECK(sameBits(envelope->pdf, pdf));
  REQUIRE(envelope->nested.size() == JEONG.size());
  checkRows(envelope->nested, widths);
  REQUIRE(rows.size() == LATTICE.size());
  checkRows(rows, expected);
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
    // delta2 large enough that the shortest Ti-O peaks vanish.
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
    const auto rows = c.getPDFDerivatives(JEONG);
    const auto copied = copy.getPDFDerivatives(JEONG);
    REQUIRE(copied.size() == rows.size());
    // Both broadening derivatives vanish at their default settings.
    for (size_t i = 0; i < rows.size(); ++i) checkColumn(copied[i], rows[i]);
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
  CHECK(calc.getPDFDerivatives(Parameters{}).empty());
  setupJeong(calc);
  calc.setEvaluatorType(BASIC);
  calc.eval(loadPeriodic("CaTiO3.stru"));
  const auto value = calc.value();
  const auto pdf = calc.getPDF();
  const auto result =
    calc.getPDFDerivatives({{"qbroad"}, {"delta2"}, {"qbroad"}});
  REQUIRE(result.size() == 3);
  checkColumn(result[2], result[0]);
  checkColumn(result[0], calc.getPDFDerivatives({{"qbroad"}}).at(0));
  checkColumn(result[1], calc.getPDFDerivatives({{"delta2"}}).at(0));
  CHECK(calc.value() == value);
  CHECK(calc.getPDF() == pdf);
  CHECK(calc.getEvaluatorTypeUsed() == BASIC);
  // A copy of the calculator gives the same derivatives.
  PDFCalculator copy(calc);
  checkColumn(result[1], copy.getPDFDerivatives({{"delta2"}}).at(0));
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
  // The envelope parameters do not depend on the pair sum.
  CHECK(derived.hasPDFDerivative({"scale"}));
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

TEMPLATE_TEST_CASE("TestPDFDerivatives::test_envelope_derivatives",
                   "[PDFDerivatives]", PDFCalculator, DebyePDFCalculator) {
  TestType calc;
  setupEnvelopes(calc);
  calc.eval(mixedSites());
  checkEnvelopeFD(calc);
  const auto grid = calc.getRgrid();
  const auto pdf = calc.getPDF();
  const auto scale = calc.getDoubleAttr("scale");
  auto scaled = calc.getPDFDerivatives({{"scale"}}).at(0);
  for (double& v : scaled) v *= scale;
  CHECK(maxRelativeError(scaled, pdf) <= 1e-15);

  const QuantityType zero(grid.size(), 0.0);
  calc.setDoubleAttr("scale", 0.0);
  const auto rows = calc.getPDFDerivatives(ENVELOPES);
  CHECK(rows.at(1) == zero);
  CHECK(rows.at(2) == zero);
  calc.setDoubleAttr("scale", 1.0);
  CHECK(maxRelativeError(rows.at(0), calc.getPDF()) <= 1e-15);

  const auto middle = grid.size() / 2;
  calc.setDoubleAttr("spdiameter", grid.at(middle));
  const auto shape = calc.getPDFDerivatives({{"spdiameter"}}).at(0);
  REQUIRE(shape.size() == grid.size());
  CHECK(std::ranges::all_of(shape.begin() + middle, shape.end(),
                            [](double x) { return x == 0.0; }));
  for (const auto& name : {"qdamp", "spdiameter"}) {
    for (double x : {0.0, -0.1}) {
      calc.setDoubleAttr(name, x);
      CHECK(calc.getPDFDerivatives({{name}}).at(0) == zero);
    }
  }
}

TEMPLATE_TEST_CASE("TestPDFDerivatives::test_mixed_envelopes",
                   "[PDFDerivatives]", PDFCalculator, DebyePDFCalculator) {
  struct Extra : CallerEnvelope {
    const std::string& type() const override {
      static const std::string name = "test";
      return name;
    }
  };
  TestType calc;
  setupEnvelopes(calc);
  calc.eval(largeCell());
  const Parameters params = {{"qdamp"},      {"x", 0},   {"scale"}, {"a"},
                             {"spdiameter"}, {"delta2"}, {"qdamp"}};
  const auto plain = calc.getPDFDerivatives(params);
  const auto extra = std::make_shared<Extra>();
  extra->setScale(0.73);
  calc.addEnvelope(extra);
  const auto value = calc.value(), pdf = calc.getPDF();
  const auto evaluator = calc.getEvaluatorTypeUsed();
  extra->calls = 0;
  const auto rows = calc.getPDFDerivatives(params);
  if constexpr (requires { calc.getExtendedRgrid(); })
    CHECK(extra->calls == calc.getExtendedRgrid().size());
  else
    CHECK(extra->calls == calc.getRgrid().size());
  REQUIRE(rows.size() == params.size());
  for (size_t i = 0; i < rows.size(); ++i) {
    INFO(params[i].name);
    checkColumn(rows[i], calc.getPDFDerivatives({params[i]}).at(0));
    auto expected = plain.at(i);
    for (double& v : expected) v *= extra->getScale();
    CHECK(maxRelativeError(rows[i], expected) <= 1e-15);
  }
  CHECK(sameBits(calc.value(), value));
  CHECK(sameBits(calc.getPDF(), pdf));
  CHECK(calc.getEvaluatorTypeUsed() == evaluator);
}

TEMPLATE_TEST_CASE("TestPDFDerivatives::test_envelope_availability",
                   "[PDFDerivatives]", PDFCalculator, DebyePDFCalculator) {
  TestType calc;
  calc.addEnvelopeByType("sphericalshape");
  for (const auto& p : ENVELOPES) CHECK(calc.hasPDFDerivative(p));
  const QuantityType zero(calc.getPDF().size(), 0.0);
  CHECK(calc.getPDFDerivatives(ENVELOPES) == Rows(ENVELOPES.size(), zero));
  CHECK(calc.getEvaluatorTypeUsed() == NONE);

  const auto s = mixedSites();
  auto check = [](TestType& c, const std::string& reason) {
    INFO(reason);
    checkEnvelopeFD(c);
    checkUnavailable(c, {"delta1"}, reason);
    const auto message =
      Catch::Matchers::Message("PDF derivative 'delta1': " + reason);
    CHECK_THROWS_MATCHES(
      c.getPDFDerivatives({{"scale"}, {"delta1"}, {"qdamp"}}),
      std::invalid_argument, message);
    CHECK_THROWS_MATCHES(c.getPDFDerivatives({{"delta1"}, {"scale"}}),
                         std::invalid_argument, message);
  };
  setupEnvelopes(calc);
  calc.eval(s);
  s->at(0).xyz_cartn[0] += 0.01;
  check(calc, "call eval() after modifying the structure");
  calc.setDoubleAttr("delta1", 0.4);
  check(calc, "call eval() with the current configuration first");
  calc.setupParallelRun(0, 2);
  calc.eval(s);
  check(calc, "partitioned parallel evaluation");

  PairByPair<TestType> derived;
  setupEnvelopes(derived);
  derived.eval(s);
  if constexpr (requires { derived.getExtendedRgrid(); }) {
    check(derived, "derived PDFCalculator");
    struct CustomProfile : GaussianProfile {};
    TestType profile;
    setupEnvelopes(profile);
    profile.setPeakProfile(std::make_shared<CustomProfile>());
    profile.eval(s);
    check(profile, "unsupported peak profile");
  } else {
    check(derived, "derived DebyePDFCalculator");
  }
  struct CustomWidth : JeongPeakWidth {};
  TestType width;
  setupEnvelopes(width);
  width.setPeakWidthModel(std::make_shared<CustomWidth>());
  width.eval(s);
  check(width, "unsupported peak width model");

  struct CustomAdapter : AtomicStructureAdapter {};
  auto cluster = std::make_shared<CustomAdapter>();
  cluster->assign(s->begin(), s->end());
  TestType adapter;
  setupEnvelopes(adapter);
  adapter.eval(cluster);
  check(adapter, "unsupported structure adapter");

  // The first unavailable parameter in the request is the one reported.
  calc.popEnvelopeByType("scale");
  checkUnavailable(calc, {"scale"}, "no such envelope in use");
  CHECK_THROWS_MATCHES(
    calc.getPDFDerivatives({{"qdamp"}, {"scale"}, {"delta1"}}),
    std::invalid_argument,
    Catch::Matchers::Message(
      "PDF derivative 'scale': no such envelope in use"));
  calc.addEnvelope(std::make_shared<CallerEnvelope>());
  checkUnavailable(calc, {"scale"}, "unsupported custom envelope");
  for (const auto& p : ENVELOPES)
    checkUnavailable(calc, {p.name, 0},
                     "envelope parameters take no site index");
}

TEMPLATE_TEST_CASE("TestPDFDerivatives::test_variables", "[PDFDerivatives]",
                   PDFCalculator, DebyePDFCalculator) {
  const auto s = mixedSites();
  s->at(0).occupancy = 0.41;
  const auto crystal = asCrystal(*s);
  for (auto& atom : *crystal) makeIsotropic(atom);
  REQUIRE(crystal->siteMultiplicity(0) > 1);
  const Form forms[] = {
    {"cluster", asCluster(*s)}, {"periodic", s}, {"crystal", crystal}};
  const std::function<void(TestType&)> models[] = {setupJeong, setupDebyeWaller,
                                                   setupConstant};
  for (const auto& [name, form] : forms) {
    INFO(name);
    for (const auto& setup : models) {
      TestType calc;
      setup(calc);
      calc.setPairMask(0, 5, false);
      calc.setDoubleAttr("qdamp", 0.03);
      calc.setQmax(23);
      calc.eval(form);
      PDFVariable mixed = {{{"scale"}, 0.6},     {{"occupancy", 0}, -0.7},
                           {{"uiso", 5}, 0.025}, {{"occupancy", 5}, 0.3},
                           {{"qdamp"}, 0.2},     {{"uiso", 5}, -0.01}};
      if (name != "cluster") {
        mixed.push_back({{"a"}, 0.5});
        mixed.push_back({{"gamma"}, -0.3});
      }
      if (name != "crystal") {
        mixed.push_back({{"z", 5}, -0.4});
        mixed.push_back({{"u12", 0}, 0.07});
      }
      if (calc.hasPDFDerivative({"delta2"})) {
        mixed.push_back({{"delta2"}, 1.2});
        mixed.push_back({{"qbroad"}, -0.22});
      }
      if (calc.hasPDFDerivative({"width"})) mixed.push_back({{"width"}, 0.4});
      const PDFVariable envelopes = {{{"scale"}, 0.7}, {{"qdamp"}, -0.2}};
      Variables vars = {mixed,
                        {},
                        envelopes,
                        {{{"scale"}, 1.0}},
                        {{{"occupancy", 0}, 1.0}},
                        {{{"occupancy", 0}, 0.0},
                         {{"uiso", 5}, 0.03},
                         {{"occupancy", 5}, -0.2}}};
      const auto rows = checkVariableSums(calc, vars);
      checkColumn(rows[0], calc.getPDFDerivatives(Variables{mixed}).at(0));
    }
  }
}

TEMPLATE_TEST_CASE("TestPDFDerivatives::test_variable_fd", "[PDFDerivatives]",
                   PDFCalculator, DebyePDFCalculator) {
  const auto cubic = loadPeriodic("Ni.stru");
  for (auto& atom : *cubic) atom.uij_cartn = 0.005 * R3::identity();
  TestType calc;
  setupJeong(calc);
  calc.eval(cubic);
  const PDFVariable edge = {{{"a"}, 1.0}, {{"b"}, 1.0}, {{"c"}, 1.0}};
  PDFVariable uiso;
  for (int i = 0; i < cubic->countSites(); ++i)
    uiso.push_back({{"uiso", i}, 1.0});
  const auto rows = checkVariableSums(calc, {edge, uiso, {{{"a"}, 1.0}}});
  const auto de = centralDifference<TestType>(
    cubic, setupJeong, 3e-6, [](auto&, auto& source, double h) {
      auto& periodic = dynamic_cast<PeriodicStructureAdapter&>(source);
      auto cell = cellOf(periodic);
      for (int j = 0; j < 3; ++j) cell[j] += h;
      changeCell(periodic, cell);
    });
  const auto du = centralDifference<TestType>(
    cubic, setupJeong, 2e-7, [](auto&, auto& source, double h) {
      for (auto& atom : source) atom.uij_cartn += h * R3::identity();
    });
  checkFD("cubic edge", rows[0], de);
  checkFD("common uiso", rows[1], du);

  // The first fractional coordinate moves the atom along all three axes.
  const auto s = triclinic();
  const auto dr = s->getLattice().cartesian({1, 0, 0});
  PDFVariable fractional;
  for (int j = 0; j < 3; ++j) fractional.push_back({{POSITIONS[j], 0}, dr[j]});
  calc.eval(s);
  const auto df = centralDifference<TestType>(
    s, setupJeong, 5e-7, [](auto&, auto& source, double h) {
      const auto& cell =
        dynamic_cast<PeriodicStructureAdapter&>(source).getLattice();
      auto f = cell.fractional(source[0].xyz_cartn);
      f[0] += h;
      source[0].xyz_cartn = cell.cartesian(f);
    });
  checkFD("fractional coordinate", checkVariableSums(calc, {fractional})[0],
          df);
}

TEMPLATE_TEST_CASE("TestPDFDerivatives::test_small_cell_columns",
                   "[PDFDerivatives]", PDFCalculator, DebyePDFCalculator) {
  const auto s = loadPeriodic("Ni.stru");
  REQUIRE(s->countSites() == 4);
  for (auto& atom : *s) atom.uij_cartn = 0.005 * R3::identity();
  const PDFVariable edge = {{{"a"}, 1.0}, {{"b"}, 1.0}, {{"c"}, 1.0}};
  const PDFVariable tied = {{{"uiso", 0}, 1.0},
                            {{"uiso", 1}, -0.25},
                            {{"uiso", 2}, 0.5},
                            {{"uiso", 3}, 2.0}};
  Variables vars = {edge,           {{{"delta2"}, 1.0}}, tied, {{{"a"}, 1.0}},
                    {{{"b"}, 1.0}}, {{{"c"}, 1.0}},      {}};
  const size_t firstSite = vars.size();
  for (int i = 0; i < s->countSites(); ++i)
    vars.push_back({{{"uiso", i}, 1.0}});
  for (bool masked : {false, true}) {
    INFO("masked " << masked);
    TestType calc;
    setupLarge(calc);
    // More than 40000 pairs, with many sites contributing to each shell.
    calc.setRmax(36);
    if (masked) calc.setPairMask(3, PairQuantity::ALLATOMSINT, false);
    calc.eval(s);
    const auto rows = checkVariableSums(calc, vars);
    for (size_t i = 0; i < vars.size(); ++i) {
      INFO("variable " << i);
      checkColumn(rows[i], calc.getPDFDerivatives(Variables{vars[i]}).at(0));
    }
    const QuantityType zero(calc.getRgrid().size(), 0.0);
    CHECK(rows[firstSite] != zero);
    CHECK((rows.back() == zero) == masked);
  }
}

TEMPLATE_TEST_CASE("TestPDFDerivatives::test_variable_groups",
                   "[PDFDerivatives]", PDFCalculator, DebyePDFCalculator) {
  const auto s = largeCell();
  const Form forms[] = {{"cluster", asCluster(*s)}, {"periodic", s}};
  for (const auto& [name, form] : forms) {
    INFO(name);
    TestType calc;
    setupLarge(calc);
    calc.eval(form);
    auto moved = form->clone();
    sourceSites(*moved)[0].xyz_cartn[0] += 0.012;
    calc.eval(moved);
    REQUIRE(calc.getEvaluatorTypeUsed() == OPTIMIZED);
    const auto value = calc.value(), pdf = calc.getPDF();

    // Tied sites share an internal pair and, in the cell, have self images.
    PDFVariable uiso, occupancy, translation, even, odd;
    for (int i = 0; i < moved->countSites(); ++i) {
      uiso.push_back({{"uiso", i}, 1.0});
      (i % 2 ? odd : even).push_back(uiso.back());
      occupancy.push_back({{"occupancy", i}, moved->siteOccupancy(i)});
      translation.push_back({{"x", i}, 1.0});
    }
    Variables vars = {occupancy,        uiso, even, odd, {{{"delta2"}, 1.0}},
                      {{{"x", 0}, 1.0}}};
    for (int i = 0; i < moved->countSites(); i += 2) {
      vars.push_back({{{"x", i}, 0.5}, {{"x", i + 1}, 1.0}});
      vars.push_back({{{"uiso", i + 1}, 0.2}, {{"occupancy", i}, -0.4}});
    }
    const auto rows = checkVariableSums(calc, vars);
    for (size_t i = 0; i < rows.size(); ++i)
      checkColumn(rows[i], calc.getPDFDerivatives(Variables{vars[i]}).at(0));
    const double error = maxRelativeError(rows[0], pdf);
    INFO("Occupancy identity " << error);
    CHECK(error <= KERNEL_TOLERANCE);
    const auto shift = calc.getPDFDerivatives(Variables{translation});
    CHECK(shift.at(0) == QuantityType(pdf.size(), 0.0));
    CHECK(sameBits(calc.value(), value));
    CHECK(sameBits(calc.getPDF(), pdf));
    CHECK(calc.getEvaluatorType() == OPTIMIZED);
    CHECK(calc.getEvaluatorTypeUsed() == OPTIMIZED);
    calc.eval(form);
    CHECK(calc.getEvaluatorTypeUsed() == OPTIMIZED);
  }
}

TEMPLATE_TEST_CASE("TestPDFDerivatives::test_variable_availability",
                   "[PDFDerivatives]", PDFCalculator, DebyePDFCalculator) {
  TestType calc;
  const PDFVariable env = {{{"scale"}, 1.0}, {{"qdamp"}, -0.5}};
  const QuantityType zero(calc.getPDF().size(), 0.0);
  CHECK(calc.getPDFDerivatives(Variables{env, {}}) == Rows(2, zero));
  CHECK(calc.getEvaluatorTypeUsed() == NONE);
  const Variables vars = {
    env,
    {{{"scale"}, 1.0}, {{"x", 0}, 0.0}, {{"bad"}, 0.0}, {{"uiso", -1}, 1.0}},
    {{{"a", 0}, 1.0}}};
  auto message = [&](const PDFParameter& p) {
    try {
      calc.getPDFDerivatives({p});
      FAIL("Unavailable parameter accepted");
    } catch (const std::invalid_argument& e) {
      return Catch::Matchers::Message(e.what());
    }
  };
  CHECK_THROWS_MATCHES(calc.getPDFDerivatives(vars), std::invalid_argument,
                       message({"x", 0}));
  calc.eval(mixedSites());
  CHECK_THROWS_MATCHES(calc.getPDFDerivatives(vars), std::invalid_argument,
                       message({"bad"}));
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
TEST_CASE("TestPDFDerivatives::test_column_groups", "[PDFDerivatives]") {
  using namespace kernels;
  CHECK(localSiteLimit(101, MERGED_COLUMNS, true) == 0);
  CHECK(localSiteLimit(101, MERGED_COLUMNS + 1, true) == 12);
  CHECK(localSiteLimit(101, STREAMED_COLUMNS, false) == 0);
  CHECK(localSiteLimit(101, STREAMED_COLUMNS + 1, false) == 12);
  CHECK(localSiteLimit(7, STREAMED_COLUMNS + 1, false) == 0);

  PDFDerivativeColumn c;
  CHECK_FALSE(c.shared(12, 12));
  CHECK(c.shared(13, 12));
  CHECK(c.shared(1, 0));
  c.lattice.emplace();
  CHECK(c.shared(1, 12));
  c.lattice.reset();
  c.widths.emplace_back(&WidthGradient::ddelta2, 1.0);
  CHECK(c.shared(0, 12));
}

TEST_CASE("TestPDFDerivatives::test_derivative_workers", "[PDFDerivatives]") {
  using namespace kernels;
  CHECK(derivativeWorkers(0, 8, 32) == 1);
  CHECK(derivativeWorkers(6.24, 8, 32) == 2);
  CHECK(derivativeWorkers(6.25, 8, 32) == 3);
  CHECK(derivativeWorkers(100, 8, 32) == 8);
  CHECK(derivativeWorkers(100, 0, 32) == 1);
  // Eight partial rows fit, allowing four guests in a two-column group.
  const size_t points = PARTIAL_ROW_BYTES / sizeof(double) / 8;
  CHECK(derivativeWorkers(100, 8, partialWorkerLimit(points, 2)) == 5);
  CHECK(partialWorkerLimit(points + 1, 2) == 4);
  CHECK(partialWorkerLimit(points * 8, 2) == 1);
}

TEST_CASE("TestPDFDerivatives::test_pair_work", "[PDFDerivatives]") {
  using namespace kernels;
  auto workers = [](long long visits, size_t columns, double peaks) {
    return derivativeWorkers(pairWork(visits, columns, true, peaks), 32, 32);
  };
  // A short nickel sum merges to 136 peaks, even for six columns.
  CHECK(workers(10512, 1, 136) == 1);
  CHECK(workers(10512, 6, 136) == 1);
  CHECK(derivativeWorkers(6 * 2151 / TRANSFORM_POINTS, 32, 6) == 1);
  CHECK(workers(1000000, 1, 66492) == 32);
  // A lone site can visit fewer pairs than the full evaluation has peaks.
  CHECK(workers(3900, 4, 69047) == 6);
  CHECK(pairWork(3900, 4, false, 136) == pairWork(3900, 4, true, 0));
  CHECK(derivativeWorkers(pairWork(3900, 4, false, 136), 32, 32) == 6);
  CHECK(pairWork(GROUP_BATCH + 1, 2, true, 100) == 400 / PEAK_COLUMNS);
}

TEST_CASE("TestPDFDerivatives::test_group_owner", "[PDFDerivatives]") {
  // Remainder items belong to the first shares. A group that starts at
  // a boundary belongs to the worker on its right.
  const auto a = kernels::derivativeShare(14, 4, 0);
  const auto b = kernels::derivativeShare(14, 4, 1);
  const auto c = kernels::derivativeShare(14, 4, 2);
  const auto d = kernels::derivativeShare(14, 4, 3);
  CHECK(a.owns(0));
  CHECK_FALSE(b.owns(0));
  CHECK_FALSE(c.owns(0));
  CHECK(b.owns(4));
  CHECK_FALSE(a.owns(4));
  CHECK(c.owns(8));
  CHECK(c.owns(10));
  CHECK_FALSE(c.owns(11));
  CHECK(d.owns(11));
  CHECK(d.last == 14);
}

namespace {

void checkGroupedColumns(PDFCalculator& calc, const Parameters& params) {
  const auto rows = calc.getPDFDerivatives(params);
  REQUIRE(rows.size() == params.size());
  for (size_t i = 0; i < params.size(); ++i) {
    INFO("column " << i);
    checkColumn(rows[i], calc.getPDFDerivatives({params[i]}).at(0));
  }
}

}  // namespace

TEST_CASE("TestPDFDerivatives::test_split_group", "[PDFDerivatives]") {
  KernelGuard guard;
  setCalculationKernel("scalar");
  PDFCalculator calc;
  setupLarge(calc);
  calc.eval(largeCell());
  // The shared group spans the full pair list. Some workers touch only
  // the common columns. A repeated column shares the reduced result.
  checkGroupedColumns(calc, {{"a"}, {"uiso", 0}, {"x", 39}, {"delta2"}, {"a"}});
}

TEST_CASE("TestPDFDerivatives::test_peak_modes", "[PDFDerivatives]") {
  KernelGuard guard;
  setCalculationKernel("scalar");
  CHECK(kernels::mergePeaks(0, 0));
  CHECK(kernels::mergePeaks(100, 74));
  CHECK_FALSE(kernels::mergePeaks(100, 75));
  struct Inspect : PairQuantity {
    static bool merges(const PairQuantity& calc) {
      const auto& stats = calc.*&Inspect::mallpairs;
      REQUIRE(stats.pairs > 0);
      return kernels::mergePeaks(stats.pairs, stats.peaks);
    }
  };
  for (bool merge : {true, false}) {
    CAPTURE(merge);
    PDFCalculator calc;
    setupLarge(calc);
    calc.eval(merge ? loadPeriodic("Ni.stru") : largeCell());
    REQUIRE(Inspect::merges(calc) == merge);
    checkGroupedColumns(calc, {{"uiso", 0}, {"occupancy", 1}, {"uiso", 2}});
  }
}
#endif
