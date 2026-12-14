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
 * Helpers for testing analytic PDF derivatives.
 *
 *****************************************************************************/

#ifndef PDF_DERIVATIVE_TEST_HELPERS_HPP_INCLUDED
#define PDF_DERIVATIVE_TEST_HELPERS_HPP_INCLUDED

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <memory>
#include <span>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include <catch2/matchers/catch_matchers_exception.hpp>

#include <diffpy/srreal/DebyePDFCalculator.hpp>
#include <diffpy/srreal/GaussianProfile.hpp>
#include <diffpy/srreal/JeongPeakWidth.hpp>
#include <diffpy/srreal/LinearBaseline.hpp>
#include <diffpy/srreal/PDFCalculator.hpp>
#include <diffpy/srreal/ScaleEnvelope.hpp>

#include "pair_test_helpers.hpp"

namespace derivtests {
using namespace diffpy::srreal;
using namespace pairtests;

using Parameters = std::vector<PDFParameter>;
using Rows = std::vector<QuantityType>;
const double KERNEL_TOLERANCE = 1e-12;
const double FD_TOLERANCE = 1e-7;
inline const Parameters JEONG = {
  {"delta1"}, {"delta2"}, {"qbroad"}, {"qbroad_seperable"}};
inline const std::vector<std::string> DISPLACEMENTS = {
  "uiso", "u11", "u22", "u33", "u12", "u13", "u23"};
inline const std::vector<std::string> POSITIONS = {"x", "y", "z"};
inline const Parameters LATTICE = {{"a"},     {"b"},    {"c"},
                                   {"alpha"}, {"beta"}, {"gamma"}};

inline void setJeongAttributes(auto& calc) {
  calc.setDoubleAttr("delta1", 0.3);
  calc.setDoubleAttr("delta2", 1.2);
  calc.setDoubleAttr("qbroad", 0.03);
  calc.setDoubleAttr("qbroad_seperable", 0.02);
}

inline void setupRange(PDFCalculator& calc) {
  // Keep the range off pair shells and the moving tails below FD precision.
  calc.setRmax(8.731);
  calc.setDoubleAttr("peakprecision", 1e-16);
}

inline void setupRange(DebyePDFCalculator& calc) {
  // Cap the extension below the termination ripples alone. Keep both pair
  // limits off the shells and the same Q grid for both perturbations.
  calc.setMaxExtension(0.61);
  calc.setRmin(1.34);
  calc.setRmax(8.731);
  calc.setDebyePrecision(0);
}

inline constexpr auto setupJeong = [](auto& calc) {
  setupRange(calc);
  setJeongAttributes(calc);
};

inline constexpr auto setupConstant = [](auto& calc) {
  setupRange(calc);
  calc.setPeakWidthModelByType("constant");
  calc.setDoubleAttr("width", 0.21);
};

inline constexpr auto setupDebyeWaller = [](auto& calc) {
  setupJeong(calc);
  calc.setPeakWidthModelByType("debye-waller");
};

inline constexpr auto setupLarge = [](auto& calc) {
  setupJeong(calc);
  calc.setRmax(16.731);
  calc.setQmax(25);
  calc.setDoubleAttr("qdamp", 0.03);
  calc.setDoubleAttr("scale", 1.2);
};

inline void checkFD(const std::string& name, const QuantityType& actual,
                    const QuantityType& fd) {
  // Relative to the largest absolute derivative, rejecting nonfinite values.
  const double error = maxRelativeError(actual, fd);
  INFO("FD " << name << " " << error);
  CHECK(error <= FD_TOLERANCE);
}

inline void makeIsotropic(Atom& atom) {
  const auto& u = atom.uij_cartn;
  atom.uij_cartn = ((u(0, 0) + u(1, 1) + u(2, 2)) / 3) * R3::identity();
  atom.anisotropy = false;
}

inline PeriodicStructureAdapterPtr mixedSites() {
  auto s = loadPeriodic("CaTiO3.stru");
  // All sites in the file are anisotropic. Break the special positions too.
  makeIsotropic(s->at(5));
  s->at(0).xyz_cartn += R3::Vector(0.13, 0.21, 0.17);
  s->at(5).xyz_cartn += R3::Vector(-0.17, 0.08, 0.15);
  REQUIRE(s->siteAnisotropy(0));
  REQUIRE_FALSE(s->siteAnisotropy(5));
  return s;
}

inline PeriodicStructureAdapterPtr singleSite() {
  auto s = loadPeriodic("CaTiO3.stru");
  s->erase(s->begin() + 1, s->end());
  REQUIRE(s->countSites() == 1);
  return s;
}

inline Parameters siteParameters(const std::vector<std::string>& names,
                                 int first, int second) {
  Parameters rv;
  for (int i : {first, second})
    for (const auto& name : names) rv.push_back({name, i});
  return rv;
}

using Form = std::pair<std::string, StructureAdapterPtr>;

inline std::vector<Form> siteForms(const PeriodicStructureAdapterPtr& s) {
  return {{"cluster", asCluster(*s)},
          {"nometa", nometa(s)},
          {"nosymmetry", nosymmetry(s)},
          {"wrapped crystal", nometa(nosymmetry(asCrystal(*s)))}};
}

// Perturb the source of a clone, keeping its wrappers and symmetry operations.
inline AtomicStructureAdapter& sourceSites(StructureAdapter& s) {
  if (auto* nm = dynamic_cast<NoMetaStructureAdapter*>(&s))
    return sourceSites(*nm->getSourceStructure());
  if (auto* ns = dynamic_cast<NoSymmetryStructureAdapter*>(&s))
    return sourceSites(*ns->getSourceStructure());
  return dynamic_cast<AtomicStructureAdapter&>(s);
}

// A fresh calculator avoids sharing models between the two perturbations.
template <class Calculator = PDFCalculator>
QuantityType centralDifference(
  const StructureAdapterPtr& s, const auto& setup, double h, auto shift,
  const std::function<void(Calculator&)>& after = {}) {
  auto pdfAt = [&](double step) {
    Calculator other;
    setup(other);
    auto copy = s->clone();
    shift(other, sourceSites(*copy), step);
    other.eval(copy);
    if (after) after(other);
    return other.getPDF();
  };
  auto plus = pdfAt(h);
  const auto minus = pdfAt(-h);
  REQUIRE(plus.size() == minus.size());
  for (size_t j = 0; j < plus.size(); ++j)
    plus[j] = (plus[j] - minus[j]) / (2 * h);
  return plus;
}

using Cell = std::array<double, 6>;

inline Cell cellOf(const PeriodicStructureAdapter& s) {
  const auto& l = s.getLattice();
  return {l.a(), l.b(), l.c(), l.alpha(), l.beta(), l.gamma()};
}

inline void changeCell(PeriodicStructureAdapter& s, const Cell& cell) {
  // Convert positions alone so the Cartesian displacement tensors stay fixed.
  for (auto& a : s) a.xyz_cartn = s.getLattice().fractional(a.xyz_cartn);
  s.setLatPar(cell[0], cell[1], cell[2], cell[3], cell[4], cell[5]);
  for (auto& a : s) a.xyz_cartn = s.getLattice().cartesian(a.xyz_cartn);
}

inline PeriodicStructureAdapterPtr triclinic() {
  auto s = mixedSites();
  changeCell(*s, {5.24, 5.82, 7.31, 81, 102, 74});
  return s;
}

inline void shiftParameter(AtomicStructureAdapter& s, const PDFParameter& p,
                           double h) {
  if (p.site == -1) {
    auto& periodic = dynamic_cast<PeriodicStructureAdapter&>(s);
    auto cell = cellOf(periodic);
    const auto it = std::ranges::find(LATTICE, p.name, &PDFParameter::name);
    REQUIRE(it != LATTICE.end());
    cell[it - LATTICE.begin()] += h;
    changeCell(periodic, cell);
    return;
  }
  if (p.name.size() == 1) {
    s[p.site].xyz_cartn[p.name[0] - 'x'] += h;
    return;
  }
  auto& u = s[p.site].uij_cartn;
  if (p.name == "uiso") {
    u += h * R3::identity();
  } else {
    const int i = p.name[1] - '1', j = p.name[2] - '1';
    u(i, j) += h;
    if (i != j) u(j, i) += h;
  }
}

template <class Calculator>
inline void checkCalculatorDerivatives(
  const StructureAdapterPtr& s, const Parameters& parameters, const auto& setup,
  bool zeroAngles = false, const std::function<void(Calculator&)>& after = {}) {
  Calculator calc;
  setup(calc);
  calc.eval(s);
  if (after) after(calc);
  for (const auto& p : parameters) REQUIRE(calc.hasPDFDerivative(p));
  const auto rows = calc.getPDFDerivatives(parameters);
  REQUIRE(rows.size() == parameters.size());
  for (size_t i = 0; i < rows.size(); ++i) {
    const auto& p = parameters[i];
    INFO("parameter " << p.name << ", site " << p.site);
    const bool width = p.site == -1 && calc.hasDoubleAttr(p.name);
    const bool angle = !width && p.site == -1 && p.name.size() > 1;
    double h = p.name[0] == 'u' ? 2e-7 : 3e-6;
    if (angle) h = 4e-5;
    if (width) h = 5e-5 * std::min(1.0, std::abs(calc.getDoubleAttr(p.name)));
    const auto fd = centralDifference<Calculator>(
      s, setup, h,
      [&](auto& other, auto& source, double step) {
        if (width)
          other.setDoubleAttr(p.name, calc.getDoubleAttr(p.name) + step);
        else
          shiftParameter(source, p, step);
      },
      after);
    REQUIRE(fd.size() == calc.getRgrid().size());
    if (angle && zeroAngles) {
      // The reference vanishes by symmetry. Bound the absolute errors.
      const QuantityType zero(fd.size(), 0.0);
      CHECK(maxRelativeError(rows[i], zero, 1.0) <= 1e-12);
      CHECK(maxRelativeError(rows[i], fd, 1.0) <= 1e-8);
    } else if (p.name[0] == 'u' && p.name != "uiso" && p.name != "u11" &&
               !s->siteAnisotropy(p.site)) {
      CHECK(fd == QuantityType(fd.size(), 0.0));
      CHECK(rows[i] == fd);
    } else {
      REQUIRE(std::ranges::any_of(rows[i], [](double x) { return x != 0.0; }));
      checkFD(p.name, rows[i], fd);
    }
  }
}

inline void addScaled(QuantityType& sum, const QuantityType& row,
                      double scale) {
  REQUIRE(sum.size() == row.size());
  for (size_t i = 0; i < row.size(); ++i) sum[i] += scale * row[i];
}

inline void checkUnavailable(auto& calc, const PDFParameter& p,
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

// Scaling every occupancy scales the whole PDF, including a masked baseline.
inline Rows checkOccupancyIdentity(auto& calc) {
  const auto& s = *calc.getStructure();
  Parameters params;
  for (int i = 0; i < s.countSites(); ++i) params.push_back({"occupancy", i});
  for (const auto& p : params) REQUIRE(calc.hasPDFDerivative(p));
  auto rows = calc.getPDFDerivatives(params);
  REQUIRE(rows.size() == params.size());
  const auto pdf = calc.getPDF();
  QuantityType sum(pdf.size(), 0.0);
  for (int i = 0; i < s.countSites(); ++i)
    addScaled(sum, rows[i], s.siteOccupancy(i));
  CHECK(maxRelativeError(sum, pdf) <= KERNEL_TOLERANCE);
  return rows;
}

template <class Calculator>
void checkOccupancyFD(const StructureAdapterPtr& s,
                      const std::function<void(Calculator&)>& setup) {
  Calculator calc;
  setup(calc);
  calc.eval(s);
  const auto rows = checkOccupancyIdentity(calc);
  for (int i = 0; i < s->countSites(); ++i) {
    const auto fd = centralDifference<Calculator>(
      s, setup, 5e-6,
      [i](auto&, auto& source, double h) { source[i].occupancy += h; });
    INFO("site " << i << ", occupancy " << s->siteOccupancy(i));
    INFO("Max absolute error " << maxRelativeError(rows[i], fd, 1.0));
    checkFD("occupancy", rows[i], fd);
  }
}

template <class Calculator>
void checkOccupancyDerivatives() {
  // Two Ti sites (one on a special position), Ca and O.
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
  const std::function<void(Calculator&)> models[] = {
    setupJeong, setupDebyeWaller, setupConstant};
  for (const auto& [name, form] : forms) {
    INFO(name);
    for (const auto& model : models) {
      checkOccupancyFD<Calculator>(form, model);
      for (bool mask : {true, false}) {
        INFO("default mask " << mask);
        checkOccupancyFD<Calculator>(form, [&](Calculator& c) {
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
  // Empty sites at either end, including their own symmetry images.
  crystal->at(0).occupancy = crystal->at(3).occupancy = 0.0;
  checkOccupancyFD<Calculator>(crystal, setupJeong);
  // Zero width skips real-space peaks but leaves the baseline and Debye sum.
  for (auto& atom : *s) atom.uij_cartn = R3::zeromatrix();
  checkOccupancyFD<Calculator>(s, setupDebyeWaller);
}

template <class Calculator>
void checkOccupancyAvailability() {
  Calculator calc;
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
    CHECK(calc.getPDFDerivatives({p}).at(0) ==
          QuantityType(calc.getRgrid().size(), 0.0));
  }
}

template <class Calculator>
void checkDisplacementLimits(const auto& positionSetup) {
  const auto s = asCluster(*mixedSites());
  for (auto& atom : *s) {
    atom.uij_cartn = R3::zeromatrix();
    atom.anisotropy = false;
  }
  const std::string reason = "site displacement is not positive";
  const std::function<void(Calculator&)> models[] = {setupJeong,
                                                     setupDebyeWaller};
  for (const auto& setup : models) {
    Calculator calc;
    setup(calc);
    calc.eval(s);
    for (const auto& name : DISPLACEMENTS)
      checkUnavailable(calc, {name, 0}, reason);
    for (const auto& name : POSITIONS) CHECK(calc.hasPDFDerivative({name, 0}));
  }
  checkCalculatorDerivatives<Calculator>(s, siteParameters(POSITIONS, 0, 5),
                                         positionSetup);
  Calculator calc;
  setupConstant(calc);
  calc.eval(s);
  const auto params = siteParameters(DISPLACEMENTS, 0, 5);
  for (const auto& p : params) REQUIRE(calc.hasPDFDerivative(p));
  const auto rows = calc.getPDFDerivatives(params);
  REQUIRE(rows.size() == params.size());
  for (const auto& row : rows)
    CHECK(row == QuantityType(calc.getRgrid().size(), 0.0));

  // Exercise siteMSD directly through the batch sum. Per-bond updates
  // require all three diagonal entries of an isotropic tensor to agree.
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

inline void checkTranslation(auto& calc, const StructureAdapterPtr& s) {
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
}

template <class Calculator>
void checkCubicScaling() {
  const auto s = loadPeriodic("Ni.stru");
  Calculator calc;
  setupJeong(calc);
  calc.eval(s);
  const auto rows = calc.getPDFDerivatives({{"a"}, {"b"}, {"c"}});
  const auto cell = cellOf(*s);
  QuantityType sum(calc.getRgrid().size(), 0.0);
  for (int i = 0; i < 3; ++i) addScaled(sum, rows[i], cell[i]);
  const auto fd = centralDifference<Calculator>(
    s, setupJeong, 1e-6, [&](auto&, auto& source, double h) {
      Cell scaled = cell;
      for (int i = 0; i < 3; ++i) scaled[i] *= 1 + h;
      changeCell(dynamic_cast<PeriodicStructureAdapter&>(source), scaled);
    });
  checkFD("cubic_scale", sum, fd);
}

inline void checkRows(const Rows& rows, const Rows& expected) {
  REQUIRE(rows.size() == expected.size());
  for (size_t i = 0; i < rows.size(); ++i) {
    INFO("column " << i);
    CHECK(maxRelativeError(rows[i], expected[i]) <= KERNEL_TOLERANCE);
  }
}

// Compare a fast update with a full calculation on this kernel and on scalar.
// Differentiation must leave the value and the next fast update intact.
template <class Calculator = PDFCalculator>
inline void checkUpdate(const PeriodicStructureAdapterPtr& s, int site,
                        const Parameters& params, const auto& setup) {
  KernelGuard guard;
  auto moved = std::static_pointer_cast<PeriodicStructureAdapter>(s->clone());
  moved->at(site).xyz_cartn[2] += 0.023;
  auto full = [&] {
    Calculator fresh;
    setup(fresh);
    fresh.eval(moved);
    return fresh.getPDFDerivatives(params);
  };
  setCalculationKernel("scalar");
  const auto reference = full();
  REQUIRE(reference.size() == params.size());
  testAllKernels([&] {
    Calculator calc;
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

// A perturbed 2x1x1 cell. Avoid nearly vanishing position columns, for
// which the relative error of two summation orders is ill-conditioned.
inline PeriodicStructureAdapterPtr largeCell() {
  auto s = loadPeriodic("CaTiO3.stru", true);
  const auto cell = cellOf(*s);
  const int n = s->countSites();
  s->setLatPar(2 * cell[0], cell[1], cell[2], 90, 90, 90);
  for (int i = 0; i < n; ++i) {
    Atom a = s->at(i);
    a.xyz_cartn[0] += cell[0];
    s->append(a);
  }
  for (int i = 0; i < s->countSites(); ++i)
    for (int j = 0; j < 3; ++j)
      s->at(i).xyz_cartn[j] += 0.15 * std::sin(3 * i + j);
  return s;
}

inline bool sameBits(const QuantityType& a, const QuantityType& b) {
  return std::ranges::equal(std::as_bytes(std::span(a)),
                            std::as_bytes(std::span(b)));
}

template <class Calculator>
void checkOccupancyUpdate() {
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
  Calculator calc, fresh;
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
  // Single-site requests use one worker even for this long pair list.
  for (size_t i = 0; i < params.size(); ++i) {
    INFO(params[i].name);
    CHECK(sameBits(rows[i], calc.getPDFDerivatives({params[i]}).at(0)));
  }
  CHECK(sameBits(calc.value(), value));
  CHECK(sameBits(calc.getPDF(), pdf));
  CHECK(calc.getEvaluatorType() == OPTIMIZED);
  CHECK(calc.getEvaluatorTypeUsed() == OPTIMIZED);
  calc.eval(s);
  CHECK(calc.getEvaluatorTypeUsed() == OPTIMIZED);
}

template <class Calculator>
inline void checkParallelColumns(const auto& setup) {
  KernelGuard guard;
  const auto s = largeCell();
  Parameters params;
  for (int i = 0; i < s->countSites(); ++i) {
    for (const char* name : {"x", "y", "z", "uiso"})
      params.push_back({name, i});
  }
  setCalculationKernel("scalar");
  Calculator calc;
  setup(calc);
  calc.eval(s);
  const auto reference = calc.getPDFDerivatives(params);
  REQUIRE(reference.size() == params.size());
  testAllKernels([&] {
    const auto rows = calc.getPDFDerivatives(params);
    const auto again = calc.getPDFDerivatives(params);
    checkRows(rows, reference);
    REQUIRE(again.size() == params.size());
    for (size_t i = 0; i < params.size(); ++i)
      CHECK(sameBits(rows[i], again[i]));
    // A lone site is handled by a single worker, even for a long list.
    for (int site : {0, 17, s->countSites() - 1}) {
      const size_t first = 4 * site;
      const auto one =
        calc.getPDFDerivatives({params[first], params[first + 1],
                                params[first + 2], params[first + 3]});
      REQUIRE(one.size() == 4);
      for (size_t k = 0; k < one.size(); ++k)
        CHECK(sameBits(one[k], rows[first + k]));
    }
  });
}

struct CallerEnvelope : ScaleEnvelope {
  const std::thread::id owner = std::this_thread::get_id();
  mutable size_t calls = 0;
  double operator()(const double& r) const override {
    if (owner != std::this_thread::get_id())
      throw std::logic_error("envelope on worker");
    ++calls;
    return ScaleEnvelope::operator()(r);
  }
};

inline const Parameters ENVELOPES = {{"scale"}, {"qdamp"}, {"spdiameter"}};

inline void setupEnvelopes(auto& calc) {
  setupJeong(calc);
  calc.setRmin(2.45);
  calc.setQmin(1.2);
  calc.setQmax(23);
  calc.addEnvelopeByType("sphericalshape");
  calc.setDoubleAttr("scale", 1.7);
  calc.setDoubleAttr("qdamp", 0.07);
  // Between grid points so neither perturbation crosses the cutoff.
  calc.setDoubleAttr("spdiameter", 6.375);
}

// Perturb only the final factors of the same value, without calling eval().
inline void checkEnvelopeFD(auto& calc) {
  for (const auto& p : ENVELOPES) REQUIRE(calc.hasPDFDerivative(p));
  const auto rows = calc.getPDFDerivatives(ENVELOPES);
  REQUIRE(rows.size() == ENVELOPES.size());
  for (size_t i = 0; i < rows.size(); ++i) {
    const auto& name = ENVELOPES[i].name;
    const double x = calc.getDoubleAttr(name);
    const double h = 1e-5 * x;
    calc.setDoubleAttr(name, x + h);
    auto fd = calc.getPDF();
    calc.setDoubleAttr(name, x - h);
    const auto minus = calc.getPDF();
    calc.setDoubleAttr(name, x);
    REQUIRE(fd.size() == minus.size());
    for (size_t j = 0; j < fd.size(); ++j) fd[j] = (fd[j] - minus[j]) / (2 * h);
    INFO("Max absolute error " << maxRelativeError(rows[i], fd, 1.0));
    checkFD(name, rows[i], fd);
  }
}

template <class Calculator>
void checkEnvelopeDerivatives() {
  Calculator calc;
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
  CHECK(sameBits(rows.at(0), calc.getPDF()));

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

template <class Calculator>
void checkMixedEnvelopes() {
  struct Extra : CallerEnvelope {
    const std::string& type() const override {
      static const std::string name = "test";
      return name;
    }
  };
  Calculator calc;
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
    CHECK(sameBits(rows[i], calc.getPDFDerivatives({params[i]}).at(0)));
    auto expected = plain.at(i);
    for (double& v : expected) v *= extra->getScale();
    CHECK(maxRelativeError(rows[i], expected) <= 1e-15);
  }
  CHECK(sameBits(calc.value(), value));
  CHECK(sameBits(calc.getPDF(), pdf));
  CHECK(calc.getEvaluatorTypeUsed() == evaluator);
}

template <class Calculator>
void checkEnvelopeAvailability() {
  Calculator calc;
  calc.addEnvelopeByType("sphericalshape");
  for (const auto& p : ENVELOPES) CHECK(calc.hasPDFDerivative(p));
  const QuantityType zero(calc.getPDF().size(), 0.0);
  CHECK(calc.getPDFDerivatives(ENVELOPES) == Rows(ENVELOPES.size(), zero));
  CHECK(calc.getEvaluatorTypeUsed() == NONE);

  const auto s = mixedSites();
  auto check = [](Calculator& c, const std::string& reason) {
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

  PairByPair<Calculator> derived;
  setupEnvelopes(derived);
  derived.eval(s);
  if constexpr (requires { derived.getExtendedRgrid(); }) {
    check(derived, "derived PDFCalculator");
    struct CustomProfile : GaussianProfile {};
    Calculator profile;
    setupEnvelopes(profile);
    profile.setPeakProfile(std::make_shared<CustomProfile>());
    profile.eval(s);
    check(profile, "unsupported peak profile");
  } else {
    check(derived, "derived DebyePDFCalculator");
  }
  struct CustomWidth : JeongPeakWidth {};
  Calculator width;
  setupEnvelopes(width);
  width.setPeakWidthModel(std::make_shared<CustomWidth>());
  width.eval(s);
  check(width, "unsupported peak width model");

  struct CustomAdapter : AtomicStructureAdapter {};
  auto cluster = std::make_shared<CustomAdapter>();
  cluster->assign(s->begin(), s->end());
  Calculator adapter;
  setupEnvelopes(adapter);
  adapter.eval(cluster);
  check(adapter, "unsupported structure adapter");

  // A missing envelope takes precedence over the later partition error.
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

}  // namespace derivtests

#endif
