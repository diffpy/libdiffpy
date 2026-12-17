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

#include <diffpy/srreal/DebyePDFCalculator.hpp>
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
  // rmax lies between neighbor shells and the peak tails are negligible,
  // so that finite differences are smooth.
  calc.setRmax(8.731);
  calc.setDoubleAttr("peakprecision", 1e-16);
}

inline void setupRange(DebyePDFCalculator& calc) {
  // A fixed r-range extension and no precision cutoff, so that both
  // finite-difference evaluations use the same Q grid and the same pairs.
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
  // One isotropic and one anisotropic site, both off their special positions.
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

// Change the underlying sites without losing the symmetry operations.
inline AtomicStructureAdapter& sourceSites(StructureAdapter& s) {
  if (auto* nm = dynamic_cast<NoMetaStructureAdapter*>(&s))
    return sourceSites(*nm->getSourceStructure());
  if (auto* ns = dynamic_cast<NoSymmetryStructureAdapter*>(&s))
    return sourceSites(*ns->getSourceStructure());
  return dynamic_cast<AtomicStructureAdapter&>(s);
}

// Separate calculators keep the two evaluations from sharing a model.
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
  // Keep fractional positions and Cartesian displacement tensors fixed.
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
      // Symmetry makes these derivatives zero, so use absolute errors.
      const QuantityType zero(fd.size(), 0.0);
      CHECK(maxRelativeError(rows[i], zero, 1.0) <= 1e-12);
      CHECK(maxRelativeError(rows[i], fd, 1.0) <= 1e-8);
    } else if (p.name[0] == 'u' && p.name != "uiso" && p.name != "u11" &&
               !s->siteAnisotropy(p.site)) {
      const QuantityType zero(fd.size(), 0.0);
      CHECK(fd == zero);
      CHECK(rows[i] == zero);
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

// Scaling all occupancies scales the PDF by the same factor, even with a mask.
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

inline void checkRows(const Rows& rows, const Rows& expected,
                      double tolerance = KERNEL_TOLERANCE) {
  REQUIRE(rows.size() == expected.size());
  for (size_t i = 0; i < rows.size(); ++i) {
    INFO("column " << i);
    CHECK(maxRelativeError(rows[i], expected[i]) <= tolerance);
  }
}

// A different partition or order of coincident peaks can change rounding.
// maxRelativeError returns infinity for a zero reference.
inline void checkColumn(const QuantityType& row, const QuantityType& single) {
  CHECK((row == single || maxRelativeError(row, single) < 1e-9));
}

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
    for (size_t i = 0; i < params.size(); ++i)
      checkColumn(rows[i], calc.getPDFDerivatives({params[i]}).at(0));
    CHECK(calc.value() == value);
    CHECK(calc.getPDF() == pdf);
    CHECK(calc.getEvaluatorType() == OPTIMIZED);
    CHECK(calc.getEvaluatorTypeUsed() == OPTIMIZED);
    calc.eval(s);
    CHECK(calc.getEvaluatorTypeUsed() == OPTIMIZED);
  });
}

// A 2x1x1 supercell with every atom displaced, so that no position
// derivative is close to zero.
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
  // Between grid points, so that the finite difference does not cross
  // r = spdiameter.
  calc.setDoubleAttr("spdiameter", 6.375);
}

// Finite differences in the attribute. Envelopes need no new eval().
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

using Variables = std::vector<PDFVariable>;

inline Rows checkVariableSums(auto& calc, const Variables& variables) {
  Parameters params;
  for (const auto& v : variables)
    for (const auto& [p, rate] : v) params.push_back(p);
  const auto plain = calc.getPDFDerivatives(params);
  const auto rows = calc.getPDFDerivatives(variables);
  REQUIRE(rows.size() == variables.size());
  const auto n = calc.getPDF().size();
  size_t k = 0;
  for (size_t i = 0; i < rows.size(); ++i) {
    INFO("variable " << i);
    const auto& v = variables[i];
    if (v.size() == 1 && v.front().second == 1.0) {
      checkColumn(rows[i], plain.at(k++));
      continue;
    }
    QuantityType sum(n, 0.0);
    for (const auto& [p, rate] : v) addScaled(sum, plain.at(k++), rate);
    if (v.empty()) {
      CHECK(rows[i] == sum);
    } else {
      const double error = maxRelativeError(rows[i], sum);
      INFO("Weighted sum " << error);
      CHECK(error <= KERNEL_TOLERANCE);
    }
  }
  return rows;
}

}  // namespace derivtests

#endif
