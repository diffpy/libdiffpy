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

#include <algorithm>
#include <limits>
#include <span>
#include <stdexcept>
#include <string_view>
#include <type_traits>
#include <typeinfo>
#include <utility>

#include <diffpy/srreal/DebyePDFCalculator.hpp>
#include <diffpy/srreal/LinearBaseline.hpp>
#include <diffpy/srreal/PDFCalculator.hpp>
#include <diffpy/srreal/kernels/PairDerivatives.hpp>
#include <diffpy/srreal/kernels/PairTable.hpp>

namespace diffpy {
namespace srreal {

using namespace std;

namespace {

constexpr string_view positions[] = {"x", "y", "z"};
constexpr string_view tensors[] = {"u11", "u22", "u33", "u12", "u13", "u23"};
constexpr string_view lattice[] = {"a", "b", "c", "alpha", "beta", "gamma"};
using G = kernels::WidthGradient;
using Width = pair<string_view, double G::*>;
constexpr Width widths[] = {{"delta1", &G::ddelta1},
                            {"delta2", &G::ddelta2},
                            {"qbroad", &G::dqbroad},
                            {"qbroad_seperable", &G::dqbroadsep},
                            {"width", &G::dwidth}};

// siteMSD reads only xx for isotropic sites and the upper triangle for
// anisotropic ones. Test the leading principal minors of that tensor.
bool positiveDisplacement(const StructureAdapter& s, int site) {
  const auto& u = s.siteCartesianUij(site);
  if (!s.siteAnisotropy(site)) return u(0, 0) > 0.0;
  const R3::Matrix tensor(u(0, 0), u(0, 1), u(0, 2), u(0, 1), u(1, 1), u(1, 2),
                          u(0, 2), u(1, 2), u(2, 2));
  return u(0, 0) > 0.0 && u(0, 0) * u(1, 1) > u(0, 1) * u(0, 1) &&
         R3::determinant(tensor) > 0.0;
}

}  // namespace

/// A request uses the calculator's cached factors and pair table, leaving
/// the value, pair statistics and CPU or device workspace alone.
template <class Calculator>
struct PDFDerivatives {
  static constexpr bool debye = is_same_v<Calculator, DebyePDFCalculator>;
  using Column = kernels::PDFDerivativeColumn;
  const Calculator& calc;
  conditional_t<debye, kernels::DebyePairSumArgs, kernels::PDFPairSumArgs>
    args{};

  void configure(span<const PDFParameter>, span<Column>);
  vector<QuantityType> get(const vector<PDFParameter>&);

  bool has(const PDFParameter& p) noexcept try {
    Column column{};
    configure({&p, 1}, {&column, 1});
    return true;
  } catch (...) {
    return false;
  }
};

template <class Calculator>
void PDFDerivatives<Calculator>::configure(span<const PDFParameter> parameters,
                                           span<Column> columns) {
  size_t i = 0;
  auto fail = [&](const char* reason) {
    throw invalid_argument("PDF derivative '" + parameters[i].name +
                           "': " + reason);
  };
  if (typeid(calc) != typeid(Calculator))
    fail(debye ? "derived DebyePDFCalculator" : "derived PDFCalculator");
  if (calc.mevaluator->isParallel()) fail("partitioned parallel evaluation");
  const auto& structure = calc.getStructure();
  if (!structure) fail("call eval() first");
  const char* reason;
  if constexpr (debye)
    reason = calc.configureDebyePairSum(args);
  else
    reason = calc.configurePDFPairSum(args);
  if (reason) fail(reason);
  const auto& state = calc.mallpairs.pairsum;
  if (!calc.mevaluator->isValueCurrent(calc.ticker()) || !state ||
      !state->evaluated)
    fail("call eval() with the current configuration first");
  if (!kernels::PairTable::matches(*state->evaluated, *structure))
    fail("call eval() after modifying the structure");

  const bool symmetry = kernels::PairTable::usesSymmetry(*structure);
  const Lattice* cell = nullptr;
  double slope = 0;
  const int sites = calc.countSites();
  for (; i < parameters.size(); ++i) {
    const auto& [name, site] = parameters[i];
    auto& c = columns[i];
    if (auto it = ranges::find(lattice, name); it != end(lattice)) {
      if (site != -1) fail("lattice parameters take no site index");
      if (!cell) {
        cell = kernels::PairTable::sourceLattice(*structure);
        if (!cell) fail("structure has no lattice");
        if (symmetry) {
          for (int j = 0; j < sites; ++j)
            if (structure->siteAnisotropy(j))
              fail(
                "lattice derivatives with symmetry expansion require "
                "isotropic sites");
        }
        if constexpr (!debye) {
          const auto& baseline = *calc.getBaseline();
          if (baseline.type() == "linear") {
            if (typeid(baseline) != typeid(LinearBaseline))
              fail("unsupported custom linear baseline");
            slope = static_cast<const LinearBaseline&>(baseline).getSlope();
          }
        }
      }
      c.kind = Column::Lattice;
      c.component = int(it - lattice);
      c.lattice = kernels::latticeTangent(
        *cell, static_cast<kernels::LatticeParameter>(c.component));
      if constexpr (!debye) {
        // The partial number density varies inversely with cell volume.
        const auto& M = c.lattice;
        c.slope = -slope * (M(0, 0) + M(1, 1) + M(2, 2));
      }
    } else if (auto w = ranges::find(widths, name, &Width::first);
               w != end(widths)) {
      if (site != -1) fail("width parameters take no site index");
      c.kind = Column::Width;
      c.width = w->second;
      using Model = kernels::PairWidthArgs;
      if (args.w.kind !=
          (c.width == &G::dwidth ? Model::Constant : Model::Jeong))
        fail("not an attribute of the current peak width model");
    } else {
      if (name == "uiso")
        c.kind = Column::Uiso;
      else if (auto axis = ranges::find(positions, name);
               axis != end(positions)) {
        c.kind = Column::Position;
        c.component = int(axis - positions);
      } else if (auto u = ranges::find(tensors, name); u != end(tensors)) {
        c.kind = Column::Uij;
        c.component = int(u - tensors);
      } else
        fail("unknown PDF parameter");
      if (site < 0 || site >= sites) fail("site index out of range");
      if (symmetry && c.kind != Column::Uiso)
        fail("site components require positions without symmetry expansion");
      if (debye && c.kind != Column::Position &&
          args.w.kind != kernels::PairWidthArgs::Constant &&
          !positiveDisplacement(*structure, site))
        fail("site displacement is not positive");
      c.site = site;
    }
  }
}

template <class Calculator>
vector<QuantityType> PDFDerivatives<Calculator>::get(
  const vector<PDFParameter>& parameters) {
  if (parameters.empty()) return {};
  if (parameters.size() > size_t(numeric_limits<int>::max()))
    throw length_error("Too many PDF derivatives.");
  vector<Column> columns(parameters.size());
  configure(parameters, columns);
  vector<QuantityType> rv(columns.size());
  const auto npts = calc.value().size();
  if (!npts) return rv;
  for (size_t i = 0; i < columns.size(); ++i) {
    rv[i].resize(npts);
    columns[i].row = rv[i].data();
  }

  // Use the current geometry even after a fast update.
  auto& state = *calc.mallpairs.pairsum;
  args.mask = calc.hasMask() ? &calc : nullptr;
  QuantityType grid;
  if constexpr (debye) {
    args.g = state.table.geometryArgs(*calc.getStructure(), calc.mevaluatedrmin,
                                      calc.mevaluatedrmax);
    kernels::debyeDerivativeSum(args, columns, state.derivatives);
    grid = calc.getRgrid();
  } else {
    args.g = state.table.geometryArgs(*calc.getStructure(), calc.rcalclo(),
                                      calc.rcalchi());
    kernels::pdfDerivativeSum(args, columns, state.derivatives);
    grid = calc.getExtendedRgrid();
  }

  // Evaluate user envelopes once, on the calling thread.
  const auto factors =
    calc.applyEnvelopes(grid, QuantityType(grid.size(), 1.0));
  const int workers =
    min(int(columns.size()), kernels::workerCount(kernels::pairCount(args.g)));
  kernels::runWorkers(workers, [&](int worker) {
    for (size_t i = worker; i < columns.size(); i += workers) {
      QuantityType pdf;
      if constexpr (debye) {
        calc.scaleF(rv[i]);
        pdf = calc.getPDFAtQmin(calc.getQmin(), std::move(rv[i]), grid);
      } else {
        pdf = calc.extendedRDFperR(rv[i], grid);
        if (columns[i].slope != 0.0)
          for (size_t j = 0; j < pdf.size(); ++j)
            pdf[j] += columns[i].slope * grid[j];
        pdf = calc.filterQRange(std::move(pdf));
      }
      for (size_t j = 0; j < pdf.size(); ++j) pdf[j] *= factors[j];
      if constexpr (!debye) calc.cutRipplePoints(pdf);
      rv[i] = std::move(pdf);
    }
  });
  return rv;
}

bool PDFCalculator::hasPDFDerivative(const PDFParameter& p) const noexcept {
  return PDFDerivatives{*this}.has(p);
}

vector<QuantityType> PDFCalculator::getPDFDerivatives(
  const vector<PDFParameter>& parameters) {
  return PDFDerivatives{*this}.get(parameters);
}

bool DebyePDFCalculator::hasPDFDerivative(
  const PDFParameter& p) const noexcept {
  return PDFDerivatives{*this}.has(p);
}

vector<QuantityType> DebyePDFCalculator::getPDFDerivatives(
  const vector<PDFParameter>& parameters) {
  return PDFDerivatives{*this}.get(parameters);
}

}  // namespace srreal
}  // namespace diffpy
