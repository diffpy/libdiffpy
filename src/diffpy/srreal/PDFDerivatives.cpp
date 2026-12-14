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
#include <numbers>
#include <set>
#include <span>
#include <stdexcept>
#include <string_view>
#include <type_traits>
#include <typeinfo>
#include <utility>

#include <diffpy/mathutils.hpp>
#include <diffpy/srreal/DebyePDFCalculator.hpp>
#include <diffpy/srreal/LinearBaseline.hpp>
#include <diffpy/srreal/PDFCalculator.hpp>
#include <diffpy/srreal/QResolutionEnvelope.hpp>
#include <diffpy/srreal/ScaleEnvelope.hpp>
#include <diffpy/srreal/SphericalShapeEnvelope.hpp>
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

using EnvelopeDerivative = double (*)(const PDFEnvelope&, double r,
                                      double value);
struct EnvelopeParameter {
  string_view name;
  const char* type;
  const type_info& builtin;
  EnvelopeDerivative derivative;
};

constexpr EnvelopeParameter envelopes[] = {
  {"scale", "scale", typeid(ScaleEnvelope),
   [](const PDFEnvelope&, double, double) { return 1.0; }},
  {"qdamp", "qresolution", typeid(QResolutionEnvelope),
   [](const PDFEnvelope& env, double r, double value) {
     const double q = static_cast<const QResolutionEnvelope&>(env).getQdamp();
     return q > 0 ? -q * r * r * value : 0.0;
   }},
  {"spdiameter", "sphericalshape", typeid(SphericalShapeEnvelope),
   [](const PDFEnvelope& env, double r, double) {
     const double d =
       static_cast<const SphericalShapeEnvelope&>(env).getSPDiameter();
     if (d <= 0 || r >= d) return 0.0;
     const double t = r / d;
     return 1.5 * t * (1 - t * t) / d;
   }}};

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

/// Pair derivatives use the calculator's cached factors and pair table.
/// Envelope derivatives use only the inputs to getPDF().
template <class Calculator>
struct PDFDerivatives {
  static constexpr bool debye = is_same_v<Calculator, DebyePDFCalculator>;
  using Column = kernels::PDFDerivativeColumn;
  const Calculator& calc;
  conditional_t<debye, kernels::DebyePairSumArgs, kernels::PDFPairSumArgs>
    args{};

  struct EnvelopeColumn {
    size_t row;
    const PDFEnvelope* envelope;
    EnvelopeDerivative derivative;
  };
  set<string> envelopeTypes{};
  vector<EnvelopeColumn> envelopeColumns{};
  vector<Column> pairColumns{};
  bool needOccupancySlopes = false;
  // Map the compact pair sum back to the requested row order.
  vector<size_t> pairRows{};

  void configure(span<const PDFParameter>);
  void sumPairs(vector<QuantityType>&);
  void addOccupancyNormalization(const Column&, QuantityType&) const;
  QuantityType envelopeFactors(const QuantityType&,
                               vector<QuantityType>&) const;
  vector<QuantityType> get(const vector<PDFParameter>&);

  bool has(const PDFParameter& p) noexcept try {
    configure({&p, 1});
    return true;
  } catch (...) {
    return false;
  }
};

template <class Calculator>
void PDFDerivatives<Calculator>::configure(
  span<const PDFParameter> parameters) {
  size_t i = 0;
  auto fail = [&](const char* reason) {
    throw invalid_argument("PDF derivative '" + parameters[i].name +
                           "': " + reason);
  };
  auto linearBaseline = [&]() -> const LinearBaseline* {
    if constexpr (!debye) {
      const auto& baseline = *calc.getBaseline();
      if (baseline.type() == "linear") {
        if (typeid(baseline) != typeid(LinearBaseline))
          fail("unsupported custom linear baseline");
        return static_cast<const LinearBaseline*>(&baseline);
      }
    }
    return nullptr;
  };
  const StructureAdapter* structure = nullptr;
  bool symmetry = false;
  int sites = 0;
  const Lattice* cell = nullptr;
  double slope = 0;
  for (; i < parameters.size(); ++i) {
    const auto& [name, site] = parameters[i];
    if (auto e = ranges::find(envelopes, name, &EnvelopeParameter::name);
        e != end(envelopes)) {
      if (site != -1) fail("envelope parameters take no site index");
      if (envelopeColumns.empty()) envelopeTypes = calc.usedEnvelopeTypes();
      if (!envelopeTypes.contains(e->type)) fail("no such envelope in use");
      const auto& env = *calc.getEnvelopeByType(e->type);
      if (typeid(env) != e->builtin) fail("unsupported custom envelope");
      envelopeColumns.push_back({i, &env, e->derivative});
      continue;
    }

    // Report pair prerequisites at the first parameter that needs them.
    if (!structure) {
      if (typeid(calc) != typeid(Calculator))
        fail(debye ? "derived DebyePDFCalculator" : "derived PDFCalculator");
      if (calc.mevaluator->isParallel())
        fail("partitioned parallel evaluation");
      structure = calc.getStructure().get();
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
      symmetry = kernels::PairTable::usesSymmetry(*structure);
      sites = calc.countSites();
      pairColumns.reserve(parameters.size());
      pairRows.reserve(parameters.size());
    }
    pairRows.push_back(i);
    auto& c = pairColumns.emplace_back();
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
        if (const auto* baseline = linearBaseline())
          slope = baseline->getSlope();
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
      if (name == "occupancy")
        c.kind = Column::Occupancy;
      else if (name == "uiso")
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
      c.site = site;
      if (c.kind == Column::Occupancy) {
        const double total = calc.mstructure_cache.totaloccupancy;
        if (!(debye ? mathutils::eps_gt(total, 0.0) : total > 0.0))
          fail("total occupancy is not positive");
        if constexpr (!debye) {
          if (calc.sfAverage() == 0.0)
            fail("average scattering factor is zero");
          needOccupancySlopes = linearBaseline() != nullptr;
        }
        continue;
      }
      if (symmetry && c.kind != Column::Uiso)
        fail("site components require positions without symmetry expansion");
      if (c.kind != Column::Position &&
          args.w.kind != kernels::PairWidthArgs::Constant &&
          !positiveDisplacement(*structure, site))
        fail("site displacement is not positive");
    }
  }
}

template <class Calculator>
void PDFDerivatives<Calculator>::sumPairs(vector<QuantityType>& rv) {
  const auto npts = calc.value().size();
  const auto& structure = *calc.getStructure();
  QuantityType slopes;
  if constexpr (!debye) {
    if (needOccupancySlopes) {
      slopes.resize(calc.countSites());
      calc.activeOccupancy(slopes);
      const double scale =
        -4 * numbers::pi *
        (structure.numberDensity() / calc.mstructure_cache.totaloccupancy);
      for (double& slope : slopes) slope *= scale;
    }
  }
  for (size_t i = 0; i < pairColumns.size(); ++i) {
    auto& row = rv[pairRows[i]];
    row.resize(npts);
    auto& c = pairColumns[i];
    c.row = row.data();
    if constexpr (!debye) {
      if (c.kind == Column::Occupancy) {
        c.sf = calc.getScatteringFactorTable()->lookup(
          structure.siteAtomType(c.site));
        if (needOccupancySlopes) c.slope = slopes[c.site];
      }
    }
  }

  // Use the current geometry even after a fast update.
  auto& state = *calc.mallpairs.pairsum;
  args.mask = calc.hasMask() ? &calc : nullptr;
  if constexpr (debye) {
    args.g = state.table.geometryArgs(structure, calc.mevaluatedrmin,
                                      calc.mevaluatedrmax);
    kernels::debyeDerivativeSum(args, pairColumns, state.derivatives);
  } else {
    args.g =
      state.table.geometryArgs(structure, calc.rcalclo(), calc.rcalchi());
    kernels::pdfDerivativeSum(args, pairColumns, state.derivatives);
  }
}

// Add V d(log N) to dV before the usual normalization N = 1 / (T <f>^2).
template <class Calculator>
void PDFDerivatives<Calculator>::addOccupancyNormalization(
  const Column& c, QuantityType& row) const {
  const auto& value = calc.value();
  const double total = calc.mstructure_cache.totaloccupancy;
  const double ratio = args.g.multiplicity[c.site] / total;
  if constexpr (debye) {
    const auto curve = args.curve[args.typeofsite[c.site]];
    const auto* sf = args.sf + size_t(curve) * args.nq;
    for (int k = args.kqlo; k < args.kqhi; ++k) {
      const double avg = calc.mstructure_cache.sfaverageatkq[k];
      if (avg * total == 0.0)
        row[k] = 0.0;
      else
        row[k] += value[k] * ratio * (1 - 2 * sf[k] / avg);
    }
  } else {
    const double scale = ratio * (1 - 2 * c.sf / calc.sfAverage());
    for (size_t k = 0; k < row.size(); ++k) row[k] += value[k] * scale;
  }
}

template <class Calculator>
QuantityType PDFDerivatives<Calculator>::envelopeFactors(
  const QuantityType& grid, vector<QuantityType>& rv) const {
  QuantityType factors(grid.size(), 1.0);
  if (envelopeColumns.empty()) return calc.applyEnvelopes(grid, factors);

  QuantityType pdf;
  if constexpr (debye)
    pdf = calc.getPDFAtQmin(calc.getQmin(), calc.getF(), grid);
  else
    pdf = calc.pdfBeforeEnvelopes(grid);
  for (const auto& c : envelopeColumns) rv[c.row] = pdf;

  // Keep applyEnvelopes' multiplication order. Each envelope row substitutes
  // its derivative for one factor, even when that factor is zero.
  for (const auto& type : envelopeTypes) {
    const auto& env = *calc.getEnvelopeByType(type);
    for (size_t j = 0; j < grid.size(); ++j) {
      const double value = env(grid[j]);
      factors[j] *= value;
      for (const auto& c : envelopeColumns)
        rv[c.row][j] *=
          c.envelope == &env ? c.derivative(env, grid[j], value) : value;
    }
  }
  if constexpr (!debye)
    for (const auto& c : envelopeColumns) calc.cutRipplePoints(rv[c.row]);
  return factors;
}

template <class Calculator>
vector<QuantityType> PDFDerivatives<Calculator>::get(
  const vector<PDFParameter>& parameters) {
  if (parameters.empty()) return {};
  if (parameters.size() > size_t(numeric_limits<int>::max()))
    throw length_error("Too many PDF derivatives.");
  configure(parameters);
  vector<QuantityType> rv(parameters.size());
  const bool pairs = !pairColumns.empty() && !calc.value().empty();
  if (pairs)
    sumPairs(rv);
  else if (envelopeColumns.empty())
    return rv;

  // Evaluate user envelopes once, on the calling thread.
  QuantityType grid;
  if constexpr (debye)
    grid = calc.getRgrid();
  else
    grid = calc.getExtendedRgrid();
  const auto factors = envelopeFactors(grid, rv);
  if (!pairs) return rv;
  const int workers = min(int(pairColumns.size()),
                          kernels::workerCount(kernels::pairCount(args.g)));
  kernels::runWorkers(workers, [&](int worker) {
    for (size_t i = worker; i < pairColumns.size(); i += workers) {
      auto& row = rv[pairRows[i]];
      if (pairColumns[i].kind == Column::Occupancy)
        addOccupancyNormalization(pairColumns[i], row);
      QuantityType pdf;
      if constexpr (debye) {
        calc.scaleF(row);
        pdf = calc.getPDFAtQmin(calc.getQmin(), std::move(row), grid);
      } else {
        pdf = calc.extendedRDFperR(row, grid);
        if (pairColumns[i].slope != 0.0)
          for (size_t j = 0; j < pdf.size(); ++j)
            pdf[j] += pairColumns[i].slope * grid[j];
        pdf = calc.filterQRange(std::move(pdf));
      }
      for (size_t j = 0; j < pdf.size(); ++j) pdf[j] *= factors[j];
      if constexpr (!debye) calc.cutRipplePoints(pdf);
      row = std::move(pdf);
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
