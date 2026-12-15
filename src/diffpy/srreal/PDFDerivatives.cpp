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
#include <cmath>
#include <limits>
#include <numbers>
#include <set>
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
  using Term = kernels::PDFDerivativeTerm;
  using Column = kernels::PDFDerivativeColumn;
  const Calculator& calc;
  conditional_t<debye, kernels::DebyePairSumArgs, kernels::PDFPairSumArgs>
    args{};

  struct EnvelopeColumn {
    const PDFEnvelope* envelope;
    EnvelopeDerivative derivative;
    QuantityType pdf;
  };
  struct EnvelopeTerm {
    size_t row, column;
    double rate;
  };
  set<string> envelopeTypes{};
  vector<EnvelopeColumn> envelopeColumns{};
  vector<EnvelopeTerm> envelopeTerms{};
  const StructureAdapter* structure = nullptr;
  bool symmetry = false;
  int sites = 0;
  const Lattice* cell = nullptr;
  double slope = 0;
  vector<Column> pairColumns{};
  bool needOccupancySlopes = false;
  // Map the compact pair sum back to the requested row order.
  vector<size_t> pairRows{};

  void configure(const PDFParameter&, double rate, size_t row);
  void sumPairs(vector<QuantityType>&);
  void addOccupancyNormalization(const Column&, QuantityType&) const;
  QuantityType envelopeFactors(const QuantityType&);
  void finishPairs(vector<QuantityType>&, const QuantityType&,
                   const QuantityType&) const;
  template <class Request>
  vector<QuantityType> get(const vector<Request>&);

  bool has(const PDFParameter& p) noexcept try {
    configure(p, 1.0, 0);
    return true;
  } catch (...) {
    return false;
  }
};

template <class Calculator>
void PDFDerivatives<Calculator>::configure(const PDFParameter& p, double rate,
                                           size_t i) {
  const auto& [name, site] = p;
  auto fail = [&](const char* reason) {
    throw invalid_argument("PDF derivative '" + name + "': " + reason);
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
  if (auto e = ranges::find(envelopes, name, &EnvelopeParameter::name);
      e != end(envelopes)) {
    if (site != -1) fail("envelope parameters take no site index");
    if (envelopeColumns.empty()) envelopeTypes = calc.usedEnvelopeTypes();
    if (!envelopeTypes.contains(e->type)) fail("no such envelope in use");
    const auto& env = *calc.getEnvelopeByType(e->type);
    if (typeid(env) != e->builtin) fail("unsupported custom envelope");
    const auto it =
      ranges::find(envelopeColumns, &env, &EnvelopeColumn::envelope);
    const size_t column = it - envelopeColumns.begin();
    if (it == envelopeColumns.end())
      envelopeColumns.push_back({&env, e->derivative, {}});
    envelopeTerms.push_back({i, column, rate});
    return;
  }

  // Report pair prerequisites at the first parameter that needs them.
  if (!structure) {
    if (typeid(calc) != typeid(Calculator))
      fail(debye ? "derived DebyePDFCalculator" : "derived PDFCalculator");
    if (calc.mevaluator->isParallel()) fail("partitioned parallel evaluation");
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
  }
  if (pairRows.empty() || pairRows.back() != i) {
    pairRows.push_back(i);
    pairColumns.emplace_back();
  }
  auto& column = pairColumns.back();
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
      if (const auto* baseline = linearBaseline()) slope = baseline->getSlope();
    }
    const auto M = kernels::latticeTangent(
      *cell, static_cast<kernels::LatticeParameter>(it - lattice));
    if (column.lattice)
      *column.lattice += rate * M;
    else
      column.lattice = rate * M;
    if constexpr (!debye) {
      // The partial number density varies inversely with cell volume.
      column.slope += rate * (-slope * (M(0, 0) + M(1, 1) + M(2, 2)));
    }
    return;
  }
  if (auto w = ranges::find(widths, name, &Width::first); w != end(widths)) {
    if (site != -1) fail("width parameters take no site index");
    column.widths.emplace_back(w->second, rate);
    using Model = kernels::PairWidthArgs;
    if (args.w.kind !=
        (w->second == &G::dwidth ? Model::Constant : Model::Jeong))
      fail("not an attribute of the current peak width model");
  } else {
    auto& c = column.terms.emplace_back();
    c.rate = rate;
    if (name == "occupancy")
      c.kind = Term::Occupancy;
    else if (name == "uiso")
      c.kind = Term::Uiso;
    else if (auto axis = ranges::find(positions, name);
             axis != end(positions)) {
      c.kind = Term::Position;
      c.component = int(axis - positions);
    } else if (auto u = ranges::find(tensors, name); u != end(tensors)) {
      c.kind = Term::Uij;
      c.component = int(u - tensors);
    } else
      fail("unknown PDF parameter");
    if (site < 0 || site >= sites) fail("site index out of range");
    c.site = site;
    if (c.kind == Term::Occupancy) {
      const double total = calc.mstructure_cache.totaloccupancy;
      if (!(debye ? mathutils::eps_gt(total, 0.0) : total > 0.0))
        fail("total occupancy is not positive");
      if constexpr (!debye) {
        if (calc.sfAverage() == 0.0) fail("average scattering factor is zero");
        needOccupancySlopes = linearBaseline() != nullptr;
      }
      return;
    }
    if (symmetry && c.kind != Term::Uiso)
      fail("site components require positions without symmetry expansion");
    if (c.kind != Term::Position &&
        args.w.kind != kernels::PairWidthArgs::Constant &&
        !positiveDisplacement(*structure, site))
      fail("site displacement is not positive");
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
    auto& column = pairColumns[i];
    column.row = row.data();
    // Keep all terms of each site together for the pair sum.
    auto& terms = column.terms;
    if (terms.size() > 1) ranges::stable_sort(terms, {}, &Term::site);
    if constexpr (!debye) {
      for (auto& c : terms) {
        if (c.kind != Term::Occupancy) continue;
        c.sf = calc.getScatteringFactorTable()->lookup(
          structure.siteAtomType(c.site));
        if (needOccupancySlopes) column.slope += c.rate * slopes[c.site];
      }
    }
  }

  // Use the current geometry even after a fast update.
  auto& state = *calc.mallpairs.pairsum;
  args.mask = calc.hasMask() ? &calc : nullptr;
  if constexpr (debye) {
    args.g = state.table.geometryArgs(structure, calc.mevaluatedrmin,
                                      calc.mevaluatedrmax);
    kernels::debyeDerivativeSum(args, pairColumns, state);
  } else {
    args.g =
      state.table.geometryArgs(structure, calc.rcalclo(), calc.rcalchi());
    kernels::pdfDerivativeSum(args, pairColumns, state);
  }
}

// Add V d(log N) to dV before the usual normalization N = 1 / (T <f>^2).
template <class Calculator>
void PDFDerivatives<Calculator>::addOccupancyNormalization(
  const Column& column, QuantityType& row) const {
  const auto& value = calc.value();
  const double total = calc.mstructure_cache.totaloccupancy;
  double scale = 0.0;
  for (const auto& c : column.terms) {
    if (c.kind != Term::Occupancy) continue;
    const double ratio = c.rate * (args.g.multiplicity[c.site] / total);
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
      scale += ratio * (1 - 2 * c.sf / calc.sfAverage());
    }
  }
  if (scale != 0.0)
    for (size_t k = 0; k < row.size(); ++k) row[k] += value[k] * scale;
}

template <class Calculator>
QuantityType PDFDerivatives<Calculator>::envelopeFactors(
  const QuantityType& grid) {
  QuantityType factors(grid.size(), 1.0);
  if (envelopeColumns.empty()) return calc.applyEnvelopes(grid, factors);

  QuantityType pdf;
  if constexpr (debye)
    pdf = calc.getPDFAtQmin(calc.getQmin(), calc.getF(), grid);
  else
    pdf = calc.pdfBeforeEnvelopes(grid);
  for (auto& c : envelopeColumns) c.pdf = pdf;

  // Keep applyEnvelopes' multiplication order. Each envelope row substitutes
  // its derivative for one factor, even when that factor is zero.
  for (const auto& type : envelopeTypes) {
    const auto& env = *calc.getEnvelopeByType(type);
    for (size_t j = 0; j < grid.size(); ++j) {
      const double value = env(grid[j]);
      factors[j] *= value;
      for (auto& c : envelopeColumns)
        c.pdf[j] *=
          c.envelope == &env ? c.derivative(env, grid[j], value) : value;
    }
  }
  if constexpr (!debye)
    for (auto& c : envelopeColumns) calc.cutRipplePoints(c.pdf);
  return factors;
}

template <class Calculator>
void PDFDerivatives<Calculator>::finishPairs(
  vector<QuantityType>& rv, const QuantityType& grid,
  const QuantityType& factors) const {
  // Launch cost grows with the worker count, while each worker's share
  // of the transforms falls inversely. Debye does one transform per row.
  const size_t rows = pairColumns.size();
  const double work = double(rows) * grid.size() / (debye ? 4096 : 1792);
  // The first few threads are inexpensive once there is enough work.
  const size_t minimum = work >= 4 ? 4 : 1;
  const auto target = max(minimum, size_t(sqrt(work) + 0.5));
  const size_t limit = kernels::workerCount(kernels::pairCount(args.g));
  // Use the fewest workers that give the same maximum rows per worker.
  const size_t perWorker = 1 + (rows - 1) / min(limit, target);
  const int workers = int(1 + (rows - 1) / perWorker);
  kernels::runWorkers(workers, [&](int worker) {
    for (size_t i = worker; i < pairColumns.size(); i += workers) {
      auto& row = rv[pairRows[i]];
      pairColumns[i].reduce(row.size());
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
}

template <class Calculator>
template <class Request>
vector<QuantityType> PDFDerivatives<Calculator>::get(
  const vector<Request>& requests) {
  if (requests.empty()) return {};
  if (requests.size() > size_t(numeric_limits<int>::max()))
    throw length_error("Too many PDF derivatives.");
  pairColumns.reserve(requests.size());
  pairRows.reserve(requests.size());
  vector<QuantityType> rv(requests.size());
  size_t npts = 0;
  for (size_t i = 0; i < requests.size(); ++i) {
    if constexpr (is_same_v<Request, PDFParameter>) {
      configure(requests[i], 1.0, i);
    } else {
      if (requests[i].empty()) {
        if (!npts) npts = calc.getRgrid().size();
        rv[i].resize(npts);
      }
      for (const auto& [p, rate] : requests[i]) configure(p, rate, i);
    }
  }
  const bool pairs = !pairColumns.empty() && !calc.value().empty();
  kernels::DerivativeBuffer buffer;
  if (pairs) {
    sumPairs(rv);
    // Keep this request's partials alive across calls to user envelopes.
    swap(buffer, calc.mallpairs.pairsum->derivativeBuffer);
  } else if (envelopeColumns.empty())
    return rv;

  // Evaluate user envelopes once, on the calling thread.
  QuantityType grid;
  if constexpr (debye)
    grid = calc.getRgrid();
  else
    grid = calc.getExtendedRgrid();
  const auto factors = envelopeFactors(grid);
  if (pairs) {
    finishPairs(rv, grid, factors);
    buffer.trim(64u << 20);
    swap(buffer, calc.mallpairs.pairsum->derivativeBuffer);
  }
  for (const auto& [i, column, rate] : envelopeTerms) {
    auto& row = rv[i];
    const auto& pdf = envelopeColumns[column].pdf;
    if (row.empty()) {
      row = pdf;
      if (rate != 1.0)
        for (double& x : row) x *= rate;
    } else {
      for (size_t j = 0; j < row.size(); ++j) row[j] += rate * pdf[j];
    }
  }
  return rv;
}

bool PDFCalculator::hasPDFDerivative(const PDFParameter& p) const noexcept {
  return PDFDerivatives{*this}.has(p);
}

vector<QuantityType> PDFCalculator::getPDFDerivatives(
  const vector<PDFParameter>& parameters) {
  return PDFDerivatives{*this}.get(parameters);
}

vector<QuantityType> PDFCalculator::getPDFDerivatives(
  const vector<PDFVariable>& variables) {
  return PDFDerivatives{*this}.get(variables);
}

bool DebyePDFCalculator::hasPDFDerivative(
  const PDFParameter& p) const noexcept {
  return PDFDerivatives{*this}.has(p);
}

vector<QuantityType> DebyePDFCalculator::getPDFDerivatives(
  const vector<PDFParameter>& parameters) {
  return PDFDerivatives{*this}.get(parameters);
}

vector<QuantityType> DebyePDFCalculator::getPDFDerivatives(
  const vector<PDFVariable>& variables) {
  return PDFDerivatives{*this}.get(variables);
}

}  // namespace srreal
}  // namespace diffpy
