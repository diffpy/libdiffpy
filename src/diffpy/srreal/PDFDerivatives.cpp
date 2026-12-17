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
#include <thread>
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

template <class Parameter, size_t N>
const Parameter* findParameter(const Parameter (&table)[N], string_view name) {
  for (const auto& p : table)
    if (p.name == name) return &p;
  return nullptr;
}

using Term = kernels::PDFDerivativeTerm;
constexpr struct {
  string_view name;
  Term::Kind kind;
  int component = 0;
} siteParameters[] = {{"occupancy", Term::Occupancy}, {"uiso", Term::Uiso},
                      {"x", Term::Position, 0},       {"y", Term::Position, 1},
                      {"z", Term::Position, 2},       {"u11", Term::Uij, 0},
                      {"u22", Term::Uij, 1},          {"u33", Term::Uij, 2},
                      {"u12", Term::Uij, 3},          {"u13", Term::Uij, 4},
                      {"u23", Term::Uij, 5}};

using kernels::LatticeParameter;
constexpr struct {
  string_view name;
  LatticeParameter kind;
} lattice[] = {
  {"a", LatticeParameter::A},       {"b", LatticeParameter::B},
  {"c", LatticeParameter::C},       {"alpha", LatticeParameter::Alpha},
  {"beta", LatticeParameter::Beta}, {"gamma", LatticeParameter::Gamma}};

using G = kernels::WidthGradient;
constexpr struct {
  string_view name;
  double G::* partial;
} widths[] = {{"delta1", &G::ddelta1},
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

[[noreturn]] void fail(const PDFParameter& p, const char* reason) {
  throw invalid_argument("PDF derivative '" + p.name + "': " + reason);
}

const LinearBaseline* linearBaseline(const DebyePDFCalculator&,
                                     const PDFParameter&) {
  return nullptr;
}

const LinearBaseline* linearBaseline(const PDFCalculator& calc,
                                     const PDFParameter& p) {
  const auto& baseline = *calc.getBaseline();
  if (baseline.type() != "linear") return nullptr;
  if (typeid(baseline) != typeid(LinearBaseline))
    fail(p, "unsupported custom linear baseline");
  return static_cast<const LinearBaseline*>(&baseline);
}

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
  vector<kernels::PDFDerivativeOutput> pairOutputs{};
  bool needOccupancySlopes = false;
  // Map the compact pair sum back to the requested row order.
  struct PairRow {
    size_t index;
    double slope = 0.0;
  };
  vector<PairRow> pairRows{};

  const PDFEnvelope& checkEnvelope(const PDFParameter& p,
                                   const EnvelopeParameter& e) {
    if (p.site != -1) fail(p, "envelope parameters take no site index");
    if (envelopeColumns.empty()) envelopeTypes = calc.usedEnvelopeTypes();
    if (!envelopeTypes.contains(e.type)) fail(p, "no such envelope in use");
    const auto& env = *calc.getEnvelopeByType(e.type);
    if (typeid(env) != e.builtin) fail(p, "unsupported custom envelope");
    return env;
  }

  void checkPairs(const PDFParameter& p) {
    if (typeid(calc) != typeid(Calculator))
      fail(p, debye ? "derived DebyePDFCalculator" : "derived PDFCalculator");
    if (calc.mevaluator->isParallel())
      fail(p, "partitioned parallel evaluation");
    structure = calc.getStructure().get();
    if (!structure) fail(p, "call eval() first");
    const char* reason;
    if constexpr (debye)
      reason = calc.configureDebyePairSum(args);
    else
      reason = calc.configurePDFPairSum(args);
    if (reason) fail(p, reason);
    const auto& state = calc.mallpairs.pairsum;
    if (!calc.mevaluator->isValueCurrent(calc.ticker()) || !state ||
        !state->evaluated)
      fail(p, "call eval() with the current configuration first");
    if (!kernels::PairTable::matches(*state->evaluated, *structure))
      fail(p, "call eval() after modifying the structure");
    symmetry = kernels::PairTable::usesSymmetry(*structure);
    sites = calc.countSites();
  }

  void checkLattice(const PDFParameter& p) {
    if (p.site != -1) fail(p, "lattice parameters take no site index");
    if (cell) return;
    cell = kernels::PairTable::sourceLattice(*structure);
    if (!cell) fail(p, "structure has no lattice");
    if (symmetry) {
      for (int j = 0; j < sites; ++j)
        if (structure->siteAnisotropy(j))
          fail(p,
               "lattice derivatives with symmetry expansion require "
               "isotropic sites");
    }
    if (const auto* baseline = linearBaseline(calc, p))
      slope = baseline->getSlope();
  }

  void checkWidth(const PDFParameter& p, double G::* width) const {
    if (p.site != -1) fail(p, "width parameters take no site index");
    using Model = kernels::PairWidthArgs;
    if (args.w.kind != (width == &G::dwidth ? Model::Constant : Model::Jeong))
      fail(p, "not an attribute of the current peak width model");
  }

  void checkSite(const PDFParameter& p, Term::Kind kind) {
    if (p.site < 0 || p.site >= sites) fail(p, "site index out of range");
    if (kind == Term::Occupancy) {
      const double total = calc.mstructure_cache.totaloccupancy;
      if (!(debye ? mathutils::eps_gt(total, 0.0) : total > 0.0))
        fail(p, "total occupancy is not positive");
      if constexpr (!debye) {
        if (calc.sfAverage() == 0.0)
          fail(p, "average scattering factor is zero");
        needOccupancySlopes = linearBaseline(calc, p) != nullptr;
      }
      return;
    }
    if (symmetry && kind != Term::Uiso)
      fail(p, "site components require positions without symmetry expansion");
    if (kind != Term::Position &&
        args.w.kind != kernels::PairWidthArgs::Constant &&
        !positiveDisplacement(*structure, p.site))
      fail(p, "site displacement is not positive");
  }

  void addEnvelope(const PDFEnvelope& env, EnvelopeDerivative derivative,
                   double rate, size_t row) {
    const auto it =
      ranges::find(envelopeColumns, &env, &EnvelopeColumn::envelope);
    const size_t column = it - envelopeColumns.begin();
    if (it == envelopeColumns.end())
      envelopeColumns.push_back({&env, derivative, {}});
    envelopeTerms.push_back({row, column, rate});
  }

  Column& pairColumn(size_t row) {
    if (pairRows.empty() || pairRows.back().index != row) {
      pairRows.push_back({row});
      pairColumns.emplace_back();
    }
    return pairColumns.back();
  }

  void addLattice(LatticeParameter kind, double rate, size_t row) {
    auto& column = pairColumn(row);
    const auto M = kernels::latticeTangent(*cell, kind);
    if (column.lattice)
      *column.lattice += rate * M;
    else
      column.lattice = rate * M;
    if constexpr (!debye) {
      // The partial number density varies inversely with cell volume.
      pairRows.back().slope += rate * (-slope * (M(0, 0) + M(1, 1) + M(2, 2)));
    }
  }

  void configure(const PDFParameter& p, double rate, size_t row) {
    if (const auto* envelope = findParameter(envelopes, p.name)) {
      const auto& env = checkEnvelope(p, *envelope);
      addEnvelope(env, envelope->derivative, rate, row);
      return;
    }

    // Pair prerequisites precede even an unknown parameter error.
    if (!structure) checkPairs(p);
    if (const auto* cellParameter = findParameter(lattice, p.name)) {
      checkLattice(p);
      addLattice(cellParameter->kind, rate, row);
    } else if (const auto* width = findParameter(widths, p.name)) {
      checkWidth(p, width->partial);
      pairColumn(row).widths.emplace_back(width->partial, rate);
    } else if (const auto* site = findParameter(siteParameters, p.name)) {
      checkSite(p, site->kind);
      pairColumn(row).terms.push_back(
        {site->kind, p.site, rate, site->component});
    } else {
      fail(p, "unknown PDF parameter");
    }
  }

  void sumPairs(vector<QuantityType>&);
  void addOccupancyNormalization(const Column&, QuantityType&) const;
  QuantityType envelopeFactors(const QuantityType&);
  void finishPairs(vector<QuantityType>&, const QuantityType&,
                   const QuantityType&);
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
  pairOutputs.resize(pairColumns.size());
  for (size_t i = 0; i < pairColumns.size(); ++i) {
    auto& row = rv[pairRows[i].index];
    row.resize(npts);
    pairOutputs[i].row = row.data();
    // Keep all terms of each site together for the pair sum.
    auto& terms = pairColumns[i].terms;
    if (terms.size() > 1) ranges::stable_sort(terms, {}, &Term::site);
    if constexpr (!debye) {
      for (auto& c : terms) {
        if (c.kind != Term::Occupancy) continue;
        c.sf = calc.getScatteringFactorTable()->lookup(
          structure.siteAtomType(c.site));
        if (needOccupancySlopes) pairRows[i].slope += c.rate * slopes[c.site];
      }
    }
  }

  // Use the current geometry even after a fast update.
  const auto& stats = calc.mallpairs;
  const bool merge = kernels::mergePeaks(stats.pairs, stats.peaks);
  auto& state = *stats.pairsum;
  args.mask = calc.hasMask() ? &calc : nullptr;
  if constexpr (debye) {
    args.g = state.table.geometryArgs(structure, calc.mevaluatedrmin,
                                      calc.mevaluatedrmax);
    kernels::debyeDerivativeSum(args, pairColumns, pairOutputs, state, merge,
                                stats.peaks);
  } else {
    args.g =
      state.table.geometryArgs(structure, calc.rcalclo(), calc.rcalchi());
    kernels::pdfDerivativeSum(args, pairColumns, pairOutputs, state, merge,
                              stats.peaks);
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
        if (avg * total == 0.0) continue;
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
void PDFDerivatives<Calculator>::finishPairs(vector<QuantityType>& rv,
                                             const QuantityType& grid,
                                             const QuantityType& factors) {
  const size_t rows = pairColumns.size();
  const double work = double(rows) * grid.size() / kernels::TRANSFORM_POINTS;
  const int workers =
    kernels::derivativeWorkers(work, thread::hardware_concurrency(), rows);
  kernels::runWorkers(workers, [&](int worker) {
    for (size_t i = worker; i < pairColumns.size(); i += workers) {
      auto& row = rv[pairRows[i].index];
      pairOutputs[i].reduce(row.size());
      addOccupancyNormalization(pairColumns[i], row);
      QuantityType pdf;
      if constexpr (debye) {
        calc.scaleF(row);
        pdf = calc.getPDFAtQmin(calc.getQmin(), std::move(row), grid);
      } else {
        pdf = calc.extendedRDFperR(row, grid);
        if (pairRows[i].slope != 0.0)
          for (size_t j = 0; j < pdf.size(); ++j)
            pdf[j] += pairRows[i].slope * grid[j];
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
  if (!pairs && envelopeColumns.empty()) return rv;

  // Evaluate user envelopes once, on the calling thread, before the pair
  // sum.  No user code then runs while the partial rows are in use.
  QuantityType grid;
  if constexpr (debye)
    grid = calc.getRgrid();
  else
    grid = calc.getExtendedRgrid();
  const auto factors = envelopeFactors(grid);
  if (pairs) {
    sumPairs(rv);
    finishPairs(rv, grid, factors);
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
