/*****************************************************************************
 *
 * libdiffpy         by DANSE Diffraction group
 *                   Simon J. L. Billinge
 *                   (c) 2009 The Trustees of Columbia University
 *                   in the City of New York.  All rights reserved.
 *
 * File coded by:    Pavol Juhas
 *
 * See AUTHORS.rst for a list of people who contributed.
 * See LICENSE_DANSE.rst for license information.
 *
 ******************************************************************************
 *
 * class PDFCalculator -- real space PDF calculator
 *
 *****************************************************************************/

#include <bit>
#include <stdexcept>
#include <sstream>
#include <cmath>
#include <cassert>
#include <limits>
#include <string_view>
#include <typeinfo>

#include <diffpy/serialization.ipp>
#include <diffpy/srreal/PDFCalculator.hpp>
#include <diffpy/srreal/CroppedGaussianProfile.hpp>
#include <diffpy/srreal/GaussianProfile.hpp>
#include <diffpy/srreal/LinearBaseline.hpp>
#include <diffpy/srreal/kernels/PairDerivatives.hpp>
#include <diffpy/srreal/kernels/PairTable.hpp>
#include <diffpy/srreal/kernels/CalculationKernelImpl.hpp>
#include <diffpy/srreal/StructureAdapter.hpp>
#include <diffpy/srreal/R3linalg.hpp>
#include <diffpy/srreal/PDFUtils.hpp>
#include <diffpy/mathutils.hpp>
#include <diffpy/validators.hpp>

namespace diffpy {
namespace srreal {

using namespace std;
using namespace diffpy::validators;
using namespace diffpy::mathutils;

// Local Helpers -------------------------------------------------------------

namespace {

/// Return true if qstep value can be cheaply recomputed in initial setup.
template <class PDFC>
bool _initialQstepUpdate(const PDFC* pc) {
  // Check if we use the initial empty structure and constructor
  // has completed, i.e., the last attribute is available.
  const bool rv = (pc->getStructure() == emptyStructureAdapter()) &&
                  pc->hasDoubleAttr("extendedrmax");
  return rv;
}

QuantityType withBaseline(const QuantityType& r, QuantityType y,
                          const PDFBaseline& baseline) {
  assert(r.size() == y.size());
  for (size_t i = 0; i < r.size(); ++i) y[i] += baseline(r[i]);
  return y;
}

}  // namespace

// Constructor ---------------------------------------------------------------

PDFCalculator::PDFCalculator()
    : mqmin(0.0),
      mqmax(DOUBLE_MAX),
      mrstep(DEFAULT_PDFCALCULATOR_RSTEP),
      mmaxextension(DEFAULT_PDFCALCULATOR_MAXEXTENSION) {
  // default configuration
  mrmax = DEFAULT_PDFCALCULATOR_RMAX;
  this->setPeakWidthModelByType("jeong");
  this->setPeakProfileByType("gaussian");
  this->getPeakProfile()->setPrecision(DEFAULT_PEAKPRECISION);
  this->setBaselineByType("linear");
  this->setScatteringFactorTableByType("xray");
  // envelopes
  this->addEnvelopeByType("scale");
  this->addEnvelopeByType("qresolution");
  // cache all internal data according to an empty structure.
  // this rebuilds mstructure_cache and mrlimits_cache.
  this->setStructure(mstructure);
  // setup the OPTIMIZED evaluator last so that its validation passes.
  this->setEvaluatorType(OPTIMIZED);
  // attributes
  this->registerDoubleAttribute("qmin", this, &PDFCalculator::getQmin,
                                &PDFCalculator::setQmin);
  this->registerDoubleAttribute("qmax", this, &PDFCalculator::getQmax,
                                &PDFCalculator::setQmax);
  this->registerDoubleAttribute("qstep", this, &PDFCalculator::getQstep);
  this->registerDoubleAttribute("rmin", this, &PDFCalculator::getRmin,
                                &PDFCalculator::setRmin);
  this->registerDoubleAttribute("rmax", this, &PDFCalculator::getRmax,
                                &PDFCalculator::setRmax);
  this->registerDoubleAttribute("rstep", this, &PDFCalculator::getRstep,
                                &PDFCalculator::setRstep);
  this->registerDoubleAttribute("maxextension", this,
                                &PDFCalculator::getMaxExtension,
                                &PDFCalculator::setMaxExtension);
  this->registerDoubleAttribute("extendedrmin", this,
                                &PDFCalculator::getExtendedRmin);
  this->registerDoubleAttribute("extendedrmax", this,
                                &PDFCalculator::getExtendedRmax);
}

// Public Methods ------------------------------------------------------------

// PairQuantity overloads

eventticker::EventTicker& PDFCalculator::ticker() const {
  eventticker::EventTicker& tic = this->PairQuantity::ticker();
  assert(&mticker == &tic);
  tic.updateFrom(this->PeakWidthModelOwner::ticker());
  tic.updateFrom(this->ScatteringFactorTableOwner::ticker());
  const PeakProfilePtr& pkpf = this->getPeakProfile();
  if (pkpf) tic.updateFrom(pkpf->ticker());
  return tic;
}

// results

QuantityType PDFCalculator::getPDF() const {
  QuantityType pdf = this->getExtendedPDF();
  this->cutRipplePoints(pdf);
  return pdf;
}

bool PDFCalculator::hasPDFDerivative(const PDFParameter& p) const noexcept try {
  kernels::PDFPairSumArgs args{};
  kernels::PDFDerivativeColumn column{};
  this->configurePDFDerivatives(args, {&p, 1}, {&column, 1});
  return true;
} catch (...) {
  return false;
}

vector<QuantityType> PDFCalculator::getPDFDerivatives(
  const vector<PDFParameter>& parameters) {
  if (parameters.empty()) return {};
  if (parameters.size() > size_t(numeric_limits<int>::max()))
    throw length_error("Too many PDF derivatives.");
  kernels::PDFPairSumArgs args{};
  vector<kernels::PDFDerivativeColumn> columns(parameters.size());
  this->configurePDFDerivatives(args, parameters, columns);
  if (!args.npts) return vector<QuantityType>(parameters.size());

  // Use the current geometry even after a fast update. Leave the evaluator's
  // pair statistics and its CPU or device workspace alone.
  args.g = mallpairs.pairsum->table.geometryArgs(*mstructure, this->rcalclo(),
                                                 this->rcalchi());
  args.mask = this->hasMask() ? this : nullptr;
  vector<QuantityType> rv(columns.size());
  for (size_t i = 0; i < columns.size(); ++i) {
    rv[i].resize(args.npts);
    columns[i].row = rv[i].data();
  }
  kernels::pdfDerivativeSum(args, columns, mallpairs.pairsum->derivatives);

  // Evaluate user envelopes once, on the calling thread.
  const auto grid = this->getExtendedRgrid();
  const auto factors =
    this->applyEnvelopes(grid, QuantityType(grid.size(), 1.0));
  const int workers =
    min(int(columns.size()), kernels::workerCount(kernels::pairCount(args.g)));
  kernels::runWorkers(workers, [&](int worker) {
    for (size_t i = worker; i < columns.size(); i += workers) {
      auto pdf = this->extendedRDFperR(rv[i], grid);
      if (columns[i].slope != 0.0)
        for (size_t j = 0; j < pdf.size(); ++j)
          pdf[j] += columns[i].slope * grid[j];
      pdf = this->filterQRange(std::move(pdf));
      for (size_t j = 0; j < pdf.size(); ++j) pdf[j] *= factors[j];
      this->cutRipplePoints(pdf);
      rv[i] = std::move(pdf);
    }
  });
  return rv;
}

QuantityType PDFCalculator::getRDF() const {
  QuantityType rdf = this->getExtendedRDF();
  this->cutRipplePoints(rdf);
  return rdf;
}

QuantityType PDFCalculator::getRDFperR() const {
  QuantityType rdfperr = this->getExtendedRDFperR();
  this->cutRipplePoints(rdfperr);
  return rdfperr;
}

QuantityType PDFCalculator::getF() const {
  QuantityType f_ext = this->getExtendedF();
  assert(pdfutils_qmaxSteps(this) <= int(f_ext.size()));
  QuantityType rv(f_ext.begin(), f_ext.begin() + pdfutils_qmaxSteps(this));
  return rv;
}

QuantityType PDFCalculator::getExtendedPDF() const {
  QuantityType rgrid_ext = this->getExtendedRgrid();
  auto pdf = withBaseline(
    rgrid_ext, this->extendedRDFperR(this->value(), rgrid_ext), *mbaseline);
  return this->applyEnvelopes(rgrid_ext, this->filterQRange(std::move(pdf)));
}

QuantityType PDFCalculator::filterQRange(QuantityType pdf) const {
  // Skip FFT when qmax is not specified and qmin does not exclude the
  // F(Q=Qstep) point (excluding F(0) == 0 makes no difference to G).
  const bool skipfft = !eps_lt(this->getQmax(), M_PI / this->getRstep()) &&
                       !(1 < pdfutils_qminSteps(this));
  if (skipfft) return pdf;
  // FFT required here
  // we need a full range PDF to apply termination ripples correctly
  auto f_ext = fftgtof(pdf, this->getRstep(), this->getExtendedRmin());
  // zero all F points at Q < Qmin
  const int nlow = min(pdfutils_qminSteps(this), int(f_ext.size()));
  if (nlow > 0) fill_n(f_ext.begin(), nlow, 0.0);
  // zero all F points at Q >= Qmax
  assert(pdfutils_qmaxSteps(this) <= int(f_ext.size()));
  QuantityType::iterator ii_qmax = f_ext.begin() + pdfutils_qmaxSteps(this);
  fill(ii_qmax, f_ext.end(), 0.0);
  QuantityType pdf1 = fftftog(f_ext, this->getQstep());
  // cut away the FFT padded points
  assert(this->extendedRmaxSteps() <= int(pdf1.size()));
  pdf1.erase(pdf1.begin() + this->extendedRmaxSteps(), pdf1.end());
  pdf1.erase(pdf1.begin(), pdf1.begin() + this->extendedRminSteps());
  return pdf1;
}

QuantityType PDFCalculator::getExtendedRDF() const {
  return this->extendedRDF(this->value());
}

QuantityType PDFCalculator::extendedRDF(span<const double> sum) const {
  assert(sum.size() == size_t(this->countCalcPoints()));
  QuantityType rdf(this->countExtendedPoints());
  const double& totocc = mstructure_cache.totaloccupancy;
  double sfavg = this->sfAverage();
  double rdf_scale =
    (totocc * sfavg == 0.0) ? 0.0 : 1.0 / (totocc * sfavg * sfavg);
  const auto offset = this->extendedRminSteps() - this->rcalcloSteps();
  for (size_t i = 0; i < rdf.size(); ++i) rdf[i] = sum[offset + i] * rdf_scale;
  return rdf;
}

QuantityType PDFCalculator::getExtendedRDFperR() const {
  return this->extendedRDFperR(this->value(), this->getExtendedRgrid());
}

QuantityType PDFCalculator::extendedRDFperR(
  span<const double> sum, const QuantityType& rgrid_ext) const {
  QuantityType rdf_ext = this->extendedRDF(sum);
  assert(rdf_ext.size() == rgrid_ext.size());
  for (size_t i = 0; i < rdf_ext.size(); ++i) {
    const double r = rgrid_ext[i];
    rdf_ext[i] = eps_gt(r, 0) ? rdf_ext[i] / r : 0.0;
  }
  return rdf_ext;
}

QuantityType PDFCalculator::getExtendedF() const {
  QuantityType rdfperr_ext = this->getExtendedRDFperR();
  QuantityType rgrid_ext = this->getExtendedRgrid();
  QuantityType rdfperr_ext1 = this->applyBaseline(rgrid_ext, rdfperr_ext);
  const double rmin_ext = this->getExtendedRmin();
  QuantityType rv = fftgtof(rdfperr_ext1, this->getRstep(), rmin_ext);
  assert(rv.empty() ||
         eps_eq(M_PI, this->getQstep() * rv.size() * this->getRstep()));
  return rv;
}

QuantityType PDFCalculator::getExtendedRgrid() const {
  QuantityType rv;
  rv.reserve(this->countExtendedPoints());
  // make sure exact value of rmin will be in the extended grid
  for (int i = this->extendedRminSteps(); i < this->extendedRmaxSteps(); ++i) {
    rv.push_back(i * this->getRstep());
  }
  assert(rv.empty() || !eps_lt(rv.front(), this->getExtendedRmin()));
  assert(rv.empty() || !eps_gt(rv.back(), this->getExtendedRmax()));
  return rv;
}

// Q-range methods

QuantityType PDFCalculator::getQgrid() const { return pdfutils_getQgrid(this); }

// Q-range configuration

void PDFCalculator::setQmin(double qmin) {
  ensureNonNegative("Qmin", qmin);
  mqmin = qmin;
}

const double& PDFCalculator::getQmin() const { return mqmin; }

void PDFCalculator::setQmax(double qmax) {
  ensureNonNegative("Qmax", qmax);
  double qmax1 = (qmax > 0.0) ? qmax : DOUBLE_MAX;
  if (qmax1 < mqmax) mticker.click();
  mqmax = qmax1;
  if (_initialQstepUpdate(this)) this->resetValue();
}

double PDFCalculator::getQmax() const {
  return min(mqmax, M_PI / this->getRstep());
}

double PDFCalculator::getQstep() const {
  // replicate the zero padding as done in fftgtof
  const int n = this->extendedRmaxSteps();
  if (n <= 0) return 0.0;
  return M_PI / (std::bit_ceil(std::size_t(n)) * this->getRstep());
}

// R-range methods

QuantityType PDFCalculator::getRgrid() const { return pdfutils_getRgrid(this); }

// R-range configuration

void PDFCalculator::setRmin(double rmin) {
  ensureNonNegative("Rmin", rmin);
  this->PairQuantity::setRmin(rmin);
}

void PDFCalculator::setRmax(double rmax) {
  ensureNonNegative("Rmax", rmax);
  this->PairQuantity::setRmax(rmax);
  if (_initialQstepUpdate(this)) this->resetValue();
}

void PDFCalculator::setRstep(double rstep) {
  ensureEpsilonPositive("Rstep", rstep);
  if (mrstep != rstep) mticker.click();
  mrstep = rstep;
  if (_initialQstepUpdate(this)) this->resetValue();
}

const double& PDFCalculator::getRstep() const { return mrstep; }

void PDFCalculator::setMaxExtension(double maxextension) {
  ensureNonNegative("maxextension", maxextension);
  if (mmaxextension != maxextension) mticker.click();
  mmaxextension = maxextension;
}

const double& PDFCalculator::getMaxExtension() const { return mmaxextension; }

double PDFCalculator::getExtendedRmin() const {
  double rv = this->extendedRminSteps() * this->getRstep();
  return rv;
}

double PDFCalculator::getExtendedRmax() const {
  double rv = this->extendedRmaxSteps() * this->getRstep();
  return rv;
}

// PDF peak profile configuration

void PDFCalculator::setPeakProfile(PeakProfilePtr pkf) {
  ensureNonNull("PeakProfile", pkf);
  if (mpeakprofile != pkf) mticker.click();
  mpeakprofile = pkf;
}

void PDFCalculator::setPeakProfileByType(const string& tp) {
  PeakProfilePtr pkf = PeakProfile::createByType(tp);
  if (mpeakprofile.get()) {
    pkf->setPrecision(mpeakprofile->getPrecision());
  }
  this->setPeakProfile(pkf);
}

PeakProfilePtr& PDFCalculator::getPeakProfile() {
  assert(mpeakprofile.get());
  return mpeakprofile;
}

const PeakProfilePtr& PDFCalculator::getPeakProfile() const {
  assert(mpeakprofile.get());
  return mpeakprofile;
}

// PDF baseline methods

QuantityType PDFCalculator::applyBaseline(const QuantityType& x,
                                          const QuantityType& y) const {
  return withBaseline(x, y, *mbaseline);
}

void PDFCalculator::setBaseline(PDFBaselinePtr baseline) {
  ensureNonNull("PDFBaseline", baseline);
  mbaseline = baseline;
}

void PDFCalculator::setBaselineByType(const std::string& tp) {
  mbaseline = PDFBaseline::createByType(tp);
}

PDFBaselinePtr& PDFCalculator::getBaseline() {
  assert(mbaseline.get());
  return mbaseline;
}

const PDFBaselinePtr& PDFCalculator::getBaseline() const {
  assert(mbaseline.get());
  return mbaseline;
}

// Protected Methods ---------------------------------------------------------

// Attributes overloads

namespace {

template <class T>
void pdfcalc_accept(T* obj, diffpy::BaseAttributesVisitor& v) {
  obj->getPeakWidthModel()->accept(v);
  obj->getPeakProfile()->accept(v);
  obj->getBaseline()->accept(v);
  // PDF envelopes
  set<string> evnames = obj->usedEnvelopeTypes();
  set<string>::const_iterator nm = evnames.begin();
  for (; nm != evnames.end(); ++nm) {
    obj->getEnvelopeByType(*nm)->accept(v);
  }
  // finally call standard accept
  obj->diffpy::Attributes::accept(v);
}

}  // namespace

void PDFCalculator::accept(diffpy::BaseAttributesVisitor& v) {
  pdfcalc_accept(this, v);
}

void PDFCalculator::accept(diffpy::BaseAttributesVisitor& v) const {
  pdfcalc_accept(this, v);
}

// PairQuantity overloads

void PDFCalculator::resetValue() {
  // calcPoints requires that structure and rlimits data are cached.
  this->cacheStructureData();
  this->cacheRlimitsData();
  // when applicable, configure linear baseline
  if (this->getBaseline()->type() == "linear") {
    double partialpdfscale =
      (0.0 == mstructure_cache.totaloccupancy)
        ? 0.0
        : mstructure_cache.activeoccupancy / mstructure_cache.totaloccupancy;
    double pnumdensity = partialpdfscale * mstructure->numberDensity();
    PDFBaseline& bl = *(this->getBaseline());
    bl.setDoubleAttr("slope", -4 * M_PI * pnumdensity);
  }
  this->resizeValue(this->countCalcPoints());
  this->PairQuantity::resetValue();
}

void PDFCalculator::configureBondGenerator(BaseBondGenerator& bnds) const {
  bnds.setRmin(this->rcalclo());
  bnds.setRmax(this->rcalchi());
}

void PDFCalculator::addPairContribution(const BaseBondGenerator& bnds,
                                        int summationscale) {
  double sfprod = this->sfSite(bnds.site0()) * this->sfSite(bnds.site1());
  double peakscale = sfprod * bnds.multiplicity() * summationscale;
  double fwhm = this->getPeakWidthModel()->calculate(bnds);
  kernels::addProfilePeak(*this->getPeakProfile(), mvalue.data(),
                          this->countCalcPoints(), this->rcalcloSteps(),
                          this->getRstep(), bnds.distance(), fwhm, peakscale);
}

bool PDFCalculator::addAllPairContributions() {
  if (typeid(*this) != typeid(PDFCalculator)) return false;
  return this->addAllPairsOfPDF();
}

bool PDFCalculator::addAllPairsOfPDF() {
  kernels::PDFPairSumArgs args = {};
  if (this->configurePDFPairSum(args)) return false;
  const auto& kernel =
    this->preparePairSum(args, this->rcalclo(), this->rcalchi());
  mallpairs.record(kernel.pdfPairSum(args), kernel.onDevice);
  // OPTIMIZED and CHECK already save a snapshot for fast updates.
  if (this->getEvaluatorType() == BASIC &&
      typeid(*this) == typeid(PDFCalculator))
    mallpairs.pairsum->evaluated = mstructure->clone();
  return true;
}

// Null on success, otherwise why the calculator needs per-bond evaluation.
const char* PDFCalculator::configurePDFPairSum(
  kernels::PDFPairSumArgs& args) const {
  if (!kernels::assignPairWidth(args.w, *this->getPeakWidthModel()))
    return "unsupported peak width model";
  if (!kernels::PairTable::supports(*mstructure))
    return "unsupported structure adapter";
  const PeakProfile& pkf = *this->getPeakProfile();
  args.cropped = typeid(pkf) == typeid(CroppedGaussianProfile);
  if (!args.cropped && typeid(pkf) != typeid(GaussianProfile))
    return "unsupported peak profile";
  args.height = pkf(0.0, 1.0);
  args.halfboundrel = pkf.xboundhi(1.0);
  args.sfsite = mstructure_cache.sfsite.data();
  args.npts = this->countCalcPoints();
  args.rlosteps = this->rcalcloSteps();
  args.rstep = this->getRstep();
  return nullptr;
}

void PDFCalculator::configurePDFDerivatives(
  kernels::PDFPairSumArgs& args, span<const PDFParameter> parameters,
  span<kernels::PDFDerivativeColumn> columns) const {
  using Column = kernels::PDFDerivativeColumn;
  size_t i = 0;
  auto fail = [&](const char* reason) {
    throw invalid_argument("PDF derivative '" + parameters[i].name +
                           "': " + reason);
  };
  if (typeid(*this) != typeid(PDFCalculator)) fail("derived PDFCalculator");
  if (mevaluator->isParallel()) fail("partitioned parallel evaluation");
  if (!mstructure) fail("call eval() first");
  if (const char* reason = this->configurePDFPairSum(args)) fail(reason);
  if (!mevaluator->isValueCurrent(this->ticker()) || !mallpairs.pairsum ||
      !mallpairs.pairsum->evaluated)
    fail("call eval() with the current configuration first");
  if (!kernels::PairTable::matches(*mallpairs.pairsum->evaluated, *mstructure))
    fail("call eval() after modifying the structure");

  const bool symmetry = kernels::PairTable::usesSymmetry(*mstructure);
  const Lattice* cell = nullptr;
  double slope = 0;
  const int sites = this->countSites();
  static constexpr string_view positions[] = {"x", "y", "z"};
  static constexpr string_view tensors[] = {"u11", "u22", "u33",
                                            "u12", "u13", "u23"};
  static constexpr string_view lattice[] = {"a",     "b",    "c",
                                            "alpha", "beta", "gamma"};
  using G = kernels::WidthGradient;
  using Width = pair<string_view, double G::*>;
  static constexpr Width widths[] = {{"delta1", &G::ddelta1},
                                     {"delta2", &G::ddelta2},
                                     {"qbroad", &G::dqbroad},
                                     {"qbroad_seperable", &G::dqbroadsep},
                                     {"width", &G::dwidth}};
  for (; i < parameters.size(); ++i) {
    const auto& [name, site] = parameters[i];
    auto& c = columns[i];
    if (auto it = ranges::find(lattice, name); it != end(lattice)) {
      if (site != -1) fail("lattice parameters take no site index");
      if (!cell) {
        cell = kernels::PairTable::sourceLattice(*mstructure);
        if (!cell) fail("structure has no lattice");
        if (symmetry) {
          for (int j = 0; j < sites; ++j)
            if (mstructure->siteAnisotropy(j))
              fail(
                "lattice derivatives with symmetry expansion require "
                "isotropic sites");
        }
        if (mbaseline->type() == "linear") {
          if (typeid(*mbaseline) != typeid(LinearBaseline))
            fail("unsupported custom linear baseline");
          slope = static_cast<const LinearBaseline&>(*mbaseline).getSlope();
        }
      }
      c.kind = Column::Lattice;
      c.component = int(it - lattice);
      c.lattice = kernels::latticeTangent(
        *cell, static_cast<kernels::LatticeParameter>(c.component));
      // The partial number density varies inversely with cell volume.
      const auto& M = c.lattice;
      c.slope = -slope * (M(0, 0) + M(1, 1) + M(2, 2));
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
      c.site = site;
    }
  }
}

void PDFCalculator::stashPartialValue() {
  mstashedvalue.value = this->value();
  mstashedvalue.rclosteps = this->rcalcloSteps();
}

void PDFCalculator::restorePartialValue() {
  assert(!mstashedvalue.value.empty());
  assert(!mvalue.empty());
  QuantityType::const_iterator si = mstashedvalue.value.begin();
  QuantityType::const_iterator slast = mstashedvalue.value.end();
  QuantityType::iterator ti = mvalue.begin();
  QuantityType::iterator tlast = mvalue.end();
  int leftshift = this->rcalcloSteps() - mstashedvalue.rclosteps;
  int sz = mstashedvalue.value.size();
  if (leftshift >= 0)
    si += min(leftshift, sz);
  else
    ti += min(-leftshift, int(mvalue.size()));
  for (; si != slast && ti != tlast; ++si, ++ti) *ti = *si;
  mstashedvalue.value.clear();
}

// calculation specific

double PDFCalculator::rcalclo() const {
  double rv = this->rcalcloSteps() * this->getRstep();
  return rv;
}

double PDFCalculator::rcalchi() const {
  double rv = this->rcalchiSteps() * this->getRstep();
  return rv;
}

double PDFCalculator::extFromTerminationRipples() const {
  // number of termination ripples for extending the r-range
  const int nripples = 6;
  // extension due to termination ripples.
  // apply only when qmax is below the Nyquist frequency for rstep.
  const double& qmax = this->getQmax();
  const double& dr = this->getRstep();
  double rv = (eps_gt(qmax, 0.0) && eps_lt(qmax, M_PI / dr))
                ? (nripples * 2 * M_PI / qmax)
                : 0.0;
  return rv;
}

double PDFCalculator::extFromPeakTails() const {
  // assume uncorrelated neighbors with maxUii
  const PeakWidthModel& pwm = *(this->getPeakWidthModel());
  double maxfwhm = pwm.maxWidth(mstructure, this->getRmin(), this->getRmax());
  const PeakProfile& pkf = *(this->getPeakProfile());
  double xleft = fabs(pkf.xboundlo(maxfwhm));
  double xright = fabs(pkf.xboundhi(maxfwhm));
  double rv = max(xleft, xright);
  return rv;
}

int PDFCalculator::rcalcloSteps() const { return mrlimits_cache.rcalclosteps; }

int PDFCalculator::rcalchiSteps() const { return mrlimits_cache.rcalchisteps; }

int PDFCalculator::extendedRminSteps() const {
  return mrlimits_cache.extendedrminsteps;
}

int PDFCalculator::extendedRmaxSteps() const {
  return mrlimits_cache.extendedrmaxsteps;
}

int PDFCalculator::countExtendedPoints() const {
  int rv = this->extendedRmaxSteps() - this->extendedRminSteps();
  assert(rv >= 0);
  return rv;
}

int PDFCalculator::countCalcPoints() const {
  int rv = this->rcalchiSteps() - this->rcalcloSteps();
  assert(rv >= 0);
  return rv;
}

void PDFCalculator::cutRipplePoints(QuantityType& y) const {
  if (y.empty()) return;
  assert(int(y.size()) ==
         this->extendedRmaxSteps() - this->extendedRminSteps());
  int ncutlo = pdfutils_rminSteps(this) - this->extendedRminSteps();
  int ncuthi = this->extendedRmaxSteps() - pdfutils_rmaxSteps(this);
  assert(ncutlo + ncuthi <= int(y.size()));
  y.erase(y.end() - ncuthi, y.end());
  y.erase(y.begin(), y.begin() + ncutlo);
}

const double& PDFCalculator::sfSite(int siteidx) const {
  assert(0 <= siteidx && siteidx < int(mstructure_cache.sfsite.size()));
  return mstructure_cache.sfsite[siteidx];
}

double PDFCalculator::sfAverage() const { return mstructure_cache.sfaverage; }

void PDFCalculator::cacheStructureData() {
  int cntsites = this->countSites();
  // sfsite
  unordered_map<string, double> fcache;
  mstructure_cache.sfsite.resize(cntsites);
  const ScatteringFactorTablePtr sftable = this->getScatteringFactorTable();
  for (int i = 0; i < cntsites; ++i) {
    const string& smbl = mstructure->siteAtomType(i);
    unordered_map<string, double>::iterator ff = fcache.find(smbl);
    if (ff == fcache.end()) {
      const double value = sftable->lookup(smbl);
      ff = fcache.insert(make_pair(smbl, value)).first;
    }
    mstructure_cache.sfsite[i] = ff->second * mstructure->siteOccupancy(i);
  }
  // sfaverage
  double totocc = mstructure->totalOccupancy();
  double totsf = 0.0;
  for (int i = 0; i < cntsites; ++i) {
    totsf += this->sfSite(i) * mstructure->siteMultiplicity(i);
  }
  mstructure_cache.sfaverage = (totocc == 0.0) ? 0.0 : (totsf / totocc);
  // totaloccupancy
  mstructure_cache.totaloccupancy = totocc;
  // active occupancy
  double invmasktotal = 0.0;
  for (auto&& ij : minvertpairmask) {
    const int& i = ij.first;
    const int& j = ij.second;
    bool outofbounds = (i < 0 || i >= cntsites || j < 0 || j >= cntsites);
    if (outofbounds) continue;
    int sumscale = (i == j) ? 1 : 2;
    double occij = sumscale * mstructure->siteOccupancy(i) *
                   mstructure->siteMultiplicity(i) *
                   mstructure->siteOccupancy(j) *
                   mstructure->siteMultiplicity(j);
    invmasktotal += occij;
  }
  if (totocc > 0.0) invmasktotal /= totocc;
  mstructure_cache.activeoccupancy =
    (mdefaultpairmask) ? (totocc - invmasktotal) : invmasktotal;
}

void PDFCalculator::cacheRlimitsData() {
  mrlimits_cache.extendedrminsteps = 0;
  mrlimits_cache.extendedrmaxsteps = 0;
  mrlimits_cache.rcalclosteps = 0;
  mrlimits_cache.rcalchisteps = 0;
  if (pdfutils_rminSteps(this) >= pdfutils_rmaxSteps(this)) return;
  // obtain extension magnitudes and rescale to fit maximum extension
  double ext_ripples = this->extFromTerminationRipples();
  double ext_pktails = this->extFromPeakTails();
  double ext_total = ext_ripples + ext_pktails;
  if (ext_total > this->getMaxExtension()) {
    double sc = this->getMaxExtension() / ext_total;
    ext_ripples *= sc;
    ext_pktails *= sc;
    ext_total = this->getMaxExtension();
  }
  // abbreviations
  const double& rmin = this->getRmin();
  const double& rmax = this->getRmax();
  const double& dr = this->getRstep();
  mrlimits_cache.extendedrminsteps =
    max(0, pdfutils_rminSteps(rmin - ext_ripples, dr));
  mrlimits_cache.extendedrmaxsteps = pdfutils_rmaxSteps(rmax + ext_ripples, dr);
  mrlimits_cache.rcalclosteps =
    max(0, pdfutils_rminSteps(rmin - ext_total, dr));
  mrlimits_cache.rcalchisteps = pdfutils_rmaxSteps(rmax + ext_total, dr);
}

}  // namespace srreal
}  // namespace diffpy

// Serialization -------------------------------------------------------------

DIFFPY_INSTANTIATE_SERIALIZATION(diffpy::srreal::PDFCalculator)
BOOST_CLASS_EXPORT_IMPLEMENT(diffpy::srreal::PDFCalculator)

// End of file
