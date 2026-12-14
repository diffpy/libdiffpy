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

#ifndef PDFCALCULATOR_HPP_INCLUDED
#define PDFCALCULATOR_HPP_INCLUDED

#include <span>
#include <string>
#include <vector>

#include <diffpy/srreal/PairQuantity.hpp>
#include <diffpy/srreal/PeakProfile.hpp>
#include <diffpy/srreal/PeakWidthModel.hpp>
#include <diffpy/srreal/PDFBaseline.hpp>
#include <diffpy/srreal/PDFParameter.hpp>
#include <diffpy/srreal/PDFEnvelope.hpp>
#include <diffpy/srreal/ScatteringFactorTable.hpp>

#include <diffpy/Export.hpp>

namespace diffpy {
namespace srreal {

namespace kernels {
struct PDFPairSumArgs;
}  // namespace kernels

class DLL_EXPORT PDFCalculator : public PairQuantity,
                                 public PeakWidthModelOwner,
                                 public ScatteringFactorTableOwner,
                                 public PDFEnvelopeOwner {
 public:
  // constructor
  PDFCalculator();

  // PairQuantity overloads
  virtual eventticker::EventTicker& ticker() const;

  // results
  QuantityType getPDF() const;
  QuantityType getRDF() const;
  QuantityType getRDFperR() const;
  QuantityType getF() const;

  /// Whether an analytic derivative of getPDF() is available.
  bool hasPDFDerivative(const PDFParameter&) const noexcept;
  /// Derivatives of getPDF() on getRgrid(), in the order requested.
  /// Returns one array per parameter, including repeated parameters.
  /// With site = -1, scale, qdamp and spdiameter require only their
  /// respective built-in envelopes (scale, qresolution and sphericalshape).
  /// They differentiate the current getPDF() even before the first eval().
  ///
  /// The following requirements apply only to the other parameters.
  /// They require a current, unpartitioned evaluation with the built-in
  /// PDFCalculator, Gaussian or cropped Gaussian profile and Jeong,
  /// Debye-Waller or constant peak width model. Re-evaluate after changing
  /// the structure, including in-place edits, evaluator or partition.
  ///
  /// - With site = -1, the Jeong model supports delta1, delta2, qbroad
  ///   and qbroad_seperable. The constant model supports width.
  /// - With a zero-based site index, x, y, z vary the Cartesian position
  ///   at fixed lattice. The displacement parameter uiso shifts all three
  ///   diagonal entries of the Cartesian tensor together. Of the individual
  ///   elements u11, u22, u33, u12, u13, u23, only u11 affects an isotropic
  ///   site. Off-diagonal elements vary in symmetric pairs. For displacement
  ///   derivatives the Jeong and Debye-Waller models require positive Uxx at
  ///   isotropic sites and a positive definite tensor at anisotropic sites.
  ///   With constant width these derivatives are always zero.
  /// - With a zero-based site index, occupancy varies siteOccupancy(site),
  ///   including at zero site occupancy. It requires positive total
  ///   occupancy and a nonzero average scattering factor.
  /// - With site = -1, a, b, c, alpha, beta, gamma vary the lattice at
  ///   fixed fractional positions and Cartesian tensors. Angle derivatives
  ///   are per degree. A baseline named "linear" must be the built-in
  ///   LinearBaseline for lattice and occupancy derivatives.
  ///
  /// Atomic and periodic adapters support all site parameters. With crystal
  /// symmetry expansion, only uiso and occupancy are available per site.
  /// They vary all symmetry positions of the indexed site in the asymmetric
  /// unit together. Lattice parameters require a periodic or crystal source
  /// and, with symmetry expansion, all sites isotropic. nosymmetry disables
  /// expansion but keeps the source lattice. nometa does not change
  /// availability.
  ///
  /// Leaves the value and evaluator unchanged. Throws std::invalid_argument
  /// naming the parameter and reason if any derivative is unavailable.
  std::vector<QuantityType> getPDFDerivatives(const std::vector<PDFParameter>&);

  /// PDF on an r-range extended for termination ripples
  QuantityType getExtendedPDF() const;
  /// RDF on an r-range extended for termination ripples
  QuantityType getExtendedRDF() const;
  /// RDF divided by r on an r-range extended for termination ripples
  QuantityType getExtendedRDFperR() const;
  /// F(Q) on a zero-padded grid that reaches r-sampling Qmax = PI/dr
  QuantityType getExtendedF() const;
  /// r-grid extended for termination ripples
  QuantityType getExtendedRgrid() const;

  // Q-range methods
  QuantityType getQgrid() const;
  // Q-range configuration
  void setQmin(double);
  const double& getQmin() const;
  void setQmax(double);
  double getQmax() const;
  double getQstep() const;

  // R-range methods
  QuantityType getRgrid() const;
  // R-range configuration
  virtual void setRmin(double);
  virtual void setRmax(double);
  void setRstep(double);
  const double& getRstep() const;
  /// maximum total extension of the r-range accounting for both
  /// termination ripples and peak tails
  void setMaxExtension(double);
  /// maximum total extension of the r-range accounting for both
  /// termination ripples and peak tails
  const double& getMaxExtension() const;
  /// lower bound for the r-range extended for termination ripples
  double getExtendedRmin() const;
  /// upper bound of the r-range extended for termination ripples
  double getExtendedRmax() const;

  // PDF profile configuration
  void setPeakProfile(PeakProfilePtr);
  void setPeakProfileByType(const std::string& tp);
  PeakProfilePtr& getPeakProfile();
  const PeakProfilePtr& getPeakProfile() const;

  // PDF baseline configuration
  // application on an array
  QuantityType applyBaseline(const QuantityType& x,
                             const QuantityType& y) const;
  void setBaseline(PDFBaselinePtr);
  void setBaselineByType(const std::string& tp);
  PDFBaselinePtr& getBaseline();
  const PDFBaselinePtr& getBaseline() const;

 protected:
  // Attributes overload to direct visitors around data structures
  virtual void accept(diffpy::BaseAttributesVisitor& v);
  virtual void accept(diffpy::BaseAttributesVisitor& v) const;

  // PairQuantity overloads
  virtual void resetValue();
  virtual void configureBondGenerator(BaseBondGenerator&) const;
  virtual void addPairContribution(const BaseBondGenerator&, int);
  virtual bool addAllPairContributions();
  /// addAllPairContributions for derived classes that keep the
  /// addPairContribution of this class.
  bool addAllPairsOfPDF();
  // support for PQEvaluatorOptimized
  virtual void stashPartialValue();
  virtual void restorePartialValue();

 private:
  template <class>
  friend struct PDFDerivatives;

  // methods - calculation specific
  const char* configurePDFPairSum(kernels::PDFPairSumArgs&) const;
  QuantityType extendedRDF(std::span<const double> sum) const;
  QuantityType extendedRDFperR(std::span<const double> sum,
                               const QuantityType& rgrid) const;
  QuantityType pdfBeforeEnvelopes(const QuantityType& rgrid) const;
  QuantityType filterQRange(QuantityType pdf) const;
  /// complete lower bound extension of the calculated grid
  double rcalclo() const;
  /// complete upper bound extension of the calculated grid
  double rcalchi() const;
  /// r-range extension to allow propagation of termination ripples
  double extFromTerminationRipples() const;
  /// r-range extension to account for tails from out-of-range peaks
  double extFromPeakTails() const;
  /// number of dr steps at rcalclo from 0
  int rcalcloSteps() const;
  /// number of dr steps at rhalchi from 0
  int rcalchiSteps() const;
  /// number of dr steps at lower extension due to termination ripples
  int extendedRminSteps() const;
  /// number of dr steps at upper extension due to termination ripples
  int extendedRmaxSteps() const;
  /// number of points in the r-grid extended with termination ripples
  int countExtendedPoints() const;
  /// number of points in the complete calculated r-grid
  int countCalcPoints() const;
  /// reduce extended grid to user-requested results grid
  /// by cutting away the points for termination ripples
  void cutRipplePoints(QuantityType& y) const;

  // structure factors - fast lookup by site index
  /// effective scattering factor at a given site scaled by occupancy
  const double& sfSite(int) const;
  /// average scattering factor
  double sfAverage() const;
  /// Pass a zero-filled entry per site to also compute the gradient.
  double activeOccupancy(std::span<double> gradient = {}) const;
  void cacheStructureData();
  void cacheRlimitsData();

  // data
  // configuration
  double mqmin;
  double mqmax;
  double mrstep;
  double mmaxextension;
  PeakProfilePtr mpeakprofile;
  PDFBaselinePtr mbaseline;
  struct {
    std::vector<double> sfsite;
    double sfaverage;
    double totaloccupancy;
    double activeoccupancy;
  } mstructure_cache;
  struct {
    int extendedrminsteps;
    int extendedrmaxsteps;
    int rcalclosteps;
    int rcalchisteps;
  } mrlimits_cache;
  // support for PQEvaluatorOptimized
  struct {
    QuantityType value;
    int rclosteps;
  } mstashedvalue;
  // serialization
  friend class boost::serialization::access;
  template <class Archive>
  void serialize(Archive& ar, const unsigned int version) {
    using boost::serialization::base_object;
    ar& base_object<PairQuantity>(*this);
    ar& base_object<PeakWidthModelOwner>(*this);
    ar& base_object<ScatteringFactorTableOwner>(*this);
    ar& base_object<PDFEnvelopeOwner>(*this);
    ar & mqmin;
    ar & mqmax;
    ar & mrstep;
    ar & mmaxextension;
    ar & mpeakprofile;
    ar & mbaseline;
    ar & mstructure_cache.sfsite;
    ar & mstructure_cache.sfaverage;
    ar & mstructure_cache.totaloccupancy;
    ar & mstructure_cache.activeoccupancy;
    ar & mrlimits_cache.extendedrminsteps;
    ar & mrlimits_cache.extendedrmaxsteps;
    ar & mrlimits_cache.rcalclosteps;
    ar & mrlimits_cache.rcalchisteps;
  }

};  // class PDFCalculator

}  // namespace srreal
}  // namespace diffpy

// Serialization -------------------------------------------------------------

BOOST_CLASS_EXPORT_KEY(diffpy::srreal::PDFCalculator)

#endif  // PDFCALCULATOR_HPP_INCLUDED
