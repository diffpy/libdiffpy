/*****************************************************************************
 *
 * libdiffpy         by DANSE Diffraction group
 *                   Simon J. L. Billinge
 *                   (c) 2010 The Trustees of Columbia University
 *                   in the City of New York.  All rights reserved.
 *
 * File coded by:    Pavol Juhas, Chris Farrow
 *
 * See AUTHORS.rst for a list of people who contributed.
 * See LICENSE_DANSE.rst for license information.
 *
 ******************************************************************************
 *
 * class DebyePDFCalculator -- calculate PDF from the Debye equation.
 *
 *****************************************************************************/

// Comments from Chris Farrow's sources for PDFNanoProfile:
//
// This calculates PDF from the Deybe scattering equation.
// See chapter 10 of "x-ray diffraction" by B. E. Warren.
//
// I(Q) = 1/N sum_i sum_j f_i f_j sin(Q r_ij)/(Q r_ij)
// From "underneath the bragg peaks"
// S(Q) = (I(Q) - N*(<f^2> + <f>^2))/(N*<f>^2)
//      = ([1/N sum_i sum_j f_i f_j sin(Q r_ij)/(Q r_ij)] - <f^2>)/<f>^2 + 1
// Equation 2.9 from "underneath the bragg peaks"
// F(Q) = Q(S(Q)-1)
// F(Q) = Q ([1/N sum_i sum_j f_i f_j sin(Q r_ij)/(Q r_ij)] - <f^2>)/<f>^2
// The sums where i==j result in N<f^2>. We can skip these terms and avoid
// subtracting N<f^2>.
// F(Q) = 1/N (sum_i sum_(j!=i) f_i f_j sin(Q r_ij)) / (r_ij <f>^2)
//      = 1/N sum_i sum_(j!=i) (f_i/<f>) (f_j/<f>) sin(Q r_ij)/r_ij
//      = 2/N sum_i sum_(j<i) (f_i/<f>) (f_j/<f>) sin(Q r_ij)/r_ij
//
// We then add a thermal motion by multiplying a each term by a Debye-Waller
// factor: exp( -0.5 q^2 MSDij )
//
// According to Warren, this gives us g(r) = 4 pi r rho(r).  When we
// calculate G(r) from reciprocal space data into real space, we see:
// G(r) = 4 pi r (rho(r) - rho0).
// In the theory (Warren), the rho0 is added ad hoc. We account for this by
// cutting off the scattering at a low-Q value. The exact value is not
// precise. See the setQmin function. This is described in
// Acta Cryst. A65, 232-239 (2009)

#ifndef DEBYEPDFCALCULATOR_HPP_INCLUDED
#define DEBYEPDFCALCULATOR_HPP_INCLUDED

#include <diffpy/srreal/BaseDebyeSum.hpp>
#include <diffpy/srreal/ScatteringFactorTable.hpp>
#include <diffpy/srreal/PDFEnvelope.hpp>
#include <diffpy/srreal/PDFParameter.hpp>

#include <diffpy/Export.hpp>

namespace diffpy {
namespace srreal {

class DLL_EXPORT DebyePDFCalculator : public BaseDebyeSum,
                                      public ScatteringFactorTableOwner,
                                      public PDFEnvelopeOwner {
 public:
  // constructor
  DebyePDFCalculator();

  // PairQuantity overloads
  virtual eventticker::EventTicker& ticker() const;

  // results
  /// PDF on the specified r-grid
  QuantityType getPDF() const;
  QuantityType getRDF() const;
  QuantityType getRDFperR() const;

  /// Whether an analytic derivative of getPDF() is available.
  bool hasPDFDerivative(const PDFParameter&) const noexcept;
  /// Derivatives of getPDF() on getRgrid(), one row per requested parameter
  /// in order, including repeats. See PDFCalculator::getPDFDerivatives for
  /// the names, site indices, envelope, displacement and symmetry rules.
  /// Envelope parameters need only the corresponding built-in envelope.
  /// Other parameters require a current, unpartitioned eval() with the
  /// built-in DebyePDFCalculator, a supported structure adapter and a Jeong,
  /// Debye-Waller or constant width model. There is no peak profile or
  /// baseline constraint. Occupancy derivatives require total occupancy
  /// above the Debye sum's zero tolerance. Before the transform to r, they
  /// vanish at Q points with zero average scattering factor.
  ///
  /// The Q grid, each pair's precision cutoff index and the pair range
  /// stay fixed at evaluation. For a site of zero occupancy, the occupancy
  /// derivative uses the cutoff of the pair term with that end's occupancy
  /// set to one. Pairs with two zero occupancies contribute zero.
  /// After setRstep() the derivatives use the new r-grid without another
  /// eval(). For pair derivatives, re-evaluate after editing the structure
  /// or changing the evaluator or partition.
  /// Leaves the value and evaluator unchanged. Throws std::invalid_argument
  /// naming the parameter and reason if any derivative is unavailable.
  std::vector<QuantityType> getPDFDerivatives(const std::vector<PDFParameter>&);

  // Q-range configuration
  void setQmin(double);
  const double& getQmin() const;
  void setQmax(double);
  void setQstep(double);
  void setOptimumQstep();
  bool isOptimumQstep() const;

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

 protected:
  // Attributes overload to direct visitors around data structures
  virtual void accept(diffpy::BaseAttributesVisitor& v);
  virtual void accept(diffpy::BaseAttributesVisitor& v) const;

  // BaseDebyeSum overloads
  virtual void resetValue();
  virtual void configureBondGenerator(BaseBondGenerator&) const;
  virtual double sfSiteAtQ(int, const double& Q) const;
  virtual bool addAllPairContributions();

 private:
  template <class>
  friend struct PDFDerivatives;

  // methods
  QuantityType getPDFAtQmin(double qmin, QuantityType fpad,
                            const QuantityType& rgrid) const;
  void updateQstep();
  /// complete lower bound extension of the calculated grid
  double rcalclo() const;
  /// complete upper bound extension of the calculated grid
  double rcalchi() const;
  /// r-range extension to allow propagation of termination ripples
  double extFromTerminationRipples() const;
  /// r-range extension to account for tails from out-of-range peaks
  double extFromPeakTails() const;
  void cacheRlimitsData() const;

  // data
  double mqminpdf;
  bool moptimumqstep;
  double mrstep;
  double mmaxextension;
  mutable int mrcalclosteps;
  mutable int mrcalchisteps;
  mutable bool mrlimits_are_cached;
  // Range used by the value, independent of later changes to rstep.
  double mevaluatedrmin, mevaluatedrmax;

  // serialization
  friend class boost::serialization::access;
  template <class Archive>
  void serialize(Archive& ar, const unsigned int version) {
    using boost::serialization::base_object;
    ar& base_object<BaseDebyeSum>(*this);
    ar& base_object<ScatteringFactorTableOwner>(*this);
    ar& base_object<PDFEnvelopeOwner>(*this);
    ar & mqminpdf;
    ar & moptimumqstep;
    ar & mrstep;
    ar & mmaxextension;
    ar & mrcalclosteps;
    ar & mrcalchisteps;
    if (version >= 1) {
      ar & mrlimits_are_cached;
    }
    if constexpr (Archive::is_loading::value) mallpairs = {};
  }

};  // class DebyePDFCalculator

}  // namespace srreal
}  // namespace diffpy

// Serialization -------------------------------------------------------------

BOOST_CLASS_VERSION(diffpy::srreal::DebyePDFCalculator, 1)
BOOST_CLASS_EXPORT_KEY(diffpy::srreal::DebyePDFCalculator)

#endif  // DEBYEPDFCALCULATOR_HPP_INCLUDED
