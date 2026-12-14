/*****************************************************************************
 *
 * libdiffpy         Complex Modeling Initiative
 *                   (c) 2013 Brookhaven Science Associates,
 *                   Brookhaven National Laboratory.
 *                   All rights reserved.
 *
 * File coded by:    Pavol Juhas
 *
 * See AUTHORS.rst for a list of people who contributed.
 * See LICENSE.rst for license information.
 *
 ******************************************************************************
 *
 * class CrystalStructureAdapter -- universal adapter for crystal structure
 *     composed of asymmetric unit cell and list of symmetry operations in
 *     the space group
 *
 * class CrystalStructureBondGenerator -- bond generator
 *
 *****************************************************************************/

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <mutex>
#include <ranges>
#include <span>
#include <stdexcept>

#include <diffpy/serialization.ipp>
#include <diffpy/validators.hpp>
#include <diffpy/srreal/PointsInSphere.hpp>
#include <diffpy/srreal/StructureDifference.hpp>
#include <diffpy/srreal/CrystalStructureAdapter.hpp>

using namespace std;

namespace diffpy {
namespace srreal {

// Constants -----------------------------------------------------------------

const double DEFAULT_SYMMETRY_PRECISION = 5e-5;

// Local Helpers -------------------------------------------------------------

namespace {

// Bitwise comparisons detect stale symmetry positions.  Unlike == they find
// NaN equal to itself, so NaN does not force an expansion on every check.

bool sameBits(std::span<const double> x, std::span<const double> y) {
  return std::ranges::equal(std::as_bytes(x), std::as_bytes(y));
}

bool sameAtomBits(const Atom& a0, const Atom& a1) {
  return a0.atomtype == a1.atomtype && a0.anisotropy == a1.anisotropy &&
         sameBits({&a0.occupancy, 1}, {&a1.occupancy, 1}) &&
         sameBits(a0.xyz_cartn.data(), a1.xyz_cartn.data()) &&
         sameBits(a0.uij_cartn.data(), a1.uij_cartn.data());
}

/// Lattice equality is defined by its base vectors.
bool sameLatticeBits(const Lattice& L0, const Lattice& L1) {
  return sameBits(L0.base().data(), L1.base().data());
}

/// Guards the symmetry positions of all adapters, which const methods
/// expand on demand, also in threads that share an adapter.
std::mutex& symmetryCacheMutex() {
  static std::mutex mutex;
  return mutex;
}

}  // namespace

//////////////////////////////////////////////////////////////////////////////
// class CrystalStructureAdapter
//////////////////////////////////////////////////////////////////////////////

// Constructor ---------------------------------------------------------------

CrystalStructureAdapter::CrystalStructureAdapter()
    : PeriodicStructureAdapter(),
      msymmetry_precision(DEFAULT_SYMMETRY_PRECISION),
      msymmetry_cached(false) {}

// Public Methods ------------------------------------------------------------

StructureAdapterPtr CrystalStructureAdapter::clone() const {
  const std::lock_guard<std::mutex> lock(symmetryCacheMutex());
  StructureAdapterPtr rv(new CrystalStructureAdapter(*this));
  return rv;
}

BaseBondGeneratorPtr CrystalStructureAdapter::createBondGenerator() const {
  // the generator brings the symmetry positions up to date
  BaseBondGeneratorPtr bnds(
    new CrystalStructureBondGenerator(shared_from_this()));
  return bnds;
}

int CrystalStructureAdapter::siteMultiplicity(int idx) const {
  int rv = this->getEquivalentAtoms(idx).size();
  return rv;
}

StructureDifference CrystalStructureAdapter::diff(
  StructureAdapterConstPtr other) const {
  StructureDifference sd = this->StructureAdapter::diff(other);
  if (sd.stru0 == sd.stru1) return sd;
  typedef std::shared_ptr<const class CrystalStructureAdapter> CPtr;
  CPtr cother = std::dynamic_pointer_cast<CPtr::element_type>(other);
  if (!cother) return sd;
  // compare symmetry operations in both adapters
  assert(cother == sd.stru1);
  const bool sameprecision =
    (this->getSymmetryPrecision() == cother->getSymmetryPrecision());
  if (!sameprecision) return sd;
  if (msymops != cother->msymops) return sd;
  sd = this->PeriodicStructureAdapter::diff(other);
  return sd;
}

void CrystalStructureAdapter::setSymmetryPrecision(double eps) {
  using namespace diffpy::validators;
  ensureEpsilonPositive("symmetryprecision", eps);
  if (eps != msymmetry_precision) msymmetry_cached = false;
  msymmetry_precision = eps;
}

const double& CrystalStructureAdapter::getSymmetryPrecision() const {
  return msymmetry_precision;
}

int CrystalStructureAdapter::countSymOps() const { return msymops.size(); }

void CrystalStructureAdapter::clearSymOps() {
  msymops.clear();
  msymmetry_cached = false;
}

void CrystalStructureAdapter::addSymOp(const SymOpRotTrans& op) {
  msymops.push_back(op);
  msymmetry_cached = false;
}

void CrystalStructureAdapter::addSymOp(const R3::Matrix& R,
                                       const R3::Vector& t) {
  SymOpRotTrans op = {R, t};
  this->addSymOp(op);
  assert(!msymmetry_cached);
}

const SymOpRotTrans& CrystalStructureAdapter::getSymOp(int i) const {
  return msymops[i];
}

const CrystalStructureAdapter::AtomVector&
CrystalStructureAdapter::getEquivalentAtoms(int idx) const {
  assert(0 <= idx && idx < this->countSites());
  const std::lock_guard<std::mutex> lock(symmetryCacheMutex());
  if (!this->isSiteSymmetryUpToDate(idx)) this->updateSymmetryPositions();
  return msymatoms[idx];
}

CrystalStructureAdapter::AtomVector CrystalStructureAdapter::expandLatticeAtom(
  const Atom& a0) const {
  using mathutils::eps_eq;
  AtomVector eqsites;
  vector<R3::Vector> eqsumpos;
  vector<int> eqduplicity;
  eqsumpos.reserve(this->countSymOps());
  eqduplicity.reserve(this->countSymOps());
  const Lattice& L = this->getLattice();
  SymOpVector::const_iterator op = msymops.begin();
  Atom a1 = a0;
  for (; op != msymops.end(); ++op) {
    // positions and Uij-s are actually fractional here
    a1.xyz_cartn = R3::mxvecproduct(op->R, a0.xyz_cartn);
    a1.xyz_cartn += op->t;
    // check if a1 is a duplicate of an existing symmetry site
    int ieq = this->findEqualPosition(eqsites, a1);
    if (ieq < 0) {
      // a1 is a new symmetry site
      R3::Matrix utmp = R3::prod(a0.uij_cartn, R3::trans(op->R));
      a1.uij_cartn = R3::prod(op->R, utmp);
      eqsites.push_back(a1);
      eqsumpos.push_back(R3::zerovector);
      eqduplicity.push_back(0);
      ieq = eqsites.size() - 1;
    }
    eqsumpos[ieq] += L.ucvFractional(a1.xyz_cartn);
    eqduplicity[ieq] += 1;
  }
  // assume P1 if symmetry operations were not defined
  if (msymops.empty()) {
    assert(eqsites.empty());
    assert(eqsumpos.empty());
    assert(eqduplicity.empty());
    eqsites.push_back(a0);
    eqsumpos.push_back(a0.xyz_cartn);
    eqduplicity.push_back(1);
  }
  // calculate mean values from equivalent sites and adjust any roundoffs
  assert(eqsites.size() == eqduplicity.size());
  assert(eqsites.size() == eqsumpos.size());
  for (auto&& [atom, sumpos, duplicity] :
       std::views::zip(eqsites, eqsumpos, eqduplicity)) {
    atom.xyz_cartn = sumpos / duplicity;
  }
  return eqsites;
}

void CrystalStructureAdapter::updateSymmetryPositions() const {
  // Expand only the sites whose atoms changed, or all of them after a change
  // of the lattice or a reset of msymmetry_cached.
  const int cntsites = this->countSites();
  const bool keepsame = this->isSymmetryCached() &&
                        msymsource.size() == msymatoms.size() &&
                        sameLatticeBits(msymlattice, this->getLattice());
  msymatoms.resize(cntsites);
  if (!keepsame) msymsource.assign(cntsites, Atom());
  for (int i = 0; i < cntsites; ++i) {
    const Atom& a = (*this)[i];
    if (keepsame && sameAtomBits(msymsource[i], a)) continue;
    // expand the atom in lattice coordinates
    Atom lca = a;
    this->toFractional(lca);
    msymatoms[i] = this->expandLatticeAtom(lca);
    for (Atom& ai : msymatoms[i]) {
      this->toCartesian(ai);
      // Isotropic U stays scalar even when the metric changes at fixed
      // symmetry.
      if (!a.anisotropy) ai.uij_cartn = a.uij_cartn;
    }
    msymsource[i] = a;
  }
  msymlattice = this->getLattice();
  msymmetry_cached = true;
}

// Private Methods -----------------------------------------------------------

int CrystalStructureAdapter::findEqualPosition(const AtomVector& eqsites,
                                               const Atom& a0) const {
  const double symeps = this->getSymmetryPrecision();
  const Lattice& L = this->getLattice();
  // Over a distance d a fractional coordinate changes by at most d times its
  // reciprocal vector length.  Twice that bound skips most sites early.
  const double xtol = 2 * symeps * L.ar();
  const double ytol = 2 * symeps * L.br();
  R3::Vector dxyz;
  const_iterator ai = eqsites.begin();
  for (; ai != eqsites.end(); ++ai) {
    dxyz[0] = ai->xyz_cartn[0] - a0.xyz_cartn[0];
    dxyz[0] -= round(dxyz[0]);
    if (fabs(dxyz[0]) > xtol) continue;
    dxyz[1] = ai->xyz_cartn[1] - a0.xyz_cartn[1];
    dxyz[1] -= round(dxyz[1]);
    if (fabs(dxyz[1]) > ytol) continue;
    dxyz[2] = ai->xyz_cartn[2] - a0.xyz_cartn[2];
    dxyz[2] -= round(dxyz[2]);
    if (L.norm(dxyz) <= symeps) return (ai - eqsites.begin());
  }
  return -1;
}

bool CrystalStructureAdapter::isSymmetryCached() const {
  msymmetry_cached =
    msymmetry_cached && (int(msymatoms.size()) == this->countSites());
  return msymmetry_cached;
}

bool CrystalStructureAdapter::isSiteSymmetryUpToDate(int idx) const {
  // Changes of the symmetry operations or precision reset msymmetry_cached,
  // so only the atom and the lattice need a check.
  return this->isSymmetryCached() && msymsource.size() == msymatoms.size() &&
         sameLatticeBits(msymlattice, this->getLattice()) &&
         sameAtomBits(msymsource[idx], (*this)[idx]);
}

bool CrystalStructureAdapter::isSymmetryUpToDate() const {
  return this->isSymmetryCached() && msymsource.size() == msymatoms.size() &&
         sameLatticeBits(msymlattice, this->getLattice()) &&
         std::equal(this->begin(), this->end(), msymsource.begin(),
                    sameAtomBits);
}

const std::vector<CrystalStructureAdapter::AtomVector>&
CrystalStructureAdapter::symmetryAtoms() const {
  const std::lock_guard<std::mutex> lock(symmetryCacheMutex());
  if (!this->isSymmetryUpToDate()) this->updateSymmetryPositions();
  return msymatoms;
}

// Comparison functions ------------------------------------------------------

bool operator==(const CrystalStructureAdapter& stru0,
                const CrystalStructureAdapter& stru1) {
  const PeriodicStructureAdapter& pstru0 = stru0;
  const PeriodicStructureAdapter& pstru1 = stru1;
  bool rv = (&stru0 == &stru1) ||
            ((pstru0 == pstru1) && (stru0.msymops == stru1.msymops));
  return rv;
}

bool operator!=(const CrystalStructureAdapter& stru0,
                const CrystalStructureAdapter& stru1) {
  return !(stru0 == stru1);
}

//////////////////////////////////////////////////////////////////////////////
// class CrystalStructureBondGenerator
//////////////////////////////////////////////////////////////////////////////

// Constructor ---------------------------------------------------------------

// The positions of site1 are its symmetry equivalent atoms.  They are the
// outer loop of the bond order, see PeriodicStructureBondGenerator.

CrystalStructureBondGenerator::CrystalStructureBondGenerator(
  StructureAdapterConstPtr adpt)
    : PeriodicStructureBondGenerator(adpt, BondOrder::PositionFirst) {
  const CrystalStructureAdapter* cstru =
    dynamic_cast<const CrystalStructureAdapter*>(adpt.get());
  if (!cstru) {
    throw invalid_argument(
      "CrystalStructureBondGenerator requires a CrystalStructureAdapter.");
  }
  // Copy the symmetry positions and displacements, the adapter replaces
  // them whenever it expands the symmetry again.
  const vector<CrystalStructureAdapter::AtomVector>& symatoms =
    cstru->symmetryAtoms();
  for (int i = 0; i < int(symatoms.size()); ++i) {
    for (const Atom& a : symatoms[i]) {
      this->addPosition(i, a.xyz_cartn);
      mcelluij.push_back(a.uij_cartn);
    }
  }
}

// Public Methods ------------------------------------------------------------

const R3::Matrix& CrystalStructureBondGenerator::Ucartesian1() const {
  if (mcelluij.empty()) return R3::zeromatrix();
  return mcelluij[mcellindex];
}

}  // namespace srreal
}  // namespace diffpy

// Serialization -------------------------------------------------------------

DIFFPY_INSTANTIATE_SERIALIZATION(diffpy::srreal::CrystalStructureAdapter)
BOOST_CLASS_EXPORT_IMPLEMENT(diffpy::srreal::CrystalStructureAdapter)

// End of file
