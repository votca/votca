
/*
 * Copyright 2009-2023 The VOTCA Development Team
 * (http://www.votca.org)
 *
 * Licensed under the Apache License, Version 2.0 (the "License")
 *
 * You may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 * http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 *
 */

#pragma once
#ifndef VOTCA_XTP_ORBITALS_H
#define VOTCA_XTP_ORBITALS_H

// VOTCA includes
#include <votca/tools/globals.h>
#include <votca/tools/property.h>

// Local VOTCA includes
#include "aobasis.h"
#include "checkpoint.h"
#include "classicalsegment.h"
#include "eigen.h"
#include "qmmolecule.h"
#include "qmstate.h"

namespace votca {
namespace xtp {

/**
 * \brief Container for molecular orbitals and derived one-particle data.
 *
 * Besides orbital energies and coefficients, the class stores basis-set
 * metadata, electron counts, spin information, excited-state amplitudes, and
 * helpers for building AO-basis density matrices from the stored states.
 */
class Orbitals {
 public:
  /// Construct an empty orbital container with default metadata.
  Orbitals();

  /// Report whether a DFT AO basis has already been attached.
  bool hasBasisSetSize() const {
    return (dftbasis_.AOBasisSize() > 0) ? true : false;
  }

  /// Store molecular orbitals obtained from an embedding calculation.
  void setEmbeddedMOs(tools::EigenSystem &system) { mos_embedding_ = system; }

  /// Return molecular orbitals obtained from an embedding calculation.
  const tools::EigenSystem &getEmbeddedMOs() const { return mos_embedding_; }

  /// Store truncated active-region orbitals expanded back to the full AO basis.
  void setTruncMOsFullBasis(const Eigen::MatrixXd &expandedMOs) {
    expandedMOs_ = expandedMOs;
  }

  /// Return truncated active-region orbitals represented in the full AO basis.
  const Eigen::MatrixXd getTruncMOsFullBasis() const { return expandedMOs_; }

  /// Return the number of AO basis functions in the DFT basis.
  Index getBasisSetSize() const { return dftbasis_.AOBasisSize(); }

  /// Return the alpha-spin LUMO index inferred from the stored electron counts.
  Index getLumoAlpha() const {
    if (number_alpha_electrons_ > 0) {
      return number_alpha_electrons_;
    }
    return occupied_levels_;
  }

  /// Return the alpha-spin HOMO index.
  Index getHomoAlpha() const { return getLumoAlpha() - 1; }

  /// Return the beta-spin LUMO index, including legacy restricted closed-shell
  /// fallback logic.
  Index getLumoBeta() const {
    if (number_beta_electrons_ > 0) {
      return number_beta_electrons_;
    }

    // Legacy restricted closed-shell fallback
    if (!hasUnrestrictedOrbitals() && total_spin_ == 1) {
      return occupied_levels_;
    }

    return occupied_levels_beta_;
  }

  /// Return the beta-spin HOMO index.
  Index getHomoBeta() const { return getLumoBeta() - 1; }

  // Current generic convention: use alpha frontier orbitals
  /// Return the default LUMO index used by spin-agnostic callers.
  Index getLumo() const { return getLumoAlpha(); }
  /// Return the default HOMO index used by spin-agnostic callers.
  Index getHomo() const { return getHomoAlpha(); }

  // access to DFT number of levels, new, tested
  /// Report whether the number of occupied spatial orbitals has been set.
  bool hasNumberOfLevels() const {
    return ((occupied_levels_ > 0) ? true : false);
  }
  /// Report whether the beta-spin occupied-orbital count has been set
  /// explicitly.
  bool hasNumberOfLevelsBeta() const {
    return ((occupied_levels_beta_ > 0) ? true : false);
  }

  /// Store the number of occupied spatial orbitals and update closed-shell
  /// electron counts when applicable.
  void setNumberOfOccupiedLevels(Index occupied_levels) {
    occupied_levels_ = occupied_levels;

    // Backward compatibility for legacy restricted/singlet workflows:
    // many callers only set occupied_levels_ and expect a closed-shell density.
    if (!hasUnrestrictedOrbitals() && total_spin_ == 1) {
      number_alpha_electrons_ = occupied_levels;
      number_beta_electrons_ = occupied_levels;
    }
  }

  /// Store the number of occupied beta-spin orbitals.
  void setNumberOfOccupiedLevelsBeta(Index occupied_levels_beta) {
    occupied_levels_beta_ = occupied_levels_beta;
  }

  /// Store the total number of alpha electrons.
  void setNumberOfAlphaElectrons(Index electrons) {
    number_alpha_electrons_ = electrons;
  }

  /// Store the total number of beta electrons.
  void setNumberOfBetaElectrons(Index electrons) {
    number_beta_electrons_ = electrons;
  }

  // access to DFT number of electrons, new, tested
  /// Report whether the alpha-electron count has been set explicitly.
  bool hasNumberOfAlphaElectrons() const {
    return (number_alpha_electrons_ > 0) ? true : false;
  }
  /// Report whether the beta-electron count has been set explicitly.
  bool hasNumberOfBetaElectrons() const {
    return (number_beta_electrons_ > 0) ? true : false;
  }

  /// Return the stored number of alpha electrons.
  Index getNumberOfAlphaElectrons() const { return number_alpha_electrons_; };
  /// Return the stored number of beta electrons.
  Index getNumberOfBetaElectrons() const { return number_beta_electrons_; };

  /// Report whether an effective core potential label has been stored.
  bool hasECPName() const { return (ECP_ != "") ? true : false; }

  /// Return the effective core potential label.
  const std::string &getECPName() const { return ECP_; };

  /// Store the effective core potential label.
  void setECPName(const std::string &ECP) { ECP_ = ECP; };

  // access to QM package name, new, tested

  /// Report whether the originating QM package name has been stored.
  bool hasQMpackage() const { return (!qm_package_.empty()); }

  /// Return the stored QM package name.
  const std::string &getQMpackage() const { return qm_package_; }

  /// Store the name of the QM package that produced these orbitals.
  void setQMpackage(const std::string &qmpackage) { qm_package_ = qmpackage; }

  // access to DFT molecular orbital energies, new, tested
  /// Report whether alpha/restricted molecular orbitals are available.
  bool hasMOs() const { return (mos_.eigenvalues().size() > 0) ? true : false; }
  /// Report whether beta-spin molecular orbitals are available.
  bool hasBetaMOs() const {
    return (mos_beta_.eigenvalues().size() > 0) ? true : false;
  }

  /// Return read-only access to alpha/restricted molecular orbitals.
  const tools::EigenSystem &MOs() const { return mos_; }
  /// Return writable access to alpha/restricted molecular orbitals.
  tools::EigenSystem &MOs() { return mos_; }

  /// Return the stored fractional occupation matrix.
  const Eigen::MatrixXd &Occupations() const { return occupations_; }
  /// Return writable access to the fractional occupation matrix.
  Eigen::MatrixXd &Occupations() { return occupations_; }

  /// Return read-only access to beta-spin molecular orbitals.
  const tools::EigenSystem &MOs_beta() const { return mos_beta_; }
  /// Return writable access to beta-spin molecular orbitals.
  tools::EigenSystem &MOs_beta() { return mos_beta_; }

  // determine (pseudo-)degeneracy of a DFT molecular orbital
  /// Return all orbitals whose energies are degenerate with the requested level
  /// within a tolerance.
  std::vector<Index> CheckDegeneracy(Index level,
                                     double energy_difference) const;

  /// Return the number of states available for the requested state family.
  Index NumberofStates(QMStateType type) const {
    switch (type.Type()) {
      case QMStateType::Singlet:
        return Index(BSE_singlet_.eigenvalues().size());
        break;
      case QMStateType::Triplet:
        return Index(BSE_triplet_.eigenvalues().size());
        break;
      case QMStateType::KSstate:
        return Index(mos_.eigenvalues().size());
        break;
      case QMStateType::PQPstate:
        return Index(QPpert_energies_.size());
        break;
      case QMStateType::DQPstate:
        return Index(QPdiag_.eigenvalues().size());
        break;
      case QMStateType::ExcitonUKS:
        return Index(BSE_uks_.eigenvalues().size());
        break;
      default:
        return 1;
        break;
    }
  }

  /// Store the calculation-type tag used by downstream workflows.
  void setCalculationType(std::string CalcType) { CalcType_ = CalcType; }
  /// Return the stored calculation-type tag.
  std::string getCalculationType() const { return CalcType_; }

  /// Store the total charge and spin multiplicity associated with the orbital
  /// set.
  void setChargeAndSpin(Index charge, Index spin) {
    total_charge_ = charge;
    total_spin_ = spin;
  }

  /// Return the stored spin multiplicity.
  Index getSpin() const { return total_spin_; }
  /// Return the stored total charge.
  Index getCharge() const { return total_charge_; }
  /// Report whether the stored state corresponds to an open-shell system.
  bool isOpenShell() const { return (total_spin_ > 1) ? true : false; }

  /// Report whether a molecular geometry has been stored.
  bool hasQMAtoms() const { return (atoms_.size() > 0) ? true : false; }

  /// Return read-only access to the molecular geometry.
  const QMMolecule &QMAtoms() const { return atoms_; }

  /// Return writable access to the molecular geometry.
  QMMolecule &QMAtoms() { return atoms_; }

  /// Update one atomic position and keep attached AO basis shells synchronized.
  void updateAtomPostion(Index atom_index, Eigen::Vector3d new_position) {
    this->QMAtoms()[atom_index].setPos(new_position);
    dftbasis_.UpdateShellPositions(this->QMAtoms());
    auxbasis_.UpdateShellPositions(this->QMAtoms());
  }

  /// Store the exchange-correlation functional label associated with the
  /// orbitals.
  void setXCFunctionalName(std::string functionalname) {
    functionalname_ = functionalname;
  }
  /// Return the exchange-correlation functional label.
  const std::string &getXCFunctionalName() const { return functionalname_; }

  /// Store the numerical XC grid quality label.
  void setXCGrid(std::string grid) { grid_quality_ = grid; }
  /// Return the numerical XC grid quality label.
  const std::string &getXCGrid() const { return grid_quality_; }

  // access to QM total energy, new, tested
  /// Report whether a total electronic energy has been stored.
  bool hasQMEnergy() const { return (qm_energy_ != 0.0) ? true : false; }

  /// Return the stored total DFT energy.
  double getDFTTotalEnergy() const { return qm_energy_; }

  /// Store the total DFT energy.
  void setQMEnergy(double qmenergy) { qm_energy_ = qmenergy; }

  // access to nuclear forces (gradient of total energy w.r.t. nuclear
  // coordinates), Natoms x 3, atomic units (Hartree/Bohr), consistent
  // with QMAtom::pos_ being stored in Bohr.
  /// Report whether nuclear forces have been stored.
  bool hasForces() const { return forces_.rows() > 0; }

  /// Static dipole polarizability tensor of the ground state (a.u.), if
  /// computed (xtpdft option polarizability).
  bool hasPolarizability() const { return polarizability_.size() == 9; }
  Eigen::Matrix3d getPolarizability() const {
    if (!hasPolarizability()) {
      throw std::runtime_error("Orbitals: no polarizability stored");
    }
    return polarizability_;
  }
  void setPolarizability(const Eigen::Matrix3d &alpha) {
    polarizability_ = alpha;
  }
  void clearPolarizability() { polarizability_.resize(0, 0); }

  /// Linear-response TDDFT excitations (task tddft), kept apart from the
  /// BSE data: singlets/triplets of a closed shell or the excitations of an
  /// unrestricted reference, in the product space vmin..homo x lumo..cmax
  /// of the DFT orbitals (layout of the BSE vectors), with the transition
  /// dipoles of the singlets or of the unrestricted excitations.
  struct TDDFTData {
    tools::EigenSystem singlets;
    tools::EigenSystem triplets;
    tools::EigenSystem uks;
    std::vector<Eigen::Vector3d> transition_dipoles;
    Index vmin = 0;
    Index cmax = -1;
    bool tda = false;
    std::string functional;
    std::string auxbasis;
    std::string grid;
    bool empty() const {
      return singlets.eigenvalues().size() == 0 &&
             triplets.eigenvalues().size() == 0 &&
             uks.eigenvalues().size() == 0;
    }
  };
  bool hasTDDFT() const { return !tddft_.empty(); }
  const TDDFTData &TDDFT() const { return tddft_; }
  TDDFTData &TDDFT() { return tddft_; }
  void clearTDDFT() { tddft_ = TDDFTData(); }
  /// A copy whose BSE slots hold the TDDFT excitations (window, TDA flag,
  /// transition dipoles, the DFT orbitals as BSE orbitals, no dynamical
  /// screening), so that analysis code written for BSE states (spectra,
  /// densities, NTOs, exciton dipoles) works on the TDDFT states. Throws if
  /// there are none.
  Orbitals TDDFTView() const;

  /// Return the stored nuclear forces (Natoms x 3, Hartree/Bohr).
  const Eigen::MatrixXd &getForces() const { return forces_; }

  /// Store nuclear forces (Natoms x 3, Hartree/Bohr). Caller is
  /// responsible for the sign convention (dE/dR vs -dE/dR); this class
  /// stores whatever is passed in without reinterpreting it.
  void setForces(const Eigen::MatrixXd &forces) { forces_ = forces; }

  /// Analytic nuclear forces -dE/dR of one excited state (Natoms x 3,
  /// Hartree/Bohr; ground-state forces minus the gradient of the excitation
  /// energy), and that state (QMState string, e.g. "s1").
  bool hasExcitedStateForces() const { return excited_forces_.rows() > 0; }
  const Eigen::MatrixXd &getExcitedStateForces() const {
    return excited_forces_;
  }
  const std::string &getExcitedStateForcesState() const {
    return excited_forces_state_;
  }
  void setExcitedStateForces(const Eigen::MatrixXd &forces,
                             const std::string &state) {
    excited_forces_ = forces;
    excited_forces_state_ = state;
  }

  /// Analytic nuclear gradients dE_p/dR of quasiparticle energies
  /// (Hartree/Bohr): block l of Natoms rows belongs to the level
  /// getQPGradientLevels()[l] (absolute MO index).
  bool hasQPGradients() const { return qp_gradients_.rows() > 0; }
  const Eigen::MatrixXd &getQPGradients() const { return qp_gradients_; }
  const std::vector<Index> &getQPGradientLevels() const {
    return qp_gradient_levels_;
  }
  void setQPGradients(const Eigen::MatrixXd &gradients,
                      const std::vector<Index> &levels) {
    qp_gradients_ = gradients;
    qp_gradient_levels_ = levels;
  }
  /// UKS: the levels above are alpha levels, these the beta ones (same
  /// layout); empty for RKS.
  bool hasQPGradientsBeta() const { return qp_gradients_beta_.rows() > 0; }
  const Eigen::MatrixXd &getQPGradientsBeta() const {
    return qp_gradients_beta_;
  }
  const std::vector<Index> &getQPGradientLevelsBeta() const {
    return qp_gradient_levels_beta_;
  }
  void setQPGradientsBeta(const Eigen::MatrixXd &gradients,
                          const std::vector<Index> &levels) {
    qp_gradients_beta_ = gradients;
    qp_gradient_levels_beta_ = levels;
  }

  /// Forces (Hartree/Bohr, -dE/dR) on the external sites of an embedded
  /// run (e.g. dftgwbse mpsfile), one row per site in the order of the
  /// sites, at frozen moments: ground state and the state of
  /// getExcitedStateForcesState().
  bool hasSiteForces() const { return site_forces_.rows() > 0; }
  const Eigen::MatrixXd &getSiteForces() const { return site_forces_; }
  void setSiteForces(const Eigen::MatrixXd &forces) { site_forces_ = forces; }
  bool hasExcitedStateSiteForces() const {
    return excited_site_forces_.rows() > 0;
  }
  const Eigen::MatrixXd &getExcitedStateSiteForces() const {
    return excited_site_forces_;
  }
  void setExcitedStateSiteForces(const Eigen::MatrixXd &forces) {
    excited_site_forces_ = forces;
  }

  /// Relaxed density matrix (AO, total) of one state, e.g. from dftgwbse
  /// relaxed_density (DFTEngine::RelaxedDensityMatrix): orbital relaxation
  /// and, where covered, the response of the QP corrections included.
  bool hasRelaxedDensity() const { return relaxed_density_.rows() > 0; }
  const Eigen::MatrixXd &getRelaxedDensity() const { return relaxed_density_; }
  const std::string &getRelaxedDensityState() const {
    return relaxed_density_state_;
  }
  void setRelaxedDensity(const Eigen::MatrixXd &density,
                         const std::string &state) {
    relaxed_density_ = density;
    relaxed_density_state_ = state;
  }

  // access to DFT basis set name
  /// Report whether a DFT basis-set name has been stored.
  bool hasDFTbasisName() const {
    return (!dftbasis_.Name().empty()) ? true : false;
  }

  /// Return the DFT basis-set name.
  const std::string &getDFTbasisName() const { return dftbasis_.Name(); }

  /// Build and attach the DFT AO basis from the stored molecular geometry.
  void SetupDftBasis(std::string basis_name);

  /// Build and attach the auxiliary AO basis from the stored molecular
  /// geometry.
  void SetupAuxBasis(std::string aux_basis_name);

  /// Return the DFT AO basis, throwing if it has not been initialized.
  const AOBasis &getDftBasis() const {
    if (dftbasis_.AOBasisSize() == 0) {
      throw std::runtime_error(
          "Requested the DFT basis, but no basis is present. Make sure "
          "SetupDftBasis is called.");
    } else {
      return dftbasis_;
    }
  }

  /// Return the auxiliary AO basis, throwing if it has not been initialized.
  const AOBasis &getAuxBasis() const {
    if (auxbasis_.AOBasisSize() == 0) {
      throw std::runtime_error(
          "Requested the Aux basis, but no basis is present. Make sure "
          "SetupAuxBasis is called.");
    } else {
      return auxbasis_;
    }
  }

  /*
   * ======= GW-BSE related functions =======
   */

  // access to auxiliary basis set name

  /// Report whether an auxiliary basis-set name has been stored.
  bool hasAuxbasisName() const {
    return (!auxbasis_.Name().empty()) ? true : false;
  }

  /// Return the auxiliary basis-set name.
  const std::string getAuxbasisName() const { return auxbasis_.Name(); }

  // access to list of indices used in GWA

  /// Report whether the GW quasiparticle window has been defined.
  bool hasGWAindices() const { return (qpmax_ > 0) ? true : false; }

  /// Store the orbital window used in GW calculations.
  void setGWindices(Index qpmin, Index qpmax) {
    qpmin_ = qpmin;
    qpmax_ = qpmax;
  }

  /// Return the lower GW orbital index.
  Index getGWAmin() const { return qpmin_; }

  /// Return the upper GW orbital index.
  Index getGWAmax() const { return qpmax_; }

  // access to list of indices used in RPA

  /// Report whether the RPA window has been defined.
  bool hasRPAindices() const { return (rpamax_ > 0) ? true : false; }

  /// Store the orbital window used in RPA calculations.
  void setRPAindices(Index rpamin, Index rpamax) {
    rpamin_ = rpamin;
    rpamax_ = rpamax;
  }

  /// Return the lower RPA orbital index.
  Index getRPAmin() const { return rpamin_; }

  /// Return the upper RPA orbital index.
  Index getRPAmax() const { return rpamax_; }

  // access to list of indices used in BSE

  /// Enable or disable the Tamm-Dancoff approximation flag.
  void setTDAApprox(bool usedTDA) { useTDA_ = usedTDA; }
  /// Return whether the Tamm-Dancoff approximation is enabled.
  bool getTDAApprox() const { return useTDA_; }

  /// Report whether the BSE valence/conduction window has been defined.
  bool hasBSEindices() const { return (bse_cmax_ > 0) ? true : false; }

  /// Define the BSE excitation window from a valence lower bound and conduction
  /// upper bound.
  void setBSEindices(Index vmin, Index cmax) {
    bse_vmin_ = vmin;
    bse_vmax_ = getHomo();
    bse_cmin_ = getLumo();
    bse_cmax_ = cmax;
    bse_vtotal_ = bse_vmax_ - bse_vmin_ + 1;
    bse_ctotal_ = bse_cmax_ - bse_cmin_ + 1;
    bse_size_ = bse_vtotal_ * bse_ctotal_;
    return;
  }

  /// Return the lowest valence orbital included in BSE.
  Index getBSEvmin() const { return bse_vmin_; }

  /// Return the highest valence orbital included in BSE.
  Index getBSEvmax() const { return bse_vmax_; }

  /// Return the lowest conduction orbital included in BSE.
  Index getBSEcmin() const { return bse_cmin_; }

  /// Return the highest conduction orbital included in BSE.
  Index getBSEcmax() const { return bse_cmax_; }

  /// Return the fraction of exact exchange associated with the functional.
  double getScaHFX() const { return ScaHFX_; }

  /// Store the fraction of exact exchange associated with the functional.
  void setScaHFX(double ScaHFX) { ScaHFX_ = ScaHFX; }

  // access to perturbative QP energies
  /// Report whether RPA input energies are available.
  bool hasRPAInputEnergies() const { return (rpa_inputenergies_.size() > 0); }

  /// Return read-only access to the RPA input energies.
  const Eigen::VectorXd &RPAInputEnergies() const { return rpa_inputenergies_; }

  /// Return writable access to the RPA input energies.
  Eigen::VectorXd &RPAInputEnergies() { return rpa_inputenergies_; }

  // access to RPA input energies energies
  /// Report whether perturbative quasiparticle energies are available.
  bool hasQPpert() const {
    return (QPpert_energies_.size() > 0) ? true : false;
  }

  /// Return read-only access to perturbative quasiparticle energies.
  const Eigen::VectorXd &QPpertEnergies() const { return QPpert_energies_; }

  /// Return writable access to perturbative quasiparticle energies.
  Eigen::VectorXd &QPpertEnergies() { return QPpert_energies_; }

  // access to diagonalized QP energies and wavefunctions

  /// Report whether diagonalized quasiparticle energies and orbitals are
  /// available.
  bool hasQPdiag() const {
    return (QPdiag_.eigenvalues().size() > 0) ? true : false;
  }
  /// Return read-only access to the diagonalized quasiparticle representation.
  const tools::EigenSystem &QPdiag() const { return QPdiag_; }
  /// Return writable access to the diagonalized quasiparticle representation.
  tools::EigenSystem &QPdiag() { return QPdiag_; }

  /// MO coefficients of the orbitals the BSE vectors refer to: the DFT MOs,
  /// after QSGW with the GW window rotated to the QSGW orbitals,
  /// C_qp = C_dft U with U = QPdiag().eigenvectors().
  Eigen::MatrixXd BSEOrbitals() const;
  /// UKS: the orbitals of each spin the BSE was solved in, as BSEOrbitals
  /// (QSGW: the window rotated with QPdiagAlpha/Beta eigenvectors).
  Eigen::MatrixXd BSEOrbitalsAlpha() const;
  Eigen::MatrixXd BSEOrbitalsBeta() const;

  /// Report whether triplet BSE eigenpairs are available.
  bool hasBSETriplets() const {
    return (BSE_triplet_.eigenvectors().cols() > 0) ? true : false;
  }

  /// Return read-only access to triplet BSE eigenpairs.
  const tools::EigenSystem &BSETriplets() const { return BSE_triplet_; }

  /// Return writable access to triplet BSE eigenpairs.
  tools::EigenSystem &BSETriplets() { return BSE_triplet_; }

  // access to singlet energies and wave function coefficients

  /// Report whether singlet BSE eigenpairs are available.
  bool hasBSESinglets() const {
    return (BSE_singlet_.eigenvectors().cols() > 0) ? true : false;
  }

  /// Return read-only access to singlet BSE eigenpairs.
  const tools::EigenSystem &BSESinglets() const { return BSE_singlet_; }

  /// Return writable access to singlet BSE eigenpairs.
  tools::EigenSystem &BSESinglets() { return BSE_singlet_; }

  // access to BSE energies with dynamical screening
  /// Report whether dynamically screened singlet BSE energies are available.
  bool hasBSESinglets_dynamic() const {
    return (BSE_singlet_energies_dynamic_.size() > 0) ? true : false;
  }

  /// Return dynamically screened singlet BSE energies.
  const Eigen::VectorXd &BSESinglets_dynamic() const {
    return BSE_singlet_energies_dynamic_;
  }

  /// Return writable access to dynamically screened singlet BSE energies.
  Eigen::VectorXd &BSESinglets_dynamic() {
    return BSE_singlet_energies_dynamic_;
  }

  /// Report whether dynamically screened triplet BSE energies are available.
  bool hasBSETriplets_dynamic() const {
    return (BSE_triplet_energies_dynamic_.size() > 0) ? true : false;
  }

  /// Return dynamically screened triplet BSE energies.
  const Eigen::VectorXd &BSETriplets_dynamic() const {
    return BSE_triplet_energies_dynamic_;
  }

  /// Return writable access to dynamically screened triplet BSE energies.
  Eigen::VectorXd &BSETriplets_dynamic() {
    return BSE_triplet_energies_dynamic_;
  }

  /// Convergence of the perturbative dynamical screening per state: the
  /// last energy update |dE| (Hartree; converged if below dyn_screen_tol)
  /// and the number of iterations done. Empty if not computed.
  Eigen::VectorXd &BSESinglets_dynamic_change() {
    return BSE_singlet_dynamic_change_;
  }
  const Eigen::VectorXd &BSESinglets_dynamic_change() const {
    return BSE_singlet_dynamic_change_;
  }
  Eigen::VectorXd &BSETriplets_dynamic_change() {
    return BSE_triplet_dynamic_change_;
  }
  const Eigen::VectorXd &BSETriplets_dynamic_change() const {
    return BSE_triplet_dynamic_change_;
  }
  Eigen::VectorXd &BSESinglets_dynamic_iterations() {
    return BSE_singlet_dynamic_iterations_;
  }
  const Eigen::VectorXd &BSESinglets_dynamic_iterations() const {
    return BSE_singlet_dynamic_iterations_;
  }
  Eigen::VectorXd &BSETriplets_dynamic_iterations() {
    return BSE_triplet_dynamic_iterations_;
  }
  const Eigen::VectorXd &BSETriplets_dynamic_iterations() const {
    return BSE_triplet_dynamic_iterations_;
  }

  // access to transition dipole moments

  /// Report whether transition dipole moments have been computed.
  bool hasTransitionDipoles() const {
    return (transition_dipoles_.size() > 0) ? true : false;
  }

  /// Return the stored transition dipole moments.
  const std::vector<Eigen::Vector3d> &TransitionDipoles() const {
    return transition_dipoles_;
  }

  /// Compute oscillator strengths from the stored excitation energies and
  /// transition dipoles for the default restricted singlet BSE case.
  Eigen::VectorXd Oscillatorstrengths() const;

  /// Compute oscillator strengths for a specific excitation family.
  Eigen::VectorXd Oscillatorstrengths(const QMStateType &type) const;

  /// Compute the electronic dipole moment associated with a state density.
  Eigen::Vector3d CalcElDipole(const QMState &state) const;

  // Calculates full electron density for state or transition density, if you
  // want to calculate only the density contribution of hole or electron use
  // DensityMatrixExcitedState
  /// Build the full AO density matrix for an excited or transition state
  /// including the ground-state part.
  Eigen::MatrixXd DensityMatrixFull(const QMState &state) const;
  /// Build the excited- or transition-state density contribution without the
  /// ground-state density.
  Eigen::MatrixXd DensityMatrixWithoutGS(const QMState &state) const;

  // functions for calculating density matrices
  /// Build the ground-state AO density matrix from the stored orbitals.
  Eigen::MatrixXd DensityMatrixGroundState() const;
  /// Build separate hole and electron AO densities for an excited state.
  std::array<Eigen::MatrixXd, 2> DensityMatrixExcitedState(
      const QMState &state) const;
  /// Build the AO density matrix for a quasiparticle state.
  Eigen::MatrixXd DensityMatrixQuasiParticle(const QMState &state) const;
  /// Build the AO density matrix for a single KS orbital state.
  Eigen::MatrixXd DensityMatrixKSstate(const QMState &state) const;
  /// Transform quasiparticle amplitudes into the AO representation.
  Eigen::MatrixXd CalculateQParticleAORepresentation() const;
  /// Return the absolute total energy of the requested state in Hartree.
  double getTotalStateEnergy(const QMState &state) const;  // Hartree
  /// Return the excitation energy of the requested state in Hartree.
  double getExcitedStateEnergy(const QMState &state) const;  // Hartree

  /// Resort molecular orbitals and associated quantities by increasing orbital
  /// energy.
  void OrderMOsbyEnergy();

  /// OrderMOsbyEnergy for the alpha channel of unrestricted orbitals
  /// (OrderMOsbyEnergy only handles mos_, and SortEnergies throws for
  /// unrestricted orbitals). Used by PrepareDimerGuessMixedSpin.
  void OrderMOsbyEnergyAlpha();

  /// Same as OrderMOsbyEnergyAlpha, but for the BETA channel (mos_beta_).
  void OrderMOsbyEnergyBeta();

  /// Build a dimer starting guess by combining orbital information from two
  /// fragments.
  void PrepareDimerGuess(const Orbitals &orbitalsA, const Orbitals &orbitalsB);

  /// PrepareDimerGuess for monomers of arbitrary charge and spin,
  /// restricted or unrestricted (e.g. a neutral singlet donor and a charged
  /// doublet acceptor); PrepareDimerGuess throws for spin != 1 or
  /// unrestricted input and is kept unchanged for iqm.
  ///
  /// The dimer alpha and beta MO coefficients are built separately, block-
  /// diagonal from the monomers' alpha and beta blocks (a restricted
  /// monomer contributes the same block to both), so the dimer has the
  /// monomers' combined alpha/beta occupations and the charge/spin
  /// localization of the converged monomers.
  void PrepareDimerGuessMixedSpin(const Orbitals &orbitalsA,
                                  const Orbitals &orbitalsB);

  /// Compute transition dipoles for coupled excited states from the stored BSE
  /// data for the default restricted singlet BSE case.
  void CalcCoupledTransition_Dipoles();

  /// Compute transition dipoles for a specific excitation family.
  void CalcCoupledTransition_Dipoles(const QMStateType &type);

  /// Dipole matrix elements between the lowest nstates BSE excitons of one
  /// type (Singlet or Triplet for closed shells, ExcitonUKS for open
  /// shells: the expression below for each spin block with its own MOs,
  /// summed); nstates <= 0 or larger than the number stored takes all.
  ///
  /// Returns D_k (k = x, y, z), nstates x nstates, symmetric, in e*bohr:
  ///   D_k(i,j) = <S_i|d_k|S_j> - delta_ij <0|d_k|0>,  d = -r (length gauge).
  /// i != j: state-to-state transition dipoles (excited-state absorption,
  /// f_ij = 2/3 (Omega_j - Omega_i) |D(i,j)|^2); i == j: unrelaxed change of
  /// the electronic dipole moment on excitation (same as the dipole of
  /// DensityMatrixWithoutGS). Both are independent of the origin.
  ///
  /// With X (and Y for full BSE) as (v,c) matrices in the BSE orbitals:
  ///   <S_i|r|S_j> - delta_ij <0|r|0>
  ///     =   sum_cc' [X_i^T X_j + Y_i^T Y_j]_cc' <c|r|c'>
  ///       - sum_vv' [X_i X_j^T + Y_i Y_j^T]_vv' <v|r|v'>.
  /// Exact within the singles space for TDA; for full BSE the quasi-boson
  /// approximation (no X-Y cross terms; quadratic response would add
  /// further terms).
  std::array<Eigen::MatrixXd, 3> CalcExcitonTransitionDipoles(
      const QMStateType &type, Index nstates) const;

  /// <S^2> of the UKS reference determinant,
  ///   M(M+1) + N_beta - sum_{i occ alpha, j occ beta} |<i_alpha|j_beta>|^2.
  double GroundStateSpinSquared() const;

  /// <S^2> of the stored UKS excitons (ExcitonUKS). For an excitation
  /// sum Xa E^alpha + Xb E^beta acting on the reference (normalised):
  ///   <S^2> = <S^2>_0 - [Q_cc.(Xa^T Xa) - Q_vv.(Xa Xa^T)
  ///           + R_cc.(Xb^T Xb) - R_vv.(Xb Xb^T) + 2 Xa.(S_vv Xb S_cc^T)],
  /// S = C_alpha^T S_AO C_beta, Q = S[:,occ_b] S[:,occ_b]^T,
  /// R = S[occ_a,:]^T S[occ_a,:]; exact within the single excitations
  /// (TDA). For the full BSE the X part, renormalised, is used.
  Eigen::VectorXd ExcitonUKSSpinSquared() const;

  /// Write the orbital container to a checkpoint file on disk.
  void WriteToCpt(const std::string &filename) const;

  /// Read the orbital container from a checkpoint file on disk.
  void ReadFromCpt(const std::string &filename);

  /// Serialize the orbital container into an already-open checkpoint writer.
  void WriteToCpt(CheckpointWriter &w) const;
  /// Serialize the attached AO basis sets into an already-open checkpoint
  /// writer.
  void WriteBasisSetsToCpt(CheckpointWriter &w) const;
  /// Deserialize the orbital container from an already-open checkpoint reader.
  void ReadFromCpt(CheckpointReader &r);
  /// Deserialize attached AO basis sets from an already-open checkpoint reader.
  void ReadBasisSetsFromCpt(CheckpointReader &r);

  /// Return whether off-diagonal quasiparticle Hamiltonian elements should be
  /// used.
  bool GetFlagUseHqpOffdiag() const { return use_Hqp_offdiag_; };
  /// Set whether off-diagonal quasiparticle Hamiltonian elements should be
  /// used.
  void SetFlagUseHqpOffdiag(bool flag) { use_Hqp_offdiag_ = flag; };

  /// Returns true if QP data was obtained via QSGW (not perturbative GW).
  /// When true, BSE must be built in the QP basis using rotated MO coefficients
  /// C_qp = C_dft * U where U = QPdiag().eigenvectors().
  bool isQSGW() const { return is_qsgw_; };
  void setQSGW(bool flag) { is_qsgw_ = flag; };

  /// Return localized molecular orbitals, if available.
  const Eigen::MatrixXd &getLMOs() const { return lmos_; };
  /// Store localized molecular orbitals.
  void setLMOs(const Eigen::MatrixXd &matrix) { lmos_ = matrix; }

  /// Return the energies associated with localized molecular orbitals.
  const Eigen::VectorXd &getLMOs_energies() const { return lmos_energies_; };
  /// Store the energies associated with localized molecular orbitals.
  void setLMOs_energies(const Eigen::VectorXd &energies) {
    lmos_energies_ = energies;
  }

  /// Return the number of electrons assigned to the active region.
  Index getNumOfActiveElectrons() const { return active_electrons_; }
  /// Store the number of electrons assigned to the active region.
  void setNumofActiveElectrons(const Index active_electrons) {
    active_electrons_ = active_electrons;
  }

  /// Core levels (as GWBSE::CountCoreLevels counts them) of the atoms of the
  /// active region of a projection-based embedding; -1 if not set. The
  /// embedded active space holds only these cores, not those of all atoms.
  Index getActiveCoreLevels() const { return active_core_levels_; }
  void setActiveCoreLevels(Index n) { active_core_levels_ = n; }

  /// Return the inactive-region density matrix used in embedding workflows.
  const Eigen::MatrixXd &getInactiveDensity() const { return inactivedensity_; }
  /// Store the inactive-region density matrix used in embedding workflows.
  void setInactiveDensity(Eigen::MatrixXd inactivedensity) {
    inactivedensity_ = inactivedensity;
  }

  /************************************
   * Extensions spin DFT
   *************************************/
  /// Report whether separate beta-spin orbitals are present.
  bool hasUnrestrictedOrbitals() const { return hasBetaMOs(); }

  /// Report whether the orbitals represent a restricted open-shell reference.
  bool isRestrictedOpenShell() const {
    return total_spin_ > 1 && !hasUnrestrictedOrbitals();
  }

  /// Report whether the orbitals represent an unrestricted open-shell
  /// reference.
  bool isUnrestrictedOpenShell() const {
    return total_spin_ > 1 && hasUnrestrictedOrbitals();
  }
  /// Build separate alpha and beta ground-state density matrices from the
  /// stored orbitals.
  std::array<Eigen::MatrixXd, 2> DensityMatrixGroundStateSpinResolved() const;

  /************************************
   * Extensions spin GW
   *************************************/
  bool hasRPAInputEnergiesAlpha() const {
    return (rpa_inputenergies_alpha_.size() > 0);
  }
  bool hasRPAInputEnergiesBeta() const {
    return (rpa_inputenergies_beta_.size() > 0);
  }
  const Eigen::VectorXd &RPAInputEnergiesAlpha() const {
    return rpa_inputenergies_alpha_;
  }
  const Eigen::VectorXd &RPAInputEnergiesBeta() const {
    return rpa_inputenergies_beta_;
  }
  Eigen::VectorXd &RPAInputEnergiesAlpha() { return rpa_inputenergies_alpha_; }
  Eigen::VectorXd &RPAInputEnergiesBeta() { return rpa_inputenergies_beta_; }

  bool hasQPpertAlpha() const { return (QPpert_energies_alpha_.size() > 0); }
  bool hasQPpertBeta() const { return (QPpert_energies_beta_.size() > 0); }
  const Eigen::MatrixXd &QPpertEnergiesAlpha() const {
    return QPpert_energies_alpha_;
  }
  const Eigen::MatrixXd &QPpertEnergiesBeta() const {
    return QPpert_energies_beta_;
  }
  Eigen::MatrixXd &QPpertEnergiesAlpha() { return QPpert_energies_alpha_; }
  Eigen::MatrixXd &QPpertEnergiesBeta() { return QPpert_energies_beta_; }

  bool hasQPdiagAlpha() const {
    return (QPdiag_alpha_.eigenvalues().size() > 0);
  }
  bool hasQPdiagBeta() const { return (QPdiag_beta_.eigenvalues().size() > 0); }
  const tools::EigenSystem &QPdiagAlpha() const { return QPdiag_alpha_; }
  const tools::EigenSystem &QPdiagBeta() const { return QPdiag_beta_; }
  tools::EigenSystem &QPdiagAlpha() { return QPdiag_alpha_; }
  tools::EigenSystem &QPdiagBeta() { return QPdiag_beta_; }

  /**
   * EXTENSIONS SPIN BSE
   */
  bool hasBSEUKS() const {
    return (BSE_uks_.eigenvectors().cols() > 0) ? true : false;
  }
  const tools::EigenSystem &BSEUKS() const { return BSE_uks_; }
  tools::EigenSystem &BSEUKS() { return BSE_uks_; }

  bool hasBSEUKS_dynamic() const {
    return (BSE_uks_energies_dynamic_.size() > 0) ? true : false;
  }
  const Eigen::VectorXd &BSEUKS_dynamic() const {
    return BSE_uks_energies_dynamic_;
  }
  Eigen::VectorXd &BSEUKS_dynamic() { return BSE_uks_energies_dynamic_; }

 private:
  std::array<Eigen::MatrixXd, 3> CalcFreeTransition_Dipoles() const;

  // returns indeces of a re-sorted vector of energies from lowest to highest
  std::vector<Index> SortEnergies();

  // Same as SortEnergies, but for the ALPHA channel specifically -- unlike
  // SortEnergies (which throws for hasUnrestrictedOrbitals()==true), this
  // and SortEnergiesBeta below are meant to be called ON an unrestricted
  // system, one channel at a time. Used by OrderMOsbyEnergyAlpha.
  std::vector<Index> SortEnergiesAlpha();

  // Same as SortEnergiesAlpha, but sorting mos_beta_.eigenvalues() instead.
  // Used by OrderMOsbyEnergyBeta.
  std::vector<Index> SortEnergiesBeta();

  void WriteToCpt(CheckpointFile &f) const;

  void ReadFromCpt(CheckpointFile &f);
  Eigen::MatrixXd TransitionDensityMatrix(const QMState &state) const;
  std::array<Eigen::MatrixXd, 2> DensityMatrixExcitedState_R(
      const QMState &state) const;
  std::array<Eigen::MatrixXd, 2> DensityMatrixExcitedState_AR(
      const QMState &state) const;
  Eigen::MatrixXd CalcAuxMat_cc(const Eigen::VectorXd &coeffs) const;
  Eigen::MatrixXd CalcAuxMat_vv(const Eigen::VectorXd &coeffs) const;

  Index occupied_levels_ = 0;
  Index occupied_levels_beta_ = 0;
  Index number_alpha_electrons_ = 0;
  Index number_beta_electrons_ = 0;
  std::string ECP_ = "";
  bool useTDA_;

  std::string CalcType_ = "NoEmbedding";

  tools::EigenSystem mos_;
  tools::EigenSystem mos_beta_;
  Eigen::MatrixXd occupations_;

  tools::EigenSystem mos_embedding_;

  Eigen::MatrixXd lmos_;
  Eigen::VectorXd lmos_energies_;
  Index active_electrons_ = 0;
  Index active_core_levels_ = -1;
  Eigen::MatrixXd inactivedensity_;
  Eigen::MatrixXd expandedMOs_;

  QMMolecule atoms_;

  AOBasis dftbasis_;
  AOBasis auxbasis_;

  double qm_energy_ = 0;
  // Natoms x 3, Hartree/Bohr; empty (rows()==0) means "not computed",
  // matching the pattern of qm_energy_'s hasQMEnergy() check above but
  // via emptiness rather than a sentinel value, since 0.0 is a
  // legitimate force value on any individual component in a way it isn't
  // for a total energy.
  Eigen::MatrixXd forces_;
  Eigen::MatrixXd excited_forces_;
  std::string excited_forces_state_ = "";
  Eigen::MatrixXd qp_gradients_;
  std::vector<Index> qp_gradient_levels_;
  Eigen::MatrixXd qp_gradients_beta_;
  std::vector<Index> qp_gradient_levels_beta_;
  Eigen::MatrixXd relaxed_density_;
  Eigen::MatrixXd site_forces_;
  Eigen::MatrixXd excited_site_forces_;
  std::string relaxed_density_state_ = "";
  Eigen::MatrixXd polarizability_;  // 3x3 if set
  TDDFTData tddft_;

  Index total_charge_ = 0;
  Index total_spin_ = 1;

  // new variables for GW-BSE storage
  Index rpamin_ = 0;
  Index rpamax_ = 0;

  Index qpmin_ = 0;
  Index qpmax_ = 0;
  Index bse_vmin_ = 0;
  Index bse_vmax_ = 0;
  Index bse_cmin_ = 0;
  Index bse_cmax_ = 0;
  Index bse_size_ = 0;
  Index bse_vtotal_ = 0;
  Index bse_ctotal_ = 0;

  double ScaHFX_ = 0;

  std::string functionalname_ = "";
  std::string grid_quality_ = "";
  std::string qm_package_ = "";

  Eigen::VectorXd rpa_inputenergies_;
  // perturbative quasiparticle energies
  Eigen::VectorXd QPpert_energies_;

  // quasiparticle energies and coefficients after diagonalization
  tools::EigenSystem QPdiag_;

  tools::EigenSystem BSE_singlet_;
  std::vector<Eigen::Vector3d> transition_dipoles_;
  tools::EigenSystem BSE_triplet_;

  // singlet and triplet energies after perturbative dynamical screening
  Eigen::VectorXd BSE_singlet_energies_dynamic_;
  Eigen::VectorXd BSE_triplet_energies_dynamic_;
  Eigen::VectorXd BSE_singlet_dynamic_change_;
  Eigen::VectorXd BSE_triplet_dynamic_change_;
  Eigen::VectorXd BSE_singlet_dynamic_iterations_;
  Eigen::VectorXd BSE_triplet_dynamic_iterations_;

  bool use_Hqp_offdiag_ = false;
  bool is_qsgw_ = false;  // true if QP data comes from a QSGW calculation

  // Spin-GW additions
  Eigen::VectorXd rpa_inputenergies_alpha_;
  Eigen::VectorXd rpa_inputenergies_beta_;

  Eigen::MatrixXd QPpert_energies_alpha_;
  Eigen::MatrixXd QPpert_energies_beta_;

  tools::EigenSystem QPdiag_alpha_;
  tools::EigenSystem QPdiag_beta_;

  tools::EigenSystem BSE_uks_;
  Eigen::VectorXd BSE_uks_energies_dynamic_;

  // Version 2: adds BSE energies after perturbative dynamical screening
  // Version 3: changed shell ordering
  // Version 4: added vxc grid quality
  // Version 5: added the dft and aux basisset
  // Version 6: added spin in dft
  // Version 9: added is_qsgw flag
  static constexpr int orbitals_version() { return 9; }
};

}  // namespace xtp
}  // namespace votca

#endif  // VOTCA_XTP_ORBITALS_H
