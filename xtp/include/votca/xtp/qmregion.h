/*
 *            Copyright 2009-2023 The VOTCA Development Team
 *                       (http://www.votca.org)
 *
 *      Licensed under the Apache License, Version 2.0 (the "License")
 *
 * You may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *              http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 *
 */

#pragma once
#ifndef VOTCA_XTP_QMREGION_H
#define VOTCA_XTP_QMREGION_H

// Local VOTCA includes
#include "environmentscreening.h"
#include "hist.h"
#include "inactivescreening.h"
#include "orbitals.h"
#include "qmpackagefactory.h"
#include "region.h"
#include "statetracker.h"
#include "vxc_grid.h"

/**
 * \brief defines a qm region and runs dft and gwbse calculations
 *
 *
 *
 */

namespace votca {
namespace xtp {

class PolarRegion;
class StaticRegion;
class EwaldRegion;
class QMRegion : public Region {

 public:
  QMRegion(Index id, Logger& log, std::string workdir)
      : Region(id, log), workdir_(workdir) {};
  ~QMRegion() override = default;

  void Initialize(const tools::Property& prop) override;

  bool Converged() const override;

  void Evaluate(std::vector<std::unique_ptr<Region>>& regions) override;

  void WriteToCpt(CheckpointWriter& w) const override;

  void ReadFromCpt(CheckpointReader& r) override;

  void ApplyQMFieldToPolarSegments(std::vector<PolarSegment>& segments) const;

  // Builds the integration grid the background's potential is sampled on.
  // Called lazily by InteractwithEwaldRegion rather than from Initialize,
  // for two reasons. A job with no EwaldRegion must not pay for a grid it
  // never uses -- and, less obviously, must not have ewald_grid_ready_ set,
  // because Evaluate takes that flag as the signal to reject any qmpackage
  // other than xtp. Building it eagerly would break every existing
  // qmmm job that runs orca.
  //
  // Takes no options: the grid name and basis come from dftoptions_, which
  // Initialize has already stored. They MUST be the ones DFTEngine uses --
  // see the comment in the definition.
  void PrepareEwaldPotentialGrid();

  Index size() const override { return size_; }

  void WritePDB(csg::PDBWriter& writer) const override;

  std::string identify() const override { return "qmregion"; }

  void push_back(const QMMolecule& mol);

  void Reset() override;

  double charge() const override;
  double Etotal() const override { return E_hist_.back(); }

  // Coordinates only, by value. That is not a convenience -- see
  // ewaldgrid_ below for why the grid object itself must not leave this
  // class.
  std::vector<Eigen::Vector3d> copyEwaldGrid();

  /**
   * \brief Embedded GW-BSE, screened by the polar regions (see
   * EnvironmentScreening, GWBSE::setScreeningEnvironment).
   *
   * With environment_screening on, the inter-region loop converges the
   * GROUND state: the QM density polarizes the polar regions, and their
   * induced dipoles act back on it -- the embedding H0. The excitation's
   * own polarization of the environment is not iterated; it enters the
   * screened interaction of one GW-BSE run instead, which this does, once
   * the loop has converged. The polar regions respond through their Thole
   * operator; those listed as shell regions through alpha/epsilon without
   * coupling. Updates the region energy with the state energy found.
   */
  bool EnvironmentScreeningEnabled() const { return screening_; }

  /// qmregion.compute_forces: forces on the QM atoms of the converged
  /// iterative QM/MM state (ground state from the last DFT run, excited
  /// states and QP levels from the analytic GW-BSE gradient), with the
  /// environment at its converged (frozen) moments. Call after the
  /// inter-region loop has converged.
  bool ComputeForcesRequested() const { return compute_forces_; }
  void ComputeForces(const std::vector<std::unique_ptr<Region>>& regions);
  void EvaluateScreenedGWBSE(std::vector<std::unique_ptr<Region>>& regions);
  // After EvaluateScreenedGWBSE: adds <screened_site_energies> (h, e and
  // s or t, in eV, relative to the ground state) for -j read. No-op
  // otherwise.
  void AppendScreenedSiteEnergies(tools::Property& prop) const;
  // Builds the reaction field for the job's polar regions and throws, with
  // a diagnosis, unless 1 + R is positive definite. Needs no ground state:
  // call it before the QM/MM loop. No-op without environment_screening.
  void CheckScreeningEnvironment(
      const std::vector<std::unique_ptr<Region>>& regions) const;

 protected:
  void AppendResult(tools::Property& prop) const override;
  double InteractwithQMRegion(const QMRegion& region) override;
  double InteractwithPolarRegion(const PolarRegion& region) override;
  double InteractwithStaticRegion(const StaticRegion& region) override;
  double InteractwithEwaldRegion(const EwaldRegion& region) override;

 private:
  // Charge of the DFT reference: -1 / +1 for e / h states; for UKS excitons
  // (xuN) the open-shell reference of dftpackage.charge (and .spin); 0
  // otherwise.
  Index ReferenceCharge() const;
  void AddNucleiFields(std::vector<PolarSegment>& segments,
                       const StaticSegment& seg) const;
  ScreeningEnvironment BuildScreeningEnvironment(
      const std::vector<std::unique_ptr<Region>>& regions) const;
  std::string ScreeningAuxBasisName() const;

  Index size_ = 0;
  Orbitals orb_;

  QMState initstate_;
  std::string workdir_ = "";
  std::unique_ptr<QMPackage> qmpackage_ = nullptr;
  // RI integrals and Ewald potential matrix kept across the inter-region
  // iterations (DFT-only regions)
  std::shared_ptr<DFTSetupCache> setup_cache_;

  std::string grid_accuracy_for_ext_interaction_ = "medium";

  hist<double> E_hist_;
  hist<Eigen::MatrixXd> Dmat_hist_;
  // S^1/2 of the DFT basis, for measuring density changes in the
  // Loewdin-orthonormalised basis (empty: AO basis)
  Eigen::MatrixXd overlap_sqrt_;
  void UpdateOverlapSqrt();

  // convergence options
  double DeltaD_ = 5e-5;
  double DeltaE_ = 5e-5;
  double DeltaDmax_ = 1e-3;

  bool do_gwbse_ = false;
  // excitations tddft: the excited states of the loop come from TDDFT (task
  // tddft) instead of GW-BSE; state tracking, energies and densities use the
  // BSE view of the TDDFT states (Orbitals::TDDFTView)
  bool do_tddft_ = false;
  tools::Property tddftoptions_;
  Orbitals tddft_view_;
  // the orbitals that hold the excited states the loop tracks
  const Orbitals& ExcitedStateOrbitals() const {
    return do_tddft_ ? tddft_view_ : orb_;
  }

  // compute_forces: forces (Hartree/Bohr) of the tracked state, written to
  // the job output
  bool compute_forces_ = false;
  // qmregion.environment_polarization ground: the polar regions are
  // converged against the ground-state density, the energy of an excited
  // state is that of the ground-state QM/MM system plus the excitation
  bool polarize_ground_ = false;
  // geometry optimization: QM coordinates in the job frame (qmregion
  // geometry), orbitals of the previous step as the first SCF guess
  // (qmregion guess)
  void ApplyGeometryFile(const std::string& filename);
  void LoadGuessOrbitals(const std::string& filename);
  void WriteFinalOrbitals() const;
  bool guess_loaded_ = false;
  Eigen::MatrixXd forces_;
  QMState forces_state_;
  // relaxed_density: the environment is polarized by (and convergence is
  // measured with) the relaxed density of the tracked state instead of the
  // unrelaxed one; computed once per GW-BSE run (cache)
  std::string relaxed_density_mode_ = "auto";  // auto, true, false
  bool relaxed_density_ = false;               // the decision
  std::string RelaxedDensityUnavailable() const;
  mutable Eigen::MatrixXd relaxed_dmat_;
  mutable QMState relaxed_dmat_state_;
  mutable bool relaxed_dmat_valid_ = false;
  // polarization_mixing: the density the polar regions see is
  // (1 - beta) D_new + beta D_previous, which damps period-2 oscillations of
  // the inter-region loop; the fixed point is unchanged
  double polarization_mixing_ = 0.0;
  Eigen::MatrixXd polarizing_dmat_;
  // density of state used by the loop: the relaxed one with relaxed_density
  // (BSE states and perturbative QP levels), else Orbitals::DensityMatrixFull
  Eigen::MatrixXd StateDensity(const QMState& state) const;

  // environment screening (embedded GW-BSE)
  bool screening_ = false;
  bool screening_include_kreac_ = true;
  std::vector<Index> screening_shell_regions_;
  double screening_shell_dielectric_ = 4.0;
  double screening_site_width_ = 0.5;
  bool screened_done_ = false;
  QMState screened_state_;
  // DFT-in-DFT rewrite of orb_ and closed-shell check, before any GW-BSE
  // Replaces the MOs by the embedded ones for a PbE run; returns the
  // inactive-region screening input (gwbse.inactive_screening), which needs
  // the full MOs and is built before they are replaced.
  InactiveScreeningInput PrepareOrbitalsForGWBSE();
  // state energy of the tracked state, added to the DFT total energy
  double StateEnergy(const QMState& state) const;
  bool do_localize_ = false;
  bool do_dft_in_dft_ = false;
  // PbE: the full reference MOs and occupation of the last iteration. The
  // embedding and the GW-BSE preparation leave other MOs and electron
  // counts in orb_; the next iteration's warm start and the inactive
  // screening need these.
  struct ReferenceOrbitals {
    tools::EigenSystem mos;
    Index occupied = 0;
    bool set = false;
  };
  ReferenceOrbitals reference_;
  void SaveReferenceOrbitals();
  void RestoreReferenceOrbitals();

  tools::Property dftoptions_;
  tools::Property gwbseoptions_;
  tools::Property localize_options_;

  StateTracker statetracker_;

  // for QMEwald. The periodic background reaches the Hamiltonian as a
  // potential sampled on this grid, which the DFT engine integrates
  // against the density.
  //
  // There used to be a second route, handing the engine multipole
  // moments and k-vectors to build its own AO matrices from, gated by a
  // second flag. Nothing ever set it up -- the legacy jobcalculator that
  // once did was removed -- so it has been deleted along with the
  // machinery behind it (DFTEngine's IntegrateEwald* helpers, the
  // AOEwald* matrices, the ewaldcontainer types). Two things are worth
  // recording about that, since the decision was to remove code that had
  // been deliberately kept:
  //
  //  - It was blocked anyway. A rank-1 (induced dipole) source needs
  //    operator-centre derivatives from libint2, which is why
  //    AOEwaldRealSpaceDipoles was never instantiated even from the dead
  //    path -- the real-space route split every dipole into a pair of
  //    point charges instead.
  //  - It would not have been the faster route in any case. It replaces
  //    a loop over grid points (linear in QM size) with one over shell
  //    pairs (quadratic), so it wins only for small QM regions -- the
  //    opposite of what it was being kept for.
  //
  // Recoverable from the git history if either of those ever changes.
  //
  // ONLY ITS POINTS AND VALUES ARE VALID. PrepareEwaldPotentialGrid
  // builds this grid against a BasisSet, an AOBasis and a QMMolecule
  // that are all locals of that function, and GridBox::
  // FindSignificantShells stores raw `const AOShell*` into the basis it
  // is handed (gridbox.cc, addShell(&store)). Those shells die with the
  // function, so from the moment PrepareEwaldPotentialGrid returns this
  // object holds dangling pointers.
  //
  // What remains safe is everything that does not follow them:
  // getGridpoints, getPotentialValues, getBoxesSize, GridBox::size.
  // CalcAOValues, Matrixsize, AddtoBigMatrix and anything else touching
  // significant_shells is undefined behaviour. That is why the grid is
  // never integrated on here or in QMPackage, and why DFTEngine rebuilds
  // its own from grid_name_ and copies only the values across -- see
  // dftengine.cc.
  //
  // Nothing dereferences them today. The public Vxc_Grid& accessor that
  // used to sit next to copyEwaldGrid() was removed because it handed
  // this object out with no way to know that, and had no callers.
  // Giving the basis a longer life would remove the hazard, but it buys
  // nothing on its own: the transport is by value either way, and
  // DFTEngine has to integrate against the AO ordering of its own
  // dftbasis_ regardless.
  Vxc_Grid ewaldgrid_;
  bool ewald_grid_ready_ = false;
  // Whether the background's potential has already been laid down on that
  // grid. Separate from ewald_grid_ready_ because the grid is built once
  // and the potential is evaluated once, but for different reasons: the
  // grid because geometry and basis are fixed, the potential because the
  // background is frozen. See InteractwithEwaldRegion.
  bool ewald_potential_evaluated_ = false;
  // sum_A Z_A phi(R_A). The grid carries the potential the ELECTRONS
  // feel; the nuclei sit in the same potential and have no other way in.
  double ewald_nuclear_energy_ = 0.0;
  // d/dR_A of it (natoms x 3), by central differences of the potential
  // (only with compute_forces)
  Eigen::MatrixXd ewald_nuclear_gradient_;
};

}  // namespace xtp
}  // namespace votca

#endif  // VOTCA_XTP_QMREGION_H
