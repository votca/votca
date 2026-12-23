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
#include <functional>
#ifndef VOTCA_XTP_DFTENGINE_H
#define VOTCA_XTP_DFTENGINE_H

// Standard includes
#include <array>
#include <map>

// VOTCA includes
#include <votca/tools/property.h>

// Local VOTCA includes
#include "ERIs.h"
#include "activeregion.h"
#include "convergenceacc.h"
#include "dfttimings.h"
#include "hirshfeldpartition.h"
#include "uks_convergenceacc.h"

#include "classicalsegment.h"
#include "ecpaobasis.h"
#include "environmentscreening.h"
#include "extended_hueckel.h"
#include "logger.h"
#include "qmmolecule.h"
#include "staticsite.h"
#include "vxc_grid.h"
#include "vxc_potential.h"

namespace votca {
namespace xtp {
class Orbitals;
/**
 * \brief Parts of the DFT setup that stay the same between runs on the same
 * molecule with the same basis sets, such as the outer iterations of QM/MM:
 * the RI three-centre integrals and the AO matrix of an external Ewald
 * potential. Owned by the caller (XTPDFT), lent to one DFTEngine per run.
 * Entries are reused only if their key matches; otherwise they are rebuilt.
 */
struct DFTSetupCache {
  std::string eris_key;
  bool has_eris = false;
  ERIs eris;
  std::string ewald_key;
  Eigen::MatrixXd ewald_matrix;
  // AO potential of the permanent moments of the external sites; the induced
  // dipoles change between QM/MM iterations and are integrated every run.
  std::string multipole_key;
  Eigen::MatrixXd multipole_sites;  // one row per site: pos, rank, Q
  Eigen::MatrixXd multipole_matrix;
};

class DFTEngineTestAccess;

/// True if libint2 supports first-derivative integrals for every category
/// the forces need (one-body, two-centre Coulomb metric, three-centre RI).
/// Compile-time check (LIBINT2_MAX_DERIV_ORDER and the LIBINT_INCLUDE_*
/// guards in libint2_derivative_calls.cc), not a probe of the library linked
/// at runtime. Lets callers, e.g. tests, skip force calculations before
/// running an SCF.
bool HasLibint2DerivativeSupport();

/**
 * \brief Electronic ground-state via Density-Functional Theory.
 *
 * This class assembles the one- and two-electron matrix contributions needed
 * for self-consistent Kohn-Sham calculations in a Gaussian AO basis. The SCF
 * machinery supports restricted closed-shell calculations and unrestricted
 * spin-polarized calculations, while reusing the same integral and numerical
 * XC infrastructure whenever possible.
 */

class DFTEngine {
 public:
  /// Read DFT, grid, and SCF settings from the user options tree.
  void Initialize(tools::Property& options);

  /// Attach the logger used for SCF progress and diagnostics.
  void setLogger(Logger* pLog) { pLog_ = pLog; }

  /// Provide external static sites whose electrostatic potential enters the
  /// Hamiltonian.
  void setExternalcharges(
      std::vector<std::unique_ptr<StaticSite>>* externalsites) {
    externalsites_ = externalsites;
  }

  /// Gradient of the interaction energy with the external sites
  /// (setExternalcharges) at frozen moments: the electrons with density D
  /// (AO, both spins, electrons counted positive) and, with nuclei, the
  /// nuclei of mol. Returns d/dR of the atoms (natoms x 3, Hartree/Bohr);
  /// site_gradient (nsites x 3, the order of the sites) receives d/dR of the
  /// site positions. Point multipoles (charge, dipole incl. induced,
  /// quadrupole) and the Gaussian induced charges/dipoles of charge-response
  /// sites, as in IntegrateExternalMultipoles. Needs libint2 ERI3
  /// derivatives.
  Eigen::MatrixXd ExternalSitesGradient(const QMMolecule& mol,
                                        const Eigen::MatrixXd& D, bool nuclei,
                                        Eigen::MatrixXd& site_gradient) const;
  /// The same for any list of sites.
  Eigen::MatrixXd SitesGradient(
      const QMMolecule& mol, const Eigen::MatrixXd& D, bool nuclei,
      const std::vector<std::unique_ptr<StaticSite>>& sites,
      Eigen::MatrixXd& site_gradient) const;

  /// Polarizable environment converged against the GROUND-STATE density
  /// while the energy is that of an excited state (QM/MM with
  /// qmregion.environment_polarization ground): the induced dipoles of
  /// these Thole segments then respond to the geometry through the ground
  /// state, which BSEExcitationGradient includes -- a reaction-field kernel
  /// in the Z-vector (and its source and W terms) and the interaction of
  /// the dipoles the relaxed density would induce with the ground-state
  /// charges. The segments are the polar sites as the QM region sees them
  /// (positions, polarizabilities); the converged dipoles themselves are
  /// external sites as usual. Thole segments (point dipoles) and
  /// charge-response segments (Gaussian induced charges and dipoles, joint
  /// response of ChargeResponseSolver).
  void setEnvironmentResponse(const std::vector<PolarSegment>& segments,
                              double exp_damp);

  /// Screened GW-BSE (environment_screening): the BSE energy of
  /// BSEExcitationGradient is built with the integrals dressed by the
  /// reaction field of env, (1 + R)^1/2 on the auxiliary index, as GWBSE
  /// does with include_kreac (every pairing of two integrals through
  /// u = v + v_reac), and its gradient includes the derivatives of the
  /// reaction field (the auxiliary functions move, the environment is
  /// fixed). QP corrections fixed (no qp_response).
  void setScreeningEnvironment(const ScreeningEnvironment& env) {
    screening_env_ = env;
  }

  /// All frozen external one-electron terms together: the sites
  /// (ExternalSitesGradient), the homogeneous field (externalfield) and the
  /// Ewald background potential (setEwaldgrid; its nuclear part from
  /// setEwaldNuclearGradient). Same arguments and conventions as
  /// ExternalSitesGradient.
  Eigen::MatrixXd ExternalPotentialGradient(
      const QMMolecule& mol, const Eigen::MatrixXd& D, bool nuclei,
      Eigen::MatrixXd& site_gradient) const;

  void setEwaldgrid(const Vxc_Grid& ewaldgrid) {
    external_ewaldgrid_ = ewaldgrid;
    has_ewaldgrid_ = true;
  }

  // The nuclei's share of the external Ewald potential, sum_A Z_A
  // phi(R_A). Added to E0 alongside the grid's contribution to H0 -- the
  // grid integrates against the DENSITY and so reaches the electrons
  // only, exactly as IntegrateExternalMultipoles pairs its AO matrix with
  // ExternalRepulsion for the multipole route.
  void setEwaldNuclearEnergy(double energy) { ewald_nuclear_energy_ = energy; }

  // d/dR_A of sum_B Z_B phi(R_B) (natoms x 3), the nuclear part of the
  // Ewald force term; the electronic part is integrated on the grid.
  void setEwaldNuclearGradient(const Eigen::MatrixXd& gradient) {
    ewald_nuclear_gradient_ = gradient;
  }

  /// Use the MOs already in the Orbitals passed to Evaluate as the SCF guess
  /// when they fit this calculation (same basis set and size, same electron
  /// counts); otherwise the configured initial_guess is used. Set by QM/MM
  /// for iterations after the first, where only the environment changed.
  void setWarmStart(bool warm_start) { warm_start_ = warm_start; }

  /// Reuse setup from, and keep it in, this cache (see DFTSetupCache). The
  /// RI integrals are taken out of the cache while the engine runs; call
  /// ReturnSetupCache() afterwards to put them back.
  void setSetupCache(DFTSetupCache* cache) { setup_cache_ = cache; }

  /// Raise the SCF convergence thresholds (energy in Hartree, DIIS error) to
  /// at least these values; call after Initialize.
  void setSCFToleranceFloor(double energy, double error);
  void ReturnSetupCache();

  /// Run a full ground-state DFT calculation and store the results in the
  /// orbital container.
  bool Evaluate(Orbitals& orb);

  /// Run a single, charge-constrained DFT (CDFT) calculation: finds the
  /// Lagrange multiplier lambda such that
  /// Tr[(P_alpha + P_beta) * constraint.weight_matrix] equals
  /// constraint.target_population, then converges the SCF at that
  /// lambda (Wu-Van Voorhis outer loop). Each trial SCF is warm-started
  /// from the previous trial's converged density via the "orbfile"
  /// initial guess, as in CP2K. Always uses EvaluateUKS, since a localized
  /// extra charge is usually an open-shell situation.
  ///
  /// constraint.lambda is the initial guess for the bisection (0.0 is a
  /// reasonable default) and holds the converged value on return. Returns
  /// false if no root can be bracketed (constraints_ cleared, lambda
  /// unchanged) or if the bisection exhausts max_cdft_iterations_ without
  /// reaching cdft_population_tolerance_ (lambda set to the last bracket
  /// midpoint). Throws std::runtime_error if an inner SCF does not converge,
  /// to distinguish that from running out of outer iterations.
  bool RunCDFT(Orbitals& orb, HirshfeldPartition::Constraint& constraint);

  /// Run an embedded active-region DFT calculation for the supplied orbital
  /// container.
  bool EvaluateActiveRegion(Orbitals& orb);
  /// Run the truncated active-region workflow used for reduced embedded
  /// calculations.
  bool EvaluateTruncatedActiveRegion(Orbitals& trunc_orb);

  /// Return the configured AO basis-set name for the DFT calculation.
  std::string getDFTBasisName() const { return dftbasis_name_; };

  /// Static linear response of the converged closed-shell ground state in
  /// orb (same basis, functional and grid as this engine) to one-electron
  /// perturbations h_k (AO matrices of an electron's potential energy, per
  /// unit strength): coupled-perturbed Kohn-Sham,
  ///   (e_a - e_i) U_ai + [C_v^T G[dP] C_o]_ai = -[C_v^T h C_o]_ai,
  ///   dP = 2 (C_v U C_o^T + C_o U^T C_v^T),
  /// G = J + 0.5 a_x K + f_xc (LDA/GGA, global hybrids), solved by
  /// preconditioned conjugate gradients for all h_k together until
  /// |residual| < tolerance |rhs|. Returns the first-order density matrices
  /// dP_k (total). Throws for open-shell states or if CG does not converge.
  /// extra_kernel (optional): an additional linear response kernel K[dP]
  /// (AO in, AO out) added to G, e.g. the reaction field of a polarizable
  /// environment.
  std::vector<Eigen::MatrixXd> StaticResponse(
      const Orbitals& orb, const std::vector<Eigen::MatrixXd>& perturbations,
      double tolerance = 1e-7, Index max_iterations = 100,
      const std::function<Eigen::MatrixXd(const Eigen::MatrixXd&)>&
          extra_kernel = {});

  /// Input of BSEExcitationGradient: one BSE state and the orbital
  /// energies its Hamiltonian was built with. The energies are taken as KS
  /// energies plus geometry-independent shifts (fixed QP corrections):
  /// e_p(R) = eps_p(R) + (energies_bse(p) - eps_p) at the reference.
  struct BSEGradientInput {
    bool singlet = true;
    Index vmin = 0;  // absolute MO indices of the BSE window
    Index cmax = 0;
    Index rpamin = 0;  // absolute MO indices of the static RPA screening
    Index rpamax = 0;
    /// amplitudes, VOTCA layout (index v * ctotal + c): X (resonant) and,
    /// for the full BSE, Y (antiresonant; empty for the TDA)
    Eigen::VectorXd X;
    Eigen::VectorXd Y;
    /// If not empty: instead of the BSE excitation energy (X, Y and singlet
    /// are ignored), the gradients of the energies of these levels
    /// (absolute MO indices in vmin..cmax): QP energies in the QP window
    /// with qp_response, otherwise the energies entering as energies_bse
    /// (KS plus fixed shifts). KS-degenerate levels: gradient of their mean.
    std::vector<Index> qp_levels;
    /// energies of the levels vmin..cmax in the BSE Hamiltonian (diagonal of
    /// Hqp, outside the QP window the RPA input energies)
    Eigen::VectorXd energies_bse;
    /// energies of the levels rpamin..rpamax in the static RPA screening
    Eigen::VectorXd energies_rpa;
    double eta = 1e-4;  // broadening of the static RPA (RPA::eta_)

    /// Response of the QP corrections (G0W0 with the plasmon-pole model):
    /// the BSE energies of the levels qpmin..qpmax are then solutions of
    /// the QP equation E = eps + (1 - a_x) Sigma_x - v_xc + Sigma_c(E) with
    /// the screening and the poles of G at energies_rpa (KS energies plus
    /// fixed shifts), and their derivative is included. Otherwise all
    /// energies are KS energies plus fixed shifts.
    bool qp_response = false;
    Index qpmin = 0;
    Index qpmax = -1;
    /// QP energies of qpmin..qpmax (must equal energies_bse there)
    Eigen::VectorXd qp_energies;
    std::string sigma_integrator = "ppm";  // gw.sigma_integrator: ppm, exact
    double sigma_eta = 1e-3;               // gw.eta
    double ppm_imag = 0.5;  // imaginary fitting frequency of the PPM
    /// evGW: the RPA energies are the QP energies in the QP window and
    /// shifted KS energies outside (out_of_window_shift); otherwise (G0W0)
    /// KS energies plus fixed shifts
    bool qp_selfconsistent = false;
    /// G0W0 with environment screening and gw.reaction_shift_in_g: the poles
    /// of G sit at the RPA energies plus the static Sigma_reac shifts
    /// (nearest window level outside the QP window), see
    /// GW::ShiftPolesOfG
    bool reaction_shift_in_g = false;
    std::string out_of_window_shift = "max";
    double out_of_window_fit_fraction = 0.3;
    /// only the relaxed densities (BSEGradientResult::relaxed_density,
    /// qp_relaxed_densities), no nuclear gradient: needs no derivative
    /// integrals
    bool density_only = false;
    /// TDDFT excitation (X, Y of the task tddft) instead of a BSE one: the
    /// energies are the KS energies (energies_bse), the direct term is the
    /// unscreened Coulomb interaction scaled by the exact-exchange fraction
    /// of the functional (no RPA: rpamin/rpamax are not used, energies_rpa
    /// may be empty), and the xc kernel f_xc of the functional is added to
    /// A and B. Its dependence on the ground-state density (third
    /// functional derivative) is taken by central differences of f_xc along
    /// the transition density. Relaxed density only (density_only).
    bool tddft = false;
    /// relative residual at which the Z-vector (CPKS) solve stops. The
    /// gradient and the relaxed densities are linear in the residual: 1e-6
    /// is far below the optimizer thresholds; finite-difference checks use
    /// a tighter value, so that their agreement does not depend on where
    /// the iteration stops on a given platform
    double zvector_tolerance = 1e-6;
  };
  struct BSEGradientResult {
    /// X^T H X from the rebuilt BSE Hamiltonian (equals the BSE eigenvalue)
    double omega = 0.0;
    /// dOmega/dR, (natoms x 3), Hartree/Bohr; add the ground-state
    /// gradient for the excited-state energy
    Eigen::MatrixXd gradient;
    /// for qp_levels: dE_p/dR per level (natoms x 3 each), Hartree/Bohr
    std::vector<Eigen::MatrixXd> qp_gradients;
    /// relaxed difference density (AO, both spins) of the BSE state: the
    /// Lagrangian's one-particle density, so dOmega/dlambda = Tr(h' P) for
    /// any perturbation lambda h' of the one-electron Hamiltonian at fixed
    /// basis (fields, point charges, multipoles); includes the orbital and,
    /// with qp_response, the QP-correction response
    Eigen::MatrixXd relaxed_density;
    /// for qp_levels: the same per level, dE_p/dlambda = Tr(h' P_p)
    std::vector<Eigen::MatrixXd> qp_relaxed_densities;
    /// dOmega/dR of the external sites (setExternalcharges; nsites x 3,
    /// frozen moments), empty without sites
    Eigen::MatrixXd site_gradient;
    /// for qp_levels: the same per level
    std::vector<Eigen::MatrixXd> qp_site_gradients;
    /// with qp_response: max |E - rebuilt QP energy| over the QP window
    double qp_rebuild_error = 0.0;
    /// with qp_selfconsistent: max |R - rebuilt RPA energy|
    double rpa_rebuild_error = 0.0;
  };

  /// Analytic nuclear gradient of a (TDA or full) BSE excitation energy with
  /// static RPA screening and fixed QP corrections, for the closed-shell RI
  /// ground state in orb (same basis, functional and grid as this engine): the
  /// Lagrangian of the excitation energy with the KS orbital response
  /// (Z-vector), the response of the screening, and the integral
  /// derivatives (derivation in bsegradient.cc).
  BSEGradientResult BSEExcitationGradient(const Orbitals& orb,
                                          const BSEGradientInput& input);

  /// The input of BSEExcitationGradient for BSE state `index` (0-based) of a
  /// GW-BSE run stored in orb: windows, amplitudes, the diagonal of the QP
  /// Hamiltonian (RPA input energies outside the QP window) and the RPA
  /// input energies. Throws for setups the gradient does not cover
  /// (off-diagonal Hqp, QSGW, open shells).
  static BSEGradientInput BSEGradientInputFromOrbitals(const Orbitals& orb,
                                                       bool singlet,
                                                       Index index);

  /// The input of BSEExcitationGradient for the gradients of the QP
  /// energies of `levels` (absolute MO indices in the QP window) of a GW
  /// run stored in orb; no BSE is needed.
  static BSEGradientInput QPGradientInputFromOrbitals(
      const Orbitals& orb, const std::vector<Index>& levels);

  /// Switches on the response of the QP corrections in input when the GW
  /// setup of orb is covered (G0W0 or evGW with sigma_integrator ppm or
  /// exact), with the settings of the gwbse options (the node holding
  /// gw.mode, gw.sigma_integrator, ...); returns whether it did (otherwise
  /// the corrections stay fixed). log may be nullptr.
  static bool ConfigureQPResponse(BSEGradientInput& input, const Orbitals& orb,
                                  const tools::Property& gwbse, Logger* log);

  /// UKS BSE excitation (exciton of an open-shell reference) or QP level of
  /// one spin, fixed QP corrections or (qp_response) their response:
  /// windows as BSEGradientInput (absolute MO indices, the
  /// same for both spins; occupied/virtual split at the HOMO of each spin),
  /// amplitudes in the UKS BSE layout (alpha block, then beta; v * ctotal
  /// + c within a block), the energies of the levels vmin..cmax of each spin
  /// in the BSE Hamiltonian and of rpamin..rpamax in the static RPA.
  struct BSEGradientInputUKS {
    Index vmin = 0;
    Index cmax = 0;
    Index rpamin = 0;
    Index rpamax = 0;
    Eigen::VectorXd X;
    Eigen::VectorXd Y;  // empty for the TDA
    std::array<Eigen::VectorXd, 2> energies_bse;
    std::array<Eigen::VectorXd, 2> energies_rpa;
    double eta = 1e-4;  // broadening of the static RPA (RPA_UKS::eta_)
    /// If >= 0: instead of the BSE excitation energy (X, Y ignored), the
    /// energy of this level (absolute MO index in vmin..cmax) of spin
    /// qp_spin (0 alpha, 1 beta); KS-degenerate levels of that spin share
    /// the weight (gradient of their mean)
    Index qp_level = -1;
    Index qp_spin = 0;
    /// Response of the QP corrections of both spins (as BSEGradientInput:
    /// plasmon-pole model or the exact Sigma_c, G0W0 or evGW; the screening
    /// is spin summed, Sigma_x and Sigma_c of each spin with its own MOs)
    bool qp_response = false;
    Index qpmin = 0;
    Index qpmax = -1;
    std::array<Eigen::VectorXd, 2> qp_energies;  // qpmin..qpmax per spin
    std::string sigma_integrator = "ppm";        // ppm or exact
    double sigma_eta = 1e-3;                     // gw.eta
    double ppm_imag = 0.5;
    bool qp_selfconsistent = false;  // evGW
    std::string out_of_window_shift = "max";
    double out_of_window_fit_fraction = 0.3;
    /// only the relaxed density (default); false also gives the nuclear
    /// gradient dOmega/dR (needs libint2 derivative integrals)
    bool density_only = true;
    /// TDDFT excitation (as BSEGradientInput::tddft): KS energies, the
    /// direct term a_x v, the spin-resolved xc kernel f_xc in A and B
    /// (rpamin/rpamax and energies_rpa are not used); density only
    bool tddft = false;
  };
  struct BSEGradientResultUKS {
    double omega = 0.0;  // rebuilt excitation energy (equals the BSE one)
    /// relaxed difference density (AO): total and per spin, so that
    /// dOmega/dlambda = Tr(h' P) for a spin-independent perturbation and
    /// Tr(h'_a P_a) + Tr(h'_b P_b) in general
    Eigen::MatrixXd relaxed_density;
    std::array<Eigen::MatrixXd, 2> relaxed_density_spin;
    Index zvector_iterations = 0;
    /// max deviation of the QP (RPA, evGW) energies rebuilt from the orbitals
    /// from the input ones (qp_response only)
    double qp_rebuild_error = 0.0;
    double rpa_rebuild_error = 0.0;
    /// dOmega/dR (Natoms x 3, Hartree/Bohr) unless density_only
    Eigen::MatrixXd gradient;
  };
  /// Relaxed difference density of a UKS BSE excitation energy (TDA or full)
  /// with static RPA screening, or of the QP energy of one level of one
  /// spin: the Lagrangian of BSEExcitationGradient for the UKS reference in
  /// orb (orbital response by an unrestricted Z-vector, response of the
  /// spin-summed screening and, with qp_response, of the ppm G0W0/evGW
  /// corrections of both spins), no nuclear gradient. Derivation in
  /// bsegradient_uks.cc.
  BSEGradientResultUKS BSEExcitationRelaxedDensityUKS(
      const Orbitals& orb, const BSEGradientInputUKS& input);
  /// The input of BSEExcitationRelaxedDensityUKS for UKS exciton `index`
  /// (0-based) of a GW-BSE run stored in orb. Throws for off-diagonal Hqp
  /// and QSGW.
  static BSEGradientInputUKS BSEGradientInputUKSFromOrbitals(
      const Orbitals& orb, Index index);
  /// The input for the energy of QP level `level` of spin `spin` (0 alpha,
  /// 1 beta) of a UKS GW run in orb (window: the RPA window).
  static BSEGradientInputUKS QPGradientInputUKSFromOrbitals(const Orbitals& orb,
                                                            Index level,
                                                            Index spin);
  /// Switches on the QP-correction response for gw.mode G0W0/evGW with the
  /// ppm or exact self-energy; false (input unchanged) otherwise.
  static bool ConfigureQPResponseUKS(BSEGradientInputUKS& input,
                                     const Orbitals& orb,
                                     const tools::Property& gwbse, Logger* log);

  /// Relaxed density matrix (AO, total, both spins) of a state of a GW-BSE
  /// run stored in orb: a singlet or triplet BSE state (ground-state
  /// density plus the relaxed difference density of BSEGradientResult), or
  /// a perturbative QP level (PQP state; the density of the system with one
  /// electron added to an empty level or removed from an occupied one); for
  /// an open-shell (UKS) reference a UKS exciton (xuN) or a perturbative QP
  /// level of one spin (pqpaN, pqpbN), ppm self-energy for the QP response.
  /// Orbital relaxation always, the response of the QP corrections if
  /// qp_response and covered (ConfigureQPResponse). Needs this engine
  /// initialized with the DFT options of the run (xtp, RI, closed shell,
  /// no ECPs, no truncation); no derivative integrals. Throws if the
  /// excitation or QP energies rebuilt from orb deviate from the stored
  /// ones (a GW-BSE setup that is not covered, e.g. environment screening).
  Eigen::MatrixXd RelaxedDensityMatrix(const Orbitals& orb,
                                       const QMState& state,
                                       const tools::Property& gwbse,
                                       bool qp_response = true);

  /// Relaxed density matrix (ground state + relaxed difference density, AO)
  /// of TDDFT state `state` (s1, t1, ... closed shell; xu1, ... UKS) of the
  /// task tddft stored in orb (Orbitals::TDDFT()), for the ground state of
  /// this engine, which must use the functional, grid and auxiliary basis
  /// of the TDDFT run (functional and grid are checked). Throws if the
  /// excitation energy rebuilt from orb deviates from the stored one.
  Eigen::MatrixXd RelaxedDensityMatrixTDDFT(const Orbitals& orb,
                                            const QMState& state);

  /// Name of the integration grid of the SCF (xtpdft.integration_grid).
  const std::string& getGridName() const { return grid_name_; }

  /// A static one-electron perturbation (AO matrix, Hartree) added to the
  /// core Hamiltonian of every following Evaluate: the potential energy
  /// operator of an electron, e.g. lambda * W_k for a Hirshfeld-localized
  /// potential. Its size must match the DFT basis; an empty matrix removes
  /// it. Used for finite-difference response calculations
  /// (ChargeResponseFit).
  void setExternalPotentialMatrix(const Eigen::MatrixXd& v) {
    ext_potential_matrix_ = v;
  }

  /// Free-atom reference densities of the Hirshfeld partition of mol (the
  /// ones CDFT uses), as atom-centred references for HirshfeldPartition.
  std::vector<HirshfeldPartition::AtomicReference> HirshfeldReferences(
      const QMMolecule& mol) const;
  /// Spin-resolved density matrices used to pass alpha and beta quantities
  /// together through the UKS workflow.
  struct SpinDensity {
    Eigen::MatrixXd alpha;
    Eigen::MatrixXd beta;

    /// Return the total density P = P^alpha + P^beta.
    Eigen::MatrixXd total() const { return alpha + beta; }

    /// Return the spin density P^alpha - P^beta.
    Eigen::MatrixXd spin() const { return alpha - beta; }
  };

  /// Report whether the current electron counts define a spin-polarized
  /// reference.
  bool IsRestrictedOpenShell() const {
    return num_alpha_electrons_ != num_beta_electrons_;
  }

  /// Return the number of spatial orbitals occupied by at least one electron
  /// in a restricted open-shell reference.
  Index NumberOfRestrictedOccupiedOrbitals() const {
    return std::max(num_alpha_electrons_, num_beta_electrons_);
  }

  /// Construct alpha and beta density matrices from a shared MO coefficient
  /// matrix and the current occupation metadata.
  SpinDensity BuildSpinDensity(const tools::EigenSystem& MOs) const;

  /// Assemble SCF acceleration settings consistent with the current spin
  /// treatment and occupation model.
  ConvergenceAcc::options BuildConvergenceOptions() const;

  // development path RKS vs UKS
  void setForceUKSPath(bool force) { force_uks_path_ = force; }

 private:
  friend class DFTEngineTestAccess;

  /// Initialize basis sets, integral engines, and electron counts before
  /// entering the SCF loop.
  void Prepare(Orbitals& orb, Index numofelectrons = -1);

  /// Build the numerical exchange-correlation integration object for the
  /// current molecule.
  Vxc_Potential<Vxc_Grid> SetupVxc(const QMMolecule& mol);

  /// C_v^T G[dP_k] C_o for dP_k = 2 (C_v U_k C_o^T + C_o U_k^T C_v^T), with
  /// G the closed-shell response of J, 0.5 a_x K and V_xc (f_xc at the
  /// density P0): the coupling part of the orbital Hessian, shared by
  /// StaticResponse and the second-order SCF.
  UKSConvergenceAcc::SpinFock BuildUKSFock(
      const Eigen::MatrixXd& H0, const Vxc_Potential<Vxc_Grid>& vxcpotential,
      const Eigen::MatrixXd& alpha_new, const Eigen::MatrixXd& beta_new);
  Eigen::MatrixXd RKSOrbitalHessian(const Vxc_Potential<Vxc_Grid>& vxc,
                                    const tools::EigenSystem& mos,
                                    const Eigen::MatrixXd& F,
                                    const Eigen::MatrixXd& X);
  Eigen::MatrixXd UKSOrbitalHessian(const Vxc_Potential<Vxc_Grid>& vxc,
                                    const tools::EigenSystem& mos_alpha,
                                    const tools::EigenSystem& mos_beta,
                                    const Eigen::MatrixXd& F_alpha,
                                    const Eigen::MatrixXd& F_beta,
                                    const Eigen::MatrixXd& X);

  /// Internal stability of a converged UKS solution: lowest eigenpairs of
  /// the orbital Hessian (UKSOrbitalHessian) for occupied-virtual rotations
  /// of both spins (layout of trah.h, alpha block first)
  struct UKSStability {
    Eigen::VectorXd eigenvalues;
    Eigen::MatrixXd vectors;
    bool converged = false;
    Index iterations = 0;
  };
  UKSStability UKSStabilityAnalysis(const Vxc_Potential<Vxc_Grid>& vxc,
                                    const tools::EigenSystem& mos_alpha,
                                    const tools::EigenSystem& mos_beta,
                                    const Eigen::MatrixXd& F_alpha,
                                    const Eigen::MatrixXd& F_beta,
                                    Index nroots);
  /// MO coefficients C_s exp(angle K_s), K_s antisymmetric from the
  /// occupied-virtual rotation x (same layout)
  std::array<Eigen::MatrixXd, 2> RotateUKSOrbitals(
      const tools::EigenSystem& mos_alpha, const tools::EigenSystem& mos_beta,
      const Eigen::VectorXd& x, double angle) const;
  /// UKS total energy of the spin densities
  double UKSEnergy(const Mat_p_Energy& H0,
                   const Vxc_Potential<Vxc_Grid>& vxcpotential,
                   const Eigen::MatrixXd& P_alpha,
                   const Eigen::MatrixXd& P_beta);
  std::string DescribeUKSRotation(const tools::EigenSystem& mos_alpha,
                                  const tools::EigenSystem& mos_beta,
                                  const Eigen::VectorXd& x) const;
  /// stability check after UKS convergence (option stability); returns
  /// true if the orbitals in orb were rotated along an instability and the
  /// SCF has to be restarted from them
  bool CheckAndFollowUKSStability(Orbitals& orb, const Mat_p_Energy& H0,
                                  const Vxc_Potential<Vxc_Grid>& vxcpotential,
                                  const tools::EigenSystem& mos_alpha,
                                  const tools::EigenSystem& mos_beta,
                                  const Eigen::MatrixXd& F_alpha,
                                  const Eigen::MatrixXd& F_beta, double energy);

  std::vector<Eigen::MatrixXd> CoupledResponse(
      const Vxc_Potential<Vxc_Grid>& vxc, const Eigen::MatrixXd& P0,
      const Eigen::MatrixXd& C_occ, const Eigen::MatrixXd& C_virt,
      const std::vector<Eigen::MatrixXd>& U,
      const Vxc_Potential<Vxc_Grid>::FXCKernel* fxc_kernel = nullptr);

  /// Orthonormalize an initial MO guess with respect to the AO overlap matrix.
  Eigen::MatrixXd OrthogonalizeGuess(const Eigen::MatrixXd& GuessMOs) const;
  /// Print a one-spin list of orbital energies and occupations to the logger.
  void PrintMOs(const Eigen::VectorXd& MOEnergies, Log::Level level);
  /// Print separate alpha and beta orbital energies for a UKS calculation.
  void PrintMOsUKS(const Eigen::VectorXd& alpha_energies,
                   const Eigen::VectorXd& beta_energies,
                   Log::Level level) const;
  /// Evaluate and print the electronic dipole moment from the final density.
  void CalcElDipole(const Orbitals& orb) const;

  /// Build Coulomb and exact-exchange matrix contributions from the current MO
  /// coefficients and density.
  std::array<Eigen::MatrixXd, 2> CalcERIs_EXX(const Eigen::MatrixXd& MOCoeff,
                                              const Eigen::MatrixXd& Dmat,
                                              double error) const;

  /// Build the Coulomb matrix contribution from the current density matrix.
  Eigen::MatrixXd CalcERIs(const Eigen::MatrixXd& Dmat, double error) const;

  /// Static polarizability of the converged closed-shell state in orb
  /// (StaticResponse with the dipole operators), stored in orb.
  void ComputePolarizability(Orbitals& orb);

  /// Evaluate() without the timing report.
  bool EvaluateAndTime(Orbitals& orb);
  /// Basis dimensions and the memory of the large intermediates.
  void ReportDimensionsAndMemory() const;

  /// Propagate basis-set, XC, and metadata settings into the orbital container.
  void ConfigOrbfile(Orbitals& orb);
  /// Precompute AO matrices that remain unchanged throughout the SCF procedure.
  void SetupInvariantMatrices();
  /// Apply McWeeny purification to improve the idempotency of a density-matrix
  /// guess.
  Eigen::MatrixXd McWeenyPurification(Eigen::MatrixXd& Dmat_in,
                                      AOOverlap& overlap);

  /// Assemble the one-electron core Hamiltonian for the current molecule.
  Mat_p_Energy SetupH0(const QMMolecule& mol) const;
  /// Integrate the electrostatic potential generated by external multipoles
  /// into the AO basis.
  Mat_p_Energy IntegrateExternalMultipoles(
      const QMMolecule& mol,
      const std::vector<std::unique_ptr<StaticSite>>& multipoles) const;
  /// Integrate an external electron density represented by another orbital
  /// container.
  Mat_p_Energy IntegrateExternalDensity(const QMMolecule& mol,
                                        const Orbitals& extdensity) const;
  /// Integrate a homogeneous external electric field into the AO basis.
  Eigen::MatrixXd IntegrateExternalField(const QMMolecule& mol) const;
  /// The nuclei in the same field, sum_A Z_A F.(R_A - R_com): with it
  /// dE/dF is the total dipole and a nucleus feels Z_A F.
  double ExternalFieldNuclearEnergy(const QMMolecule& mol) const;
  /// d/dR of the field energy at fixed D (natoms x 3)
  Eigen::MatrixXd ExternalFieldGradient(const QMMolecule& mol,
                                        const Eigen::MatrixXd& D,
                                        bool nuclei) const;
  /// d/dR of the Ewald background energy at fixed D (natoms x 3)
  Eigen::MatrixXd EwaldGradient(const QMMolecule& mol, const Eigen::MatrixXd& D,
                                bool nuclei) const;
  /// The integration grid of mol with the external Ewald potential values
  Vxc_Grid EwaldGridWithPotential(const QMMolecule& mol) const;

  /// Generate an initial guess by diagonalizing the core Hamiltonian only.
  tools::EigenSystem IndependentElectronGuess(const Mat_p_Energy& H0) const;
  /// Generate an initial guess from a model potential including numerical XC
  /// contributions.
  tools::EigenSystem ModelPotentialGuess(
      const Mat_p_Energy& H0, const QMMolecule& mol,
      const Vxc_Potential<Vxc_Grid>& vxcpotential) const;

  /// Build an atomic-density based initial guess in the AO basis.
  Eigen::MatrixXd AtomicGuess(const QMMolecule& mol) const;

  /// Build orbital energies used in the extended-Hückel starting guess.
  Eigen::VectorXd BuildEHTOrbitalEnergies(const QMMolecule& mol) const;
  /// Build the extended-Hückel Hamiltonian for the current molecule.
  Eigen::MatrixXd BuildEHTHamiltonian(const QMMolecule& mol) const;
  /// Generate an initial guess by diagonalizing the extended-Hückel
  /// Hamiltonian.
  tools::EigenSystem ExtendedHuckelGuess(const QMMolecule& mol) const;
  /// Generate an extended-Hückel based guess refined with the one-electron DFT
  /// Hamiltonian.
  tools::EigenSystem ExtendedHuckelDFTGuess(
      const Mat_p_Energy& H0, const QMMolecule& mol,
      const Vxc_Potential<Vxc_Grid>& vxcpotential) const;

  /// Build a dimer guess (separate alpha and beta MOs) from two converged
  /// monomer .orb files (dimer_guess_orbA_name_/dimer_guess_orbB_name_),
  /// combined via Orbitals::PrepareDimerGuessMixedSpin.
  ///
  /// Checks each monomer against dimer_mol: (1) its element sequence must
  /// match the first N_A (monomer A) or the remaining (monomer B) atoms;
  /// (2) all intra-monomer interatomic distances must match those of the
  /// corresponding dimer atoms to a tight tolerance. Absolute positions are
  /// not compared, since a monomer may be translated/rotated in the dimer.
  Orbitals BuildDimerGuessFromMonomerFiles(const QMMolecule& dimer_mol) const;

  /// Run an unrestricted atomic reference calculation used in open-shell atomic
  /// guesses.
  ///
  /// use_hunds_rule_occupation: if true, take the alpha/beta electron counts
  /// from a Hund's-rule ground-state table for main-group (s/p-block)
  /// elements instead of the default parity split (odd Z -> one extra alpha
  /// electron, even Z -> alpha == beta). The parity split is wrong for e.g.
  /// carbon (triplet, alpha=4, beta=2), which is irrelevant for the SAD guess
  /// (AtomicGuess) but not for Hirshfeld reference densities in CDFT.
  /// Elements not in the table (d/f-block, where the ground state is
  /// functional-dependent) fall back to the parity split with a warning; see
  /// HundsRuleAlphaBetaElectrons in dftengine.cc.
  Eigen::MatrixXd RunAtomicDFT_unrestricted(
      const QMAtom& uniqueAtom, bool use_hunds_rule_occupation = false) const;

  /// Isolated-atom reference density (in the atom's own basis) for each
  /// unique element in mol, keyed by element symbol: the promolecular
  /// densities for Hirshfeld-based CDFT. Same structure as AtomicGuess, but
  /// with use_hunds_rule_occupation=true, and the per-element densities are
  /// returned instead of being assembled into a molecular AO matrix, since
  /// Hirshfeld evaluates them in real space on each atom's position.
  std::map<std::string, Eigen::MatrixXd> ComputeHirshfeldReferenceDensities(
      const QMMolecule& mol) const;

  /// CDFT settings parsed from the \<cdft\> options block in Initialize():
  /// atom indices and target charge only. The full
  /// HirshfeldPartition::Constraint needs the molecule and is built later by
  /// BuildCDFTConstraint.
  struct CDFTConstraintSpec {
    std::vector<Index> atom_indices;
    // Charge relative to the neutral fragment (sum of its nuclear charges);
    // +1.0 means one electron removed. BuildCDFTConstraint converts it to an
    // absolute electron count (CP2K's TARGET convention).
    double target_charge = 0.0;
    double initial_lambda = 0.0;
    // "warmstart" (default) or "fresh", see dftpackage.xml. Kept as a string
    // so that invalid values are rejected by the XML choices validation.
    std::string guess_strategy = "warmstart";
  };

  /// Build the HirshfeldPartition::Constraint for spec on mol. The weight
  /// matrix is the sum of BuildWeightMatrix over spec.atom_indices (Hirshfeld
  /// weights are additive, w_fragment(r) = sum_{i in fragment} w_i(r)). The
  /// absolute target population is sum_{i in fragment} Z_i -
  /// spec.target_charge.
  HirshfeldPartition::Constraint BuildCDFTConstraint(
      const QMMolecule& mol, const CDFTConstraintSpec& spec) const;

  /// Compute the classical nucleus-nucleus repulsion energy.
  double NuclearRepulsion(const QMMolecule& mol) const;
  /// Compute the classical interaction energy between nuclei and external
  /// multipoles.
  bool ExternalTermsCoveredByForces() const;
  Eigen::Vector3d AddExternalPotentialGradient(Orbitals& orb,
                                               const Eigen::MatrixXd& Dmat,
                                               Eigen::MatrixXd& grad) const;
  double ExternalRepulsion(
      const QMMolecule& mol,
      const std::vector<std::unique_ptr<StaticSite>>& multipoles) const;
  /// Average density-matrix elements over functions belonging to the same
  /// atomic shell.
  Eigen::MatrixXd SphericalAverageShells(const Eigen::MatrixXd& dmat,
                                         const AOBasis& dftbasis) const;

  /// Project the full-system Hamiltonian and densities onto the selected
  /// truncated active basis.
  void TruncateBasis(Orbitals& orb, std::vector<Index>& activeatoms,
                     Mat_p_Energy& H0,
                     Eigen::MatrixXd InitialActiveDensityMatrix,
                     Eigen::MatrixXd v_embedding,
                     Eigen::MatrixXd InitialInactiveMOs);

  /// Expand truncated active-region orbitals back into the full AO basis with
  /// zero padding.
  void TruncMOsFullBasis(Orbitals& orb, std::vector<Index> activeatoms,
                         std::vector<Index> numfuncpatom);
  /// Insert zero columns into an MO coefficient matrix at the requested
  /// position.
  Eigen::MatrixXd InsertZeroCols(Eigen::MatrixXd MOsMatrix, Index startidx,
                                 Index numofzerocols);
  /// Insert zero rows into an MO coefficient matrix at the requested position.
  Eigen::MatrixXd InsertZeroRows(Eigen::MatrixXd MOsMatrix, Index startidx,
                                 Index numofzerorows);

  /// Run the restricted closed-shell SCF loop and store the converged result.
  bool EvaluateClosedShell(Orbitals& orb, const Mat_p_Energy& H0,
                           const Vxc_Potential<Vxc_Grid>& vxcpotential);

  /// Run the unrestricted Kohn-Sham SCF loop and store alpha and beta orbitals
  /// separately.
  bool EvaluateUKS(Orbitals& orb, const Mat_p_Energy& H0,
                   const Vxc_Potential<Vxc_Grid>& vxcpotential);

  /// Assemble the total ground-state nuclear gradient (one-electron
  /// [kinetic + nuclear attraction] + overlap "Pulay force" + nuclear
  /// repulsion + RI-J Coulomb + RI-K exact exchange [hybrid functionals]
  /// + XC, LDA or GGA) from a converged density matrix and store it in
  /// the orbital container via Orbitals::setForces(), as the physical
  /// force (-dE/dR, matching the convention external tools such as ASE
  /// expect from a Calculator's getForces()).
  ///
  /// The overlap Pulay term, -tr(W dS/dR) with the energy-weighted density
  /// W, arises because C^T S C = I depends on the geometry through the basis
  /// functions; it is distinct from DFTGradient::PulayGradient, the
  /// basis-function term of the XC integral.
  ///
  /// The exchange gradient uses the asymmetric V^-1 RI fit, which gives the
  /// same exchange energy as the symmetric V^-1/2 fit in
  /// ERIs::CalculateEXX_mos (exact identity for positive-definite V), so no
  /// derivative of V^-1/2 is needed.
  ///
  /// Requires RI (auxbasis_name_ non-empty); RIJGradient/RIKGradient have no
  /// 4-centre implementation. Only called if compute_forces_ is set
  /// (\<xtpdft\>\<compute_forces\>true\</compute_forces\>\</xtpdft\>,
  /// default false), since it adds non-trivial cost to every SCF.
  void ComputeAndStoreForces(Orbitals& orb, const Eigen::MatrixXd& Dmat,
                             const Vxc_Potential<Vxc_Grid>& vxcpotential) const;

  /// UKS overlap Pulay gradient with W = W_alpha + W_beta (no factor of 2,
  /// unlike RKS). Separate method because it cannot be checked against a
  /// fixed-C finite difference: it accounts for the implicit R-dependence of
  /// C through orthonormality and is only valid at an SCF stationary point.
  /// test_dftengine_private.cc checks it against the RKS formula for
  /// alpha == beta.
  Eigen::MatrixXd ComputeOverlapPulayGradientUKS(
      const QMMolecule& mol, const tools::EigenSystem& MOs_alpha,
      const tools::EigenSystem& MOs_beta) const;

  /// Non-XC part of the UKS gradient (nuclear repulsion, one-electron,
  /// overlap Pulay, RI-J, RI-K), see ComputeAndStoreForcesUKS. Returns
  /// dE/dR (natoms x 3), not the force; the sign flip is done on storage.
  Eigen::MatrixXd ComputeNonXCGradientUKS(
      const QMMolecule& mol, const UKSConvergenceAcc::SpinDensity& Dspin,
      const tools::EigenSystem& MOs_alpha,
      const tools::EigenSystem& MOs_beta) const;

  /// UKS (open-shell) analog of ComputeAndStoreForces; stores the force via
  /// Orbitals::setForces().
  ///
  /// Terms: nuclear repulsion; one-electron [kinetic + nuclear attraction]
  /// and RI-J with D_total = D_alpha + D_beta; overlap Pulay with
  /// W = W_alpha + W_beta (spin densities are not pre-doubled); RI-K for
  /// hybrids as 0.5 * ScaHFX_ * [RIKGradient(C_alpha_occ) +
  /// RIKGradient(C_beta_occ)], the 0.5 because UKS exchange uses
  /// ERIs::CalculateEXX_dmat(P) = 0.5 * ERIs::CalculateEXX_mos(C) for
  /// P = C C^T; and XC (PulayGradientUKS + GridWeightGradientUKS, LDA and
  /// GGA, including the sigma_aa/sigma_ab/sigma_bb terms), checked against
  /// finite differences of IntegrateVXCSpin.
  void ComputeAndStoreForcesUKS(
      Orbitals& orb, const UKSConvergenceAcc::SpinDensity& Dspin,
      const tools::EigenSystem& MOs_alpha, const tools::EigenSystem& MOs_beta,
      const Vxc_Potential<Vxc_Grid>& vxcpotential) const;

  Logger* pLog_;

  // basis sets
  std::string auxbasis_name_;
  std::string dftbasis_name_;
  std::string ecp_name_;
  AOBasis dftbasis_;
  AOBasis auxbasis_;
  ECPAOBasis ecp_;

  Index fock_matrix_reset_;
  // Pre-screening
  double screening_eps_;
  // Eigenvalues of the AO overlap below this are removed from S^-1/2
  // (xtpdft.overlap_tolerance).
  double overlap_tolerance_ = 1e-8;
  // Shell pairs whose RI three-centre integrals are bounded by less than this
  // are not stored (xtpdft.ri_pair_threshold).
  double ri_pair_threshold_ = 1e-10;

  // numerical integration Vxc
  std::string grid_name_;

  // AO Matrices
  AOOverlap dftAOoverlap_;

  std::string initial_guess_;

  // Only used if initial_guess_ == "dimer_guess", see
  // BuildDimerGuessFromMonomerFiles.
  std::string dimer_guess_orbA_name_;
  std::string dimer_guess_orbB_name_;

  // Convergence
  Index numofelectrons_ = 0;
  Index max_iter_;
  ConvergenceAcc::options conv_opt_;
  // DIIS variables
  ConvergenceAcc conv_accelerator_;
  // Electron repulsion integrals
  ERIs ERIs_;
  // Wall-clock accounting, reported at the end of Evaluate()
  mutable DFTTimings timings_;
  bool warm_start_ = false;
  bool warm_started_ = false;
  DFTSetupCache* setup_cache_ = nullptr;
  std::string eris_key_;  // key of the RI integrals in ERIs_
  /// Identifies what the RI integrals depend on: basis sets (shell types,
  /// primitives, centres) and the pair threshold.
  std::string RISetupKey() const;
  /// Whether orb's MOs (computed in previous_basis) can serve as the guess
  /// for this calculation; if not, why not.
  bool UsableAsWarmStart(const Orbitals& orb, const std::string& previous_basis,
                         std::string& reason) const;

  // external charges
  std::vector<std::unique_ptr<StaticSite>>* externalsites_ = nullptr;

  // exchange and correlation
  double ScaHFX_ = 0.0;
  std::string xc_functional_name_;

  bool integrate_ext_density_ = false;
  // integrate external density
  std::string orbfilename_;
  std::string gridquality_;
  std::string state_;

  QMMolecule activemol_ =
      QMMolecule("molecule made of atoms participating in Active region", 1);

  Eigen::Vector3d extfield_ = Eigen::Vector3d::Zero();
  bool integrate_ext_field_ = false;
  // xtpdft.polarizability: static polarizability after the SCF
  bool compute_polarizability_ = false;
  Eigen::MatrixXd ext_potential_matrix_;

  std::string active_atoms_as_string_;
  ActiveRegion::Options active_growth_;
  double active_threshold_;
  double levelshift_;

  // truncation
  Eigen::MatrixXd H0_trunc_;
  Eigen::MatrixXd InitialActiveDmat_trunc_;
  Eigen::MatrixXd v_embedding_trunc_;
  bool truncate_;
  Index active_electrons_;
  double Total_E_full_;
  double E_nuc_;
  double truncation_threshold_;
  std::vector<Index> active_and_border_atoms_;
  std::vector<Index> numfuncpatom_;

  // QMEwald
  Vxc_Grid external_ewaldgrid_;
  bool has_ewaldgrid_ = false;
  double ewald_nuclear_energy_ = 0.0;
  Eigen::MatrixXd ewald_nuclear_gradient_;
  // setEnvironmentResponse
  std::vector<PolarSegment> env_segments_;
  double env_exp_damp_ = 0.39;
  ScreeningEnvironment screening_env_;
  // Spin-DFT Extension
  Index num_alpha_electrons_ = 0;
  Index num_beta_electrons_ = 0;
  Index num_docc_ = 0;
  Index num_socc_alpha_ = 0;
  Index spin_ = 1;
  Index charge_ = 0;
  bool force_uks_path_ = false;
  // UKS stability analysis after convergence: none, check, follow
  std::string stability_ = "check";
  Index stability_follows_ = 0;
  static constexpr Index kMaxStabilityFollows = 3;
  static constexpr double kStabilityThreshold = 1e-4;  // Ha
  // xtpdft.compute_forces: compute the nuclear gradient after the SCF.
  // Off by default because of its cost (one-electron and overlap
  // derivatives, RI-J, XC and, for hybrids, RI-K gradients).
  bool compute_forces_ = false;

  // CDFT constraints added to the UKS Fock matrix; empty (no-op) for
  // ordinary runs. Set by RunCDFT, which updates each lambda between
  // warm-started EvaluateUKS calls.
  std::vector<HirshfeldPartition::Constraint> constraints_;

  // CDFT outer-loop control, used only by RunCDFT. Read from
  // cdft.max_iterations/cdft.population_tolerance in Initialize() if
  // cdft.enabled; the defaults apply when RunCDFT is called directly.
  Index max_cdft_iterations_ = 50;
  double cdft_population_tolerance_ = 1.e-4;

  bool cdft_enabled_ = false;
  CDFTConstraintSpec cdft_constraint_spec_;
};

}  // namespace xtp
}  // namespace votca

#endif  // VOTCA_XTP_DFTENGINE_H
