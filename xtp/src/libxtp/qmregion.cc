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

#include <boost/algorithm/string.hpp>

// Local VOTCA includes
#include "votca/xtp/aogaussiansites.h"
#include "votca/xtp/aomatrix.h"
#include "votca/xtp/basisset.h"
#include "votca/xtp/citations.h"
#include "votca/xtp/classicalsegment.h"
#include "votca/xtp/density_integration.h"
#include "votca/xtp/dftengine.h"
#include "votca/xtp/eeinteractor.h"
#include "votca/xtp/environmentscreening.h"
#include "votca/xtp/ewaldregion.h"
#include "votca/xtp/gaussiankernel.h"
#include "votca/xtp/gwbse.h"
#include "votca/xtp/pmlocalization.h"
#include "votca/xtp/polarregion.h"
#include "votca/xtp/polarsite.h"
#include "votca/xtp/qmregion.h"
#include "votca/xtp/qmstate.h"
#include "votca/xtp/staticregion.h"
#include "votca/xtp/tddft.h"
#include "votca/xtp/vxc_grid.h"
#include <votca/tools/constants.h>

#include <algorithm>
#include <boost/format.hpp>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace votca {
namespace xtp {

void QMRegion::Initialize(const tools::Property& prop) {
  if (this->id_ != 0) {
    throw std::runtime_error(
        this->identify() +
        " must always be region 0. Currently only one qm region is possible.");
  }

  initstate_ = prop.get("state").as<QMState>();
  /*if (initstate_.Type() == QMStateType::Hole ||
      initstate_.Type() == QMStateType::Electron) {
    throw std::runtime_error(
        "Charged QM Regions are not implemented currently");
  }*/
  const std::string excitations = boost::algorithm::to_lower_copy(
      prop.ifExistsReturnElseReturnDefault<std::string>("excitations",
                                                        "gwbse"));
  if (excitations != "gwbse" && excitations != "tddft") {
    throw std::runtime_error("excitations: gwbse or tddft, not '" +
                             excitations + "'");
  }
  if (excitations == "tddft" && initstate_.Type().isExciton()) {
    // TDDFT excitations instead of GW-BSE: same state tracking, energies
    // and densities, on the BSE view of the TDDFT states
    do_tddft_ = true;
    tddftoptions_ =
        prop.exists("tddft") ? prop.get("tddft") : tools::Property();
    if (prop.exists("statetracker")) {
      tools::Property filter = prop.get("statetracker");
      statetracker_.setLogger(&log_);
      statetracker_.Initialize(filter);
      statetracker_.setInitialState(initstate_);
      statetracker_.PrintInfo();
    } else {
      throw std::runtime_error(
          "No statetracker options for excited states found");
    }
  } else if (excitations == "tddft" && initstate_.Type().isGWState()) {
    throw std::runtime_error("excitations tddft: state " +
                             initstate_.ToString() +
                             " is a quasiparticle level, which needs GW");
  } else if (initstate_.Type().isExciton() || initstate_.Type().isGWState()) {

    do_gwbse_ = true;
    gwbseoptions_ = prop.get("gwbse");
    if (prop.exists("statetracker")) {
      tools::Property filter = prop.get("statetracker");
      statetracker_.setLogger(&log_);
      statetracker_.Initialize(filter);
      statetracker_.setInitialState(initstate_);
      statetracker_.PrintInfo();
    } else {
      throw std::runtime_error(
          "No statetracker options for excited states found");
    }
  }

  if (initstate_.Type().isKSState()) {

    if (prop.exists("statetracker")) {
      tools::Property filter = prop.get("statetracker");
      statetracker_.setLogger(&log_);
      statetracker_.Initialize(filter);
      statetracker_.setInitialState(initstate_);
      statetracker_.PrintInfo();
    } else {
      throw std::runtime_error("No statetracker options for KS states found");
    }
  }

  grid_accuracy_for_ext_interaction_ =
      prop.get("grid_for_potential").as<std::string>();
  DeltaE_ = prop.get("tolerance_energy").as<double>();
  DeltaD_ = prop.get("tolerance_density").as<double>();
  DeltaDmax_ = prop.get("tolerance_density_max").as<double>();

  dftoptions_ = prop.get("dftpackage");
  if (initstate_.Type().isOpenShellState() &&
      dftoptions_.get("spin").as<Index>() < 2) {
    throw std::runtime_error(
        "State " + initstate_.ToString() +
        " belongs to an open-shell reference: set dftpackage.spin "
        "(multiplicity, e.g. 2 for a radical ion) and dftpackage.charge of "
        "the QM region.");
  }
  localize_options_ = prop.get("localize");
  relaxed_density_mode_ = boost::algorithm::to_lower_copy(
      prop.ifExistsReturnElseReturnDefault<std::string>("relaxed_density",
                                                        "auto"));
  boost::trim(relaxed_density_mode_);
  if (relaxed_density_mode_ == "1" || relaxed_density_mode_ == "yes") {
    relaxed_density_mode_ = "true";
  } else if (relaxed_density_mode_ == "0" || relaxed_density_mode_ == "no") {
    relaxed_density_mode_ = "false";
  }
  if (relaxed_density_mode_ != "auto" && relaxed_density_mode_ != "true" &&
      relaxed_density_mode_ != "false") {
    throw std::runtime_error("relaxed_density: auto, true or false, not '" +
                             relaxed_density_mode_ + "'");
  }
  compute_forces_ =
      prop.ifExistsReturnElseReturnDefault<bool>("compute_forces", false);
  polarization_mixing_ =
      prop.ifExistsReturnElseReturnDefault<double>("polarization_mixing", 0.0);
  if (!(polarization_mixing_ >= 0.0 && polarization_mixing_ < 1.0)) {
    throw std::runtime_error("polarization_mixing must be in [0, 1), got " +
                             std::to_string(polarization_mixing_));
  }
  const std::string polarization =
      prop.ifExistsReturnElseReturnDefault<std::string>(
          "environment_polarization", "state");
  if (polarization != "state" && polarization != "ground") {
    throw std::runtime_error("environment_polarization: state or ground, got " +
                             polarization);
  }
  polarize_ground_ = polarization == "ground";
  if (polarize_ground_ && relaxed_density_mode_ == "true") {
    throw std::runtime_error(
        "environment_polarization ground: the polar regions are converged "
        "against the ground state, relaxed_density does not apply");
  }
  if (compute_forces_) {
    if (dftoptions_.get("name").as<std::string>() != "xtp") {
      throw std::runtime_error("compute_forces: needs the xtp DFT package");
    }
    // ground-state forces with every DFT run (the last one is used)
    dftoptions_.get("xtpdft.compute_forces").value() = "true";
  }
  // after the segments were mapped (JobTopology pushes them back first)
  const std::string geometry =
      prop.ifExistsReturnElseReturnDefault<std::string>("geometry", "");
  if (!geometry.empty()) {
    ApplyGeometryFile(geometry);
  }
  const std::string guess =
      prop.ifExistsReturnElseReturnDefault<std::string>("guess", "");
  if (!guess.empty()) {
    LoadGuessOrbitals(guess);
  }

  if (prop.get("dftpackage.xtpdft.dft_in_dft.activeatoms")
          .as<std::string>()
          .size() != 0) {
    do_localize_ = true;
    do_dft_in_dft_ = true;
  }

  if (prop.exists("environment_screening")) {
    const tools::Property env = prop.get("environment_screening");
    screening_ = env.ifExistsReturnElseReturnDefault<bool>("enabled", true);
  }
  if (screening_) {
    const tools::Property env = prop.get("environment_screening");
    // Excitations are what the screening is for. A charged DFT run would
    // put the extra charge's polarization into the ground-state loop and
    // again into W; a plain ground-state or KS-level run has no GW-BSE to
    // screen.
    if (initstate_.Type() == QMStateType::Electron ||
        initstate_.Type() == QMStateType::Hole) {
      throw std::runtime_error(
          "environment_screening with state " + initstate_.ToString() +
          ": the charged DFT state would be polarized in the QM/MM loop and "
          "screened again in GW. Run the neutral molecule and ask for the "
          "quasiparticle level instead: state pqpN (or dqpN) with N the "
          "HOMO or LUMO index.");
    }
    if (!do_gwbse_) {
      throw std::runtime_error(
          "environment_screening needs a GW-BSE state (an exciton or a "
          "quasiparticle level); " +
          initstate_.ToString() + " has no GW-BSE calculation to screen.");
    }
    screening_include_kreac_ =
        env.ifExistsReturnElseReturnDefault<bool>("include_kreac", true);
    screening_shell_dielectric_ =
        env.ifExistsReturnElseReturnDefault<double>("shell_dielectric", 4.0);
    screening_site_width_ =
        env.ifExistsReturnElseReturnDefault<double>("site_width", 0.5);
    if (!(screening_site_width_ >= 0.0)) {
      throw std::runtime_error(
          "environment_screening: site_width must be >= 0 (0 for point "
          "sites), got " +
          std::to_string(screening_site_width_) + ".");
    }
    std::string shells =
        env.ifExistsReturnElseReturnDefault<std::string>("shell_regions", "");
    std::replace(shells.begin(), shells.end(), ',', ' ');
    std::istringstream in(shells);
    Index id;
    while (in >> id) {
      screening_shell_regions_.push_back(id);
    }
    XTP_LOG(Log::error, log_)
        << " Environment screening on: ground-state QM/MM loop, then one "
           "screened GW-BSE run. K_reac "
        << (screening_include_kreac_ ? "included" : "excluded")
        << ", shell dielectric " << screening_shell_dielectric_
        << ", site width " << screening_site_width_ << " alpha^(1/3)"
        << std::flush;
  }
  // relaxed_density: true requires it, auto (the default) uses it where
  // it is available and the unrelaxed density otherwise, false never.
  if (relaxed_density_mode_ != "false" && (do_gwbse_ || do_tddft_) &&
      !screening_ && !polarize_ground_) {
    const std::string why = RelaxedDensityUnavailable();
    if (why.empty()) {
      relaxed_density_ = true;
    } else if (relaxed_density_mode_ == "true") {
      throw std::runtime_error("relaxed_density: " + why);
    } else {
      XTP_LOG(Log::error, log_)
          << " The polar regions see the unrelaxed density of "
          << initstate_.ToString() << ": " << why << std::flush;
    }
  } else if (relaxed_density_mode_ == "true") {
    throw std::runtime_error(
        do_gwbse_ ? "relaxed_density: not available with "
                    "environment_screening (the screened GW-BSE energy has no "
                    "relaxed density yet)"
                  : "relaxed_density: needs a GW-BSE state (exciton or QP "
                    "level)");
  }
  if (relaxed_density_) {
    XTP_LOG(Log::error, log_)
        << " The polar regions see the relaxed density of "
        << initstate_.ToString() << " (relaxed_density "
        << relaxed_density_mode_ << ")" << std::flush;
  }
  // An exciton or a perturbative QP level of an open-shell reference in the
  // state-specific loop only with its relaxed density (UKS Z-vector); the
  // unrelaxed one is not offered there. With environment_screening the loop
  // sees the ground state.
  const QMStateType itype = initstate_.Type();
  const bool open_shell_state =
      itype == QMStateType::ExcitonUKS || itype.isSpinQPState();
  if (open_shell_state && !screening_ && !relaxed_density_ &&
      !polarize_ground_) {
    throw std::runtime_error(
        "State " + initstate_.ToString() +
        " (exciton or QP level of an open-shell reference) in the "
        "state-specific QM/MM loop needs its relaxed density (relaxed_density "
        "auto or true, pqpaN/pqpbN only"
        "; not available here: " +
        (relaxed_density_mode_ == "false" ? std::string("relaxed_density false")
                                          : RelaxedDensityUnavailable()) +
        "), environment_screening or environment_polarization ground.");
  }
  if (compute_forces_) {
    if (do_dft_in_dft_) {
      throw std::runtime_error(
          "compute_forces: not available with DFT-in-DFT embedding");
    }
    if (do_gwbse_ && initstate_.Type().isExciton() && !relaxed_density_ &&
        !polarize_ground_ && !screening_) {
      XTP_LOG(Log::error, log_)
          << TimeStamp()
          << " WARNING: compute_forces for an excited state without "
             "relaxed_density: the environment is converged against the "
             "unrelaxed density, so the forces at frozen environment "
             "moments are not the derivatives of the QM/MM energy; set "
             "relaxed_density true"
          << std::flush;
    }
  }
  if (compute_forces_ && do_tddft_) {
    throw std::runtime_error(
        "compute_forces: not implemented for TDDFT states (" +
        initstate_.ToString() + ")");
  }
  if (compute_forces_ && open_shell_state) {
    throw std::runtime_error(
        "compute_forces: not implemented for states of an open-shell "
        "reference (" +
        initstate_.ToString() + ")");
  }
}

// Why DFTEngine::RelaxedDensityMatrix cannot serve the tracked state with
// these options; empty if it can. Conditions that only show at run time
// (e.g. a non-positive RPA eigenvalue) still throw there.
std::string QMRegion::RelaxedDensityUnavailable() const {
  const QMStateType type = initstate_.Type();
  if (do_tddft_) {
    // DFTEngine::RelaxedDensityMatrixTDDFT: the TDDFT run must use the
    // functional, grid and auxiliary basis of the ground state
    const std::string grid = tddftoptions_.ifExistsReturnElseReturnDefault<
        std::string>("integration_grid", "");
    const std::string aux =
        tddftoptions_.ifExistsReturnElseReturnDefault<std::string>(
            "auxbasisset", "");
    if (!grid.empty() &&
        grid != dftoptions_.ifExistsReturnElseReturnDefault<std::string>(
                    "xtpdft.integration_grid", "")) {
      return "needs the integration grid of the ground state (no "
             "tddft.integration_grid)";
    }
    if (!aux.empty() &&
        aux != dftoptions_.ifExistsReturnElseReturnDefault<std::string>(
                   "auxbasisset", "")) {
      return "needs the auxiliary basis of the ground state (no "
             "tddft.auxbasisset)";
    }
  } else if (type != QMStateType::Singlet && type != QMStateType::Triplet &&
             type != QMStateType::PQPstate &&
             type != QMStateType::ExcitonUKS &&
             type != QMStateType::PQPstateAlpha &&
             type != QMStateType::PQPstateBeta) {
    return "only for BSE excitons (singlets, triplets, UKS excitons) and "
           "perturbative QP levels (pqpN, pqpaN, pqpbN), not " +
           type.ToLongString();
  }
  if (do_dft_in_dft_) {
    return "not with DFT-in-DFT embedding";
  }
  if (dftoptions_.get("name").as<std::string>() != "xtp") {
    return "needs the xtp DFT package";
  }
  if (dftoptions_
          .ifExistsReturnElseReturnDefault<std::string>("auxbasisset", "")
          .empty()) {
    return "needs an auxiliary basis (dftpackage.auxbasisset)";
  }
  if (!dftoptions_.ifExistsReturnElseReturnDefault<std::string>("ecp", "")
           .empty()) {
    return "ECPs are not supported";
  }
  if (do_tddft_) {
    return "";
  }
  if (gwbseoptions_.ifExistsReturnElseReturnDefault<bool>("bse.use_Hqp_offdiag",
                                                          false)) {
    return "needs bse.use_Hqp_offdiag false";
  }
  if (gwbseoptions_.ifExistsReturnElseReturnDefault<bool>("gw.do_qsgw",
                                                          false)) {
    return "QSGW is not supported";
  }
  return "";
}

void QMRegion::SaveReferenceOrbitals() {
  if (!do_dft_in_dft_ || orb_.isOpenShell()) {
    return;
  }
  reference_.mos = orb_.MOs();
  reference_.occupied = orb_.getNumberOfAlphaElectrons();
  reference_.set = true;
}

void QMRegion::RestoreReferenceOrbitals() {
  if (!reference_.set) {
    return;
  }
  orb_.MOs() = reference_.mos;
  orb_.setNumberOfOccupiedLevels(reference_.occupied);
  orb_.setNumberOfOccupiedLevelsBeta(reference_.occupied);
  orb_.setNumberOfAlphaElectrons(reference_.occupied);
  orb_.setNumberOfBetaElectrons(reference_.occupied);
}

InactiveScreeningInput QMRegion::PrepareOrbitalsForGWBSE() {
  citations::Cite("Baumeier:2014");
  citations::Cite("Tirimbo:2020b");
  citations::Cite("Tirimbo:2024a");
  // open shells: UKS GW-BSE (xuN states), not with DFT-in-DFT and not for
  // a restricted open-shell reference
  if (orb_.isOpenShell() &&
      (do_dft_in_dft_ || !orb_.hasUnrestrictedOrbitals())) {
    throw std::runtime_error(
        "GWBSE for open-shell systems needs unrestricted (UKS) orbitals and "
        "no DFT-in-DFT embedding");
  }
  const InactiveScreeningInput::Mode inactive_mode =
      InactiveScreeningInput::Parse(
          gwbseoptions_.ifExistsReturnElseReturnDefault<std::string>(
              "inactive_screening", "none"));
  if (inactive_mode != InactiveScreeningInput::Mode::None && !do_dft_in_dft_) {
    throw std::runtime_error(
        "gwbse.inactive_screening needs a projection-based embedding "
        "(dftpackage.xtpdft.dft_in_dft).");
  }
  InactiveScreeningInput inactive;
  if (do_dft_in_dft_) {
    Index active_electrons = orb_.getNumOfActiveElectrons();

    if (active_electrons % 2 != 0) {
      throw std::runtime_error(
          "DFT-in-DFT embedded GWBSE currently supports only closed-shell "
          "active spaces with an even number of electrons");
    }

    // from the full MOs of this iteration's reference calculation, which
    // the embedded ones replace below
    inactive = InactiveScreening::Prepare(
        orb_, inactive_mode,
        gwbseoptions_.ifExistsReturnElseReturnDefault<bool>(
            "inactive_screening_complete_g", false),
        gwbseoptions_.ifExistsReturnElseReturnDefault<double>(
            "inactive_screening_radius", 0.0) *
            tools::conv::ang2bohr);
    orb_.MOs() = orb_.getEmbeddedMOs();

    Index active_occ = active_electrons / 2;
    if (inactive.complete_g) {
      // inactive occupied levels in front of the active ones
      orb_.MOs() = InactiveScreening::CompleteGOrbitals(orb_.getEmbeddedMOs(),
                                                        active_occ, inactive);
      active_occ += inactive.n_inactive;
    }

    // Restricted closed-shell rewrite of the embedded orbital object
    orb_.setNumberOfOccupiedLevels(active_occ);
    orb_.setNumberOfOccupiedLevelsBeta(active_occ);
    orb_.setNumberOfAlphaElectrons(active_occ);
    orb_.setNumberOfBetaElectrons(active_occ);
    orb_.setChargeAndSpin(orb_.getCharge(), 1);
  }
  return inactive;
}

Index QMRegion::ReferenceCharge() const {
  if (initstate_.Type() == QMStateType::Electron) {
    return -1;
  } else if (initstate_.Type() == QMStateType::Hole) {
    return +1;
  } else if (initstate_.Type().isOpenShellState()) {
    return dftoptions_.get("charge").as<Index>();
  }
  return 0;
}

double QMRegion::StateEnergy(const QMState& state) const {
  if (state.Type().isExciton()) {
    return orb_.getExcitedStateEnergy(state);
  }
  if (state.Type().isSpinQPState()) {
    // a level of one spin of the ion: remove an electron from an occupied
    // level of that spin, add one to an empty one
    const Index homo =
        state.Type().isBetaQPState() ? orb_.getHomoBeta() : orb_.getHomoAlpha();
    return (state.StateIdx() > homo) ? orb_.getExcitedStateEnergy(state)
                                     : -orb_.getExcitedStateEnergy(state);
  }
  // quasiparticle: adding an electron to an unoccupied level, removing one
  // from an occupied level
  if (state.StateIdx() > orb_.getHomo()) {
    return orb_.getExcitedStateEnergy(state);
  }
  return -orb_.getExcitedStateEnergy(state);
}

ScreeningEnvironment QMRegion::BuildScreeningEnvironment(
    const std::vector<std::unique_ptr<Region>>& regions) const {
  ScreeningEnvironment env;
  env.shell_dielectric = screening_shell_dielectric_;
  env.include_kreac = screening_include_kreac_;
  env.site_width = screening_site_width_;
  bool have_damp = false;
  PolarRegion Polardummy(0, log_);
  for (const std::unique_ptr<Region>& reg : regions) {
    if (reg->identify() != Polardummy.identify()) {
      continue;
    }
    const PolarRegion& polar = dynamic_cast<const PolarRegion&>(*reg);
    const bool shell =
        std::find(screening_shell_regions_.begin(),
                  screening_shell_regions_.end(),
                  polar.getId()) != screening_shell_regions_.end();
    if (shell) {
      if (polar.hasChargeResponse()) {
        throw std::runtime_error(
            "environment_screening: shell region " +
            std::to_string(polar.getId()) +
            " has charge-response segments; a shell responds with "
            "alpha/epsilon per site, which has no induced charges. Use "
            "Thole segments there.");
      }
      env.shell_segments.insert(env.shell_segments.end(), polar.begin(),
                                polar.end());
      continue;
    }
    if (have_damp && polar.ExpDamp() != env.exp_damp) {
      throw std::runtime_error(
          "environment_screening: the explicit polar regions respond as one "
          "coupled Thole system and must share exp_damp; found " +
          std::to_string(env.exp_damp) + " and " +
          std::to_string(polar.ExpDamp()) + ".");
    }
    env.exp_damp = polar.ExpDamp();
    have_damp = true;
    env.explicit_segments.insert(env.explicit_segments.end(), polar.begin(),
                                 polar.end());
  }
  for (Index id : screening_shell_regions_) {
    const bool is_polar = std::any_of(
        regions.begin(), regions.end(),
        [&](const std::unique_ptr<Region>& reg) {
          return reg->getId() == id && reg->identify() == Polardummy.identify();
        });
    if (!is_polar) {
      throw std::runtime_error("environment_screening: shell region " +
                               std::to_string(id) +
                               " is not a polar region of this job.");
    }
  }
  if (env.empty()) {
    XTP_LOG(Log::error, log_)
        << TimeStamp()
        << " WARNING: environment_screening is on but there is no polar "
           "region; GW-BSE runs unscreened."
        << std::flush;
  }
  return env;
}

std::string QMRegion::ScreeningAuxBasisName() const {
  // The auxiliary basis GWBSE::Initialize will pick: the DFT run's own
  // (dftpackage.auxbasisset), else gwbse.auxbasisset, else aux-<basis>.
  if (dftoptions_.exists("auxbasisset") &&
      !dftoptions_.get("auxbasisset").as<std::string>().empty()) {
    return dftoptions_.get("auxbasisset").as<std::string>();
  }
  if (gwbseoptions_.exists("auxbasisset") &&
      !gwbseoptions_.get("auxbasisset").as<std::string>().empty()) {
    return gwbseoptions_.get("auxbasisset").as<std::string>();
  }
  return "aux-" + dftoptions_.get("basisset").as<std::string>();
}

void QMRegion::CheckScreeningEnvironment(
    const std::vector<std::unique_ptr<Region>>& regions) const {
  if (!screening_) {
    return;
  }
  // R depends on the QM atoms, the auxiliary basis on them and the polar
  // sites -- none of which the QM/MM loop changes -- so it is checked
  // here, before the loop, rather than after the ground state has
  // converged. Failing now costs seconds; failing in EvaluateScreenedGWBSE
  // costs the whole loop.
  const ScreeningEnvironment env = BuildScreeningEnvironment(regions);
  if (env.empty()) {
    return;
  }
  const std::string auxname = ScreeningAuxBasisName();
  BasisSet bs;
  bs.Load(auxname);
  AOBasis auxbasis;
  auxbasis.Fill(bs, orb_.QMAtoms());
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Checking the screening environment (" << auxname
      << ", " << auxbasis.AOBasisSize() << " functions)" << std::flush;
  const ScreeningCheck check = EnvironmentScreening::Check(
      auxbasis, orb_.QMAtoms(), env, EnvironmentScreening::Metric(auxbasis));
  if (!check.ok()) {
    throw std::runtime_error(
        "environment_screening: 1 + R is not positive definite (lowest "
        "eigenvalue of R " +
        std::to_string(check.lowest) +
        "): the environment would screen some charge fluctuation of the QM "
        "region by more than the fluctuation itself. Diagnosis:\n" +
        check.report);
  }
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Screening environment is stable: lowest eigenvalue "
      << "of R " << check.lowest << " (must be > -1)" << std::flush;
  XTP_LOG(Log::info, log_) << check.report << std::flush;
}

void QMRegion::EvaluateScreenedGWBSE(
    std::vector<std::unique_ptr<Region>>& regions) {
  if (!screening_) {
    return;
  }
  if (orb_.getCalculationType() == "Truncated") {
    throw std::runtime_error(
        "environment_screening is not implemented for truncated active "
        "regions.");
  }

  const ScreeningEnvironment env = BuildScreeningEnvironment(regions);

  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Running environment-screened GW-BSE" << std::flush;
  const double e_dft = orb_.getDFTTotalEnergy();
  RestoreReferenceOrbitals();
  InactiveScreeningInput inactive = PrepareOrbitalsForGWBSE();
  GWBSE gwbse(orb_);
  gwbse.setLogger(&log_);
  gwbse.setInactiveScreening(std::move(inactive));
  gwbse.Initialize(gwbseoptions_);
  gwbse.setScreeningEnvironment(env);
  gwbse.Evaluate();
  const QMState state = statetracker_.CalcStateAndUpdate(orb_);
  const double energy = e_dft + StateEnergy(state);
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Screened state " << state.ToString() << ": "
      << std::setprecision(10) << StateEnergy(state) * tools::conv::hrt2ev
      << " eV, region energy " << energy << " Hartree" << std::flush;
  E_hist_.push_back(energy);
  screened_state_ = state;
  screened_done_ = true;
}

void QMRegion::AppendScreenedSiteEnergies(tools::Property& prop) const {
  if (!screened_done_) {
    return;
  }
  // Site energies as -j read stores them: the energy of the state relative
  // to the neutral ground state of the same environment, in eV. One
  // screened job provides all of them, from one GW(-BSE) run on top of
  // the converged ground state:
  //   h: E_h - E_n = -eps_HOMO    e: E_e - E_n = eps_LUMO
  //   s/t: Omega of the tracked exciton, if the job's state is one.
  // Quasiparticle energies are the diagonalized ones (DQP) if available.
  if (orb_.hasUnrestrictedOrbitals()) {
    // An open-shell (ion) reference: the exciton energy on top of it, in
    // eV. No e/h/s/t: those are site energies relative to a neutral closed
    // shell, which -j read differences; xu is reported only.
    tools::Property& out = prop.add("screened_site_energies", "");
    if (screened_state_.Type() == QMStateType::ExcitonUKS) {
      out.add("xu", std::to_string(StateEnergy(screened_state_) *
                                   tools::conv::hrt2ev));
    } else if (screened_state_.Type().isSpinQPState()) {
      // removing an electron from (adding one to) a level of the ion: the
      // ionization energy (minus the affinity) of the ion, as h (e)
      out.add("qp", std::to_string(StateEnergy(screened_state_) *
                                   tools::conv::hrt2ev));
    }
    out.add("state", screened_state_.ToString());
    return;
  }
  const Index homo = orb_.getHomo();
  auto qp = [&](Index level) {
    const std::string kind = orb_.hasQPdiag() ? "dqp" : "pqp";
    return orb_.getExcitedStateEnergy(QMState(kind + std::to_string(level)));
  };
  tools::Property& out = prop.add("screened_site_energies", "");
  out.add("h", std::to_string(-qp(homo) * tools::conv::hrt2ev));
  out.add("e", std::to_string(qp(homo + 1) * tools::conv::hrt2ev));
  if (screened_state_.Type() == QMStateType::Singlet) {
    out.add("s",
            std::to_string(StateEnergy(screened_state_) * tools::conv::hrt2ev));
  } else if (screened_state_.Type() == QMStateType::Triplet) {
    out.add("t",
            std::to_string(StateEnergy(screened_state_) * tools::conv::hrt2ev));
  }
  out.add("state", screened_state_.ToString());
}

// helper function to hand the grid changable over to Ewald
std::vector<Eigen::Vector3d> QMRegion::copyEwaldGrid() {

  std::vector<const Eigen::Vector3d*> src = ewaldgrid_.getGridpoints();
  std::vector<Eigen::Vector3d> dst(src.size());
  std::transform(src.begin(), src.end(), dst.begin(),
                 [](const Eigen::Vector3d* v) { return *v; });
  return dst;
}

void QMRegion::PrepareEwaldPotentialGrid() {

  // purpose: prepare a grid integration object that can
  // - hand over the grid to Ewald
  // - after Ewald calculates the potential at the grid points, be put into
  // xtpdft
  //
  // The grid name is xtpdft's own integration_grid, NOT grid_for_potential.
  // That is a constraint, not a preference: what comes back from Ewald is a
  // potential VALUE at each quadrature point, and DFTEngine forms <rho|phi>
  // on the grid it rebuilds from grid_name_, which is this same key. A
  // different quality here gives a different number of boxes and a
  // different number of points per box, and the size checks on the
  // DFTEngine side would throw. grid_for_potential governs the opposite
  // direction -- the QM density's influence outward on classical regions,
  // in ApplyQMFieldToPolarSegments -- and has no business here.
  if (orb_.QMAtoms().size() == 0) {
    throw std::runtime_error(
        "QMRegion::PrepareEwaldPotentialGrid: the region holds no atoms. The "
        "grid is built over the QM molecule, so this must run after the "
        "region has been filled.");
  }
  std::string dftbasis_name = dftoptions_.get("basisset").as<std::string>();
  std::string grid_name =
      dftoptions_.get("xtpdft.integration_grid").as<std::string>();
  QMMolecule mol = orb_.QMAtoms();
  BasisSet bs;
  bs.Load(dftbasis_name);
  AOBasis dftbasis;
  dftbasis.Fill(bs, mol);
  ewaldgrid_.GridSetup(grid_name, mol, dftbasis);
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Constructed Grid for Integration of Ewald Potential"
      << std::flush;
  // Vxc_Potential<Vxc_Grid> vxc(grid);
  ewald_grid_ready_ = true;
  return;
}

bool QMRegion::Converged() const {
  if (!E_hist_.filled()) {
    return false;
  }

  const double Echange = E_hist_.getDiff();
  const Eigen::MatrixXd diff_ao = Dmat_hist_.getDiff();
  const double n = double(diff_ao.cols());
  // The density change is measured in the Loewdin-orthonormalised basis,
  // S^1/2 dD S^1/2. In the AO basis, a near-linearly dependent basis lets
  // density-matrix elements move a lot along near-redundant directions while
  // the density itself hardly changes (C60/def2-TZVP: max change ~170 times
  // the RMS), which made the max criterion decide the convergence alone.
  const bool orthonormal = overlap_sqrt_.rows() == diff_ao.rows();
  const Eigen::MatrixXd diff =
      orthonormal ? Eigen::MatrixXd(overlap_sqrt_ * diff_ao * overlap_sqrt_)
                  : diff_ao;
  const double Dchange = diff.norm() / n;
  const double Dmax = diff.cwiseAbs().maxCoeff();
  std::string info = "not converged";
  bool converged = false;
  if (Dchange < DeltaD_ && Dmax < DeltaDmax_ && std::abs(Echange) < DeltaE_) {
    info = "converged";
    converged = true;
  }
  std::ostringstream measure;
  if (orthonormal) {
    measure << " (orthonormal basis; AO basis: RMS " << diff_ao.norm() / n
            << " Max " << diff_ao.cwiseAbs().maxCoeff() << ")";
  } else {
    measure << " (AO basis)";
  }
  XTP_LOG(Log::error, log_)
      << " Region:" << this->identify() << " " << this->getId() << " is "
      << info << " deltaE=" << Echange << " RMS Dmat=" << Dchange
      << " MaxDmat=" << Dmax << measure.str() << std::flush;
  return converged;
}

void QMRegion::Evaluate(std::vector<std::unique_ptr<Region>>& regions) {

  std::vector<double> interact_energies = ApplyInfluenceOfOtherRegions(regions);
  double e_ext =
      std::accumulate(interact_energies.begin(), interact_energies.end(), 0.0);
  XTP_LOG(Log::info, log_)
      << TimeStamp()
      << " Calculated interaction potentials with other regions. E[hrt]= "
      << e_ext << std::flush;
  XTP_LOG(Log::info, log_) << "Writing inputs" << std::flush;

  qmpackage_->setCharge(ReferenceCharge());
  qmpackage_->setRunDir(workdir_);
  // PbE: start from the previous full reference, not the embedded MOs
  RestoreReferenceOrbitals();
  qmpackage_->WriteInputFile(orb_);

  // Attach the periodic background to xtpdft as a potential sampled on
  // the integration grid. This used to be one of two routes -- the other
  // handed over multipole moments and k-vectors for the engine to build
  // its own AO matrices from -- but nothing ever set that one up, so it
  // has been removed. See the git history of this file if it is ever
  // wanted back.
  if (ewald_grid_ready_) {
    if (qmpackage_->getPackageName() != "xtp") {
      throw std::runtime_error("QMEwald can only run with XTP as qmpackage.");
    }
    qmpackage_->setEwaldgrid(ewaldgrid_);
    qmpackage_->setEwaldNuclearEnergy(ewald_nuclear_energy_);
    if (ewald_nuclear_gradient_.size() > 0) {
      qmpackage_->setEwaldNuclearGradient(ewald_nuclear_gradient_);
    }
  }

  // From the second inter-region iteration on, only the environment has
  // changed: start the SCF from the previous iteration's orbitals.
  const bool warm_start = (E_hist_.filled() || guess_loaded_) && orb_.hasMOs();
  qmpackage_->setWarmStart(warm_start);
  // From the second inter-region iteration on, the inner SCF only needs to
  // be converged a factor 10 beyond what the outer loop resolves: its
  // energy error is second order in the density error, and its density
  // error stays below the outer density tolerance. Not with GW-BSE, which
  // takes the orbitals as they are; capped at 1e-5 in both.
  if (warm_start && E_hist_.filled() && !do_gwbse_) {
    qmpackage_->setSCFToleranceFloor(std::min(0.1 * DeltaE_, 1e-5),
                                     std::min(0.1 * DeltaD_, 1e-5));
  }
  // Basis sets and geometry stay the same over the inter-region iterations:
  // keep the RI integrals and the Ewald potential matrix for the next one.
  // Not with GW-BSE, whose own three-centre integrals would come on top of
  // the cached ones in memory. The cache lives here because Reset()
  // recreates the QM package every iteration.
  if (!do_gwbse_) {
    if (!setup_cache_) {
      setup_cache_ = std::make_shared<DFTSetupCache>();
    }
    qmpackage_->setSetupCache(setup_cache_);
  }

  XTP_LOG(Log::error, log_) << "Running DFT calculation" << std::flush;
  bool run_success = qmpackage_->Run();
  if (!run_success) {
    info_ = false;
    errormsg_ = "DFT-run failed";
    return;
  }

  bool Logfile_parse = qmpackage_->ParseLogFile(orb_);
  if (!Logfile_parse) {
    info_ = false;
    errormsg_ = "Parsing DFT logfile failed.";
    return;
  }
  bool Orbfile_parse = qmpackage_->ParseMOsFile(orb_);
  if (!Orbfile_parse) {
    info_ = false;
    errormsg_ = "Parsing DFT orbfile failed.";
    return;
  }
  SaveReferenceOrbitals();
  if (do_localize_) {
    if (orb_.isOpenShell()) {
      throw std::runtime_error(
          "MO localization not implemented for open-shell systems");
    }
    PMLocalization pml(log_, localize_options_);
    pml.computePML(orb_);
  }
  QMMolecule originalmol = orb_.QMAtoms();
  if (do_dft_in_dft_) {
    if (orb_.isOpenShell()) {
      throw std::runtime_error(
          "DFT-in-DFT not implemented for open-shell systems");
    }
    // this only works with XTPDFT, so locally override global qmpackage_
    std::unique_ptr<QMPackage> xtpdft =
        std::unique_ptr<QMPackage>(QMPackageFactory().Create("xtp"));
    xtpdft->setLog(&log_);
    xtpdft->Initialize(dftoptions_);
    xtpdft->setRunDir(workdir_);
    xtpdft->setCharge(ReferenceCharge());

    std::vector<double> energies = std::vector<double>(regions.size(), 0.0);
    for (std::unique_ptr<Region>& reg : regions) {
      Index id = reg->getId();
      if (id == this->getId()) {
        continue;
      }

      StaticRegion Staticdummy(0, log_);
      PolarRegion Polardummy(0, log_);
      XTP_LOG(Log::error, log_)
          << TimeStamp() << " Evaluating interaction between "
          << this->identify() << " " << this->getId() << " and "
          << reg->identify() << " " << reg->getId() << std::flush;
      if (reg->identify() == Staticdummy.identify()) {
        StaticRegion* staticregion = dynamic_cast<StaticRegion*>(reg.get());
        xtpdft->AddRegion(*staticregion);
      } else if (reg->identify() == Polardummy.identify()) {
        PolarRegion* polarregion = dynamic_cast<PolarRegion*>(reg.get());
        xtpdft->AddRegion(*polarregion);
      } else {
        throw std::runtime_error(
            "Interaction of regions with types:" + this->identify() + " and " +
            reg->identify() + " not implemented");
      }
    }

    e_ext = std::accumulate(interact_energies.begin(), interact_energies.end(),
                            0.0);
    XTP_LOG(Log::info, log_)
        << TimeStamp()
        << " Calculated interaction potentials with other regions. E[hrt]= "
        << e_ext << std::flush;
    XTP_LOG(Log::info, log_) << "Writing inputs" << std::flush;
    xtpdft->WriteInputFile(orb_);
    bool active_run = xtpdft->RunActiveRegion();
    if (!active_run) {
      throw std::runtime_error("\n DFT in DFT embedding failed. Stopping!");
    }
    Logfile_parse = xtpdft->ParseLogFile(orb_);
    if (!Logfile_parse) {
      throw std::runtime_error("\n Parsing DFT logfile failed. Stopping!");
    }
  }

  QMState state = QMState("groundstate");
  double energy = orb_.getDFTTotalEnergy();

  if (initstate_.Type().isKSState()) {
    state = statetracker_.CalcStateAndUpdate(orb_);
    // if unoccupied, add QP level energy
    if (state.StateIdx() > orb_.getHomo()) {
      energy += orb_.getExcitedStateEnergy(state);
    } else {
      // if unoccupied, subtract QP level energy
      energy -= orb_.getExcitedStateEnergy(state);
    }
  }

  // With environment screening the loop converges the ground state only;
  // GW-BSE runs once afterwards (EvaluateScreenedGWBSE).
  if (do_gwbse_ && !screening_) {
    InactiveScreeningInput inactive = PrepareOrbitalsForGWBSE();
    GWBSE gwbse(orb_);
    gwbse.setLogger(&log_);
    gwbse.setInactiveScreening(std::move(inactive));
    gwbse.Initialize(gwbseoptions_);
    gwbse.Evaluate();
    relaxed_dmat_valid_ = false;
    state = statetracker_.CalcStateAndUpdate(orb_);
    energy += StateEnergy(state);
  }
  if (do_tddft_) {
    if (do_dft_in_dft_) {
      throw std::runtime_error(
          "excitations tddft: not for DFT-in-DFT embedding");
    }
    TDDFT tddft(orb_);
    tddft.setLogger(&log_);
    tddft.Initialize(tddftoptions_);
    tddft.Evaluate();
    tddft_view_ = orb_.TDDFTView();
    relaxed_dmat_valid_ = false;
    state = statetracker_.CalcStateAndUpdate(tddft_view_);
    energy += tddft_view_.getExcitedStateEnergy(state);
  }
  // If truncation was enabled then rewrite full basis/aux-basis, MOs in full
  // basis and full QMAtoms
  if (orb_.getCalculationType() == "Truncated") {
    orb_.MOs().eigenvectors() = orb_.getTruncMOsFullBasis();
    orb_.QMAtoms().clearAtoms();
    orb_.QMAtoms() = originalmol;
    orb_.SetupDftBasis(orb_.getDftBasis().Name());
    orb_.SetupAuxBasis(orb_.getAuxBasis().Name());
  }
  E_hist_.push_back(energy);

  Dmat_hist_.push_back(StateDensity(state));
  // the density the polar regions are polarized by in the next step
  // (ApplyQMFieldToPolarSegments): mixed with the previous one
  const Eigen::MatrixXd& dnew = Dmat_hist_.back();
  if (polarization_mixing_ > 0.0 && polarizing_dmat_.rows() == dnew.rows() &&
      polarizing_dmat_.cols() == dnew.cols()) {
    polarizing_dmat_ = (1.0 - polarization_mixing_) * dnew +
                       polarization_mixing_ * polarizing_dmat_;
  } else {
    polarizing_dmat_ = dnew;
  }
  UpdateOverlapSqrt();
  return;
}

Eigen::MatrixXd QMRegion::StateDensity(const QMState& state) const {
  const bool relaxable = state.Type().isExciton() ||
                         state.Type() == QMStateType::PQPstate ||
                         state.Type() == QMStateType::PQPstateAlpha ||
                         state.Type() == QMStateType::PQPstateBeta;
  if (polarize_ground_ && relaxable) {
    return orb_.DensityMatrixGroundState();
  }
  if (!relaxed_density_ || !relaxable) {
    return ExcitedStateOrbitals().DensityMatrixFull(state);
  }
  if (!relaxed_dmat_valid_ || !(relaxed_dmat_state_ == state)) {
    DFTEngine dft;
    dft.setLogger(&log_);
    tools::Property dftoptions = dftoptions_;  // Initialize takes non-const
    dft.Initialize(dftoptions);
    relaxed_dmat_ = do_tddft_
                        ? dft.RelaxedDensityMatrixTDDFT(orb_, state)
                        : dft.RelaxedDensityMatrix(orb_, state, gwbseoptions_);
    relaxed_dmat_state_ = state;
    relaxed_dmat_valid_ = true;
    const Eigen::MatrixXd unrelaxed =
        ExcitedStateOrbitals().DensityMatrixFull(state);
    AOOverlap overlap;
    overlap.Fill(orb_.getDftBasis());
    AODipole dipole;
    dipole.setCenter(orb_.QMAtoms().getPos());
    dipole.Fill(orb_.getDftBasis());
    Eigen::Vector3d change;
    for (Index k = 0; k < 3; ++k) {
      change(k) =
          -(dipole.Matrix()[k].cwiseProduct(relaxed_dmat_ - unrelaxed)).sum();
    }
    XTP_LOG(Log::error, log_)
        << TimeStamp() << " Relaxed density of " << state.ToString()
        << ": electronic dipole change by the relaxation (e*bohr) "
        << change.transpose() << std::flush;
  }
  return relaxed_dmat_;
}

void QMRegion::UpdateOverlapSqrt() {
  if (overlap_sqrt_.rows() == Dmat_hist_.back().rows()) {
    return;
  }
  overlap_sqrt_.resize(0, 0);
  if (orb_.getBasisSetSize() != Dmat_hist_.back().rows() ||
      orb_.getDFTbasisName().empty()) {
    return;  // no matching basis to orthonormalise with: AO measure
  }
  AOOverlap overlap;
  try {
    overlap.Fill(orb_.getDftBasis());
  } catch (const std::runtime_error&) {
    return;
  }
  if (overlap.Matrix().rows() != Dmat_hist_.back().rows()) {
    return;
  }
  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(overlap.Matrix());
  overlap_sqrt_ = es.eigenvectors() *
                  es.eigenvalues().cwiseMax(0.0).cwiseSqrt().asDiagonal() *
                  es.eigenvectors().transpose();
}

void QMRegion::push_back(const QMMolecule& mol) {
  if (orb_.QMAtoms().size() == 0) {
    orb_.QMAtoms() = mol;
  } else {
    orb_.QMAtoms().AddContainer(mol);
  }
  size_++;
}

double QMRegion::charge() const {
  double charge = 0.0;
  if (!do_gwbse_) {
    Index nuccharge = 0;
    for (const QMAtom& a : orb_.QMAtoms()) {
      nuccharge += a.getNuccharge();
    }

    Index electrons = orb_.getNumberOfAlphaElectrons();
    if (orb_.isOpenShell()) {
      electrons += orb_.getNumberOfBetaElectrons();
    } else {
      electrons *= 2;
    }

    charge = double(nuccharge - electrons);
  } else {
    QMState state = statetracker_.InitialState();
    if (state.Type().isSpinQPState()) {
      const Index homo = state.Type().isBetaQPState() ? orb_.getHomoBeta()
                                                      : orb_.getHomoAlpha();
      charge =
          double(ReferenceCharge()) + ((state.StateIdx() <= homo) ? 1.0 : -1.0);
    } else if (state.Type().isExciton()) {
      // an exciton of the reference: neutral, or the ion of an xuN state
      charge = double(ReferenceCharge());
    } else if (state.Type().isSingleParticleState() ||
               state.Type().isKSState()) {
      if (state.StateIdx() <= orb_.getHomo()) {
        charge = +1.0;
      } else {
        charge = -1.0;
      }
    }
  }
  return charge;
}

void QMRegion::AppendResult(tools::Property& prop) const {
  prop.add("E_total", std::to_string(E_hist_.back() * tools::conv::hrt2ev));
  if (do_gwbse_ || do_tddft_) {
    prop.add("Initial_State", statetracker_.InitialState().ToString());
    prop.add("Final_State",
             statetracker_.CalcState(ExcitedStateOrbitals()).ToString());
    if (do_tddft_) {
      prop.add("excitations", "TDDFT");
    }
  }
  if (forces_.rows() > 0) {
    tools::Property& forces = prop.add("forces", "");
    forces.setAttribute("state", forces_state_.ToString());
    forces.setAttribute("unit", "Hartree/Bohr");
    for (Index a = 0; a < forces_.rows(); ++a) {
      tools::Property& atom =
          forces.add("atom", (boost::format("%1$+1.8e %2$+1.8e %3$+1.8e") %
                              forces_(a, 0) % forces_(a, 1) % forces_(a, 2))
                                 .str());
      atom.setAttribute("id", a);
      atom.setAttribute("element", orb_.QMAtoms()[a].getElement());
    }
    // the coordinates the forces belong to, in the frame of the job: input
    // for qmregion geometry in the next step of an optimization
    tools::Property& geometry = prop.add("geometry", "");
    geometry.setAttribute("unit", "Angstrom");
    for (Index a = 0; a < orb_.QMAtoms().size(); ++a) {
      const Eigen::Vector3d r =
          orb_.QMAtoms()[a].getPos() * tools::conv::bohr2ang;
      tools::Property& atom = geometry.add(
          "atom",
          (boost::format("%1$+1.10f %2$+1.10f %3$+1.10f") % r(0) % r(1) % r(2))
              .str());
      atom.setAttribute("id", a);
      atom.setAttribute("element", orb_.QMAtoms()[a].getElement());
    }
  }
}

// The QM atoms at the coordinates of an xyz file in the frame of the job
// (as written to the job output with compute_forces), instead of the
// segment mapping, which fits each fragment onto its MD frame and would undo
// any rigid-body motion and change the geometry between fragments. Same
// atoms in the same order as the mapped region. The region partition and the
// Ewald foreground stay as set up from the topology (frozen environment).
void QMRegion::ApplyGeometryFile(const std::string& filename) {
  QMMolecule& mol = orb_.QMAtoms();
  if (mol.size() == 0) {
    throw std::runtime_error(
        "qmregion geometry: the region holds no atoms to place");
  }
  QMMolecule given("geometry", 0);
  given.LoadFromFile(filename);
  if (given.size() != mol.size()) {
    throw std::runtime_error("qmregion geometry: '" + filename + "' has " +
                             std::to_string(given.size()) +
                             " atoms, the QM region " +
                             std::to_string(mol.size()));
  }
  double max_shift = 0.0;
  for (Index a = 0; a < mol.size(); ++a) {
    if (given[a].getElement() != mol[a].getElement()) {
      throw std::runtime_error("qmregion geometry: atom " + std::to_string(a) +
                               " of '" + filename + "' is " +
                               given[a].getElement() + ", in the QM region " +
                               mol[a].getElement());
    }
    max_shift =
        std::max(max_shift, (given[a].getPos() - mol[a].getPos()).norm());
    mol[a].setPos(given[a].getPos());
  }
  mol.calcPos();
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " QM atoms placed at the coordinates of " << filename
      << " (largest shift from the mapped geometry "
      << max_shift * tools::conv::bohr2ang << " Angstrom)" << std::flush;
  if (max_shift > 1.0 * tools::conv::ang2bohr) {
    XTP_LOG(Log::error, log_)
        << TimeStamp() << " WARNING: an atom moved by more than 1 Angstrom "
        << "from the mapped geometry; is the file in the frame of this job?"
        << std::flush;
  }
}

// MOs (and electron counts and basis) of an orb file as the first SCF guess;
// DFTEngine checks that they fit and orthogonalizes them in the current
// geometry (as for the warm start between inter-region iterations).
void QMRegion::LoadGuessOrbitals(const std::string& filename) {
  Orbitals guess;
  guess.ReadFromCpt(filename);
  if (!guess.hasMOs()) {
    throw std::runtime_error("qmregion guess: '" + filename + "' holds no MOs");
  }
  orb_.MOs() = guess.MOs();
  orb_.MOs_beta() = guess.MOs_beta();
  orb_.setNumberOfAlphaElectrons(guess.getNumberOfAlphaElectrons());
  orb_.setNumberOfBetaElectrons(guess.getNumberOfBetaElectrons());
  orb_.setNumberOfOccupiedLevels(guess.getNumberOfAlphaElectrons());
  orb_.setNumberOfOccupiedLevelsBeta(guess.getNumberOfBetaElectrons());
  if (guess.hasDFTbasisName()) {
    // the basis the MOs belong to, on the atoms of this region
    orb_.SetupDftBasis(guess.getDFTbasisName());
  }
  guess_loaded_ = true;
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " First SCF guess from " << filename << std::flush;
}

void QMRegion::ComputeForces(
    const std::vector<std::unique_ptr<Region>>& regions) {
  if (!orb_.hasForces()) {
    throw std::runtime_error(
        "compute_forces: the last DFT run stored no forces (see its log, e.g. "
        "an external density, whose force term is not implemented)");
  }
  QMState state = QMState("groundstate");
  if (screening_) {
    if (!screened_done_) {
      throw std::runtime_error(
          "compute_forces: the screened GW-BSE run did not take place");
    }
    state = screened_state_;
  } else if (do_gwbse_ || initstate_.Type().isKSState()) {
    state = statetracker_.CalcState(orb_);
  }
  forces_ = orb_.getForces();
  forces_state_ = state;
  const QMStateType type = state.Type();
  const bool bse = type == QMStateType::Singlet || type == QMStateType::Triplet;
  const bool qp = type == QMStateType::PQPstate;
  if (!bse && !qp) {
    if (type != QMStateType::Gstate && type != QMStateType::Electron &&
        type != QMStateType::Hole) {
      throw std::runtime_error("compute_forces: not implemented for state " +
                               state.ToString());
    }
    // ground state, or the charged system of e/h: the DFT forces
    XTP_LOG(Log::error, log_)
        << TimeStamp() << " Forces of " << state.ToString()
        << " (DFT, environment frozen)" << std::flush;
    WriteFinalOrbitals();
    return;
  }
  // the external sites exactly as the last DFT run saw them
  std::vector<std::unique_ptr<StaticSite>> sites;
  for (const std::unique_ptr<StaticSite>& site :
       qmpackage_->getExternalSites()) {
    if (const PolarSite* p = dynamic_cast<const PolarSite*>(site.get())) {
      sites.push_back(std::make_unique<PolarSite>(*p));
    } else {
      sites.push_back(std::make_unique<StaticSite>(*site));
    }
  }
  DFTEngine dft;
  dft.setLogger(&log_);
  tools::Property dftoptions = dftoptions_;
  dft.Initialize(dftoptions);
  if (!sites.empty()) {
    dft.setExternalcharges(&sites);
  }
  if (ewald_grid_ready_) {
    // the electrons' share of the Ewald force term (the nuclei are in the
    // DFT forces)
    dft.setEwaldgrid(ewaldgrid_);
  }
  // With environment screening the QM/MM loop converged the polar regions
  // against the ground state (ApplyQMFieldToPolarSegments), as with
  // environment_polarization ground; the excitation's own polarization is
  // in W, whose environment part moves with the auxiliary functions.
  const bool ground_polarized = polarize_ground_ || screening_;
  if (screening_) {
    const ScreeningEnvironment env = BuildScreeningEnvironment(regions);
    if (!env.empty()) {
      dft.setScreeningEnvironment(env);
    }
  }
  if (ground_polarized) {
    // the polar regions respond to the geometry through the ground state:
    // all their segments as one Thole system (the region partition is
    // bookkeeping, see PolarRegion::InteractwithPolarRegion)
    std::vector<PolarSegment> polar;
    double exp_damp = -1.0;
    Index n_polar = 0;
    for (const std::unique_ptr<Region>& reg : regions) {
      const PolarRegion* p = dynamic_cast<const PolarRegion*>(reg.get());
      if (p == nullptr) {
        continue;
      }
      ++n_polar;
      if (exp_damp >= 0.0 && std::abs(p->ExpDamp() - exp_damp) > 1e-12) {
        throw std::runtime_error(
            "compute_forces with environment_polarization ground: the polar "
            "regions have different exp_damp");
      }
      // between regions the dipoles interact with the default damping of
      // eeInteractor (PolarRegion::InteractwithPolarRegion)
      constexpr double kDefaultDamp = 0.39;
      if (n_polar > 1 && std::abs(p->ExpDamp() - kDefaultDamp) > 1e-12) {
        throw std::runtime_error(
            "compute_forces with environment_polarization ground: several "
            "polar regions with an exp_damp other than 0.39 (the damping "
            "between regions); not supported");
      }
      exp_damp = p->ExpDamp();
      for (const PolarSegment& seg : *p) {
        polar.push_back(seg);
      }
    }
    if (!polar.empty()) {
      dft.setEnvironmentResponse(polar, exp_damp);
    }
  }
  DFTEngine::BSEGradientInput input =
      bse ? DFTEngine::BSEGradientInputFromOrbitals(
                orb_, type == QMStateType::Singlet, state.StateIdx())
          : DFTEngine::QPGradientInputFromOrbitals(orb_, {state.StateIdx()});
  DFTEngine::ConfigureQPResponse(input, orb_, gwbseoptions_, &log_);
  const DFTEngine::BSEGradientResult result =
      dft.BSEExcitationGradient(orb_, input);
  if (bse) {
    const double omega =
        (type == QMStateType::Singlet ? orb_.BSESinglets() : orb_.BSETriplets())
            .eigenvalues()(state.StateIdx());
    if (std::abs(result.omega - omega) > 1e-4) {
      throw std::runtime_error(
          "compute_forces: the excitation energy rebuilt for the gradient "
          "differs from the BSE eigenvalue by " +
          std::to_string(std::abs(result.omega - omega)) + " Ha");
    }
    forces_ -= result.gradient;
  } else {
    // E(N-1) - E(N) = -E_p for an occupied level, E(N+1) - E(N) = E_p
    const double sign = (state.StateIdx() <= orb_.getHomo()) ? -1.0 : 1.0;
    forces_ -= sign * result.qp_gradients.front();
  }
  if (input.qp_response && result.qp_rebuild_error > 1e-4) {
    throw std::runtime_error(
        "compute_forces: the QP energies rebuilt for the gradient differ "
        "from the GW ones by " +
        std::to_string(result.qp_rebuild_error) + " Ha");
  }
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Forces of " << state.ToString() << " ("
      << sites.size() << " external sites at their converged moments"
      << (relaxed_density_ ? ""
          : screening_
              ? ", environment polarized by the ground state, screened GW-BSE"
          : polarize_ground_ ? ", environment polarized by the ground state"
                             : ", unrelaxed environment: approximate")
      << ")" << std::flush;
  WriteFinalOrbitals();
}

// The converged orbitals of the job, as the guess of the next geometry
// (qmregion guess).
void QMRegion::WriteFinalOrbitals() const {
  const std::string file = workdir_ + "/qmregion_final.orb";
  orb_.WriteToCpt(file);
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Wrote the final orbitals to " << file << std::flush;
}

void QMRegion::Reset() {

  std::string dft_package_name = dftoptions_.get("name").as<std::string>();
  qmpackage_ =
      std::unique_ptr<QMPackage>(QMPackageFactory().Create(dft_package_name));
  qmpackage_->setLog(&log_);
  qmpackage_->Initialize(dftoptions_);
  qmpackage_->setCharge(ReferenceCharge());
  return;
}
double QMRegion::InteractwithQMRegion(const QMRegion&) {
  throw std::runtime_error(
      "QMRegion-QMRegion interaction is not implemented yet.");
  return 0.0;
}
double QMRegion::InteractwithPolarRegion(const PolarRegion& region) {
  // Charge-response segments put Gaussian induced charges and dipoles into
  // the QM Hamiltonian (DFTEngine, AOGaussianSites). Other packages get
  // the environment as point charges (ORCA: permanent charges and split
  // dipoles) and would silently miss the induced charges, while the
  // environment still responds to the QM density.
  if (region.hasChargeResponse() && qmpackage_->getPackageName() != "xtp") {
    throw std::runtime_error(
        "polar region " + std::to_string(region.getId()) +
        " has charge-response segments, which only the xtp DFT package "
        "supports (dftpackage name " +
        qmpackage_->getPackageName() + "). Use xtp or Thole segments.");
  }
  qmpackage_->AddRegion(region);
  return 0.0;
}
double QMRegion::InteractwithStaticRegion(const StaticRegion& region) {
  qmpackage_->AddRegion(region);
  return 0.0;
}

void QMRegion::WritePDB(csg::PDBWriter& writer) const {
  writer.WriteContainer(orb_.QMAtoms());
}

void QMRegion::AddNucleiFields(std::vector<PolarSegment>& segments,
                               const StaticSegment& seg) const {
  eeInteractor e;
#pragma omp parallel for
  for (Index i = 0; i < Index(segments.size()); ++i) {
    if (segments[i].hasChargeResponse()) {
      continue;  // Gaussian sites, see ApplyQMFieldToPolarSegments
    }
    e.ApplyStaticField<StaticSegment, Estatic::noE_V>(seg, segments[i]);
  }
}

void QMRegion::ApplyQMFieldToPolarSegments(
    std::vector<PolarSegment>& segments) const {

  Vxc_Grid grid;
  AOBasis basis =
      orb_.getDftBasis();  // grid needs a basis in scope all the time
  grid.GridSetup(grid_accuracy_for_ext_interaction_, orb_.QMAtoms(), basis);
  DensityIntegration<Vxc_Grid> numint(grid);

  // With environment screening the environment is polarized by the
  // ground state only: the excitation's own polarization is in W.
  QMState state = QMState("groundstate");
  if ((do_gwbse_ && !screening_) || initstate_.Type().isKSState()) {
    state = statetracker_.CalcState(orb_);
  } else if (do_tddft_) {
    state = statetracker_.CalcState(tddft_view_);
  }
  // the density of the last QM evaluation, mixed with the previous ones
  // (polarization_mixing); the same as StateDensity(state) without mixing
  Eigen::MatrixXd dmat =
      (polarization_mixing_ > 0.0 && polarizing_dmat_.size() > 0)
          ? polarizing_dmat_
          : StateDensity(state);
  double Ngrid = numint.IntegrateDensity(dmat);
  AOOverlap overlap;
  overlap.Fill(basis);
  double N_comp = dmat.cwiseProduct(overlap.Matrix()).sum();
  if (std::abs(Ngrid - N_comp) > 0.001) {
    XTP_LOG(Log::error, log_) << "=======================" << std::flush;
    XTP_LOG(Log::error, log_)
        << "WARNING: Calculated Densities at Numerical Grid, Number of "
           "electrons "
        << Ngrid << " is far away from the the real value " << N_comp
        << ", you should increase the accuracy of the integration grid."
        << std::flush;
  }
#pragma omp parallel for
  for (Index i = 0; i < Index(segments.size()); ++i) {
    PolarSegment& seg = segments[i];
    if (seg.hasChargeResponse()) {
      continue;
    }
    for (PolarSite& site : seg) {
      site.V_noE() += numint.IntegrateField(site.getPos());
    }
  }

  // Charge-response sites are Gaussians: the potential and field of the QM
  // region they see are averaged over their Gaussian, with the same
  // three-centre integrals that put their induced charges and dipoles into
  // the QM Hamiltonian (DFTEngine), so the coupling is symmetric.
  std::vector<PolarSite*> cr_sites;
  for (PolarSegment& seg : segments) {
    if (seg.hasChargeResponse()) {
      for (PolarSite& site : seg) {
        cr_sites.push_back(&site);
      }
    }
  }
  if (!cr_sites.empty()) {
    std::vector<Eigen::Vector3d> points;
    std::vector<double> widths;
    for (const PolarSite* site : cr_sites) {
      points.push_back(site->getPos());
      widths.push_back(site->CRWidth());
    }
    // electrons: the density is -dmat
    const Eigen::MatrixXd electrons =
        AOGaussianSites::PotentialAndGradientAt(basis, dmat, points, widths);
    for (Index k = 0; k < Index(cr_sites.size()); ++k) {
      PolarSite& site = *cr_sites[std::size_t(k)];
      site.Phi_noE() -= electrons(k, 0);
      site.V_noE() -= electrons.block<1, 3>(k, 1).transpose();
      for (const QMAtom& atom : orb_.QMAtoms()) {
        const Eigen::Vector3d r = site.getPos() - atom.getPos();
        const GaussianKernel kern(r.norm(), site.CRWidth());
        const double Z = double(atom.getNuccharge());
        site.Phi_noE() += Z * kern.B0;
        site.V_noE() -= Z * kern.B1 * r;  // grad phi = -field
      }
    }
  }

  StaticSegment seg(orb_.QMAtoms().getType(), orb_.QMAtoms().getId());
  for (const QMAtom& atom : orb_.QMAtoms()) {
    seg.push_back(StaticSite(atom, double(atom.getNuccharge())));
  }
  AddNucleiFields(segments, seg);
}

void QMRegion::WriteToCpt(CheckpointWriter& w) const {
  w(id_, "id");
  w(identify(), "type");
  w(size_, "size");
  w(do_gwbse_, "GWBSE");
  w(do_tddft_, "TDDFT");
  w(initstate_.ToString(), "initial_state");
  w(grid_accuracy_for_ext_interaction_, "ext_grid");
  CheckpointWriter v = w.openChild("QMdata");
  orb_.WriteToCpt(v);
  orb_.WriteBasisSetsToCpt(v);

  CheckpointWriter v2 = w.openChild("E-hist");
  E_hist_.WriteToCpt(v2);

  CheckpointWriter v3 = w.openChild("D-hist");
  Dmat_hist_.WriteToCpt(v3);
  if (do_gwbse_ || do_tddft_) {
    CheckpointWriter v4 = w.openChild("statefilter");
    statetracker_.WriteToCpt(v4);
  }
}

void QMRegion::ReadFromCpt(CheckpointReader& r) {
  r(id_, "id");
  r(size_, "size");
  r(do_gwbse_, "GWBSE");
  try {
    r(do_tddft_, "TDDFT");
  } catch (std::runtime_error&) {
    do_tddft_ = false;  // older checkpoints
  }
  std::string state;
  r(state, "initial_state");
  initstate_.FromString(state);
  r(grid_accuracy_for_ext_interaction_, "ext_grid");
  CheckpointReader rr = r.openChild("QMdata");
  orb_.ReadFromCpt(rr);
  orb_.ReadBasisSetsFromCpt(rr);

  CheckpointReader rr2 = r.openChild("E-hist");
  E_hist_.ReadFromCpt(rr2);

  CheckpointReader rr3 = r.openChild("D-hist");
  Dmat_hist_.ReadFromCpt(rr3);
  if (do_gwbse_ || do_tddft_) {
    CheckpointReader rr4 = r.openChild("statefilter");
    statetracker_.ReadFromCpt(rr4);
  }
  if (do_tddft_ && orb_.hasTDDFT()) {
    tddft_view_ = orb_.TDDFTView();
  }
}

double QMRegion::InteractwithEwaldRegion(const EwaldRegion& region) {
  // First contact with an EwaldRegion is what decides this region takes its
  // environment as a potential on a grid, so the grid is built here rather
  // than in Initialize. See the declaration for why eagerly would be wrong.
  if (!ewald_grid_ready_) {
    PrepareEwaldPotentialGrid();
  }

  // ONCE PER JOB, not once per iteration. phi is the potential of a FROZEN
  // background evaluated at FIXED points: the registry is converged before
  // the job starts and nothing re-polarizes it, the foreground registration
  // is made once by JobTopology, and the grid follows the QM geometry,
  // which does not move inside the inter-region SCF loop. The QM density
  // enters nowhere in it. So re-evaluating would give bit-identical numbers
  // at the cost of a full lattice sum over every quadrature point, every
  // iteration. The values stay where they were written -- in ewaldgrid_'s
  // own boxes and in ewald_nuclear_energy_, both members of this region
  // that Reset() does not touch.
  //
  // This stops being true the moment the background is allowed to respond
  // to the foreground. If that ever changes, this is the guard to remove.
  if (ewald_potential_evaluated_) {
    return 0.0;
  }

  // ELECTRONS. The potential on the integration grid, which the DFT
  // engine integrates against the density into H0. The nuclei (below) are
  // appended to the same call: every call recomputes the reciprocal-space
  // structure factors of the whole background, whatever the point count.
  std::vector<Eigen::Vector3d> points = copyEwaldGrid();
  const Index n_grid = Index(points.size());
  for (const QMAtom& atom : orb_.QMAtoms()) {
    points.push_back(atom.getPos());
  }
  // For the forces, the potential at +-h along x, y, z around each nucleus,
  // in the same call: grad phi by central differences. The background
  // sources are far from the QM nuclei, so phi is smooth there and h =
  // 1e-4 bohr leaves an error far below that of the grid integration.
  const double h = 1e-4;
  const Index n_nuclei = orb_.QMAtoms().size();
  if (compute_forces_) {
    for (const QMAtom& atom : orb_.QMAtoms()) {
      for (Index k = 0; k < 3; ++k) {
        for (double sign : {+1.0, -1.0}) {
          points.push_back(atom.getPos() + sign * h * Eigen::Vector3d::Unit(k));
        }
      }
    }
  }
  const Eigen::VectorXd phi_all = region.PotentialAt(points);
  const Eigen::VectorXd phi = phi_all.head(n_grid);
  const Eigen::VectorXd phi_nuclei = phi_all.segment(n_grid, n_nuclei);

  // Vxc_Grid::getGridpoints() walks grid_boxes_ in order and each box's
  // own points in order, so the flat vector maps back by giving each box
  // its share in turn. Checked rather than assumed: a mispairing here is
  // a wrong Hamiltonian with nothing to notice it by.
  Index offset = 0;
  for (Index i = 0; i < ewaldgrid_.getBoxesSize(); ++i) {
    GridBox& box = ewaldgrid_[i];
    const Index n_box = Index(box.getGridPoints().size());
    std::vector<double>& values = box.getPotentialValues();
    values.resize(std::size_t(n_box));
    for (Index p = 0; p < n_box; ++p) {
      values[std::size_t(p)] = phi[offset + p];
    }
    offset += n_box;
  }
  if (offset != phi.size()) {
    throw std::runtime_error(
        "QMRegion::InteractwithEwaldRegion: the grid holds " +
        std::to_string(offset) + " points across its boxes but " +
        std::to_string(phi.size()) +
        " potential values were evaluated. getGridpoints() and the box "
        "walk above disagree about the point ordering.");
  }

  // NUCLEI. The grid potential reaches the electron density only; the
  // nuclei sit in the same potential and have no other route in. Handed
  // to the engine as a scalar to add to E0, NOT returned from here --
  // QMRegion::Evaluate accumulates the Interactwith* return values into
  // e_ext, logs it, and drops it on the floor.
  ewald_nuclear_energy_ = 0.0;
  Index a = 0;
  for (const QMAtom& atom : orb_.QMAtoms()) {
    ewald_nuclear_energy_ += double(atom.getNuccharge()) * phi_nuclei[a];
    ++a;
  }
  if (compute_forces_) {
    ewald_nuclear_gradient_ = Eigen::MatrixXd::Zero(n_nuclei, 3);
    Index offset_fd = n_grid + n_nuclei;
    for (Index b = 0; b < n_nuclei; ++b) {
      const double z = double(orb_.QMAtoms()[b].getNuccharge());
      for (Index k = 0; k < 3; ++k) {
        ewald_nuclear_gradient_(b, k) =
            z * (phi_all[offset_fd] - phi_all[offset_fd + 1]) / (2.0 * h);
        offset_fd += 2;
      }
    }
  }

  ewald_potential_evaluated_ = true;

  // 0.0, matching this class's own InteractwithPolarRegion and
  // InteractwithStaticRegion: the environment enters the Hamiltonian, and
  // its energy comes out in the DFT total rather than here.
  return 0.0;
}

}  // namespace xtp
}  // namespace votca
