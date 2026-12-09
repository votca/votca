/*
 * Copyright 2009-2023 The VOTCA Development Team (http://www.votca.org)
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *     http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 *
 */

// VOTCA includes
#include <algorithm>
#include <array>
#include <iomanip>
#include <sstream>
#include <votca/tools/constants.h>
#include <votca/tools/tokenizer.h>

// Local VOTCA includes
#include "votca/xtp/aomatrix.h"
#include "votca/xtp/dftengine.h"
#include "votca/xtp/gwbseengine.h"
#include "votca/xtp/qmpackagefactory.h"
#include "votca/xtp/qmstate.h"
#include "votca/xtp/segment.h"
#include "votca/xtp/staticregion.h"

// Local private VOTCA includes
#include "dftgwbse.h"
#include "votca/xtp/excitonfollow.h"

namespace votca {
namespace xtp {

void DftGwBse::ParseOptions(const tools::Property& options) {

  // molecule coordinates
  xyzfile_ = job_name_ + ".xyz";

  // options for dft package
  package_options_ = options.get(".dftpackage");

  // GWBSEENGINE options
  gwbseengine_options_ = options;

  // lets get the archive file name from the xyz file name
  archive_file_ = job_name_ + ".orb";

  // XML OUTPUT
  xml_output_ = job_name_ + "_summary.xml";

  if (options.exists(".excited_state_forces")) {
    excited_state_forces_ =
        options.get(".excited_state_forces").as<std::string>();
  }
  {
    const std::string tasks = options.get(".tasks").as<std::string>();
    tools::Tokenizer tok(tasks, " ,");
    const std::vector<std::string> list = tok.ToVector();
    const bool has =
        std::find(list.begin(), list.end(), "gradients") != list.end();
    if (has && list.size() > 1) {
      throw std::runtime_error(
          "tasks: gradients cannot be combined with other tasks (with dft "
          "and gwbse the gradients are computed in the same run anyway)");
    }
    gradients_only_ = has;
  }
  if (options.exists(".qp_gradients")) {
    qp_gradients_ = options.get(".qp_gradients").as<std::string>();
  }
  if (options.exists(".relaxed_density")) {
    relaxed_density_ = options.get(".relaxed_density").as<std::string>();
  }
  if (options.exists(".excited_state_forces_follow")) {
    excited_state_forces_follow_ =
        options.get(".excited_state_forces_follow").as<std::string>();
  }
  if (options.exists(".excited_state_forces_qp_response")) {
    excited_state_forces_qp_response_ =
        options.get(".excited_state_forces_qp_response").as<bool>();
  }

  if (options.exists(".mpsfile")) {
    mpsfile_ = options.get(".mpsfile").as<std::string>();
  }

  // check if guess is requested
  if (options.exists(".guess")) {
    guess_file_ = options.get(".guess").as<std::string>();
  }

  // check if a separate MO-only guess is requested (see this class's
  // own header comment on moguess_file_ for why this is a distinct
  // option from .guess, not a variant of it)
  if (options.exists(".moguess")) {
    moguess_file_ = options.get(".moguess").as<std::string>();
  }

  // register all QM packages
  QMPackageFactory{};
}

bool DftGwBse::Run() {

  log_.setReportLevel(Log::current_level);

  log_.setMultithreading(true);
  log_.setCommonPreface("\n... ...");

  // Get orbitals object
  Orbitals orbitals;

  // tasks = gradients: no DFT or GW-BSE, the requested gradients
  // (qp_gradients, excited_state_forces) are computed from the data of an
  // earlier run in the orb file and added to it
  if (gradients_only_) {
    if (excited_state_forces_.empty() && qp_gradients_.empty() &&
        relaxed_density_.empty()) {
      throw std::runtime_error(
          "tasks gradients: set qp_gradients, excited_state_forces and/or "
          "relaxed_density");
    }
    XTP_LOG(Log::error, log_)
        << "Gradients from the GW-BSE data in " << archive_file_ << std::flush;
    orbitals.ReadFromCpt(archive_file_);
    CheckStoredRun(orbitals);
    if (!excited_state_forces_.empty()) {
      ComputeExcitedStateForces(orbitals);
    }
    if (!qp_gradients_.empty()) {
      ComputeQPGradients(orbitals);
    }
    if (!relaxed_density_.empty()) {
      ComputeRelaxedDensity(orbitals);
    }
    XTP_LOG(Log::error, log_)
        << "Saving data to " << archive_file_ << std::flush;
    orbitals.WriteToCpt(archive_file_);
    return true;
  }

  if (!guess_file_.empty()) {
    XTP_LOG(Log::error, log_)
        << "Reading guess from " << guess_file_ << std::flush;
    orbitals.ReadFromCpt(guess_file_);
  } else {
    XTP_LOG(Log::error, log_)
        << "Reading structure from " << xyzfile_ << std::flush;
    orbitals.QMAtoms().LoadFromFile(xyzfile_);
  }

  // Warm-start the MOs from a PREVIOUS geometry step's own, separate
  // .orb file, while keeping the geometry just loaded above (the
  // CURRENT step's own xyzfile_, or guess_file_'s geometry if that
  // path was used instead) -- deliberately independent of guess_file_
  // itself, which ties geometry and MOs together from the same file
  // and therefore cannot represent this "new geometry, warm-started
  // MOs" case a geometry optimization needs between steps. Loaded
  // into a separate, temporary Orbitals object so only its own
  // MOs()/MOs_beta() get copied in -- moguess_orbitals's own geometry
  // (the PREVIOUS step's) is deliberately discarded, never touching
  // orbitals.QMAtoms() itself.
  if (!moguess_file_.empty()) {
    XTP_LOG(Log::error, log_) << "Reading MO guess (geometry unchanged) from "
                              << moguess_file_ << std::flush;
    Orbitals moguess_orbitals;
    moguess_orbitals.ReadFromCpt(moguess_file_);
    orbitals.MOs() = moguess_orbitals.MOs();
    if (moguess_orbitals.hasBetaMOs()) {
      orbitals.MOs_beta() = moguess_orbitals.MOs_beta();
    }
    // Defensive, likely-redundant given charge/spin (and therefore the
    // electron counts) should not change between geometry-optimization
    // steps -- DFTEngine::Evaluate() itself may set these independently
    // from package_options_ regardless of what orbitals already holds
    // here. Kept as a safety net rather than removed outright, since
    // this has not been confirmed either way by tracing through
    // DFTEngine's own guess-path logic.
    orbitals.setNumberOfAlphaElectrons(
        moguess_orbitals.getNumberOfAlphaElectrons());
    orbitals.setNumberOfBetaElectrons(
        moguess_orbitals.getNumberOfBetaElectrons());
  }

  std::unique_ptr<QMPackage> qmpackage =
      std::unique_ptr<QMPackage>(QMPackageFactory().Create(
          package_options_.get("name").as<std::string>()));
  qmpackage->setLog(&log_);
  qmpackage->Initialize(package_options_);
  qmpackage->setRunDir(".");

  if (!mpsfile_.empty()) {
    StaticRegion region(0, log_);
    StaticSegment seg = StaticSegment("", 0);
    seg.LoadFromFile(mpsfile_);
    region.push_back(seg);
    qmpackage->AddRegion(region);
  }

  GWBSEEngine gwbse_engine;
  gwbse_engine.setLog(&log_);
  gwbse_engine.setQMPackage(qmpackage.get());
  gwbse_engine.Initialize(gwbseengine_options_, archive_file_);

  QMMolecule fullMol = orbitals.QMAtoms();
  gwbse_engine.ExcitationEnergies(orbitals);
  // If truncation was enabled then rewrite full basis/aux-basis, MOs in full
  // basis and full QMAtoms
  if (orbitals.getCalculationType() == "Truncated") {
    orbitals.QMAtoms().clearAtoms();
    orbitals.QMAtoms() = fullMol;
    orbitals.MOs().eigenvectors() = orbitals.getTruncMOsFullBasis();
    orbitals.SetupDftBasis(orbitals.getDftBasis().Name());
    if (orbitals.hasAuxbasisName()) {
      orbitals.SetupAuxBasis(orbitals.getAuxBasis().Name());
    }
  }

  if (!excited_state_forces_.empty()) {
    ComputeExcitedStateForces(orbitals);
  }
  if (!qp_gradients_.empty()) {
    ComputeQPGradients(orbitals);
  }
  if (!relaxed_density_.empty()) {
    if (orbitals.getCalculationType() == "Truncated") {
      throw std::runtime_error("relaxed_density: not for truncated bases");
    }
    ComputeRelaxedDensity(orbitals);
  }

  XTP_LOG(Log::error, log_) << "Saving data to " << archive_file_ << std::flush;
  orbitals.WriteToCpt(archive_file_);

  tools::Property summary = gwbse_engine.ReportSummary();
  if (summary.exists("output")) {  // only do gwbse summary output if we
                                   // actually did gwbse
    XTP_LOG(Log::error, log_)
        << "Writing output to " << xml_output_ << std::flush;
    std::ofstream ofout(xml_output_, std::ofstream::out);
    ofout << (summary.get("output"));
    ofout.close();
  }
  return true;
}

// Root following: the state of the requested type with the largest exciton
// overlap (ExcitonOverlaps) with the state whose forces are stored in the
// orb file of an earlier geometry (excited_state_forces_follow).
QMState DftGwBse::FollowState(const Orbitals& orbitals) {
  Orbitals ref;
  ref.ReadFromCpt(excited_state_forces_follow_);
  if (ref.getExcitedStateForcesState().empty()) {
    throw std::runtime_error(
        "excited_state_forces_follow: " + excited_state_forces_follow_ +
        " holds no excited-state forces");
  }
  const QMState ref_state(ref.getExcitedStateForcesState());
  const Eigen::VectorXd ov =
      ExcitonOverlaps(ref, ref_state, orbitals, ref_state.Type());
  Index best = 0;
  ov.maxCoeff(&best);
  double second = 0.0;
  for (Index i = 0; i < ov.size(); ++i) {
    if (i != best) {
      second = std::max(second, ov(i));
    }
  }
  const QMState state(ref_state.Type(), best, false);
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Root following: " << ref_state.ToString() << " of "
      << excited_state_forces_follow_ << " is " << state.ToString()
      << " here (overlap " << ov(best) << ", next largest " << second << ")"
      << std::flush;
  if (ov(best) < 0.5 || second > 0.8 * ov(best)) {
    XTP_LOG(Log::error, log_)
        << TimeStamp()
        << " WARNING: root following is ambiguous (states mix strongly or "
           "the geometry step is large)"
        << std::flush;
  }
  return state;
}

// Forces -dE/dR of one BSE state: the ground-state forces of the SCF
// (xtpdft.compute_forces) minus the analytic gradient of the excitation
// energy with fixed QP corrections (DFTEngine::BSEExcitationGradient).
// Response of the QP corrections in the gradients (BSE states and QP
// levels): the options of the GW run that the gradient has to reproduce.
// The external multipoles of mpsfile as the DFT engine of the SCF sees
// them (QMPackage::AddRegion copies the sites of a StaticRegion).
std::vector<std::unique_ptr<StaticSite>> DftGwBse::LoadExternalSites() const {
  std::vector<std::unique_ptr<StaticSite>> sites;
  if (mpsfile_.empty()) {
    return sites;
  }
  StaticSegment seg = StaticSegment("", 0);
  seg.LoadFromFile(mpsfile_);
  for (const StaticSite& site : seg) {
    sites.push_back(std::make_unique<StaticSite>(site));
  }
  return sites;
}

void DftGwBse::SetupQPResponse(DFTEngine::BSEGradientInput& input,
                               const Orbitals& orbitals) {
  // response of the QP corrections: implemented for G0W0 and evGW with
  // the plasmon-pole and the exact self-energy; otherwise (cda) the
  // corrections are kept fixed
  if (excited_state_forces_qp_response_ &&
      DFTEngine::ConfigureQPResponse(
          input, orbitals, gwbseengine_options_.get("gwbse"), &log_)) {
    XTP_LOG(Log::error, log_)
        << TimeStamp() << " Including the response of the QP corrections"
        << std::flush;
  } else {
    XTP_LOG(Log::error, log_)
        << TimeStamp()
        << " QP corrections kept fixed (excited_state_forces_qp_response "
           "false, or not G0W0/evGW with sigma_integrator ppm or exact)"
        << std::flush;
  }
}

// relaxed_density: the relaxed density matrix of one state, stored in the
// orb file (orbital relaxation and, as for the forces, the response of the
// QP corrections where covered); at fixed external multipoles if mpsfile
// is set
void DftGwBse::ComputeRelaxedDensity(Orbitals& orbitals) {
  if (package_options_.get("name").as<std::string>() != "xtp") {
    throw std::runtime_error("relaxed_density: needs the xtp DFT package");
  }
  QMState state(relaxed_density_);
  DFTEngine dft;
  dft.setLogger(&log_);
  dft.Initialize(package_options_);
  const Eigen::MatrixXd density = dft.RelaxedDensityMatrix(
      orbitals, state, gwbseengine_options_.get("gwbse"),
      excited_state_forces_qp_response_);
  orbitals.setRelaxedDensity(density, state.ToString());
  // dipole change of the state (relaxed), = dE_state/dF for H0 -= F . r
  AODipole dipole;
  dipole.setCenter(orbitals.QMAtoms().getPos());
  dipole.Fill(orbitals.getDftBasis());
  const Eigen::MatrixXd diff = density - orbitals.DensityMatrixGroundState();
  Eigen::Vector3d change;
  for (Index k = 0; k < 3; ++k) {
    change(k) = -(dipole.Matrix()[k].cwiseProduct(diff)).sum();
  }
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Relaxed density of " << state.ToString()
      << " stored (relaxed_density); dipole change from the ground state "
         "(e*bohr): "
      << std::setprecision(8) << change.transpose() << std::flush;
}

// "homo-2:lumo+3", "lumo", "12:20" (absolute, 0-based MO indices)
std::vector<Index> DftGwBse::ParseLevels(const std::string& text, Index homo) {
  auto parse_one = [homo](std::string token) {
    token.erase(std::remove_if(token.begin(), token.end(), ::isspace),
                token.end());
    std::transform(token.begin(), token.end(), token.begin(), ::tolower);
    Index base = 0;
    std::string rest = token;
    if (token.rfind("homo", 0) == 0) {
      base = homo;
      rest = token.substr(4);
    } else if (token.rfind("lumo", 0) == 0) {
      base = homo + 1;
      rest = token.substr(4);
    }
    if (rest.empty() && rest.size() != token.size()) {
      return base;
    }
    std::size_t used = 0;
    Index offset = 0;
    try {
      offset = Index(std::stol(rest, &used));
    } catch (std::exception&) {
      used = std::string::npos;
    }
    if (used != rest.size() || rest.empty() ||
        (rest.size() != token.size() && rest[0] != '+' && rest[0] != '-')) {
      throw std::runtime_error("qp_gradients: cannot read level '" + token +
                               "' (e.g. homo-2, lumo+3 or an MO index)");
    }
    return base + offset;
  };
  std::vector<Index> levels;
  std::stringstream list(text);
  std::string item;
  while (std::getline(list, item, ',')) {
    const std::size_t colon = item.find(':');
    const Index first = parse_one(item.substr(0, colon));
    const Index last = (colon == std::string::npos)
                           ? first
                           : parse_one(item.substr(colon + 1));
    if (last < first) {
      throw std::runtime_error("qp_gradients: empty range '" + item + "'");
    }
    for (Index level = first; level <= last; ++level) {
      if (std::find(levels.begin(), levels.end(), level) == levels.end()) {
        levels.push_back(level);
      }
    }
  }
  std::sort(levels.begin(), levels.end());
  return levels;
}

void DftGwBse::ComputeQPGradients(Orbitals& orbitals) {
  if (package_options_.get("name").as<std::string>() != "xtp") {
    throw std::runtime_error("qp_gradients: needs the xtp DFT package");
  }
  if (orbitals.getCalculationType() == "Truncated") {
    throw std::runtime_error("qp_gradients: truncated bases are not supported");
  }
  if (orbitals.hasBetaMOs() && !mpsfile_.empty()) {
    throw std::runtime_error(
        "qp_gradients: embedding (mpsfile) is not supported for open-shell "
        "(UKS) references");
  }
  // UKS: items prefixed with alpha or beta (e.g. "alpha homo-1:lumo,
  // beta lumo") belong to that spin, others to both, with homo/lumo of
  // each spin
  const bool uks = orbitals.hasBetaMOs();
  std::array<std::string, 2> text;
  {
    std::stringstream list(qp_gradients_);
    std::string item;
    while (std::getline(list, item, ',')) {
      std::string t = item;
      t.erase(std::remove_if(t.begin(), t.end(), ::isspace), t.end());
      std::transform(t.begin(), t.end(), t.begin(), ::tolower);
      if (t.empty()) {
        continue;
      }
      std::array<bool, 2> spins{true, uks};
      if (t.rfind("alpha", 0) == 0 || t.rfind("beta", 0) == 0) {
        if (!uks) {
          throw std::runtime_error(
              "qp_gradients: alpha/beta prefixes only for open-shell (UKS) "
              "runs ('" +
              item + "')");
        }
        const bool beta = t.rfind("beta", 0) == 0;
        spins = {!beta, beta};
        t = t.substr(beta ? 4 : 5);
      }
      for (std::size_t sp = 0; sp < 2; ++sp) {
        if (spins[sp]) {
          text[sp] += (text[sp].empty() ? "" : ",") + t;
        }
      }
    }
  }
  const Index natoms = orbitals.QMAtoms().size();
  for (std::size_t sp = 0; sp < 2; ++sp) {
    if (text[sp].empty()) {
      continue;
    }
    const bool beta = (sp == 1);
    const Index homo = beta ? orbitals.getNumberOfBetaElectrons() - 1
                            : (uks ? orbitals.getNumberOfAlphaElectrons() - 1
                                   : orbitals.getHomo());
    const std::string spin_label =
        uks ? (beta ? " (beta)" : " (alpha)") : std::string();
    const std::vector<Index> requested = ParseLevels(text[sp], homo);
    // levels whose gradients are already in the orb file (tasks gradients
    // on a file of an earlier run) are kept and not recomputed
    const std::vector<Index> stored = beta ? orbitals.getQPGradientLevelsBeta()
                                           : orbitals.getQPGradientLevels();
    const Eigen::MatrixXd stored_gradients =
        beta ? orbitals.getQPGradientsBeta() : orbitals.getQPGradients();
    std::vector<Index> levels;
    for (Index level : requested) {
      if (std::find(stored.begin(), stored.end(), level) == stored.end()) {
        levels.push_back(level);
      }
    }
    if (levels.empty()) {
      XTP_LOG(Log::error, log_)
          << TimeStamp() << " QP gradients of all requested levels"
          << spin_label << " are already stored" << std::flush;
      continue;
    }
    if (levels.size() < requested.size()) {
      XTP_LOG(Log::error, log_)
          << TimeStamp() << " QP gradients of "
          << requested.size() - levels.size() << " requested level(s)"
          << spin_label << " are already stored" << std::flush;
    }
    XTP_LOG(Log::error, log_)
        << TimeStamp() << " Analytic gradients of the QP energies of "
        << levels.size() << " level(s)" << spin_label << ", " << levels.front()
        << " to " << levels.back() << " (HOMO is " << homo << ")" << std::flush;
    DFTEngine dft;
    dft.setLogger(&log_);
    dft.Initialize(package_options_);
    std::vector<Eigen::MatrixXd> gradients;
    auto check_rebuild = [](bool response, double error) {
      if (response && error > 1e-4) {
        throw std::runtime_error(
            "qp_gradients: the QP energies rebuilt for the gradient differ "
            "from the GW ones by " +
            std::to_string(error) + " Ha");
      }
    };
    if (uks) {
      // one UKS Lagrangian per level (bsegradient_uks.cc)
      for (Index level : levels) {
        DFTEngine::BSEGradientInputUKS uin =
            DFTEngine::QPGradientInputUKSFromOrbitals(orbitals, level,
                                                      Index(sp));
        const bool response =
            excited_state_forces_qp_response_ &&
            DFTEngine::ConfigureQPResponseUKS(
                uin, orbitals, gwbseengine_options_.get("gwbse"), &log_);
        if (level == levels.front()) {
          XTP_LOG(Log::error, log_)
              << TimeStamp()
              << (response
                      ? " Including the response of the QP corrections"
                      : " QP corrections kept fixed "
                        "(excited_state_forces_qp_response false, or "
                        "not G0W0/evGW with sigma_integrator ppm or exact)")
              << std::flush;
        }
        uin.density_only = false;
        const DFTEngine::BSEGradientResultUKS res =
            dft.BSEExcitationRelaxedDensityUKS(orbitals, uin);
        if (response) {
          XTP_LOG(Log::error, log_)
              << TimeStamp() << " QP energies rebuilt for the gradient: max "
              << "deviation " << res.qp_rebuild_error << " Ha" << std::flush;
        }
        check_rebuild(response, res.qp_rebuild_error);
        gradients.push_back(res.gradient);
      }
    } else {
      DFTEngine::BSEGradientInput input =
          DFTEngine::QPGradientInputFromOrbitals(orbitals, levels);
      SetupQPResponse(input, orbitals);
      // external multipoles (mpsfile): frozen, their gradient terms are added
      std::vector<std::unique_ptr<StaticSite>> sites = LoadExternalSites();
      if (!sites.empty()) {
        dft.setExternalcharges(&sites);
      }
      const DFTEngine::BSEGradientResult result =
          dft.BSEExcitationGradient(orbitals, input);
      if (input.qp_response) {
        XTP_LOG(Log::error, log_)
            << TimeStamp() << " QP energies rebuilt for the gradient: max "
            << "deviation " << result.qp_rebuild_error << " Ha" << std::flush;
      }
      check_rebuild(input.qp_response, result.qp_rebuild_error);
      gradients = result.qp_gradients;
    }
    // stored and new levels, sorted
    std::vector<std::pair<Index, Eigen::MatrixXd>> merged;
    for (std::size_t l = 0; l < stored.size(); ++l) {
      merged.emplace_back(
          stored[l], stored_gradients.middleRows(Index(l) * natoms, natoms));
    }
    for (std::size_t l = 0; l < levels.size(); ++l) {
      merged.emplace_back(levels[l], gradients[l]);
    }
    std::sort(merged.begin(), merged.end(),
              [](const auto& x, const auto& y) { return x.first < y.first; });
    Eigen::MatrixXd all(Index(merged.size()) * natoms, 3);
    std::vector<Index> all_levels;
    for (std::size_t l = 0; l < merged.size(); ++l) {
      all.middleRows(Index(l) * natoms, natoms) = merged[l].second;
      all_levels.push_back(merged[l].first);
    }
    if (beta) {
      orbitals.setQPGradientsBeta(all, all_levels);
    } else {
      orbitals.setQPGradients(all, all_levels);
    }
  }
}

// tasks = gradients: the options must be those of the run that wrote the
// orb file. What is stored there is compared; a different GW setup shows
// up in the rebuilt QP and excitation energies of the gradient.
void DftGwBse::CheckStoredRun(const Orbitals& orbitals) const {
  auto lower = [](std::string text) {
    std::transform(text.begin(), text.end(), text.begin(), ::tolower);
    return text;
  };
  auto check = [&](const std::string& what, const std::string& stored,
                   const std::string& option) {
    if (lower(stored) != lower(option)) {
      throw std::runtime_error("tasks gradients: " + what + " of " +
                               archive_file_ + " is " + stored +
                               ", the options say " + option +
                               "; use the options of the run that wrote "
                               "the file");
    }
  };
  const bool has_rpa = orbitals.hasBetaMOs()
                           ? orbitals.RPAInputEnergiesAlpha().size() > 0 &&
                                 orbitals.RPAInputEnergiesBeta().size() > 0
                           : orbitals.RPAInputEnergies().size() > 0;
  if (!orbitals.hasQMAtoms() || orbitals.MOs().eigenvalues().size() == 0 ||
      !has_rpa) {
    throw std::runtime_error("tasks gradients: " + archive_file_ +
                             " has no GW data");
  }
  check("the basis set", orbitals.getDftBasis().Name(),
        package_options_.get("basisset").as<std::string>());
  check("the functional", orbitals.getXCFunctionalName(),
        package_options_.get("functional").as<std::string>());
  if (orbitals.hasAuxbasisName()) {
    check("the auxiliary basis set", orbitals.getAuxBasis().Name(),
          package_options_.get("auxbasisset").as<std::string>());
  }
}

void DftGwBse::ComputeExcitedStateForces(Orbitals& orbitals) {
  QMState state(excited_state_forces_);
  if (!excited_state_forces_follow_.empty()) {
    state = FollowState(orbitals);
  }
  const bool singlet = state.Type() == QMStateType::Singlet;
  const bool uks = state.Type() == QMStateType::ExcitonUKS;
  if (!singlet && !uks && state.Type() != QMStateType::Triplet) {
    throw std::runtime_error(
        "excited_state_forces: only BSE singlets, triplets or UKS excitons "
        "(e.g. s1, xu1)");
  }
  if (package_options_.get("name").as<std::string>() != "xtp") {
    throw std::runtime_error("excited_state_forces: needs the xtp DFT package");
  }
  if (orbitals.getCalculationType() == "Truncated") {
    throw std::runtime_error(
        "excited_state_forces: truncated bases are not supported");
  }
  if (!orbitals.hasForces()) {
    throw std::runtime_error(
        "excited_state_forces: needs the ground-state forces, set "
        "dftpackage.xtpdft.compute_forces to true");
  }
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Analytic forces of BSE state " << state.ToString()
      << (orbitals.getTDAApprox() ? " (TDA)" : " (full BSE)") << std::flush;

  DFTEngine dft;
  dft.setLogger(&log_);
  dft.Initialize(package_options_);
  // external multipoles (mpsfile): frozen, their gradient terms are added
  std::vector<std::unique_ptr<StaticSite>> sites = LoadExternalSites();
  DFTEngine::BSEGradientResult result;
  bool qp_response = false;
  bool qp_selfconsistent = false;
  if (uks) {
    // open-shell reference: the UKS Lagrangian (bsegradient_uks.cc)
    if (!mpsfile_.empty()) {
      throw std::runtime_error(
          "excited_state_forces: embedding (mpsfile) is not supported for "
          "open-shell (UKS) states");
    }
    DFTEngine::BSEGradientInputUKS uin =
        DFTEngine::BSEGradientInputUKSFromOrbitals(orbitals, state.StateIdx());
    if (excited_state_forces_qp_response_ &&
        DFTEngine::ConfigureQPResponseUKS(
            uin, orbitals, gwbseengine_options_.get("gwbse"), &log_)) {
      XTP_LOG(Log::error, log_)
          << TimeStamp() << " Including the response of the QP corrections"
          << std::flush;
    } else {
      XTP_LOG(Log::error, log_)
          << TimeStamp()
          << " QP corrections kept fixed (excited_state_forces_qp_response "
             "false, or not G0W0/evGW with sigma_integrator ppm or exact)"
          << std::flush;
    }
    uin.density_only = false;
    const DFTEngine::BSEGradientResultUKS ures =
        dft.BSEExcitationRelaxedDensityUKS(orbitals, uin);
    result.omega = ures.omega;
    result.gradient = ures.gradient;
    result.qp_rebuild_error = ures.qp_rebuild_error;
    result.rpa_rebuild_error = ures.rpa_rebuild_error;
    qp_response = uin.qp_response;
    qp_selfconsistent = uin.qp_selfconsistent;
  } else {
    DFTEngine::BSEGradientInput input = DFTEngine::BSEGradientInputFromOrbitals(
        orbitals, singlet, state.StateIdx());
    SetupQPResponse(input, orbitals);
    if (!sites.empty()) {
      dft.setExternalcharges(&sites);
    }
    result = dft.BSEExcitationGradient(orbitals, input);
    qp_response = input.qp_response;
    qp_selfconsistent = input.qp_selfconsistent;
  }

  const double omega =
      (uks ? orbitals.BSEUKS()
           : (singlet ? orbitals.BSESinglets() : orbitals.BSETriplets()))
          .eigenvalues()(state.StateIdx());
  // the gradient belongs to the Rayleigh quotient of the stored exciton,
  // which differs from the Davidson eigenvalue at the level of the
  // Davidson residual (bse.davidson.tolerance; for full BSE to first
  // order); a different GW-BSE setup gives deviations of 1e-3 Ha and more
  const double omega_error = std::abs(result.omega - omega);
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Excitation energy rebuilt for the gradient: "
      << "deviation from the BSE eigenvalue " << omega_error << " Ha"
      << std::flush;
  if (omega_error > 1e-4) {
    throw std::runtime_error(
        "excited_state_forces: the excitation energy rebuilt for the "
        "gradient (" +
        std::to_string(result.omega) +
        " Ha) differs from the BSE eigenvalue (" + std::to_string(omega) +
        " Ha); the GW-BSE setup (e.g. environment screening, dynamical "
        "screening of the BSE kernel) is not covered by the gradient");
  }
  if (omega_error > 1e-6) {
    XTP_LOG(Log::error, log_)
        << TimeStamp()
        << " WARNING: the BSE eigenvalue is converged only to about "
        << omega_error
        << " Ha; tighten bse.davidson.tolerance (strict or lapack) for "
           "energies consistent with the forces"
        << std::flush;
  }
  if (qp_response) {
    XTP_LOG(Log::error, log_)
        << TimeStamp() << " QP energies rebuilt for the gradient: max "
        << "deviation " << result.qp_rebuild_error << " Ha" << std::flush;
  }
  if (qp_selfconsistent) {
    XTP_LOG(Log::error, log_)
        << TimeStamp() << " RPA energies rebuilt for the gradient: max "
        << "deviation " << result.rpa_rebuild_error << " Ha" << std::flush;
  }
  // the QP solver and the interpolated pole sums of GW are converged to
  // about 1e-6 Ha; a larger deviation means a different setup
  if (qp_response && result.qp_rebuild_error > 1e-4) {
    throw std::runtime_error(
        "excited_state_forces: the QP energies rebuilt for the gradient "
        "differ from the GW ones by " +
        std::to_string(result.qp_rebuild_error) + " Ha");
  }
  const Eigen::MatrixXd forces = orbitals.getForces() - result.gradient;
  orbitals.setExcitedStateForces(forces, state.ToString());
  if (!sites.empty()) {
    if (!orbitals.hasSiteForces()) {
      throw std::runtime_error(
          "excited_state_forces: the ground-state run has no forces on the "
          "external sites");
    }
    orbitals.setExcitedStateSiteForces(orbitals.getSiteForces() -
                                       result.site_gradient);
    XTP_LOG(Log::error, log_)
        << TimeStamp() << " Forces on the " << sites.size()
        << " external sites (frozen moments) stored "
           "(excited_state_site_forces)"
        << std::flush;
  }
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Excited-state forces (Hartree/Bohr) of "
      << state.ToString() << ", Omega = " << omega << " Ha:\n"
      << forces << std::flush;
}

}  // namespace xtp
}  // namespace votca
