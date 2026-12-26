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

// Standard includes
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>

// Local VOTCA includes
#include "votca/xtp/IndexParser.h"
#include "votca/xtp/anderson_mixing.h"
#include "votca/xtp/checkpoint.h"
#include "votca/xtp/citations.h"
#include "votca/xtp/environmentscreening.h"
#include "votca/xtp/gw.h"
#include "qsgw_mapping.h"
#include "qsgw_slopes.h"
#include "qsgw_response.h"
#include "votca/xtp/memorybudget.h"
#include "votca/xtp/newton_rapson.h"
#include "votca/xtp/qsgw_convergence.h"
#include "votca/xtp/rpa.h"
#include "votca/xtp/screening_update.h"
#include "votca/xtp/sigma_dump.h"
#include "votca/xtp/sigmafactory.h"

#include "qsgw_downfold.h"

namespace votca {
namespace xtp {

void GW::configure(const options& opt) {
  opt_ = opt;

  // Normalize legacy and new grid-search settings once at configuration time.
  // From this point on, the solver operates only on the decoupled canonical
  // controls, independent of how the user specified them in XML.
  qp_solver::NormalizeGridSearchOptions(opt_);
  qptotal_ = opt_.qpmax - opt_.qpmin + 1;
  rpa_.configure(opt_.homo, opt_.rpamin, opt_.rpamax);
  rpa_.setOutOfWindowShift(opt_.out_of_window_shift);
  sigma_ = SigmaFactory().Create(opt_.sigma_integration, Mmn_, rpa_);
  sigma_->setTimings(&timings_);
  rpa_.setTimings(&timings_);
  sigma_->configure(SigmaOptions(opt_.qpmax));
  Sigma_x_ = Eigen::MatrixXd::Zero(qptotal_, qptotal_);
  Sigma_c_ = Eigen::MatrixXd::Zero(qptotal_, qptotal_);
  Sigma_reac_ = Eigen::MatrixXd::Zero(qptotal_, qptotal_);
}

Sigma_base::options GW::SigmaOptions(Index qpmax) const {
  Sigma_base::options sigma_opt;
  sigma_opt.homo = opt_.homo;
  sigma_opt.qpmax = qpmax;
  sigma_opt.qpmin = opt_.qpmin;
  sigma_opt.rpamin = opt_.rpamin;
  sigma_opt.rpamax = opt_.rpamax;
  sigma_opt.eta = opt_.eta;
  sigma_opt.alpha = opt_.alpha;
  sigma_opt.quadrature_scheme = opt_.quadrature_scheme;
  sigma_opt.order = opt_.order;
  sigma_opt.prpa_poles = opt_.prpa_poles;
  sigma_opt.prpa_nu = opt_.prpa_nu;
  sigma_opt.prpa_ratio = opt_.prpa_ratio;
  sigma_opt.prpa_tol = opt_.prpa_tol;
  sigma_opt.ppmk_poles = opt_.ppmk_poles;
  sigma_opt.ppmk_nu = opt_.ppmk_nu;
  sigma_opt.ppmk_ratio = opt_.ppmk_ratio;
  sigma_opt.ppmk_offdiagonal = opt_.ppmk_offdiagonal;
  return sigma_opt;
}

void GW::setReactionField(const Eigen::MatrixXd& R) {
  reaction_field_ = R;
  dressing_ = (R.size() > 0) ? EnvironmentScreening::DressingMatrix(R)
                             : Eigen::MatrixXd();
}

void GW::DressForEnvironment() {
  if (dressing_.size() > 0 && !Mmn_.Dressed()) {
    Mmn_.DressAuxIndex(dressing_);
    XTP_LOG(Log::info, log_)
        << TimeStamp()
        << " Dressed 3c integrals with (1+R)^1/2 for environment screening"
        << std::flush;
  }
}

void GW::PrintReactionFieldShifts() const {
  const Index homo_rel = opt_.homo - opt_.qpmin;
  XTP_LOG(Log::error, log_)
      << TimeStamp()
      << " Environment reaction field, static COH+SEX, diagonal [eV]:"
      << std::flush;
  for (Index i = 0; i < qptotal_; i++) {
    std::string level = "  Level";
    if (i == homo_rel) {
      level = "  HOMO ";
    } else if (i == homo_rel + 1) {
      level = "  LUMO ";
    }
    XTP_LOG(Log::info, log_)
        << level
        << (boost::format(" = %1$4d Sigma_reac = %2$+1.6f") % (i + opt_.qpmin) %
            (Sigma_reac_(i, i) * tools::conv::hrt2ev))
               .str()
        << std::flush;
  }
  if (homo_rel >= 0 && homo_rel + 1 < qptotal_) {
    XTP_LOG(Log::error, log_)
        << (boost::format("  HOMO %1$+1.4f eV, LUMO %2$+1.4f eV, gap %3$+1.4f "
                          "eV") %
            (Sigma_reac_(homo_rel, homo_rel) * tools::conv::hrt2ev) %
            (Sigma_reac_(homo_rel + 1, homo_rel + 1) * tools::conv::hrt2ev) %
            ((Sigma_reac_(homo_rel + 1, homo_rel + 1) -
              Sigma_reac_(homo_rel, homo_rel)) *
             tools::conv::hrt2ev))
               .str()
        << std::flush;
  }
}

double GW::CalcHomoLumoShift(Eigen::VectorXd frequencies) const {
  double DFTgap = dft_energies_(opt_.homo + 1) - dft_energies_(opt_.homo);
  double QPgap = frequencies(opt_.homo + 1 - opt_.qpmin) -
                 frequencies(opt_.homo - opt_.qpmin);
  return QPgap - DFTgap;
}

Eigen::MatrixXd GW::getHQP() const {
  return Sigma_x_ + Sigma_c_ + Sigma_reac_ - vxc_ +
         Eigen::MatrixXd(
             dft_energies_.segment(opt_.qpmin, qptotal_).asDiagonal());
}

Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> GW::DiagonalizeQPHamiltonian()
    const {
  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> qpdiag(getHQP());
  PrintQP_Energies(qpdiag.eigenvalues());
  return qpdiag;
}

void GW::PrintGWA_Energies() const {
  Eigen::VectorXd gwa_energies = getGWAResults();
  double shift = CalcHomoLumoShift(gwa_energies);

  XTP_LOG(Log::error, log_)
      << (boost::format(
              "  ====== Perturbative quasiparticle energies (Hartree) ====== "))
             .str()
      << std::flush;
  XTP_LOG(Log::error, log_)
      << (boost::format("   DeltaHLGap = %1$+1.6f Hartree") % shift).str()
      << std::flush;

  for (Index i = 0; i < qptotal_; i++) {
    std::string level = "  Level";
    if ((i + opt_.qpmin) == opt_.homo) {
      level = "  HOMO ";
    } else if ((i + opt_.qpmin) == opt_.homo + 1) {
      level = "  LUMO ";
    }

    // With an environment, its static part of the correlation gets a
    // column of its own, S-R; S-C stays the dynamic correlation.
    const std::string env =
        (reaction_field_.size() > 0)
            ? (boost::format(" S-R = %1$+1.4f") % Sigma_reac_(i, i)).str()
            : std::string();
    XTP_LOG(Log::error, log_)
        << level
        << (boost::format(" = %1$4d DFT = %2$+1.4f VXC = %3$+1.4f S-X = "
                          "%4$+1.4f S-C = %5$+1.4f") %
            (i + opt_.qpmin) % dft_energies_(i + opt_.qpmin) % vxc_(i, i) %
            Sigma_x_(i, i) % Sigma_c_(i, i))
               .str()
        << env << (boost::format(" GWA = %1$+1.4f") % gwa_energies(i)).str()
        << std::flush;
  }
  return;
}

void GW::PrintQSGW_Composition(double threshold) const {
  XTP_LOG(Log::error, log_)
      << TimeStamp()
      << "  ====== QSGW QP state composition (dominant KS contributions) ======"
      << std::flush;

  for (Index n = 0; n < qptotal_; n++) {
    const Index abs_n = n + opt_.qpmin;
    std::string level = "  Level";
    if (abs_n == opt_.homo)
      level = "  HOMO ";
    else if (abs_n == opt_.homo + 1)
      level = "  LUMO ";

    // Collect contributions above threshold, sorted by weight descending
    Eigen::VectorXd weights = qsgw_rotation_.col(n).cwiseAbs2();
    std::vector<std::pair<double, Index>> contribs;
    for (Index m = 0; m < qptotal_; m++) {
      if (weights(m) >= threshold) {
        contribs.push_back({weights(m), m + opt_.qpmin});
      }
    }
    std::sort(contribs.begin(), contribs.end(),
              [](const auto& a, const auto& b) { return a.first > b.first; });

    std::string line;
    for (const auto& [w, ks] : contribs) {
      std::string ks_label;
      if (ks == opt_.homo)
        ks_label = "(HOMO)";
      else if (ks == opt_.homo + 1)
        ks_label = "(LUMO)";

      line += (boost::format("  %1$5.1f%% KS_%2$d%3$s") % (100.0 * w) % ks %
               ks_label)
                  .str();
    }
    XTP_LOG(Log::error, log_)
        << level << (boost::format(" = %1$4d:") % abs_n).str() << line
        << std::flush;
  }
}

void GW::PrintQSGW_Energies(const std::string& seed_label,
                            const Eigen::VectorXd& seed_energies,
                            const Eigen::VectorXd& qsgw_energies) const {
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " QSGW quasiparticle energies" << std::flush;
  XTP_LOG(Log::error, log_)
      << (boost::format(
              "  ====== QSGW quasiparticle energies (Hartree) ====== "))
             .str()
      << std::flush;

  for (Index i = 0; i < qptotal_; i++) {
    std::string level = "  Level";
    if ((i + opt_.qpmin) == opt_.homo) {
      level = "  HOMO ";
    } else if ((i + opt_.qpmin) == opt_.homo + 1) {
      level = "  LUMO ";
    }
    XTP_LOG(Log::error, log_)
        << level
        << (boost::format(" = %1$4d %2$s = %3$+1.6f  QSGW = %4$+1.6f") %
            (i + opt_.qpmin) % seed_label % seed_energies(i) % qsgw_energies(i))
               .str()
        << std::flush;
  }
}

void GW::PrintQP_Energies(const Eigen::VectorXd& qp_diag_energies) const {
  Eigen::VectorXd gwa_energies = getGWAResults();
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Full quasiparticle Hamiltonian  " << std::flush;
  XTP_LOG(Log::error, log_)
      << (boost::format(
              "  ====== Diagonalized quasiparticle energies (Hartree) "
              "====== "))
             .str()
      << std::flush;
  for (Index i = 0; i < qptotal_; i++) {
    std::string level = "  Level";
    if ((i + opt_.qpmin) == opt_.homo) {
      level = "  HOMO ";
    } else if ((i + opt_.qpmin) == opt_.homo + 1) {
      level = "  LUMO ";
    }
    XTP_LOG(Log::error, log_)
        << level
        << (boost::format(" = %1$4d PQP = %2$+1.6f DQP = %3$+1.6f ") %
            (i + opt_.qpmin) % gwa_energies(i) % qp_diag_energies(i))
               .str()
        << std::flush;
  }
  return;
}

Eigen::VectorXd GW::ScissorShift_DFTlevel(
    const Eigen::VectorXd& dft_energies) const {
  Eigen::VectorXd shifted_energies = dft_energies;
  shifted_energies.segment(opt_.homo + 1, dft_energies.size() - opt_.homo - 1)
      .array() += opt_.shift;
  return shifted_energies;
}

// reaction_shift_in_g: W is built; from now on the poles of G sit at the
// energies W was built with plus the static Sigma_reac shifts. Levels
// outside the QP window (no Sigma_reac computed) take the shift of the
// nearest window level of their side (occupied: qpmin, virtual: qpmax). The
// evGW out-of-window rules are not used: max assumes corrections that open
// the gap, while Sigma_reac closes it.
void GW::ShiftPolesOfG() {
  screening_energies_ = rpa_.getRPAInputEnergies();
  const Eigen::VectorXd sr = Sigma_reac_.diagonal();
  const Index offset = opt_.qpmin - opt_.rpamin;
  Eigen::VectorXd shift(screening_energies_.size());
  for (Index k = 0; k < shift.size(); ++k) {
    const Index level = k + opt_.rpamin;
    Index q = k - offset;  // index in the QP window
    if (q < 0 || q >= qptotal_) {
      // nearest window level of the same kind (none: no shift)
      const bool occupied = level <= opt_.homo;
      const Index first =
          occupied ? opt_.qpmin : std::max(opt_.qpmin, opt_.homo + 1);
      const Index last =
          occupied ? std::min(opt_.qpmax, opt_.homo) : opt_.qpmax;
      if (first > last) {
        shift(k) = 0.0;
        continue;
      }
      q = std::clamp(level, first, last) - opt_.qpmin;
    }
    shift(k) = sr(q);
  }
  rpa_.setRPAInputEnergies(screening_energies_ + shift);
  const Index homo_rpa = opt_.homo - opt_.rpamin;
  XTP_LOG(Log::error, log_)
      << TimeStamp()
      << (boost::format(" Poles of G shifted by Sigma_reac (W unchanged): "
                        "HOMO %1$+.4f LUMO %2$+.4f eV, occupied %3$+.4f.."
                        "%4$+.4f, virtual %5$+.4f..%6$+.4f eV") %
          (shift(homo_rpa) * tools::conv::hrt2ev) %
          (shift(homo_rpa + 1) * tools::conv::hrt2ev) %
          (shift.head(homo_rpa + 1).minCoeff() * tools::conv::hrt2ev) %
          (shift.head(homo_rpa + 1).maxCoeff() * tools::conv::hrt2ev) %
          (shift.tail(shift.size() - homo_rpa - 1).minCoeff() *
           tools::conv::hrt2ev) %
          (shift.tail(shift.size() - homo_rpa - 1).maxCoeff() *
           tools::conv::hrt2ev))
             .str()
      << std::flush;
}

void GW::CalculateGWPerturbation() {
  timings_.Reset();
  qsgw_final_energies_.resize(0);
  screening_energies_.resize(0);
  bool shift_g = opt_.reaction_shift_in_g && reaction_field_.size() > 0;
  if (shift_g && (opt_.gw_sc_max_iterations > 1 || opt_.do_qsgw)) {
    XTP_LOG(Log::error, log_)
        << TimeStamp()
        << " gw.reaction_shift_in_g: no effect with evGW/QSGW (the energies "
           "in G contain Sigma_reac through the self-consistency)"
        << std::flush;
    shift_g = false;
  }
  if (shift_g && opt_.sigma_integration == "cda") {
    throw std::runtime_error(
        "gw.reaction_shift_in_g needs sigma_integrator ppm or exact (cda "
        "builds W from the energies in G)");
  }
  {
    auto t = timings_.Measure("exchange Sigma_x");
    Sigma_x_ = (1 - opt_.ScaHFX) * sigma_->CalcExchangeMatrix();
    if (core_exchange_.size() > 0) {
      Sigma_x_ += (1 - opt_.ScaHFX) * core_exchange_;
    }
  }
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Calculated Hartree exchange contribution"
      << std::flush;
  // The environment's static correlation, W - v restricted to v_reac:
  // part of Sigma_c by its physics, held apart because it is frequency
  // independent. Not scaled by ScaHFX: the DFT starting point has no
  // reaction field to double count.
  if (reaction_field_.size() > 0) {
    auto t = timings_.Measure("reaction field Sigma_reac");
    Sigma_reac_ = sigma_->CalcReactionFieldMatrix(reaction_field_);
    PrintReactionFieldShifts();
  }
  // From here on the RPA and Sigma_c see u = v + v_reac.
  {
    auto t = timings_.Measure("dress Mmn for the environment");
    DressForEnvironment();
  }
  // dftenergies has size aobasissize
  // rpaenergies/Mmn have size rpatotal
  // gwaenergies/frequencies have size qptotal
  // homo index is relative to dft_energies
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Scissor shifting DFT energies by: " << opt_.shift
      << " Hrt" << std::flush;
  Eigen::VectorXd dft_shifted_energies = ScissorShift_DFTlevel(dft_energies_);
  rpa_.setRPAInputEnergies(
      dft_shifted_energies.segment(opt_.rpamin, opt_.rpamax - opt_.rpamin + 1));
  Eigen::VectorXd frequencies =
      dft_shifted_energies.segment(opt_.qpmin, qptotal_);

  Anderson mixing_;
  mixing_.Configure(opt_.gw_mixing_order, opt_.gw_mixing_alpha);
  // The QP energies of the last QP solve and the RPA energies it saw (G and
  // W); after the solve, the RPA energies and, with mixing, frequencies are
  // already the input of the next iteration.
  Eigen::VectorXd qp_solution = frequencies;
  Eigen::VectorXd rpa_energies_solved = rpa_.getRPAInputEnergies();

  ScreeningUpdate screening;
  screening.Configure(ScreeningUpdate::Parse(opt_.screening_update),
                      opt_.screening_update_ratio,
                      opt_.screening_update_max_inner);
  bool rebuild_screening = true;
  // QP iterations since the mixing history was (re)started: it restarts when
  // an adaptive update rebuilds W, since the fixed-point map changes then
  Index mixing_iteration = 0;
  Index n_iterations = 0;
  // root tracking: off in the first iteration and for the verifying full
  // search after convergence (and for the rest of the run if that search
  // moves a level)
  tracked_root_.resize(0);
  tracking_active_ = false;
  tracked_local_total_ = 0;
  bool tracking_verified = false;
  bool verifying = false;  // this iteration is the verifying full search

  for (Index i_gw = 0; i_gw < opt_.gw_sc_max_iterations; ++i_gw) {
    gw_sc_iteration_ = i_gw;
    tracking_active_ = opt_.qp_root_tracking && i_gw > 0 && !tracking_verified;
    const Eigen::VectorXd roots_before = tracked_root_;
    if (opt_.reset_3c > 0 && i_gw % opt_.reset_3c == 0 && i_gw != 0) {
      auto t = timings_.Measure("rebuild Mmn");
      Mmn_.Rebuild();
      XTP_LOG(Log::info, log_)
          << TimeStamp() << " Rebuilding 3c integrals" << std::flush;
      DressForEnvironment();     // Rebuild leaves them bare
      rebuild_screening = true;  // the screening frame is gone too
    }
    if (rebuild_screening) {
      if (i_gw == 0) {
        XTP_LOG(Log::error, log_) << TimeStamp() << " Building the screening; "
                                  << MemoryBudget::Usage() << std::flush;
      }
      {
        auto t = timings_.Measure("screening: other");
        if (screening_hook_) {
          screening_hook_(rpa_.getRPAInputEnergies());
        }
        sigma_->PrepareScreening();
      }
      if (i_gw == 0 && SlopeTrace::SeedRequested()) {
        SlopeTrace seed("ks_slopes.tsv", true);
        seed.Write(*sigma_, frequencies, opt_, 0, "R", opt_.homo);
      }
      screening.Built(rpa_.getRPAInputEnergies());
      if (screening.mode() == ScreeningUpdate::Mode::Adaptive &&
          screening.builds() > 1) {
        mixing_ = Anderson();
        mixing_.Configure(opt_.gw_mixing_order, opt_.gw_mixing_alpha);
        mixing_iteration = 0;
      }
      if (const std::string summary = sigma_->ScreeningSummary();
          !summary.empty()) {
        const Log::Level level =
            (i_gw == 0) ? Log::Level::error : Log::Level::info;
        XTP_LOG(level, log_) << TimeStamp() << " " << summary << std::flush;
      }
      if (i_gw == 0) {
        XTP_LOG(Log::error, log_) << TimeStamp() << " Screening built; "
                                  << MemoryBudget::Usage() << std::flush;
      }
      XTP_LOG(Log::info, log_)
          << TimeStamp() << " Calculated screening via RPA (build "
          << screening.builds() << ")" << std::flush;
      if (shift_g && i_gw == 0) {
        ShiftPolesOfG();
      }
    }
    XTP_LOG(Log::info, log_)
        << TimeStamp() << " Solving QP equations " << std::flush;
    const bool mix = opt_.gw_mixing_order > 0 && mixing_iteration > 0;
    if (mix) {
      mixing_.UpdateInput(frequencies);
    }

    const Eigen::VectorXd qp_input = frequencies;
    {
      auto t = timings_.Measure("QP equations (Sigma_c diagonal)");
      frequencies = SolveQP(frequencies);
    }
    qp_solution = frequencies;
    rpa_energies_solved = rpa_.getRPAInputEnergies();
    ++mixing_iteration;
    ++n_iterations;

    if (opt_.gw_sc_max_iterations > 1) {
      Eigen::VectorXd rpa_energies_old = rpa_.getRPAInputEnergies();
      if (mix) {
        if (opt_.gw_mixing_order == 1) {
          XTP_LOG(Log::debug, log_)
              << "GWSC using linear mixing with alpha: " << opt_.gw_mixing_alpha
              << std::flush;
        } else {
          XTP_LOG(Log::debug, log_)
              << "GWSC using Anderson mixing with history "
              << opt_.gw_mixing_order << ", alpha: " << opt_.gw_mixing_alpha
              << std::flush;
        }
        mixing_.UpdateOutput(frequencies);
        Eigen::VectorXd mixed_frequencies = mixing_.MixHistory();
        rpa_.UpdateRPAInputEnergies(dft_energies_, mixed_frequencies,
                                    opt_.qpmin);
        frequencies = mixed_frequencies;

      } else {
        XTP_LOG(Log::debug, log_) << "GWSC using plain update " << std::flush;
        rpa_.UpdateRPAInputEnergies(dft_energies_, frequencies, opt_.qpmin);
      }

      for (int i = 0; i < frequencies.size(); i++) {
        XTP_LOG(Log::debug, log_)
            << "... GWSC iter " << i_gw << " state " << i << " "
            << std::setprecision(9) << frequencies(i) << std::flush;
      }

      XTP_LOG(Log::info, log_)
          << TimeStamp() << " GW_Iteration:" << i_gw
          << " Shift[Hrt]:" << CalcHomoLumoShift(frequencies) << std::flush;
      // logs the largest change of the (mixed) energies; the decision is
      // ScreeningUpdate's, on the residual of the QP solve
      Converged(rpa_.getRPAInputEnergies(), rpa_energies_old, opt_.gw_sc_limit);
      const double residual = (qp_solution - qp_input).cwiseAbs().maxCoeff();
      XTP_LOG(Log::info, log_) << TimeStamp() << " QP residual (solution - "
                               << "input) max=" << residual << std::flush;
      XTP_LOG(Log::info, log_)
          << TimeStamp() << " Largest QP residuals (level: input -> solution): "
          << qp_solver::LargestResiduals(qp_solution, qp_input, opt_.qpmin)
          << std::flush;
      double drift = 0.0;
      const ScreeningUpdate::Next next = screening.Decide(
          residual, rpa_.getRPAInputEnergies(), opt_.gw_sc_limit, &drift);
      if (screening.mode() == ScreeningUpdate::Mode::Adaptive) {
        XTP_LOG(Log::info, log_)
            << TimeStamp() << " Change since the screening was built: " << drift
            << " Hrt after " << screening.inner() << " iteration(s)"
            << ((next == ScreeningUpdate::Next::Rebuild) ? "; rebuilding W"
                                                         : "")
            << std::flush;
      }
      if (verifying && roots_before.size() == qptotal_) {
        // the full search after a converged tracked run: report levels it
        // put on another root than tracking did
        std::vector<Index> moved;
        for (Index l = 0; l < qptotal_; ++l) {
          if (std::abs(tracked_root_(l) - roots_before(l)) >
              10.0 * opt_.gw_sc_limit) {
            moved.push_back(l + opt_.qpmin);
          }
        }
        if (!moved.empty() && next != ScreeningUpdate::Next::Converged) {
          IndexParser rp;
          XTP_LOG(Log::error, log_)
              << TimeStamp() << " QP root tracking: the full search chose "
              << "other roots for levels " << rp.CreateIndexString(moved)
              << "; continuing with the full search" << std::flush;
        }
        verifying = false;
      }
      if (next == ScreeningUpdate::Next::Converged && opt_.qp_root_tracking &&
          !tracking_verified && i_gw > 0) {
        // converged on the tracked roots: one QP solve with the full search
        // (same G and W) checks that they are the roots the full search
        // chooses; if so it converges at once
        tracking_verified = true;
        verifying = true;
        rebuild_screening = false;
        XTP_LOG(Log::info, log_)
            << TimeStamp()
            << " QP root tracking converged; verifying with a full search"
            << std::flush;
        if (i_gw < opt_.gw_sc_max_iterations - 1) {
          continue;
        }
      }
      if (next == ScreeningUpdate::Next::Converged) {
        XTP_LOG(Log::info, log_) << TimeStamp() << " Converged after "
                                 << i_gw + 1 << " GW iterations." << std::flush;
        break;
      } else if (i_gw == opt_.gw_sc_max_iterations - 1) {
        XTP_LOG(Log::error, log_)
            << TimeStamp()
            << " WARNING! GW-self-consistency cycle not converged after "
            << opt_.gw_sc_max_iterations << " iterations." << std::flush;
        XTP_LOG(Log::error, log_)
            << TimeStamp() << "      Run continues. Inspect results carefully!"
            << std::flush;
        break;
      }
      rebuild_screening = (next == ScreeningUpdate::Next::Rebuild);
    }
  }
  screening_builds_ = screening.builds();
  qp_iterations_ = n_iterations;
  tracking_active_ = false;
  if (opt_.gw_sc_max_iterations > 1) {
    XTP_LOG(Log::error, log_)
        << TimeStamp() << " evGW: " << n_iterations << " QP iterations, "
        << screening.builds() << " screening builds ("
        << ScreeningUpdate::Name(screening.mode()) << ")"
        << (opt_.qp_root_tracking
                ? "; root tracking solved " +
                      std::to_string(tracked_local_total_) + " of " +
                      std::to_string(n_iterations * qptotal_) +
                      " level solves locally"
                : std::string())
        << std::flush;
  }
  {
    // Sigma_c of the last QP solve, at its solution and with the energies in
    // G it saw, so that the PQP energies solve their QP equation. The RPA
    // energies updated after the solve (input of a next iteration) stay.
    PrintCompetingRoots(Log::error);
    auto t = timings_.Measure("QP equations (Sigma_c diagonal)");
    const Eigen::VectorXd rpa_energies_next = rpa_.getRPAInputEnergies();
    rpa_.setRPAInputEnergies(rpa_energies_solved);
    Sigma_c_.diagonal() = sigma_->CalcCorrelationDiag(qp_solution);
    rpa_.setRPAInputEnergies(rpa_energies_next);
    qp_solution_ = qp_solution;
    rpa_energies_solved_ = rpa_energies_solved;
  }
  PrintGWA_Energies();
  timings_.Report(log_, Log::error, "GW timing summary");
}

Eigen::VectorXd GW::getGWAResults() const {
  // When QSGW with virtual trimming has run, return the pre-computed merged
  // energy vector (QSGW for the trimmed window, seed for excluded virtuals).
  // This avoids recomputing from sigma matrices which were zeroed post-loop.
  if (qsgw_final_energies_.size() > 0) {
    return qsgw_final_energies_;
  }
  return Sigma_x_.diagonal() + Sigma_c_.diagonal() + Sigma_reac_.diagonal() -
         vxc_.diagonal() + dft_energies_.segment(opt_.qpmin, qptotal_);
}

void GW::PrintCompetingRoots(Log::Level level) const {
  Index n = 0;
  for (const auto& c : competing_roots_) {
    n += c.competing ? 1 : 0;
  }
  if (n == 0) {
    return;
  }
  XTP_LOG(level, log_) << TimeStamp() << " " << n
                       << " QP level(s) with two roots of comparable weight "
                          "(second Z at least half the largest):"
                       << std::flush;
  for (Index i = 0; i < Index(competing_roots_.size()); ++i) {
    const auto& c = competing_roots_[std::size_t(i)];
    if (c.competing) {
      XTP_LOG(level, log_)
          << (boost::format("   Level = %1$4d chosen %2$+1.6f (Z = %3$.3f), "
                            "other %4$+1.6f (Z = %5$.3f)") %
              (i + opt_.qpmin) % c.omega % c.Z % c.omega_alt % c.Z_alt)
                 .str()
          << std::flush;
    }
  }
}

Eigen::VectorXd GW::SolveQP(const Eigen::VectorXd& frequencies) const {
  const Eigen::VectorXd intercepts =
      dft_energies_.segment(opt_.qpmin, qptotal_) + Sigma_x_.diagonal() +
      Sigma_reac_.diagonal() - vxc_.diagonal();
  return SolveQP(frequencies, intercepts);
}

Eigen::VectorXd GW::SolveQP(const Eigen::VectorXd& frequencies,
                            const Eigen::VectorXd& intercepts) const {
  sigma_->ResetDiagEvalCounter();
  competing_roots_.assign(std::size_t(qptotal_), qp_solver::CompetingRoots{});

  Eigen::VectorXd frequencies_new = frequencies;
  Eigen::Array<bool, Eigen::Dynamic, 1> converged =
      Eigen::Array<bool, Eigen::Dynamic, 1>::Zero(qptotal_);

  QPStats total_stats;
  const bool track = opt_.qp_root_tracking;
  const bool use_tracked =
      track && tracking_active_ && tracked_root_.size() == qptotal_;
  Eigen::VectorXd roots_new = frequencies;
  Eigen::VectorXd Z_new = Eigen::VectorXd::Zero(qptotal_);
  Index n_local = 0;

  // HOMO-LUMO midpoint of the current QP guesses (DFT energies where a
  // level is outside the QP range), for SolveQP_Grid's restricted window.
  {
    const Index h = opt_.homo - opt_.qpmin;
    const double e_homo =
        (h >= 0 && h < qptotal_) ? frequencies[h] : dft_energies_(opt_.homo);
    const double e_lumo = (h + 1 >= 0 && h + 1 < qptotal_)
                              ? frequencies[h + 1]
                              : dft_energies_(opt_.homo + 1);
    qp_midgap_ = 0.5 * (e_homo + e_lumo);
  }

#ifdef _OPENMP
  Index use_threads =
      OPENMP::getMaxThreads() > qptotal_ ? qptotal_ : OPENMP::getMaxThreads();
#else
  Index use_threads = 1;
#endif

#pragma omp parallel for schedule(dynamic) num_threads(use_threads)
  for (Index gw_level = 0; gw_level < qptotal_; ++gw_level) {

    double initial_f = frequencies[gw_level];
    double intercept = intercepts[gw_level];
    boost::optional<double> newf;
    QPStats local_stats;
    double Z_root = 0.0;

    if (use_tracked) {
      auto cand = SolveQP_Tracked(intercept, initial_f, gw_level, &local_stats);
      if (cand) {
        newf = cand->omega;
        Z_root = cand->Z;
#pragma omp atomic
        ++n_local;
      }
    }
    if (!newf && opt_.qp_solver == "fixedpoint") {
      newf = SolveQP_FixedPoint(intercept, initial_f, gw_level, &local_stats);
    }
    if (newf) {
      frequencies_new[gw_level] = newf.value();
      converged[gw_level] = true;
    } else {
      QPStats grid_stats;
      newf = SolveQP_Grid(intercept, initial_f, gw_level, &grid_stats);
      local_stats.Add(grid_stats);
      if (newf) {
        frequencies_new[gw_level] = newf.value();
        converged[gw_level] = true;
      } else {
        QPStats lin_stats;
        newf =
            SolveQP_Linearisation(intercept, initial_f, gw_level, &lin_stats);
        local_stats.Add(lin_stats);
        if (newf) {
          frequencies_new[gw_level] = newf.value();
        }
      }
    }
    if (track && newf) {
      roots_new[gw_level] = newf.value();
      if (Z_root <= 0.0) {
        // weight of a root from the full search, for the next local one
        QPFunc fqp(gw_level, *sigma_.get(), intercept);
        const double d = fqp.deriv(newf.value());
        Z_root = (std::abs(d) > 1e-14) ? -1.0 / d : 0.0;
      }
      Z_new[gw_level] = Z_root;
    }

#pragma omp critical
    {
      total_stats.Add(local_stats);
    }
  }

  if (track) {
    tracked_change_ =
        (tracked_root_.size() == qptotal_)
            ? Eigen::VectorXd((roots_new - tracked_root_).cwiseAbs())
            : Eigen::VectorXd::Zero(qptotal_);
    tracked_root_ = roots_new;
    tracked_Z_ = Z_new;
    tracked_local_ = n_local;
    tracked_local_total_ += n_local;
    if (use_tracked) {
      XTP_LOG(Log::info, log_)
          << TimeStamp() << " QP root tracking: " << n_local << " of "
          << qptotal_ << " levels solved near their previous root"
          << std::flush;
    }
  }

  if (!converged.all()) {
    std::vector<Index> states;
    for (Index s = 0; s < converged.size(); s++) {
      if (!converged[s]) {
        states.push_back(s);
      }
    }
    IndexParser rp;
    XTP_LOG(Log::error, log_) << TimeStamp() << " Not converged PQP states are:"
                              << rp.CreateIndexString(states) << std::flush;
    XTP_LOG(Log::error, log_)
        << TimeStamp() << " Increase the grid search interval" << std::flush;
  }

  XTP_LOG(Log::info, log_) << TimeStamp()
                           << " Sigma diagonal evaluations in SolveQP: "
                           << sigma_->GetDiagEvalCounter() << std::flush;

  XTP_LOG(Log::info, log_) << TimeStamp() << " QP diagnostics: " << "scan="
                           << total_stats.sigma_scan_calls
                           << " refine=" << total_stats.sigma_refine_calls
                           << " deriv_sigma="
                           << total_stats.sigma_derivative_calls
                           << " other=" << total_stats.sigma_other_calls
                           << " total_sigma=" << total_stats.TotalSigmaCalls()
                           << " unique_omega="
                           << total_stats.sigma_unique_frequencies
                           << " repeat_sigma=" << total_stats.sigma_repeat_calls
                           << " deriv_calls=" << total_stats.deriv_calls
                           << std::flush;

  return frequencies_new;
}

boost::optional<qp_solver::RootCandidate> GW::SolveQP_Tracked(
    double intercept0, double frequency0, Index gw_level,
    QPStats* stats) const {
  const double center = tracked_root_(gw_level);
  // a few times the last change of the root or of the input, within limits
  const double moved =
      std::max(tracked_change_(gw_level), std::abs(frequency0 - center));
  const double halfwidth = std::clamp(4.0 * moved, 0.01, 0.1);
  QPFunc fqp(gw_level, *sigma_.get(), intercept0);
  qp_solver::SolverOptions solver_opt;
  solver_opt.g_sc_limit = opt_.g_sc_limit;
  solver_opt.qp_bisection_max_iter = opt_.g_sc_max_iterations;
  solver_opt.qp_dense_spacing = opt_.qp_dense_spacing;
  auto cand = qp_solver::SolveQP_Tracked(fqp, center, halfwidth,
                                         tracked_Z_(gw_level), 0.5, solver_opt,
                                         opt_.qp_root_finder == "brent");
  if (stats != nullptr) {
    *stats = fqp.GetStats();
  }
  return cand;
}

boost::optional<double> GW::SolveQP_Linearisation(double intercept0,
                                                  double frequency0,
                                                  Index gw_level,
                                                  QPStats* stats) const {
  boost::optional<double> newf = boost::none;

  QPFunc fqp(gw_level, *sigma_.get(), intercept0);

  // fqp.deriv is f'(w) = dSigma_c/dw - 1
  newf = qp_solver::LinearisedRoot(frequency0,
                                   fqp.value(frequency0, EvalStage::Other),
                                   fqp.deriv(frequency0));

  if (stats != nullptr) {
    *stats = fqp.GetStats();
  }
  return newf;
}

boost::optional<double> GW::SolveQP_Grid_Windowed_Adaptive(
    double intercept0, double frequency0, Index gw_level, double left_limit,
    double right_limit, bool allow_rejected_return, QPStats* stats) const {

  QPFunc fqp(gw_level, *sigma_.get(), intercept0);

  qp_solver::SolverOptions solver_opt;

  // Pass only canonical search controls into the shared grid-search utility.
  // RKS and UKS intentionally use the same search semantics; only the sigma
  // evaluator differs between the two implementations.
  solver_opt.g_sc_limit = opt_.g_sc_limit;
  solver_opt.qp_bisection_max_iter = opt_.g_sc_max_iterations;
  solver_opt.qp_full_window_half_width = opt_.qp_full_window_half_width;
  solver_opt.qp_dense_spacing = opt_.qp_dense_spacing;
  solver_opt.qp_adaptive_shell_width = opt_.qp_adaptive_shell_width;
  solver_opt.qp_adaptive_shell_count = opt_.qp_adaptive_shell_count;
  solver_opt.prefer_nearest_root =
      opt_.qp_root_continuity && gw_sc_iteration_ > 0;

  QPWindowDiagnostics wdiag;
  std::vector<QPRootCandidate> accepted_roots;
  std::vector<QPRootCandidate> rejected_roots;

  bool use_brent = false;
  if (opt_.qp_root_finder == "brent") {
    use_brent = true;
  }

  auto result = qp_solver::SolveQP_Grid_Windowed(
      fqp, frequency0, left_limit, right_limit, gw_sc_iteration_, solver_opt,
      &wdiag, &accepted_roots, &rejected_roots, use_brent);

  if (Log::current_level > Log::error) {
#pragma omp critical
    {
      if (!accepted_roots.empty() || !rejected_roots.empty()) {
        XTP_LOG(Log::info, log_)
            << " Adaptive scan qplevel:" << gw_level << " center="
            << std::max(left_limit, std::min(right_limit, frequency0))
            << " shells=" << wdiag.shells_explored
            << " first_interval_shell=" << wdiag.first_interval_shell
            << " first_accepted_shell=" << wdiag.first_accepted_shell
            << " intervals=" << wdiag.intervals_found << std::flush;
      }
    }
  }

  if (stats != nullptr) {
    *stats = fqp.GetStats();
  }

  if (!accepted_roots.empty()) {
    if (result) {
      RecordCompetingRoots(gw_level, accepted_roots, result.value());
    }
    return result;
  }

  if (!rejected_roots.empty() && !allow_rejected_return) {
    if (Log::current_level > Log::error) {
#pragma omp critical
      {
        XTP_LOG(Log::info, log_)
            << " Adaptive scan qplevel:" << gw_level
            << " produced only rejected roots in [" << left_limit << ", "
            << right_limit << "], forcing wider retry" << std::flush;
      }
    }
    return boost::none;
  }

  return result;
}

boost::optional<double> GW::SolveQP_Grid_Windowed_Dense(
    double intercept0, double frequency0, Index gw_level, double left_limit,
    double right_limit, bool allow_rejected_return, QPStats* stats) const {

  QPFunc fqp(gw_level, *sigma_.get(), intercept0);

  qp_solver::SolverOptions solver_opt;

  // The dense path performs a uniform sign-change scan over the requested
  // interval. Its spacing is qp_dense_spacing, not the adaptive shell width.
  solver_opt.g_sc_limit = opt_.g_sc_limit;
  solver_opt.qp_bisection_max_iter = opt_.g_sc_max_iterations;
  solver_opt.qp_full_window_half_width = opt_.qp_full_window_half_width;
  solver_opt.qp_dense_spacing = opt_.qp_dense_spacing;
  solver_opt.qp_adaptive_shell_width = opt_.qp_adaptive_shell_width;
  solver_opt.qp_adaptive_shell_count = opt_.qp_adaptive_shell_count;
  solver_opt.prefer_nearest_root =
      opt_.qp_root_continuity && gw_sc_iteration_ > 0;

  const bool use_brent = (opt_.qp_root_finder == "brent");

  std::vector<QPRootCandidate> accepted_roots;
  std::vector<QPRootCandidate> rejected_roots;
  std::vector<std::pair<double, double>> roots;  // omega : Z

  if (left_limit < right_limit) {
    double freq_prev = left_limit;
    double targ_prev = fqp.value(freq_prev, EvalStage::Scan);

    // Dense scanning is the robustness path: it uniformly samples the entire
    // interval to avoid missing sign changes that a coarser adaptive shell
    // search might step over.
    const Index n_steps = std::max<Index>(
        2, static_cast<Index>(
               std::ceil((right_limit - left_limit) / opt_.qp_dense_spacing)) +
               1);

    auto node = [&](Index i_node) {
      return (i_node == n_steps - 1)
                 ? right_limit
                 : std::min(right_limit,
                            left_limit + static_cast<double>(i_node) *
                                             opt_.qp_dense_spacing);
    };
    {
      // all scan nodes in one batch
      std::vector<double> nodes;
      for (Index i_node = 1; i_node < n_steps; ++i_node) {
        nodes.push_back(node(i_node));
      }
      qp_solver::PrefetchIfAvailable(fqp, nodes, 0);
    }

    for (Index i_node = 1; i_node < n_steps; ++i_node) {
      const double freq = node(i_node);

      const double targ = fqp.value(freq, EvalStage::Scan);

      if (targ_prev * targ < 0.0) {
        auto cand =
            qp_solver::RefineQPInterval(freq_prev, targ_prev, freq, targ, fqp,
                                        frequency0, solver_opt, use_brent);
        if (cand) {
          roots.emplace_back(cand->omega, cand->Z);
          if (cand->accepted) {
            accepted_roots.push_back(*cand);
          } else {
            rejected_roots.push_back(*cand);
          }
        }
      }

      freq_prev = freq;
      targ_prev = targ;
    }
  }

  if (Log::current_level > Log::error) {
#pragma omp critical
    {
      if (accepted_roots.empty() && rejected_roots.empty()) {
        XTP_LOG(Log::info, log_)
            << " Dense scan qplevel:" << gw_level << " found no roots in ["
            << left_limit << ", " << right_limit << "]" << std::flush;
      } else {
        XTP_LOG(Log::info, log_)
            << " Dense scan qplevel:" << gw_level << " roots (omega:Z)\n\t\t";
        for (const auto& root : roots) {
          XTP_LOG(Log::info, log_) << std::setprecision(5) << root.first << ":"
                                   << root.second << " ";
        }
        XTP_LOG(Log::info, log_) << std::flush;
      }
    }
  }

  if (stats != nullptr) {
    *stats = fqp.GetStats();
  }

  if (!accepted_roots.empty()) {
    const double best = qp_solver::SelectRoot(accepted_roots, solver_opt).omega;
    RecordCompetingRoots(gw_level, accepted_roots, best);
    return best;
  }

  if (!rejected_roots.empty()) {
    if (!allow_rejected_return) {
      if (Log::current_level > Log::error) {
#pragma omp critical
        {
          XTP_LOG(Log::info, log_)
              << " Dense scan qplevel:" << gw_level
              << " produced only rejected roots in [" << left_limit << ", "
              << right_limit << "], forcing wider retry" << std::flush;
        }
      }
      return boost::none;
    }

    auto least_bad = std::max_element(
        rejected_roots.begin(), rejected_roots.end(),
        [](const QPRootCandidate& a, const QPRootCandidate& b) {
          return qp_solver::ScoreRoot(a) < qp_solver::ScoreRoot(b);
        });
    return least_bad->omega;
  }

  return boost::none;
}

boost::optional<double> GW::SolveQP_Grid_Windowed(
    double intercept0, double frequency0, Index gw_level, double left_limit,
    double right_limit, bool allow_rejected_return, QPStats* stats) const {

  if (opt_.qp_grid_search_mode == "adaptive") {
    return SolveQP_Grid_Windowed_Adaptive(intercept0, frequency0, gw_level,
                                          left_limit, right_limit,
                                          allow_rejected_return, stats);
  }

  if (opt_.qp_grid_search_mode == "dense") {
    return SolveQP_Grid_Windowed_Dense(intercept0, frequency0, gw_level,
                                       left_limit, right_limit,
                                       allow_rejected_return, stats);
  }

  if (opt_.qp_grid_search_mode == "adaptive_with_dense_fallback") {
    QPStats total_stats;
    auto adaptive = SolveQP_Grid_Windowed_Adaptive(
        intercept0, frequency0, gw_level, left_limit, right_limit,
        allow_rejected_return, &total_stats);
    if (adaptive) {
      if (stats != nullptr) {
        *stats = total_stats;
      }
      return adaptive;
    }

    QPStats dense_stats;
    auto dense = SolveQP_Grid_Windowed_Dense(
        intercept0, frequency0, gw_level, left_limit, right_limit,
        allow_rejected_return, &dense_stats);
    total_stats.Add(dense_stats);

    if (Log::current_level > Log::error) {
#pragma omp critical
      {
        XTP_LOG(Log::info, log_)
            << " Adaptive QP scan failed for qplevel:" << gw_level
            << ", retrying dense grid scan in [" << left_limit << ", "
            << right_limit << "]" << std::flush;
      }
    }

    if (stats != nullptr) {
      *stats = total_stats;
    }
    return dense;
  }

  throw std::runtime_error("Unknown gw.qp_grid_search_mode '" +
                           opt_.qp_grid_search_mode + "'");
}

boost::optional<double> GW::SolveQP_Grid(double intercept0, double frequency0,
                                         Index gw_level, QPStats* stats) const {
  // The full QP search window is now controlled explicitly and no longer
  // inferred from the dense-grid spacing.
  const double range = opt_.qp_full_window_half_width;

  const double full_left_limit = frequency0 - range;
  const double full_right_limit = frequency0 + range;

  double restricted_left_limit = full_left_limit;
  double restricted_right_limit = full_right_limit;

  bool use_restricted_window = false;

  if (opt_.qp_restrict_search) {
    const Index mo_level = gw_level + opt_.qpmin;
    const bool is_occupied = (mo_level <= opt_.homo);

    // The fixed bounds (-qp_zero_margin for occupied levels,
    // qp_virtual_min_energy for virtual ones) assume the level itself lies
    // inside them. An environment can move it outside -- an embedded LUMO
    // below -0.1 Ha -- and then every restricted scan fails and falls back
    // to the full dense window. In that case only, the bound moves to the
    // HOMO-LUMO midpoint, which separates occupied from virtual levels
    // wherever they are.
    if (is_occupied) {
      const double bound = (frequency0 < -opt_.qp_zero_margin)
                               ? -opt_.qp_zero_margin
                               : qp_midgap_;
      restricted_right_limit = std::min(full_right_limit, bound);
    } else {
      const double bound = (frequency0 > opt_.qp_virtual_min_energy)
                               ? opt_.qp_virtual_min_energy
                               : qp_midgap_;
      restricted_left_limit = std::max(full_left_limit, bound);
    }

    const double tol = 1e-12;
    use_restricted_window =
        (std::abs(restricted_left_limit - full_left_limit) > tol) ||
        (std::abs(restricted_right_limit - full_right_limit) > tol);
  }

  if (use_restricted_window && restricted_left_limit < restricted_right_limit) {
    auto restricted =
        SolveQP_Grid_Windowed(intercept0, frequency0, gw_level,
                              restricted_left_limit, restricted_right_limit,
                              false,  // accepted roots only
                              stats);
    if (restricted) {
      return restricted;
    }

    if (Log::current_level > Log::error) {
#pragma omp critical
      {
        XTP_LOG(Log::info, log_)
            << " Restricted QP search failed for qplevel:" << gw_level
            << " in window [" << restricted_left_limit << ", "
            << restricted_right_limit << "], forcing full dense window ["
            << full_left_limit << ", " << full_right_limit << "]" << std::flush;
      }
    }

    // Important: do NOT go back to adaptive here.
    // The restricted window already failed to produce an accepted root.
    // Force the old robust full-window dense search.
    return SolveQP_Grid_Windowed_Dense(intercept0, frequency0, gw_level,
                                       full_left_limit, full_right_limit, true,
                                       stats);
  }

  return SolveQP_Grid_Windowed(intercept0, frequency0, gw_level,
                               full_left_limit, full_right_limit, true, stats);
}

boost::optional<double> GW::SolveQP_FixedPoint(double intercept0,
                                               double frequency0,
                                               Index gw_level,
                                               QPStats* stats) const {
  boost::optional<double> newf = boost::none;
  QPFunc f(gw_level, *sigma_.get(), intercept0);
  NewtonRapson<QPFunc> newton = NewtonRapson<QPFunc>(
      opt_.g_sc_max_iterations, opt_.g_sc_limit, opt_.qp_solver_alpha);
  double freq_new = newton.FindRoot(f, frequency0);
  if (newton.getInfo() == NewtonRapson<QPFunc>::success) {
    newf = freq_new;
  }
  if (stats != nullptr) {
    *stats = f.GetStats();
  }
  return newf;
}

bool GW::Converged(const Eigen::VectorXd& e1, const Eigen::VectorXd& e2,
                   double epsilon) const {
  Index state = 0;
  bool energies_converged = true;
  double diff_max = (e1 - e2).cwiseAbs().maxCoeff(&state);
  if (diff_max > epsilon) {
    energies_converged = false;
  }
  XTP_LOG(Log::info, log_) << TimeStamp() << " E_diff max=" << diff_max
                           << " StateNo:" << state << std::flush;
  return energies_converged;
}

void GW::CalculateHQP() {
  if (!sigma_->HasOffDiagonal()) {
    XTP_LOG(Log::error, log_)
        << TimeStamp() << " WARNING: no off-diagonal Sigma_c for sigma "
        << "integration " << opt_.sigma_integration
        << "; the DQP Hamiltonian has no off-diagonal correlation"
        << std::flush;
  }
  const auto start = std::chrono::steady_clock::now();
  Eigen::VectorXd diag_backup = Sigma_c_.diagonal();
  Sigma_c_ = sigma_->CalcCorrelationOffDiag(getGWAResults());
  Sigma_c_.diagonal() = diag_backup;
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Sigma_c off-diagonal ("
      << qptotal_ * (qptotal_ - 1) / 2 << " pairs) took "
      << std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
             .count()
      << " s" << std::flush;
}

// =============================================================================
// GW::CalculateQSGW
//
// Quasiparticle self-consistent GW: iterates the rotation of the
// three-centre integrals until the QP energies are converged.
//
// Index conventions (same as evGW throughout):
//   gw_level  : 0-based index within the QP window  [0, qptotal_)
//   MO level  : absolute MO index = gw_level + opt_.qpmin
//
// In the DFT-MO basis of the window
//   H_QSGW = (diag(e_DFT) - V_xc) + U tilde_Sigma U^T,
// with U the current QP orbitals (columns, phi_i = sum_k U_ki psi_k) and
//   tilde_Sigma_ij = Sigma_x,ij + 1/2 [Sigma_c,ij(E_i) + Sigma_c,ij(E_j)]
// in the QP basis, E_i the QP energy of phi_i. tilde_Sigma is evaluated
// with the integrals rotated to the QP orbitals (both orbital indices), so
// external indices, internal sums, energies and screening all refer to the
// same orbitals. CalcCorrelationOffDiag returns the symmetrised off-diagonal
// part, CalcCorrelationDiag the diagonal.
// =============================================================================
void GW::CalculateQSGW() {
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Starting QSGW self-consistency loop  " << std::flush;

  XTP_LOG(Log::error, log_)
      << TimeStamp() << " QSGW start: qptotal_=" << qptotal_
      << " vxc rows=" << vxc_.rows() << " cols=" << vxc_.cols()
      << " Sigma_x rows=" << Sigma_x_.rows() << std::flush;

  // Initialise: start from evGW/G0W0 seed energies.
  const Eigen::VectorXd e_qp_full = getGWAResults();  // full [qpmin,qpmax]
  qsgw_seed_energies_ = e_qp_full;

  // ── Virtual-level threshold: auto-trim qpmax ─────────────────────────────
  // Scan virtual levels from LUMO upward. Exclude the first virtual whose
  // perturbative correction |e_QP - e_DFT| exceeds qsgw_max_virt_correction.
  // Occupied states are never excluded — large core corrections are physical.
  Index qsgw_qpmax = opt_.qpmax;
  {
    const Index lumo_local = opt_.homo - opt_.qpmin + 1;
    bool trimmed = false;
    for (Index n = lumo_local; n < qptotal_; n++) {
      const double corr =
          std::abs(e_qp_full(n) - dft_energies_(opt_.qpmin + n));
      if (corr > opt_.qsgw_max_virt_correction) {
        qsgw_qpmax = opt_.qpmin + n - 1;
        trimmed = true;
        XTP_LOG(Log::error, log_)
            << TimeStamp() << "  QSGW virtual threshold: level "
            << (opt_.qpmin + n)
            << " correction = " << corr * votca::tools::conv::hrt2ev
            << " eV exceeds "
            << opt_.qsgw_max_virt_correction * votca::tools::conv::hrt2ev
            << " eV. Trimming QSGW window to [" << opt_.qpmin << ","
            << qsgw_qpmax << "]." << std::flush;
        break;
      }
    }
    if (!trimmed) {
      XTP_LOG(Log::error, log_)
          << TimeStamp() << "  QSGW virtual threshold: all corrections within "
          << opt_.qsgw_max_virt_correction * votca::tools::conv::hrt2ev
          << " eV. Using full window [" << opt_.qpmin << "," << qsgw_qpmax
          << "]." << std::flush;
    }
  }

  const Index qsgw_qptotal = qsgw_qpmax - opt_.qpmin + 1;
  const bool window_trimmed = (qsgw_qpmax < opt_.qpmax);

  // If trimmed, reconfigure sigma for the reduced window
  if (window_trimmed) {
    sigma_->configure(SigmaOptions(qsgw_qpmax));
    Sigma_x_ = Eigen::MatrixXd::Zero(qsgw_qptotal, qsgw_qptotal);
    Sigma_c_ = Eigen::MatrixXd::Zero(qsgw_qptotal, qsgw_qptotal);
  }

  Eigen::VectorXd e_qp = e_qp_full.head(qsgw_qptotal);
  if (opt_.qsgw_seed == "ks") {
    // KS Green's function as the start (the seed run only set the trim)
    e_qp = dft_energies_.segment(opt_.qpmin, qsgw_qptotal);
    XTP_LOG(Log::error, log_)
        << TimeStamp() << "  QSGW starts from the KS energies (qsgw_seed ks)"
        << std::flush;
  }
  qsgw_rotation_ = Eigen::MatrixXd::Identity(qsgw_qptotal, qsgw_qptotal);

  if (opt_.sigma_integration == "cda") {
    throw std::runtime_error(
        "GW::CalculateQSGW: QSGW is not supported with the CDA sigma "
        "integration method. The Gaussian quadrature grid used by CDA becomes "
        "ill-conditioned as the QP wavefunctions rotate away from the DFT-MO "
        "basis, causing numerical divergence. Use sigma_integration=ppm or "
        "sigma_integration=exact instead.");
  }
  XTP_LOG(Log::error, log_) << TimeStamp() << "  QSGW mapping: "
                            << opt_.qsgw_mapping << std::flush;
  if (opt_.qsgw_regularization == "srg") {
    citations::Cite("Marie:2023");
    XTP_LOG(Log::error, log_)
        << TimeStamp()
        << "  QSGW static self-energy: SRG regularization (Marie and Loos), "
           "s = "
        << opt_.qsgw_srg_s << " Ha^-2 (eta-equivalent "
        << std::sqrt(0.5 / opt_.qsgw_srg_s) << " Ha)" << std::flush;
  }

  // H0 = diag(e_DFT) - V_xc in the DFT-MO basis of the window (the full
  // V_xc matrix: H_KS is diagonal there, H_KS - V_xc is not)
  Eigen::MatrixXd H0 = -vxc_.topLeftCorner(qsgw_qptotal, qsgw_qptotal);
  H0.diagonal() += dft_energies_.segment(opt_.qpmin, qsgw_qptotal);

  // Store a copy of the original (unrotated) Mmn_ QP-window slices.
  // At each iteration we restore Mmn_ to the DFT-MO state and apply the full
  // rotation qsgw_rotation_ in one shot.
  // This is necessary because dU (eigenvectors of H_QSGW, always in DFT-MO
  // basis) gives the total rotation from DFT-MOs directly, not an incremental
  // rotation relative to the previous QP basis.
  // Store ALL m-slices in the full RPA window, not just the QP window.
  // PrepareScreening (PPM, CDA) calls MultiplyRightWithAuxMatrix which
  // overwrites all slices including those outside the QP window (e.g. the
  // core level when qpmin > rpamin). If we only restore QP-window slices,
  // out-of-window slices accumulate PPM-basis corruption across iterations,
  // causing the persistent oscillation seen when qpmin > rpamin.
  // Dressed for the correlation part, as in CalculateGWPerturbation --
  // the caller may have refilled the integrals since. Exchange and the
  // reaction-field self-energy are computed with kernels that undo it.
  DressForEnvironment();
  const Index mtotal = Mmn_.msize();
  std::vector<Eigen::MatrixXd> Mmn_orig(mtotal);
  for (Index m = 0; m < mtotal; m++) {
    Mmn_orig[m] = Mmn_[m];
  }
  // The auxiliary frame the snapshot is in (PrepareScreening of the seed
  // run may have rotated it), restored with it below. The bare Coulomb
  // terms are blind to it; an environment reaction field is not.
  const Eigen::MatrixXd aux_frame_orig = Mmn_.AuxFrame();

  // Hybrid starting points. H_KS = h + J + a K[rho_DFT] + v_xc^sl, and V_xc
  // holds only the semilocal part (perturbative GW uses (1 - a) Sigma_x for
  // that reason), so diag(e_DFT) - V_xc still contains a K[rho_DFT]. The loop
  // adds the full exchange of the current QP orbitals; remove the starting
  // point's share once, here, so that H = h + J + Sigma_x[QP] + Sigma_c for
  // any functional. K[rho_DFT] is the exchange matrix in the unrotated DFT
  // orbitals, with the frozen core (the same terms as in the loop, at
  // iteration 0). For a = 0 nothing changes.
  if (opt_.ScaHFX > 0.0) {
    Eigen::MatrixXd K0 = sigma_->CalcExchangeMatrix();
    if (core_exchange_.size() > 0) {
      K0 += core_exchange_.topLeftCorner(qsgw_qptotal, qsgw_qptotal);
    }
    H0 -= opt_.ScaHFX * K0;
    XTP_LOG(Log::error, log_)
        << TimeStamp() << "  QSGW from a hybrid start: removed " << opt_.ScaHFX
        << " x exchange of the DFT orbitals from H0" << std::flush;
    if (opt_.rpamin > 0 && core_exchange_.size() == 0) {
      // H_KS holds a K of the frozen core too; without core exchange the
      // loop neither removes it nor adds the full one back, so the core
      // exchange enters with weight a instead of 1 and the fixed point
      // depends on the functional.
      XTP_LOG(Log::error, log_)
          << TimeStamp()
          << "  WARNING: QSGW from a hybrid start with a frozen core and "
             "core_exchange=false: the exchange with the core stays at "
          << opt_.ScaHFX
          << " x its full value, so the result depends on the starting "
             "functional. Use core_exchange=true."
          << std::flush;
    }
  }

  // Hartree: H_KS contains J[rho_DFT]. With hartree update on, the loop adds
  // J[rho_QP] - J[rho_DFT] of the active occupied levels (the frozen core
  // does not change), so H = h + J[rho_QP] + Sigma_x[QP] + Sigma_c: the
  // occupied space is then fully self-consistent.
  //
  // In an environment H_KS also holds the potential of the dipoles that
  // rho_DFT induced in the QM/MM loop. Those must follow the density as
  // well: the update is then with u = v + v_reac, the interaction the
  // dressed W is built from, J_u[rho_QP] - J_u[rho_DFT]. The response is
  // that of the GW reaction field (smeared sites), not of the point Thole
  // sites of the ground-state loop; it is linear, so only the change of
  // the density enters.
  const bool hartree_screened = opt_.qsgw_hartree_update &&
                                opt_.qsgw_hartree_screened &&
                                reaction_field_.size() > 0;
  Eigen::MatrixXd J0;       // J (or J_u) of the DFT orbitals
  Eigen::MatrixXd J0_bare;  // bare part, for the decomposition in the log
  if (opt_.qsgw_hartree_update) {
    J0_bare = sigma_->CalcHartreeMatrix();
    J0 =
        hartree_screened ? sigma_->CalcHartreeMatrix(reaction_field_) : J0_bare;
    if (reaction_field_.size() > 0) {
      XTP_LOG(Log::error, log_)
          << TimeStamp() << "  QSGW Hartree update with "
          << (hartree_screened ? "u = v + v_reac (screened)"
                               : "the bare v (environment does not follow)")
          << std::flush;
    }
  }
  // Diagnostics of what drives the environment's effect, per iteration
  const Index homo_w = opt_.homo - opt_.qpmin;  // HOMO in the window
  const Index nocc_w = homo_w + 1;
  const Index nvirt_w = qsgw_qptotal - nocc_w;
  Eigen::VectorXd sigma_reac_diag0;

  // Fixed-point problem in tilde_Sigma (DFT-MO basis of the window):
  //   S_in -> H = H0 + S_in -> (E, U) -> S_out = F(S_in),
  // solved with Anderson/Pulay mixing of the pairs (S_in, S_out); energies
  // and orbitals always come from the same H. Converged when the residual
  // max|S_out - S_in| and the change of the QP energies are below
  // qsgw_sc_limit; the result is the eigensystem of H0 + S_out.
  // Reuses gw_mixing_order and gw_mixing_alpha.
  Anderson qsgw_mixer;
  qsgw_mixer.Configure(opt_.gw_mixing_order, opt_.gw_mixing_alpha);
  XTP_LOG(Log::error, log_)
      << TimeStamp() << "  QSGW mixer: order=" << opt_.gw_mixing_order
      << " alpha=" << opt_.gw_mixing_alpha << std::flush;

  // Start consistently: G and W with the seed QP energies in iteration 0
  // (after G0W0 the RPA energies are still the DFT ones).
  rpa_.UpdateRPAInputEnergies(dft_energies_, e_qp, opt_.qpmin);

  const Index nflat = qsgw_qptotal * qsgw_qptotal;
  auto diagonalise = [&](const Eigen::VectorXd& S, Index iter) {
    const Eigen::MatrixXd H = H0 + Eigen::Map<const Eigen::MatrixXd>(
                                       S.data(), qsgw_qptotal, qsgw_qptotal);
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(H);
    if (es.info() != Eigen::ComputationInfo::Success) {
      throw std::runtime_error(
          "GW::CalculateQSGW: diagonalisation of H_QSGW failed at iter " +
          std::to_string(iter));
    }
    return es;
  };

  // RKS fixed-point diagnostics for isolated, single-job working directories.
  // Normal runs must neither read control files nor perform the extra
  // eigensolve.
  const char* diagnostic_mode = std::getenv("VOTCA_XTP_QSGW_DIAGNOSTICS");
  const bool diagnostics = diagnostic_mode != nullptr;
  const std::string mode = diagnostics ? diagnostic_mode : "";
  if (diagnostics && mode != "linear" && mode != "legacy" &&
      mode != "anderson" && mode != "guarded" && mode != "poles")
    throw std::runtime_error("Invalid VOTCA_XTP_QSGW_DIAGNOSTICS");
  if (diagnostics && (nocc_w < 1 || nvirt_w < 1))
    throw std::runtime_error(
        "QSGW diagnostics require occupied and virtual orbitals");
  const bool linear = mode == "linear";
  const bool fixed =
      diagnostics && std::getenv("VOTCA_XTP_QSGW_FIXED") != nullptr;
  const bool guarded = mode == "guarded";
  const auto nlab = qsgw_qptotal;
  std::ofstream trace, hist, recovery;
  std::ifstream start, group;
  if (diagnostics) {
    trace.exceptions(std::ios::failbit | std::ios::badbit);
    trace.open("trace.dat");
    trace << std::setprecision(16);
    if (guarded) recovery.open("recovery.dat");
    if (std::getenv("VOTCA_XTP_QSGW_DUMP")) {
      hist.exceptions(std::ios::failbit | std::ios::badbit);
      hist.open("map.bin", std::ios::binary);
    }
    if (std::getenv("VOTCA_XTP_QSGW_START")) {
      start.open("start.bin", std::ios::binary);
      if (!start) throw std::runtime_error("Cannot read QSGW start.bin");
    }
    if (std::getenv("VOTCA_XTP_QSGW_PROJECT")) {
      group.open("group.bin", std::ios::binary);
      if (!group || group.peek() == EOF)
        throw std::runtime_error("Cannot read QSGW group.bin");
    }
  }
  std::vector<Eigen::MatrixXd> reps;
  while (group.is_open() && group.peek() != EOF) {
    Eigen::MatrixXd d(nlab, nlab);
    if (!group.read(reinterpret_cast<char*>(d.data()), sizeof(double) * nflat))
      throw std::runtime_error("group size");
    reps.push_back(d);
  }
  // Project the whole Hamiltonian. Keep S_out unprojected for the residual.
  auto proj = [&](Eigen::VectorXd v) {
    if (reps.empty()) return v;
    Eigen::MatrixXd h =
        H0 + Eigen::Map<const Eigen::MatrixXd>(v.data(), nlab, nlab);
    Eigen::MatrixXd p = Eigen::MatrixXd::Zero(nlab, nlab);
    for (const auto& d : reps) p.noalias() += d * h * d.transpose();
    p /= double(reps.size());
    p -= H0;
    v = Eigen::Map<const Eigen::VectorXd>(p.data(), nflat);
    return v;
  };
  QSGWResponse response;
  if (response.Enabled() && (!reps.empty() || guarded || linear ||
                             opt_.qsgw_convergence == "greens_function"))
    throw std::runtime_error("QSGW response requires unprojected Anderson and energy convergence");
  if (response.Continuation() && (diagnostics || opt_.qsgw_regularization != "srg"))
    throw std::runtime_error("QSGW continuation requires SRG regularization without map diagnostics");
  QSGWFlow flow(response.Continuation(), opt_.qsgw_srg_s,
                opt_.qsgw_max_iterations, response.Fine());
  std::ofstream stages;
  if (response.Continuation()) {
    stages.exceptions(std::ios::failbit | std::ios::badbit);
    stages.open("qsgw_flow.tsv");
    stages << std::setprecision(16)
           << "iter\tstage\ts\tres_Ha\tdE_Ha\tadvance\tat_limit\tconverged\n";
  }
  // Experimental restricted SRG-qsGW only. Keep the full GW range for G and W.
  Index active = 0;
  bool warm_fold = false;
  const bool all_pairs = std::getenv("VOTCA_XTP_QSGW_DOWNFOLD_ALL") != nullptr;
  if (const char* window = std::getenv("VOTCA_XTP_QSGW_DOWNFOLD_EV")) {
    char* end = nullptr;
    const double width = std::strtod(window, &end);
    if (!(width > 0.) || !std::isfinite(width) || *end || diagnostics ||
        response.Enabled() || window_trimmed || opt_.qpmax != opt_.rpamax ||
        opt_.qsgw_regularization != "srg" || opt_.qsgw_mapping != "ksf1" ||
        opt_.sigma_integration != "prpa" ||
        opt_.qsgw_convergence != "energies" || !opt_.qsgw_hartree_update ||
        nocc_w < 1 || nvirt_w < 1 || reaction_field_.size() ||
        keep_screening_data_)
      throw std::runtime_error(
          "Downfolding requires positive eV, full-range isolated RKS PRPA SRG "
          "KSF1, Hartree update and energy convergence without diagnostics");
    const auto ks = dft_energies_.segment(opt_.qpmin, nlab);
    active = nocc_w + 1;
    while (active < nlab &&
           ks(active) <= ks(nocc_w) + width / tools::conv::hrt2ev)
      ++active;
    const double edge = ks(active - 1);
    while (active < nlab && ks(active) - edge < 5.e-4) ++active;
    if (active == nlab)
      throw std::runtime_error("No external levels for QSGW downfolding");
    if (const char* path = std::getenv("VOTCA_XTP_QSGW_DOWNFOLD_START")) {
      std::ifstream input(path, std::ios::binary);
      Eigen::MatrixXd h(nlab, nlab);
      if (!input.read(reinterpret_cast<char*>(h.data()),
                      sizeof(double) * nflat) ||
          input.peek() != EOF || !h.allFinite() ||
          !h.isApprox(h.transpose(), 1.e-10))
        throw std::runtime_error("Invalid initial KS-basis QSGW Hamiltonian");
      Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> init(h);
      if (init.info() != Eigen::Success)
        throw std::runtime_error("Initial QSGW eigensolve failed");
      qsgw_rotation_ = init.eigenvectors();
      e_qp = init.eigenvalues();
      rpa_.UpdateRPAInputEnergies(dft_energies_, e_qp, opt_.qpmin);
      warm_fold = true;
    }
    XTP_LOG(Log::error, log_)
        << " Experimental frozen-block QSGW: active " << active << " of "
        << nlab << ", all pairs " << all_pairs << ", supplied start "
        << warm_fold << ". Residual refers to approximate map." << std::flush;
  }
  QSGWDownfold fold(active, all_pairs);
  SlopeTrace slopes;
  double previous = std::numeric_limits<double>::infinity();
  int cooldown = 0;

  Eigen::VectorXd S_in;  // the tilde_Sigma the current (e_qp, U) came from
  bool converged = false;
  qsgw_iterations_ = 0;
  for (Index iter = 0; iter < opt_.qsgw_max_iterations; iter++) {
    qsgw_iterations_ = iter + 1;
    const double current_s = flow.Value();

    // A probe follows the identical physical map, without emitting a
    // fictitious iteration or changing the mixing history.
    auto map_at = [&](const Eigen::VectorXd& energies,
                      const Eigen::MatrixXd& frame, bool report) -> Eigen::VectorXd {
      if (!report)
        rpa_.UpdateRPAInputEnergies(dft_energies_, energies, opt_.qpmin);
      // ── Step 1: integrals in the current QP orbitals ────────────────────────
      for (Index m = 0; m < mtotal; m++) {
        Mmn_[m] = Mmn_orig[m];
      }
      Mmn_.RestoreAuxFrame(aux_frame_orig);
      if (iter > 0 || warm_fold) {
        Mmn_.RotateOrbitals(frame, opt_.qpmin, qsgw_qpmax);
      }

      // Environment reaction field in the current QP basis: it depends on
      // the wavefunctions, not on the energies, so it is recomputed with the
      // rotation, like the exchange.
      Eigen::MatrixXd sigma_reac;
      if (reaction_field_.size() > 0) {
        sigma_reac = sigma_->CalcReactionFieldMatrix(reaction_field_);
      }

      // Recompute screening W and Sigma in current QP basis.
      sigma_->PrepareScreening();

      // Exchange: symmetric, frequency-independent. The frozen-core part is
      // fixed in the DFT MO basis; in the QP orbitals phi U it is U^T X U.
      Sigma_x_ = sigma_->CalcExchangeMatrix();
      if (core_exchange_.size() > 0) {
        const Eigen::MatrixXd Xw =
            core_exchange_.topLeftCorner(qsgw_qptotal, qsgw_qptotal);
        Sigma_x_ += frame.transpose() * Xw * frame;
      }

      // ── Step 2: S_out, the symmetrised static self-energy in the QP basis
      // (energies(i) is the energy of QP orbital i), then in the DFT-MO basis
      Eigen::MatrixXd tilde_Sigma = Sigma_x_;
      if (fold.Enabled()) {
        tilde_Sigma += fold.Correlation(*sigma_, energies, frame, current_s);
      } else {
        tilde_Sigma +=
            QSGWStaticCorrelation(*sigma_, energies, nocc_w, opt_.qsgw_mapping,
                                  opt_.qsgw_regularization, current_s);
      }
      if (report && slopes) {
        auto stage_opt = opt_;
        stage_opt.qsgw_srg_s = current_s;
        slopes.Write(*sigma_, energies, stage_opt, iter, "R", opt_.homo);
      }
      // Raw RKS pole analysis at the first non-seed input only. Write the
      // external spectrum and frame as well, so degenerate subspaces can be
      // compared without relying on signs or order of eigenvectors.
      if (report && mode == "poles" && iter == 1) {
        if (!sigma_->HasPoleForm()) {
          throw std::runtime_error("QSGW pole diagnostics require a pole form");
        }
        const auto first = sigma_->PoleForm(0);
        const auto& poles = first.poles;
        std::ofstream out;
        out.exceptions(std::ios::failbit | std::ios::badbit);
        out.open("poles.bin", std::ios::binary);
        auto write = [&](const double* ptr, Index count) {
          out.write(reinterpret_cast<const char*>(ptr), count * sizeof(double));
        };
        const double header[] = {double(nlab), double(poles.nlevels()),
                                 double(poles.nmodes()), double(poles.n_occ),
                                 first.prefactor, poles.eta};
        write(header, 6);
        write(energies.data(), nlab);
        write(frame.data(), nflat);
        const Eigen::MatrixXd corr = tilde_Sigma - Sigma_x_;
        write(corr.data(), nflat);
        write(poles.energies.data(), poles.nlevels());
        write(poles.omegas.data(), poles.nmodes());
        Eigen::VectorXd factors = Eigen::VectorXd::Ones(poles.nmodes());
        write(first.mode_factors ? first.mode_factors : factors.data(),
              poles.nmodes());
        for (Index level = 0; level < nlab; ++level) {
          write(sigma_->PoleForm(level).residues, poles.npoles());
        }
        out.close();
      }
      if (sigma_reac.size() > 0) {
        tilde_Sigma += sigma_reac;  // static, symmetric: no symmetrization
      }
      tilde_Sigma = frame * tilde_Sigma * frame.transpose();
      double dj_max = 0.0;       // max |J[rho_QP] - J[rho_DFT]|, bare v
      double dj_reac_max = 0.0;  // max of its v_reac part (screened only)
      if (opt_.qsgw_hartree_update) {
        // J of the current QP orbitals, in the DFT-MO basis, minus J[rho_DFT]
        const Eigen::MatrixXd dJ_bare = frame *
                                            sigma_->CalcHartreeMatrix() *
                                            frame.transpose() -
                                        J0_bare;
        dj_max = dJ_bare.cwiseAbs().maxCoeff();
        if (hartree_screened) {
          const Eigen::MatrixXd dJ =
              frame * sigma_->CalcHartreeMatrix(reaction_field_) *
                  frame.transpose() -
              J0;
          dj_reac_max = (dJ - dJ_bare).cwiseAbs().maxCoeff();
          tilde_Sigma += dJ;
        } else {
          tilde_Sigma += dJ_bare;
        }
      }
      if (report && (opt_.qsgw_hartree_update || sigma_reac.size() > 0)) {
        // Occupied-virtual mixing of the current QP orbitals: the largest
        // principal angle between the QP and the DFT occupied spaces, the
        // only rotation the density (and so the Hartree update) sees.
        double angle = 0.0;
        if (nocc_w > 0 && nvirt_w > 0) {
          const Eigen::MatrixXd Uvo =
              frame.bottomLeftCorner(nvirt_w, nocc_w);
          const double s =
              Eigen::JacobiSVD<Eigen::MatrixXd>(Uvo).singularValues().maxCoeff();
          angle = std::asin(std::min(1.0, s)) * 180.0 / tools::conv::Pi;
        }
        std::string reac_text;
        if (sigma_reac.size() > 0) {
          if (iter == 0) {
            sigma_reac_diag0 = sigma_reac.diagonal();
          }
          const Eigen::VectorXd dsr = sigma_reac.diagonal() - sigma_reac_diag0;
          reac_text = (boost::format("  dSigma_reac HOMO %1$+.4f LUMO %2$+.4f "
                                     "max|.| %3$.4f") %
                       (nocc_w > 0 ? dsr(homo_w) * tools::conv::hrt2ev : 0.0) %
                       (nvirt_w > 0 ? dsr(nocc_w) * tools::conv::hrt2ev : 0.0) %
                       (dsr.cwiseAbs().maxCoeff() * tools::conv::hrt2ev))
                          .str();
        }
        XTP_LOG(Log::error, log_)
            << TimeStamp() << "  QSGW iter " << iter
            << (boost::format("  max|dJ| %1$.4f max|dJ_reac| %2$.4f") %
                (dj_max * tools::conv::hrt2ev) %
                (dj_reac_max * tools::conv::hrt2ev))
                   .str()
            << reac_text
            << (boost::format(" eV  occ-virt rotation %1$.3f deg") % angle).str()
            << std::flush;
      }
      if (fold.Enabled()) {
        tilde_Sigma = fold.Reconstruct(H0 + tilde_Sigma) - H0;
        XTP_LOG(Log::error, log_) << " " << fold.RotationReport() << std::flush;
        XTP_LOG(Log::error, log_)
            << " Downfold SRG pairs " << fold.Pairs() << " of "
            << nlab * (nlab + 1) / 2 << std::flush;
      }
      return Eigen::Map<const Eigen::VectorXd>(tilde_Sigma.data(), nflat);
    };
    const Eigen::VectorXd S_out = map_at(e_qp, qsgw_rotation_, true);

    // ── Step 3: residual and next input ──────────────────────────────────────
    Eigen::VectorXd S_next = proj(S_out);
    double residual = std::numeric_limits<double>::infinity();
    if (iter == 0 && start.is_open()) {
      if (!start.read(reinterpret_cast<char*>(S_next.data()),
                      sizeof(double) * nflat) ||
          start.peek() != EOF)
        throw std::runtime_error("start size");
    }
    if (iter > 0) {
      residual = (S_out - S_in).cwiseAbs().maxCoeff();
      // On a residual spike discard history and damp four updates.
      if (guarded && residual > 2. * previous &&
          residual > opt_.qsgw_sc_limit) {
        qsgw_mixer = Anderson();
        qsgw_mixer.Configure(opt_.gw_mixing_order, opt_.gw_mixing_alpha);
        cooldown = 4;
        recovery << iter << " " << previous << " " << residual << std::endl;
      }
      previous = residual;
      if (cooldown > 0) {
        S_next = S_in + 0.2 * (S_next - S_in);
        --cooldown;
      } else if (linear)
        S_next = S_in + opt_.gw_mixing_alpha * (S_next - S_in);
      else {
        qsgw_mixer.UpdateInput(S_in);
        qsgw_mixer.UpdateOutput(S_next);
        S_next = qsgw_mixer.MixHistory();
      }
      if (response.History()) response.Remember(S_in, S_out - S_in);
      if ((!response.History() || iter + 1 < opt_.qsgw_max_iterations) &&
          !flow.AtLimit(iter) &&
          response.Due(flow.Local(iter), residual,
                       flow.Final() ? opt_.qsgw_sc_limit : 5.e-4)) {
        auto evaluate = [&](const Eigen::VectorXd& x) {
          auto trial = diagonalise(x, iter);
          return map_at(trial.eigenvalues(), trial.eigenvectors(), false);
        };
        auto stage_opt = opt_;
        stage_opt.qsgw_srg_s = current_s;
        auto values = SlopeTrace::Compute(*sigma_, e_qp, stage_opt);
        Eigen::VectorXd d(nlab);
        for (Index l = 0; l < nlab; ++l) d[l] = values[l].total;
        if (response.Update(iter, opt_.qpmin, nocc_w, e_qp, qsgw_rotation_,
                            d, S_in, S_out - S_in, S_next, evaluate)) {
          qsgw_mixer = Anderson();
          qsgw_mixer.Configure(opt_.gw_mixing_order, opt_.gw_mixing_alpha);
        }
        // History trials are only run above tolerance on nonfinal steps.
        // The next input resets the RPA energies and rebuilds all integrals.
        if (!response.History()) map_at(e_qp, qsgw_rotation_, false);
      }
    }

    // ── Step 4: QP energies and orbitals of the next input ───────────────────
    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es =
        diagonalise(S_next, iter);
    const double diff_max = (es.eigenvalues() - e_qp).cwiseAbs().maxCoeff();
    const double delta_g =
        QSGWGreensFunctionChange(es.eigenvalues(), e_qp, nocc_w, opt_.eta);
    XTP_LOG(Log::error, log_)
        << TimeStamp() << "  QSGW iter " << iter
        << "  max|dE_QP| = " << diff_max * votca::tools::conv::hrt2ev
        << " eV  max|Sigma_out - Sigma_in| = "
        << residual * votca::tools::conv::hrt2ev << " eV  dG(0) = " << delta_g
        << (boost::format("  HOMO %1$.6f LUMO %2$.6f eV") %
            (nocc_w > 0 ? es.eigenvalues()(homo_w) * tools::conv::hrt2ev
                        : 0.0) %
            (nvirt_w > 0 ? es.eigenvalues()(nocc_w) * tools::conv::hrt2ev
                         : 0.0))
               .str()
        << std::flush;

    const bool done = flow.Final() && (
        (opt_.qsgw_convergence == "greens_function")
            ? (iter > 0 && delta_g < opt_.qsgw_g_limit)
            : (residual < opt_.qsgw_sc_limit && diff_max < opt_.qsgw_sc_limit));
    if (diagnostics) {
      // Evaluate the raw output separately from the mixed step. Iteration zero
      // is a seed and has no fixed-point residual. Energies are written in eV.
      const auto raw = diagonalise(S_out, iter).eigenvalues();
      const double evlab = tools::conv::hrt2ev;
      const auto& mix = es.eigenvalues();
      const auto hl = homo_w + 1;
      trace << iter << " " << nlab << " " << homo_w << " " << diff_max * evlab
            << " " << residual * evlab << " " << delta_g << " "
            << e_qp(homo_w) * evlab << " " << e_qp(hl) * evlab << " "
            << mix(homo_w) * evlab << " " << mix(hl) * evlab << " "
            << raw(homo_w) * evlab << " " << raw(hl) * evlab << " "
            << (raw - e_qp).cwiseAbs().maxCoeff() * evlab << " "
            << (iter ? (S_out - S_in).norm() * evlab / std::sqrt(double(nlab))
                     : -1.)
            << " " << done << std::endl;
      if (hist.is_open()) {
        if (!iter)
          hist.write(reinterpret_cast<const char*>(H0.data()),
                     sizeof(double) * nflat);
        hist.write(reinterpret_cast<const char*>(S_out.data()),
                   sizeof(double) * nflat);
        hist.write(reinterpret_cast<const char*>(S_next.data()),
                   sizeof(double) * nflat);
        if (!hist) throw std::runtime_error("map write failed");
      }
    }
    if (response.Continuation()) {
      const auto stage = flow.Stage();
      const bool limit = flow.AtLimit(iter);
      const bool final = flow.Final();
      const bool advance = flow.Advance(iter, residual, diff_max, S_in, S_next);
      stages << iter << '\t' << stage << '\t' << current_s << '\t'
             << residual << '\t' << diff_max << '\t' << advance << '\t'
             << limit << '\t' << (final && done && !fixed) << std::endl;
      if (advance) {
        // Never fit a secant between two different SRG maps.
        response.ResetStage();
        qsgw_mixer = Anderson();
        qsgw_mixer.Configure(opt_.gw_mixing_order, opt_.gw_mixing_alpha);
        S_in = S_next;
        const auto warm = diagonalise(S_in, iter);
        e_qp = warm.eigenvalues();
        qsgw_rotation_ = warm.eigenvectors();
        rpa_.UpdateRPAInputEnergies(dft_energies_, e_qp, opt_.qpmin);
        continue;
      }
    }
    if (done && !fixed) {
      XTP_LOG(Log::error, log_) << TimeStamp() << "  QSGW converged in "
                                << iter + 1 << " iterations." << std::flush;
      converged = true;
      // the result: the eigensystem of H0 + S_out, the output of the last
      // evaluation (it differs from the input by less than the residual)
      const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es_out =
          diagonalise(S_out, iter);
      e_qp = es_out.eigenvalues();
      qsgw_rotation_ = es_out.eigenvectors();
      rpa_.UpdateRPAInputEnergies(dft_energies_, e_qp, opt_.qpmin);
      break;
    }

    S_in = S_next;
    e_qp = es.eigenvalues();
    qsgw_rotation_ = es.eigenvectors();
    rpa_.UpdateRPAInputEnergies(dft_energies_, e_qp, opt_.qpmin);
  }
  qsgw_converged_ = converged;
  if (!converged) {
    XTP_LOG(Log::error, log_)
        << TimeStamp() << "  WARNING: QSGW did not converge in "
        << opt_.qsgw_max_iterations << " iterations. Inspect results carefully."
        << std::flush;
  }

  // The QSGW energies are the eigenvalues of H_QSGW, the QP orbitals its
  // eigenvectors; getGWAResults() returns the former. Sigma_x_ holds the
  // last iteration's exchange in the QP basis of that iteration.
  qsgw_final_energies_ = e_qp;
  // the energies in G and W of the converged loop (outside a trimmed window
  // the RPA levels carry the out-of-window shift, not the seed energies
  // merged below)
  const Eigen::VectorXd rpa_energies_loop = rpa_.getRPAInputEnergies();

  // If the virtual window was trimmed, merge converged QSGW energies for
  // [qpmin, qsgw_qpmax] with perturbative seed energies for (qsgw_qpmax,
  // qpmax]. Pad rotation matrix with identity for excluded virtuals so that
  // getQSGWRotation() returns a qptotal_ x qptotal_ matrix for BSE hookup.
  if (window_trimmed) {
    const Index n_excluded = qptotal_ - qsgw_qptotal;
    XTP_LOG(Log::error, log_)
        << TimeStamp() << "  QSGW: merging converged energies [" << opt_.qpmin
        << "," << qsgw_qpmax << "] with perturbative seed energies for "
        << n_excluded << " excluded virtual(s) [" << qsgw_qpmax + 1 << ","
        << opt_.qpmax << "]" << std::flush;

    // Pad rotation with identity for excluded virtual levels
    Eigen::MatrixXd U_full = Eigen::MatrixXd::Identity(qptotal_, qptotal_);
    U_full.topLeftCorner(qsgw_qptotal, qsgw_qptotal) = qsgw_rotation_;
    qsgw_rotation_ = U_full;

    // Build merged energy vector: QSGW for trimmed window, seed for rest.
    // Store in qsgw_final_energies_ so getGWAResults() returns the correct
    // full-window result without needing to recompute from sigma matrices.
    Eigen::VectorXd e_merged = e_qp_full;
    e_merged.head(qsgw_qptotal) = e_qp;
    qsgw_final_energies_ = e_merged;

    // Update RPA with merged energies so RPAInputEnergies() is consistent.
    rpa_.UpdateRPAInputEnergies(dft_energies_, e_merged, opt_.qpmin);

    // Restore Sigma_x_ and Sigma_c_ to full qptotal_ x qptotal_ size so that
    // any downstream code doesn't encounter a size mismatch with
    // vxc_.diagonal() (which has qptotal_ elements). getGWAResults() bypasses
    // these matrices via qsgw_final_energies_, so zeroing them is safe.
    Sigma_x_ = Eigen::MatrixXd::Zero(qptotal_, qptotal_);
    Sigma_c_ = Eigen::MatrixXd::Zero(qptotal_, qptotal_);

    // Restore the full-size sigma configuration (all model options).
    sigma_->configure(SigmaOptions(opt_.qpmax));
  }

  XTP_LOG(Log::error, log_)
      << TimeStamp() << " QSGW loop complete." << std::flush;

  if (keep_screening_data_) {
    PrepareQSGWDump(Mmn_orig, aux_frame_orig, qsgw_qptotal, rpa_energies_loop);
  }
}

void GW::PrepareQSGWDump(const std::vector<Eigen::MatrixXd>& Mmn_orig,
                         const Eigen::MatrixXd& aux_frame_orig,
                         Index qsgw_qptotal,
                         const Eigen::VectorXd& rpa_energies_loop) {
  // One more evaluation of the converged QSGW state over the full QP window
  // (sigma_ is configured for it again): the integrals in the final QSGW
  // orbitals (padded with the DFT MOs of trimmed levels), G and W with the
  // RPA energies the loop ended with. Then the dynamic QP equation once on
  // top of it. Everything DumpSigma writes for QSGW is fixed here.
  const Eigen::VectorXd rpa_energies_final = rpa_.getRPAInputEnergies();
  rpa_.setRPAInputEnergies(rpa_energies_loop);
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " QSGW sigma dump: dynamic QP equation in the QSGW "
      << "orbitals" << std::flush;
  const Index mtotal = Mmn_.msize();
  for (Index m = 0; m < mtotal; m++) {
    Mmn_[m] = Mmn_orig[m];
  }
  Mmn_.RestoreAuxFrame(aux_frame_orig);

  const Eigen::VectorXd e_ref = getGWAResults();  // QSGW, seed if trimmed
  const Eigen::MatrixXd& U = qsgw_rotation_;      // qptotal_ x qptotal_

  // H0 = diag(e_DFT) - V_xc - a K[DFT] and J[rho_DFT] over the full
  // window, as in CalculateQSGW (there over the QSGW window only)
  Eigen::MatrixXd H0 = -vxc_;
  H0.diagonal() += dft_energies_.segment(opt_.qpmin, qptotal_);
  if (opt_.ScaHFX > 0.0) {
    Eigen::MatrixXd K0 = sigma_->CalcExchangeMatrix();
    if (core_exchange_.size() > 0) {
      K0 += core_exchange_;
    }
    H0 -= opt_.ScaHFX * K0;
  }
  const bool hartree_screened = opt_.qsgw_hartree_update &&
                                opt_.qsgw_hartree_screened &&
                                reaction_field_.size() > 0;
  Eigen::MatrixXd J0;
  if (opt_.qsgw_hartree_update) {
    J0 = hartree_screened ? sigma_->CalcHartreeMatrix(reaction_field_)
                          : sigma_->CalcHartreeMatrix();
  }

  Mmn_.RotateOrbitals(U, opt_.qpmin, opt_.qpmax);
  Eigen::MatrixXd sigma_reac = Eigen::MatrixXd::Zero(qptotal_, qptotal_);
  if (reaction_field_.size() > 0) {
    sigma_reac = sigma_->CalcReactionFieldMatrix(reaction_field_);
  }
  sigma_->PrepareScreening();

  Eigen::MatrixXd sigma_x = sigma_->CalcExchangeMatrix();
  if (core_exchange_.size() > 0) {
    sigma_x += U.transpose() * core_exchange_ * U;
  }
  Eigen::MatrixXd sigma_static = QSGWStaticCorrelation(
      *sigma_, e_ref, opt_.homo - opt_.qpmin + 1, opt_.qsgw_mapping,
      opt_.qsgw_regularization, opt_.qsgw_srg_s);

  // The static part of the QP equation, e_ref - tilde_Sigma_c,nn. At
  // self-consistency it equals the diagonal of U^T (H0 + dJ) U + Sigma_x +
  // Sigma_reac, apart from the residual of the loop: the check below. For
  // trimmed levels (DFT MOs, seed energies) only the latter is meaningful
  // and used.
  Eigen::MatrixXd Hs = U.transpose() * H0 * U + sigma_x + sigma_reac;
  if (opt_.qsgw_hartree_update) {
    const Eigen::MatrixXd J = hartree_screened
                                  ? sigma_->CalcHartreeMatrix(reaction_field_)
                                  : sigma_->CalcHartreeMatrix();
    Hs += J - U.transpose() * J0 * U;
  }
  const Index nsc = qsgw_qptotal;
  QSGWDumpState& d = qsgw_dump_;
  d.e_ref = e_ref;
  d.intercept_check = Hs.diagonal();
  d.e_static = d.intercept_check;
  d.e_static.head(nsc) = e_ref.head(nsc) - sigma_static.diagonal().head(nsc);
  d.sigma_c_static = sigma_static;
  d.sigma_x = sigma_x;
  d.sigma_reac = sigma_reac.diagonal();
  d.self_consistent = Eigen::Matrix<Index, Eigen::Dynamic, 1>::Zero(qptotal_);
  d.self_consistent.head(nsc).setOnes();
  const double dev =
      (d.intercept_check - d.e_static).head(nsc).cwiseAbs().maxCoeff();
  // off-diagonal elements of the QSGW Hamiltonian in its own orbitals
  Eigen::MatrixXd Hqp =
      Hs.topLeftCorner(nsc, nsc) + sigma_static.topLeftCorner(nsc, nsc);
  Hqp.diagonal().setZero();
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " QSGW sigma dump: max|e_QSGW - (H_QSGW)_nn| = "
      << dev * tools::conv::hrt2ev << " eV, max|(H_QSGW)_mn| (m != n) = "
      << Hqp.cwiseAbs().maxCoeff() * tools::conv::hrt2ev
      << " eV in the QSGW orbitals" << std::flush;

  // the dynamic QP equation, full root search from the QSGW energies
  const bool tracking = tracking_active_;
  tracking_active_ = false;
  qp_solution_ = SolveQP(e_ref, d.e_static);
  tracking_active_ = tracking;
  rpa_energies_solved_ = rpa_energies_loop;
  d.sigma_c_qp = sigma_->CalcCorrelationDiag(qp_solution_);
  rpa_.setRPAInputEnergies(rpa_energies_final);
  PrintCompetingRoots(Log::info);
  const Index h = opt_.homo - opt_.qpmin;
  if (h >= 0 && h + 1 < qptotal_) {
    XTP_LOG(Log::error, log_)
        << TimeStamp() << " QSGW sigma dump: dynamic QP on QSGW, HOMO "
        << (qp_solution_(h) - e_ref(h)) * tools::conv::hrt2ev << " eV, LUMO "
        << (qp_solution_(h + 1) - e_ref(h + 1)) * tools::conv::hrt2ev
        << " eV from QSGW" << std::flush;
  }
}

namespace {
// Restores the RPA input energies on scope exit
class RPAEnergyGuard {
 public:
  RPAEnergyGuard(RPA& rpa, const Eigen::VectorXd& energies)
      : rpa_(rpa), saved_(rpa.getRPAInputEnergies()) {
    if (energies.size() == saved_.size()) {
      rpa_.setRPAInputEnergies(energies);
    }
  }
  ~RPAEnergyGuard() { rpa_.setRPAInputEnergies(saved_); }
  RPAEnergyGuard(const RPAEnergyGuard&) = delete;
  RPAEnergyGuard& operator=(const RPAEnergyGuard&) = delete;

 private:
  RPA& rpa_;
  Eigen::VectorXd saved_;
};
}  // namespace

Eigen::MatrixXd GW::SigmaCurves(const std::vector<Index>& levels, Index steps,
                                double spacing) const {
  // grid of level n: e_dft(n) + (k - (steps-1)/2) spacing, the same for all
  // GW flavours computed from one DFT calculation
  return SigmaCurves(levels, steps, spacing,
                     dft_energies_.segment(opt_.qpmin, qptotal_));
}

Eigen::MatrixXd GW::SigmaCurves(const std::vector<Index>& levels, Index steps,
                                double spacing,
                                const Eigen::VectorXd& centers) const {
  const Index nlev = Index(levels.size());
  Eigen::MatrixXd curves = Eigen::MatrixXd::Zero(nlev, steps);
  // One batched evaluation per level and chunk of frequencies: the
  // integrals (PPM) or residues (exact) of a level are read once per
  // chunk instead of once per point, and poles far from the chunk are
  // summed at a few Chebyshev nodes (exact_pole_sums::Values). Chunks keep
  // all threads busy for few levels and narrow the frequency range, which
  // moves more poles into the interpolated far field.
  const Index chunk = std::min<Index>(std::max<Index>(steps, 1), 96);
  const Index nchunks = (steps + chunk - 1) / chunk;
#pragma omp parallel for schedule(dynamic)
  for (Index task = 0; task < nlev * nchunks; task++) {
    const Index i = task / nchunks;
    const Index first = (task % nchunks) * chunk;
    const Index n = std::min(chunk, steps - first);
    const Index gw_level = levels[std::size_t(i)];
    const double center = centers(gw_level);
    Eigen::VectorXd omega(n);
    for (Index k = 0; k < n; ++k) {
      omega(k) =
          center + (double(first + k) - (double(steps - 1) / 2.0)) * spacing;
    }
    curves.block(i, first, 1, n) =
        sigma_->CalcCorrelationDiagElements(gw_level, omega).transpose();
  }
  return curves;
}

void GW::PlotSigma(std::string filename, Index steps, double spacing,
                   std::string states) {

  // The energies in G of the last QP solve (as for Sigma_c_ and the PQP
  // energies; in evGW the RPA energies were updated after it).
  RPAEnergyGuard guard(rpa_, rpa_energies_solved_);

  // states are absolute MO indices; the GW arrays start at qpmin
  std::vector<Index> state_inds;
  IndexParser rp;
  std::vector<Index> parsed_states = rp.CreateIndexVector(states);
  for (Index gw_level : parsed_states) {
    if (gw_level >= opt_.qpmin && gw_level <= opt_.qpmax) {
      state_inds.push_back(gw_level);
    }
  }
  std::vector<Index> levels;
  for (Index s : state_inds) {
    levels.push_back(s - opt_.qpmin);
  }
  const Index num_states = Index(state_inds.size());
  const Eigen::VectorXd intercept =
      dft_energies_.segment(opt_.qpmin, qptotal_) + Sigma_x_.diagonal() +
      Sigma_reac_.diagonal() - vxc_.diagonal();

  auto t0 = std::chrono::steady_clock::now();
  const Eigen::MatrixXd curves = SigmaCurves(levels, steps, spacing);
  const double seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
          .count();
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " PQP(omega) written to '" << filename
      << "' for states " << rp.CreateIndexString(state_inds) << " ("
      << num_states * steps << " points, " << seconds << " s)" << std::flush;

  Eigen::MatrixXd mat = Eigen::MatrixXd::Zero(steps, 2 * num_states);
  for (Index i = 0; i < num_states; i++) {
    const Index n = levels[std::size_t(i)];
    const double center = dft_energies_(opt_.qpmin + n);
    for (Index k = 0; k < steps; ++k) {
      mat(k, 2 * i) =
          center + (double(k) - (double(steps - 1) / 2.0)) * spacing;
    }
    mat.col(2 * i + 1) = curves.row(i).transpose().array() + intercept(n);
  }

  std::ofstream out;
  out.open(filename);
  for (Index i = 0; i < num_states; i++) {
    const Index gw_level = state_inds[std::size_t(i)];
    out << boost::format("#%1$somega_%2$d\tE_QP(omega)_%2$d") %
               (i == 0 ? "" : "\t") % gw_level;
  }
  out << std::endl;
  boost::format numFormat("%+1.6f");
  Eigen::IOFormat matFormat(Eigen::StreamPrecision, 0, "\t", "\n");
  out << numFormat % mat.format(matFormat) << std::endl;
  out.close();
}

void GW::DumpSigma(const sigma_dump_options& dopt, const std::string& gw_mode,
                   const std::string& version) {
  if (!sigma_->HasPoleForm()) {
    throw std::runtime_error(
        "gw.sigma_dump needs sigma_integrator ppm, exact or prpa");
  }
  if (qp_solution_.size() != qptotal_) {
    throw std::runtime_error(
        "GW::DumpSigma called before CalculateGWPerturbation");
  }
  // QSGW: the levels are the QSGW orbitals, the reference energies the
  // QSGW ones (PrepareQSGWDump); otherwise DFT orbitals and energies
  const bool qsgw = qsgw_dump_.e_ref.size() == qptotal_;
  if (qsgw_rotation_.size() > 0 && !qsgw) {
    throw std::runtime_error(
        "GW::DumpSigma after QSGW needs setKeepScreeningData(true) before "
        "CalculateQSGW");
  }
  const Eigen::VectorXd e_dft = dft_energies_.segment(opt_.qpmin, qptotal_);
  const Eigen::VectorXd e_ref = qsgw ? qsgw_dump_.e_ref : e_dft;
  auto t0 = std::chrono::steady_clock::now();
  XTP_LOG(Log::error, log_) << TimeStamp() << " Dumping self-energy data to '"
                            << dopt.filename << "'" << std::flush;

  // the energies in G of the last QP solve, as for Sigma_c_
  RPAEnergyGuard guard(rpa_, rpa_energies_solved_);

  const Index homo = opt_.homo;
  // fixed reference of the imaginary axis: the DFT midgap, the same for all
  // GW flavours from one DFT calculation
  const double mu = 0.5 * (dft_energies_(homo) + dft_energies_(homo + 1));

  // levels with spectra and imaginary-axis data: qpmin .. qpmin + nspec - 1,
  // up to levels_emax above the reference LUMO
  Index nspec = qptotal_;
  const Index lumo_w = homo + 1 - opt_.qpmin;
  if (dopt.levels_emax_ev > 0.0) {
    const double e_lumo = (lumo_w >= 0 && lumo_w < qptotal_)
                              ? e_ref(lumo_w)
                              : dft_energies_(homo + 1);
    const double limit = e_lumo + dopt.levels_emax_ev * tools::conv::ev2hrt;
    nspec = 0;
    while (nspec < qptotal_ && e_ref(nspec) <= limit) {
      ++nspec;
    }
  }

  const SigmaDumpGrid grid = MakeSigmaDumpGrid(
      mu, opt_.eta, dopt.imag_points, dopt.imag_scale, dopt.spectral_min,
      dopt.spectral_max, dopt.spectral_binwidth);
  const Eigen::VectorXd& nu = grid.nu;
  const Eigen::VectorXd& nu_weights = grid.nu_weights;
  const Eigen::VectorXd& bin_edges = grid.bin_edges;
  const SigmaDumpLevels lv =
      ComputeSigmaDumpLevels(*sigma_, qp_solution_, e_ref, nspec, grid);
  const Eigen::VectorXd& sigma_check = lv.sigma_check;
  const Eigen::VectorXd& dsigma = lv.dsigma;
  const Eigen::VectorXd& d2sigma = lv.d2sigma;
  const Eigen::VectorXd& sigma_ref = lv.sigma_dft;  // at e_ref
  const Eigen::MatrixXf& spectral = lv.spectral;
  const Eigen::VectorXd& weight_below = lv.weight_below;
  const Eigen::VectorXd& weight_above = lv.weight_above;
  const Eigen::VectorXd& weight_total = lv.weight_total;
  const Eigen::VectorXd& first_moment = lv.first_moment;
  const Eigen::MatrixXd& imag_re = lv.imag_re;
  const Eigen::MatrixXd& imag_im = lv.imag_im;

  const Eigen::VectorXd sigma_c =
      qsgw ? qsgw_dump_.sigma_c_qp : Eigen::VectorXd(Sigma_c_.diagonal());
  const double max_dev = (sigma_check - sigma_c).cwiseAbs().maxCoeff();
  XTP_LOG(Log::error, log_)
      << TimeStamp()
      << " Sigma dump: max |Sigma_c(pole sum) - Sigma_c| at the QP solution = "
      << max_dev << " Ha" << std::flush;
  const Eigen::VectorXd Z = (1.0 - dsigma.array()).inverse().matrix();

  const Sigma_base::ScreeningData scr = sigma_->ScreeningDump(nu);

  // Sigma_c(omega) of every QP level on a grid around its reference energy
  Eigen::MatrixXf curves;
  if (dopt.plot_steps > 0) {
    std::vector<Index> all(static_cast<std::size_t>(qptotal_));
    for (Index n = 0; n < qptotal_; ++n) {
      all[std::size_t(n)] = n;
    }
    curves = SigmaCurves(all, dopt.plot_steps, dopt.plot_spacing, e_ref)
                 .cast<float>();
  }

  Eigen::Matrix<Index, Eigen::Dynamic, 1> levels(qptotal_);
  Eigen::Matrix<Index, Eigen::Dynamic, 1> competing(qptotal_);
  Eigen::VectorXd omega_alt = Eigen::VectorXd::Zero(qptotal_);
  Eigen::VectorXd Z_alt = Eigen::VectorXd::Zero(qptotal_);
  for (Index n = 0; n < qptotal_; n++) {
    levels(n) = n + opt_.qpmin;
    competing(n) = 0;
    if (n < Index(competing_roots_.size())) {
      const auto& c = competing_roots_[std::size_t(n)];
      competing(n) = c.competing ? 1 : 0;
      omega_alt(n) = c.omega_alt;
      Z_alt(n) = c.Z_alt;
    }
  }

  CheckpointFile cpf(dopt.filename, CheckpointAccessLevel::CREATE);
  {
    CheckpointWriter w = cpf.getWriter("/sigma");
    w(std::string(
          "Sigma_c,nn(w) = sum_p a_p Re[1/(w - z_p +- i eta)]; Hartree; "
          "levels = absolute MO indices qpmin..qpmax, the DFT orbitals "
          "(reference dft) or the QSGW orbitals (reference qsgw); e_ref = "
          "e_dft or the QSGW energies; per-level spectra and imaginary axis "
          "(z = mu + i nu) and the matrices for the first n_spec levels "
          "(e_ref up to levels_emax above the reference LUMO); "
          "sigma_c_curves(n, k) = Sigma_c(e_ref(n) + (k - (curve_steps-1)/2) "
          "curve_spacing) for all levels; qp_solution solves E = e_static + "
          "Sigma_c(E), e_static = e_dft + sigma_x + sigma_reac - vxc (dft) or "
          "e_ref - sigma_c_static_diag (qsgw)"),
      "description");
    w(std::string("3"), "format_version");
    w(version, "xtp_version");
    w(opt_.sigma_integration, "sigma_integrator");
    w(gw_mode, "gw_mode");
    w(std::string(qsgw ? "qsgw" : "dft"), "reference");
    w(homo, "homo");
    w(opt_.qpmin, "qpmin");
    w(opt_.qpmax, "qpmax");
    w(opt_.rpamin, "rpamin");
    w(opt_.rpamax, "rpamax");
    w(opt_.eta, "eta");
    w(opt_.ScaHFX, "ScaHFX");
    w(mu, "mu");
    w(nspec, "n_spec");
    w(dopt.levels_emax_ev, "levels_emax_ev");
    w(dopt.imag_scale, "imag_scale");
    w(dopt.spectral_binwidth, "spectral_binwidth");
    w(qp_iterations_, "qp_iterations");
    w(screening_builds_, "screening_builds");
    w(max_dev, "sigma_c_check_max_dev");

    w(levels, "levels");
    w(Eigen::VectorXd(dft_energies_), "e_dft_all");
    w(e_dft, "e_dft");
    w(e_ref, "e_ref");
    w(sigma_ref, "sigma_c_at_e_ref");
    if (qsgw) {
      // in the QSGW orbitals; vxc and H_qp of the DFT orbitals do not apply
      const QSGWDumpState& d = qsgw_dump_;
      w(opt_.qsgw_regularization, "qsgw_regularization");
      w(opt_.qsgw_mapping, "qsgw_mapping");
      w(opt_.qsgw_srg_s, "qsgw_srg_s");
      w(qsgw_iterations_, "qsgw_iterations");
      w(Index(qsgw_converged_ ? 1 : 0), "qsgw_converged");
      w(d.self_consistent, "self_consistent");
      w(Eigen::MatrixXd(qsgw_rotation_), "qsgw_rotation");
      w(Eigen::VectorXd(d.sigma_x.diagonal()), "sigma_x_diag");
      w(d.sigma_reac, "sigma_reac");
      w(Eigen::MatrixXd(d.sigma_x.topLeftCorner(nspec, nspec)), "sigma_x");
      w(Eigen::VectorXd(d.sigma_c_static.diagonal()), "sigma_c_static_diag");
      w(Eigen::MatrixXd(d.sigma_c_static.topLeftCorner(nspec, nspec)),
        "sigma_c_static");
      w(d.e_static, "e_static");
      w(d.intercept_check, "e_static_from_h");
    } else {
      w(Eigen::VectorXd(vxc_.diagonal()), "vxc_diag");
      w(Eigen::VectorXd(Sigma_x_.diagonal()), "sigma_x_diag");
      w(Eigen::VectorXd(Sigma_reac_.diagonal()), "sigma_reac");
      w(Eigen::MatrixXd(vxc_.topLeftCorner(nspec, nspec)), "vxc");
      w(Eigen::MatrixXd(Sigma_x_.topLeftCorner(nspec, nspec)), "sigma_x");
      w(Eigen::MatrixXd(getHQP().topLeftCorner(nspec, nspec)), "Hqp");
      w(Eigen::VectorXd(e_dft + Sigma_x_.diagonal() + Sigma_reac_.diagonal() -
                        vxc_.diagonal()),
        "e_static");
      w(sigma_ref, "sigma_c_at_e_dft");  // format 2 name
    }
    w(getGWAResults(), "e_qp");
    w(qp_solution_, "qp_solution");
    w(sigma_c, "sigma_c");
    w(dsigma, "dsigma_c");
    w(d2sigma, "d2sigma_c");
    w(Z, "Z");
    w(competing, "competing_roots");
    w(omega_alt, "omega_alt");
    w(Z_alt, "Z_alt");
    w(rpa_energies_solved_, "g_energies");
    w(scr.energies, "w_energies");

    w(nu, "imag_nu");
    w(nu_weights, "imag_weights");
    w(imag_re, "sigma_c_imag_re");
    w(imag_im, "sigma_c_imag_im");
    w(bin_edges, "spectral_bin_edges");
    w(spectral, "spectral_weights");
    w(weight_below, "spectral_weight_below");
    w(weight_above, "spectral_weight_above");
    w(weight_total, "pole_weight_total");
    w(first_moment, "pole_first_moment");
    if (dopt.plot_steps > 0) {
      w(dopt.plot_steps, "curve_steps");
      w(dopt.plot_spacing, "curve_spacing");
      w(curves, "sigma_c_curves");
    }
  }
  {
    CheckpointWriter w = cpf.getWriter("/screening");
    w(std::string(
          "W_c = W - v in modes s (omegas) and in the plasmon-pole frame i "
          "(eigenvectors of eps^-1(0)): eps^-1_ii(i nu) - 1 = -sum_s a_is "
          "Omega_s/(nu^2 + Omega_s^2); frame_moments(i,k) = sum_s a_is "
          "Omega_s^(k-1); frame_weights = -(eps^-1(0) - 1)_ii"),
      "description");
    w(scr.omegas, "omegas");
    w(Eigen::VectorXf(scr.strength.cast<float>()), "strength");
    w(scr.frame_weights, "frame_weights");
    w(scr.frame_moments, "frame_moments");
    w(Eigen::MatrixXf(scr.frame_eps_inv_imag.cast<float>()),
      "frame_eps_inv_imag");
    w(nu, "imag_nu");
  }
  const double seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
          .count();
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Sigma dump: " << nspec << " of " << qptotal_
      << " levels with spectra, " << scr.omegas.size() << " screening modes, "
      << seconds << " s" << std::flush;
}

}  // namespace xtp
}  // namespace votca
