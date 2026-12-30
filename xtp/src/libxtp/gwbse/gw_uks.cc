/*
 *            Copyright 2009-2026 The VOTCA Development Team
 *                       (http://www.votca.org)
 *
 *      Licensed under the Apache License, Version 2.0 (the "License")
 */

#include <boost/format.hpp>
#include <votca/tools/constants.h>

#include <cstdlib>
#include <algorithm>
#include <array>
#include <chrono>
#include <fstream>
#include <iostream>
#include <limits>
#include <vector>

#include "votca/xtp/IndexParser.h"
#include "votca/xtp/anderson_mixing.h"
#include "votca/xtp/checkpoint.h"
#include "votca/xtp/citations.h"
#include "votca/xtp/environmentscreening.h"
#include "votca/xtp/gw_uks.h"
#include "qsgw_mapping.h"
#include "qsgw_downfold.h"
#include "qsgw_slopes.h"
#include "votca/xtp/memorybudget.h"
#include "votca/xtp/newton_rapson.h"
#include "votca/xtp/projected_rpa.h"
#include "votca/xtp/qsgw_convergence.h"
#include "votca/xtp/rpa_uks.h"
#include "votca/xtp/screening_update.h"
#include "votca/xtp/sigma_dump.h"
#include "votca/xtp/sigmafactory_uks.h"

#include "self_energy_evaluators/sigma_ppm_uks.h"

namespace votca {
namespace xtp {

GW_UKS::GW_UKS(Logger& log, TCMatrix_gwbse_spin& Mmn,
               const Eigen::MatrixXd& vxc_alpha,
               const Eigen::MatrixXd& vxc_beta,
               const Eigen::VectorXd& dft_energies_alpha,
               const Eigen::VectorXd& dft_energies_beta)
    : log_(log),
      Mmn_(Mmn),
      vxc_alpha_(vxc_alpha),
      vxc_beta_(vxc_beta),
      dft_energies_alpha_(dft_energies_alpha),
      dft_energies_beta_(dft_energies_beta),
      rpa_(log, Mmn) {}

void GW_UKS::configure(const options& opt) {
  opt_ = opt;

  // Normalize legacy and new grid-search settings once at configuration time.
  // This keeps the UKS path numerically aligned with the RKS path.
  qp_solver::NormalizeGridSearchOptions(opt_);
  qptotal_ = opt_.qpmax - opt_.qpmin + 1;
  rpa_.configure(opt_.homo_alpha, opt_.homo_beta, opt_.rpamin, opt_.rpamax);
  rpa_.setOutOfWindowShift(opt_.out_of_window_shift);
  rpa_.setTimings(&timings_);
  // the projected RPA lives in RPA_UKS: sigma_integrator prpa is the exact
  // pole form (Sigma_Exact_UKS) with the projected RPA poles
  if (opt_.sigma_integration == "prpa") {
    rpa_.setProjection(
        ProjectedRPAFrequencies(opt_.prpa_poles, opt_.prpa_nu, opt_.prpa_ratio),
        opt_.prpa_tol);
  } else {
    rpa_.setProjection(Eigen::VectorXd(), opt_.prpa_tol);
  }

  sigma_alpha_ = SigmaFactory_UKS().Create(opt_.sigma_integration, Mmn_, rpa_,
                                           TCMatrix::SpinChannel::Alpha);
  sigma_beta_ = SigmaFactory_UKS().Create(opt_.sigma_integration, Mmn_, rpa_,
                                          TCMatrix::SpinChannel::Beta);

  if (!sigma_alpha_ || !sigma_beta_) {
    throw std::runtime_error(
        "GW_UKS currently supports only implemented unrestricted sigma "
        "evaluators. At present this is 'ppm', 'cda', 'exact' and 'prpa'.");
  }

  ConfigureSigma(opt_.qpmax);

  Sigma_x_alpha_ = Eigen::MatrixXd::Zero(qptotal_, qptotal_);
  Sigma_x_beta_ = Eigen::MatrixXd::Zero(qptotal_, qptotal_);
  Sigma_c_alpha_ = Eigen::MatrixXd::Zero(qptotal_, qptotal_);
  Sigma_c_beta_ = Eigen::MatrixXd::Zero(qptotal_, qptotal_);
  Sigma_reac_alpha_ = Eigen::MatrixXd::Zero(qptotal_, qptotal_);
  Sigma_reac_beta_ = Eigen::MatrixXd::Zero(qptotal_, qptotal_);

  auto print_spin_ranges = [&](Spin spin, Index homo) {
    const Index lumo = homo + 1;

    const Index n_occ_rpa =
        (opt_.rpamin <= homo) ? (homo - opt_.rpamin + 1) : 0;
    const Index n_virt_rpa =
        (lumo <= opt_.rpamax) ? (opt_.rpamax - lumo + 1) : 0;

    const Index qp_occ_min = opt_.qpmin;
    const Index qp_occ_max = std::min(opt_.qpmax, homo);
    const Index n_occ_qp =
        (qp_occ_min <= qp_occ_max) ? (qp_occ_max - qp_occ_min + 1) : 0;

    const Index qp_virt_min = std::max(opt_.qpmin, lumo);
    const Index qp_virt_max = opt_.qpmax;
    const Index n_virt_qp =
        (qp_virt_min <= qp_virt_max) ? (qp_virt_max - qp_virt_min + 1) : 0;

    XTP_LOG(Log::error, log_)
        << TimeStamp() << " UKS " << SpinName(spin)
        << " effective ranges: HOMO=" << homo << " LUMO=" << lumo
        << " | RPA occ[" << opt_.rpamin << ":" << homo << "]" << " virt["
        << lumo << ":" << opt_.rpamax << "]" << " (#occ=" << n_occ_rpa
        << ", #virt=" << n_virt_rpa << ")" << " | GW occ[" << qp_occ_min << ":"
        << qp_occ_max << "]" << " virt[" << qp_virt_min << ":" << qp_virt_max
        << "]" << " (#occ=" << n_occ_qp << ", #virt=" << n_virt_qp << ")"
        << std::flush;
  };

  print_spin_ranges(Spin::Alpha, opt_.homo_alpha);
  print_spin_ranges(Spin::Beta, opt_.homo_beta);

  if (opt_.sigma_integration == "ppm") {
    auto* ppm_a = dynamic_cast<Sigma_PPM_UKS*>(sigma_alpha_.get());
    auto* ppm_b = dynamic_cast<Sigma_PPM_UKS*>(sigma_beta_.get());

    if (ppm_a == nullptr || ppm_b == nullptr) {
      throw std::runtime_error(
          "GW_UKS: expected Sigma_PPM_UKS evaluators for "
          "sigma_integration=ppm");
    }

    ppm_a->SetSharedPPM(ppm_);
    ppm_b->SetSharedPPM(ppm_);
  }
}

const Eigen::VectorXd& GW_UKS::DftEnergies(Spin spin) const {
  return (spin == Spin::Alpha) ? dft_energies_alpha_ : dft_energies_beta_;
}
const Eigen::MatrixXd& GW_UKS::Vxc(Spin spin) const {
  return (spin == Spin::Alpha) ? vxc_alpha_ : vxc_beta_;
}
const Eigen::MatrixXd& GW_UKS::SigmaReac(Spin spin) const {
  return (spin == Spin::Alpha) ? Sigma_reac_alpha_ : Sigma_reac_beta_;
}
Eigen::VectorXd GW_UKS::Intercepts(Spin spin) const {
  return DftEnergies(spin).segment(opt_.qpmin, qptotal_) +
         SigmaX(spin).diagonal() + SigmaReac(spin).diagonal() -
         Vxc(spin).diagonal();
}

void GW_UKS::setReactionField(const Eigen::MatrixXd& R) {
  reaction_field_ = R;
  dressing_ = (R.size() > 0) ? EnvironmentScreening::DressingMatrix(R)
                             : Eigen::MatrixXd();
}

void GW_UKS::DressForEnvironment() {
  if (dressing_.size() == 0) {
    return;
  }
  for (TCMatrix_gwbse* M : {&Mmn_.alpha, &Mmn_.beta}) {
    if (!M->Dressed()) {
      M->DressAuxIndex(dressing_);
    }
  }
  XTP_LOG(Log::info, log_)
      << TimeStamp()
      << " Dressed alpha/beta 3c integrals with (1+R)^1/2 for environment "
         "screening"
      << std::flush;
}

void GW_UKS::PrintReactionFieldShifts(Spin spin) const {
  const Eigen::MatrixXd& S = SigmaReac(spin);
  const Index homo_rel = Homo(spin) - opt_.qpmin;
  const double h2e = tools::conv::hrt2ev;
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Environment reaction field, static COH+SEX, "
      << SpinName(spin) << " diagonal [eV]:" << std::flush;
  for (Index i = 0; i < qptotal_; i++) {
    XTP_LOG(Log::info, log_)
        << LevelLabel(spin, i + opt_.qpmin)
        << (boost::format(" = %1$4d Sigma_reac = %2$+1.6f") % (i + opt_.qpmin) %
            (S(i, i) * h2e))
               .str()
        << std::flush;
  }
  if (homo_rel >= 0 && homo_rel + 1 < qptotal_) {
    XTP_LOG(Log::error, log_)
        << (boost::format("  %1% HOMO %2$+1.4f eV, LUMO %3$+1.4f eV, gap "
                          "%4$+1.4f eV") %
            SpinName(spin) % (S(homo_rel, homo_rel) * h2e) %
            (S(homo_rel + 1, homo_rel + 1) * h2e) %
            ((S(homo_rel + 1, homo_rel + 1) - S(homo_rel, homo_rel)) * h2e))
               .str()
        << std::flush;
  }
}

Eigen::MatrixXd& GW_UKS::SigmaX(Spin spin) {
  return (spin == Spin::Alpha) ? Sigma_x_alpha_ : Sigma_x_beta_;
}
Eigen::MatrixXd& GW_UKS::SigmaC(Spin spin) {
  return (spin == Spin::Alpha) ? Sigma_c_alpha_ : Sigma_c_beta_;
}
const Eigen::MatrixXd& GW_UKS::SigmaX(Spin spin) const {
  return (spin == Spin::Alpha) ? Sigma_x_alpha_ : Sigma_x_beta_;
}
const Eigen::MatrixXd& GW_UKS::SigmaC(Spin spin) const {
  return (spin == Spin::Alpha) ? Sigma_c_alpha_ : Sigma_c_beta_;
}
Sigma_base_UKS& GW_UKS::SigmaEvaluator(Spin spin) {
  return (spin == Spin::Alpha) ? *sigma_alpha_ : *sigma_beta_;
}
const Sigma_base_UKS& GW_UKS::SigmaEvaluator(Spin spin) const {
  return (spin == Spin::Alpha) ? *sigma_alpha_ : *sigma_beta_;
}
Index GW_UKS::Homo(Spin spin) const {
  return (spin == Spin::Alpha) ? opt_.homo_alpha : opt_.homo_beta;
}
const char* GW_UKS::SpinName(Spin spin) const {
  return (spin == Spin::Alpha) ? "alpha" : "beta";
}

std::string GW_UKS::LevelLabel(Spin spin, Index level) const {
  if (level == Homo(spin)) {
    return "  HOMO ";
  } else if (level == Homo(spin) + 1) {
    return "  LUMO ";
  } else {
    return "  Level";
  }
}

const char* GW_UKS::OccupationTag(Spin spin, Index level) const {
  return (level <= Homo(spin)) ? "occ" : "virt";
}

Eigen::VectorXd GW_UKS::ScissorShift_DFTlevel(
    const Eigen::VectorXd& dft_energies, Index homo) const {
  Eigen::VectorXd shifted_energies = dft_energies;
  shifted_energies.segment(homo + 1, dft_energies.size() - homo - 1).array() +=
      opt_.shift;
  return shifted_energies;
}

double GW_UKS::CalcSpinHomoLumoShift(const Eigen::VectorXd& frequencies,
                                     Spin spin) const {
  const Index homo = Homo(spin);
  const Eigen::VectorXd& dft = DftEnergies(spin);
  const double DFTgap = dft(homo + 1) - dft(homo);
  const double QPgap =
      frequencies(homo + 1 - opt_.qpmin) - frequencies(homo - opt_.qpmin);
  return QPgap - DFTgap;
}

void GW_UKS::ConfigureSigma(Index qpmax) {
  Sigma_base_UKS::options sigma_opt;
  sigma_opt.homo = opt_.homo_alpha;
  sigma_opt.qpmax = qpmax;
  sigma_opt.qpmin = opt_.qpmin;
  sigma_opt.rpamin = opt_.rpamin;
  sigma_opt.rpamax = opt_.rpamax;
  sigma_opt.eta = opt_.eta;
  sigma_opt.residue_block_size = opt_.residue_block_size;
  sigma_opt.alpha = opt_.alpha;
  sigma_opt.quadrature_scheme = opt_.quadrature_scheme;
  sigma_opt.order = opt_.order;
  sigma_alpha_->configure(sigma_opt);
  sigma_opt.homo = opt_.homo_beta;
  sigma_beta_->configure(sigma_opt);
}

void GW_UKS::CalculateGWPerturbation() {
  timings_.Reset();
  qsgw_final_energies_[0].resize(0);
  qsgw_final_energies_[1].resize(0);
  {
    auto t = timings_.Measure("exchange Sigma_x");
    Sigma_x_alpha_ = (1 - opt_.ScaHFX) * sigma_alpha_->CalcExchangeMatrix();
    Sigma_x_beta_ = (1 - opt_.ScaHFX) * sigma_beta_->CalcExchangeMatrix();
    if (core_exchange_alpha_.size() > 0) {
      Sigma_x_alpha_ += (1 - opt_.ScaHFX) * core_exchange_alpha_;
      Sigma_x_beta_ += (1 - opt_.ScaHFX) * core_exchange_beta_;
    }
  }
  XTP_LOG(Log::error, log_)
      << TimeStamp()
      << " Calculated spin-resolved Hartree exchange contribution"
      << std::flush;
  // the environment's static correlation per spin (see GW), then the
  // RPA and Sigma_c see u = v + v_reac
  if (reaction_field_.size() > 0) {
    {
      auto t = timings_.Measure("reaction field Sigma_reac");
      Sigma_reac_alpha_ =
          sigma_alpha_->CalcReactionFieldMatrix(reaction_field_);
      Sigma_reac_beta_ = sigma_beta_->CalcReactionFieldMatrix(reaction_field_);
    }
    PrintReactionFieldShifts(Spin::Alpha);
    PrintReactionFieldShifts(Spin::Beta);
  }
  {
    auto t = timings_.Measure("dress Mmn for the environment");
    DressForEnvironment();
  }

  Eigen::VectorXd dft_shifted_alpha =
      ScissorShift_DFTlevel(dft_energies_alpha_, opt_.homo_alpha);
  Eigen::VectorXd dft_shifted_beta =
      ScissorShift_DFTlevel(dft_energies_beta_, opt_.homo_beta);

  XTP_LOG(Log::error, log_)
      << TimeStamp()
      << " Scissor shifting alpha/beta DFT energies by: " << opt_.shift
      << " Hrt" << std::flush;

  rpa_.setRPAInputEnergies(
      dft_shifted_alpha.segment(opt_.rpamin, opt_.rpamax - opt_.rpamin + 1),
      dft_shifted_beta.segment(opt_.rpamin, opt_.rpamax - opt_.rpamin + 1));

  Eigen::VectorXd frequencies_alpha =
      dft_shifted_alpha.segment(opt_.qpmin, qptotal_);
  Eigen::VectorXd frequencies_beta =
      dft_shifted_beta.segment(opt_.qpmin, qptotal_);

  // One Anderson history for alpha and beta together: the spins share W,
  // so the fixed-point map couples them, and separate histories would mix
  // with two unrelated sets of coefficients.
  Anderson mixing;
  mixing.Configure(opt_.gw_mixing_order, opt_.gw_mixing_alpha);
  auto stack = [](const Eigen::VectorXd& a, const Eigen::VectorXd& b) {
    Eigen::VectorXd both(a.size() + b.size());
    both << a, b;
    return both;
  };
  // The QP energies of the last QP solve and the RPA energies it saw; see
  // GW::CalculateGWPerturbation.
  Eigen::VectorXd qp_solution_alpha = frequencies_alpha;
  Eigen::VectorXd qp_solution_beta = frequencies_beta;
  Eigen::VectorXd rpa_solved_alpha = rpa_.getRPAInputEnergiesAlpha();
  Eigen::VectorXd rpa_solved_beta = rpa_.getRPAInputEnergiesBeta();

  // alpha and beta RPA energies as one vector, for the screening update
  auto rpa_both = [this]() {
    const Eigen::VectorXd& a = rpa_.getRPAInputEnergiesAlpha();
    const Eigen::VectorXd& b = rpa_.getRPAInputEnergiesBeta();
    Eigen::VectorXd both(a.size() + b.size());
    both << a, b;
    return both;
  };
  ScreeningUpdate screening;
  screening.Configure(ScreeningUpdate::Parse(opt_.screening_update),
                      opt_.screening_update_ratio,
                      opt_.screening_update_max_inner);
  bool rebuild_screening = true;
  Index mixing_iteration = 0;  // see GW::CalculateGWPerturbation
  Index n_iterations = 0;
  // root tracking per spin, as in GW::CalculateGWPerturbation
  tracked_root_[0].resize(0);
  tracked_root_[1].resize(0);
  tracking_active_ = false;
  tracked_local_total_ = 0;
  bool tracking_verified = false;
  bool verifying = false;  // this iteration is the verifying full search

  for (Index i_gw = 0; i_gw < opt_.gw_sc_max_iterations; ++i_gw) {
    gw_sc_iteration_ = i_gw;
    tracking_active_ = opt_.qp_root_tracking && i_gw > 0 && !tracking_verified;
    const Eigen::VectorXd roots_before_alpha = tracked_root_[0];
    const Eigen::VectorXd roots_before_beta = tracked_root_[1];
    if (opt_.reset_3c > 0 && i_gw % opt_.reset_3c == 0 && i_gw != 0) {
      auto t = timings_.Measure("rebuild Mmn");
      Mmn_.alpha.Rebuild();
      Mmn_.beta.Rebuild();
      DressForEnvironment();  // Rebuild leaves them bare
      XTP_LOG(Log::info, log_)
          << TimeStamp() << " Rebuilding alpha/beta 3c integrals" << std::flush;
      rebuild_screening = true;
    }

    if (rebuild_screening) {
      if (i_gw == 0) {
        XTP_LOG(Log::error, log_) << TimeStamp() << " Building the screening; "
                                  << MemoryBudget::Usage() << std::flush;
      }
      if (screening_hook_) {
        auto t = timings_.Measure("screening: other");
        screening_hook_(rpa_.getRPAInputEnergiesAlpha(),
                        rpa_.getRPAInputEnergiesBeta());
      }
      if (opt_.sigma_integration == "ppm") {
        auto t = timings_.Measure("screening: PPM parameters");
        ppm_.PPM_construct_parameters(rpa_);
        if (ppm_.InvalidModes() > 0) {
          XTP_LOG(Log::error, log_)
              << TimeStamp() << " WARNING: " << ppm_.InvalidModes()
              << " PPM modes with negative squared frequency (|.| used)"
              << std::flush;
        }
      }
      {
        auto t = timings_.Measure("screening: rotate / prepare Sigma_c");
        sigma_alpha_->PrepareScreening();
        sigma_beta_->PrepareScreening();
      }
      screening.Built(rpa_both());
      if (screening.mode() == ScreeningUpdate::Mode::Adaptive &&
          screening.builds() > 1) {
        mixing = Anderson();
        mixing.Configure(opt_.gw_mixing_order, opt_.gw_mixing_alpha);
        mixing_iteration = 0;
      }

      const Log::Level screening_level =
          (i_gw == 0) ? Log::Level::error : Log::Level::info;
      XTP_LOG(screening_level, log_)
          << TimeStamp() << " Calculated unrestricted screening via RPA; "
          << MemoryBudget::Usage() << std::flush;
    }

    const bool mix = opt_.gw_mixing_order > 0 && mixing_iteration > 0;
    if (mix) {
      mixing.UpdateInput(stack(frequencies_alpha, frequencies_beta));
    }

    const Eigen::VectorXd qp_input_alpha = frequencies_alpha;
    const Eigen::VectorXd qp_input_beta = frequencies_beta;
    {
      auto t = timings_.Measure("QP equations (Sigma_c diagonal)");
      frequencies_alpha = SolveQP(Spin::Alpha, frequencies_alpha);
      frequencies_beta = SolveQP(Spin::Beta, frequencies_beta);
    }
    qp_solution_alpha = frequencies_alpha;
    qp_solution_beta = frequencies_beta;
    rpa_solved_alpha = rpa_.getRPAInputEnergiesAlpha();
    rpa_solved_beta = rpa_.getRPAInputEnergiesBeta();
    ++mixing_iteration;
    ++n_iterations;

    if (opt_.gw_sc_max_iterations > 1) {
      Eigen::VectorXd rpa_alpha_old = rpa_.getRPAInputEnergiesAlpha();
      Eigen::VectorXd rpa_beta_old = rpa_.getRPAInputEnergiesBeta();

      if (mix) {
        mixing.UpdateOutput(stack(frequencies_alpha, frequencies_beta));
        const Eigen::VectorXd mixed = mixing.MixHistory();
        frequencies_alpha = mixed.head(qptotal_);
        frequencies_beta = mixed.tail(qptotal_);
      }

      rpa_.UpdateRPAInputEnergies(dft_energies_alpha_, dft_energies_beta_,
                                  frequencies_alpha, frequencies_beta,
                                  opt_.qpmin);

      XTP_LOG(Log::info, log_)
          << TimeStamp() << " GW_Iteration:" << i_gw << " Shift_alpha[Hrt]:"
          << CalcSpinHomoLumoShift(frequencies_alpha, Spin::Alpha)
          << " Shift_beta[Hrt]:"
          << CalcSpinHomoLumoShift(frequencies_beta, Spin::Beta) << std::flush;

      // log the largest changes per spin; the decision is ScreeningUpdate's
      Converged(rpa_.getRPAInputEnergiesAlpha(), rpa_alpha_old,
                opt_.gw_sc_limit);
      Converged(rpa_.getRPAInputEnergiesBeta(), rpa_beta_old, opt_.gw_sc_limit);
      const double residual =
          std::max((qp_solution_alpha - qp_input_alpha).cwiseAbs().maxCoeff(),
                   (qp_solution_beta - qp_input_beta).cwiseAbs().maxCoeff());
      XTP_LOG(Log::info, log_) << TimeStamp() << " QP residual (solution - "
                               << "input) max=" << residual << std::flush;
      XTP_LOG(Log::info, log_)
          << TimeStamp() << " Largest QP residuals alpha (level: input -> "
          << "solution): "
          << qp_solver::LargestResiduals(qp_solution_alpha, qp_input_alpha,
                                         opt_.qpmin)
          << std::flush;
      XTP_LOG(Log::info, log_)
          << TimeStamp() << " Largest QP residuals beta: "
          << qp_solver::LargestResiduals(qp_solution_beta, qp_input_beta,
                                         opt_.qpmin)
          << std::flush;
      double drift = 0.0;
      const ScreeningUpdate::Next next =
          screening.Decide(residual, rpa_both(), opt_.gw_sc_limit, &drift);
      if (screening.mode() == ScreeningUpdate::Mode::Adaptive) {
        XTP_LOG(Log::info, log_)
            << TimeStamp() << " Change since the screening was built: " << drift
            << " Hrt after " << screening.inner() << " iteration(s)"
            << ((next == ScreeningUpdate::Next::Rebuild) ? "; rebuilding W"
                                                         : "")
            << std::flush;
      }
      if (verifying && roots_before_alpha.size() == qptotal_ &&
          roots_before_beta.size() == qptotal_) {
        // levels the verifying full search put on another root
        std::vector<Index> moved_alpha;
        std::vector<Index> moved_beta;
        for (Index l = 0; l < qptotal_; ++l) {
          if (std::abs(tracked_root_[0](l) - roots_before_alpha(l)) >
              10.0 * opt_.gw_sc_limit) {
            moved_alpha.push_back(l + opt_.qpmin);
          }
          if (std::abs(tracked_root_[1](l) - roots_before_beta(l)) >
              10.0 * opt_.gw_sc_limit) {
            moved_beta.push_back(l + opt_.qpmin);
          }
        }
        if ((!moved_alpha.empty() || !moved_beta.empty()) &&
            next != ScreeningUpdate::Next::Converged) {
          IndexParser rp;
          XTP_LOG(Log::error, log_)
              << TimeStamp() << " QP root tracking: the full search chose "
              << "other roots for levels alpha ["
              << rp.CreateIndexString(moved_alpha) << "] beta ["
              << rp.CreateIndexString(moved_beta)
              << "]; continuing with the full search" << std::flush;
        }
        verifying = false;
      }
      if (next == ScreeningUpdate::Next::Converged && opt_.qp_root_tracking &&
          !tracking_verified && i_gw > 0) {
        // converged on the tracked roots: one QP solve with the full search
        // (same G and W) checks them; see GW::CalculateGWPerturbation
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
        XTP_LOG(Log::info, log_)
            << TimeStamp() << " Converged after " << i_gw + 1
            << " unrestricted GW iterations." << std::flush;
        break;
      } else if (i_gw == opt_.gw_sc_max_iterations - 1) {
        XTP_LOG(Log::error, log_)
            << TimeStamp()
            << " WARNING! UKS GW-self-consistency cycle not converged after "
            << opt_.gw_sc_max_iterations << " iterations." << std::flush;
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
        << TimeStamp() << " evGW (UKS): " << n_iterations << " QP iterations, "
        << screening.builds() << " screening builds ("
        << ScreeningUpdate::Name(screening.mode()) << ")"
        << (opt_.qp_root_tracking
                ? "; root tracking solved " +
                      std::to_string(tracked_local_total_) + " of " +
                      std::to_string(2 * n_iterations * qptotal_) +
                      " level solves locally"
                : "")
        << std::flush;
  }

  // Sigma_c of the last QP solve, at its solution and with the energies in
  // G it saw; the RPA energies updated after the solve stay.
  PrintCompetingRoots(Spin::Alpha, Log::error);
  PrintCompetingRoots(Spin::Beta, Log::error);
  const Eigen::VectorXd rpa_next_alpha = rpa_.getRPAInputEnergiesAlpha();
  const Eigen::VectorXd rpa_next_beta = rpa_.getRPAInputEnergiesBeta();
  rpa_solved_[0] = rpa_solved_alpha;
  rpa_solved_[1] = rpa_solved_beta;
  qp_solution_[0] = qp_solution_alpha;
  qp_solution_[1] = qp_solution_beta;
  {
    auto t = timings_.Measure("QP equations (Sigma_c diagonal)");
    rpa_.setRPAInputEnergies(rpa_solved_alpha, rpa_solved_beta);
    Sigma_c_alpha_.diagonal() =
        sigma_alpha_->CalcCorrelationDiag(qp_solution_alpha);
    Sigma_c_beta_.diagonal() =
        sigma_beta_->CalcCorrelationDiag(qp_solution_beta);
    rpa_.setRPAInputEnergies(rpa_next_alpha, rpa_next_beta);
  }
  PrintGWA_Energies(Spin::Alpha);
  PrintGWA_Energies(Spin::Beta);
  timings_.Report(log_, Log::error, "UKS GW timing summary");
}

Eigen::VectorXd GW_UKS::getGWAResultsAlpha() const {
  if (qsgw_final_energies_[0].size() > 0) {
    return qsgw_final_energies_[0];
  }
  return Intercepts(Spin::Alpha) + Sigma_c_alpha_.diagonal();
}
Eigen::VectorXd GW_UKS::getGWAResultsBeta() const {
  if (qsgw_final_energies_[1].size() > 0) {
    return qsgw_final_energies_[1];
  }
  return Intercepts(Spin::Beta) + Sigma_c_beta_.diagonal();
}
const Eigen::VectorXd& GW_UKS::RPAInputEnergiesAlpha() const {
  return rpa_.getRPAInputEnergiesAlpha();
}
const Eigen::VectorXd& GW_UKS::RPAInputEnergiesBeta() const {
  return rpa_.getRPAInputEnergiesBeta();
}

void GW_UKS::PrintCompetingRoots(Spin spin, Log::Level level) const {
  const auto& list = competing_roots_[spin == Spin::Alpha ? 0 : 1];
  Index n = 0;
  for (const auto& c : list) {
    n += c.competing ? 1 : 0;
  }
  if (n == 0) {
    return;
  }
  XTP_LOG(level, log_) << TimeStamp() << " " << SpinName(spin) << ": " << n
                       << " QP level(s) with two roots of comparable weight "
                          "(second Z at least half the largest):"
                       << std::flush;
  for (Index i = 0; i < Index(list.size()); ++i) {
    const auto& c = list[std::size_t(i)];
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

Eigen::VectorXd GW_UKS::SolveQP(Spin spin,
                                const Eigen::VectorXd& frequencies) const {
  competing_roots_[spin == Spin::Alpha ? 0 : 1].assign(
      std::size_t(qptotal_), qp_solver::CompetingRoots{});
  const Eigen::VectorXd intercepts = Intercepts(spin);

  Eigen::VectorXd frequencies_new = frequencies;

  Index use_threads = qptotal_;
#ifdef _OPENMP
  use_threads =
      OPENMP::getMaxThreads() > qptotal_ ? qptotal_ : OPENMP::getMaxThreads();
#endif

  const std::size_t si = (spin == Spin::Alpha) ? 0 : 1;
  // HOMO-LUMO midpoint of the current QP guesses of this spin (DFT energies
  // where a level is outside the QP range), for SolveQP_Grid's restricted
  // window
  {
    const Index homo = Homo(spin);
    const Index h = homo - opt_.qpmin;
    const Eigen::VectorXd& dft = DftEnergies(spin);
    const double e_homo = (h >= 0 && h < qptotal_) ? frequencies[h] : dft(homo);
    const double e_lumo =
        (h + 1 >= 0 && h + 1 < qptotal_) ? frequencies[h + 1] : dft(homo + 1);
    qp_midgap_[si] = 0.5 * (e_homo + e_lumo);
  }
  Eigen::Array<bool, Eigen::Dynamic, 1> converged =
      Eigen::Array<bool, Eigen::Dynamic, 1>::Zero(qptotal_);
  const bool track = opt_.qp_root_tracking;
  const bool use_tracked =
      track && tracking_active_ && tracked_root_[si].size() == qptotal_;
  Eigen::VectorXd roots_new = frequencies;
  Eigen::VectorXd Z_new = Eigen::VectorXd::Zero(qptotal_);
  Index n_local = 0;

#pragma omp parallel for schedule(dynamic) num_threads(use_threads)
  for (Index gw_level = 0; gw_level < qptotal_; ++gw_level) {
    const double initial_f = frequencies[gw_level];
    const double intercept = intercepts[gw_level];

    boost::optional<double> newf;
    QPStats fixed_stats;
    QPStats grid_stats;
    QPStats lin_stats;
    double Z_root = 0.0;

    if (use_tracked) {
      const double center = tracked_root_[si](gw_level);
      const double moved =
          std::max(tracked_change_[si](gw_level), std::abs(initial_f - center));
      const double halfwidth = std::clamp(4.0 * moved, 0.01, 0.1);
      QPFunc fqp(gw_level, SigmaEvaluator(spin), intercept);
      qp_solver::SolverOptions solver_opt;
      solver_opt.g_sc_limit = opt_.g_sc_limit;
      solver_opt.qp_bisection_max_iter = opt_.g_sc_max_iterations;
      solver_opt.qp_dense_spacing = opt_.qp_dense_spacing;
      auto cand = qp_solver::SolveQP_Tracked(
          fqp, center, halfwidth, tracked_Z_[si](gw_level), 0.5, solver_opt,
          opt_.qp_root_finder == "brent");
      fixed_stats = fqp.GetStats();
      if (cand) {
        newf = cand->omega;
        Z_root = cand->Z;
#pragma omp atomic
        ++n_local;
      }
    }

    if (!newf && opt_.qp_solver == "fixedpoint") {
      newf = SolveQP_FixedPoint(spin, intercept, initial_f, gw_level,
                                &fixed_stats);
    }

    if (newf) {
      frequencies_new[gw_level] = newf.value();
      converged[gw_level] = true;
    } else {
      newf = SolveQP_Grid(spin, intercept, initial_f, gw_level, &grid_stats);
      if (newf) {
        frequencies_new[gw_level] = newf.value();
        converged[gw_level] = true;
      } else {
        newf = SolveQP_Linearisation(spin, intercept, initial_f, gw_level,
                                     &lin_stats);
        if (newf) {
          frequencies_new[gw_level] = newf.value();
        }
      }
    }
    if (track && newf) {
      roots_new[gw_level] = newf.value();
      if (Z_root <= 0.0) {
        QPFunc fqp(gw_level, SigmaEvaluator(spin), intercept);
        const double d = fqp.deriv(newf.value());
        Z_root = (std::abs(d) > 1e-14) ? -1.0 / d : 0.0;
      }
      Z_new[gw_level] = Z_root;
    }

    if (Log::current_level > Log::error) {
#pragma omp critical
      {
        QPStats total_stats;
        total_stats.Add(fixed_stats);
        total_stats.Add(grid_stats);
        total_stats.Add(lin_stats);

        const Index mo_level = opt_.qpmin + gw_level;

        XTP_LOG(Log::info, log_)
            << " QP stats " << LevelLabel(spin, mo_level) << " mo=" << mo_level
            << " spin=" << SpinName(spin)
            << " sigma_calls=" << total_stats.TotalSigmaCalls()
            << " scan=" << total_stats.sigma_scan_calls
            << " refine=" << total_stats.sigma_refine_calls
            << " other=" << total_stats.sigma_other_calls
            << " deriv_calls=" << total_stats.deriv_calls
            << " unique_omega=" << total_stats.sigma_unique_frequencies
            << " repeat_omega=" << total_stats.sigma_repeat_calls << std::flush;
      }
    }
  }

  if (track) {
    tracked_change_[si] =
        (tracked_root_[si].size() == qptotal_)
            ? Eigen::VectorXd((roots_new - tracked_root_[si]).cwiseAbs())
            : Eigen::VectorXd::Zero(qptotal_);
    tracked_root_[si] = roots_new;
    tracked_Z_[si] = Z_new;
    tracked_local_total_ += n_local;
  }
  if (!converged.all()) {
    std::vector<Index> states;
    for (Index l = 0; l < qptotal_; ++l) {
      if (!converged[l]) {
        states.push_back(l + opt_.qpmin);
      }
    }
    IndexParser rp;
    XTP_LOG(Log::error, log_)
        << TimeStamp() << " Not converged " << SpinName(spin)
        << " PQP levels (linearised solution used): "
        << rp.CreateIndexString(states) << "; increase the grid search interval"
        << std::flush;
  }
  return frequencies_new;
}

boost::optional<double> GW_UKS::SolveQP_Linearisation(Spin spin,
                                                      double intercept0,
                                                      double frequency0,
                                                      Index gw_level,
                                                      QPStats* stats) const {
  boost::optional<double> newf = boost::none;

  QPFunc fqp(gw_level, SigmaEvaluator(spin), intercept0);

  // fqp.deriv is f'(w) = dSigma_c/dw - 1
  newf = qp_solver::LinearisedRoot(frequency0,
                                   fqp.value(frequency0, EvalStage::Other),
                                   fqp.deriv(frequency0));

  if (stats != nullptr) {
    *stats = fqp.GetStats();
  }

  return newf;
}

boost::optional<double> GW_UKS::SolveQP_Grid(Spin spin, double intercept0,
                                             double frequency0, Index gw_level,
                                             QPStats* stats) const {
  // The full QP search window is now controlled explicitly and no longer
  // derived from the dense-grid spacing.
  const double range = opt_.qp_full_window_half_width;

  const double full_left_limit = frequency0 - range;
  const double full_right_limit = frequency0 + range;

  double restricted_left_limit = full_left_limit;
  double restricted_right_limit = full_right_limit;

  bool use_restricted_window = false;

  if (opt_.qp_restrict_search) {
    const Index mo_level = gw_level + opt_.qpmin;
    const bool is_occupied = (mo_level <= Homo(spin));

    // As GW::SolveQP_Grid: the fixed bounds assume the level lies inside
    // them. An occupied level above -qp_zero_margin (the extra electron of
    // an anion) or a virtual level below qp_virtual_min_energy would make
    // every restricted scan fail; then the bound moves to this spin's
    // HOMO-LUMO midpoint.
    const double midgap = qp_midgap_[spin == Spin::Alpha ? 0 : 1];
    if (is_occupied) {
      const double bound =
          (frequency0 < -opt_.qp_zero_margin) ? -opt_.qp_zero_margin : midgap;
      restricted_right_limit = std::min(full_right_limit, bound);
    } else {
      const double bound = (frequency0 > opt_.qp_virtual_min_energy)
                               ? opt_.qp_virtual_min_energy
                               : midgap;
      restricted_left_limit = std::max(full_left_limit, bound);
    }

    const double tol = 1e-12;
    use_restricted_window =
        (std::abs(restricted_left_limit - full_left_limit) > tol) ||
        (std::abs(restricted_right_limit - full_right_limit) > tol);
  }

  if (use_restricted_window && restricted_left_limit < restricted_right_limit) {
    auto restricted =
        SolveQP_Grid_Windowed(spin, intercept0, frequency0, gw_level,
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
            << " Restricted QP search failed for "
            << LevelLabel(spin, opt_.qpmin + gw_level) << " in window ["
            << restricted_left_limit << ", " << restricted_right_limit
            << "], forcing full dense window [" << full_left_limit << ", "
            << full_right_limit << "]" << std::flush;
      }
    }

    return SolveQP_Grid_Windowed_Dense(spin, intercept0, frequency0, gw_level,
                                       full_left_limit, full_right_limit, true,
                                       stats);
  }

  return SolveQP_Grid_Windowed(spin, intercept0, frequency0, gw_level,
                               full_left_limit, full_right_limit, true, stats);
}

boost::optional<double> GW_UKS::SolveQP_Grid_Windowed_Adaptive(
    Spin spin, double intercept0, double frequency0, Index gw_level,
    double left_limit, double right_limit, bool allow_rejected_return,
    QPStats* stats) const {

  QPFunc fqp(gw_level, SigmaEvaluator(spin), intercept0);

  qp_solver::SolverOptions solver_opt;

  // Pass only canonical search controls into the shared grid-search utility.
  // UKS uses the same adaptive/dense logic as RKS; only the spin-resolved
  // sigma evaluation changes.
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
      if (accepted_roots.empty() && rejected_roots.empty()) {
        XTP_LOG(Log::info, log_)
            << " No roots found for " << LevelLabel(spin, opt_.qpmin + gw_level)
            << " (center="
            << std::max(left_limit, std::min(right_limit, frequency0))
            << ", shells=" << wdiag.shells_explored << ")" << std::flush;
      } else {
        XTP_LOG(Log::info, log_)
            << " Adaptive scan " << LevelLabel(spin, opt_.qpmin + gw_level)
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
      RecordCompetingRoots(spin, gw_level, accepted_roots, result.value());
    }
    return result;
  }

  if (!rejected_roots.empty() && !allow_rejected_return) {
    if (Log::current_level > Log::error) {
#pragma omp critical
      {
        XTP_LOG(Log::info, log_)
            << " Adaptive scan " << LevelLabel(spin, opt_.qpmin + gw_level)
            << " produced only rejected roots in [" << left_limit << ", "
            << right_limit << "], forcing wider retry" << std::flush;
      }
    }
    return boost::none;
  }

  return result;
}

boost::optional<double> GW_UKS::SolveQP_Grid_Windowed_Dense(
    Spin spin, double intercept0, double frequency0, Index gw_level,
    double left_limit, double right_limit, bool allow_rejected_return,
    QPStats* stats) const {

  QPFunc fqp(gw_level, SigmaEvaluator(spin), intercept0);

  qp_solver::SolverOptions solver_opt;

  // The dense path performs a uniform sign-change scan over the requested
  // interval. Its mesh is controlled by qp_dense_spacing and is independent
  // from the adaptive shell spacing.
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
    // interval to avoid missing sign changes that a shell-based scan may not
    // hit directly.
    const Index n_steps = std::max<Index>(
        2, static_cast<Index>(
               std::ceil((right_limit - left_limit) / opt_.qp_dense_spacing)) +
               1);

    for (Index i_node = 1; i_node < n_steps; ++i_node) {
      const double freq =
          (i_node == n_steps - 1)
              ? right_limit
              : std::min(right_limit, left_limit + static_cast<double>(i_node) *
                                                       opt_.qp_dense_spacing);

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
            << " Dense scan " << LevelLabel(spin, opt_.qpmin + gw_level)
            << " found no roots in [" << left_limit << ", " << right_limit
            << "]" << std::flush;
      } else {
        XTP_LOG(Log::info, log_)
            << " Dense scan " << LevelLabel(spin, opt_.qpmin + gw_level)
            << " roots (omega:Z)\n\t\t";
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
    RecordCompetingRoots(spin, gw_level, accepted_roots, best);
    return best;
  }

  if (!rejected_roots.empty()) {
    if (!allow_rejected_return) {
      if (Log::current_level > Log::error) {
#pragma omp critical
        {
          XTP_LOG(Log::info, log_)
              << " Dense scan " << LevelLabel(spin, opt_.qpmin + gw_level)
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

boost::optional<double> GW_UKS::SolveQP_Grid_Windowed(
    Spin spin, double intercept0, double frequency0, Index gw_level,
    double left_limit, double right_limit, bool allow_rejected_return,
    QPStats* stats) const {

  if (opt_.qp_grid_search_mode == "adaptive") {
    return SolveQP_Grid_Windowed_Adaptive(spin, intercept0, frequency0,
                                          gw_level, left_limit, right_limit,
                                          allow_rejected_return, stats);
  }

  if (opt_.qp_grid_search_mode == "dense") {
    return SolveQP_Grid_Windowed_Dense(spin, intercept0, frequency0, gw_level,
                                       left_limit, right_limit,
                                       allow_rejected_return, stats);
  }

  if (opt_.qp_grid_search_mode == "adaptive_with_dense_fallback") {
    QPStats total_stats;
    auto adaptive = SolveQP_Grid_Windowed_Adaptive(
        spin, intercept0, frequency0, gw_level, left_limit, right_limit,
        allow_rejected_return, &total_stats);
    if (adaptive) {
      if (stats != nullptr) {
        *stats = total_stats;
      }
      return adaptive;
    }

    QPStats dense_stats;
    auto dense = SolveQP_Grid_Windowed_Dense(
        spin, intercept0, frequency0, gw_level, left_limit, right_limit,
        allow_rejected_return, &dense_stats);
    total_stats.Add(dense_stats);

    if (Log::current_level > Log::error) {
#pragma omp critical
      {
        XTP_LOG(Log::info, log_)
            << " Adaptive QP scan failed for "
            << LevelLabel(spin, opt_.qpmin + gw_level)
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

boost::optional<double> GW_UKS::SolveQP_FixedPoint(Spin spin, double intercept0,
                                                   double frequency0,
                                                   Index gw_level,
                                                   QPStats* stats) const {
  boost::optional<double> newf = boost::none;

  QPFunc f(gw_level, SigmaEvaluator(spin), intercept0);
  NewtonRapson<QPFunc> newton = NewtonRapson<QPFunc>(
      opt_.g_sc_max_iterations, opt_.g_sc_limit, opt_.qp_solver_alpha);

  const double freq_new = newton.FindRoot(f, frequency0);
  if (newton.getInfo() == NewtonRapson<QPFunc>::success) {
    newf = freq_new;
  }

  if (stats != nullptr) {
    *stats = f.GetStats();
  }

  return newf;
}

bool GW_UKS::Converged(const Eigen::VectorXd& e1, const Eigen::VectorXd& e2,
                       double epsilon) const {
  Index state = 0;
  const double diff_max = (e1 - e2).cwiseAbs().maxCoeff(&state);
  XTP_LOG(Log::info, log_) << TimeStamp() << " E_diff max=" << diff_max
                           << " StateNo:" << state << std::flush;
  return diff_max <= epsilon;
}

void GW_UKS::CalculateHQP() {
  if (!sigma_alpha_->HasOffDiagonal()) {
    XTP_LOG(Log::error, log_)
        << TimeStamp() << " WARNING: no off-diagonal Sigma_c for sigma "
        << "integration " << opt_.sigma_integration
        << "; the DQP Hamiltonian has no off-diagonal correlation"
        << std::flush;
  }
  const auto start = std::chrono::steady_clock::now();
  Eigen::VectorXd diag_backup_alpha = Sigma_c_alpha_.diagonal();
  Eigen::VectorXd diag_backup_beta = Sigma_c_beta_.diagonal();
  Sigma_c_alpha_ = QSGWStaticCorrelation(
      *sigma_alpha_, getGWAResultsAlpha(), opt_.homo_alpha - opt_.qpmin + 1,
      opt_.qsgw_mapping, opt_.qsgw_regularization, opt_.qsgw_srg_s,
      &diag_backup_alpha);
  Sigma_c_beta_ = QSGWStaticCorrelation(
      *sigma_beta_, getGWAResultsBeta(), opt_.homo_beta - opt_.qpmin + 1,
      opt_.qsgw_mapping, opt_.qsgw_regularization, opt_.qsgw_srg_s,
      &diag_backup_beta);
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Sigma_c off-diagonal (alpha and beta, "
      << qptotal_ * (qptotal_ - 1) / 2 << " pairs each) took "
      << std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
             .count()
      << " s" << std::flush;
}

Eigen::MatrixXd GW_UKS::getHQPAlpha() const {
  return Sigma_x_alpha_ + Sigma_c_alpha_ + Sigma_reac_alpha_ - vxc_alpha_ +
         Eigen::MatrixXd(
             dft_energies_alpha_.segment(opt_.qpmin, qptotal_).asDiagonal());
}
Eigen::MatrixXd GW_UKS::getHQPBeta() const {
  return Sigma_x_beta_ + Sigma_c_beta_ + Sigma_reac_beta_ - vxc_beta_ +
         Eigen::MatrixXd(
             dft_energies_beta_.segment(opt_.qpmin, qptotal_).asDiagonal());
}

Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd>
    GW_UKS::DiagonalizeQPHamiltonianAlpha() const {
  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> qpdiag(getHQPAlpha());
  PrintQP_Energies(Spin::Alpha, qpdiag.eigenvalues());
  return qpdiag;
}

Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd>
    GW_UKS::DiagonalizeQPHamiltonianBeta() const {
  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> qpdiag(getHQPBeta());
  PrintQP_Energies(Spin::Beta, qpdiag.eigenvalues());
  return qpdiag;
}

void GW_UKS::PrintGWA_Energies(Spin spin) const {
  const Eigen::VectorXd gwa =
      (spin == Spin::Alpha) ? getGWAResultsAlpha() : getGWAResultsBeta();

  const Index homo = Homo(spin);
  const Eigen::VectorXd& dft = DftEnergies(spin);

  XTP_LOG(Log::error, log_)
      << (boost::format("  ====== Perturbative %1% quasiparticle energies "
                        "(Hartree) ======") %
          SpinName(spin))
             .str()
      << std::flush;

  if (opt_.qpmin <= homo && homo + 1 <= opt_.qpmax) {
    const double dft_gap = dft(homo + 1) - dft(homo);
    const double qp_gap = gwa(homo + 1 - opt_.qpmin) - gwa(homo - opt_.qpmin);

    XTP_LOG(Log::error, log_)
        << (boost::format("   %1% DFT gap = %2$+1.6f Hartree   %1% GWA gap = "
                          "%3$+1.6f Hartree   Delta = %4$+1.6f Hartree") %
            SpinName(spin) % dft_gap % qp_gap % (qp_gap - dft_gap))
               .str()
        << std::flush;
  }

  for (Index i = 0; i < qptotal_; i++) {
    const Index level = i + opt_.qpmin;
    XTP_LOG(Log::error, log_)
        << LevelLabel(spin, level)
        << (boost::format(" = %1$4d (%2%) %3% DFT = %4$+1.4f VXC = %5$+1.4f "
                          "S-X = %6$+1.4f S-C = %7$+1.4f GWA = %8$+1.4f") %
            level % OccupationTag(spin, level) % SpinName(spin) %
            DftEnergies(spin)(level) % Vxc(spin)(i, i) % SigmaX(spin)(i, i) %
            SigmaC(spin)(i, i) % gwa(i))
               .str()
        << ((reaction_field_.size() > 0)
                ? (boost::format(" S-R = %1$+1.4f") % SigmaReac(spin)(i, i))
                      .str()
                : std::string())
        << std::flush;
  }
}

void GW_UKS::PrintQP_Energies(Spin spin,
                              const Eigen::VectorXd& qp_diag_energies) const {
  const Eigen::VectorXd gwa =
      (spin == Spin::Alpha) ? getGWAResultsAlpha() : getGWAResultsBeta();

  const Index homo = Homo(spin);
  const Eigen::VectorXd& dft = DftEnergies(spin);

  XTP_LOG(Log::error, log_) << TimeStamp() << " Full " << SpinName(spin)
                            << " quasiparticle Hamiltonian" << std::flush;

  if (opt_.qpmin <= homo && homo + 1 <= opt_.qpmax) {
    const double dft_gap = dft(homo + 1) - dft(homo);
    const double pqp_gap = gwa(homo + 1 - opt_.qpmin) - gwa(homo - opt_.qpmin);
    const double dqp_gap = qp_diag_energies(homo + 1 - opt_.qpmin) -
                           qp_diag_energies(homo - opt_.qpmin);

    XTP_LOG(Log::error, log_)
        << (boost::format("   %1% DFT gap = %2$+1.6f Hartree   %1% PQP gap = "
                          "%3$+1.6f Hartree   %1% DQP gap = %4$+1.6f Hartree") %
            SpinName(spin) % dft_gap % pqp_gap % dqp_gap)
               .str()
        << std::flush;
  }

  for (Index i = 0; i < qptotal_; i++) {
    const Index level = i + opt_.qpmin;
    XTP_LOG(Log::error, log_)
        << LevelLabel(spin, level)
        << (boost::format(" = %1$4d (%2%) %3% PQP = %4$+1.6f DQP = %5$+1.6f") %
            level % OccupationTag(spin, level) % SpinName(spin) % gwa(i) %
            qp_diag_energies(i))
               .str()
        << std::flush;
  }
}

void GW_UKS::PlotSigma(const std::string& filename, Index steps, double spacing,
                       const std::string& states) {
  // the energies in G of the last QP solve (as for the PQP energies)
  const Eigen::VectorXd saved_alpha = rpa_.getRPAInputEnergiesAlpha();
  const Eigen::VectorXd saved_beta = rpa_.getRPAInputEnergiesBeta();
  if (rpa_solved_[0].size() == saved_alpha.size()) {
    rpa_.setRPAInputEnergies(rpa_solved_[0], rpa_solved_[1]);
  }
  IndexParser rp;
  std::vector<Index> state_inds;
  for (Index s : rp.CreateIndexVector(states)) {
    if (s >= opt_.qpmin && s <= opt_.qpmax) {
      state_inds.push_back(s);
    }
  }
  const Index nlev = Index(state_inds.size());
  const std::string::size_type dot = filename.find_last_of('.');
  const std::string stem =
      (dot == std::string::npos) ? filename : filename.substr(0, dot);
  const std::string ext =
      (dot == std::string::npos) ? std::string() : filename.substr(dot);
  const Index chunk = std::min<Index>(std::max<Index>(steps, 1), 96);
  const Index nchunks = (steps + chunk - 1) / chunk;
  for (Spin spin : {Spin::Alpha, Spin::Beta}) {
    const Eigen::VectorXd& dft = DftEnergies(spin);
    const Eigen::VectorXd intercept = Intercepts(spin);
    const auto t0 = std::chrono::steady_clock::now();
    // grid of level n: e_dft(n) + (k - (steps-1)/2) spacing
    Eigen::MatrixXd mat = Eigen::MatrixXd::Zero(steps, 2 * nlev);
#pragma omp parallel for schedule(dynamic)
    for (Index task = 0; task < nlev * nchunks; ++task) {
      const Index i = task / nchunks;
      const Index first = (task % nchunks) * chunk;
      const Index n = std::min(chunk, steps - first);
      const Index level = state_inds[std::size_t(i)] - opt_.qpmin;
      const double center = dft(opt_.qpmin + level);
      Eigen::VectorXd omega(n);
      for (Index k = 0; k < n; ++k) {
        omega(k) =
            center + (double(first + k) - (double(steps - 1) / 2.0)) * spacing;
      }
      mat.block(first, 2 * i, n, 1) = omega;
      mat.block(first, 2 * i + 1, n, 1) =
          SigmaEvaluator(spin)
              .CalcCorrelationDiagElements(level, omega)
              .array() +
          intercept(level);
    }
    const std::string file =
        stem + ((spin == Spin::Alpha) ? "_alpha" : "_beta") + ext;
    std::ofstream out(file);
    for (Index i = 0; i < nlev; ++i) {
      out << boost::format("#%1$somega_%2$d\tE_QP(omega)_%2$d") %
                 (i == 0 ? "" : "\t") % state_inds[std::size_t(i)];
    }
    out << std::endl;
    boost::format numFormat("%+1.6f");
    Eigen::IOFormat matFormat(Eigen::StreamPrecision, 0, "\t", "\n");
    out << numFormat % mat.format(matFormat) << std::endl;
    XTP_LOG(Log::error, log_)
        << TimeStamp() << " " << SpinName(spin) << " PQP(omega) written to '"
        << file << "' for states " << rp.CreateIndexString(state_inds) << " ("
        << nlev * steps << " points, "
        << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
               .count()
        << " s)" << std::flush;
  }
  rpa_.setRPAInputEnergies(saved_alpha, saved_beta);
}

void GW_UKS::DumpSigma(const GW::sigma_dump_options& dopt,
                       const std::string& gw_mode, const std::string& version) {
  if (!sigma_alpha_->HasPoleForm()) {
    throw std::runtime_error(
        "gw.sigma_dump needs sigma_integrator ppm or exact");
  }
  if (qp_solution_[0].size() != qptotal_) {
    throw std::runtime_error(
        "GW_UKS::DumpSigma called before CalculateGWPerturbation");
  }
  const auto t0 = std::chrono::steady_clock::now();
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Dumping UKS self-energy data to '" << dopt.filename
      << "'" << std::flush;
  // the energies in G of the last QP solve, as for Sigma_c
  const Eigen::VectorXd saved_alpha = rpa_.getRPAInputEnergiesAlpha();
  const Eigen::VectorXd saved_beta = rpa_.getRPAInputEnergiesBeta();
  rpa_.setRPAInputEnergies(rpa_solved_[0], rpa_solved_[1]);

  CheckpointFile cpf(dopt.filename, CheckpointAccessLevel::CREATE);
  Eigen::VectorXd nu;
  Index nspec_report = 0;
  double max_dev_all = 0.0;
  for (Spin spin : {Spin::Alpha, Spin::Beta}) {
    const std::size_t si = (spin == Spin::Alpha) ? 0 : 1;
    const Eigen::VectorXd& dft = DftEnergies(spin);
    const Index homo = Homo(spin);
    const double e_lumo = dft(homo + 1);
    const double mu = 0.5 * (dft(homo) + e_lumo);
    Index nspec = qptotal_;
    if (dopt.levels_emax_ev > 0.0) {
      const double limit = e_lumo + dopt.levels_emax_ev * tools::conv::ev2hrt;
      nspec = 0;
      while (nspec < qptotal_ && dft(opt_.qpmin + nspec) <= limit) {
        ++nspec;
      }
    }
    nspec_report = std::max(nspec_report, nspec);
    const SigmaDumpGrid grid = MakeSigmaDumpGrid(
        mu, opt_.eta, dopt.imag_points, dopt.imag_scale, dopt.spectral_min,
        dopt.spectral_max, dopt.spectral_binwidth);
    nu = grid.nu;
    const Sigma_base_UKS& sigma = SigmaEvaluator(spin);
    const SigmaDumpLevels lv =
        ComputeSigmaDumpLevels(sigma, qp_solution_[si],
                               dft.segment(opt_.qpmin, qptotal_), nspec, grid);
    const Eigen::VectorXd sigma_c = SigmaC(spin).diagonal();
    const double max_dev = (lv.sigma_check - sigma_c).cwiseAbs().maxCoeff();
    max_dev_all = std::max(max_dev_all, max_dev);
    const Eigen::VectorXd Z = (1.0 - lv.dsigma.array()).inverse().matrix();

    Eigen::MatrixXf curves;
    if (dopt.plot_steps > 0) {
      curves.resize(qptotal_, dopt.plot_steps);
#pragma omp parallel for schedule(dynamic)
      for (Index n = 0; n < qptotal_; ++n) {
        const double center = dft(opt_.qpmin + n);
        Eigen::VectorXd omega(dopt.plot_steps);
        for (Index k = 0; k < dopt.plot_steps; ++k) {
          omega(k) =
              center + (double(k) - (double(dopt.plot_steps - 1) / 2.0)) *
                           dopt.plot_spacing;
        }
        curves.row(n) = sigma.CalcCorrelationDiagElements(n, omega)
                            .transpose()
                            .cast<float>();
      }
    }

    Eigen::Matrix<Index, Eigen::Dynamic, 1> levels(qptotal_);
    Eigen::Matrix<Index, Eigen::Dynamic, 1> competing(qptotal_);
    Eigen::VectorXd omega_alt = Eigen::VectorXd::Zero(qptotal_);
    Eigen::VectorXd Z_alt = Eigen::VectorXd::Zero(qptotal_);
    const auto& roots = competing_roots_[si];
    for (Index n = 0; n < qptotal_; n++) {
      levels(n) = n + opt_.qpmin;
      competing(n) = 0;
      if (n < Index(roots.size())) {
        competing(n) = roots[std::size_t(n)].competing ? 1 : 0;
        omega_alt(n) = roots[std::size_t(n)].omega_alt;
        Z_alt(n) = roots[std::size_t(n)].Z_alt;
      }
    }
    const Eigen::MatrixXd Hqp =
        (spin == Spin::Alpha) ? getHQPAlpha() : getHQPBeta();
    const Eigen::VectorXd e_qp =
        (spin == Spin::Alpha) ? getGWAResultsAlpha() : getGWAResultsBeta();
    CheckpointWriter w =
        cpf.getWriter((spin == Spin::Alpha) ? "/sigma_alpha" : "/sigma_beta");
    w(std::string(
          "As /sigma of the closed-shell dump, for one spin: Sigma_c,nn(w) = "
          "sum_p a_p Re[1/(w - z_p +- i eta)]; Hartree; levels = absolute MO "
          "indices qpmin..qpmax"),
      "description");
    w(std::string("2"), "format_version");
    w(std::string(SpinName(spin)), "spin");
    w(version, "xtp_version");
    w(opt_.sigma_integration, "sigma_integrator");
    w(gw_mode, "gw_mode");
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
    w(Eigen::VectorXd(dft), "e_dft_all");
    w(Eigen::VectorXd(dft.segment(opt_.qpmin, qptotal_)), "e_dft");
    w(Eigen::VectorXd(Vxc(spin).diagonal()), "vxc_diag");
    w(Eigen::VectorXd(SigmaX(spin).diagonal()), "sigma_x_diag");
    w(Eigen::VectorXd(SigmaReac(spin).diagonal()), "sigma_reac");
    w(Eigen::MatrixXd(Vxc(spin).topLeftCorner(nspec, nspec)), "vxc");
    w(Eigen::MatrixXd(SigmaX(spin).topLeftCorner(nspec, nspec)), "sigma_x");
    w(Eigen::MatrixXd(Hqp.topLeftCorner(nspec, nspec)), "Hqp");
    w(e_qp, "e_qp");
    w(qp_solution_[si], "qp_solution");
    w(sigma_c, "sigma_c");
    w(lv.dsigma, "dsigma_c");
    w(lv.d2sigma, "d2sigma_c");
    w(Z, "Z");
    w(lv.sigma_dft, "sigma_c_at_e_dft");
    w(competing, "competing_roots");
    w(omega_alt, "omega_alt");
    w(Z_alt, "Z_alt");
    w(rpa_solved_[si], "g_energies");
    w(grid.nu, "imag_nu");
    w(grid.nu_weights, "imag_weights");
    w(lv.imag_re, "sigma_c_imag_re");
    w(lv.imag_im, "sigma_c_imag_im");
    w(grid.bin_edges, "spectral_bin_edges");
    w(lv.spectral, "spectral_weights");
    w(lv.weight_below, "spectral_weight_below");
    w(lv.weight_above, "spectral_weight_above");
    w(lv.weight_total, "pole_weight_total");
    w(lv.first_moment, "pole_first_moment");
    if (dopt.plot_steps > 0) {
      w(dopt.plot_steps, "curve_steps");
      w(dopt.plot_spacing, "curve_spacing");
      w(curves, "sigma_c_curves");
    }
  }
  XTP_LOG(Log::error, log_)
      << TimeStamp()
      << " Sigma dump: max |Sigma_c(pole sum) - Sigma_c| at the QP solution = "
      << max_dev_all << " Ha" << std::flush;
  // one screening for both spins
  const Sigma_base::ScreeningData scr = sigma_alpha_->ScreeningDump(nu);
  {
    CheckpointWriter w = cpf.getWriter("/screening");
    w(std::string(
          "W_c = W - v (spin summed) in modes s (omegas) and in the "
          "plasmon-pole frame i (eigenvectors of eps^-1(0)): eps^-1_ii(i nu) "
          "- 1 = -sum_s a_is Omega_s/(nu^2 + Omega_s^2); frame_moments(i,k) "
          "= sum_s a_is Omega_s^(k-1); frame_weights = -(eps^-1(0) - 1)_ii; "
          "w_energies: alpha then beta RPA energies"),
      "description");
    w(scr.omegas, "omegas");
    w(Eigen::VectorXf(scr.strength.cast<float>()), "strength");
    w(scr.frame_weights, "frame_weights");
    w(scr.frame_moments, "frame_moments");
    w(Eigen::MatrixXf(scr.frame_eps_inv_imag.cast<float>()),
      "frame_eps_inv_imag");
    w(scr.energies, "w_energies");
    w(nu, "imag_nu");
  }
  rpa_.setRPAInputEnergies(saved_alpha, saved_beta);
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Sigma dump (UKS): up to " << nspec_report << " of "
      << qptotal_ << " levels with spectra, " << scr.omegas.size()
      << " screening modes, "
      << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
             .count()
      << " s" << std::flush;
}

// ---------------------------------------------------------------------------
// QSGW for UKS (see GW::CalculateQSGW for the closed-shell original)
// ---------------------------------------------------------------------------

void GW_UKS::BuildScreening() {
  if (opt_.sigma_integration == "ppm") {
    ppm_.PPM_construct_parameters(rpa_);
  }
  sigma_alpha_->PrepareScreening();
  sigma_beta_->PrepareScreening();
}

// k = K (d_alpha + d_beta) in the current frame, K = 1 + R (screened) or the
// bare 1, both given in the fill-time frame. The two spin tensors must be in
// the same auxiliary frame (they are filled, dressed and rotated together).
Eigen::VectorXd GW_UKS::HartreeKernelDensity(bool screened) const {
  const Eigen::MatrixXd& Fa = Mmn_.alpha.AuxFrame();
  const Eigen::MatrixXd& Fb = Mmn_.beta.AuxFrame();
  if (Fa.rows() != Fb.rows() || Fa.cols() != Fb.cols() ||
      (Fa.size() > 0 && !Fa.isApprox(Fb, 1e-12))) {
    throw std::runtime_error(
        "GW_UKS::CalculateQSGW: alpha and beta integrals are in different "
        "auxiliary frames");
  }
  Eigen::VectorXd d =
      sigma_alpha_->OccupiedDensity() + sigma_beta_->OccupiedDensity();
  const Index n = Mmn_.alpha.auxsize();
  if (screened) {
    return Mmn_.alpha.ToCurrentAuxFrame(Eigen::MatrixXd::Identity(n, n) +
                                        reaction_field_) *
           d;
  }
  if (!Mmn_.alpha.AuxFrameIsOrthogonal()) {
    return Mmn_.alpha.ToCurrentAuxFrame(Eigen::MatrixXd::Identity(n, n)) * d;
  }
  return d;
}

void GW_UKS::CalculateQSGW() {
  if (std::getenv("VOTCA_XTP_QSGW_RESPONSE"))
    throw std::runtime_error("Experimental QSGW response requires RKS");
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Starting UKS QSGW self-consistency loop"
      << std::flush;
  if (opt_.sigma_integration == "cda") {
    throw std::runtime_error(
        "GW_UKS::CalculateQSGW: QSGW is not supported with sigma_integrator "
        "cda (see GW::CalculateQSGW); use ppm or exact.");
  }
  const std::array<Spin, 2> spins{Spin::Alpha, Spin::Beta};
  std::array<Eigen::VectorXd, 2> e_seed{getGWAResultsAlpha(),
                                        getGWAResultsBeta()};
  qsgw_seed_energies_[0] = e_seed[0];
  qsgw_seed_energies_[1] = e_seed[1];

  // virtual-level threshold, per spin; the window is the smaller one
  Index qsgw_qpmax = opt_.qpmax;
  for (Spin spin : spins) {
    const std::size_t si = (spin == Spin::Alpha) ? 0 : 1;
    const Index lumo_local = Homo(spin) - opt_.qpmin + 1;
    for (Index n = lumo_local; n < qptotal_; n++) {
      const double corr =
          std::abs(e_seed[si](n) - DftEnergies(spin)(opt_.qpmin + n));
      if (corr > opt_.qsgw_max_virt_correction) {
        if (opt_.qpmin + n - 1 < qsgw_qpmax) {
          qsgw_qpmax = opt_.qpmin + n - 1;
          XTP_LOG(Log::error, log_)
              << TimeStamp() << "  QSGW virtual threshold: " << SpinName(spin)
              << " level " << (opt_.qpmin + n)
              << " correction = " << corr * tools::conv::hrt2ev
              << " eV exceeds "
              << opt_.qsgw_max_virt_correction * tools::conv::hrt2ev
              << " eV. Trimming QSGW window to [" << opt_.qpmin << ","
              << qsgw_qpmax << "]." << std::flush;
        }
        break;
      }
    }
  }
  if (qsgw_qpmax == opt_.qpmax) {
    XTP_LOG(Log::error, log_)
        << TimeStamp() << "  QSGW virtual threshold: all corrections within "
        << opt_.qsgw_max_virt_correction * tools::conv::hrt2ev
        << " eV in both spins. Using full window [" << opt_.qpmin << ","
        << qsgw_qpmax << "]." << std::flush;
  }
  if (qsgw_qpmax <= std::max(opt_.homo_alpha, opt_.homo_beta)) {
    throw std::runtime_error(
        "GW_UKS::CalculateQSGW: the trimmed QSGW window holds no virtual "
        "level of one spin; raise gw.qsgw_max_virt_correction");
  }
  const Index nq = qsgw_qpmax - opt_.qpmin + 1;
  const bool window_trimmed = (qsgw_qpmax < opt_.qpmax);
  // Separate active subspaces and frozen operators. Both spin densities
  // still enter the same Hartree and screened Coulomb interaction.
  std::array<Index, 2> active{};
  const bool all_pairs = std::getenv("VOTCA_XTP_QSGW_DOWNFOLD_ALL") != nullptr;
  if (const char* window = std::getenv("VOTCA_XTP_QSGW_DOWNFOLD_EV")) {
    char* end = nullptr;
    const double width = std::strtod(window, &end);
    if (*end || window_trimmed || opt_.qpmax != opt_.rpamax ||
        opt_.qsgw_regularization != "srg" || opt_.qsgw_mapping != "ksf1" ||
        opt_.sigma_integration != "prpa" ||
        opt_.qsgw_convergence != "energies" || !opt_.qsgw_hartree_update ||
        reaction_field_.size() || std::getenv("VOTCA_XTP_QSGW_DOWNFOLD_START")) {
      throw std::runtime_error(
          "UKS downfolding requires full virtual space, isolated PRPA SRG "
          "KSF1, Hartree update and energy convergence. A restricted "
          "Hamiltonian restart cannot be used for two spin channels.");
    }
    for (std::size_t si = 0; si < 2; ++si) {
      const auto spin = spins[si];
      active[si] = QSGWDownfold::ActiveSize(
          DftEnergies(spin).segment(opt_.qpmin, nq),
          Homo(spin) - opt_.qpmin + 1, width / tools::conv::hrt2ev);
    }
    XTP_LOG(Log::error, log_)
        << " Experimental UKS frozen-block QSGW: active alpha " << active[0]
        << ", beta " << active[1] << " of " << nq << ", all pairs "
        << all_pairs << ". Residual refers to approximate map." << std::flush;
  }
  std::array<QSGWDownfold, 2> folds{QSGWDownfold(active[0], all_pairs),
                                   QSGWDownfold(active[1], all_pairs)};
  if (window_trimmed) {
    ConfigureSigma(qsgw_qpmax);
  }
  XTP_LOG(Log::error, log_) << TimeStamp() << "  QSGW mapping: "
                            << opt_.qsgw_mapping << std::flush;
  if (opt_.qsgw_regularization == "srg") {
    citations::Cite("Marie:2023");
    XTP_LOG(Log::error, log_)
        << TimeStamp()
        << "  QSGW static self-energy: SRG regularization (Marie and Loos), "
           "s = "
        << opt_.qsgw_srg_s << " Ha^-2" << std::flush;
  }

  std::array<Eigen::VectorXd, 2> e_qp{e_seed[0].head(nq), e_seed[1].head(nq)};
  if (opt_.qsgw_seed == "ks") {
    // KS Green's function as the start (the seed run only set the trim)
    e_qp[0] = dft_energies_alpha_.segment(opt_.qpmin, nq);
    e_qp[1] = dft_energies_beta_.segment(opt_.qpmin, nq);
    XTP_LOG(Log::error, log_)
        << TimeStamp() << "  QSGW starts from the KS energies (qsgw_seed ks)"
        << std::flush;
  }
  std::array<Eigen::MatrixXd, 2> U{Eigen::MatrixXd::Identity(nq, nq),
                                   Eigen::MatrixXd::Identity(nq, nq)};

  // H0 = diag(e_DFT) - V_xc in the DFT-MO basis of the window, per spin
  std::array<Eigen::MatrixXd, 2> H0;
  for (Spin spin : spins) {
    const std::size_t si = (spin == Spin::Alpha) ? 0 : 1;
    H0[si] = -Vxc(spin).topLeftCorner(nq, nq);
    H0[si].diagonal() += DftEnergies(spin).segment(opt_.qpmin, nq);
  }

  // snapshots of the integrals (all slices, both spins) and their frames,
  // dressed for the correlation as in CalculateGWPerturbation
  DressForEnvironment();
  std::array<TCMatrix_gwbse*, 2> M{&Mmn_.alpha, &Mmn_.beta};
  std::array<std::vector<Eigen::MatrixXd>, 2> M_orig;
  std::array<Eigen::MatrixXd, 2> frame_orig;
  for (std::size_t si = 0; si < 2; ++si) {
    M_orig[si].resize(std::size_t(M[si]->msize()));
    for (Index m = 0; m < M[si]->msize(); ++m) {
      M_orig[si][std::size_t(m)] = (*M[si])[m];
    }
    frame_orig[si] = M[si]->AuxFrame();
  }
  auto core_x = [&](std::size_t si) -> Eigen::MatrixXd {
    const Eigen::MatrixXd& X =
        (si == 0) ? core_exchange_alpha_ : core_exchange_beta_;
    return (X.size() > 0) ? Eigen::MatrixXd(X.topLeftCorner(nq, nq))
                          : Eigen::MatrixXd::Zero(nq, nq);
  };

  // hybrid start: remove ScaHFX K[DFT] once (see GW::CalculateQSGW)
  if (opt_.ScaHFX > 0.0) {
    H0[0] -= opt_.ScaHFX * (sigma_alpha_->CalcExchangeMatrix() + core_x(0));
    H0[1] -= opt_.ScaHFX * (sigma_beta_->CalcExchangeMatrix() + core_x(1));
    XTP_LOG(Log::error, log_)
        << TimeStamp() << "  QSGW from a hybrid start: removed " << opt_.ScaHFX
        << " x exchange of the DFT orbitals from H0 (both spins)" << std::flush;
    if (opt_.rpamin > 0 && core_exchange_alpha_.size() == 0) {
      XTP_LOG(Log::error, log_)
          << TimeStamp()
          << "  WARNING: QSGW from a hybrid start with a frozen core and "
             "core_exchange=false: the result depends on the starting "
             "functional. Use core_exchange=true."
          << std::flush;
    }
  }

  // Hartree update with the total density (alpha + beta): J0 of the DFT
  // orbitals, bare and (environment) screened
  const bool hartree_screened = opt_.qsgw_hartree_update &&
                                opt_.qsgw_hartree_screened &&
                                reaction_field_.size() > 0;
  std::array<Eigen::MatrixXd, 2> J0;
  std::array<Eigen::MatrixXd, 2> J0_bare;
  if (opt_.qsgw_hartree_update) {
    const Eigen::VectorXd k_bare = HartreeKernelDensity(false);
    const Eigen::VectorXd k =
        hartree_screened ? HartreeKernelDensity(true) : k_bare;
    J0_bare[0] = sigma_alpha_->CalcHartreeMatrix(k_bare);
    J0_bare[1] = sigma_beta_->CalcHartreeMatrix(k_bare);
    J0[0] = sigma_alpha_->CalcHartreeMatrix(k);
    J0[1] = sigma_beta_->CalcHartreeMatrix(k);
    if (reaction_field_.size() > 0) {
      XTP_LOG(Log::error, log_)
          << TimeStamp() << "  QSGW Hartree update with "
          << (hartree_screened ? "u = v + v_reac (screened)"
                               : "the bare v (environment does not follow)")
          << std::flush;
    }
  }

  Anderson mixer;
  mixer.Configure(opt_.gw_mixing_order, opt_.gw_mixing_alpha);
  XTP_LOG(Log::error, log_)
      << TimeStamp()
      << "  QSGW mixer (both spins): order=" << opt_.gw_mixing_order
      << " alpha=" << opt_.gw_mixing_alpha << std::flush;
  rpa_.UpdateRPAInputEnergies(dft_energies_alpha_, dft_energies_beta_, e_qp[0],
                              e_qp[1], opt_.qpmin);

  const Index nflat = nq * nq;
  using ES = Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd>;
  auto diagonalise = [&](const Eigen::VectorXd& S, Index iter) {
    std::array<ES, 2> es;
    for (std::size_t si = 0; si < 2; ++si) {
      const Eigen::MatrixXd H =
          H0[si] + Eigen::Map<const Eigen::MatrixXd>(
                       S.data() + Index(si) * nflat, nq, nq);
      es[si].compute(H);
      if (es[si].info() != Eigen::ComputationInfo::Success) {
        throw std::runtime_error(
            "GW_UKS::CalculateQSGW: diagonalisation of H_QSGW failed at "
            "iter " +
            std::to_string(iter));
      }
    }
    return es;
  };
  auto accept = [&](const std::array<ES, 2>& es) {
    for (std::size_t si = 0; si < 2; ++si) {
      e_qp[si] = es[si].eigenvalues();
      U[si] = es[si].eigenvectors();
    }
    rpa_.UpdateRPAInputEnergies(dft_energies_alpha_, dft_energies_beta_,
                                e_qp[0], e_qp[1], opt_.qpmin);
  };

  Eigen::VectorXd S_in;
  bool converged = false;
  SlopeTrace slopes;
  for (Index iter = 0; iter < opt_.qsgw_max_iterations; ++iter) {
    // integrals in the current QP orbitals of each spin
    for (std::size_t si = 0; si < 2; ++si) {
      for (Index m = 0; m < M[si]->msize(); ++m) {
        (*M[si])[m] = M_orig[si][std::size_t(m)];
      }
      M[si]->RestoreAuxFrame(frame_orig[si]);
      if (iter > 0) {
        M[si]->RotateOrbitals(U[si], opt_.qpmin, qsgw_qpmax);
      }
    }
    // the integrals changed: no cached RPA pair solution
    rpa_.setRPAInputEnergies(rpa_.getRPAInputEnergiesAlpha(),
                             rpa_.getRPAInputEnergiesBeta());

    std::array<Eigen::MatrixXd, 2> sigma_reac;
    if (reaction_field_.size() > 0) {
      sigma_reac[0] = sigma_alpha_->CalcReactionFieldMatrix(reaction_field_);
      sigma_reac[1] = sigma_beta_->CalcReactionFieldMatrix(reaction_field_);
    }
    BuildScreening();

    Eigen::VectorXd S_out(2 * nflat);
    double dj_max = 0.0;
    std::array<Eigen::MatrixXd, 2> dJ;
    if (opt_.qsgw_hartree_update) {
      const Eigen::VectorXd k_bare = HartreeKernelDensity(false);
      const Eigen::VectorXd k =
          hartree_screened ? HartreeKernelDensity(true) : k_bare;
      for (std::size_t si = 0; si < 2; ++si) {
        const Sigma_base_UKS& sg = (si == 0) ? *sigma_alpha_ : *sigma_beta_;
        const Eigen::MatrixXd dJ_bare =
            U[si] * sg.CalcHartreeMatrix(k_bare) * U[si].transpose() -
            J0_bare[si];
        dj_max = std::max(dj_max, dJ_bare.cwiseAbs().maxCoeff());
        dJ[si] = hartree_screened
                     ? Eigen::MatrixXd(U[si] * sg.CalcHartreeMatrix(k) *
                                           U[si].transpose() -
                                       J0[si])
                     : dJ_bare;
      }
    }
    for (std::size_t si = 0; si < 2; ++si) {
      Sigma_base_UKS& sg = (si == 0) ? *sigma_alpha_ : *sigma_beta_;
      // exchange of the current orbitals; frozen core: U^T X U
      Eigen::MatrixXd Sx = sg.CalcExchangeMatrix();
      const Eigen::MatrixXd X = core_x(si);
      Sx += U[si].transpose() * X * U[si];
      ((si == 0) ? Sigma_x_alpha_ : Sigma_x_beta_) = Sx;
      const Index homo = si == 0 ? opt_.homo_alpha : opt_.homo_beta;
      auto& fold = folds[si];
      Eigen::MatrixXd tilde = Sx;
      if (fold.Enabled()) {
        tilde += fold.Correlation(sg, e_qp[si], U[si], opt_.qsgw_srg_s);
      } else {
        tilde += QSGWStaticCorrelation(
            sg, e_qp[si], homo - opt_.qpmin + 1, opt_.qsgw_mapping,
            opt_.qsgw_regularization, opt_.qsgw_srg_s);
      }
      if (slopes) {
        slopes.Write(sg, e_qp[si], opt_, iter, si == 0 ? "A" : "B", homo);
      }
      if (sigma_reac[si].size() > 0) {
        tilde += sigma_reac[si];
      }
      tilde = U[si] * tilde * U[si].transpose();
      if (opt_.qsgw_hartree_update) {
        tilde += dJ[si];
      }
      if (fold.Enabled()) {
        tilde = fold.Reconstruct(H0[si] + tilde) - H0[si];
        XTP_LOG(Log::error, log_)
            << " " << SpinName(spins[si]) << " " << fold.RotationReport()
            << " Downfold SRG pairs " << fold.Pairs() << " of "
            << nq * (nq + 1) / 2 << std::flush;
      }
      S_out.segment(Index(si) * nflat, nflat) =
          Eigen::Map<const Eigen::VectorXd>(tilde.data(), nflat);
    }
    if (opt_.qsgw_hartree_update) {
      XTP_LOG(Log::info, log_) << TimeStamp() << "  QSGW iter " << iter
                               << (boost::format("  max|dJ| %1$.4f eV") %
                                   (dj_max * tools::conv::hrt2ev))
                                      .str()
                               << std::flush;
    }

    Eigen::VectorXd S_next;
    double residual = std::numeric_limits<double>::infinity();
    if (iter == 0) {
      S_next = S_out;
    } else {
      residual = (S_out - S_in).cwiseAbs().maxCoeff();
      mixer.UpdateInput(S_in);
      mixer.UpdateOutput(S_out);
      S_next = mixer.MixHistory();
    }
    const std::array<ES, 2> es = diagonalise(S_next, iter);
    const double diff_max =
        std::max((es[0].eigenvalues() - e_qp[0]).cwiseAbs().maxCoeff(),
                 (es[1].eigenvalues() - e_qp[1]).cwiseAbs().maxCoeff());
    // Kaplan's Delta per spin, the larger of the two
    const double delta_g = std::max(
        QSGWGreensFunctionChange(es[0].eigenvalues(), e_qp[0],
                                 opt_.homo_alpha - opt_.qpmin + 1, opt_.eta),
        QSGWGreensFunctionChange(es[1].eigenvalues(), e_qp[1],
                                 opt_.homo_beta - opt_.qpmin + 1, opt_.eta));
    XTP_LOG(Log::error, log_)
        << TimeStamp() << "  QSGW iter " << iter
        << "  max|dE_QP| = " << diff_max * tools::conv::hrt2ev
        << " eV  max|Sigma_out - Sigma_in| = " << residual * tools::conv::hrt2ev
        << " eV  dG(0) = " << delta_g << std::flush;
    const bool done =
        (opt_.qsgw_convergence == "greens_function")
            ? (iter > 0 && delta_g < opt_.qsgw_g_limit)
            : (residual < opt_.qsgw_sc_limit && diff_max < opt_.qsgw_sc_limit);
    if (done) {
      XTP_LOG(Log::error, log_) << TimeStamp() << "  QSGW converged in "
                                << iter + 1 << " iterations." << std::flush;
      converged = true;
      accept(diagonalise(S_out, iter));
      break;
    }
    S_in = S_next;
    accept(es);
  }
  if (!converged) {
    XTP_LOG(Log::error, log_)
        << TimeStamp() << "  WARNING: QSGW did not converge in "
        << opt_.qsgw_max_iterations << " iterations. Inspect results carefully."
        << std::flush;
  }

  // full window: QSGW energies in [qpmin, qsgw_qpmax], the seed above;
  // rotations padded with the identity
  for (std::size_t si = 0; si < 2; ++si) {
    Eigen::VectorXd e = e_seed[si];
    e.head(nq) = e_qp[si];
    qsgw_final_energies_[si] = e;
    qsgw_rotation_[si] = Eigen::MatrixXd::Identity(qptotal_, qptotal_);
    qsgw_rotation_[si].topLeftCorner(nq, nq) = U[si];
  }
  rpa_.UpdateRPAInputEnergies(dft_energies_alpha_, dft_energies_beta_,
                              qsgw_final_energies_[0], qsgw_final_energies_[1],
                              opt_.qpmin);
  if (window_trimmed) {
    XTP_LOG(Log::error, log_)
        << TimeStamp() << "  QSGW: levels [" << qsgw_qpmax + 1 << ","
        << opt_.qpmax << "] keep their perturbative seed energies"
        << std::flush;
    ConfigureSigma(opt_.qpmax);
    for (Eigen::MatrixXd* m :
         {&Sigma_x_alpha_, &Sigma_x_beta_, &Sigma_c_alpha_, &Sigma_c_beta_}) {
      *m = Eigen::MatrixXd::Zero(qptotal_, qptotal_);
    }
  }
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " UKS QSGW loop complete." << std::flush;
}

void GW_UKS::PrintQSGW(const std::string& seed_label, double threshold) const {
  for (Spin spin : {Spin::Alpha, Spin::Beta}) {
    const std::size_t si = (spin == Spin::Alpha) ? 0 : 1;
    if (qsgw_final_energies_[si].size() == 0) {
      return;
    }
    XTP_LOG(Log::error, log_)
        << (boost::format("  ====== %1% QSGW quasiparticle energies (Hartree) "
                          "and dominant KS contributions ======") %
            SpinName(spin))
               .str()
        << std::flush;
    const Eigen::MatrixXd& Us = qsgw_rotation_[si];
    for (Index n = 0; n < qptotal_; ++n) {
      std::vector<std::pair<double, Index>> contribs;
      for (Index m = 0; m < qptotal_; ++m) {
        const double w = Us(m, n) * Us(m, n);
        if (w >= threshold) {
          contribs.push_back({w, m + opt_.qpmin});
        }
      }
      std::sort(contribs.begin(), contribs.end(),
                [](const auto& a, const auto& b) { return a.first > b.first; });
      std::string line;
      for (const auto& [w, ks] : contribs) {
        line += (boost::format(" %1$5.1f%% KS_%2$d") % (100.0 * w) % ks).str();
      }
      XTP_LOG(Log::error, log_)
          << LevelLabel(spin, n + opt_.qpmin)
          << (boost::format(" = %1$4d %2$s = %3$+1.6f  QSGW = %4$+1.6f  |") %
              (n + opt_.qpmin) % seed_label % qsgw_seed_energies_[si](n) %
              qsgw_final_energies_[si](n))
                 .str()
          << line << std::flush;
    }
  }
}

}  // namespace xtp
}  // namespace votca
