/*
 *            Copyright 2009-2026 The VOTCA Development Team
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

#include <chrono>
#include <iostream>
#include <sstream>

#include <votca/tools/linalg.h>

#include "votca/xtp/IndexParser.h"
#include "votca/xtp/bse.h"
#include "votca/xtp/bse_fullsolver.h"
#include "votca/xtp/bse_initialization.h"
#include "votca/xtp/bse_operator_uks.h"
#include "votca/xtp/bse_screening_densities.h"
#include "votca/xtp/bse_uks.h"
#include "votca/xtp/bseoperator_btda.h"
#include "votca/xtp/davidsonsolver.h"
#include "votca/xtp/environmentscreening.h"
#include "votca/xtp/memorybudget.h"
#include "votca/xtp/mosymmetry.h"
#include "votca/xtp/nto.h"
#include "votca/xtp/populationanalysis.h"
#include "votca/xtp/rpa_uks.h"

using std::flush;

namespace {

template <class OP>
Eigen::VectorXd ExpValue(const Eigen::MatrixXd& state1, OP OPxstate2) {
  return state1.cwiseProduct(OPxstate2.eval()).colwise().sum().transpose();
}

Eigen::VectorXd ExpValue(const Eigen::MatrixXd& state1,
                         const Eigen::MatrixXd& OPxstate2) {
  return state1.cwiseProduct(OPxstate2).colwise().sum().transpose();
}

}  // namespace

namespace votca {
namespace xtp {

namespace {
double DavidsonToleranceValue(const std::string& tol) {
  if (tol == "loose") {
    return 1e-3;
  } else if (tol == "normal") {
    return 1e-4;
  } else if (tol == "strict") {
    return 1e-5;
  } else if (tol == "lapack") {
    return 1e-9;
  }
  throw std::runtime_error(tol + " is not a valid Davidson tolerance");
}
}  // namespace

void BSE_UKS::configure_with_precomputed_screening(
    const options& opt, Index homo_alpha, Index homo_beta,
    const Eigen::VectorXd& RPAInputEnergiesAlpha,
    const Eigen::VectorXd& RPAInputEnergiesBeta,
    const Eigen::MatrixXd& Hqp_alpha_in, const Eigen::MatrixXd& Hqp_beta_in,
    const Eigen::VectorXd& epsilon_0_inv,
    const Eigen::MatrixXd& epsilon_eigenvectors) {

  opt_ = opt;
  homo_alpha_ = homo_alpha;
  homo_beta_ = homo_beta;

  alpha_vtotal_ = homo_alpha_ - opt_.vmin + 1;
  alpha_ctotal_ = opt_.cmax - (homo_alpha_ + 1) + 1;
  alpha_size_ = alpha_vtotal_ * alpha_ctotal_;

  beta_vtotal_ = homo_beta_ - opt_.vmin + 1;
  beta_ctotal_ = opt_.cmax - (homo_beta_ + 1) + 1;
  beta_size_ = beta_vtotal_ * beta_ctotal_;

  if (opt_.use_Hqp_offdiag) {
    Hqp_alpha_ =
        AdjustHqpSize(Hqp_alpha_in, RPAInputEnergiesAlpha, homo_alpha_);
    Hqp_beta_ = AdjustHqpSize(Hqp_beta_in, RPAInputEnergiesBeta, homo_beta_);
  } else {
    Hqp_alpha_ = AdjustHqpSize(Hqp_alpha_in, RPAInputEnergiesAlpha, homo_alpha_)
                     .diagonal()
                     .asDiagonal();
    Hqp_beta_ = AdjustHqpSize(Hqp_beta_in, RPAInputEnergiesBeta, homo_beta_)
                    .diagonal()
                    .asDiagonal();
  }

  // the integrals in the eigenframe of the static screening (in place)
  ReleaseDirectCaches();
  Mmn_.alpha.MultiplyRightWithAuxMatrix(epsilon_eigenvectors);
  Mmn_.beta.MultiplyRightWithAuxMatrix(epsilon_eigenvectors);

  epsilon_0_inv_ = epsilon_0_inv;
}

void BSE_UKS::DecideDirectCaches(bool coupling) const {
  const double need_a = SymmetricTiles::Bytes(alpha_size_);
  const double need_b = SymmetricTiles::Bytes(beta_size_);
  double available = MemoryBudget::AvailableBytes();
  std::ostringstream msg;
  msg.precision(3);
  msg << " UKS BSE direct terms (lower triangles, alpha " << need_a * 1e-9
      << " GB, beta " << need_b * 1e-9 << " GB each):";
  auto decide = [&](std::shared_ptr<SymmetricTiles>& a,
                    std::shared_ptr<SymmetricTiles>& b, bool& decided,
                    const char* name) {
    if (decided) {
      msg << " " << name << (a ? " kept (reused)" : " not kept") << ";";
      return;
    }
    decided = true;
    if (need_a + need_b <= available) {
      a = std::make_shared<SymmetricTiles>();
      b = std::make_shared<SymmetricTiles>();
      available -= need_a + need_b;
      msg << " " << name << " kept;";
    } else {
      msg << " " << name << " not kept;";
    }
  };
  decide(direct_caches_.hd_alpha, direct_caches_.hd_beta,
         direct_caches_.hd_decided, "Hd");
  if (coupling) {
    decide(direct_caches_.hd2_alpha, direct_caches_.hd2_beta,
           direct_caches_.hd2_decided, "Hd2");
  }
  msg << " " << MemoryBudget::Describe();
  XTP_LOG(Log::error, log_) << TimeStamp() << msg.str() << flush;
}

Eigen::MatrixXd BSE_UKS::AdjustHqpSize(const Eigen::MatrixXd& Hqp,
                                       const Eigen::VectorXd& RPAInputEnergies,
                                       Index homo) const {
  Index bse_vtotal = homo - opt_.vmin + 1;
  Index bse_ctotal = opt_.cmax - (homo + 1) + 1;
  Index hqp_size = bse_vtotal + bse_ctotal;
  Index gwsize = opt_.qpmax - opt_.qpmin + 1;
  Index RPAoffset = opt_.vmin - opt_.rpamin;
  Eigen::MatrixXd Hqp_BSE = Eigen::MatrixXd::Zero(hqp_size, hqp_size);

  if (opt_.vmin >= opt_.qpmin) {
    Index start = opt_.vmin - opt_.qpmin;
    if (opt_.cmax <= opt_.qpmax) {
      Hqp_BSE = Hqp.block(start, start, hqp_size, hqp_size);
    } else {
      Index virtoffset = gwsize - start;
      Hqp_BSE.topLeftCorner(virtoffset, virtoffset) =
          Hqp.block(start, start, virtoffset, virtoffset);

      Index virt_extra = opt_.cmax - opt_.qpmax;
      Hqp_BSE.diagonal().tail(virt_extra) =
          RPAInputEnergies.segment(RPAoffset + virtoffset, virt_extra);
    }
  }

  if (opt_.vmin < opt_.qpmin) {
    Index occ_extra = opt_.qpmin - opt_.vmin;
    Hqp_BSE.diagonal().head(occ_extra) =
        RPAInputEnergies.segment(RPAoffset, occ_extra);

    Hqp_BSE.block(occ_extra, occ_extra, gwsize, gwsize) = Hqp;

    if (opt_.cmax > opt_.qpmax) {
      Index virtoffset = occ_extra + gwsize;
      Index virt_extra = opt_.cmax - opt_.qpmax;
      Hqp_BSE.diagonal().tail(virt_extra) =
          RPAInputEnergies.segment(RPAoffset + virtoffset, virt_extra);
    }
  }

  return Hqp_BSE;
}

template <typename BSE_OPERATOR>
void BSE_UKS::configureBSEOperator(BSE_OPERATOR& H) const {
  BSEOperatorUKS_Options opt;
  opt.homo_alpha = homo_alpha_;
  opt.homo_beta = homo_beta_;
  opt.rpamin = opt_.rpamin;
  opt.qpmin = opt_.qpmin;
  opt.vmin = opt_.vmin;
  opt.cmax = opt_.cmax;
  H.configure(opt);
}

template <typename BSE_OPERATOR>
BSE_UKS::ExpectationValues BSE_UKS::ExpectationValue_Operator(
    const Orbitals& orb, const BSE_OPERATOR& H) const {

  const tools::EigenSystem& BSECoefs = orb.BSEUKS();

  ExpectationValues expectation_values;

  const Eigen::MatrixXd temp = H * BSECoefs.eigenvectors();

  expectation_values.direct_term = ExpValue(BSECoefs.eigenvectors(), temp);

  if (!orb.getTDAApprox()) {
    expectation_values.direct_term +=
        ExpValue(BSECoefs.eigenvectors2(), H * BSECoefs.eigenvectors2());
    expectation_values.cross_term =
        2.0 * ExpValue(BSECoefs.eigenvectors2(), temp);
  } else {
    expectation_values.cross_term = Eigen::VectorXd::Zero(0);
  }

  return expectation_values;
}

template <typename BSE_OPERATOR>
BSE_UKS::ExpectationValues BSE_UKS::ExpectationValue_Operator_State(
    Index state, const Orbitals& orb, const BSE_OPERATOR& H) const {

  const tools::EigenSystem& BSECoefs = orb.BSEUKS();

  ExpectationValues expectation_values;

  const Eigen::MatrixXd Xstate = BSECoefs.eigenvectors().col(state);
  const Eigen::MatrixXd temp = H * Xstate;

  expectation_values.direct_term = ExpValue(Xstate, temp);

  if (!orb.getTDAApprox()) {
    const Eigen::MatrixXd Ystate = BSECoefs.eigenvectors2().col(state);
    expectation_values.direct_term += ExpValue(Ystate, H * Ystate);
    expectation_values.cross_term = 2.0 * ExpValue(Ystate, temp);
  } else {
    expectation_values.cross_term = Eigen::VectorXd::Zero(0);
  }

  return expectation_values;
}

tools::EigenSystem BSE_UKS::Solve_excitons_uks_TDA() const {
  DecideDirectCaches(false);
  ExcitonUKSOperator_TDA H(epsilon_0_inv_, Mmn_, Hqp_alpha_, Hqp_beta_);
  H.set_direct_caches(direct_caches_.hd_alpha, direct_caches_.hd_beta);
  BSEOperatorUKS_Options opt;
  opt.homo_alpha = homo_alpha_;
  opt.homo_beta = homo_beta_;
  opt.rpamin = opt_.rpamin;
  opt.qpmin = opt_.qpmin;
  opt.vmin = opt_.vmin;
  opt.cmax = opt_.cmax;
  H.configure(opt);

  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Setup combined UKS TDA Hamiltonian " << flush;
  if (xc_kernel_ != nullptr) {
    XCAugmentedOperator<ExcitonUKSOperator_TDA> Hxc(H, *xc_kernel_,
                                                    TDDFTKernel::Kind::UKS);
    return solve_hermitian(Hxc);
  }
  return solve_hermitian(H);
}

tools::EigenSystem BSE_UKS::Solve_excitons_uks_BTDA() const {
  DecideDirectCaches(true);
  ExcitonUKSOperator_TDA A(epsilon_0_inv_, Mmn_, Hqp_alpha_, Hqp_beta_);
  A.set_direct_caches(direct_caches_.hd_alpha, direct_caches_.hd_beta);
  ExcitonUKSOperator_BTDA_B B(epsilon_0_inv_, Mmn_, Hqp_alpha_, Hqp_beta_);
  B.set_direct_caches(direct_caches_.hd2_alpha, direct_caches_.hd2_beta);

  BSEOperatorUKS_Options opt;
  opt.homo_alpha = homo_alpha_;
  opt.homo_beta = homo_beta_;
  opt.rpamin = opt_.rpamin;
  opt.qpmin = opt_.qpmin;
  opt.vmin = opt_.vmin;
  opt.cmax = opt_.cmax;

  A.configure(opt);
  B.configure(opt);

  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Setup combined UKS full BSE exciton hamiltonian "
      << flush;
  auto solve = [&](const auto& Aop, const auto& Bop) -> tools::EigenSystem {
    // Small problems: dense solve of the Hermitian form
    //   C = (A-B)^1/2 (A+B) (A-B)^1/2,  C T = Omega^2 T,
    //   X+Y = Omega^-1/2 (A-B)^1/2 T,  X-Y = Omega^1/2 (A-B)^-1/2 T,
    // which gives X^T X - Y^T Y = 1 and orthogonal vectors within degenerate
    // roots (the iterative solver below needs a search space well below the
    // dimension). Falls through to the iterative solvers if A-B is not
    // positive definite.
    constexpr Index dense_threshold = 128;

    if (Aop.rows() <= dense_threshold) {
      std::chrono::time_point<std::chrono::system_clock> start =
          std::chrono::system_clock::now();
      const Eigen::MatrixXd Ad = Aop.dense_matrix();
      const Eigen::MatrixXd Bd = Bop.dense_matrix();
      const Eigen::MatrixXd AmB = 0.5 * (Ad - Bd + (Ad - Bd).transpose());
      const Eigen::MatrixXd ApB = 0.5 * (Ad + Bd + (Ad + Bd).transpose());
      Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es_amb(AmB);
      if (es_amb.info() == Eigen::Success &&
          es_amb.eigenvalues().minCoeff() > 0) {
        XTP_LOG(Log::error, log_)
            << TimeStamp()
            << " Using dense full UKS-BSE solve for small system (dim="
            << Aop.rows() << ")" << flush;
        const Eigen::MatrixXd root = es_amb.operatorSqrt();
        const Eigen::MatrixXd root_inv = es_amb.operatorInverseSqrt();
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(root * ApB * root);
        if (es.info() == Eigen::Success && es.eigenvalues().minCoeff() > 0) {
          const Index nroots = std::min<Index>(opt_.nmax, Aop.rows());
          tools::EigenSystem result;
          result.eigenvalues() = es.eigenvalues().head(nroots).cwiseSqrt();
          result.eigenvectors() = Eigen::MatrixXd::Zero(Aop.rows(), nroots);
          result.eigenvectors2() = Eigen::MatrixXd::Zero(Aop.rows(), nroots);
          for (Index i = 0; i < nroots; ++i) {
            const double omega = result.eigenvalues()(i);
            const Eigen::VectorXd t = es.eigenvectors().col(i);
            const Eigen::VectorXd XpY = root * t / std::sqrt(omega);
            const Eigen::VectorXd XmY = std::sqrt(omega) * (root_inv * t);
            Eigen::VectorXd X = 0.5 * (XpY + XmY);
            Eigen::VectorXd Y = 0.5 * (XpY - XmY);
            // deterministic phase: the largest |X_k| positive
            Eigen::Index imax = 0;
            X.cwiseAbs().maxCoeff(&imax);
            if (X(imax) < 0.0) {
              X *= -1.0;
              Y *= -1.0;
            }
            result.eigenvectors().col(i) = X;
            result.eigenvectors2().col(i) = Y;
          }
          std::chrono::duration<double> elapsed_time =
              std::chrono::system_clock::now() - start;
          XTP_LOG(Log::info, log_)
              << TimeStamp() << " Dense full UKS-BSE diagonalization done in "
              << elapsed_time.count() << " secs" << flush;
          return result;
        }
      }
      XTP_LOG(Log::error, log_)
          << TimeStamp()
          << " A-B or (A-B)^1/2 (A+B) (A-B)^1/2 not positive definite; "
             "iterative solver"
          << flush;
    }

    // Hermitian (A-B)(A+B) form for larger systems; the non-Hermitian
    // Davidson below if A-B or A+B is not positive definite.
    try {
      FullBSEDavidson::Options fopt;
      fopt.tolerance = DavidsonToleranceValue(opt_.davidson_tolerance);
      fopt.max_iterations = opt_.davidson_maxiter;
      fopt.max_subspace = 10 * opt_.nmax;
      FullBSEDavidson solver(log_, fopt);
      return solver.Solve(Aop, Bop, opt_.nmax);
    } catch (const std::runtime_error& error) {
      XTP_LOG(Log::error, log_)
          << TimeStamp() << " " << error.what()
          << "; using the non-Hermitian Davidson solver" << flush;
    }

    const Eigen::VectorXd adiag = Aop.diagonal();
    const Eigen::VectorXd bdiag = Bop.diagonal();
    Eigen::MatrixXd initial_guess =
        BuildFullBSEXRankedInitialGuess(adiag, bdiag, opt_.nmax);

    HamiltonianOperator<std::decay_t<decltype(Aop)>,
                        std::decay_t<decltype(Bop)>>
        Hop(Aop, Bop);

    DavidsonSolver DS(log_);
    DS.set_correction(opt_.davidson_correction);
    DS.set_tolerance(opt_.davidson_tolerance);
    DS.set_size_update(opt_.davidson_update);
    DS.set_iter_max(opt_.davidson_maxiter);
    DS.set_max_search_space(10 * opt_.nmax);
    DS.set_matrix_type("HAM");
    DS.solve(Hop, opt_.nmax, initial_guess);

    tools::EigenSystem result;
    result.eigenvalues() = DS.eigenvalues();

    Eigen::MatrixXd tmpX = DS.eigenvectors().topRows(Aop.rows());
    Eigen::MatrixXd tmpY = DS.eigenvectors().bottomRows(Bop.rows());

    if (const Index bad = NormalizeExcitationVectors(tmpX, tmpY); bad > 0) {
      XTP_LOG(Log::error, log_)
          << TimeStamp() << " WARNING: " << bad
          << " BSE root(s) without positive X^2 - Y^2 norm (not converged?)"
          << flush;
    }
    result.eigenvectors() = tmpX;
    result.eigenvectors2() = tmpY;

    return result;
  };
  if (xc_kernel_ != nullptr) {
    const XCAugmentedOperator<ExcitonUKSOperator_TDA> Axc(
        A, *xc_kernel_, TDDFTKernel::Kind::UKS);
    const XCAugmentedOperator<ExcitonUKSOperator_BTDA_B> Bxc(
        B, *xc_kernel_, TDDFTKernel::Kind::UKS);
    return solve(Axc, Bxc);
  }
  return solve(A, B);
}

void BSE_UKS::setReactionField(const Eigen::MatrixXd& R, bool include_kreac) {
  reaction_field_ = R;
  include_kreac_ = include_kreac;
  dressing_ = (R.size() > 0) ? EnvironmentScreening::DressingMatrix(R)
                             : Eigen::MatrixXd();
}

void BSE_UKS::MatchDressingToRoute() {
  if (reaction_field_.size() == 0) {
    return;
  }
  ReleaseDirectCaches();
  for (TCMatrix_gwbse* M : {&Mmn_.alpha, &Mmn_.beta}) {
    if (DressedRoute() && !M->Dressed()) {
      M->DressAuxIndex(dressing_);
    } else if (!DressedRoute() && M->Dressed()) {
      M->UndressAuxIndex();
    }
  }
}

SymmetricEigenSystem BSE_UKS::ScreenedInteraction(
    const Eigen::MatrixXd& epsilon, Index* n_negative) const {
  if (reaction_field_.size() > 0 && !include_kreac_) {
    // as BSE::ScreenedInteraction: diagonalize W_tot, not eps, so that
    // Kx = M U U^T M^T stays v
    if (n_negative != nullptr) {
      *n_negative = 0;
    }
    const Index n = epsilon.rows();
    const Eigen::MatrixXd I = Eigen::MatrixXd::Identity(n, n);
    const Eigen::MatrixXd u_inv =
        InverseSPD(I + Mmn_.alpha.ToCurrentAuxFrame(reaction_field_));
    Eigen::MatrixXd W = InverseSPD(u_inv + epsilon - I);
    W = 0.5 * (W + W.transpose()).eval();
    return SymmetricEigen(W);
  }
  return bse_screening::InverseDielectric(epsilon, n_negative);
}

Eigen::VectorXd BSE_UKS::ReactionFieldExchange(const tools::EigenSystem& es,
                                               bool tda) const {
  const Eigen::MatrixXd Rc = Mmn_.alpha.ToCurrentAuxFrame(reaction_field_);
  const Index vmin = opt_.vmin - opt_.rpamin;
  const Index nstates = es.eigenvalues().size();
  Eigen::VectorXd result = Eigen::VectorXd::Zero(nstates);
#pragma omp parallel for schedule(dynamic)
  for (Index s = 0; s < nstates; ++s) {
    Eigen::VectorXd coeffs = es.eigenvectors().col(s);
    if (!tda) {
      coeffs += es.eigenvectors2().col(s);
    }
    Eigen::VectorXd d = Eigen::VectorXd::Zero(Mmn_.alpha.auxsize());
    auto add = [&](const TCMatrix_gwbse& M, Index offset, Index vtotal,
                   Index ctotal, Index homo) {
      if (vtotal * ctotal == 0) {
        return;
      }
      const Eigen::Map<const Eigen::MatrixXd> mat(coeffs.data() + offset,
                                                  ctotal, vtotal);
      const Index cmin = homo + 1 - opt_.rpamin;
      for (Index v = 0; v < vtotal; ++v) {
        d += M[v + vmin].middleRows(cmin, ctotal).transpose() * mat.col(v);
      }
    };
    add(Mmn_.alpha, 0, alpha_vtotal_, alpha_ctotal_, homo_alpha_);
    add(Mmn_.beta, alpha_size_, beta_vtotal_, beta_ctotal_, homo_beta_);
    result(s) = d.dot(Rc * d);
  }
  return result;
}

void BSE_UKS::Solve_excitons_uks(Orbitals& orb) const {
  orb.setTDAApprox(opt_.useTDA);
  if (opt_.useTDA) {
    orb.BSEUKS() = Solve_excitons_uks_TDA();
  } else {
    orb.BSEUKS() = Solve_excitons_uks_BTDA();
  }
  orb.CalcCoupledTransition_Dipoles(QMStateType(QMStateType::ExcitonUKS));

  if (reaction_field_.size() > 0) {
    const Eigen::VectorXd kreac =
        ReactionFieldExchange(orb.BSEUKS(), opt_.useTDA);
    XTP_LOG(Log::error, log_)
        << TimeStamp() << " Environment K_reac (linear-response part), "
        << (include_kreac_ ? "included" : "NOT included, estimate only")
        << ", first order [eV]:" << flush;
    for (Index i = 0; i < kreac.size(); ++i) {
      XTP_LOG(Log::error, log_)
          << (boost::format("  XU = %1$4d Omega = %2$+1.4f eV  <K_reac> = "
                            "%3$+1.4f eV") %
              (i + 1) % (orb.BSEUKS().eigenvalues()(i) * tools::conv::hrt2ev) %
              (kreac(i) * tools::conv::hrt2ev))
                 .str()
          << flush;
    }
  }
}

template <typename BSE_OPERATOR>
tools::EigenSystem BSE_UKS::solve_hermitian(BSE_OPERATOR& h) const {
  std::chrono::time_point<std::chrono::system_clock> start =
      std::chrono::system_clock::now();

  tools::EigenSystem result;

  DavidsonSolver DS(log_);
  DS.set_correction(opt_.davidson_correction);
  DS.set_tolerance(opt_.davidson_tolerance);
  DS.set_size_update(opt_.davidson_update);
  DS.set_iter_max(opt_.davidson_maxiter);
  DS.set_max_search_space(10 * opt_.nmax);
  DS.solve(h, opt_.nmax);

  result.eigenvalues() = DS.eigenvalues();
  result.eigenvectors() = DS.eigenvectors();

  std::chrono::time_point<std::chrono::system_clock> end =
      std::chrono::system_clock::now();
  std::chrono::duration<double> elapsed_time = end - start;

  XTP_LOG(Log::info, log_) << TimeStamp() << " Diagonalization done in "
                           << elapsed_time.count() << " secs" << flush;

  return result;
}

void BSE_UKS::PrintWeightsUKS(const Eigen::VectorXd& weights) const {
  struct Contribution {
    double weight;
    bool is_alpha;
    Index v;
    Index c;
  };

  constexpr Index max_print = 8;

  double alpha_weight = weights.head(alpha_size_).sum();
  double beta_weight = weights.tail(beta_size_).sum();

  XTP_LOG(Log::error, log_)
      << boost::format(
             "           alpha-sector: %1$+6.2f%%   beta-sector: %2$+6.2f%%") %
             (100.0 * alpha_weight) % (100.0 * beta_weight)
      << flush;

  std::vector<Contribution> contributions;
  contributions.reserve(alpha_size_ + beta_size_);

  for (Index i = 0; i < alpha_size_; ++i) {
    if (std::abs(weights(i)) > opt_.min_print_weight) {
      contributions.push_back(
          {weights(i), true, i / alpha_ctotal_, i % alpha_ctotal_});
    }
  }

  for (Index i = 0; i < beta_size_; ++i) {
    const double w = weights(alpha_size_ + i);
    if (std::abs(w) > opt_.min_print_weight) {
      contributions.push_back({w, false, i / beta_ctotal_, i % beta_ctotal_});
    }
  }

  std::sort(contributions.begin(), contributions.end(),
            [](const Contribution& a, const Contribution& b) {
              return std::abs(a.weight) > std::abs(b.weight);
            });

  const Index nprint =
      std::min<Index>(max_print, static_cast<Index>(contributions.size()));

  for (Index i = 0; i < nprint; ++i) {
    const Contribution& c = contributions[i];

    if (c.is_alpha) {
      XTP_LOG(Log::error, log_)
          << boost::format(
                 "           [alpha] HOMO-%1$-3d -> LUMO+%2$-3d  : "
                 "%3$+6.2f%%") %
                 (homo_alpha_ - (opt_.vmin + c.v)) %
                 ((homo_alpha_ + 1 + c.c) - (homo_alpha_ + 1)) %
                 (100.0 * c.weight)
          << flush;
    } else {
      XTP_LOG(Log::error, log_)
          << boost::format(
                 "           [beta ] HOMO-%1$-3d -> LUMO+%2$-3d  : "
                 "%3$+6.2f%%") %
                 (homo_beta_ - (opt_.vmin + c.v)) %
                 ((homo_beta_ + 1 + c.c) - (homo_beta_ + 1)) %
                 (100.0 * c.weight)
          << flush;
    }
  }

  if (static_cast<Index>(contributions.size()) > nprint) {
    XTP_LOG(Log::error, log_)
        << boost::format(
               "           ... %1$d more contributions above threshold") %
               (static_cast<Index>(contributions.size()) - nprint)
        << flush;
  }
}

void BSE_UKS::Analyze_excitons_uks(
    std::vector<QMFragment<BSE_Population>> fragments,
    const Orbitals& orb) const {
  if (fragments.size() > 0) {
    // Loewdin hole and electron populations per fragment, from the
    // (alpha + beta) excited-state densities as for closed shells
    Lowdin low;
    low.CalcChargeperFragment(fragments, orb,
                              QMStateType(QMStateType::ExcitonUKS));
  }

  const tools::EigenSystem& es = orb.BSEUKS();
  const Eigen::VectorXd oscs =
      orb.Oscillatorstrengths(QMStateType(QMStateType::ExcitonUKS));
  // <FT>, <K_x>, <K_d> as in BSE::Analyze_eh_interaction; the direct terms
  // of the solve are reused if they were kept
  auto built = [](const std::shared_ptr<SymmetricTiles>& c) {
    return (c && c->built()) ? c : std::shared_ptr<SymmetricTiles>();
  };
  const bool full = !orb.getTDAApprox();
  Eigen::VectorXd ft, kx, kd;
  {
    QpUKSOperator hqp(epsilon_0_inv_, Mmn_, Hqp_alpha_, Hqp_beta_);
    configureBSEOperator(hqp);
    ft = ExpectationValue_Operator(orb, hqp).direct_term;
  }
  {
    HxUKSOperator hx(epsilon_0_inv_, Mmn_, Hqp_alpha_, Hqp_beta_);
    configureBSEOperator(hx);
    const ExpectationValues ev = ExpectationValue_Operator(orb, hx);
    kx = ev.direct_term;
    if (full) {
      kx += ev.cross_term;
    }
  }
  {
    HdUKSOperator hd(epsilon_0_inv_, Mmn_, Hqp_alpha_, Hqp_beta_);
    hd.set_direct_caches(built(direct_caches_.hd_alpha),
                         built(direct_caches_.hd_beta));
    configureBSEOperator(hd);
    kd = ExpectationValue_Operator(orb, hd).direct_term;
    if (full) {
      Hd2UKSOperator hd2(epsilon_0_inv_, Mmn_, Hqp_alpha_, Hqp_beta_);
      hd2.set_direct_caches(built(direct_caches_.hd2_alpha),
                            built(direct_caches_.hd2_beta));
      configureBSEOperator(hd2);
      // only the cross term 2 Y.Hd2.X
      kd += 2.0 * ExpValue(es.eigenvectors2(), hd2 * es.eigenvectors());
    }
  }

  // spin contamination: <S^2> of the reference and of each exciton
  const double s2_ground = orb.GroundStateSpinSquared();
  const Eigen::VectorXd s2 = orb.ExcitonUKSSpinSquared();
  {
    const double S = 0.5 * double(orb.getNumberOfAlphaElectrons() -
                                  orb.getNumberOfBetaElectrons());
    XTP_LOG(Log::error, log_)
        << boost::format(
               "  Reference%4$s <S^2> = %1$.4f (exact %2$.4f); exciton "
               "<S^2>%3$s") %
               s2_ground % (S * (S + 1.0)) %
               (orb.getTDAApprox()
                    ? ""
                    : " from the X part (full BSE, approximate)") %
               (orb.isQSGW() ? " (QSGW orbitals)" : "")
        << flush;
  }

  // symmetry labels in the abelian subgroup of the input frame
  std::string sym_group;
  const std::vector<std::string> sym = ExcitonSymmetryLabels(
      orb, QMStateType(QMStateType::ExcitonUKS), sym_group);
  XTP_LOG(Log::error, log_) << "  Symmetry labels: " << sym_group
                            << " (axes of the input frame)" << flush;

  if (orb.getTDAApprox()) {
    XTP_LOG(Log::error, log_)
        << "  ====== combined UKS TDA exciton energies (eV) ====== " << flush;
  } else {
    XTP_LOG(Log::error, log_)
        << "  ====== combined UKS full-BSE exciton energies (eV) ====== "
        << flush;
  }

  for (Index i = 0; i < std::min<Index>(opt_.nmax, es.eigenvalues().size());
       ++i) {
    XTP_LOG(Log::error, log_)
        << boost::format(
               "  XU%1$-4d %2$+1.6f  <S^2> = %3$.4f  <FT> = %4$+1.4f "
               "%7$s = %5$+1.4f <K_d> = %6$+1.4f  sym = %8$s") %
               (i + 1) % (es.eigenvalues()(i) * tools::conv::hrt2ev) % s2(i) %
               (ft(i) * tools::conv::hrt2ev) % (kx(i) * tools::conv::hrt2ev) %
               (kd(i) * tools::conv::hrt2ev) %
               (DressedRoute() ? "<K_x+K_reac>" : "<K_x>") %
               (i < Index(sym.size()) ? sym[i] : std::string("?"))
        << flush;

    const Eigen::Vector3d& trdip = orb.TransitionDipoles()[i];
    const double osc = (i < oscs.size()) ? oscs(i) : 0.0;

    XTP_LOG(Log::error, log_)
        << boost::format(
               "           TrDipole length gauge[e*bohr]  dx = %1$+1.4f dy = "
               "%2$+1.4f dz = %3$+1.4f |d|^2 = %4$+1.4f f = %5$+1.4f") %
               trdip[0] % trdip[1] % trdip[2] % (trdip.squaredNorm()) % osc
        << flush;

    Eigen::VectorXd weights = es.eigenvectors().col(i).cwiseAbs2();
    if (!orb.getTDAApprox()) {
      weights -= es.eigenvectors2().col(i).cwiseAbs2();
    }

    PrintWeightsUKS(weights);
    XTP_LOG(Log::error, log_)
        << "           NTO weights: "
        << NTOSummary(
               {ChannelNTOWeights(es.eigenvectors().col(i).head(alpha_size_),
                                  alpha_vtotal_, alpha_ctotal_, "alpha"),
                ChannelNTOWeights(
                    es.eigenvectors().col(i).segment(alpha_size_, beta_size_),
                    beta_vtotal_, beta_ctotal_, "beta")})
        << flush;
    for (const QMFragment<BSE_Population>& frag : fragments) {
      const double dq = frag.value().H[i] + frag.value().E[i];
      XTP_LOG(Log::error, log_)
          << boost::format(
                 "           Fragment %1$4d -- hole: %2$5.1f%%  electron: "
                 "%3$5.1f%%  dQ: %4$+5.2f  Qeff: %5$+5.2f") %
                 int(frag.getId()) % (100.0 * frag.value().H[i]) %
                 (-100.0 * frag.value().E[i]) % dq % (dq + frag.value().Gs)
          << flush;
    }
  }
}

// Perturbative dynamical screening, as BSE::Perturbative_DynamicalScreening:
// the integrals stay in the frame of the static screening, where
// W(0) = diag(epsilon_0_inv_). The screened direct terms act within each
// spin block, so per state the matrices G (DirectTermDensity,
// CouplingTermDensity) are summed over the two spins; W(w) at the next
// frequency then costs one (spin-summed) dielectric matrix and its
// eigenvectors, no pass over the BSE Hamiltonian and no rotation.
void BSE_UKS::Perturbative_DynamicalScreening(Orbitals& orb) {
  ReleaseDirectCaches();
  const tools::EigenSystem& BSECoefs = orb.BSEUKS();
  const Eigen::VectorXd& BSEenergies = BSECoefs.eigenvalues();
  const bool full = !orb.getTDAApprox();
  const double bytes = BSE::StateMatrixMemory();

  // the spin blocks as windows of the alpha and beta integrals
  const BSEWindow wa{opt_.vmin - opt_.rpamin, homo_alpha_ + 1 - opt_.rpamin,
                     alpha_vtotal_, alpha_ctotal_};
  const BSEWindow wb{opt_.vmin - opt_.rpamin, homo_beta_ + 1 - opt_.rpamin,
                     beta_vtotal_, beta_ctotal_};

  // the dielectric matrix at frequency w, spin summed, in the current frame
  RPA_UKS rpa(log_, Mmn_);
  rpa.configure(homo_alpha_, homo_beta_, opt_.rpamin, opt_.rpamax);
  rpa.setRPAInputEnergies(orb.RPAInputEnergiesAlpha(),
                          orb.RPAInputEnergiesBeta());

  Eigen::VectorXd BSEenergies_dynamic = BSEenergies;
  // states whose last W(Omega) dropped negative eigenvalues of epsilon
  std::vector<Index> above_pole;
  Index n_negative = 0;

  for (Index i_exc = 0; i_exc < BSEenergies.size(); ++i_exc) {
    XTP_LOG(Log::info, log_)
        << "Dynamical Screening UKS BSE, Excitation " << i_exc << " static "
        << BSEenergies(i_exc) << flush;

    const Eigen::VectorXd Xa =
        BSECoefs.eigenvectors().col(i_exc).head(alpha_size_);
    const Eigen::VectorXd Xb =
        BSECoefs.eigenvectors().col(i_exc).segment(alpha_size_, beta_size_);
    Eigen::VectorXd Ya, Yb;
    std::vector<std::pair<const Eigen::VectorXd*, const Eigen::VectorXd*>>
        pairs_a{{&Xa, &Xa}}, pairs_b{{&Xb, &Xb}};
    if (full) {
      Ya = BSECoefs.eigenvectors2().col(i_exc).head(alpha_size_);
      Yb = BSECoefs.eigenvectors2().col(i_exc).segment(alpha_size_, beta_size_);
      pairs_a.emplace_back(&Ya, &Ya);
      pairs_b.emplace_back(&Yb, &Yb);
    }
    Eigen::MatrixXd Gd =
        bse_screening::DirectTermDensity(Mmn_.alpha, wa, pairs_a, bytes);
    if (beta_size_ > 0) {
      Gd += bse_screening::DirectTermDensity(Mmn_.beta, wb, pairs_b, bytes);
    }
    Eigen::MatrixXd G2;
    if (full) {
      G2 = bse_screening::CouplingTermDensity(Mmn_.alpha, wa, Ya, Xa, bytes);
      if (beta_size_ > 0) {
        G2 += bse_screening::CouplingTermDensity(Mmn_.beta, wb, Yb, Xb, bytes);
      }
    }
    // screened direct contribution for W(w), or for the static W(0)
    auto Hd = [&](const SymmetricEigenSystem* W) {
      double value = (W != nullptr) ? bse_screening::ContractScreened(*W, Gd)
                                    : epsilon_0_inv_.dot(Gd.diagonal());
      if (full) {
        value += 2 * ((W != nullptr) ? bse_screening::ContractScreened(*W, G2)
                                     : epsilon_0_inv_.dot(G2.diagonal()));
      }
      return -value;
    };
    const double Hd_static_contribution = Hd(nullptr);

    for (Index iter = 0; iter < opt_.max_dyn_iter; ++iter) {
      const double old_energy = BSEenergies_dynamic(i_exc);
      const SymmetricEigenSystem W =
          ScreenedInteraction(rpa.calculate_epsilon_r(old_energy), &n_negative);
      BSEenergies_dynamic(i_exc) =
          BSEenergies(i_exc) + Hd_static_contribution - Hd(&W);

      XTP_LOG(Log::info, log_) << "Dynamical Screening UKS BSE, excitation "
                               << i_exc << " iteration " << iter << " dynamic "
                               << BSEenergies_dynamic(i_exc) << flush;

      if (std::abs(BSEenergies_dynamic(i_exc) - old_energy) <
          opt_.dyn_tolerance) {
        break;
      }
    }
    if (n_negative > 0) {
      above_pole.push_back(i_exc + 1);
    }
  }
  if (!above_pole.empty()) {
    IndexParser rp;
    XTP_LOG(Log::error, log_)
        << TimeStamp() << " Warning: dynamical screening of UKS excitons "
        << rp.CreateIndexString(above_pole)
        << " is unreliable: epsilon(Omega) has negative eigenvalues (Omega "
           "above the first RPA pole), which W(Omega) leaves out"
        << flush;
  }

  orb.BSEUKS_dynamic() = BSEenergies_dynamic;

  const double hrt2ev = tools::conv::hrt2ev;
  const bool has_dipoles = orb.hasTransitionDipoles();

  Eigen::VectorXd oscs = Eigen::VectorXd::Zero(0);
  if (has_dipoles) {
    oscs = orb.Oscillatorstrengths(QMStateType(QMStateType::ExcitonUKS));
  }

  if (orb.getTDAApprox()) {
    XTP_LOG(Log::error, log_)
        << "  ====== combined UKS TDA exciton energies with perturbative "
           "dynamical screening (eV) ====== "
        << flush;
  } else {
    XTP_LOG(Log::error, log_)
        << "  ====== combined UKS full-BSE exciton energies with perturbative "
           "dynamical screening (eV) ====== "
        << flush;
  }

  const Index nprint = std::min<Index>(opt_.nmax, BSEenergies_dynamic.size());

  for (Index i = 0; i < nprint; ++i) {
    double osc = 0.0;
    if (has_dipoles && i < oscs.size()) {
      osc = oscs(i) * BSEenergies_dynamic(i) / BSEenergies(i);
    }

    XTP_LOG(Log::error, log_)
        << boost::format(
               "  XU(dynamic) = %1$4d Omega = %2$+1.12f eV  lambda = %3$+3.2f "
               "nm"
               " f = %4$+1.4f") %
               (i + 1) % (hrt2ev * BSEenergies_dynamic(i)) %
               (1240.0 / (hrt2ev * BSEenergies_dynamic(i))) % osc
        << flush;
  }
}

template tools::EigenSystem BSE_UKS::solve_hermitian<ExcitonUKSOperator_TDA>(
    ExcitonUKSOperator_TDA&) const;

template void BSE_UKS::configureBSEOperator<ExcitonUKSOperator_TDA>(
    ExcitonUKSOperator_TDA&) const;
template void BSE_UKS::configureBSEOperator<ExcitonUKSOperator_BTDA_B>(
    ExcitonUKSOperator_BTDA_B&) const;
template void BSE_UKS::configureBSEOperator<HdUKSOperator>(
    HdUKSOperator&) const;
template void BSE_UKS::configureBSEOperator<Hd2UKSOperator>(
    Hd2UKSOperator&) const;

template BSE_UKS::ExpectationValues
    BSE_UKS::ExpectationValue_Operator<ExcitonUKSOperator_TDA>(
        const Orbitals&, const ExcitonUKSOperator_TDA&) const;
template BSE_UKS::ExpectationValues
    BSE_UKS::ExpectationValue_Operator<ExcitonUKSOperator_BTDA_B>(
        const Orbitals&, const ExcitonUKSOperator_BTDA_B&) const;
template BSE_UKS::ExpectationValues BSE_UKS::ExpectationValue_Operator<
    HdUKSOperator>(const Orbitals&, const HdUKSOperator&) const;
template BSE_UKS::ExpectationValues BSE_UKS::ExpectationValue_Operator<
    Hd2UKSOperator>(const Orbitals&, const Hd2UKSOperator&) const;

template BSE_UKS::ExpectationValues
    BSE_UKS::ExpectationValue_Operator_State<ExcitonUKSOperator_TDA>(
        Index, const Orbitals&, const ExcitonUKSOperator_TDA&) const;
template BSE_UKS::ExpectationValues
    BSE_UKS::ExpectationValue_Operator_State<ExcitonUKSOperator_BTDA_B>(
        Index, const Orbitals&, const ExcitonUKSOperator_BTDA_B&) const;
template BSE_UKS::ExpectationValues BSE_UKS::ExpectationValue_Operator_State<
    HdUKSOperator>(Index, const Orbitals&, const HdUKSOperator&) const;
template BSE_UKS::ExpectationValues BSE_UKS::ExpectationValue_Operator_State<
    Hd2UKSOperator>(Index, const Orbitals&, const Hd2UKSOperator&) const;

}  // namespace xtp
}  // namespace votca