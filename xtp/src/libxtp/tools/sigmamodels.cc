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

// Standard includes
#include <Eigen/SVD>
#include <cmath>
#include <complex>
#include <functional>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>

// VOTCA includes
#include <votca/tools/constants.h>
#include <votca/tools/tokenizer.h>

// Local VOTCA includes
#include "sigmamodels.h"
#include "votca/xtp/checkpoint.h"
#include "votca/xtp/exact_pole_sums.h"
#include "votca/xtp/orbitals.h"
#include "votca/xtp/ppm.h"
#include "votca/xtp/rpa.h"
#include "votca/xtp/screening_kernels.h"
#include "votca/xtp/stieltjes_fit.h"
#include "votca/xtp/threecenter.h"
#include "votca/xtp/vc2index.h"

namespace votca {
namespace xtp {

namespace {

/// K-point Gauss rule of the discrete measure sum_s c_s delta(x - x_s)
/// (c_s >= 0) by Lanczos on diag(x) with full reorthogonalisation
/// (Golub-Welsch). Fewer nodes if the measure has fewer distinct points.
void GaussRule(const Eigen::VectorXd& x, const Eigen::VectorXd& c, Index K,
               Eigen::VectorXd& nodes, Eigen::VectorXd& weights) {
  const double mu0 = c.sum();
  nodes.resize(0);
  weights.resize(0);
  if (!(mu0 > 0.0) || K < 1) {
    return;
  }
  const Index S = x.size();
  K = std::min(K, S);
  Eigen::MatrixXd Q(S, K);
  Eigen::VectorXd alpha = Eigen::VectorXd::Zero(K);
  Eigen::VectorXd beta = Eigen::VectorXd::Zero(K);
  Eigen::VectorXd q = c.cwiseSqrt() / std::sqrt(mu0);
  const double scale = x.cwiseAbs().maxCoeff();
  Index n = 0;
  while (n < K) {
    Q.col(n) = q;
    Eigen::VectorXd r = x.cwiseProduct(q);
    alpha(n) = q.dot(r);
    for (Index pass = 0; pass < 2; ++pass) {
      r -= Q.leftCols(n + 1) * (Q.leftCols(n + 1).transpose() * r);
    }
    ++n;
    if (n == K) {
      break;
    }
    const double b = r.norm();
    if (!(b > 1e-10 * scale)) {
      break;
    }
    beta(n - 1) = b;
    q = r / b;
  }
  Eigen::MatrixXd T = Eigen::MatrixXd::Zero(n, n);
  for (Index j = 0; j < n; ++j) {
    T(j, j) = alpha(j);
    if (j + 1 < n) {
      T(j, j + 1) = T(j + 1, j) = beta(j);
    }
  }
  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(T);
  nodes = es.eigenvalues();
  weights = mu0 * es.eigenvectors().row(0).transpose().array().square();
}

/// The pole positions of a model and how to get the residues of a level
/// from its integrals M_n (B x aux) and the frame-rotated ones Mt = M_n phi.
struct Model {
  std::string name;
  Eigen::VectorXd omegas;
  std::function<void(const Eigen::MatrixXd& M, const Eigen::MatrixXd& Mt,
                     Eigen::MatrixXd& r)>
      residues;
  // optional off-diagonal part of W_c in the frame with shared poles
  // off_omegas(k) and matrix residues off_A[k] (aux x aux, zero diagonal):
  //   W_off(i nu) = -sum_k off_A[k] Omega_k / (nu^2 + Omega_k^2)
  Eigen::VectorXd off_omegas;
  std::vector<Eigen::MatrixXd> off_A;
};

/// sum_{m,k} a(m,k) f(w - z_mk), f(t) = t/(t^2+eta^2) (deriv: f'),
/// z_mk = e_m - Omega_k (m < n_occ), e_m + Omega_k otherwise; signed a.
double SignedPoleSum(const Eigen::VectorXd& e, Index n_occ,
                     const Eigen::VectorXd& omegas, const Eigen::MatrixXd& a,
                     double eta, double w, bool deriv) {
  const double eta2 = eta * eta;
  double sum = 0.0;
  for (Index k = 0; k < omegas.size(); ++k) {
    for (Index m = 0; m < e.size(); ++m) {
      const double t = w - e(m) + ((m < n_occ) ? omegas(k) : -omegas(k));
      const double den = t * t + eta2;
      sum += a(m, k) * (deriv ? (eta2 - t * t) / (den * den) : t / den);
    }
  }
  return sum;
}

struct LevelResult {
  double sigma_ref = 0.0;
  double dsigma_ref = 0.0;
  double e_qp = std::numeric_limits<double>::quiet_NaN();
  double Z = std::numeric_limits<double>::quiet_NaN();
  Index n_roots = 0;
  Eigen::VectorXd curve;
};

}  // namespace

void SigmaModels::ParseOptions(const tools::Property& options) {
  orbfile_ = options.ifExistsReturnElseReturnDefault<std::string>(
      ".orbfile", job_name_ + ".orb");
  dumpfile_ = options.ifExistsReturnElseReturnDefault<std::string>(
      ".sigma_dump", "sigma_dump.h5");
  outfile_ = options.ifExistsReturnElseReturnDefault<std::string>(
      ".output", job_name_ + "_sigmamodels.h5");
  models_ = tools::Tokenizer(options.get(".models").as<std::string>(), " ,\t\n")
                .ToVector();
  n_occ_levels_ = options.get(".occ_levels").as<Index>();
  n_virt_levels_ = options.get(".virt_levels").as<Index>();
  virt_emax_ = options.get(".virt_emax").as<double>();
  qp_window_ = options.get(".qp_window").as<double>();
  qp_step_ = options.get(".qp_step").as<double>();
  curves_ = options.get(".curves").as<bool>();
  write_modes_ = options.get(".write_modes").as<bool>();
  fit_nu_ = options.get(".fit_nu").as<double>();
  fit_ratio_ = options.get(".fit_ratio").as<double>();
  auxbasis_name_ =
      options.ifExistsReturnElseReturnDefault<std::string>(".auxbasisset", "");
}

bool SigmaModels::Run() {
  log_.setReportLevel(Log::current_level);
  log_.setMultithreading(true);
  log_.setCommonPreface("\n... ...");

  // ---- the reference run: window, energies, QP solution ----------------
  Index homo, qpmin, qpmax, rpamin, rpamax;
  double eta;
  std::string integrator, gw_mode;
  Eigen::VectorXd e_dft, qp_solution, sigma_c_dump, g_energies, w_energies;
  Index curve_steps = 0;
  double curve_spacing = 0.0;
  Eigen::MatrixXf curves_dump;
  {
    CheckpointFile cpf(dumpfile_, CheckpointAccessLevel::READ);
    CheckpointReader r = cpf.getReader("/sigma");
    r(homo, "homo");
    r(qpmin, "qpmin");
    r(qpmax, "qpmax");
    r(rpamin, "rpamin");
    r(rpamax, "rpamax");
    r(eta, "eta");
    r(integrator, "sigma_integrator");
    r(gw_mode, "gw_mode");
    r(e_dft, "e_dft");
    r(qp_solution, "qp_solution");
    r(sigma_c_dump, "sigma_c");
    r(g_energies, "g_energies");
    r(w_energies, "w_energies");
    if (curves_) {
      try {
        r(curve_steps, "curve_steps");
        r(curve_spacing, "curve_spacing");
        r(curves_dump, "sigma_c_curves");
      } catch (std::runtime_error&) {
        curve_steps = 0;
      }
    }
  }
  const Index qptotal = qpmax - qpmin + 1;
  if (qpmin < rpamin) {
    throw std::runtime_error(
        "sigmamodels: qpmin below rpamin is not supported");
  }
  // the static part of the QP equation, e_dft + Sigma_x - v_xc (+ Sigma_reac)
  const Eigen::VectorXd e_static = qp_solution - sigma_c_dump;
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Reference " << dumpfile_ << ": " << gw_mode << " "
      << integrator << ", QP window " << qpmin << ".." << qpmax << ", RPA "
      << rpamin << ".." << rpamax << ", homo " << homo << ", eta " << eta
      << std::flush;

  // levels: QP-window indices around the gap
  Index first = 0, last = qptotal - 1;
  if (n_occ_levels_ >= 0) {
    first = std::max<Index>(0, homo - n_occ_levels_ + 1 - qpmin);
  }
  if (n_virt_levels_ >= 0) {
    last = std::min<Index>(qptotal - 1, homo + n_virt_levels_ - qpmin);
  }
  if (virt_emax_ > 0.0) {
    // no virtual level more than virt_emax above the DFT LUMO
    const Index lumo_w = homo + 1 - qpmin;
    while (last > lumo_w &&
           (e_dft(last) - e_dft(lumo_w)) * tools::conv::hrt2ev > virt_emax_) {
      --last;
    }
  }
  const Index nlev = last - first + 1;

  // ---- integrals and RPA -------------------------------------------------
  Orbitals orb;
  orb.ReadFromCpt(orbfile_);
  if (orb.hasUnrestrictedOrbitals()) {
    throw std::runtime_error("sigmamodels: RKS only");
  }
  if (orb.getHomo() != homo) {
    throw std::runtime_error("sigmamodels: homo of " + orbfile_ +
                             " differs from the dump");
  }
  const AOBasis& dftbasis = orb.getDftBasis();
  std::string auxname = auxbasis_name_;
  if (auxname.empty()) {
    auxname = orb.getAuxbasisName();
  }
  if (auxname.empty()) {
    throw std::runtime_error(
        "sigmamodels: the orb file names no auxiliary basis; set auxbasisset");
  }
  orb.SetupAuxBasis(auxname);
  const AOBasis& auxbasis = orb.getAuxBasis();
  TCMatrix_gwbse Mmn;
  Mmn.Initialize(auxbasis.AOBasisSize(), rpamin, qpmax, rpamin, rpamax);
  Mmn.Fill(auxbasis, dftbasis, orb.MOs().eigenvectors());
  const Index B = Mmn.nsize();
  const Index naux = Mmn.auxsize();
  if (w_energies.size() != B || g_energies.size() != B) {
    throw std::runtime_error("sigmamodels: RPA energies of the dump have " +
                             std::to_string(w_energies.size()) +
                             " entries, the RPA window " + std::to_string(B));
  }
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Mmn: " << B << " RPA levels, " << naux
      << " auxiliary functions (" << Mmn.Removedfunctions() << " removed)"
      << std::flush;

  RPA rpa(log_, Mmn);
  rpa.configure(homo, rpamin, rpamax);
  rpa.setRPAInputEnergies(w_energies);

  // exact modes: Z = sum_vc M_vc^T (X+Y)_vc (aux x S), as Sigma_Exact
  const Index n_occ = homo + 1 - rpamin;
  const Index n_unocc = rpamax - homo;
  Eigen::MatrixXd Z;
  Eigen::VectorXd Omega;
  {
    RPA::rpa_eigensolution sol = rpa.Diagonalize_H2p();
    Omega = sol.omega;
    vc2index vc(0, 0, n_unocc);
    Eigen::MatrixXd Mvc(n_occ * n_unocc, naux);
    for (Index v = 0; v < n_occ; v++) {
      Mvc.middleRows(vc.I(v, 0), n_unocc) = Mmn[v].middleRows(n_occ, n_unocc);
    }
    Z = Mvc.transpose() * sol.XpY;
  }
  const Index S = Omega.size();
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " RPA: " << S << " modes, lowest "
      << Omega(0) * tools::conv::hrt2ev << " eV" << std::flush;

  // plasmon-pole frame of the exact W: eigenvectors of 4 Z Omega^-1 Z^T
  const Eigen::MatrixXd Zs =
      Z * (4.0 * Omega.cwiseInverse()).cwiseSqrt().asDiagonal();
  const SymmetricEigenSystem frame = SymmetricEigen(Zs * Zs.transpose());
  const Eigen::MatrixXd& phi = frame.vectors;
  const Eigen::VectorXd& w_frame = frame.values;
  const Eigen::MatrixXd C = phi.transpose() * Z;  // c_is
  const Eigen::MatrixXd C2 = C.array().square().matrix();

  // VOTCA's plasmon-pole model
  PPM ppm;
  ppm.PPM_construct_parameters(rpa);
  const Eigen::MatrixXd& phi_ppm = ppm.getPpm_phi();
  const Eigen::VectorXd& w_ppm = ppm.getPpm_weight();
  const Eigen::VectorXd& Omega_ppm = ppm.getPpm_freq();
  Eigen::VectorXd ppm_fac(naux);
  for (Index i = 0; i < naux; ++i) {
    ppm_fac(i) =
        (w_ppm(i) < 1.e-9) ? 0.0 : std::sqrt(0.5 * w_ppm(i) * Omega_ppm(i));
  }
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Frame weights exact vs ppm: max |dw| = "
      << (w_frame - w_ppm).cwiseAbs().maxCoeff() << std::flush;

  // ---- the models ----------------------------------------------------------
  std::vector<Model> models;
  std::vector<
      std::pair<std::string, std::pair<Eigen::MatrixXd, Eigen::MatrixXd>>>
      gauss_out;  // name -> (Omega_ij, a_ij), aux x K
  const double sqrt2 = std::sqrt(2.0);
  // frame-diagonal model with poles Om(i, j), weights a_ij (aux x K): residue
  // factor sqrt(a_ij / 2) on Mt(:, i), pole p = j + K i (a_ij = 0: unused)
  auto frame_model = [&](Model& m, const Eigen::MatrixXd& Om,
                         const Eigen::MatrixXd& A) {
    const Index K = Om.cols();
    m.omegas = Eigen::Map<const Eigen::VectorXd>(
        Eigen::MatrixXd(Om.transpose()).data(), naux * K);
    Eigen::VectorXd fac(naux * K);
    for (Index i = 0; i < naux; ++i) {
      for (Index j = 0; j < K; ++j) {
        fac(j + K * i) = std::sqrt(0.5 * std::max(A(i, j), 0.0));
      }
    }
    m.residues = [K, fac](const Eigen::MatrixXd&, const Eigen::MatrixXd& Mt,
                          Eigen::MatrixXd& r) {
      r.resize(Mt.rows(), Mt.cols() * K);
      for (Index i = 0; i < Mt.cols(); ++i) {
        for (Index j = 0; j < K; ++j) {
          r.col(j + K * i) = fac(j + K * i) * Mt.col(i);
        }
      }
    };
    gauss_out.push_back({m.name, {Om, A}});
  };
  auto build = [&](Model& m, const std::string& name) {
    if (name == "exact") {
      m.omegas = Omega;
      m.residues = [&](const Eigen::MatrixXd& M, const Eigen::MatrixXd&,
                       Eigen::MatrixXd& r) { r.noalias() = sqrt2 * (M * Z); };
    } else if (name == "diag") {
      m.omegas = Omega;
      m.residues = [&](const Eigen::MatrixXd&, const Eigen::MatrixXd& Mt,
                       Eigen::MatrixXd& r) {
        r.noalias() = Mt.array().square().matrix() * C2;
        r = (2.0 * r.array()).sqrt().matrix();
      };
    } else if (name == "ppm") {
      m.omegas = Omega_ppm;
      m.residues = [&](const Eigen::MatrixXd& M, const Eigen::MatrixXd&,
                       Eigen::MatrixXd& r) {
        r.noalias() = M * phi_ppm;
        r = r * ppm_fac.asDiagonal();
      };
    } else if (name.rfind("gauss", 0) == 0) {
      const Index K = std::stoi(name.substr(5));
      Eigen::MatrixXd Om = Eigen::MatrixXd::Ones(naux, K);
      Eigen::MatrixXd A = Eigen::MatrixXd::Zero(naux, K);
      const Eigen::VectorXd x = Omega.array().square().matrix();
#pragma omp parallel for schedule(dynamic)
      for (Index i = 0; i < naux; ++i) {
        // spectral measure of eps^-1_ii in x = Omega^2: weights a_is/Omega_s
        const Eigen::VectorXd c =
            (4.0 * C2.row(i).transpose()).cwiseQuotient(Omega);
        Eigen::VectorXd nodes, weights;
        GaussRule(x, c, K, nodes, weights);
        for (Index j = 0; j < nodes.size(); ++j) {
          Om(i, j) = std::sqrt(std::max(nodes(j), 0.0));
          A(i, j) = weights(j) * Om(i, j);  // a_ij = C_j Omega_j
        }
      }
      frame_model(m, Om, A);
    } else if (name.rfind("fit", 0) == 0) {
      const Index K = std::stoi(name.substr(3));
      // eps^-1_ii(i nu) - 1 at nu = 0 and 2K-1 imaginary frequencies
      // nu_l = fit_nu * fit_ratio^(l - K), l = 1..2K-1 (K = 1: fit_nu alone)
      Eigen::VectorXd nu(2 * K);
      nu(0) = 0.0;
      for (Index l = 1; l < 2 * K; ++l) {
        nu(l) = fit_nu_ * std::pow(fit_ratio_, double(l - K));
      }
      const Eigen::VectorXd y = nu.array().square().matrix();
      // f_i(nu) = -sum_s a_is Omega_s / (nu^2 + Omega_s^2), a_is = 4 c_is^2
      Eigen::MatrixXd kern(S, 2 * K);
      for (Index l = 0; l < 2 * K; ++l) {
        kern.col(l) =
            (4.0 * Omega.array() / (y(l) + Omega.array().square())).matrix();
      }
      const Eigen::MatrixXd F = -(C2 * kern);  // aux x 2K
      const stieltjes_fit::ModePoles fit = stieltjes_fit::FitModes(nu, F, K);
      const Eigen::MatrixXd& Om = fit.omega;
      const Eigen::MatrixXd& A = fit.a;
      const Index reduced = fit.reduced, failed = fit.failed;
      XTP_LOG(Log::error, log_)
          << TimeStamp() << " " << name << ": nu = " << nu.transpose()
          << " Ha; modes with fewer poles " << reduced << ", without fit "
          << failed << std::flush;
      frame_model(m, Om, A);
    } else {
      throw std::runtime_error("sigmamodels: unknown model '" + name +
                               "' (exact, diag, ppm, gaussK, fitK)");
    }
  };
  // imaginary fit frequencies of fitK: 0 and fit_nu * fit_ratio^(l-K)
  auto fit_freqs = [&](Index K) {
    Eigen::VectorXd nu(2 * K);
    nu(0) = 0.0;
    for (Index l = 1; l < 2 * K; ++l) {
      nu(l) = fit_nu_ * std::pow(fit_ratio_, double(l - K));
    }
    return nu;
  };
  // off-diagonal part of W_c in the frame, interpolated at the 2K fit
  // frequencies (0 at nu = 0 by construction of the frame) with 2K shared
  // poles: the 2K-1 positive fit frequencies and fit_ratio times the largest
  auto add_off = [&](Model& m, Index K) {
    const Eigen::VectorXd nu = fit_freqs(K);
    const Index L = 2 * K;
    Eigen::VectorXd Om(L);
    for (Index k = 0; k + 1 < L; ++k) {
      Om(k) = nu(k + 1);
    }
    Om(L - 1) = nu(L - 1) * fit_ratio_;
    Eigen::MatrixXd G(L, L);
    for (Index l = 0; l < L; ++l) {
      for (Index k = 0; k < L; ++k) {
        G(l, k) = -Om(k) / (nu(l) * nu(l) + Om(k) * Om(k));
      }
    }
    Eigen::FullPivLU<Eigen::MatrixXd> lu(G);
    const Eigen::MatrixXd Ginv = lu.inverse();
    Eigen::JacobiSVD<Eigen::MatrixXd> svd(G);
    const double cond = svd.singularValues()(0) /
                        svd.singularValues()(svd.singularValues().size() - 1);
    // off-diagonal W_c in the frame at the fit frequencies
    std::vector<Eigen::MatrixXd> Wl =
        std::vector<Eigen::MatrixXd>(std::size_t(L));
    for (Index l = 0; l < L; ++l) {
      const Eigen::VectorXd g =
          (4.0 * Omega.array() / (nu(l) * nu(l) + Omega.array().square()))
              .matrix();
      Wl[std::size_t(l)] = -(C * g.asDiagonal() * C.transpose());
      Wl[std::size_t(l)].diagonal().setZero();
    }
    const double off0 = Wl[0].cwiseAbs().maxCoeff();
    m.off_omegas = Om;
    m.off_A.assign(std::size_t(L), Eigen::MatrixXd::Zero(naux, naux));
    for (Index k = 0; k < L; ++k) {
      for (Index l = 0; l < L; ++l) {
        m.off_A[std::size_t(k)] += Ginv(k, l) * Wl[std::size_t(l)];
      }
    }
    XTP_LOG(Log::error, log_)
        << TimeStamp() << " " << m.name << ": off-diagonal W_c with poles "
        << Om.transpose() << " Ha, cond " << cond << ", max |W_off(0)| " << off0
        << std::flush;
  };
  for (const std::string& name : models_) {
    Model m;
    m.name = name;
    const std::size_t plus = name.find('+');
    build(m, name.substr(0, plus));
    if (plus != std::string::npos) {
      const std::string off = name.substr(plus + 1);
      const std::string base = name.substr(0, plus);
      Index K = 0;
      if (off.rfind("off", 0) != 0) {
        throw std::runtime_error("sigmamodels: '" + name +
                                 "': expected BASE+off or BASE+offK");
      }
      if (off.size() > 3) {
        K = std::stoi(off.substr(3));
      } else if (base.rfind("fit", 0) == 0) {
        K = std::stoi(base.substr(3));
      } else {
        throw std::runtime_error("sigmamodels: '" + name +
                                 "': give the number of fit poles, offK");
      }
      add_off(m, K);
    }
    models.push_back(std::move(m));
  }
  const Index nmod = Index(models.size());

  // ---- evaluation ----------------------------------------------------------
  std::vector<std::vector<LevelResult>> res =
      std::vector<std::vector<LevelResult>>(
          std::size_t(nmod), std::vector<LevelResult>(std::size_t(nlev)));
  const Index npts = Index(std::round(2.0 * qp_window_ / qp_step_)) + 1;
  const bool do_curves = curves_ && curve_steps > 0;

  // integrals of the levels in the frame, for offline model work
  std::vector<Eigen::MatrixXf> level_Mt =
      std::vector<Eigen::MatrixXf>(write_modes_ ? std::size_t(nlev) : 0);
#pragma omp parallel for schedule(dynamic)
  for (Index l = 0; l < nlev; ++l) {
    const Index n = first + l;
    const Eigen::MatrixXd& M = Mmn[n + qpmin - rpamin];
    const Eigen::MatrixXd Mt = M * phi;
    if (write_modes_) {
      level_Mt[std::size_t(l)] = Mt.cast<float>();
    }
    const double eref = qp_solution(n);
    Eigen::VectorXd grid(npts);
    for (Index k = 0; k < npts; ++k) {
      grid(k) = eref - qp_window_ + double(k) * qp_step_;
    }
    Eigen::VectorXd cgrid;
    if (do_curves) {
      cgrid.resize(curve_steps);
      for (Index k = 0; k < curve_steps; ++k) {
        cgrid(k) = e_dft(n) +
                   (double(k) - 0.5 * double(curve_steps - 1)) * curve_spacing;
      }
    }
    Eigen::MatrixXd r;
    for (Index im = 0; im < nmod; ++im) {
      const Model& mod = models[std::size_t(im)];
      mod.residues(M, Mt, r);
      const ExactPoles poles{g_energies, n_occ, mod.omegas, eta};
      // off-diagonal part: a(m,k) = 1/2 Mt_m A_k Mt_m^T
      Eigen::MatrixXd aoff;
      if (!mod.off_A.empty()) {
        aoff.resize(Mt.rows(), mod.off_omegas.size());
        for (Index k = 0; k < mod.off_omegas.size(); ++k) {
          aoff.col(k) = 0.5 * ((Mt * mod.off_A[std::size_t(k)])
                                   .cwiseProduct(Mt)
                                   .rowwise()
                                   .sum());
        }
      }
      auto off = [&](double w, bool deriv) {
        return aoff.size() ? SignedPoleSum(g_energies, n_occ, mod.off_omegas,
                                           aoff, eta, w, deriv)
                           : 0.0;
      };
      auto offv = [&](const Eigen::VectorXd& ws) {
        Eigen::VectorXd v = Eigen::VectorXd::Zero(ws.size());
        if (aoff.size()) {
          for (Index k = 0; k < ws.size(); ++k) {
            v(k) = off(ws(k), false);
          }
        }
        return v;
      };
      LevelResult& out = res[std::size_t(im)][std::size_t(l)];
      out.sigma_ref =
          exact_pole_sums::Value(poles, r.data(), eref) + off(eref, false);
      out.dsigma_ref =
          exact_pole_sums::Derivative(poles, r.data(), eref) + off(eref, true);
      if (do_curves) {
        out.curve =
            exact_pole_sums::Values(poles, r.data(), cgrid) + offv(cgrid);
      }
      // QP equation e = e_static + Sigma_c(e): proper roots, g from + to -
      const Eigen::VectorXd g =
          e_static(n) +
          (exact_pole_sums::Values(poles, r.data(), grid) + offv(grid))
              .array() -
          grid.array();
      double best = std::numeric_limits<double>::quiet_NaN();
      for (Index k = 0; k + 1 < npts; ++k) {
        if (!(g(k) > 0.0 && g(k + 1) <= 0.0)) {
          continue;
        }
        double a = grid(k), b = grid(k + 1);
        for (Index it = 0; it < 60; ++it) {
          const double c = 0.5 * (a + b);
          const double gc = e_static(n) +
                            exact_pole_sums::Value(poles, r.data(), c) +
                            off(c, false) - c;
          (gc > 0.0 ? a : b) = c;
        }
        const double root = 0.5 * (a + b);
        out.n_roots++;
        if (std::isnan(best) || std::abs(root - eref) < std::abs(best - eref)) {
          best = root;
        }
      }
      out.e_qp = best;
      if (!std::isnan(best)) {
        out.Z =
            1.0 / (1.0 - exact_pole_sums::Derivative(poles, r.data(), best) -
                   off(best, true));
      }
    }
  }

  // ---- checks against the dump --------------------------------------------
  for (Index im = 0; im < nmod; ++im) {
    if (models[std::size_t(im)].name != integrator) {
      continue;
    }
    double dev = 0.0, cdev = 0.0, qdev = 0.0;
    for (Index l = 0; l < nlev; ++l) {
      const LevelResult& o = res[std::size_t(im)][std::size_t(l)];
      dev = std::max(dev, std::abs(o.sigma_ref - sigma_c_dump(first + l)));
      qdev = std::max(qdev, std::abs(o.e_qp - qp_solution(first + l)));
      if (do_curves) {
        cdev = std::max(
            cdev,
            (o.curve - curves_dump.row(first + l).transpose().cast<double>())
                .cwiseAbs()
                .maxCoeff());
      }
    }
    XTP_LOG(Log::error, log_)
        << TimeStamp() << " Check " << integrator
        << " vs dump: max |dSigma_c(E_QP)| = " << dev
        << " Ha, max |dE_QP| = " << qdev << " Ha"
        << (do_curves
                ? ", max |d curve| = " + std::to_string(cdev) + " Ha (f32 file)"
                : std::string())
        << std::flush;
  }

  // ---- summary -------------------------------------------------------------
  {
    std::stringstream ss;
    ss << "\n  E_QP (eV), first model absolute, others minus the first\n"
       << std::setw(6) << "level" << std::setw(10) << "dump";
    for (const Model& m : models) {
      ss << std::setw(10) << m.name;
    }
    ss << "\n";
    for (Index l = 0; l < nlev; ++l) {
      const Index n = first + l;
      ss << std::setw(6) << n + qpmin << std::fixed << std::setprecision(3)
         << std::setw(10) << qp_solution(n) * tools::conv::hrt2ev;
      const double e0 = res[0][std::size_t(l)].e_qp;
      for (Index im = 0; im < nmod; ++im) {
        const double e = res[std::size_t(im)][std::size_t(l)].e_qp;
        ss << std::setw(10) << ((im == 0) ? e : e - e0) * tools::conv::hrt2ev;
      }
      ss << ((n + qpmin == homo) ? "  homo" : "") << "\n";
    }
    XTP_LOG(Log::error, log_) << ss.str() << std::flush;
  }

  // ---- output --------------------------------------------------------------
  {
    CheckpointFile cpf(outfile_, CheckpointAccessLevel::CREATE);
    {
      CheckpointWriter w = cpf.getWriter("/info");
      w(std::string(
            "Sigma_c,nn of the reference run in several W models; Hartree. "
            "levels: absolute MO indices; sigma_at_ref, dsigma_at_ref at the "
            "QP solution of the reference; e_qp: root of e_static + "
            "Sigma_c(e) = e nearest to it (NaN: none within qp_window), "
            "n_roots its proper roots there; curves on the grid of the "
            "dump's sigma_c_curves. frame: plasmon-pole frame of the exact "
            "W; gaussK/fitK_omega, _a (aux x K): poles and a_ij per frame "
            "mode"),
        "description");
      w(orbfile_, "orbfile");
      w(dumpfile_, "sigma_dump");
      w(gw_mode, "gw_mode");
      w(integrator, "reference_integrator");
      w(eta, "eta");
      w(homo, "homo");
      w(qp_window_, "qp_window");
      std::string names;
      for (const Model& m : models) {
        names += (names.empty() ? "" : ",") + m.name;
      }
      w(names, "models");
    }
    {
      CheckpointWriter w = cpf.getWriter("/levels");
      Eigen::Matrix<Index, Eigen::Dynamic, 1> lv(nlev);
      for (Index l = 0; l < nlev; ++l) {
        lv(l) = first + l + qpmin;
      }
      w(lv, "levels");
      w(Eigen::VectorXd(e_dft.segment(first, nlev)), "e_dft");
      w(Eigen::VectorXd(e_static.segment(first, nlev)), "e_static");
      w(Eigen::VectorXd(qp_solution.segment(first, nlev)), "qp_ref");
      w(Eigen::VectorXd(sigma_c_dump.segment(first, nlev)), "sigma_c_ref");
      if (do_curves) {
        w(curve_steps, "curve_steps");
        w(curve_spacing, "curve_spacing");
        w(Eigen::MatrixXf(curves_dump.middleRows(first, nlev)), "curves_ref");
      }
    }
    {
      CheckpointWriter w = cpf.getWriter("/frame");
      w(Omega, "rpa_omegas");
      if (write_modes_) {
        // c_is = phi_i^T Z_s (aux x S), float32
        w(Eigen::MatrixXf(C.cast<float>()), "modes_in_frame");
        w(g_energies, "g_energies");
        w(n_occ, "n_occ_rpa");
      }
      w(w_frame, "weights_exact");
      w(w_ppm, "weights_ppm");
      w(Omega_ppm, "omega_ppm");
      for (const auto& g : gauss_out) {
        w(g.second.first, g.first + "_omega");
        w(g.second.second, g.first + "_a");
      }
    }
    if (write_modes_) {
      // Mt_n = M_n phi (RPA levels x frame modes), float32, per level
      CheckpointWriter wi = cpf.getWriter("/level_integrals");
      for (Index l = 0; l < nlev; ++l) {
        wi(level_Mt[std::size_t(l)],
           "level_" + std::to_string(first + l + qpmin));
      }
    }
    CheckpointWriter wm = cpf.getWriter("/models");
    for (Index im = 0; im < nmod; ++im) {
      CheckpointWriter w = wm.openChild(models[std::size_t(im)].name);
      Eigen::VectorXd s(nlev), d(nlev), e(nlev), z(nlev);
      Eigen::Matrix<Index, Eigen::Dynamic, 1> nr(nlev);
      Eigen::MatrixXd cv(do_curves ? nlev : 0, do_curves ? curve_steps : 0);
      for (Index l = 0; l < nlev; ++l) {
        const LevelResult& o = res[std::size_t(im)][std::size_t(l)];
        s(l) = o.sigma_ref;
        d(l) = o.dsigma_ref;
        e(l) = o.e_qp;
        z(l) = o.Z;
        nr(l) = o.n_roots;
        if (do_curves) {
          cv.row(l) = o.curve.transpose();
        }
      }
      w(s, "sigma_at_ref");
      w(d, "dsigma_at_ref");
      w(e, "e_qp");
      w(z, "Z");
      w(nr, "n_roots");
      if (do_curves) {
        w(cv, "curves");
      }
    }
  }
  XTP_LOG(Log::error, log_)
      << TimeStamp() << " Wrote " << outfile_ << std::flush;
  return true;
}

}  // namespace xtp
}  // namespace votca
