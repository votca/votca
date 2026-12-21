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

// Internal stability of a converged UKS solution (real orbital rotations).
//
// The UKS energy Hessian d^2E/dx dx for occupied-virtual rotations x of both
// spins is applied by DFTEngine::UKSOrbitalHessian (also used by the
// second-order SCF). A converged SCF solution with a negative eigenvalue of
// this Hessian is a saddle point: rotating the orbitals along the
// eigenvector lowers the energy, and a lower UKS solution exists. Following
// the instability: rotate C -> C exp(theta K) with K built from the
// eigenvector, take the angle of lowest energy and restart the SCF from
// the rotated orbitals.

// Standard includes
#include <algorithm>
#include <cmath>
#include <functional>
#include <iomanip>
#include <sstream>

// Local VOTCA includes
#include "votca/xtp/dftengine.h"
#include "votca/xtp/logger.h"

namespace votca {
namespace xtp {

namespace {

using RowMajor =
    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

// Lowest nroots eigenpairs of a symmetric operator given by its action on
// blocks of column vectors (Davidson, diagonal preconditioner).
struct LowestEigenpairs {
  Eigen::VectorXd values;
  Eigen::MatrixXd vectors;
  bool converged = false;
  Index iterations = 0;
};

LowestEigenpairs DavidsonLowest(
    const std::function<Eigen::MatrixXd(const Eigen::MatrixXd&)>& op,
    const Eigen::VectorXd& diag, Index nroots, double tol, Index max_iter) {
  const Index n = diag.size();
  nroots = std::min(nroots, n);
  const Index max_space = std::min(n, std::max<Index>(8 * nroots, 24));
  LowestEigenpairs res;
  // start vectors: unit vectors at the smallest diagonal elements
  std::vector<Index> order(static_cast<std::size_t>(n));
  for (Index i = 0; i < n; ++i) {
    order[std::size_t(i)] = i;
  }
  std::sort(order.begin(), order.end(),
            [&](Index a, Index b) { return diag(a) < diag(b); });
  const Index nguess = std::min(n, 2 * nroots);
  Eigen::MatrixXd V = Eigen::MatrixXd::Zero(n, nguess);
  for (Index k = 0; k < nguess; ++k) {
    V(order[std::size_t(k)], k) = 1.0;
  }
  Eigen::MatrixXd AV = op(V);
  for (Index it = 0; it < max_iter; ++it) {
    res.iterations = it + 1;
    Eigen::MatrixXd Hs = V.transpose() * AV;
    Hs = 0.5 * (Hs + Hs.transpose()).eval();
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(Hs);
    const Eigen::VectorXd theta = es.eigenvalues().head(nroots);
    const Eigen::MatrixXd s = es.eigenvectors().leftCols(nroots);
    const Eigen::MatrixXd X = V * s;
    const Eigen::MatrixXd AX = AV * s;
    const Eigen::MatrixXd R = AX - X * theta.asDiagonal();
    res.values = theta;
    res.vectors = X;
    std::vector<Index> open;
    for (Index k = 0; k < nroots; ++k) {
      if (R.col(k).norm() > tol) {
        open.push_back(k);
      }
    }
    if (open.empty()) {
      res.converged = true;
      return res;
    }
    Eigen::MatrixXd T(n, Index(open.size()));
    for (std::size_t j = 0; j < open.size(); ++j) {
      const Index k = open[j];
      for (Index i = 0; i < n; ++i) {
        double d = theta(k) - diag(i);
        if (std::abs(d) < 1e-6) {
          d = (d < 0.0 ? -1e-6 : 1e-6);
        }
        T(i, Index(j)) = R(i, k) / d;
      }
    }
    if (V.cols() + T.cols() > max_space) {  // restart from the Ritz vectors
      Eigen::HouseholderQR<Eigen::MatrixXd> qr(X);
      V = qr.householderQ() * Eigen::MatrixXd::Identity(n, nroots);
      AV = op(V);
    }
    // orthogonalize the corrections against V and each other (twice)
    std::vector<Eigen::VectorXd> keep;
    for (Index j = 0; j < T.cols(); ++j) {
      Eigen::VectorXd t = T.col(j);
      for (int pass = 0; pass < 2; ++pass) {
        t -= V * (V.transpose() * t);
        for (const Eigen::VectorXd& q : keep) {
          t -= q * q.dot(t);
        }
      }
      const double norm = t.norm();
      if (norm > 1e-8) {
        keep.push_back(t / norm);
      }
    }
    if (keep.empty()) {
      return res;  // stagnated
    }
    Eigen::MatrixXd Vnew(n, Index(keep.size()));
    for (std::size_t j = 0; j < keep.size(); ++j) {
      Vnew.col(Index(j)) = keep[j];
    }
    const Eigen::MatrixXd AVnew = op(Vnew);
    Eigen::MatrixXd V2(n, V.cols() + Vnew.cols());
    V2 << V, Vnew;
    Eigen::MatrixXd AV2(n, AV.cols() + AVnew.cols());
    AV2 << AV, AVnew;
    V = std::move(V2);
    AV = std::move(AV2);
  }
  return res;
}

// exp(K) of a real antisymmetric matrix (scaling and squaring with a Taylor
// series; K is small after scaling)
Eigen::MatrixXd ExpAntisymmetric(const Eigen::MatrixXd& K) {
  const double norm = K.cwiseAbs().rowwise().sum().maxCoeff();
  int squarings = 0;
  if (norm > 0.25) {
    squarings = int(std::ceil(std::log2(norm / 0.25)));
  }
  const Eigen::MatrixXd A = K / std::pow(2.0, squarings);
  Eigen::MatrixXd E = Eigen::MatrixXd::Identity(K.rows(), K.cols());
  Eigen::MatrixXd term = E;
  for (int k = 1; k <= 14; ++k) {
    term = (term * A / double(k)).eval();
    E += term;
  }
  for (int s = 0; s < squarings; ++s) {
    E = (E * E).eval();
  }
  return E;
}

}  // namespace

std::array<Eigen::MatrixXd, 2> DFTEngine::RotateUKSOrbitals(
    const tools::EigenSystem& mos_alpha, const tools::EigenSystem& mos_beta,
    const Eigen::VectorXd& x, double angle) const {
  const std::array<const tools::EigenSystem*, 2> mos = {&mos_alpha, &mos_beta};
  const std::array<Index, 2> nocc = {num_alpha_electrons_, num_beta_electrons_};
  std::array<Eigen::MatrixXd, 2> out;
  Index offset = 0;
  for (std::size_t s = 0; s < 2; ++s) {
    const Eigen::MatrixXd& C = mos[s]->eigenvectors();
    const Index nmo = C.cols();
    const Index no = nocc[s];
    const Index nv = nmo - no;
    const Eigen::VectorXd xs = x.segment(offset, no * nv);
    offset += no * nv;
    // U(a, i) = x_ia: occupied orbital i gains C_v U(:, i) to first order,
    // as in UKSOrbitalHessian (dP = C_v U C_o^T + h.c.)
    const Eigen::MatrixXd U =
        angle * Eigen::Map<const RowMajor>(xs.data(), no, nv).transpose();
    Eigen::MatrixXd K = Eigen::MatrixXd::Zero(nmo, nmo);
    K.block(no, 0, nv, no) = U;
    K.block(0, no, no, nv) = -U.transpose();
    out[s] = C * ExpAntisymmetric(K);
  }
  return out;
}

double DFTEngine::UKSEnergy(const Mat_p_Energy& H0,
                            const Vxc_Potential<Vxc_Grid>& vxcpotential,
                            const Eigen::MatrixXd& P_alpha,
                            const Eigen::MatrixXd& P_beta) {
  constexpr double kIntegralError = 1e-8;
  double e = H0.energy() + (P_alpha + P_beta).cwiseProduct(H0.matrix()).sum();
  if (ScaHFX_ > 0) {
    const std::array<Eigen::MatrixXd, 2> a =
        CalcERIs_EXX(Eigen::MatrixXd::Zero(0, 0), P_alpha, kIntegralError);
    const std::array<Eigen::MatrixXd, 2> b =
        CalcERIs_EXX(Eigen::MatrixXd::Zero(0, 0), P_beta, kIntegralError);
    e += 0.5 * (P_alpha + P_beta).cwiseProduct(a[0] + b[0]).sum();
    e += 0.5 * ScaHFX_ *
         (P_alpha.cwiseProduct(a[1]).sum() + P_beta.cwiseProduct(b[1]).sum());
  } else {
    const Eigen::MatrixXd J = CalcERIs(P_alpha + P_beta, kIntegralError);
    e += 0.5 * (P_alpha + P_beta).cwiseProduct(J).sum();
  }
  e += vxcpotential.IntegrateVXCSpin(P_alpha, P_beta).energy;
  return e;
}

DFTEngine::UKSStability DFTEngine::UKSStabilityAnalysis(
    const Vxc_Potential<Vxc_Grid>& vxc, const tools::EigenSystem& mos_alpha,
    const tools::EigenSystem& mos_beta, const Eigen::MatrixXd& F_alpha,
    const Eigen::MatrixXd& F_beta, Index nroots) {
  auto t = timings_.Measure("UKS stability analysis");
  const std::array<const tools::EigenSystem*, 2> mos = {&mos_alpha, &mos_beta};
  const std::array<Index, 2> nocc = {num_alpha_electrons_, num_beta_electrons_};
  Index n = 0;
  for (std::size_t s = 0; s < 2; ++s) {
    n += nocc[s] * (mos[s]->eigenvectors().cols() - nocc[s]);
  }
  // diagonal of the Hessian without the coupling: 2 (eps_a - eps_i)
  Eigen::VectorXd diag(n);
  Index offset = 0;
  for (std::size_t s = 0; s < 2; ++s) {
    const Eigen::VectorXd& e = mos[s]->eigenvalues();
    const Index no = nocc[s];
    const Index nv = e.size() - no;
    for (Index i = 0; i < no; ++i) {
      for (Index a = 0; a < nv; ++a) {
        diag(offset + i * nv + a) = 2.0 * (e(no + a) - e(i));
      }
    }
    offset += no * nv;
  }
  auto op = [&](const Eigen::MatrixXd& X) {
    return UKSOrbitalHessian(vxc, mos_alpha, mos_beta, F_alpha, F_beta, X);
  };
  const LowestEigenpairs lp = DavidsonLowest(op, diag, nroots, 1e-5, 60);
  UKSStability res;
  res.eigenvalues = lp.values;
  res.vectors = lp.vectors;
  res.converged = lp.converged;
  res.iterations = lp.iterations;
  return res;
}

std::string DFTEngine::DescribeUKSRotation(const tools::EigenSystem& mos_alpha,
                                           const tools::EigenSystem& mos_beta,
                                           const Eigen::VectorXd& x) const {
  const std::array<Index, 2> nocc = {num_alpha_electrons_, num_beta_electrons_};
  const std::array<Index, 2> nmo = {mos_alpha.eigenvalues().size(),
                                    mos_beta.eigenvalues().size()};
  struct Term {
    double w;
    std::size_t spin;
    Index i, a;
  };
  std::vector<Term> terms;
  Index offset = 0;
  for (std::size_t s = 0; s < 2; ++s) {
    const Index no = nocc[s];
    const Index nv = nmo[s] - no;
    for (Index i = 0; i < no; ++i) {
      for (Index a = 0; a < nv; ++a) {
        terms.push_back(
            {x(offset + i * nv + a) * x(offset + i * nv + a), s, i, a});
      }
    }
    offset += no * nv;
  }
  std::sort(terms.begin(), terms.end(),
            [](const Term& a, const Term& b) { return a.w > b.w; });
  std::ostringstream os;
  const double total = x.squaredNorm();
  for (std::size_t k = 0; k < std::min<std::size_t>(3, terms.size()); ++k) {
    const Term& t = terms[k];
    if (t.w < 0.1 * total) {
      break;
    }
    os << (k ? ", " : "") << (t.spin == 0 ? "alpha" : "beta") << " HOMO-"
       << nocc[t.spin] - 1 - t.i << " -> LUMO+" << t.a << " "
       << std::setprecision(0) << std::fixed << 100.0 * t.w / total << "%";
  }
  return os.str();
}

bool DFTEngine::CheckAndFollowUKSStability(
    Orbitals& orb, const Mat_p_Energy& H0,
    const Vxc_Potential<Vxc_Grid>& vxcpotential,
    const tools::EigenSystem& mos_alpha, const tools::EigenSystem& mos_beta,
    const Eigen::MatrixXd& F_alpha, const Eigen::MatrixXd& F_beta,
    double energy) {
  const UKSStability st = UKSStabilityAnalysis(vxcpotential, mos_alpha,
                                               mos_beta, F_alpha, F_beta, 3);
  const double lowest = st.eigenvalues(0);
  {
    std::ostringstream ev;
    for (Index k = 0; k < st.eigenvalues.size(); ++k) {
      ev << (k ? " " : "") << std::setprecision(6) << st.eigenvalues(k);
    }
    XTP_LOG(Log::error, *pLog_)
        << TimeStamp() << " UKS stability: lowest orbital Hessian eigenvalues "
        << ev.str() << " Ha (" << st.iterations << " Davidson iterations"
        << (st.converged ? "" : ", NOT converged") << ")" << std::flush;
  }
  if (lowest > -kStabilityThreshold) {
    XTP_LOG(Log::error, *pLog_)
        << TimeStamp() << " UKS stability: the solution is stable"
        << std::flush;
    return false;
  }
  XTP_LOG(Log::error, *pLog_)
      << TimeStamp()
      << " WARNING! UKS stability: the solution is UNSTABLE (saddle point); "
         "a lower UKS solution exists. Rotation: "
      << DescribeUKSRotation(mos_alpha, mos_beta, st.vectors.col(0))
      << std::flush;
  if (stability_ != "follow") {
    XTP_LOG(Log::error, *pLog_)
        << TimeStamp()
        << " UKS stability: set dftpackage.xtpdft.stability to follow to "
           "move to the lower solution"
        << std::flush;
    return false;
  }
  if (stability_follows_ >= kMaxStabilityFollows) {
    XTP_LOG(Log::error, *pLog_)
        << TimeStamp() << " WARNING! UKS stability: still unstable after "
        << kMaxStabilityFollows << " restarts; keeping this solution"
        << std::flush;
    return false;
  }
  // energy along the rotation; take the angle of lowest energy
  const Eigen::VectorXd x = st.vectors.col(0).normalized();
  const double pi = 3.14159265358979323846;
  double best_angle = 0.0;
  double best_energy = energy;
  std::array<Eigen::MatrixXd, 2> best_C;
  for (double angle : {0.1, 0.2, 0.35, 0.5, 0.7, 0.5 * pi}) {
    const std::array<Eigen::MatrixXd, 2> C =
        RotateUKSOrbitals(mos_alpha, mos_beta, x, angle);
    const Eigen::MatrixXd Pa = C[0].leftCols(num_alpha_electrons_) *
                               C[0].leftCols(num_alpha_electrons_).transpose();
    const Eigen::MatrixXd Pb = C[1].leftCols(num_beta_electrons_) *
                               C[1].leftCols(num_beta_electrons_).transpose();
    const double e = UKSEnergy(H0, vxcpotential, Pa, Pb);
    XTP_LOG(Log::info, *pLog_)
        << TimeStamp() << " UKS stability: rotation angle " << angle
        << " rad, energy " << std::setprecision(12) << e << std::flush;
    if (e < best_energy) {
      best_energy = e;
      best_angle = angle;
      best_C = C;
    }
  }
  if (best_angle == 0.0) {
    XTP_LOG(Log::error, *pLog_)
        << TimeStamp()
        << " WARNING! UKS stability: no rotation angle lowers the energy; "
           "keeping this solution"
        << std::flush;
    return false;
  }
  XTP_LOG(Log::error, *pLog_)
      << TimeStamp() << " UKS stability: following the instability (angle "
      << best_angle << " rad, energy " << std::setprecision(12) << best_energy
      << " Ha, " << best_energy - energy << " Ha); restarting the SCF"
      << std::flush;
  orb.MOs() = mos_alpha;
  orb.MOs().eigenvectors() = best_C[0];
  orb.MOs_beta() = mos_beta;
  orb.MOs_beta().eigenvectors() = best_C[1];
  ++stability_follows_;
  return true;
}

}  // namespace xtp
}  // namespace votca
