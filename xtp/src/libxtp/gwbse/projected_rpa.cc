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
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <vector>

// VOTCA includes
#include <votca/tools/constants.h>

// Local VOTCA includes
#include "votca/xtp/projected_rpa.h"
#include "votca/xtp/screening_kernels.h"

namespace votca {
namespace xtp {

namespace {

void LogPoles(const Eigen::VectorXd& omega, Logger& log,
              const std::string& label) {
  std::ostringstream oss;
  oss << TimeStamp() << " " << label << " projected H2p poles (first 20, eV): ";
  const Index nprint = std::min<Index>(20, omega.size());
  for (Index i = 0; i < nprint; ++i) {
    oss << std::fixed << std::setprecision(6) << tools::conv::hrt2ev * omega(i);
    if (i + 1 < nprint) {
      oss << ", ";
    }
  }
  XTP_LOG(Log::error, log) << oss.str() << std::flush;
}

}  // namespace

Eigen::VectorXd ProjectedRPAFrequencies(Index poles, double nu, double ratio) {
  if (poles < 1) {
    throw std::runtime_error("projected RPA: gw.prpa.poles must be at least 1");
  }
  Eigen::VectorXd freq(2 * poles);
  freq(0) = 0.0;
  for (Index l = 1; l < 2 * poles; ++l) {
    freq(l) = nu * std::pow(ratio, double(l - poles));
  }
  return freq;
}

ProjectedRPASolution SolveProjectedRPA(
    const Eigen::VectorXd& delta, const Eigen::MatrixXd& M,
    double coupling_prefactor,
    const std::function<Eigen::MatrixXd(double)>& epsilon_i,
    const Eigen::VectorXd& frequencies, double tol, Logger& log,
    const std::string& label, ProjectedRPAOutput output) {
  const Index ntrans = M.rows();
  const Index nfreq = frequencies.size();
  const Eigen::ArrayXd sqrt_delta = delta.array().sqrt();

  // Orthonormal basis V of the span of the resolvent blocks
  //   B_l = (Delta^2 + nu_l^2)^-1 Delta^1/2 M eps(i nu_l)^-1,
  // block by block: each block (scaled to unit norm) is orthogonalised
  // against V (twice), and the directions of its remainder with singular
  // values above tol times the largest singular value of the first block
  // are added. Only one block (ntrans x naux) and V (ntrans x r) are held;
  // the eigenproblems are naux-sized.
  const double t = std::max(tol, 1e-7);  // resolution of the Gram route
  Eigen::MatrixXd V(ntrans, 0);
  double sv_ref = -1.0;
  for (Index l = 0; l < nfreq; ++l) {
    const double nu = frequencies(l);
    const Eigen::MatrixXd eps = epsilon_i(nu);
    const CholeskyFactor chol(eps);
    if (!chol.ok()) {
      throw std::runtime_error(
          "RPA: eps(i nu) is not positive definite in the projected RPA");
    }
    // M eps^-1 = (eps^-1 M^T)^T, eps symmetric
    Eigen::MatrixXd block = chol.Solve(M.transpose()).transpose();
    block.applyOnTheLeft((sqrt_delta / (delta.array().square() + nu * nu))
                             .matrix()
                             .asDiagonal());
    block /= block.norm();
    for (Index pass = 0; pass < 2 && V.cols() > 0; ++pass) {
      block.noalias() -= V * (V.transpose() * block);
    }
    const SymmetricEigenSystem gs = SymmetricEigen(block.transpose() * block);
    if (sv_ref < 0.0) {
      sv_ref = std::sqrt(std::max(gs.values.maxCoeff(), 0.0));
    }
    Index first = 0;
    while (first < gs.values.size() &&
           gs.values(first) <= t * t * sv_ref * sv_ref) {
      ++first;
    }
    const Index k = gs.values.size() - first;
    if (k == 0) {
      continue;
    }
    Eigen::MatrixXd add =
        block * (gs.vectors.rightCols(k) *
                 gs.values.tail(k).cwiseSqrt().cwiseInverse().asDiagonal());
    // reorthogonalise the new directions against V and among themselves
    if (V.cols() > 0) {
      add.noalias() -= V * (V.transpose() * add);
    }
    const SymmetricEigenSystem g2 = SymmetricEigen(add.transpose() * add);
    add =
        add * (g2.vectors * g2.values.cwiseSqrt().cwiseInverse().asDiagonal() *
               g2.vectors.transpose());
    V.conservativeResize(Eigen::NoChange, V.cols() + k);
    V.rightCols(k) = add;
  }
  const Index r = V.cols();

  // C projected: T = Y^T Delta Y + f (M^T Y)^T (M^T Y), Y = Delta^1/2 V
  // Reuse V for Y. For screening only, MY already contains everything
  // needed to transform the Ritz vectors into the auxiliary basis.
  V.applyOnTheLeft(sqrt_delta.matrix().asDiagonal());
  Eigen::MatrixXd MY = M.transpose() * V;
  Eigen::MatrixXd T = V.transpose() * delta.asDiagonal() * V;
  T.noalias() += coupling_prefactor * MY.transpose() * MY;
  const bool screening = output == ProjectedRPAOutput::ScreeningModes;
  if (screening) {
    V.resize(0, 0);
  } else {
    MY.resize(0, 0);
  }
  T = 0.5 * (T + T.transpose()).eval();
  XTP_LOG(Log::error, log) << TimeStamp() << " Projected RPA: subspace " << r
                           << " of " << ntrans << " transitions (" << nfreq
                           << " frequencies, tol " << tol << ")" << std::flush;
  XTP_LOG(Log::error, log) << TimeStamp()
                           << " Diagonalizing two-particle Hamiltonian "
                           << std::flush;
  const SymmetricEigenSystem es = SymmetricEigen(T);
  XTP_LOG(Log::error, log) << TimeStamp() << " Diagonalization done "
                           << std::flush;
  if (es.values.size() > 0 && es.values.minCoeff() <= 0.0) {
    XTP_LOG(Log::error, log)
        << TimeStamp()
        << " Detected non-positive eigenvalue: " << es.values.minCoeff()
        << std::flush;
    throw std::runtime_error("Detected non-positive eigenvalue.");
  }

  ProjectedRPASolution sol;
  sol.omega = es.values.cwiseSqrt();
  LogPoles(sol.omega, log, label);
  // (X+Y)_p = Delta^1/2 q_p / omega_p^1/2, q_p = V u_p
  sol.transitions = ntrans;
  Eigen::MatrixXd& result = screening ? sol.modes : sol.XpY;
  result.noalias() = (screening ? MY : V) * es.vectors;
  result *= sol.omega.cwiseSqrt().cwiseInverse().asDiagonal();
  return sol;
}

std::optional<ProjectedRPASolution> SolveProjectedRPAModes(
    Index transitions, double coupling_prefactor,
    const ProjectedRPAResponseSum& response, const Eigen::VectorXd& frequencies,
    double tol, Logger& log, const std::string& label) {
  using M = Eigen::MatrixXd;
  constexpr double epsilon = std::numeric_limits<double>::epsilon();
  constexpr double max_rounding = 1e-3;
  const Index nfreq = frequencies.size();
  const Eigen::VectorXd z = frequencies.array().square();
  const double t = std::max(tol, 1e-7);
  std::vector<M> F(nfreq), G(nfreq);  // F_l, normalised B_l^T B_l
  Eigen::VectorXd norm(nfreq);
  // coefficients of the basis: X[i] holds the columns from start[i] on
  std::vector<M> X(nfreq);
  std::vector<Index> start(nfreq, 0);
  M Y, s;  // A^T V (aux x r) and sum_j X_j / norm_j
  M T;
  Index r = 0;
  double sv_ref = -1.0;
  // rounding errors of the overlaps in units of epsilon; the difference
  // F_i - F_j cancels for close frequencies
  M error = M::Ones(nfreq, nfreq);

  auto use_stored_basis = [&](const std::string& reason) {
    XTP_LOG(Log::error, log)
        << TimeStamp() << " Projected RPA: " << reason << " (tol " << tol
        << ", " << nfreq
        << " frequencies), storing the basis in the space of transitions"
        << std::flush;
    return std::nullopt;
  };
  auto overlap = [&](Index i, Index j) -> M {
    if (i == j) {
      return G[i];
    }
    return (F[i] - F[j]) / ((z(j) - z(i)) * norm(i) * norm(j));
  };
  auto append = [](M& a, const M& b) {
    const Index n = a.cols();
    a.conservativeResize(b.rows(), n + b.cols());
    a.rightCols(b.cols()) = b;
  };
  // G x for x with blocks 0..l
  auto apply = [&](const std::vector<M>& x, Index l) {
    std::vector<M> y(l + 1);
    for (Index i = 0; i <= l; ++i) {
      y[i] = G[i] * x[i];
    }
    for (Index i = 0; i <= l; ++i) {
      for (Index j = 0; j < i; ++j) {
        const M o = overlap(i, j);
        y[i].noalias() += o * x[j];
        y[j].noalias() += o * x[i];
      }
    }
    return y;
  };

  for (Index l = 0; l < nfreq; ++l) {
    Index naux = 0;
    {
      const M P = response([&](const Eigen::ArrayXd& d) {
        return (d / (d.square() + z(l))).eval();
      });
      naux = P.rows();
      M eps = coupling_prefactor * P;
      eps.diagonal().array() += 1.0;
      const CholeskyFactor chol(eps);
      if (!chol.ok()) {
        throw std::runtime_error(
            "RPA: eps(i nu) is not positive definite in the projected RPA");
      }
      const M E = chol.Solve(M::Identity(naux, naux));
      F[l] = P * E;  // not (1 - E)/f, which cancels at large nu
      F[l] = 0.5 * (F[l] + F[l].transpose()).eval();
      const M Q = response([&](const Eigen::ArrayXd& d) {
        return (d / (d.square() + z(l)).square()).eval();
      });
      G[l] = E * Q * E;
      G[l] = 0.5 * (G[l] + G[l].transpose()).eval();
      norm(l) = std::sqrt(G[l].trace());
      G[l] /= norm(l) * norm(l);
    }
    start[l] = r;
    // The overlaps with the previous blocks have to resolve the smallest
    // norm^2 that is kept, (t sv_ref)^2.
    // Written without a division, which would be by zero for equal frequencies.
    for (Index i = 0; i < l; ++i) {
      const double size = F[i].norm() + F[l].norm();
      const double distance = std::abs(z(l) - z(i)) * norm(i) * norm(l);
      if (!(epsilon * size <
            max_rounding * t * t * sv_ref * sv_ref * distance)) {
        return use_stored_basis("frequencies too close for the threshold");
      }
      error(i, l) = size / distance;
      error(l, i) = error(i, l);
    }
    // remainder of block l after projection onto the basis
    M R = M::Zero(r, naux);
    for (Index i = 0; i < l; ++i) {
      R.bottomRows(r - start[i]).noalias() += X[i].transpose() * overlap(i, l);
    }
    M S = G[l];
    if (r > 0) {
      S.noalias() -= R.transpose() * R;
    }
    const SymmetricEigenSystem gs = SymmetricEigen(0.5 * (S + S.transpose()));
    if (sv_ref < 0.0) {
      sv_ref = std::sqrt(std::max(gs.values.maxCoeff(), 0.0));
    }
    Index first = 0;
    while (first < gs.values.size() &&
           gs.values(first) <= t * t * sv_ref * sv_ref) {
      ++first;
    }
    const Index k = gs.values.size() - first;
    if (k == 0) {
      X[l].resize(naux, 0);
      continue;
    }
    std::vector<M> x(l + 1);
    x[l] = gs.vectors.rightCols(k) *
           gs.values.tail(k).cwiseSqrt().cwiseInverse().asDiagonal();
    const M RL = R * x[l];
    for (Index i = 0; i < l; ++i) {
      x[i].noalias() = -X[i] * RL.bottomRows(r - start[i]);
    }
    // reorthogonalise against the basis and among the new vectors
    for (Index pass = 0; pass < 2; ++pass) {
      const std::vector<M> gx = apply(x, l);
      M N = M::Zero(k, k);
      for (Index i = 0; i <= l; ++i) {
        N.noalias() += x[i].transpose() * gx[i];
      }
      if (r > 0) {
        M C = M::Zero(r, k);
        for (Index i = 0; i < l; ++i) {
          C.bottomRows(r - start[i]).noalias() += X[i].transpose() * gx[i];
        }
        for (Index i = 0; i < l; ++i) {
          x[i].noalias() -= X[i] * C.bottomRows(r - start[i]);
        }
        N.noalias() -= C.transpose() * C;
      }
      const SymmetricEigenSystem g2 = SymmetricEigen(0.5 * (N + N.transpose()));
      if (!(g2.values.array() > 0.0).all()) {
        return use_stored_basis("overlap matrix not positive definite");
      }
      const M h = g2.vectors *
                  g2.values.cwiseSqrt().cwiseInverse().asDiagonal() *
                  g2.vectors.transpose();
      for (Index i = 0; i <= l; ++i) {
        x[i] = (x[i] * h).eval();
      }
    }
    // rounding error of the norms of the new vectors
    M xnorm(l + 1, k);
    for (Index i = 0; i <= l; ++i) {
      xnorm.row(i) = x[i].colwise().norm();
    }
    const double rounding =
        epsilon * (error.topLeftCorner(l + 1, l + 1) * xnorm)
                      .cwiseProduct(xnorm)
                      .colwise()
                      .sum()
                      .maxCoeff();
    if (!(rounding < max_rounding)) {
      std::ostringstream reason;
      reason << "estimated rounding error " << rounding << " too large";
      return use_stored_basis(reason.str());
    }
    M y = M::Zero(naux, k), sn = M::Zero(naux, k);
    for (Index i = 0; i <= l; ++i) {
      y.noalias() += F[i] * x[i] / norm(i);
      sn.noalias() += x[i] / norm(i);
    }
    std::vector<M> gx = apply(x, l);
    for (Index i = 0; i <= l; ++i) {
      append(X[i], x[i]);
      x[i].resize(0, 0);
    }
    append(Y, y);
    append(s, sn);
    // rows of the projected H for the new vectors
    M row = y.transpose() * s;
    for (Index i = 0; i <= l; ++i) {
      row.rightCols(r + k - start[i]).noalias() -=
          z(i) * gx[i].transpose() * X[i];
    }
    M grown(r + k, r + k);
    if (r > 0) {
      grown.topLeftCorner(r, r) = T;
    }
    grown.bottomRows(k) = row;
    grown.topRightCorner(r, k) = row.leftCols(r).transpose();
    T = std::move(grown);
    r += k;
  }
  for (Index l = 0; l < nfreq; ++l) {
    F[l].resize(0, 0);
    G[l].resize(0, 0);
    X[l].resize(0, 0);
  }
  s.resize(0, 0);
  T = 0.5 * (T + T.transpose()).eval();
  XTP_LOG(Log::error, log) << TimeStamp() << " Projected RPA: subspace " << r
                           << " of " << transitions << " transitions (" << nfreq
                           << " frequencies, tol " << tol
                           << ", no transition-space basis)" << std::flush;
  const SymmetricEigenSystem es = SymmetricEigen(T);
  T.resize(0, 0);
  if (!(es.values.array() > 0.0).all()) {
    return use_stored_basis("non-positive eigenvalue");
  }
  ProjectedRPASolution sol;
  sol.transitions = transitions;
  sol.omega = es.values.cwiseSqrt();
  LogPoles(sol.omega, log, label);
  sol.modes.noalias() = Y * es.vectors;
  sol.modes *= sol.omega.cwiseSqrt().cwiseInverse().asDiagonal();
  return sol;
}

}  // namespace xtp
}  // namespace votca
