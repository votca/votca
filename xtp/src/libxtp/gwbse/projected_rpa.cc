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
#include <sstream>
#include <stdexcept>

// VOTCA includes
#include <votca/tools/constants.h>

// Local VOTCA includes
#include "votca/xtp/projected_rpa.h"
#include "votca/xtp/screening_kernels.h"

namespace votca {
namespace xtp {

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
  {
    std::ostringstream oss;
    oss << TimeStamp() << " " << label
        << " projected H2p poles (first 20, eV): ";
    const Index nprint = std::min<Index>(20, sol.omega.size());
    for (Index i = 0; i < nprint; ++i) {
      oss << std::fixed << std::setprecision(6)
          << tools::conv::hrt2ev * sol.omega(i);
      if (i + 1 < nprint) {
        oss << ", ";
      }
    }
    XTP_LOG(Log::error, log) << oss.str() << std::flush;
  }
  // (X+Y)_p = Delta^1/2 q_p / omega_p^1/2, q_p = V u_p
  sol.transitions = ntrans;
  Eigen::MatrixXd& result = screening ? sol.modes : sol.XpY;
  result.noalias() = (screening ? MY : V) * es.vectors;
  result *= sol.omega.cwiseSqrt().cwiseInverse().asDiagonal();
  return sol;
}

}  // namespace xtp
}  // namespace votca
