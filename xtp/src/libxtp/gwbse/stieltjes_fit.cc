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
#include <cmath>
#include <complex>
#include <stdexcept>

// Local VOTCA includes
#include "votca/xtp/stieltjes_fit.h"

namespace votca {
namespace xtp {
namespace stieltjes_fit {

bool Pade(const Eigen::VectorXd& y, const Eigen::VectorXd& g, Index K,
          Eigen::VectorXd& x, Eigen::VectorXd& b) {
  const double ys = y.maxCoeff() > 0.0 ? y.maxCoeff() : 1.0;
  const Eigen::VectorXd t = y / ys;  // scaled abscissae
  Eigen::MatrixXd L(2 * K, 2 * K);
  Eigen::VectorXd rhs(2 * K);
  for (Index l = 0; l < 2 * K; ++l) {
    for (Index j = 0; j < K; ++j) {
      L(l, j) = std::pow(t(l), double(j));              // p_j
      L(l, K + j) = -g(l) * std::pow(t(l), double(j));  // q_j
    }
    rhs(l) = g(l) * std::pow(t(l), double(K));
  }
  const Eigen::VectorXd sol = L.colPivHouseholderQr().solve(rhs);
  if (!sol.allFinite()) {
    return false;
  }
  // companion matrix of Q(t) = t^K + sum q_j t^j
  Eigen::MatrixXd Cm = Eigen::MatrixXd::Zero(K, K);
  for (Index j = 0; j < K; ++j) {
    Cm(0, j) = -sol(K + K - 1 - j);
    if (j + 1 < K) {
      Cm(j + 1, j) = 1.0;
    }
  }
  Eigen::EigenSolver<Eigen::MatrixXd> es(Cm, false);
  x.resize(K);
  b.resize(K);
  for (Index j = 0; j < K; ++j) {
    const std::complex<double> r = es.eigenvalues()(j);
    if (std::abs(r.imag()) > 1e-8 * (1.0 + std::abs(r.real())) ||
        !(r.real() < 0.0)) {
      return false;
    }
    const double tr = r.real();
    double P = 0.0, dQ = double(K) * std::pow(tr, double(K - 1));
    for (Index i = 0; i < K; ++i) {
      P += sol(i) * std::pow(tr, double(i));
      if (i > 0) {
        dQ += double(i) * sol(K + i) * std::pow(tr, double(i - 1));
      }
    }
    // residue of P/Q at t = tr is -b/ys in scaled units: g = -b/(y + x)
    // = -(b/ys)/(t - tr)
    const double bj = -P / dQ * ys;
    if (!(bj > 0.0)) {
      return false;
    }
    x(j) = -tr * ys;
    b(j) = bj;
  }
  return true;
}

ModePoles FitModes(const Eigen::VectorXd& nu, const Eigen::MatrixXd& F, Index K,
                   double min_weight) {
  if (nu.size() != 2 * K || F.cols() != 2 * K) {
    throw std::runtime_error("stieltjes_fit::FitModes: need 2K frequencies");
  }
  const Index n = F.rows();
  const Eigen::VectorXd y = nu.array().square().matrix();
  ModePoles out;
  out.omega = Eigen::MatrixXd::Ones(n, K);
  out.a = Eigen::MatrixXd::Zero(n, K);
  Eigen::Matrix<Index, Eigen::Dynamic, 1> used =
      Eigen::Matrix<Index, Eigen::Dynamic, 1>::Zero(n);
#pragma omp parallel for schedule(dynamic)
  for (Index i = 0; i < n; ++i) {
    if (-F(i, 0) < min_weight) {
      continue;
    }
    for (Index k = K; k >= 1; --k) {
      Eigen::VectorXd yk(2 * k), gk(2 * k);
      yk(0) = 0.0;
      gk(0) = F(i, 0);
      for (Index l = 1; l < 2 * k; ++l) {
        yk(l) = y(l + K - k);
        gk(l) = F(i, l + K - k);
      }
      Eigen::VectorXd xj, bj;
      if (Pade(yk, gk, k, xj, bj)) {
        for (Index j = 0; j < k; ++j) {
          out.omega(i, j) = std::sqrt(xj(j));
          out.a(i, j) = bj(j) / out.omega(i, j);  // b = a Omega
        }
        used(i) = k;
        break;
      }
    }
  }
  for (Index i = 0; i < n; ++i) {
    if (-F(i, 0) >= min_weight) {
      out.reduced += (used(i) > 0 && used(i) < K);
      out.failed += (used(i) == 0);
    }
  }
  return out;
}

Eigen::VectorXd Frequencies(Index K, double nu, double ratio) {
  if (K < 1) {
    throw std::runtime_error("stieltjes_fit: the number of poles must be >= 1");
  }
  Eigen::VectorXd freq(2 * K);
  freq(0) = 0.0;
  for (Index l = 1; l < 2 * K; ++l) {
    freq(l) = nu * std::pow(ratio, double(l - K));
  }
  return freq;
}

}  // namespace stieltjes_fit
}  // namespace xtp
}  // namespace votca
