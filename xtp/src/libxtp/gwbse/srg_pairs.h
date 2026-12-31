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

#pragma once
#ifndef VOTCA_XTP_SRG_PAIRS_H
#define VOTCA_XTP_SRG_PAIRS_H

// Standard includes
#include <vector>

// Local VOTCA includes
#include "votca/xtp/eigen.h"

namespace votca {
namespace xtp {

/**
 * \brief SRG-regularized pole sums for all pairs of levels.
 *
 * Accumulates, for external energies w and poles z_i with factors c_i and
 * residues R_iq,
 *   T_pq = sum_i c_i R_ip R_iq g(w_p - z_i, w_q - z_i),
 *   g(a, b) = (a + b) / (a^2 + b^2) (1 - exp(-s (a^2 + b^2))).
 *
 * g is an entire function of z that varies on the scale
 * l(z) = sqrt(d^2 + 1/(2s)), d the distance of z to the nearest w. Poles in an
 * interval much shorter than l are therefore represented by K Chebyshev
 * points z_k with Lagrange weights L_k,
 *   T_pq = sum_k g(w_p - z_k, w_q - z_k) sum_i L_k(z_i) c_i R_ip R_iq,
 * so that the sums over the poles are matrix products and the exponential is
 * needed at the points only. Intervals with at most K poles are summed
 * exactly. Interval length and K are chosen such that the error of T_pq is
 * at most 2e-9 sqrt(2s) sum_i |c_i R_ip R_iq|. In practice the errors of the
 * intervals average out (1e-9 Ha and below for s = 100 to 500 Ha^-2).
 */
class SRGPairs {
 public:
  /// active: only pairs with at least one active level are calculated (empty:
  /// all pairs)
  SRGPairs(const Eigen::VectorXd& w, double s, const std::vector<char>& active);

  /// The level belonging to column k of the residues passed to Add
  Index Level(Index k) const { return order_[k]; }
  Index size() const { return Index(order_.size()); }

  /// Adds poles in ascending order of z. R: poles x levels, columns as in
  /// Level(). Parallel inside.
  void Add(const Eigen::VectorXd& z, const Eigen::VectorXd& c,
           const Eigen::MatrixXd& R);

  /// result_pq = prefactor T_pq for the calculated pairs, the other elements
  /// are left unchanged
  void Write(double prefactor, Eigen::MatrixXd& result) const;

 private:
  struct Interval {
    Index first, size;
    double low, length;
  };
  double Scale(double z) const;
  std::vector<Interval> Split(const Eigen::VectorXd& z, double alpha) const;

  std::vector<Index> order_;  // active levels first
  Index nactive_;
  Eigen::VectorXd w_;           // in this order
  std::vector<double> sorted_;  // ascending
  double s_;
  std::vector<Eigen::MatrixXd> sums_;  // per thread, lower trapezoid
};

}  // namespace xtp
}  // namespace votca

#endif  // VOTCA_XTP_SRG_PAIRS_H
