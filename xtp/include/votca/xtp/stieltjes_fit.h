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
#ifndef VOTCA_XTP_STIELTJES_FIT_H
#define VOTCA_XTP_STIELTJES_FIT_H

// Local VOTCA includes
#include "eigen.h"

namespace votca {
namespace xtp {
namespace stieltjes_fit {

/// K-pole fit of a Stieltjes function g(y) = -sum_j b_j / (y + x_j)
/// (y = nu^2, x_j = Omega_j^2 > 0, b_j > 0) by rational interpolation at the
/// 2K points y (y(0) = 0 gives the exact static limit): g = P/Q with deg P =
/// K-1 and Q monic of degree K, a linear system in the coefficients (a
/// multipoint Pade approximant). The poles are -roots of Q, b_j =
/// -P(-x_j)/Q'(-x_j). Returns false if a pole is not real and negative or a
/// weight not positive.
bool Pade(const Eigen::VectorXd& y, const Eigen::VectorXd& g, Index K,
          Eigen::VectorXd& x, Eigen::VectorXd& b);

/// Poles of the modes i of a screened interaction, eps^-1_ii(i nu) - 1 =
/// -sum_j a_ij Omega_ij / (nu^2 + Omega_ij^2), from its values F(i, l) at the
/// 2K imaginary frequencies nu(l) (nu(0) = 0). Modes whose K-pole interpolant
/// is not a Stieltjes function get fewer poles (the static point and the 2k-1
/// frequencies nearest the middle); modes with static weight -F(i,0) <
/// min_weight are dropped (a = 0), as in the plasmon-pole model.
struct ModePoles {
  Eigen::MatrixXd omega;  // modes x K (unused poles: 1)
  Eigen::MatrixXd a;      // modes x K (unused poles: 0)
  Index reduced = 0;      // modes with fewer than K poles
  Index failed = 0;       // modes without any fit (dropped)
};
ModePoles FitModes(const Eigen::VectorXd& nu, const Eigen::MatrixXd& F, Index K,
                   double min_weight = 1e-5);

/// The imaginary frequencies 0 and nu * ratio^(l - K), l = 1..2K-1
Eigen::VectorXd Frequencies(Index K, double nu, double ratio);

}  // namespace stieltjes_fit
}  // namespace xtp
}  // namespace votca

#endif  // VOTCA_XTP_STIELTJES_FIT_H
