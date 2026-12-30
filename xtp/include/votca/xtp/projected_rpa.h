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
#ifndef VOTCA_XTP_PROJECTED_RPA_H
#define VOTCA_XTP_PROJECTED_RPA_H

// Standard includes
#include <functional>

// Local VOTCA includes
#include "eigen.h"
#include "logger.h"

namespace votca {
namespace xtp {

enum class ProjectedRPAOutput { TransitionVectors, ScreeningModes };

/**
 * \brief The RPA pole problem projected onto a rational Krylov subspace
 * (projected RPA), shared by the closed-shell RPA and RPA_UKS.
 *
 * With Delta the transition energies (A-B), M the transition integrals
 * (transitions x aux) and f the coupling prefactor (4 closed shell, 2 for
 * explicit alpha and beta transitions), C = Delta^1/2 (Delta + f M M^T)
 * Delta^1/2 and W_c(i nu) ~ P^T (C + nu^2)^-1 P with P = Delta^1/2 M. The
 * subspace is spanned by the blocks (C + nu_l^2)^-1 P, which by the
 * Woodbury identity are (Delta^2 + nu_l^2)^-1 Delta^1/2 M eps(i nu_l)^-1:
 * only the aux-sized eps(i nu_l) (from the caller, the same normalisation
 * as the RPA's own epsilon) are inverted and C is never built. Each block is
 * scaled to unit norm and orthogonalised against the basis (twice); its
 * directions with singular values above tol times the largest singular
 * value of the first block are added. C projected onto the basis gives the
 * poles omega_p and XpY = Delta^1/2 V u_p omega_p^-1/2 (transitions x r).
 */
struct ProjectedRPASolution {
  Eigen::VectorXd omega;
  Index transitions;
  // Only the requested matrix is populated.
  Eigen::MatrixXd XpY;
  Eigen::MatrixXd modes;  // M^T (X+Y), aux x r
};

ProjectedRPASolution SolveProjectedRPA(
    const Eigen::VectorXd& delta, const Eigen::MatrixXd& M,
    double coupling_prefactor,
    const std::function<Eigen::MatrixXd(double)>& epsilon_i,
    const Eigen::VectorXd& frequencies, double tol, Logger& log,
    const std::string& label,
    ProjectedRPAOutput output = ProjectedRPAOutput::TransitionVectors);

/// The imaginary frequencies of the projection: 0 and
/// nu * ratio^(l - poles), l = 1 .. 2 poles - 1
Eigen::VectorXd ProjectedRPAFrequencies(Index poles, double nu, double ratio);

}  // namespace xtp
}  // namespace votca

#endif  // VOTCA_XTP_PROJECTED_RPA_H
