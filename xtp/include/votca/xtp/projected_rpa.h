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
#include <optional>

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

/// The matrix sum_t M_t^T w(Delta_t) M_t over all transitions t (aux x aux)
/// for weights w given as a function of the transition energies.
using ProjectedRPAResponseSum = std::function<Eigen::MatrixXd(
    const std::function<Eigen::ArrayXd(const Eigen::ArrayXd&)>& weight)>;

/**
 * \brief Poles and screening modes of the projected RPA without any array in
 * the space of transitions.
 *
 * With A = Delta^1/2 M, H = Delta^2 + f A A^T, z = nu^2, the resolvent blocks
 * of SolveProjectedRPA are B_l = (H + z_l)^-1 A. With
 *   P_l = A^T (Delta^2 + z_l)^-1 A,  eps_l = 1 + f P_l,
 *   F_l = A^T B_l = P_l eps_l^-1
 * all matrices needed for the projection follow from aux-sized sums:
 *   B_i^T B_j = (F_i - F_j) / (z_j - z_i)            (i != j)
 *   B_l^T B_l = eps_l^-1 A^T (Delta^2 + z_l)^-2 A eps_l^-1
 *   B_i^T H B_j = F_i - z_j B_i^T B_j .
 * The orthonormal basis is held as coefficients x in the blocks, and its
 * directions are selected as in SolveProjectedRPA. Memory: 2 aux^2 per
 * frequency, about 2K aux x r coefficients and r x r matrices for the
 * reduced eigenproblem. Only modes is populated in the result.
 *
 * The norms of the basis vectors are sums x_i^T B_i^T B_j x_j. Their rounding
 * errors are estimated as epsilon sum_ij e_ij |x_i| |x_j|, with e_ii = 1 and
 * e_ij = (|F_i| + |F_j|) / |z_j - z_i| for normalised blocks. The estimate
 * grows as the threshold tol is lowered, frequencies are added or two
 * frequencies approach each other. If it exceeds 1e-3, or a matrix that has to
 * be positive definite is not, nothing is returned, and SolveProjectedRPA with
 * a basis stored in the space of transitions has to be used. (Deviations
 * between the two in all diagonal G0W0 levels of water, CO and benzene: at
 * most 0.04 meV for estimates below 1e-3, high virtual levels start to change
 * at 4e-3.)
 */
std::optional<ProjectedRPASolution> SolveProjectedRPAModes(
    Index transitions, double coupling_prefactor,
    const ProjectedRPAResponseSum& response, const Eigen::VectorXd& frequencies,
    double tol, Logger& log, const std::string& label);

/// The imaginary frequencies of the projection: 0 and
/// nu * ratio^(l - poles), l = 1 .. 2 poles - 1
Eigen::VectorXd ProjectedRPAFrequencies(Index poles, double nu, double ratio);

}  // namespace xtp
}  // namespace votca

#endif  // VOTCA_XTP_PROJECTED_RPA_H
