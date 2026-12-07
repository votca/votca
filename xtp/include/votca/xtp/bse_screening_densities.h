/*
 *            Copyright 2009-2020 The VOTCA Development Team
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
#ifndef VOTCA_XTP_BSE_SCREENING_DENSITIES_H
#define VOTCA_XTP_BSE_SCREENING_DENSITIES_H

// Standard includes
#include <utility>
#include <vector>

// Local VOTCA includes
#include "bse_operator_kernels.h"
#include "eigen.h"
#include "screening_kernels.h"
#include "threecenter.h"

namespace votca {
namespace xtp {

/// State matrices G of the screened BSE terms, so that for any screened
/// interaction W (symmetric, in the auxiliary frame of M)
///   <A|Hd|B>  = -sum_PQ W_PQ G_PQ   (DirectTermDensity),
///   <A|Hd2|B> = -sum_PQ W_PQ G_PQ   (CouplingTermDensity),
/// with Hd(v1c1, v2c2) = -M[c1](c2,:) W M[v1](v2,:)^T and
/// Hd2(v1c1, v2c2) = -M[v1](c2,:) W M[c1](v2,:)^T on one window (one spin
/// block for UKS). Coefficient vectors use the pair index v * ctotal + c.
/// bytes bounds the intermediates of one pass over the hole levels.
namespace bse_screening {

/// G = sum over the pairs (A, B) of the direct-term state matrices
Eigen::MatrixXd DirectTermDensity(
    const TCMatrix_gwbse& Mmn, const BSEWindow& w,
    const std::vector<
        std::pair<const Eigen::VectorXd*, const Eigen::VectorXd*>>& pairs,
    double bytes);

/// G of the coupling term for the pair (A, B)
Eigen::MatrixXd CouplingTermDensity(const TCMatrix_gwbse& Mmn,
                                    const BSEWindow& w,
                                    const Eigen::VectorXd& A,
                                    const Eigen::VectorXd& B, double bytes);

/// sum_PQ W_PQ G_PQ for W = vectors diag(values) vectors^T
double ContractScreened(const SymmetricEigenSystem& W,
                        const Eigen::MatrixXd& G);

/// Screened interaction from a dielectric matrix: its eigenvectors and the
/// inverse eigenvalues, with eigenvalues <= 1e-8 set to zero (as before).
/// At a real frequency above the first pole of the response epsilon(w) has
/// negative eigenvalues; they are dropped, which is not W(w) there, and
/// inverting them puts W next to its poles (the perturbative correction
/// becomes erratic). Their number is returned in n_negative so that callers
/// can flag such states.
SymmetricEigenSystem InverseDielectric(const Eigen::MatrixXd& epsilon,
                                       Index* n_negative = nullptr);

}  // namespace bse_screening
}  // namespace xtp
}  // namespace votca

#endif  // VOTCA_XTP_BSE_SCREENING_DENSITIES_H
