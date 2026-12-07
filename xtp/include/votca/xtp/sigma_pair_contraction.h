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
#ifndef VOTCA_XTP_SIGMA_PAIR_CONTRACTION_H
#define VOTCA_XTP_SIGMA_PAIR_CONTRACTION_H

// Standard includes
#include <functional>

// Local VOTCA includes
#include "eigen.h"
#include "threecenter.h"

namespace votca {
namespace xtp {

/// A(m,n) = sum_{l < nrows, P} X_m(l,P) M_n(l,P) for all pairs of the
/// qptotal QP levels, M_n = Mmn[n + qpoffset], X_m from makeX(m, X)
/// (nrows x auxsize). Matrix products over blocks of m (block_bytes of X)
/// and chunks of the auxiliary index (chunk_bytes of gathered M), so the
/// three-centre integrals are streamed a few times instead of once per
/// pair. Used by Sigma_base and Sigma_base_UKS.
Eigen::MatrixXd SigmaPairContraction(
    const TCMatrix_gwbse& Mmn, Index qpoffset, Index qptotal, Index nrows,
    const std::function<void(Index, Eigen::MatrixXd&)>& makeX,
    double block_bytes, double chunk_bytes);

}  // namespace xtp
}  // namespace votca

#endif  // VOTCA_XTP_SIGMA_PAIR_CONTRACTION_H
