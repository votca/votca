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
#ifndef VOTCA_XTP_NTO_H
#define VOTCA_XTP_NTO_H

// Standard includes
#include <string>
#include <vector>

// Local VOTCA includes
#include "votca/xtp/eigen.h"
#include "votca/xtp/qmstate.h"

namespace votca {
namespace xtp {

class Orbitals;

/// Natural transition orbitals (Martin, J. Chem. Phys. 118, 4775 (2003)) of
/// one spin channel of an exciton: the SVD T = U diag(sigma) V^T of the
/// excitation amplitudes T(v, c) of the BSE eigenvector X (normalized to 1
/// over all channels; the de-excitation part Y of the full BSE is ignored,
/// as in other codes). hole = C_v U, particle = C_c V (AO coefficients);
/// weights = sigma^2, so that the weights of all channels sum to 1.
struct NTOChannel {
  std::string spin;  // "alpha", "beta" (UKS) or "" (closed shell)
  Eigen::VectorXd weights;
  Eigen::MatrixXd hole;
  Eigen::MatrixXd particle;
};

/// NTOs of one channel from the column-major (c, v) amplitude block x
/// (nc x nv, the layout of the BSE vectors) and the MO coefficients of the
/// valence (nbasis x nv) and conduction (nbasis x nc) window orbitals
NTOChannel ChannelNTOs(const Eigen::Ref<const Eigen::VectorXd>& x, Index nv,
                       Index nc, const Eigen::MatrixXd& C_v,
                       const Eigen::MatrixXd& C_c);

/// Weights only of one channel (no orbitals), from the (c, v) block x
NTOChannel ChannelNTOWeights(const Eigen::Ref<const Eigen::VectorXd>& x,
                             Index nv, Index nc, const std::string& spin = "");

/// NTOs of exciton state (0-based) of the given type (Singlet, Triplet:
/// one channel; ExcitonUKS: alpha and beta channels); weights normalized
/// over all channels
std::vector<NTOChannel> ExcitonNTOs(const Orbitals& orb, QMStateType type,
                                    Index state);

/// Weights only (no AO coefficients), for many states
std::vector<NTOChannel> ExcitonNTOWeights(const Orbitals& orb, QMStateType type,
                                          Index state);

/// "beta 95.1% 2.3% | alpha 1.2%  (PR 1.11)": leading weights per channel
/// (above min_weight) and the participation ratio (sum w)^2 / sum w^2 over
/// all pairs, the effective number of hole-particle pairs
std::string NTOSummary(const std::vector<NTOChannel>& ntos,
                       double min_weight = 0.01);

}  // namespace xtp
}  // namespace votca

#endif  // VOTCA_XTP_NTO_H
