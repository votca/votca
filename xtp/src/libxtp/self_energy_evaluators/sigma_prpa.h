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
#ifndef VOTCA_XTP_SIGMA_PRPA_H
#define VOTCA_XTP_SIGMA_PRPA_H

// Local VOTCA includes
#include "sigma_exact.h"

namespace votca {
namespace xtp {

/**
 * \brief Correlation self-energy with the projected RPA (sigma_integrator
 * prpa).
 *
 * Project the two-particle problem onto the span of the resolvents
 * (C + nu_l^2)^-1 P at 2 prpa_poles imaginary frequencies. Obtain the
 * auxiliary modes directly from the projected coefficients without
 * reconstructing transition eigenvectors. W_c interpolates the samples
 * when the resolvent blocks are retained without truncation. Residues
 * and self-energy evaluation are shared with Sigma_Exact.
 */
class Sigma_PRPA final : public Sigma_Exact {
 public:
  Sigma_PRPA(TCMatrix_gwbse& Mmn, RPA& rpa) : Sigma_Exact(Mmn, rpa) {};

  std::string ScreeningSummary() const final;

  /// The imaginary frequencies of the projection for the options
  static Eigen::VectorXd Frequencies(Index poles, double nu, double ratio);

 protected:
  Eigen::VectorXd SolveRPA(Eigen::MatrixXd& modes) final;

 private:
  Index subspace_ = 0;
  Index transitions_ = 0;
};
}  // namespace xtp
}  // namespace votca

#endif  // VOTCA_XTP_SIGMA_PRPA_H
