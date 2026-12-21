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
 * The same pole form as Sigma_Exact, with the RPA poles and (X+Y) of the
 * two-particle problem projected onto the span of the resolvents
 * (C + nu_l^2)^-1 P at 2 prpa_poles imaginary frequencies
 * (RPA::Diagonalize_H2p_Projected). Only eps(i nu_l) is built and inverted;
 * the full RPA problem is never set up. W_c is exact at the frequencies,
 * the mode-mode coupling is kept, poles are real and positive. Everything
 * after the poles (residues, diagonal and off-diagonal Sigma, QSGW, the
 * sigma dump) is that of Sigma_Exact.
 */
class Sigma_PRPA final : public Sigma_Exact {
 public:
  Sigma_PRPA(TCMatrix_gwbse& Mmn, RPA& rpa) : Sigma_Exact(Mmn, rpa) {};

  std::string ScreeningSummary() const final;

  /// The imaginary frequencies of the projection for the options
  static Eigen::VectorXd Frequencies(Index poles, double nu, double ratio);

 protected:
  RPA::rpa_eigensolution SolveRPA() final;

 private:
  Index subspace_ = 0;
  Index transitions_ = 0;
};
}  // namespace xtp
}  // namespace votca

#endif  // VOTCA_XTP_SIGMA_PRPA_H
