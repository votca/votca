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
#include <stdexcept>
#include <string>

// Local VOTCA includes
#include "sigma_prpa.h"
#include "votca/xtp/threecenter.h"

namespace votca {
namespace xtp {

Eigen::VectorXd Sigma_PRPA::Frequencies(Index poles, double nu, double ratio) {
  if (poles < 1) {
    throw std::runtime_error("Sigma_PRPA: gw.prpa.poles must be at least 1");
  }
  Eigen::VectorXd freq(2 * poles);
  freq(0) = 0.0;
  for (Index l = 1; l < 2 * poles; ++l) {
    freq(l) = nu * std::pow(ratio, double(l - poles));
  }
  return freq;
}

RPA::rpa_eigensolution Sigma_PRPA::SolveRPA() {
  const Eigen::VectorXd freq =
      Frequencies(opt_.prpa_poles, opt_.prpa_nu, opt_.prpa_ratio);
  RPA::rpa_eigensolution sol =
      rpa_.Diagonalize_H2p_Projected(freq, opt_.prpa_tol);
  subspace_ = sol.omega.size();
  transitions_ = sol.XpY.rows();
  return sol;
}

std::string Sigma_PRPA::ScreeningSummary() const {
  if (transitions_ == 0) {
    return "";
  }
  return "projected RPA: " + std::to_string(subspace_) + " poles for " +
         std::to_string(transitions_) + " transitions";
}

}  // namespace xtp
}  // namespace votca
