/*
 *            Copyright 2009-2023 The VOTCA Development Team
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

#include <Eigen/Core>
#include <stdexcept>
#include <string>

namespace votca {
namespace xtp {

// Only change the external frequencies. Internal poles and screening must
// continue to use the current spectrum, including for the SRG extension.
template <class Sigma>
Eigen::MatrixXd QSGWStaticCorrelation(const Sigma& sigma,
                                      const Eigen::VectorXd& energies,
                                      Eigen::Index nocc,
                                      const std::string& mapping,
                                      const std::string& regularization,
                                      double s) {
  const bool midgap = mapping == "ksf2";
  const bool zero = mapping == "ksf2_zero";
  if (!midgap && !zero && mapping != "ksf1") {
    throw std::runtime_error("Unknown QSGW mapping: " + mapping);
  }
  if (midgap && (nocc < 1 || nocc >= energies.size())) {
    throw std::runtime_error("KSF2 requires a HOMO and LUMO in the QP window");
  }
  Eigen::VectorXd frequencies = energies;
  if (midgap) {
    frequencies.setConstant(0.5 * (energies[nocc - 1] + energies[nocc]));
  } else if (zero) {
    frequencies.setZero();
  }
  if (regularization == "srg") {
    Eigen::MatrixXd result = sigma.CalcCorrelationSRG(frequencies, s);
    if (midgap || zero) {
      // Preserve the SRG diagonal, including its finite pole limit.
      result.diagonal() = sigma.CalcCorrelationSRG(energies, s).diagonal();
    }
    return result;
  }
  Eigen::MatrixXd result = sigma.CalcCorrelationOffDiag(frequencies);
  result.diagonal() = sigma.CalcCorrelationDiag(energies);
  return result;
}

}  // namespace xtp
}  // namespace votca
