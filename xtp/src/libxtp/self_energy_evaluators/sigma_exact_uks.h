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
#ifndef VOTCA_XTP_SIGMA_EXACT_UKS_H
#define VOTCA_XTP_SIGMA_EXACT_UKS_H

#include "residue_blocks.h"
#include "votca/xtp/rpa_uks.h"
#include "votca/xtp/sigma_base_uks.h"

namespace votca {
namespace xtp {

class Sigma_Exact_UKS : public Sigma_base_UKS {
 public:
  Sigma_Exact_UKS(TCMatrix_gwbse_spin& Mmn, RPA_UKS& rpa,
                  TCMatrix::SpinChannel spin)
      : Sigma_base_UKS(Mmn, rpa, spin) {}

  void PrepareScreening() final;
  void UpdateSRGPairs(const Eigen::VectorXd& frequencies, double s,
                      const std::vector<char>& mask,
                      Eigen::MatrixXd& result) const final;

  double CalcCorrelationDiagElement(Index gw_level,
                                    double frequency) const final;

  double CalcCorrelationDiagElementDerivative(Index gw_level,
                                              double frequency) const final;
  /// All frequencies of a level in one pass (see exact_pole_sums)
  Eigen::VectorXd CalcCorrelationDiagElements(
      Index gw_level, const Eigen::VectorXd& frequencies) const final;

  double CalcCorrelationOffDiagElement(Index gw_level1, Index gw_level2,
                                       double frequency1,
                                       double frequency2) const final;

  bool HasPoleForm() const final { return true; }
  /// residues of the level (B x S), no mode factors, prefactor 1 (one spin)
  Sigma_base::DiagPoleForm PoleForm(Index gw_level) const final;
  /// W_c in the plasmon-pole frame from the spin-summed modes Z:
  /// eps^-1(i nu) - 1 = -2 sum_s Z_s Z_s^T Omega_s/(nu^2 + Omega_s^2)
  /// (prefactor 1 of the pole form times 2 for the poles +-Omega_s)
  Sigma_base::ScreeningData ScreeningDump(
      const Eigen::VectorXd& nu) const final;

  /// all pairs as blocked products (exact_pole_sums::OffDiagonal)
  Eigen::MatrixXd CalcCorrelationOffDiag(
      const Eigen::VectorXd& frequencies) const final;

 private:
  std::shared_ptr<const RPA_UKS::Screening> screening_;
  ResidueBlocks residues_;
};

}  // namespace xtp
}  // namespace votca

#endif