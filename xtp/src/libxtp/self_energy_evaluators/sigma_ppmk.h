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
#ifndef VOTCA_XTP_SIGMA_PPMK_H
#define VOTCA_XTP_SIGMA_PPMK_H

// Standard includes
#include <vector>

// Local VOTCA includes
#include "slope_terms.h"
#include "votca/xtp/exact_pole_sums.h"
#include "votca/xtp/sigma_base.h"

namespace votca {
namespace xtp {

class TCMatrix_gwbse;
class RPA;

/**
 * \brief Multi-pole plasmon-pole model with mode coupling (sigma_integrator
 * ppmk).
 *
 * The frame is that of the plasmon-pole model, the eigenvectors phi_i of
 * eps(0). W_c = eps^-1 - 1 is sampled at nu = 0 and 2K-1 imaginary
 * frequencies nu_l = fit_nu * fit_ratio^(l-K) and represented in the frame as
 *  - diagonal: K poles per mode, a multipoint Pade fit of the Stieltjes
 *    function eps^-1_ii(i nu) - 1 (stieltjes_fit::FitModes; real poles,
 *    positive weights, exact static limit);
 *  - off-diagonal (optional): the elements i != j, zero at nu = 0 in this
 *    frame, interpolated at the same frequencies with 2K poles shared by all
 *    elements (the positive fit frequencies and fit_ratio times the largest)
 *    and matrix residues A_k.
 * With W_c,ij(i nu) = -sum_p A^p_ij Omega_p/(nu^2 + Omega_p^2) the diagonal
 * self-energy is Sigma_nn(w) = 1/2 sum_{m,p} (M~_nm A^p M~_nm^T) f(w - e_m
 * -+ Omega_p), M~ = M phi. K = 1 without the off-diagonal part is the
 * plasmon-pole model with its fitting frequency fit_nu.
 */
class Sigma_PPMK final : public Sigma_base {
 public:
  Sigma_PPMK(TCMatrix_gwbse& Mmn, RPA& rpa) : Sigma_base(Mmn, rpa) {};

  void PrepareScreening() final;
  PoleSlope FrozenSlope(Index level, double frequency, double s) const;
  std::string ScreeningSummary() const final;

  double CalcCorrelationDiagElement(Index gw_level,
                                    double frequency) const final;
  double CalcCorrelationDiagElementDerivative(Index gw_level,
                                              double frequency) const final;
  Eigen::VectorXd CalcCorrelationDiagElements(
      Index gw_level, const Eigen::VectorXd& frequencies) const final;
  double CalcCorrelationOffDiagElement(Index gw_level1, Index gw_level2,
                                       double frequency1,
                                       double frequency2) const final;
  Eigen::MatrixXd CalcCorrelationOffDiag(
      const Eigen::VectorXd& frequencies) const final;
  /// SRG-regularized static correlation (QSGW), as Sigma_base's but with
  /// the pair weights of this model: fac_ij M_n1(m,i) M_n2(m,i) for the
  /// poles of the modes and 1/2 (M_n1 A_k M_n2^T)_mm for the shared poles
  Eigen::MatrixXd CalcCorrelationSRG(const Eigen::VectorXd& frequencies,
                                     double s) const final;

 private:
  Index K_ = 0;
  Eigen::VectorXd nu_;                       // fit frequencies
  std::vector<Eigen::VectorXd> pole_omega_;  // K vectors of aux: Omega_ij
  std::vector<Eigen::VectorXd> pole_fac_;    // K vectors of aux: a_ij / 2
  bool offdiag_ = false;
  Eigen::VectorXd off_omega_;           // 2K shared poles
  std::vector<Eigen::MatrixXd> off_A_;  // 2K aux x aux, zero diagonal
  Eigen::MatrixXd off_w_;  // (B x 2K) x qptotal: 1/2 M~_m A_k M~_m^T
  Index reduced_ = 0;
  Index failed_ = 0;
  Index active_ = 0;

  ExactPoles OffPoles() const;
  // diagonal part, term(t) per pole, summed over modes, poles and levels
  template <class Term>
  double AccumulateDiag(Index gw_level, double frequency, Term term) const;
};
}  // namespace xtp
}  // namespace votca

#endif  // VOTCA_XTP_SIGMA_PPMK_H
