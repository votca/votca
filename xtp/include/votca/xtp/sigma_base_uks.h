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
#ifndef VOTCA_XTP_SIGMA_BASE_UKS_H
#define VOTCA_XTP_SIGMA_BASE_UKS_H

#include <functional>
#include <stdexcept>

#include "eigen.h"
#include "votca/xtp/rpa_uks.h"
#include "votca/xtp/sigma_base.h"
#include "votca/xtp/threecenter.h"

namespace votca {
namespace xtp {

class Sigma_base_UKS {
 public:
  Sigma_base_UKS(TCMatrix_gwbse_spin& Mmn, const RPA_UKS& rpa,
                 TCMatrix::SpinChannel spin)
      : Mmn_spin_(Mmn), Mmn_(Mmn[spin]), rpa_(rpa), spin_(spin) {}

  virtual ~Sigma_base_UKS() = default;

  struct options {
    Index residue_block_size = 0;
    Index homo = 0;
    Index qpmin = 0;
    Index qpmax = 0;
    Index rpamin = 0;
    Index rpamax = 0;
    double eta = 0.0;
    std::string quadrature_scheme;
    Index order = 0;     // used in numerical integration of CDA Sigma
    double alpha = 0.0;  // CDA
  };

  void configure(options opt) {
    opt_ = opt;
    qptotal_ = opt.qpmax - opt.qpmin + 1;
    rpatotal_ = opt.rpamax - opt.rpamin + 1;
  }

  Eigen::MatrixXd CalcExchangeMatrix() const;
  /// d_P = sum_{i occ of this spin} M_ii,P in the current auxiliary frame
  /// (the density of this spin in the auxiliary basis).
  Eigen::VectorXd OccupiedDensity() const;
  /// J_mn = M_mn,P k_P over the QP window, k the total (alpha + beta)
  /// density with the kernel applied, in the current frame (QSGW Hartree
  /// update, see GW_UKS::CalculateQSGW).
  Eigen::MatrixXd CalcHartreeMatrix(
      const Eigen::VectorXd& kernel_density) const;
  /// SRG-regularized static correlation, as Sigma_base::CalcCorrelationSRG.
  Eigen::MatrixXd CalcCorrelationSRG(const Eigen::VectorXd& frequencies,
                                     double s) const;
  virtual void UpdateSRGPairs(const Eigen::VectorXd& frequencies, double s,
                              const std::vector<char>& mask,
                              Eigen::MatrixXd& result) const;
  /// Static COH+SEX self-energy of an environment reaction field for this
  /// spin, as Sigma_base::CalcReactionFieldMatrix with the occupied levels
  /// of this spin: 1/2 sum_m s_m (nm|v_reac|n'm), m over the RPA window of
  /// this spin (the closed-shell expression is the same per spin).
  Eigen::MatrixXd CalcReactionFieldMatrix(const Eigen::MatrixXd& R) const;
  Eigen::VectorXd CalcCorrelationDiag(const Eigen::VectorXd& frequencies) const;
  /// Off-diagonal Sigma_c of all pairs (diagonal zero); the default sums
  /// the elements, PPM and exact override it with blocked products.
  virtual Eigen::MatrixXd CalcCorrelationOffDiag(
      const Eigen::VectorXd& frequencies) const;

  virtual void PrepareScreening() = 0;

  /// Pole form of the diagonal Sigma_c of a level and the screening data
  /// for the self-energy dump, as Sigma_base (ppm and exact only)
  virtual bool HasPoleForm() const { return false; }
  virtual Sigma_base::DiagPoleForm PoleForm(Index) const {
    throw std::runtime_error(
        "The pole form of Sigma_c is only available for sigma_integrator ppm "
        "and exact");
  }
  virtual Sigma_base::ScreeningData ScreeningDump(
      const Eigen::VectorXd&) const {
    throw std::runtime_error(
        "Screening data are only available for sigma_integrator ppm and "
        "exact");
  }
  /// False if CalcCorrelationOffDiag only returns zeros (CDA).
  virtual bool HasOffDiagonal() const { return true; }
  virtual double CalcCorrelationDiagElementDerivative(
      Index gw_level, double frequency) const = 0;
  virtual double CalcCorrelationDiagElement(Index gw_level,
                                            double frequency) const = 0;
  /// Diagonal element at several frequencies (see Sigma_base). The default
  /// evaluates them one by one.
  virtual Eigen::VectorXd CalcCorrelationDiagElements(
      Index gw_level, const Eigen::VectorXd& frequencies) const {
    Eigen::VectorXd result(frequencies.size());
    for (Index i = 0; i < frequencies.size(); ++i) {
      result(i) = CalcCorrelationDiagElement(gw_level, frequencies(i));
    }
    return result;
  }
  virtual double CalcCorrelationOffDiagElement(Index gw_level1, Index gw_level2,
                                               double frequency1,
                                               double frequency2) const = 0;

 protected:
  /// see SigmaPairContraction (sigma_pair_contraction.h)
  Eigen::MatrixXd PairContraction(
      Index nrows,
      const std::function<void(Index, Eigen::MatrixXd&)>& makeX) const;

  const Eigen::VectorXd& getSpinRPAInputEnergies() const {
    return (spin_ == TCMatrix::SpinChannel::Alpha)
               ? rpa_.getRPAInputEnergiesAlpha()
               : rpa_.getRPAInputEnergiesBeta();
  }

  options opt_;
  TCMatrix_gwbse_spin& Mmn_spin_;
  TCMatrix_gwbse& Mmn_;
  const RPA_UKS& rpa_;
  TCMatrix::SpinChannel spin_;

  Index qptotal_ = 0;
  Index rpatotal_ = 0;
};

}  // namespace xtp
}  // namespace votca

#endif