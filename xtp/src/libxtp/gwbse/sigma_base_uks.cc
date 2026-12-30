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

#include "votca/xtp/sigma_base_uks.h"
#include "qsgw_downfold.h"
#include "votca/xtp/sigma_pair_contraction.h"

namespace votca {
namespace xtp {

Eigen::MatrixXd Sigma_base_UKS::PairContraction(
    Index nrows,
    const std::function<void(Index, Eigen::MatrixXd&)>& makeX) const {
  return SigmaPairContraction(Mmn_, opt_.qpmin - opt_.rpamin, qptotal_, nrows,
                              makeX, 4e9, 5e8);
}

Eigen::MatrixXd Sigma_base_UKS::CalcExchangeMatrix() const {
  const Index occlevel = opt_.homo - opt_.rpamin + 1;
  const Index qpmin = opt_.qpmin - opt_.rpamin;
  // with the bare v also on dressed integrals (see Sigma_base)
  const bool bare = Mmn_.AuxFrameIsOrthogonal();
  Eigen::MatrixXd v;
  if (!bare) {
    v = Mmn_.ToCurrentAuxFrame(
        Eigen::MatrixXd::Identity(Mmn_.auxsize(), Mmn_.auxsize()));
  }
  // Sigma_x(m,n) = - sum_{i occ of this spin} sum_P M_m(i,P) M_n(i,P)
  const Eigen::MatrixXd A =
      PairContraction(occlevel, [&](Index m, Eigen::MatrixXd& X) {
        if (bare) {
          X = Mmn_[m + qpmin].topRows(occlevel);
        } else {
          X = Mmn_[m + qpmin].topRows(occlevel) * v;
        }
      });
  return -0.5 * (A + A.transpose());
}

Eigen::VectorXd Sigma_base_UKS::OccupiedDensity() const {
  const Index occlevel = opt_.homo - opt_.rpamin + 1;
  Eigen::VectorXd d = Eigen::VectorXd::Zero(Mmn_.auxsize());
  for (Index i = 0; i < occlevel; ++i) {
    d += Mmn_[i].row(i).transpose();
  }
  return d;
}

Eigen::MatrixXd Sigma_base_UKS::CalcHartreeMatrix(
    const Eigen::VectorXd& kernel_density) const {
  const Index qpmin = opt_.qpmin - opt_.rpamin;
  Eigen::MatrixXd J(qptotal_, qptotal_);
#pragma omp parallel for schedule(dynamic)
  for (Index m = 0; m < qptotal_; ++m) {
    J.col(m) = Mmn_[m + qpmin].middleRows(qpmin, qptotal_) * kernel_density;
  }
  return 0.5 * (J + J.transpose());
}

Eigen::MatrixXd Sigma_base_UKS::CalcCorrelationSRG(
    const Eigen::VectorXd& frequencies, double s) const {
  if (!HasPoleForm()) {
    throw std::runtime_error(
        "SRG-regularized QSGW needs a self-energy with a pole form (exact or "
        "ppm)");
  }
  if (!(s > 0.0)) {
    throw std::runtime_error("SRG flow parameter s must be positive");
  }
  if (frequencies.size() != qptotal_) {
    throw std::runtime_error("CalcCorrelationSRG: one frequency per level");
  }
  Eigen::MatrixXd result(qptotal_, qptotal_);
  UpdateSRGPairs(frequencies, s, {}, result);
  return result;
}

void Sigma_base_UKS::UpdateSRGPairs(const Eigen::VectorXd& frequencies,
                                    double s, const std::vector<char>& mask,
                                    Eigen::MatrixXd& result) const {
  std::vector<Sigma_base::DiagPoleForm> forms;
  forms.reserve(std::size_t(qptotal_));
  for (Index n = 0; n < qptotal_; ++n) {
    forms.push_back(PoleForm(n));
  }
  QSGWUpdatePairs(forms, frequencies, s, mask, result);
}

Eigen::MatrixXd Sigma_base_UKS::CalcReactionFieldMatrix(
    const Eigen::MatrixXd& R) const {
  const Eigen::MatrixXd Rc = Mmn_.ToCurrentAuxFrame(R);
  const Index occlevel = opt_.homo - opt_.rpamin + 1;
  const Index qpmin = opt_.qpmin - opt_.rpamin;
  // Row l of X_m is s_l M_m(l,:) R: the occupation sign folded in once.
  const Eigen::MatrixXd A =
      PairContraction(Mmn_.nsize(), [&](Index m, Eigen::MatrixXd& X) {
        X = Mmn_[m + qpmin] * Rc;
        X.topRows(occlevel) *= -1.0;
      });
  return 0.25 * (A + A.transpose());
}

Eigen::VectorXd Sigma_base_UKS::CalcCorrelationDiag(
    const Eigen::VectorXd& frequencies) const {
  Eigen::VectorXd result = Eigen::VectorXd::Zero(qptotal_);
#pragma omp parallel for schedule(dynamic)
  for (Index gw_level = 0; gw_level < qptotal_; gw_level++) {
    result(gw_level) =
        CalcCorrelationDiagElement(gw_level, frequencies[gw_level]);
  }
  return result;
}

Eigen::MatrixXd Sigma_base_UKS::CalcCorrelationOffDiag(
    const Eigen::VectorXd& frequencies) const {
  Eigen::MatrixXd result = Eigen::MatrixXd::Zero(qptotal_, qptotal_);
#pragma omp parallel for schedule(dynamic)
  for (Index gw_level1 = 0; gw_level1 < qptotal_; gw_level1++) {
    for (Index gw_level2 = gw_level1 + 1; gw_level2 < qptotal_; gw_level2++) {
      double sigma_c = CalcCorrelationOffDiagElement(
          gw_level1, gw_level2, frequencies[gw_level1], frequencies[gw_level2]);
      result(gw_level2, gw_level1) = sigma_c;
    }
  }
  result = result.selfadjointView<Eigen::Lower>();
  return result;
}

}  // namespace xtp
}  // namespace votca