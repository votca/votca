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

#include "sigma_exact_uks.h"

#include <algorithm>
#include <iomanip>
#include <sstream>
#include <utility>
#include <vector>

#include "votca/xtp/exact_pole_sums.h"
#include "votca/xtp/rpa_uks.h"
#include "votca/xtp/screening_kernels.h"
#include "votca/xtp/threecenter.h"
#include "votca/xtp/vc2index.h"

namespace {}  // namespace

namespace votca {
namespace xtp {

void Sigma_Exact_UKS::PrepareScreening() {

  screening_ = rpa_.ScreeningSnapshot();
  residues_.Prepare(Mmn_, screening_->modes, opt_.qpmin - opt_.rpamin, qptotal_,
                    opt_.residue_block_size);
}

namespace {
ExactPoles UKSPoles(const Eigen::VectorXd& energies, Index n_occ,
                    const Eigen::VectorXd& omegas, double eta) {
  return ExactPoles{energies, n_occ, omegas, eta};
}
}  // namespace

double Sigma_Exact_UKS::CalcCorrelationDiagElement(Index gw_level,
                                                   double frequency) const {
  const ExactPoles poles =
      UKSPoles(getSpinRPAInputEnergies(), opt_.homo + 1 - opt_.rpamin,
               screening_->omega, opt_.eta);
  return exact_pole_sums::Value(poles, PoleForm(gw_level).residues, frequency);
}

Eigen::VectorXd Sigma_Exact_UKS::CalcCorrelationDiagElements(
    Index gw_level, const Eigen::VectorXd& frequencies) const {
  const ExactPoles poles =
      UKSPoles(getSpinRPAInputEnergies(), opt_.homo + 1 - opt_.rpamin,
               screening_->omega, opt_.eta);
  return exact_pole_sums::Values(poles, PoleForm(gw_level).residues,
                                 frequencies);
}

double Sigma_Exact_UKS::CalcCorrelationDiagElementDerivative(
    Index gw_level, double frequency) const {
  const ExactPoles poles =
      UKSPoles(getSpinRPAInputEnergies(), opt_.homo + 1 - opt_.rpamin,
               screening_->omega, opt_.eta);
  return exact_pole_sums::Derivative(poles, PoleForm(gw_level).residues,
                                     frequency);
}

double Sigma_Exact_UKS::CalcCorrelationOffDiagElement(Index gw_level1,
                                                      Index gw_level2,
                                                      double frequency1,
                                                      double frequency2) const {
  const ExactPoles poles =
      UKSPoles(getSpinRPAInputEnergies(), opt_.homo + 1 - opt_.rpamin,
               screening_->omega, opt_.eta);
  const auto left = PoleForm(gw_level1);
  const auto right = PoleForm(gw_level2);
  const Eigen::VectorXd r12 =
      Eigen::Map<const Eigen::VectorXd>(left.residues, poles.npoles())
          .cwiseProduct(Eigen::Map<const Eigen::VectorXd>(right.residues,
                                                          poles.npoles()));
  const Eigen::VectorXd sums = exact_pole_sums::ValuesDirectWeighted(
      poles, r12.data(), Eigen::Vector2d(frequency1, frequency2));
  return 0.5 * (sums(0) + sums(1));
}

Eigen::MatrixXd Sigma_Exact_UKS::CalcCorrelationOffDiag(
    const Eigen::VectorXd& frequencies) const {
  const ExactPoles poles =
      UKSPoles(getSpinRPAInputEnergies(), opt_.homo + 1 - opt_.rpamin,
               screening_->omega, opt_.eta);
  // one spin: half of the symmetrised sum (the closed-shell 2 x 1/2)
  return 0.5 * residues_.OffDiagonal(poles, screening_->modes, frequencies);
}

Sigma_base::DiagPoleForm Sigma_Exact_UKS::PoleForm(Index gw_level) const {
  return residues_.Form(
      UKSPoles(getSpinRPAInputEnergies(), opt_.homo + 1 - opt_.rpamin,
               screening_->omega, opt_.eta),
      screening_->modes, gw_level, 1.);
}

void Sigma_Exact_UKS::UpdateSRGPairs(const Eigen::VectorXd& frequencies,
                                     double s, const std::vector<char>& mask,
                                     Eigen::MatrixXd& result) const {
  if (!residues_.Blocked()) {
    Sigma_base_UKS::UpdateSRGPairs(frequencies, s, mask, result);
    return;
  }
  residues_.UpdateSRG(
      UKSPoles(getSpinRPAInputEnergies(), opt_.homo + 1 - opt_.rpamin,
               screening_->omega, opt_.eta),
      screening_->modes, frequencies, s, 1., mask, result);
}

Sigma_base::ScreeningData Sigma_Exact_UKS::ScreeningDump(
    const Eigen::VectorXd& nu) const {
  Sigma_base::ScreeningData data;
  data.omegas = screening_->omega;
  const Eigen::VectorXd& ea = rpa_.getRPAInputEnergiesAlpha();
  const Eigen::VectorXd& eb = rpa_.getRPAInputEnergiesBeta();
  data.energies.resize(ea.size() + eb.size());
  data.energies << ea, eb;
  const Index naux = Mmn_.auxsize();
  const auto& modes = screening_->modes;
  // eps^-1(0) - 1 = -2 Z Omega^-1 Z^T; its eigenvectors are the
  // plasmon-pole frame, eigenvalues -w_i (see Sigma_Exact::ScreeningDump,
  // where the closed-shell modes carry 4 = 2 (spins) x 2 (poles))
  const Eigen::VectorXd inv_omega = screening_->omega.cwiseInverse();
  Eigen::MatrixXd A = Eigen::MatrixXd::Zero(naux, naux);
  A.selfadjointView<Eigen::Lower>().rankUpdate(
      modes * (2.0 * inv_omega).cwiseSqrt().asDiagonal());
  const SymmetricEigenSystem es = SymmetricEigen(A);
  data.frame_weights = es.values;
  const Eigen::MatrixXd a =
      2.0 * (es.vectors.transpose() * modes).array().square().matrix();
  data.strength = (a.colwise().sum().transpose()).cwiseProduct(inv_omega);
  Sigma_base::FrameSums(a, screening_->omega, nu, data);
  return data;
}

}  // namespace xtp
}  // namespace votca