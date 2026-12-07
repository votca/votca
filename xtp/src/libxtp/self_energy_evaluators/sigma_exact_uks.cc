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

  // Build Coulomb-active screening modes in the auxiliary basis from the full
  // unrestricted H2p eigenvectors. This suppresses numerically dark / spin-like
  // modes that can appear in the explicit alpha+beta transition basis but
  // should not contribute to the screened Coulomb interaction W.
  const Eigen::VectorXd* cached_omegas = nullptr;
  const std::vector<Eigen::VectorXd>* cached_modes = nullptr;
  rpa_.GetCachedScreeningModes(cached_omegas, cached_modes);

  rpa_omegas_ = *cached_omegas;
  screening_modes_ = *cached_modes;
  // residues of level m: M_m times the modes, one GEMM per level
  Eigen::MatrixXd modes(Mmn_.auxsize(), rpa_omegas_.size());
  for (Index s = 0; s < rpa_omegas_.size(); s++) {
    modes.col(s) = screening_modes_[std::size_t(s)];
  }
  residues_ = std::vector<Eigen::MatrixXd>(qptotal_);
  const Index qpoffset = opt_.qpmin - opt_.rpamin;
#pragma omp parallel for schedule(dynamic)
  for (Index gw_level = 0; gw_level < qptotal_; gw_level++) {
    residues_[gw_level] = Mmn_[gw_level + qpoffset] * modes;
  }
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
               rpa_omegas_, opt_.eta);
  return exact_pole_sums::Value(poles, residues_[gw_level].data(), frequency);
}

Eigen::VectorXd Sigma_Exact_UKS::CalcCorrelationDiagElements(
    Index gw_level, const Eigen::VectorXd& frequencies) const {
  const ExactPoles poles =
      UKSPoles(getSpinRPAInputEnergies(), opt_.homo + 1 - opt_.rpamin,
               rpa_omegas_, opt_.eta);
  return exact_pole_sums::Values(poles, residues_[gw_level].data(),
                                 frequencies);
}

double Sigma_Exact_UKS::CalcCorrelationDiagElementDerivative(
    Index gw_level, double frequency) const {
  const ExactPoles poles =
      UKSPoles(getSpinRPAInputEnergies(), opt_.homo + 1 - opt_.rpamin,
               rpa_omegas_, opt_.eta);
  return exact_pole_sums::Derivative(poles, residues_[gw_level].data(),
                                     frequency);
}

double Sigma_Exact_UKS::CalcCorrelationOffDiagElement(Index gw_level1,
                                                      Index gw_level2,
                                                      double frequency1,
                                                      double frequency2) const {
  const ExactPoles poles =
      UKSPoles(getSpinRPAInputEnergies(), opt_.homo + 1 - opt_.rpamin,
               rpa_omegas_, opt_.eta);
  const Eigen::MatrixXd r12 =
      residues_[gw_level1].cwiseProduct(residues_[gw_level2]);
  const Eigen::VectorXd sums = exact_pole_sums::ValuesDirectWeighted(
      poles, r12.data(), Eigen::Vector2d(frequency1, frequency2));
  return 0.5 * (sums(0) + sums(1));
}

Eigen::MatrixXd Sigma_Exact_UKS::CalcCorrelationOffDiag(
    const Eigen::VectorXd& frequencies) const {
  const ExactPoles poles =
      UKSPoles(getSpinRPAInputEnergies(), opt_.homo + 1 - opt_.rpamin,
               rpa_omegas_, opt_.eta);
  // residues of all levels as columns (pole index m + B s, as residues_)
  const Index npoles = poles.npoles();
  Eigen::MatrixXd residues_all(npoles, qptotal_);
  for (Index l = 0; l < qptotal_; ++l) {
    residues_all.col(l) =
        Eigen::Map<const Eigen::VectorXd>(residues_[l].data(), npoles);
  }
  // one spin: half of the symmetrised sum (the closed-shell 2 x 1/2)
  return 0.5 * exact_pole_sums::OffDiagonal(poles, residues_all, frequencies);
}

Sigma_base::DiagPoleForm Sigma_Exact_UKS::PoleForm(Index gw_level) const {
  return Sigma_base::DiagPoleForm{
      UKSPoles(getSpinRPAInputEnergies(), opt_.homo + 1 - opt_.rpamin,
               rpa_omegas_, opt_.eta),
      residues_[gw_level].data(), nullptr, 1.0};
}

Sigma_base::ScreeningData Sigma_Exact_UKS::ScreeningDump(
    const Eigen::VectorXd& nu) const {
  Sigma_base::ScreeningData data;
  data.omegas = rpa_omegas_;
  const Eigen::VectorXd& ea = rpa_.getRPAInputEnergiesAlpha();
  const Eigen::VectorXd& eb = rpa_.getRPAInputEnergiesBeta();
  data.energies.resize(ea.size() + eb.size());
  data.energies << ea, eb;
  const Index naux = Mmn_.auxsize();
  const Index S = rpa_omegas_.size();
  Eigen::MatrixXd modes(naux, S);
  for (Index s = 0; s < S; ++s) {
    modes.col(s) = screening_modes_[std::size_t(s)];
  }
  // eps^-1(0) - 1 = -2 Z Omega^-1 Z^T; its eigenvectors are the
  // plasmon-pole frame, eigenvalues -w_i (see Sigma_Exact::ScreeningDump,
  // where the closed-shell modes carry 4 = 2 (spins) x 2 (poles))
  const Eigen::VectorXd inv_omega = rpa_omegas_.cwiseInverse();
  Eigen::MatrixXd A = Eigen::MatrixXd::Zero(naux, naux);
  A.selfadjointView<Eigen::Lower>().rankUpdate(
      modes * (2.0 * inv_omega).cwiseSqrt().asDiagonal());
  const SymmetricEigenSystem es = SymmetricEigen(A);
  data.frame_weights = es.values;
  const Eigen::MatrixXd a =
      2.0 * (es.vectors.transpose() * modes).array().square().matrix();
  data.strength = (a.colwise().sum().transpose()).cwiseProduct(inv_omega);
  Sigma_base::FrameSums(a, rpa_omegas_, nu, data);
  return data;
}

}  // namespace xtp
}  // namespace votca