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

#include <stdexcept>

// Local VOTCA includes
#include "sigma_exact.h"
#include "votca/xtp/exact_pole_sums.h"
#include "votca/xtp/rpa.h"
#include "votca/xtp/threecenter.h"
#include "votca/xtp/vc2index.h"

namespace votca {
namespace xtp {

Eigen::VectorXd Sigma_Exact::SolveRPA(Eigen::MatrixXd& modes) {
  auto sol = rpa_.Diagonalize_H2p();
  modes = ScreeningModes(sol.XpY);
  return std::move(sol.omega);
}

void Sigma_Exact::PrepareScreening() {
  Eigen::MatrixXd modes;
  {
    OptionalTiming t(timings_, "screening: RPA pair eigenproblem");
    rpa_omegas_ = SolveRPA(modes);
  }
  OptionalTiming t(timings_, "screening: residues");
  residues_.Prepare(Mmn_, modes, opt_.qpmin - opt_.rpamin, qptotal_,
                    opt_.residue_block_size);
  if (keep_screening_data_ || residues_.Blocked()) {
    modes_ = std::move(modes);
  } else {
    modes_.resize(0, 0);
  }
  if (keep_screening_data_) {
    screening_energies_ = rpa_.getRPAInputEnergies();
  }
}

Sigma_base::DiagPoleForm Sigma_Exact::PoleForm(Index gw_level) const {
  // factor 2: both (identical) spin channels
  return residues_.Form(Poles(), modes_, gw_level, 2.0);
}

Sigma_base::ScreeningData Sigma_Exact::ScreeningDump(
    const Eigen::VectorXd& nu) const {
  if (!keep_screening_data_ || modes_.size() == 0) {
    throw std::runtime_error(
        "Sigma_Exact::ScreeningDump: screening modes were not kept "
        "(setKeepScreeningData before PrepareScreening)");
  }
  ScreeningData data;
  data.omegas = rpa_omegas_;
  data.energies = screening_energies_;
  // W_c(i nu) = -4 sum_s Z_s Z_s^T Omega_s / (nu^2 + Omega_s^2) in the aux
  // frame of the integrals (2 for the spin sum times 2 from the two poles
  // +-Omega_s), so eps^-1(0) - 1 = -4 Z Omega^-1 Z^T; its eigenvectors are
  // those of eps(0), i.e. the plasmon-pole frame, eigenvalues -w_i.
  const Eigen::VectorXd inv_omega = rpa_omegas_.cwiseInverse();
  // A = 4 Z Omega^-1 Z^T as a rank-k update (lower triangle, which is all
  // SymmetricEigen reads; dsyevd with MKL or Accelerate)
  const Index naux = modes_.rows();
  Eigen::MatrixXd A = Eigen::MatrixXd::Zero(naux, naux);
  A.selfadjointView<Eigen::Lower>().rankUpdate(
      modes_ * (4.0 * inv_omega).cwiseSqrt().asDiagonal());
  const SymmetricEigenSystem es = SymmetricEigen(A);
  data.frame_weights = es.values;
  const Eigen::MatrixXd a =
      4.0 * (es.vectors.transpose() * modes_).array().square().matrix();
  data.strength = (a.colwise().sum().transpose()).cwiseProduct(inv_omega);
  FrameSums(a, rpa_omegas_, nu, data);
  return data;
}

ExactPoles Sigma_Exact::Poles() const {
  return ExactPoles{rpa_.getRPAInputEnergies(), opt_.homo + 1 - opt_.rpamin,
                    rpa_omegas_, opt_.eta};
}

double Sigma_Exact::CalcCorrelationDiagElement(Index gw_level,
                                               double frequency) const {
  CountDiagEval();
  // factor 2: both (identical) spin channels
  return 2.0 * exact_pole_sums::Value(Poles(), PoleForm(gw_level).residues,
                                      frequency);
}

Eigen::VectorXd Sigma_Exact::CalcCorrelationDiagElements(
    Index gw_level, const Eigen::VectorXd& frequencies) const {
  for (Index i = 0; i < frequencies.size(); ++i) {
    CountDiagEval();
  }
  return 2.0 * exact_pole_sums::Values(Poles(), PoleForm(gw_level).residues,
                                       frequencies);
}

double Sigma_Exact::CalcCorrelationDiagElementDerivative(
    Index gw_level, double frequency) const {
  return 2.0 * exact_pole_sums::Derivative(Poles(), PoleForm(gw_level).residues,
                                           frequency);
}

double Sigma_Exact::CalcCorrelationOffDiagElement(Index gw_level1,
                                                  Index gw_level2,
                                                  double frequency1,
                                                  double frequency2) const {
  // 2 (both spins) x 1/2 (symmetrised in the two frequencies)
  const Eigen::Vector2d w(frequency1, frequency2);
  const ExactPoles poles = Poles();
  const auto left = PoleForm(gw_level1);
  const auto right = PoleForm(gw_level2);
  const Eigen::VectorXd r12 =
      Eigen::Map<const Eigen::VectorXd>(left.residues, poles.npoles())
          .cwiseProduct(Eigen::Map<const Eigen::VectorXd>(right.residues,
                                                          poles.npoles()));
  const Eigen::VectorXd sums =
      exact_pole_sums::ValuesDirectWeighted(poles, r12.data(), w);
  return sums(0) + sums(1);
}

Eigen::MatrixXd Sigma_Exact::CalcCorrelationOffDiag(
    const Eigen::VectorXd& frequencies) const {
  return residues_.OffDiagonal(Poles(), modes_, frequencies);
}

void Sigma_Exact::UpdateSRGPairs(const Eigen::VectorXd& frequencies, double s,
                                 const std::vector<char>& mask,
                                 Eigen::MatrixXd& result) const {
  if (!residues_.Blocked()) {
    Sigma_base::UpdateSRGPairs(frequencies, s, mask, result);
    return;
  }
  residues_.UpdateSRG(Poles(), modes_, frequencies, s, 2., mask, result);
}

Eigen::MatrixXd Sigma_Exact::ScreeningModes(const Eigen::MatrixXd& XpY) const {
  const Index lumo = opt_.homo + 1;
  const Index n_occ = lumo - opt_.rpamin;
  const Index n_unocc = opt_.rpamax - opt_.homo;
  // excluded holes (TCMatrix_gwbse::ExcludedHoles) are not in the RPA
  const Index skip = std::min(Mmn_.ExcludedHoles(), n_occ);
  const Index rpasize = (n_occ - skip) * n_unocc;
  const Index npoles = Mmn_.AdditionalPoleCount();
  vc2index vc = vc2index(skip, 0, n_unocc);
  // rows (v, c) of the virtual rows of the hole slices, then the vectors of
  // the additional poles (pseudo-transitions, TCMatrix_gwbse)
  Eigen::MatrixXd M(rpasize + npoles, Mmn_.auxsize());
#pragma omp parallel for schedule(dynamic)
  for (Index v = skip; v < n_occ; v++) {
    M.middleRows(vc.I(v, 0), n_unocc) = Mmn_[v].middleRows(n_occ, n_unocc);
  }
  if (npoles > 0) {
    M.bottomRows(npoles) = Mmn_.AdditionalPoleVectors().transpose();
  }
  return M.transpose() * XpY;
}

}  // namespace xtp
}  // namespace votca
