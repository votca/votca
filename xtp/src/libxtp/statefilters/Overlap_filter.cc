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

// Local VOTCA includes
#include "votca/xtp/aomatrix.h"

// Local private VOTCA includes
#include <array>

#include "Overlap_filter.h"

namespace votca {
namespace xtp {

void Overlap_filter::Initialize(const tools::Property& options) {
  threshold_ = options.get(".").as<double>();
}

void Overlap_filter::Info(Logger& log) const {
  if (threshold_ == 0.0) {
    XTP_LOG(Log::error, log)
        << "Using overlap filter with no threshold " << std::flush;
  } else {
    XTP_LOG(Log::error, log)
        << "Using overlap filter with threshold " << threshold_ << std::flush;
  }
}

Eigen::VectorXd Overlap_filter::CalculateOverlap(const Orbitals& orb,
                                                 QMStateType type) const {
  AOOverlap S_ao;
  S_ao.Fill(orb.getDftBasis());

  Eigen::MatrixXd coeffs = CalcAOCoeffs(orb, type);
  if (type.isSingleParticleState()) {
    return (coeffs.transpose() * S_ao.Matrix() * laststatecoeff_).cwiseAbs();
  } else {

    // blocks of basis^2: the X part(s), then (full BSE) the Y part(s); a
    // UKS exciton has one X (and Y) block per spin. Y enters with a minus.
    const Index basis = orb.getBasisSetSize();
    const Index bsq = basis * basis;
    const Index nblocks = coeffs.rows() / bsq;
    const Index nx = orb.getTDAApprox() ? nblocks : nblocks / 2;
    Eigen::VectorXd overlap = Eigen::VectorXd::Zero(coeffs.cols());
#pragma omp parallel for schedule(dynamic)
    for (Index i = 0; i < coeffs.cols(); i++) {
      for (Index b = 0; b < nblocks; ++b) {
        Eigen::VectorXd state = coeffs.col(i).segment(b * bsq, bsq);
        Eigen::Map<const Eigen::MatrixXd> mat(state.data(), basis, basis);
        Eigen::VectorXd laststate = laststatecoeff_.segment(b * bsq, bsq);
        Eigen::Map<const Eigen::MatrixXd> lastmat(laststate.data(), basis,
                                                  basis);
        const double ov = (mat * S_ao.Matrix() * lastmat.transpose())
                              .cwiseProduct(S_ao.Matrix())
                              .sum();
        overlap(i) += (b < nx) ? ov : -ov;
      }
    }
    return overlap.cwiseAbs();
  }
}

Eigen::MatrixXd Overlap_filter::CalcExcitonAORepresentation(
    const Orbitals& orb, QMStateType type) const {
  if (type == QMStateType::ExcitonUKS) {
    return CalcExcitonUKSAORepresentation(orb);
  }
  Eigen::MatrixXd coeffs;
  Index nostates = orb.NumberofStates(type);
  Index bse_cmax = orb.getBSEcmax();
  Index bse_cmin = orb.getBSEcmin();
  Index bse_vmax = orb.getBSEvmax();
  Index bse_vmin = orb.getBSEvmin();
  Index bse_vtotal = bse_vmax - bse_vmin + 1;
  Index bse_ctotal = bse_cmax - bse_cmin + 1;
  Index basis = orb.getBasisSetSize();
  Index bse_size_ao = basis * basis;
  auto occlevels = orb.MOs().eigenvectors().middleCols(bse_vmin, bse_vtotal);
  auto virtlevels = orb.MOs().eigenvectors().middleCols(bse_cmin, bse_ctotal);

  if (orb.getTDAApprox()) {
    coeffs.resize(bse_size_ao, nostates);
  } else {
    coeffs.resize(2 * bse_size_ao, nostates);
  }
#pragma omp parallel for schedule(dynamic)
  for (Index i = 0; i < nostates; i++) {
    {
      Eigen::VectorXd exciton;
      if (type == QMStateType::Singlet) {
        exciton = orb.BSESinglets().eigenvectors().col(i);
      } else {
        exciton = orb.BSETriplets().eigenvectors().col(i);
      }
      Eigen::Map<const Eigen::MatrixXd> mat(exciton.data(), bse_ctotal,
                                            bse_vtotal);
      const Eigen::MatrixXd aomatrix =
          occlevels * mat.transpose() * virtlevels.transpose();
      coeffs.col(i).head(bse_size_ao) =
          Eigen::Map<const Eigen::VectorXd>(aomatrix.data(), bse_size_ao);
    }
    if (!orb.getTDAApprox()) {
      Eigen::VectorXd exciton;
      if (type == QMStateType::Singlet) {
        exciton = orb.BSESinglets().eigenvectors2().col(i);
      } else {
        exciton = orb.BSETriplets().eigenvectors2().col(i);
      }
      Eigen::Map<const Eigen::MatrixXd> mat(exciton.data(), bse_ctotal,
                                            bse_vtotal);
      const Eigen::MatrixXd aomatrix =
          occlevels * mat.transpose() * virtlevels.transpose();
      coeffs.col(i).tail(bse_size_ao) =
          Eigen::Map<const Eigen::VectorXd>(aomatrix.data(), bse_size_ao);
    }
  }
  return coeffs;
}

// UKS excitons: the AO transition matrix of each spin block, alpha then
// beta, for X and (full BSE) Y: [X_a; X_b; Y_a; Y_b].
Eigen::MatrixXd Overlap_filter::CalcExcitonUKSAORepresentation(
    const Orbitals& orb) const {
  const tools::EigenSystem& es = orb.BSEUKS();
  const Index nostates = es.eigenvalues().size();
  const Index vmin = orb.getBSEvmin();
  const Index cmax = orb.getBSEcmax();
  const Index basis = orb.getBasisSetSize();
  const Index bsq = basis * basis;
  struct Block {
    const Eigen::MatrixXd* C;
    Index homo;
    Index offset;
  };
  const Index homo_a = orb.getHomoAlpha();
  const Index homo_b = orb.getHomoBeta();
  const Index size_a = (homo_a - vmin + 1) * (cmax - homo_a);
  // the orbitals the BSE was solved in (QSGW: the rotated ones)
  const Eigen::MatrixXd C_a = orb.BSEOrbitalsAlpha();
  const Eigen::MatrixXd C_b = orb.BSEOrbitalsBeta();
  const std::array<Block, 2> blocks{Block{&C_a, homo_a, 0},
                                    Block{&C_b, homo_b, size_a}};
  const bool tda = orb.getTDAApprox();
  Eigen::MatrixXd coeffs = Eigen::MatrixXd::Zero((tda ? 2 : 4) * bsq, nostates);
#pragma omp parallel for schedule(dynamic)
  for (Index i = 0; i < nostates; i++) {
    for (Index part = 0; part < (tda ? 1 : 2); ++part) {
      const Eigen::MatrixXd& vecs =
          (part == 0) ? es.eigenvectors() : es.eigenvectors2();
      for (Index s = 0; s < 2; ++s) {
        const Block& b = blocks[std::size_t(s)];
        const Index vtotal = b.homo - vmin + 1;
        const Index ctotal = cmax - b.homo;
        if (vtotal * ctotal == 0) {
          continue;
        }
        const Eigen::VectorXd x =
            vecs.col(i).segment(b.offset, vtotal * ctotal);
        Eigen::Map<const Eigen::MatrixXd> mat(x.data(), ctotal, vtotal);
        const Eigen::MatrixXd aomatrix =
            b.C->middleCols(vmin, vtotal) * mat.transpose() *
            b.C->middleCols(b.homo + 1, ctotal).transpose();
        coeffs.col(i).segment((2 * part + s) * bsq, bsq) =
            Eigen::Map<const Eigen::VectorXd>(aomatrix.data(), bsq);
      }
    }
  }
  return coeffs;
}

// the state index of column 0 of CalcAOCoeffs: the first QP level for
// diagonalized QP states (only their window is represented), 0 for MOs
// (KS, PQP: all MOs)
Index Overlap_filter::Offset(const Orbitals& orb, QMStateType type) const {
  if (type == QMStateType::DQPstate || type == QMStateType::DQPstateAlpha ||
      type == QMStateType::DQPstateBeta) {
    return orb.getGWAmin();
  }
  return 0;
}

Eigen::MatrixXd Overlap_filter::CalcAOCoeffs(const Orbitals& orb,
                                             QMStateType type) const {
  Eigen::MatrixXd coeffs;
  if (type.isSingleParticleState()) {
    const bool beta = type.isBetaQPState();
    const Eigen::MatrixXd& C =
        beta ? orb.MOs_beta().eigenvectors() : orb.MOs().eigenvectors();
    if (type == QMStateType::DQPstate) {
      coeffs = orb.CalculateQParticleAORepresentation();
    } else if (type == QMStateType::DQPstateAlpha ||
               type == QMStateType::DQPstateBeta) {
      const tools::EigenSystem& qp =
          beta ? orb.QPdiagBeta() : orb.QPdiagAlpha();
      coeffs = C.middleCols(orb.getGWAmin(), qp.eigenvectors().rows()) *
               qp.eigenvectors();
    } else {
      coeffs = C;
    }
  } else {
    coeffs = CalcExcitonAORepresentation(orb, type);
  }
  return coeffs;
}

void Overlap_filter::UpdateHist(const Orbitals& orb, QMState state) {
  Eigen::MatrixXd aocoeffs = CalcAOCoeffs(orb, state.Type());
  laststatecoeff_ = aocoeffs.col(state.StateIdx() - Offset(orb, state.Type()));
}

std::vector<Index> Overlap_filter::CalcIndeces(const Orbitals& orb,
                                               QMStateType type) const {
  Eigen::VectorXd Overlap = CalculateOverlap(orb, type);
  return ReduceAndSortIndecesUp(Overlap, Offset(orb, type), threshold_);
}

void Overlap_filter::WriteToCpt(CheckpointWriter& w) {
  w(laststatecoeff_, "laststatecoeff");
  w(threshold_, "threshold");
}

void Overlap_filter::ReadFromCpt(CheckpointReader& r) {
  r(laststatecoeff_, "laststatecoeff");
  r(threshold_, "threshold");
}

}  // namespace xtp
}  // namespace votca
