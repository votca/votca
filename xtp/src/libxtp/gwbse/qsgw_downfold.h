// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "votca/xtp/sigma_base.h"
#include <Eigen/Dense>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace votca {
namespace xtp {

// Internal pair kernel. Entries with two inactive indices retain their
// supplied values in the *current* QP frame.
void QSGWUpdatePairs(const std::vector<Sigma_base::DiagPoleForm>& forms,
                     const Eigen::VectorXd& frequencies, double s,
                     const std::vector<char>& active, Eigen::MatrixXd& result);

class QSGWDownfold {
 public:
  using I = Eigen::Index;
  using M = Eigen::MatrixXd;
  QSGWDownfold(I active, bool all) : n_(active), all_(all) {}
  // The cutoff is measured from the LUMO of this spin. Keep the entire
  // near-degenerate shell at the boundary.
  static I ActiveSize(const Eigen::Ref<const Eigen::VectorXd>& ks, I nocc,
                      double width_ha) {
    if (nocc < 1 || nocc >= ks.size() || !(width_ha > 0.) ||
        !std::isfinite(width_ha))
      throw std::runtime_error("Invalid occupied space or downfolding window");
    I active = nocc + 1;
    while (active < ks.size() && ks(active) <= ks(nocc) + width_ha) ++active;
    const double edge = ks(active - 1);
    while (active < ks.size() && ks(active) - edge < 5.e-4) ++active;
    if (active == ks.size())
      throw std::runtime_error("No external levels for QSGW downfolding");
    return active;
  }
  bool Enabled() const { return n_ > 0; }
  I Pairs() const { return pairs_; }
  // The QP orbitals can reorder or mix across the KS partition. Reuse
  // only the low-overlap part of the original correlation operator.
  template <class Sigma>
  M Correlation(const Sigma& sigma, const Eigen::VectorXd& e, const M& u,
                double s) {
    const I N = e.size();
    pairs_ = N * (N + 1) / 2;
    if (!initial_.size() || all_) {
      M c = sigma.CalcCorrelationSRG(e, s);
      if (!initial_.size()) initial_ = u * c * u.transpose();
      return c;
    }
    std::vector<char> mask(N);
    I skipped = 0;
    for (I i = 0; i < N; ++i) {
      mask[i] = u.col(i).head(n_).squaredNorm() >= 0.01;
      if (!mask[i]) ++skipped;
    }
    pairs_ -= skipped * (skipped + 1) / 2;
    M c = u.transpose() * initial_ * u;
    sigma.UpdateSRGPairs(e, s, mask, c);
    return c;
  }

  // Zero-based indices in the separate block eigenbases, energies in Ha.
  const std::string& RotationReport() const { return report_; }

  // PT2 in the eigenbases of the two diagonal blocks. Use the SVD of
  // T to exponentiate [0,-T; T^T,0] as orthogonal plane rotations.
  M Reconstruct(const M& h) {
    const I m = h.rows() - n_;
    if (n_ <= 0 || m <= 0 || h.cols() != h.rows())
      throw std::runtime_error("Invalid downfolding partition");
    if (!b_.size()) {
      Eigen::SelfAdjointEigenSolver<M> b(h.bottomRightCorner(m, m));
      if (b.info() != Eigen::Success)
        throw std::runtime_error("External eigensolve failed");
      b_ = b.eigenvectors();
      eb_ = b.eigenvalues();
    }
    Eigen::SelfAdjointEigenSolver<M> a(h.topLeftCorner(n_, n_));
    if (a.info() != Eigen::Success)
      throw std::runtime_error("Active eigensolve failed");
    const M hb = h.topRightCorner(n_, m) * b_;
    const M c = a.eigenvectors().transpose() * hb;
    M t = c;
    double minimum = std::numeric_limits<double>::infinity();
    I imin = 0, jmin = 0;
    for (I j = 0; j < m; ++j)
      for (I i = 0; i < n_; ++i) {
        const double gap = std::abs(a.eigenvalues()(i) - eb_(j));
        if (gap < minimum) {
          minimum = gap;
          imin = i;
          jmin = j;
        }
      }
    std::ostringstream msg;
    msg << std::setprecision(12) << "QSGW rotation min_gap_Ha=" << minimum
        << " min_i=" << imin << " min_j=" << jmin
        << " min_C_Ha=" << c(imin, jmin);
    if (minimum < 1.e-9) {
      report_ = msg.str() + " status=degenerate";
      throw std::runtime_error(report_);
    }
    for (I j = 0; j < m; ++j)
      for (I i = 0; i < n_; ++i) {
        const double gap = a.eigenvalues()(i) - eb_(j);
        t(i, j) /= gap;
      }
    Eigen::JacobiSVD<M> svd(t, Eigen::ComputeThinU | Eigen::ComputeThinV);
    if (svd.info() != Eigen::Success || !svd.singularValues().allFinite()) {
      report_ = msg.str() + " status=svd_failed";
      throw std::runtime_error(report_);
    }
    const double sigma = svd.singularValues().maxCoeff();
    I ipeak, jpeak;
    const double peak = t.cwiseAbs().maxCoeff(&ipeak, &jpeak);
    msg << " sigma=" << sigma << " peak=" << peak << " i=" << ipeak
        << " j=" << jpeak << " A_Ha=" << a.eigenvalues()(ipeak)
        << " B_Ha=" << eb_(jpeak) << " C_Ha=" << c(ipeak, jpeak)
        << " status=" << (sigma > 0.5 ? "large" : "ok");
    report_ = msg.str();
    if (sigma > 0.5) throw std::runtime_error(report_);
    const auto& l = svd.matrixU();
    const auto& r = svd.matrixV();
    const Eigen::VectorXd cm = svd.singularValues().array().cos() - 1.;
    const Eigen::VectorXd sn = svd.singularValues().array().sin();
    M u = M::Identity(n_ + m, n_ + m);
    u.topLeftCorner(n_, n_).noalias() += l * cm.asDiagonal() * l.transpose();
    u.bottomRightCorner(m, m).noalias() += r * cm.asDiagonal() * r.transpose();
    u.topRightCorner(n_, m).noalias() = -l * sn.asDiagonal() * r.transpose();
    u.bottomLeftCorner(m, n_) = -u.topRightCorner(n_, m).transpose();
    u.topRows(n_) = (a.eigenvectors() * u.topRows(n_)).eval();
    u.bottomRows(m) = (b_ * u.bottomRows(m)).eval();
    M d = t * c.transpose(), f = t.transpose() * c;
    M aa = 0.5 * (d + d.transpose()), bb = -0.5 * (f + f.transpose());
    aa.diagonal() += a.eigenvalues();
    bb.diagonal() += eb_;
    M y = u.leftCols(n_) * aa * u.leftCols(n_).transpose();
    y.noalias() += u.rightCols(m) * bb * u.rightCols(m).transpose();
    return 0.5 * (y + y.transpose());
  }

 private:
  I n_, pairs_ = 0;
  bool all_;
  std::string report_;
  M initial_, b_;
  Eigen::VectorXd eb_;
};
}  // namespace xtp
}  // namespace votca
