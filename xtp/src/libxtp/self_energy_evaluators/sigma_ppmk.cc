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

// Standard includes
#include <stdexcept>
#include <string>

// Local VOTCA includes
#include "sigma_ppmk.h"
#include "votca/xtp/rpa.h"
#include "votca/xtp/screening_kernels.h"
#include "votca/xtp/stieltjes_fit.h"
#include "votca/xtp/threecenter.h"

namespace votca {
namespace xtp {

void Sigma_PPMK::PrepareScreening() {
  if (Mmn_.HasAdditionalResponse()) {
    throw std::runtime_error(
        "Sigma_PPMK: an additional response (inactive_screening) is only "
        "available at the plasmon-pole fitting points; use sigma_integrator "
        "ppm or exact");
  }
  K_ = opt_.ppmk_poles;
  nu_ = stieltjes_fit::Frequencies(K_, opt_.ppmk_nu, opt_.ppmk_ratio);
  offdiag_ = opt_.ppmk_offdiagonal;
  const Index naux = Mmn_.auxsize();
  const Index L = nu_.size();

  // frame: eigenvectors of eps(0), as in the plasmon-pole model
  Eigen::MatrixXd phi;
  Eigen::MatrixXd F(naux, L);  // eps^-1_ii(i nu_l) - 1 in the frame
  std::vector<Eigen::MatrixXd> woff(static_cast<std::size_t>(L));
  {
    OptionalTiming t(timings_, "screening: PPMK eps matrices and frame");
    const SymmetricEigenSystem es =
        SymmetricEigen(rpa_.calculate_epsilon_r(0.0));
    phi = es.vectors;
    F.col(0) = (es.values.cwiseInverse().array() - 1.0).matrix();
    for (Index l = 1; l < L; ++l) {
      const Eigen::MatrixXd eps = rpa_.calculate_epsilon_i(nu_(l));
      const CholeskyFactor chol(eps);
      if (!chol.ok()) {
        throw std::runtime_error(
            "Sigma_PPMK: eps(i nu) is not positive definite");
      }
      Eigen::MatrixXd w = phi.transpose() * chol.Solve(phi);
      w.diagonal().array() -= 1.0;
      F.col(l) = w.diagonal();
      if (offdiag_) {
        w.diagonal().setZero();
        woff[static_cast<std::size_t>(l)] = std::move(w);
      }
    }
  }

  // diagonal: K poles per mode
  const stieltjes_fit::ModePoles fit = stieltjes_fit::FitModes(nu_, F, K_);
  reduced_ = fit.reduced;
  failed_ = fit.failed;
  active_ = (fit.a.rowwise().sum().array() > 0.0).count();
  pole_omega_.assign(static_cast<std::size_t>(K_), Eigen::VectorXd());
  pole_fac_.assign(static_cast<std::size_t>(K_), Eigen::VectorXd());
  for (Index j = 0; j < K_; ++j) {
    pole_omega_[std::size_t(j)] = fit.omega.col(j);
    pole_fac_[std::size_t(j)] = 0.5 * fit.a.col(j);
  }

  // off-diagonal: 2K shared poles, residues from the interpolation
  if (offdiag_) {
    off_omega_.resize(L);
    off_omega_.head(L - 1) = nu_.tail(L - 1);
    off_omega_(L - 1) = nu_(L - 1) * opt_.ppmk_ratio;
    Eigen::MatrixXd G(L, L);
    for (Index l = 0; l < L; ++l) {
      for (Index k = 0; k < L; ++k) {
        G(l, k) =
            -off_omega_(k) / (nu_(l) * nu_(l) + off_omega_(k) * off_omega_(k));
      }
    }
    const Eigen::MatrixXd Ginv = G.fullPivLu().inverse();
    off_A_.assign(static_cast<std::size_t>(L),
                  Eigen::MatrixXd::Zero(naux, naux));
    for (Index k = 0; k < L; ++k) {
      for (Index l = 1; l < L; ++l) {  // W_off(0) = 0 in this frame
        off_A_[std::size_t(k)] += Ginv(k, l) * woff[std::size_t(l)];
      }
    }
  }

  {
    OptionalTiming t(timings_, "screening: rotate Mmn (PPM frame)");
    Mmn_.MultiplyRightWithAuxMatrix(phi);
  }

  if (offdiag_) {
    OptionalTiming t(timings_, "screening: PPMK coupling weights");
    const Index B = Mmn_.nsize();
    const Index qpoffset = opt_.qpmin - opt_.rpamin;
    off_w_.resize(B * L, qptotal_);
#pragma omp parallel for schedule(dynamic)
    for (Index n = 0; n < qptotal_; ++n) {
      const Eigen::MatrixXd& M = Mmn_[n + qpoffset];
      Eigen::Map<Eigen::MatrixXd> w(off_w_.col(n).data(), B, L);
      for (Index k = 0; k < L; ++k) {
        w.col(k) =
            0.5 * (M * off_A_[std::size_t(k)]).cwiseProduct(M).rowwise().sum();
      }
    }
  }
}

std::string Sigma_PPMK::ScreeningSummary() const {
  return "PPMK: " + std::to_string(K_) + " poles per mode, " +
         std::to_string(active_) + " active modes (" +
         std::to_string(reduced_) + " with fewer poles, " +
         std::to_string(failed_) + " without fit)" +
         (offdiag_ ? ", mode coupling with " +
                         std::to_string(off_omega_.size()) + " shared poles"
                   : std::string(", no mode coupling"));
}

ExactPoles Sigma_PPMK::OffPoles() const {
  return ExactPoles{rpa_.getRPAInputEnergies(), opt_.homo + 1 - opt_.rpamin,
                    off_omega_, opt_.eta};
}

template <class Term>
double Sigma_PPMK::AccumulateDiag(Index gw_level, double frequency,
                                  Term term) const {
  const Index lumo = opt_.homo + 1 - opt_.rpamin;
  const Index levelsum = Mmn_.nsize();
  const Eigen::MatrixXd& M = Mmn_[gw_level + opt_.qpmin - opt_.rpamin];
  const auto e = rpa_.getRPAInputEnergies().array();
  double sum = 0.0;
  for (Index j = 0; j < K_; ++j) {
    const Eigen::VectorXd& om = pole_omega_[std::size_t(j)];
    const Eigen::VectorXd& fac = pole_fac_[std::size_t(j)];
    for (Index i = 0; i < M.cols(); ++i) {
      if (fac(i) == 0.0) {
        continue;
      }
      const auto m2 = M.col(i).array().square();
      const auto t_occ = (frequency + om(i)) - e.head(lumo);
      const auto t_virt = (frequency - om(i)) - e.tail(levelsum - lumo);
      sum += fac(i) * ((m2.head(lumo) * term(t_occ)).sum() +
                       (m2.tail(levelsum - lumo) * term(t_virt)).sum());
    }
  }
  if (offdiag_) {
    const ExactPoles p = OffPoles();
    const double* w = off_w_.col(gw_level).data();
    const Index B = p.nlevels();
    for (Index k = 0; k < p.nmodes(); ++k) {
      const auto t_occ = (frequency + p.omegas(k)) - e.head(lumo);
      const auto t_virt = (frequency - p.omegas(k)) - e.tail(levelsum - lumo);
      const Eigen::Map<const Eigen::ArrayXd> wk(w + B * k, B);
      sum += (wk.head(lumo) * term(t_occ)).sum() +
             (wk.tail(levelsum - lumo) * term(t_virt)).sum();
    }
  }
  return sum;
}

PoleSlope Sigma_PPMK::FrozenSlope(Index level, double frequency,
                                  double s) const {
  PoleSlope result;
  const auto poles = OffPoles();
  const auto& M = Mmn_[level + opt_.qpmin - opt_.rpamin];
  for (Index j = 0; j < K_; ++j) {
    for (Index i = 0; i < M.cols(); ++i) {
      const double fac = pole_fac_[std::size_t(j)](i);
      if (fac == 0.) continue;
      const double omega = pole_omega_[std::size_t(j)](i);
      for (Index m = 0; m < M.rows(); ++m) {
        const double z = poles.energies(m) + (m < poles.n_occ ? -omega : omega);
        result.Add(frequency, z, fac * M(m, i) * M(m, i), poles.eta, s, m, i,
                   j);
      }
    }
  }
  if (offdiag_) {
    for (Index k = 0; k < poles.nmodes(); ++k) {
      for (Index m = 0; m < poles.nlevels(); ++m) {
        const double omega = poles.omegas(k);
        const double z = poles.energies(m) + (m < poles.n_occ ? -omega : omega);
        result.Add(frequency, z, off_w_(m + poles.nlevels() * k, level),
                   poles.eta, s, m, k, -2);
      }
    }
  }
  return result;
}

double Sigma_PPMK::CalcCorrelationDiagElement(Index gw_level,
                                              double frequency) const {
  CountDiagEval();
  const double eta2 = opt_.eta * opt_.eta;
  return AccumulateDiag(gw_level, frequency, [eta2](const auto& t) {
    return t / (t.square() + eta2);
  });
}

double Sigma_PPMK::CalcCorrelationDiagElementDerivative(
    Index gw_level, double frequency) const {
  const double eta2 = opt_.eta * opt_.eta;
  return AccumulateDiag(gw_level, frequency, [eta2](const auto& t) {
    return (eta2 - t.square()) / (t.square() + eta2).square();
  });
}

Eigen::VectorXd Sigma_PPMK::CalcCorrelationDiagElements(
    Index gw_level, const Eigen::VectorXd& frequencies) const {
  for (Index i = 0; i < frequencies.size(); ++i) {
    CountDiagEval();
  }
  // diagonal part: per pole index j a pole sum of the exact form (far poles
  // by Chebyshev interpolation), the integrals of the level read once
  const Index qpoffset = opt_.qpmin - opt_.rpamin;
  const Eigen::VectorXd& energies = rpa_.getRPAInputEnergies();
  const Index n_occ = opt_.homo + 1 - opt_.rpamin;
  Eigen::VectorXd result = Eigen::VectorXd::Zero(frequencies.size());
  for (Index j = 0; j < K_; ++j) {
    const ExactPoles poles{energies, n_occ, pole_omega_[std::size_t(j)],
                           opt_.eta};
    result +=
        exact_pole_sums::Values(poles, Mmn_[gw_level + qpoffset].data(),
                                frequencies, pole_fac_[std::size_t(j)].data());
  }
  if (offdiag_) {
    result += exact_pole_sums::ValuesDirectWeighted(
        OffPoles(), off_w_.col(gw_level).data(), frequencies);
  }
  return result;
}

double Sigma_PPMK::CalcCorrelationOffDiagElement(Index gw_level1,
                                                 Index gw_level2,
                                                 double frequency1,
                                                 double frequency2) const {
  const Index lumo = opt_.homo + 1 - opt_.rpamin;
  const double eta2 = opt_.eta * opt_.eta;
  const Index qpoffset = opt_.qpmin - opt_.rpamin;
  const Eigen::MatrixXd& M1 = Mmn_[gw_level1 + qpoffset];
  const Eigen::MatrixXd& M2 = Mmn_[gw_level2 + qpoffset];
  const Eigen::ArrayXd e = rpa_.getRPAInputEnergies().array();
  auto f2 = [&](double om) {  // f(w1 - z) + f(w2 - z), z = e -+ om
    Eigen::ArrayXd z = e;
    z.head(lumo) -= om;
    z.tail(z.size() - lumo) += om;
    const Eigen::ArrayXd t1 = frequency1 - z;
    const Eigen::ArrayXd t2 = frequency2 - z;
    return Eigen::ArrayXd(t1 / (t1.square() + eta2) +
                          t2 / (t2.square() + eta2));
  };
  double sigma = 0.0;
  // diagonal part: 1/2 x (a/2) x [f1 + f2] per pole, as Sigma_PPM
  for (Index j = 0; j < K_; ++j) {
    const Eigen::VectorXd& om = pole_omega_[std::size_t(j)];
    const Eigen::VectorXd& fac = pole_fac_[std::size_t(j)];
    for (Index i = 0; i < M1.cols(); ++i) {
      if (fac(i) == 0.0) {
        continue;
      }
      sigma += 0.5 * fac(i) *
               (f2(om(i)) * M1.col(i).array() * M2.col(i).array()).sum();
    }
  }
  if (offdiag_) {
    // 1/2 sum_k (M1 A_k M2^T)_ll x 1/2 [f1 + f2]
    for (Index k = 0; k < off_omega_.size(); ++k) {
      const Eigen::ArrayXd q = (M1 * off_A_[std::size_t(k)])
                                   .cwiseProduct(M2)
                                   .rowwise()
                                   .sum()
                                   .array();
      sigma += 0.25 * (f2(off_omega_(k)) * q).sum();
    }
  }
  return sigma;
}

Eigen::MatrixXd Sigma_PPMK::CalcCorrelationOffDiag(
    const Eigen::VectorXd& frequencies) const {
  const Index lumo = opt_.homo + 1 - opt_.rpamin;
  const double eta2 = opt_.eta * opt_.eta;
  const Index levelsum = Mmn_.nsize();
  const Index auxsize = Mmn_.auxsize();
  const Index qpoffset = opt_.qpmin - opt_.rpamin;
  const Eigen::ArrayXd energies = rpa_.getRPAInputEnergies().array();
  // Sigma_mn = A_mn + A_nm, A_mn = sum_{l,P} X_m(l,P) M_n(l,P) with
  //   X_m(l,P) = sum_j a_Pj/4 M_m(l,P) f(w_m - e_l -+ Omega_Pj)
  //            + sum_k 1/4 f(w_m - e_l -+ Omega_k) (M_m A_k)(l,P)
  const Eigen::MatrixXd A =
      PairContraction(levelsum, [&](Index m, Eigen::MatrixXd& X) {
        const Eigen::MatrixXd& M = Mmn_[m + qpoffset];
        X = Eigen::MatrixXd::Zero(levelsum, auxsize);
        const double w = frequencies(m);
        Eigen::ArrayXd t(levelsum);
        auto fill_t = [&](double om) {
          t = w - energies;
          t.head(lumo) += om;
          t.tail(levelsum - lumo) -= om;
          return Eigen::ArrayXd(t / (t.square() + eta2));
        };
        for (Index j = 0; j < K_; ++j) {
          const Eigen::VectorXd& om = pole_omega_[std::size_t(j)];
          const Eigen::VectorXd& fac = pole_fac_[std::size_t(j)];
          for (Index i = 0; i < auxsize; ++i) {
            if (fac(i) == 0.0) {
              continue;
            }
            X.col(i).array() += 0.5 * fac(i) * M.col(i).array() * fill_t(om(i));
          }
        }
        if (offdiag_) {
          for (Index k = 0; k < off_omega_.size(); ++k) {
            X.noalias() +=
                (0.25 * fill_t(off_omega_(k))).matrix().asDiagonal() *
                (M * off_A_[std::size_t(k)]);
          }
        }
      });
  Eigen::MatrixXd result = A + A.transpose();
  result.diagonal().setZero();
  return result;
}

Eigen::MatrixXd Sigma_PPMK::CalcCorrelationSRG(
    const Eigen::VectorXd& frequencies, double s) const {
  if (!(s > 0.0)) {
    throw std::runtime_error("SRG flow parameter s must be positive");
  }
  if (frequencies.size() != qptotal_) {
    throw std::runtime_error("CalcCorrelationSRG: one frequency per level");
  }
  const Index lumo = opt_.homo + 1 - opt_.rpamin;
  const Index B = Mmn_.nsize();
  const Index qpoffset = opt_.qpmin - opt_.rpamin;
  const Eigen::ArrayXd e = rpa_.getRPAInputEnergies().array();
  // the poles of the modes: z(m, i) = e_m -+ Omega_ij, per pole index j
  std::vector<Eigen::ArrayXXd> zj(static_cast<std::size_t>(K_));
  for (Index j = 0; j < K_; ++j) {
    Eigen::ArrayXXd z = e.replicate(1, Mmn_.auxsize());
    const Eigen::ArrayXd om = pole_omega_[std::size_t(j)].array();
    z.topRows(lumo).rowwise() -= om.transpose();
    z.bottomRows(B - lumo).rowwise() += om.transpose();
    zj[std::size_t(j)] = std::move(z);
  }
  // (d1 + d2) (1 - exp(-s D)) / D, D = d1^2 + d2^2, limit s (d1 + d2) at 0
  auto kernel = [s](const auto& d1, const auto& d2) {
    const auto D = (d1.square() + d2.square()).eval();
    const auto damp = (s * D < 1e-12)
                          .select(s, -(-s * D).unaryExpr([](double x) {
                            return std::expm1(x);
                          }) / D.max(1e-300))
                          .eval();
    return ((d1 + d2) * damp).eval();
  };
  Eigen::MatrixXd result(qptotal_, qptotal_);
#pragma omp parallel for schedule(dynamic)
  for (Index n1 = 0; n1 < qptotal_; ++n1) {
    const Eigen::MatrixXd& M1 = Mmn_[n1 + qpoffset];
    std::vector<Eigen::MatrixXd> X;
    Eigen::ArrayXXd zoff;
    if (offdiag_) {
      X.resize(off_A_.size());
      for (std::size_t k = 0; k < off_A_.size(); ++k) {
        X[k] = M1 * off_A_[k];
      }
      zoff = e.replicate(1, off_omega_.size());
      zoff.topRows(lumo).rowwise() -= off_omega_.array().transpose();
      zoff.bottomRows(B - lumo).rowwise() += off_omega_.array().transpose();
    }
    for (Index n2 = 0; n2 <= n1; ++n2) {
      const Eigen::MatrixXd& M2 = Mmn_[n2 + qpoffset];
      const Eigen::ArrayXXd m12 = M1.array() * M2.array();
      double value = 0.0;
      for (Index j = 0; j < K_; ++j) {
        const Eigen::ArrayXXd& z = zj[std::size_t(j)];
        const Eigen::ArrayXXd g =
            kernel(frequencies(n1) - z, frequencies(n2) - z);
        value +=
            (m12 * g).matrix().colwise().sum().dot(pole_fac_[std::size_t(j)]);
      }
      if (offdiag_) {
        Eigen::ArrayXXd q(B, off_omega_.size());
        for (std::size_t k = 0; k < X.size(); ++k) {
          q.col(Index(k)) = 0.5 * X[k].cwiseProduct(M2).rowwise().sum().array();
        }
        const Eigen::ArrayXXd g =
            kernel(frequencies(n1) - zoff, frequencies(n2) - zoff);
        value += (q * g).sum();
      }
      result(n1, n2) = value;
      result(n2, n1) = value;
    }
  }
  return result;
}

}  // namespace xtp
}  // namespace votca
