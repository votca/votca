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

// Relaxed difference density of a UKS BSE excitation energy (TDA or full)
// with static RPA screening, or of the QP energy of one level of one spin:
// the open-shell version of the Lagrangian in bsegradient.cc, without the
// nuclear gradient. The QP corrections are fixed or (qp_response) respond
// as in bsegradient.cc (plasmon-pole model, G0W0 or evGW), per spin with the
// one PPM of the spin-summed screening; the v_xc expectation values add
// Q_s += 2 Vxc_s u_s and L_s += 2 Gu_s with Gu_t = sum_s f_xc^{ts} U_s.
//
// Notation as in bsegradient.cc, with a spin label s on everything that
// belongs to one channel: MOs C_s, KS energies eps_s, B^{sP}_pq. The BSE
// windows of spin s are v in [vmin, homo_s], c in [homo_s + 1, cmax]; the RPA
// window k in [rpamin, homo_s], d in [homo_s + 1, rpamax].
//
// Energy (normalized X, Y; the full BSE as in bsegradient.cc):
//   Omega = sum_s sum_vc (X_s^2 + Y_s^2)_vc (e_sc - e_sv) + |x|^2
//           - sum_s [X_s, Y_s direct terms with M]
//   x^P = sum_s sum_vc (X + Y)_s,vc B^{sP}_vc       (exchange: all spin blocks)
//   eps = 1 + sum_s sum_kd f(Delta_s,kd) b_s,kd b_s,kd^T,
//   f(D) = 2 D / (D^2 + eta^2)                       (per spin; RPA_UKS)
//   M = eps^-1,
// the direct terms (A: -X B_vv' M B_cc' X; B: Hd2) within each spin block,
// with the one spin-summed M. The partial derivatives g^{sP} = dOmega/dB^{sP}
// and w_s = dOmega/deps_s follow term by term as in the closed-shell code.
//
// Orbital response of the unrestricted KS reference, per spin (U_s, S_s =
// C_s^T dS C_s, F'_s = F^(R) + G_s[dD]):
//   same space: U_rp = (F'_rp - eps_p S_rp) / (eps_p - eps_r)
//   diagonal:   U_pp = -S_pp / 2, deps_p = F'_pp - eps_p S_pp
//   occ-virt:   (eps_a - eps_i) U_ai + G_ai[d(U)] = -(F^(R)_ai - eps_i S_ai
//               + G_ai[d(S_oo)])
// with the spin densities dD_s (dD_s,ai = dD_s,ia = U_s,ai, dD_s,jk = -S_jk)
// and the UKS Fock response
//   G_s[d] = J[d_a + d_b] - a_x K[d_s] + sum_t f_xc^{st} d_t.
// The orbital part of sum g dB is sum_s sum_rp U_s,rp Q_s,rp with Q as in
// bsegradient.cc per spin. Collecting the same-space and diagonal terms into
// D_s (as there) and using the symmetry of G,
//   L_s,ai = Q_s,ai - Q_s,ia + 2 G_s,ai[D],
//   (Delta eps + G o d) Z = L   (unrestricted Z-vector, both spins coupled),
// and the relaxed density P_s = D_s (same-space blocks), P_s,ai = P_s,ia =
// -Z_s,ai / 2, so that dOmega = sum_s Tr(F^(R)_s P_s) + (overlap terms) and
// for a perturbation h' at fixed basis dOmega/dlambda = Tr(h' (P_a + P_b)).
// For a closed shell (C_a = C_b) the singlet-like exciton [X; X] / sqrt 2
// gives the RKS singlet density and [X; -X] / sqrt 2 the triplet one.

// Local VOTCA includes
#include "votca/xtp/aomatrix.h"
#include "votca/xtp/dftengine.h"
#include "votca/xtp/dftgradient.h"
#include "votca/xtp/eigen.h"
#include "votca/xtp/orbitals.h"
#include "votca/xtp/out_of_window_shift.h"
#include "votca/xtp/riderivatives.h"
#include "votca/xtp/screening_kernels.h"

// Standard includes
#include <array>
#include <chrono>
#include <cmath>
#include <functional>
#include <string>
#include <vector>

namespace votca {
namespace xtp {

// libint2_derivative_calls.cc
using AOMatrixDerivative = std::array<Eigen::MatrixXd, 3>;
std::vector<AOMatrixDerivative> ComputeOverlapDerivatives(
    const AOBasis& aobasis);
std::vector<AOMatrixDerivative> ComputeKineticDerivatives(
    const AOBasis& aobasis);
std::vector<AOMatrixDerivative> ComputeNuclearAttractionDerivatives(
    const AOBasis& aobasis, const QMMolecule& atoms);
bool HasLibint2DerivativeSupport();

namespace {
Eigen::MatrixXd ContractAODerivatives(const std::vector<AOMatrixDerivative>& d,
                                      const Eigen::MatrixXd& P) {
  Eigen::MatrixXd grad = Eigen::MatrixXd::Zero(Index(d.size()), 3);
  for (Index a = 0; a < Index(d.size()); ++a) {
    for (Index k = 0; k < 3; ++k) {
      grad(a, k) = d[std::size_t(a)][std::size_t(k)].cwiseProduct(P).sum();
    }
  }
  return grad;
}
}  // namespace

DFTEngine::BSEGradientResultUKS DFTEngine::BSEExcitationRelaxedDensityUKS(
    const Orbitals& orb, const BSEGradientInputUKS& input) {
  // TDDFT: no RPA screening; its window is set to the excitation window so
  // that the index bookkeeping below is unchanged
  const bool tddft = input.tddft;
  BSEGradientInputUKS tddft_input;
  if (tddft) {
    if (!input.density_only || input.qp_response || input.qp_level >= 0) {
      throw std::runtime_error(
          "BSEExcitationRelaxedDensityUKS: TDDFT excitations only, relaxed "
          "density only");
    }
    tddft_input = input;
    tddft_input.rpamin = input.vmin;
    tddft_input.rpamax = input.cmax;
    tddft_input.energies_rpa = input.energies_bse;
  }
  const BSEGradientInputUKS& in = tddft ? tddft_input : input;
  if (auxbasis_name_.empty()) {
    throw std::runtime_error(
        "BSEExcitationRelaxedDensityUKS: needs the RI ground state "
        "(auxbasisset)");
  }
  if (!ecp_name_.empty()) {
    throw std::runtime_error(
        "BSEExcitationRelaxedDensityUKS: ECPs are not supported");
  }
  if (!orb.hasUnrestrictedOrbitals()) {
    throw std::runtime_error(
        "BSEExcitationRelaxedDensityUKS: needs unrestricted orbitals");
  }
  if (!in.density_only && !HasLibint2DerivativeSupport()) {
    throw std::runtime_error(
        "BSEExcitationRelaxedDensityUKS: the nuclear gradient needs libint2 "
        "derivative integrals");
  }
  // wall time of the phases, logged at the end
  std::vector<std::pair<std::string, double>> phase_times;
  auto phase_start = std::chrono::steady_clock::now();
  auto phase = [&](const std::string& name) {
    const auto now = std::chrono::steady_clock::now();
    phase_times.emplace_back(
        name, std::chrono::duration<double>(now - phase_start).count());
    phase_start = now;
  };
  Orbitals work = orb;
  Prepare(work);
  const QMMolecule& mol = work.QMAtoms();
  const Vxc_Potential<Vxc_Grid> vxc = SetupVxc(mol);

  const std::array<const tools::EigenSystem*, 2> mos{&orb.MOs(),
                                                     &orb.MOs_beta()};
  const std::array<Index, 2> nocc{orb.getNumberOfAlphaElectrons(),
                                  orb.getNumberOfBetaElectrons()};
  const Index nmo = orb.MOs().eigenvectors().cols();
  const Index lo = std::min(in.vmin, in.rpamin);
  const Index hi = std::max(in.cmax, in.rpamax);
  const Index nw = hi - lo + 1;
  const Index v0 = in.vmin - lo;
  const Index k0 = in.rpamin - lo;

  struct Spin {
    Eigen::MatrixXd C, Cw, P0;
    Eigen::VectorXd eps, eA, eP;
    Index homo, c0, vt, ct, nk, nd, offset;
    Eigen::MatrixXd X, Y;  // (v, c)
  };
  std::array<Spin, 2> sp;
  Index offset = 0;
  for (std::size_t s = 0; s < 2; ++s) {
    Spin& q = sp[s];
    q.C = mos[s]->eigenvectors();
    q.eps = mos[s]->eigenvalues();
    q.homo = nocc[s] - 1;
    if (in.vmin < 0 || in.vmin > q.homo || in.cmax <= q.homo ||
        in.cmax >= nmo || in.rpamin < 0 || in.rpamin > q.homo ||
        in.rpamax <= q.homo || in.rpamax >= nmo) {
      throw std::runtime_error(
          "BSEExcitationRelaxedDensityUKS: invalid windows");
    }
    q.Cw = q.C.middleCols(lo, nw);
    q.P0 = q.C.leftCols(nocc[s]) * q.C.leftCols(nocc[s]).transpose();
    q.c0 = q.homo + 1 - lo;
    q.vt = q.homo - in.vmin + 1;
    q.ct = in.cmax - q.homo;
    q.nk = q.homo - in.rpamin + 1;
    q.nd = in.rpamax - q.homo;
    q.offset = offset;
    offset += q.vt * q.ct;
    if (in.energies_bse[s].size() != in.cmax - in.vmin + 1 ||
        in.energies_rpa[s].size() != in.rpamax - in.rpamin + 1) {
      throw std::runtime_error("BSEExcitationRelaxedDensityUKS: input sizes");
    }
    q.eA = Eigen::VectorXd::Zero(nw);
    q.eA.segment(v0, in.cmax - in.vmin + 1) = in.energies_bse[s];
    q.eP = Eigen::VectorXd::Zero(nw);
    q.eP.segment(k0, in.rpamax - in.rpamin + 1) = in.energies_rpa[s];
  }
  const bool has_bse = in.qp_level < 0;
  const bool full = has_bse && in.Y.size() > 0;
  double norm = 1.0;
  if (has_bse) {
    if (in.X.size() != offset || (full && in.Y.size() != offset)) {
      throw std::runtime_error(
          "BSEExcitationRelaxedDensityUKS: amplitudes do not match the alpha "
          "and beta BSE windows");
    }
    norm = 0.0;
    for (Spin& q : sp) {
      q.X =
          Eigen::Map<const Eigen::MatrixXd>(in.X.data() + q.offset, q.ct, q.vt)
              .transpose();
      q.Y = full ? Eigen::MatrixXd(Eigen::Map<const Eigen::MatrixXd>(
                                       in.Y.data() + q.offset, q.ct, q.vt)
                                       .transpose())
                 : Eigen::MatrixXd::Zero(q.vt, q.ct);
      norm += q.X.squaredNorm() - q.Y.squaredNorm();
    }
    if (norm <= 0.0) {
      throw std::runtime_error(
          "BSEExcitationRelaxedDensityUKS: X X - Y Y <= 0");
    }
  } else if (in.qp_spin < 0 || in.qp_spin > 1 || in.qp_level < in.vmin ||
             in.qp_level > in.cmax) {
    throw std::runtime_error(
        "BSEExcitationRelaxedDensityUKS: QP level or spin out of range");
  }
  if (in.qp_response) {
    if (in.sigma_integrator != "ppm" && in.sigma_integrator != "exact") {
      throw std::runtime_error(
          "BSEExcitationRelaxedDensityUKS: QP response only for the ppm and "
          "exact self-energies");
    }
    if (in.qpmin < in.rpamin || in.qpmax > in.rpamax || in.qpmin > in.qpmax ||
        in.qp_energies[0].size() != in.qpmax - in.qpmin + 1 ||
        in.qp_energies[1].size() != in.qpmax - in.qpmin + 1) {
      throw std::runtime_error(
          "BSEExcitationRelaxedDensityUKS: QP window must lie in the RPA "
          "window");
    }
  }

  // ---- B^{sP}_pq over the window, L = V^-1/2
  AOCoulomb aocoulomb;
  aocoulomb.Fill(auxbasis_);
  const Index naux = auxbasis_.AOBasisSize();
  Eigen::MatrixXd Lmet;
  {
    const SymmetricEigenSystem es = SymmetricEigen(aocoulomb.Matrix());
    if (es.values.minCoeff() <= 0.0) {
      throw std::runtime_error(
          "BSEExcitationRelaxedDensityUKS: aux Coulomb metric not positive "
          "definite");
    }
    Lmet = es.vectors * es.values.cwiseInverse().cwiseSqrt().asDiagonal() *
           es.vectors.transpose();
  }
  std::array<Eigen::MatrixXd, 2> Bmat{Eigen::MatrixXd(nw * nw, naux),
                                      Eigen::MatrixXd(nw * nw, naux)};
  ForEachThreeCenterIntegral(
      auxbasis_, dftbasis_, [&](Index R, const Eigen::MatrixXd& I) {
        for (std::size_t s = 0; s < 2; ++s) {
          const Eigen::MatrixXd m = sp[s].Cw.transpose() * (I * sp[s].Cw);
          Bmat[s].col(R) = Eigen::Map<const Eigen::VectorXd>(m.data(), nw * nw);
        }
      });
  for (std::size_t s = 0; s < 2; ++s) {
    Bmat[s] = (Bmat[s] * Lmet).eval();
  }
  auto B = [&](std::size_t s, Index P) {
    return Eigen::Map<const Eigen::MatrixXd>(Bmat[s].col(P).data(), nw, nw);
  };
  std::array<Eigen::MatrixXd, 2> gmat{Eigen::MatrixXd::Zero(nw * nw, naux),
                                      Eigen::MatrixXd::Zero(nw * nw, naux)};
  auto g = [&](std::size_t s, Index P) {
    return Eigen::Map<Eigen::MatrixXd>(gmat[s].col(P).data(), nw, nw);
  };
  phase("setup and integrals B");
  // weights of dOmega on the energies: wA on those of the BSE Hamiltonian
  // (or on the target QP level), w on those of the RPA screening
  std::array<Eigen::VectorXd, 2> w{Eigen::VectorXd::Zero(nw),
                                   Eigen::VectorXd::Zero(nw)};
  std::array<Eigen::VectorXd, 2> wA{Eigen::VectorXd::Zero(nw),
                                    Eigen::VectorXd::Zero(nw)};

  // static RPA screening, spin summed (the BSE kernel and the PPM)
  const double eta2 = in.eta * in.eta;
  std::array<Eigen::MatrixXd, 2> Bkd;
  std::array<Eigen::VectorXd, 2> f, fprime;
  Eigen::MatrixXd epsilon = Eigen::MatrixXd::Identity(naux, naux);
  for (std::size_t s = 0; s < 2; ++s) {
    const Spin& q = sp[s];
    f[s].resize(q.nk * q.nd);
    fprime[s].resize(q.nk * q.nd);
    for (Index d = 0; d < q.nd; ++d) {
      for (Index k = 0; k < q.nk; ++k) {
        const double Delta = q.eP(q.c0 + d) - q.eP(k0 + k);
        const double den = Delta * Delta + eta2;
        f[s](k + q.nk * d) = 2.0 * Delta / den;
        fprime[s](k + q.nk * d) = 2.0 * (eta2 - Delta * Delta) / (den * den);
      }
    }
    Bkd[s].resize(q.nk * q.nd, naux);
    for (Index P = 0; P < naux; ++P) {
      const auto b = B(s, P);
      for (Index d = 0; d < q.nd; ++d) {
        Bkd[s].col(P).segment(q.nk * d, q.nk) = b.block(k0, q.c0 + d, q.nk, 1);
      }
    }
    if (!tddft) {
      epsilon.noalias() += Bkd[s].transpose() * f[s].asDiagonal() * Bkd[s];
    }
  }

  double omega_qp = 0.0;
  double omega_x = 0.0;
  double omega_d = 0.0;
  if (has_bse) {
    // QP part: weights on the BSE energies
    for (std::size_t s = 0; s < 2; ++s) {
      const Spin& q = sp[s];
      for (Index v = 0; v < q.vt; ++v) {
        for (Index c = 0; c < q.ct; ++c) {
          const double x2 = q.X(v, c) * q.X(v, c) + q.Y(v, c) * q.Y(v, c);
          omega_qp += x2 * (q.eA(q.c0 + c) - q.eA(v0 + v));
          wA[s](q.c0 + c) += x2;
          wA[s](v0 + v) -= x2;
        }
      }
    }

    // exchange, all spin blocks: |x|^2, x from X + Y
    Eigen::VectorXd x = Eigen::VectorXd::Zero(naux);
    for (std::size_t s = 0; s < 2; ++s) {
      const Spin& q = sp[s];
      const Eigen::MatrixXd XpY = q.X + q.Y;
      for (Index P = 0; P < naux; ++P) {
        x(P) += XpY.cwiseProduct(B(s, P).block(v0, q.c0, q.vt, q.ct)).sum();
      }
    }
    omega_x = x.squaredNorm();
    for (std::size_t s = 0; s < 2; ++s) {
      const Spin& q = sp[s];
      const Eigen::MatrixXd XpY = q.X + q.Y;
      for (Index P = 0; P < naux; ++P) {
        g(s, P).block(v0, q.c0, q.vt, q.ct) += 2.0 * x(P) * XpY;
      }
    }

    Eigen::MatrixXd M;
    if (tddft) {
      M = ScaHFX_ * Eigen::MatrixXd::Identity(naux, naux);
    } else {
      SymmetricEigenSystem es = SymmetricEigen(epsilon);
      for (Index i = 0; i < es.values.size(); ++i) {
        es.values(i) = (es.values(i) > 1e-8) ? 1.0 / es.values(i) : 0.0;
      }
      M = es.vectors * es.values.asDiagonal() * es.vectors.transpose();
    }

    // direct terms within each spin block
    Eigen::MatrixXd GammaW = Eigen::MatrixXd::Zero(naux, naux);
    for (std::size_t s = 0; s < 2; ++s) {
      const Spin& q = sp[s];
      if (q.vt * q.ct == 0) {
        continue;
      }
      const Index vt = q.vt, ct = q.ct, c0 = q.c0;
      Eigen::MatrixXd Bvv(vt * vt, naux), Ymat(vt * vt, naux),
          Zmat(ct * ct, naux);
      for (Index P = 0; P < naux; ++P) {
        const auto b = B(s, P);
        const Eigen::MatrixXd bvv = b.block(v0, v0, vt, vt);
        const Eigen::MatrixXd bcc = b.block(c0, c0, ct, ct);
        Eigen::MatrixXd Yq = q.X * bcc * q.X.transpose();
        Eigen::MatrixXd Zc = q.X.transpose() * bvv * q.X;
        if (full) {
          Yq += q.Y * bcc * q.Y.transpose();
          Zc += q.Y.transpose() * bvv * q.Y;
        }
        Bvv.col(P) = Eigen::Map<const Eigen::VectorXd>(bvv.data(), vt * vt);
        Ymat.col(P) = Eigen::Map<const Eigen::VectorXd>(Yq.data(), vt * vt);
        Zmat.col(P) = Eigen::Map<const Eigen::VectorXd>(Zc.data(), ct * ct);
      }
      GammaW.noalias() += Bvv.transpose() * Ymat;
      {
        const Eigen::MatrixXd MY = Ymat * M;
        const Eigen::MatrixXd MZ = Zmat * M;
        for (Index P = 0; P < naux; ++P) {
          g(s, P).block(v0, v0, vt, vt) -=
              Eigen::Map<const Eigen::MatrixXd>(MY.col(P).data(), vt, vt);
          g(s, P).block(c0, c0, ct, ct) -=
              Eigen::Map<const Eigen::MatrixXd>(MZ.col(P).data(), ct, ct);
        }
      }
      if (full) {
        Eigen::MatrixXd Bvc(vt * ct, naux), Tmat(vt * ct, naux),
            Tpmat(vt * ct, naux);
        for (Index P = 0; P < naux; ++P) {
          const Eigen::MatrixXd bvc = B(s, P).block(v0, c0, vt, ct);
          const Eigen::MatrixXd T = q.X * bvc.transpose() * q.Y;
          const Eigen::MatrixXd Tp = q.Y * bvc.transpose() * q.X;
          Bvc.col(P) = Eigen::Map<const Eigen::VectorXd>(bvc.data(), vt * ct);
          Tmat.col(P) = Eigen::Map<const Eigen::VectorXd>(T.data(), vt * ct);
          Tpmat.col(P) = Eigen::Map<const Eigen::VectorXd>(Tp.data(), vt * ct);
        }
        GammaW.noalias() += 2.0 * Bvc.transpose() * Tmat;
        const Eigen::MatrixXd MT = (Tmat + Tpmat) * M;
        for (Index P = 0; P < naux; ++P) {
          g(s, P).block(v0, c0, vt, ct) -=
              2.0 * Eigen::Map<const Eigen::MatrixXd>(MT.col(P).data(), vt, ct);
        }
      }
    }
    omega_d = -(M.cwiseProduct(GammaW)).sum();
    GammaW = 0.5 * (GammaW + GammaW.transpose()).eval();
    if (!tddft) {
      // screening response: dOmega = Tr(Gbar d eps), Gbar = M GammaW M
      const Eigen::MatrixXd Gbar = M * GammaW * M;
      for (std::size_t s = 0; s < 2; ++s) {
        const Spin& q = sp[s];
        const Eigen::MatrixXd GB = Bkd[s] * Gbar;
        for (Index P = 0; P < naux; ++P) {
          for (Index d = 0; d < q.nd; ++d) {
            g(s, P).block(k0, q.c0 + d, q.nk, 1) +=
                2.0 * f[s].segment(q.nk * d, q.nk)
                          .cwiseProduct(GB.col(P).segment(q.nk * d, q.nk));
          }
        }
        const Eigen::VectorXd bGb = Bkd[s].cwiseProduct(GB).rowwise().sum();
        for (Index d = 0; d < q.nd; ++d) {
          for (Index k = 0; k < q.nk; ++k) {
            const double t = fprime[s](k + q.nk * d) * bGb(k + q.nk * d);
            w[s](q.c0 + d) += t;
            w[s](k0 + k) -= t;
          }
        }
      }
    }
  } else {
    // one QP level of one spin (KS-degenerate partners share the weight)
    const std::size_t s = std::size_t(in.qp_spin);
    const Spin& q = sp[s];
    const Index level = in.qp_level;
    const Index first = (level <= q.homo) ? in.vmin : q.homo + 1;
    const Index last = (level <= q.homo) ? q.homo : in.cmax;
    std::vector<Index> partners;
    for (Index j = first; j <= last; ++j) {
      if (std::abs(q.eps(j) - q.eps(level)) < 1e-6) {
        partners.push_back(j);
      }
    }
    for (Index j : partners) {
      wA[s](j - lo) = 1.0 / double(partners.size());
      omega_qp += q.eA(j - lo) / double(partners.size());
    }
    if (partners.size() > 1) {
      XTP_LOG(Log::error, *pLog_)
          << TimeStamp() << " QP level " << level << " is one of "
          << partners.size()
          << " degenerate KS levels: density of their mean energy"
          << std::flush;
    }
  }
  // TDDFT: the xc kernel, Omega_xc = sum_st <T_s, f_st T_t> with the
  // transition densities T_s = sym(C_v^s (X+Y)_s C_c^s^T) at the
  // ground-state spin densities. Orbital part 2 <G_s, dT_s> (Qxc, added to
  // Q); through the spin densities dOmega_xc = sum_s Tr(K_s dP_s), K_s =
  // d/dt G_s at P + t T (third derivative, central differences), which
  // enters the Z-vector source like the v_xc expectation values (Kxc).
  double omega_xc = 0.0;
  std::array<Eigen::MatrixXd, 2> Qxc, Kxc;
  if (tddft && has_bse) {
    std::array<Eigen::MatrixXd, 2> T;
    for (std::size_t s = 0; s < 2; ++s) {
      const Spin& q = sp[s];
      const Eigen::MatrixXd half = q.C.middleCols(in.vmin, q.vt) *
                                   (q.X + q.Y) *
                                   q.C.middleCols(q.homo + 1, q.ct).transpose();
      T[s] = 0.5 * (half + half.transpose());
    }
    auto kernel_on_T = [&](double t) {
      const Vxc_Potential<Vxc_Grid>::FXCKernelSpin k =
          vxc.PrepareFXCSpin(sp[0].P0 + t * T[0], sp[1].P0 + t * T[1]);
      return vxc.ApplyFXCSpin(k, {T})[0];
    };
    const std::array<Eigen::MatrixXd, 2> G = kernel_on_T(0.0);
    const double h = 1e-4;
    const std::array<Eigen::MatrixXd, 2> Gp = kernel_on_T(h);
    const std::array<Eigen::MatrixXd, 2> Gm = kernel_on_T(-h);
    for (std::size_t s = 0; s < 2; ++s) {
      const Spin& q = sp[s];
      omega_xc += T[s].cwiseProduct(G[s]).sum();
      const Eigen::MatrixXd XpY = q.X + q.Y;
      const Eigen::MatrixXd CG = q.C.transpose() * G[s];
      Qxc[s] = Eigen::MatrixXd::Zero(nmo, nmo);
      Qxc[s].middleCols(in.vmin, q.vt) =
          2.0 * CG * q.C.middleCols(q.homo + 1, q.ct) * XpY.transpose();
      Qxc[s].middleCols(q.homo + 1, q.ct) =
          2.0 * CG * q.C.middleCols(in.vmin, q.vt) * XpY;
      Kxc[s] = q.C.transpose() * ((Gp[s] - Gm[s]) / (2.0 * h)) * q.C;
      Qxc[s] /= norm;
      Kxc[s] /= norm;
    }
  }
  BSEGradientResultUKS result;
  result.omega = (omega_qp + omega_x + omega_d + omega_xc) / norm;
  for (std::size_t s = 0; s < 2; ++s) {
    gmat[s] /= norm;
    w[s] /= norm;
    wA[s] /= norm;
  }

  // u_s,p: coefficients of sum_p u_p <p|v_xc^s|p> in the energy
  std::array<Eigen::VectorXd, 2> u{Eigen::VectorXd::Zero(nmo),
                                   Eigen::VectorXd::Zero(nmo)};
  std::array<Eigen::MatrixXd, 2> Vxc_mo;
  phase("BSE energy and partial derivatives");
  if (!in.qp_response) {
    // all energies are KS energies plus fixed shifts
    for (std::size_t s = 0; s < 2; ++s) {
      w[s] += wA[s];
    }
  } else {
    // ---- response of the QP corrections of both spins, plasmon-pole
    // model (Sigma_PPM_UKS with the shared PPM of the spin-summed
    // screening). As in bsegradient.cc, per spin s:
    //   E_sp = eps_sp + (1 - a_x) Sigma^s_x,p - v^s_xc,pp + Sigma^s_c,p(E_sp)
    //   Sigma^s_c,p(w) = sum_i a_i sum_n (Bt^{s,i}_pn)^2 h(w - R_sn +- Om_i)
    // with Bt^s = B^s Phi, one set (Phi, lambda, Om, a) from
    // eps(0) = 1 + sum_s sum_kd f b b^T and eps(i nu) with the per-spin
    // 2 Delta / (Delta^2 + nu^2). The adjoint couples the spins only through
    // the screening (evGW: the RPA energies of both spins).
    const Index q0 = in.qpmin - lo;
    const Index nq = in.qpmax - in.qpmin + 1;
    const Index r0 = k0;
    const Index nr = in.rpamax - in.rpamin + 1;
    const Index qr = in.qpmin - in.rpamin;  // QP level p is RPA level qr + p
    const double nu2 = in.ppm_imag * in.ppm_imag;
    const double seta2 = in.sigma_eta * in.sigma_eta;
    const double ax = ScaHFX_;

    {
      const Vxc_Potential<Vxc_Grid>::SpinResult vr =
          vxc.IntegrateVXCSpin(sp[0].P0, sp[1].P0);
      Vxc_mo[0] = sp[0].C.transpose() * vr.vxc_alpha * sp[0].C;
      Vxc_mo[1] = sp[1].C.transpose() * vr.vxc_beta * sp[1].C;
    }
    std::array<Eigen::VectorXd, 2> epole, s_n;
    for (std::size_t s = 0; s < 2; ++s) {
      epole[s] = sp[s].eP.segment(r0, nr);
      s_n[s] = -Eigen::VectorXd::Ones(nr);
      s_n[s].head(sp[s].nk).setOnes();
    }
    auto gatherB = [&](std::size_t s, Index p) {
      Eigen::MatrixXd Bp(nr, naux);
      for (Index n = 0; n < nr; ++n) {
        Bp.row(n) = Bmat[s].row((q0 + p) + nw * (r0 + n));
      }
      return Bp;
    };
    using SpinVec = std::array<Eigen::VectorXd, 2>;
    using ReversePass = std::function<SpinVec(const SpinVec&, bool)>;
    // the adjoint and the bookkeeping of the energy weights, the same for
    // both self-energy models: dsigma = Sigma_c'(E), reverse(v, accumulate)
    // the reverse pass of sum_sp v_sp sigma_sp at fixed omega (d/dR per
    // spin; with accumulate also d/dB, d/deps and v_xc), poles the part of
    // d sigma_sp/dR through the pole energies of G (preconditioner)
    auto finish = [&](const ReversePass& reverse, const SpinVec& dsigma,
                      const std::array<Eigen::MatrixXd, 2>& poles) {
      // weights of dOmega: wE on the QP energies, wR on the RPA energies
      // (screening of the BSE; BSE levels outside the QP window use R)
      SpinVec wR, wE;
      for (std::size_t s = 0; s < 2; ++s) {
        wR[s] = w[s].segment(r0, nr);
        w[s].setZero();
        wE[s] = wA[s].segment(q0, nq);
        for (Index j = 0; j < nw; ++j) {
          if (j >= q0 && j < q0 + nq) {
            continue;
          }
          if (j < r0 || j >= r0 + nr) {
            if (wA[s](j) != 0.0) {
              throw std::runtime_error(
                  "BSEExcitationRelaxedDensityUKS: BSE level outside the RPA "
                  "window");
            }
            continue;
          }
          wR[s](j - r0) += wA[s](j);
        }
      }

      if (!in.qp_selfconsistent) {
        // G0W0: R = eps + fixed shifts, v_sp = Z_sp wE_sp
        SpinVec v;
        for (std::size_t s = 0; s < 2; ++s) {
          v[s] = wE[s].cwiseQuotient((1.0 - dsigma[s].array()).matrix());
        }
        const SpinVec rho = reverse(v, true);
        for (std::size_t s = 0; s < 2; ++s) {
          w[s].segment(r0, nr) += wR[s] + rho[s];
        }
      } else {
        // evGW: RPA energies of spin s from its corrections c_s = E_s - eps_s
        // (OutOfWindowShift per spin, as RPA_UKS::ShiftUncorrectedEnergies)
        OutOfWindowShift shift;
        shift.mode = OutOfWindowShift::Parse(in.out_of_window_shift);
        shift.fit_fraction = in.out_of_window_fit_fraction;
        auto rpa_energies_eps = [&](std::size_t s, const Eigen::VectorXd& c,
                                    const Eigen::VectorXd& e) {
          Eigen::VectorXd R = e.segment(in.rpamin, nr);
          R.segment(qr, nq) += c;
          shift.Apply(R, e, in.rpamin, in.rpamax, sp[s].homo, in.qpmin,
                      in.qpmax);
          return R;
        };
        std::array<Eigen::MatrixXd, 2> Js;  // dR_s/dc_s
        for (std::size_t s = 0; s < 2; ++s) {
          const Eigen::VectorXd& e = sp[s].eps;
          const Eigen::VectorXd c_ref =
              in.qp_energies[s] - e.segment(in.qpmin, nq);
          const Eigen::VectorXd R_ref = rpa_energies_eps(s, c_ref, e);
          result.rpa_rebuild_error =
              std::max(result.rpa_rebuild_error,
                       (R_ref - in.energies_rpa[s]).cwiseAbs().maxCoeff());
          Js[s] = Eigen::MatrixXd::Zero(nr, nq);
          const double dc = 1e-7;
          for (Index q = 0; q < nq; ++q) {
            Eigen::VectorXd cp = c_ref;
            cp(q) += dc;
            Eigen::VectorXd cm = c_ref;
            cm(q) -= dc;
            Js[s].col(q) =
                (rpa_energies_eps(s, cp, e) - rpa_energies_eps(s, cm, e)) /
                (2.0 * dc);
          }
          Js[s].middleRows(qr, nq).setZero();  // inside the window R = E
        }
        // stacked [alpha; beta] adjoint, as in bsegradient.cc
        Eigen::VectorXd Wbar(2 * nq);
        Eigen::VectorXd diag1(2 * nq);
        Eigen::MatrixXd Mpre = Eigen::MatrixXd::Zero(2 * nq, 2 * nq);
        for (std::size_t s = 0; s < 2; ++s) {
          Wbar.segment(Index(s) * nq, nq) =
              wE[s] + wR[s].segment(qr, nq) + Js[s].transpose() * wR[s];
          diag1.segment(Index(s) * nq, nq) = (1.0 - dsigma[s].array()).matrix();
          Mpre.block(Index(s) * nq, Index(s) * nq, nq, nq) =
              -poles[s].middleRows(qr, nq) - Js[s].transpose() * poles[s];
        }
        Mpre.diagonal() += diag1;
        auto split = [&](const Eigen::VectorXd& x) {
          return SpinVec{x.head(nq), x.tail(nq)};
        };
        auto apply = [&](const Eigen::VectorXd& vin) {
          const SpinVec rho = reverse(split(vin), false);
          Eigen::VectorXd out = vin.cwiseProduct(diag1);
          for (std::size_t s = 0; s < 2; ++s) {
            out.segment(Index(s) * nq, nq) -=
                rho[s].segment(qr, nq) + Js[s].transpose() * rho[s];
          }
          return out;
        };
        const Eigen::PartialPivLU<Eigen::MatrixXd> luM(Mpre);
        const Index n2 = 2 * nq;
        const double bnorm = Wbar.norm();
        const double tol = 1e-11 * std::max(1.0, bnorm);
        Eigen::VectorXd v = Eigen::VectorXd::Zero(n2);
        Index iterations = 0;
        bool converged = (bnorm == 0.0);
        if (!converged) {
          const Index max_krylov = std::min<Index>(n2, 60);
          Eigen::MatrixXd Vk(n2, max_krylov + 1);
          Eigen::MatrixXd Hk =
              Eigen::MatrixXd::Zero(max_krylov + 1, max_krylov);
          Vk.col(0) = Wbar / bnorm;
          for (Index j = 0; j < max_krylov; ++j) {
            Eigen::VectorXd z = apply(luM.solve(Vk.col(j)));
            for (Index pass = 0; pass < 2; ++pass) {
              for (Index i = 0; i <= j; ++i) {
                const double hij = Vk.col(i).dot(z);
                Hk(i, j) += hij;
                z -= hij * Vk.col(i);
              }
            }
            Hk(j + 1, j) = z.norm();
            iterations = j + 1;
            Eigen::VectorXd rhs = Eigen::VectorXd::Zero(j + 2);
            rhs(0) = bnorm;
            const Eigen::MatrixXd Hj = Hk.topLeftCorner(j + 2, j + 1);
            const Eigen::VectorXd y = Hj.colPivHouseholderQr().solve(rhs);
            const double res = (rhs - Hj * y).norm();
            if (res < tol || Hk(j + 1, j) < 1e-14 * bnorm) {
              v = luM.solve(Vk.leftCols(j + 1) * y);
              converged = true;
              break;
            }
            Vk.col(j + 1) = z / Hk(j + 1, j);
          }
        }
        if (converged &&
            (apply(v) - Wbar).norm() > 1e-8 * std::max(1.0, bnorm)) {
          converged = false;
        }
        if (converged) {
          XTP_LOG(Log::error, *pLog_)
              << TimeStamp() << " UKS evGW adjoint: GMRES converged in "
              << iterations << " iterations" << std::flush;
        } else {
          XTP_LOG(Log::error, *pLog_)
              << TimeStamp() << " UKS evGW adjoint: GMRES did not converge in "
              << iterations << " iterations, building the matrix" << std::flush;
          Eigen::MatrixXd A(n2, n2);
          for (Index q = 0; q < n2; ++q) {
            Eigen::VectorXd e = Eigen::VectorXd::Zero(n2);
            e(q) = 1.0;
            A.col(q) = apply(e);
          }
          const Eigen::PartialPivLU<Eigen::MatrixXd> lu(A);
          v = lu.solve(Wbar);
          if ((A * v - Wbar).cwiseAbs().maxCoeff() >
              1e-8 * std::max(1.0, Wbar.cwiseAbs().maxCoeff())) {
            throw std::runtime_error(
                "BSEExcitationRelaxedDensityUKS: the evGW adjoint equation is "
                "singular");
          }
        }
        const SpinVec rho = reverse(split(v), true);
        // explicit eps dependence of the out-of-window R at fixed E
        for (std::size_t s = 0; s < 2; ++s) {
          Eigen::VectorXd wRo = wR[s] + rho[s];
          wRo.segment(qr, nq).setZero();
          Eigen::MatrixXd K = Eigen::MatrixXd::Zero(nr, nr);
          const double de = 1e-7;
          for (Index k = 0; k < nr; ++k) {
            Eigen::VectorXd ep = sp[s].eps;
            ep(in.rpamin + k) += de;
            Eigen::VectorXd em = sp[s].eps;
            em(in.rpamin + k) -= de;
            const Eigen::VectorXd cp =
                in.qp_energies[s] - ep.segment(in.qpmin, nq);
            const Eigen::VectorXd cm =
                in.qp_energies[s] - em.segment(in.qpmin, nq);
            K.col(k) =
                (rpa_energies_eps(s, cp, ep) - rpa_energies_eps(s, cm, em)) /
                (2.0 * de);
          }
          w[s].segment(r0, nr) += K.transpose() * wRo;
        }
      }
    };
    if (in.sigma_integrator == "ppm") {
      const SymmetricEigenSystem es0 = SymmetricEigen(epsilon);
      const Eigen::MatrixXd& Phi = es0.vectors;
      const Eigen::VectorXd& lam = es0.values;
      std::array<Eigen::VectorXd, 2> fi, fiprime;
      Eigen::MatrixXd epsi = Eigen::MatrixXd::Identity(naux, naux);
      for (std::size_t s = 0; s < 2; ++s) {
        const Spin& q = sp[s];
        fi[s].resize(q.nk * q.nd);
        fiprime[s].resize(q.nk * q.nd);
        for (Index d = 0; d < q.nd; ++d) {
          for (Index k = 0; k < q.nk; ++k) {
            const double Delta = q.eP(q.c0 + d) - q.eP(k0 + k);
            const double den = Delta * Delta + nu2;
            fi[s](k + q.nk * d) = 2.0 * Delta / den;
            fiprime[s](k + q.nk * d) =
                2.0 * (nu2 - Delta * Delta) / (den * den);
          }
        }
        epsi.noalias() += Bkd[s].transpose() * fi[s].asDiagonal() * Bkd[s];
      }
      const Eigen::MatrixXd EiPhi = InverseSPD(epsi) * Phi;
      Eigen::VectorXd wppm = Eigen::VectorXd::Zero(naux);
      Eigen::VectorXd Om = Eigen::VectorXd::Zero(naux);
      Eigen::VectorXd a = Eigen::VectorXd::Zero(naux);
      Eigen::VectorXd nom = Eigen::VectorXd::Zero(naux);
      Eigen::VectorXd sgn = Eigen::VectorXd::Ones(naux);
      for (Index i = 0; i < naux; ++i) {
        const double wi = 1.0 - 1.0 / lam(i);
        if (wi < 1e-5) {
          continue;  // mode dropped, as in PPM_construct_parameters
        }
        wppm(i) = wi;
        nom(i) = Phi.col(i).dot(EiPhi.col(i)) - 1.0;
        const double frac = -nom(i) / (nom(i) + wi) * nu2;
        sgn(i) = (frac < 0.0) ? -1.0 : 1.0;
        Om(i) = std::sqrt(std::abs(frac));
        a(i) = 0.5 * wi * Om(i);
      }

      auto poleFactors = [&](std::size_t s, Index p, Eigen::ArrayXXd& H,
                             Eigen::ArrayXXd& Hp) {
        const double omega_p = in.qp_energies[s](p);
        H.resize(nr, naux);
        Hp.resize(nr, naux);
        for (Index i = 0; i < naux; ++i) {
          for (Index n = 0; n < nr; ++n) {
            const double t = omega_p - epole[s](n) + s_n[s](n) * Om(i);
            const double den = t * t + seta2;
            H(n, i) = t / den;
            Hp(n, i) = (seta2 - t * t) / (den * den);
          }
        }
      };
      std::array<std::vector<Eigen::MatrixXd>, 2> Bts;
      std::array<Eigen::VectorXd, 2> dsigma;
      std::array<Eigen::MatrixXd, 2> poles;
      for (std::size_t s = 0; s < 2; ++s) {
        Bts[s].resize(std::size_t(nq));
        dsigma[s].resize(nq);
        poles[s].resize(nr, nq);
        for (Index p = 0; p < nq; ++p) {
          const Index pabs = in.qpmin + p;
          const Eigen::MatrixXd Bp = gatherB(s, p);
          Bts[s][std::size_t(p)] = Bp * Phi;
          Eigen::ArrayXXd H, Hp;
          poleFactors(s, p, H, Hp);
          const Eigen::ArrayXXd aBt2 =
              Bts[s][std::size_t(p)].array().square().rowwise() *
              a.transpose().array();
          const double sigma_c = (aBt2 * H).sum();
          dsigma[s](p) = (aBt2 * Hp).sum();
          poles[s].col(p) = -(aBt2 * Hp).rowwise().sum().matrix();
          const double sigma_x =
              -(1.0 - ax) * Bp.topRows(sp[s].nk).squaredNorm();
          const double e_rebuilt =
              sp[s].eps(pabs) + sigma_x - Vxc_mo[s](pabs, pabs) + sigma_c;
          result.qp_rebuild_error =
              std::max(result.qp_rebuild_error,
                       std::abs(e_rebuilt - in.qp_energies[s](p)));
        }
      }

      // reverse pass of sum_sp v_sp sigma_sp(omega_sp; R) at fixed omega:
      // returns d/dR per spin (RPA window); with accumulate also adds the
      // derivatives with respect to B (g), eps_sp and v_xc (u)
      auto reverse = [&](const SpinVec& vq, bool accumulate) {
        SpinVec rho{Eigen::VectorXd::Zero(nr), Eigen::VectorXd::Zero(nr)};
        Eigen::VectorXd gOm = Eigen::VectorXd::Zero(naux);
        Eigen::VectorXd gw = Eigen::VectorXd::Zero(naux);
        Eigen::MatrixXd GPhi = Eigen::MatrixXd::Zero(naux, naux);
        for (std::size_t s = 0; s < 2; ++s) {
          const Index nk_s = sp[s].nk;
          for (Index p = 0; p < nq; ++p) {
            const double v = vq[s](p);
            if (v == 0.0) {
              continue;
            }
            const Eigen::MatrixXd Bp = gatherB(s, p);
            const Eigen::MatrixXd& Bt = Bts[s][std::size_t(p)];
            Eigen::ArrayXXd H, Hp;
            poleFactors(s, p, H, Hp);
            const Eigen::ArrayXXd Bt2 = Bt.array().square();
            const Eigen::ArrayXXd BtH = Bt.array() * H;
            const Eigen::MatrixXd GBt =
                (2.0 * v) * (BtH.rowwise() * a.transpose().array()).matrix();
            if (accumulate) {
              w[s](q0 + p) += v;        // eps_p
              u[s](in.qpmin + p) -= v;  // -v_xc
              const Eigen::MatrixXd gBp = GBt * Phi.transpose();
              for (Index n = 0; n < nr; ++n) {
                for (Index P = 0; P < naux; ++P) {
                  double gpn = gBp(n, P);
                  if (n < nk_s) {  // Sigma_x: -(1 - a_x) sum_{i occ} (B_pi)^2
                    gpn += -2.0 * (1.0 - ax) * v * Bp(n, P);
                  }
                  g(s, P)(q0 + p, r0 + n) += gpn;
                }
              }
            }
            GPhi.noalias() += Bp.transpose() * GBt;
            rho[s] += v * poles[s].col(p);
            for (Index i = 0; i < naux; ++i) {
              if (wppm(i) == 0.0) {
                continue;
              }
              double sH = 0.0;
              double sHp = 0.0;
              for (Index n = 0; n < nr; ++n) {
                sH += Bt2(n, i) * H(n, i);
                sHp += Bt2(n, i) * s_n[s](n) * Hp(n, i);
              }
              gOm(i) += v * (0.5 * wppm(i) * sH + a(i) * sHp);
              gw(i) += v * 0.5 * Om(i) * sH;
            }
          }
        }
        // PPM parameters -> eps(0), eps(i nu)
        Eigen::VectorXd gy = Eigen::VectorXd::Zero(naux);
        Eigen::VectorXd glam = Eigen::VectorXd::Zero(naux);
        for (Index i = 0; i < naux; ++i) {
          if (wppm(i) == 0.0) {
            continue;
          }
          const double d2 = (nom(i) + wppm(i)) * (nom(i) + wppm(i));
          const double dOm_dfrac = sgn(i) / (2.0 * Om(i));
          gy(i) = gOm(i) * dOm_dfrac * (-nu2 * wppm(i) / d2);
          const double gwi = gw(i) + gOm(i) * dOm_dfrac * (nu2 * nom(i) / d2);
          glam(i) = gwi / (lam(i) * lam(i));
          GPhi.col(i) += 2.0 * gy(i) * EiPhi.col(i);
        }
        const Eigen::MatrixXd Gepsi =
            -(EiPhi * gy.asDiagonal() * EiPhi.transpose());
        Eigen::MatrixXd Mx = Phi.transpose() * GPhi;
        for (Index j = 0; j < naux; ++j) {
          for (Index i = 0; i < naux; ++i) {
            if (i == j) {
              Mx(i, i) = glam(i);
              continue;
            }
            const double dl = lam(j) - lam(i);
            Mx(i, j) = (std::abs(dl) > 1e-12) ? Mx(i, j) / dl : 0.0;
          }
        }
        Eigen::MatrixXd Geps0 = Phi * Mx * Phi.transpose();
        Geps0 = (0.5 * (Geps0 + Geps0.transpose())).eval();
        // eps = 1 + sum_s sum_kd f_s(Delta_kd) b b^T at both frequencies
        for (std::size_t s = 0; s < 2; ++s) {
          const Spin& q = sp[s];
          const Eigen::MatrixXd GB0 = Bkd[s] * Geps0;
          const Eigen::MatrixXd GBi = Bkd[s] * Gepsi;
          if (accumulate) {
            for (Index P = 0; P < naux; ++P) {
              for (Index d = 0; d < q.nd; ++d) {
                g(s, P).block(k0, q.c0 + d, q.nk, 1) +=
                    2.0 *
                    (f[s].segment(q.nk * d, q.nk)
                         .cwiseProduct(GB0.col(P).segment(q.nk * d, q.nk)) +
                     fi[s]
                         .segment(q.nk * d, q.nk)
                         .cwiseProduct(GBi.col(P).segment(q.nk * d, q.nk)));
              }
            }
          }
          const Eigen::VectorXd bGb0 = Bkd[s].cwiseProduct(GB0).rowwise().sum();
          const Eigen::VectorXd bGbi = Bkd[s].cwiseProduct(GBi).rowwise().sum();
          for (Index d = 0; d < q.nd; ++d) {
            for (Index k = 0; k < q.nk; ++k) {
              const Index kd = k + q.nk * d;
              const double t =
                  fprime[s](kd) * bGb0(kd) + fiprime[s](kd) * bGbi(kd);
              rho[s](q.nk + d) += t;
              rho[s](k) -= t;
            }
          }
        }
        return rho;
      };

      finish(reverse, dsigma, poles);
    } else {
      // exact Sigma_c of Sigma_Exact_UKS: the RPA pair problem over the
      // stacked alpha and beta transitions (k, d) of the RPA window,
      //   C = D^1/2 (D + 2 b b^T) D^1/2 = F diag(Omega^2) F^T
      // (RPA_UKS: A + B = D + 2 b b^T across all spin blocks), and per spin
      //   Sigma^s_c,p(w) = sum_n k_n^T phi_n(C) k_n,
      //   k_n = (B^s_pn . b_kd) D_kd^1/2, phi_n(l) = l^-1/2 h(w - e_sn +-
      //   l^1/2)
      // (one spin: factor 1; the closed-shell code has 2 and 4 b b^T),
      // differentiated in the eigenbasis of C as in bsegradient.cc.
      std::array<Index, 2> soff{0, sp[0].nk * sp[0].nd};
      const Index S = soff[1] + sp[1].nk * sp[1].nd;
      Eigen::VectorXd Delta(S);
      Eigen::MatrixXd Ball(S, naux);
      for (std::size_t s = 0; s < 2; ++s) {
        const Spin& q = sp[s];
        for (Index d = 0; d < q.nd; ++d) {
          for (Index k = 0; k < q.nk; ++k) {
            Delta(soff[s] + k + q.nk * d) = q.eP(q.c0 + d) - q.eP(k0 + k);
          }
        }
        Ball.middleRows(soff[s], q.nk * q.nd) = Bkd[s];
      }
      const Eigen::VectorXd sD = Delta.cwiseSqrt();
      Eigen::MatrixXd Cm = 2.0 * Ball * Ball.transpose();
      Cm.diagonal() += Delta;
      Cm = (sD.asDiagonal() * Cm * sD.asDiagonal()).eval();
      const SymmetricEigenSystem esC = SymmetricEigen(Cm);
      const Eigen::MatrixXd& F = esC.vectors;
      const Eigen::VectorXd& lamC = esC.values;
      if (lamC.minCoeff() <= 0.0) {
        throw std::runtime_error(
            "BSEExcitationRelaxedDensityUKS: non-positive RPA eigenvalue");
      }
      const Eigen::ArrayXd OmC = lamC.array().sqrt();
      Eigen::MatrixXd invdl(S, S);
      std::vector<std::pair<Index, Index>> degenerate;
      for (Index t = 0; t < S; ++t) {
        for (Index s2 = 0; s2 < S; ++s2) {
          const double dl = lamC(s2) - lamC(t);
          if (s2 != t && std::abs(dl) > 1e-10 * std::max(1.0, lamC(s2))) {
            invdl(s2, t) = 1.0 / dl;
          } else {
            invdl(s2, t) = 0.0;
            if (s2 != t) {
              degenerate.emplace_back(s2, t);
            }
          }
        }
      }
      struct PoleTerms {
        Eigen::ArrayXXd phi, dphi, hp;
      };
      auto poleTerms = [&](std::size_t s, Index p) {
        const double omega_p = in.qp_energies[s](p);
        PoleTerms pt;
        pt.phi.resize(nr, S);
        pt.dphi.resize(nr, S);
        pt.hp.resize(nr, S);
        for (Index s2 = 0; s2 < S; ++s2) {
          const double om = OmC(s2);
          for (Index n = 0; n < nr; ++n) {
            const double t = omega_p - epole[s](n) + s_n[s](n) * om;
            const double den = t * t + seta2;
            const double h = t / den;
            const double hp = (seta2 - t * t) / (den * den);
            pt.phi(n, s2) = h / om;
            pt.hp(n, s2) = hp / om;
            pt.dphi(n, s2) =
                -h / (2.0 * om * om * om) + s_n[s](n) * hp / (2.0 * om * om);
          }
        }
        return pt;
      };
      std::array<std::vector<Eigen::MatrixXd>, 2> Aps;
      SpinVec dsigma;
      std::array<Eigen::MatrixXd, 2> poles;
      for (std::size_t s = 0; s < 2; ++s) {
        Aps[s].resize(std::size_t(nq));
        dsigma[s].resize(nq);
        poles[s].resize(nr, nq);
        for (Index p = 0; p < nq; ++p) {
          const Index pabs = in.qpmin + p;
          const Eigen::MatrixXd Bp = gatherB(s, p);
          Aps[s][std::size_t(p)] =
              ((Bp * Ball.transpose()) * sD.asDiagonal()) * F;
          const PoleTerms pt = poleTerms(s, p);
          const Eigen::ArrayXXd A2 = Aps[s][std::size_t(p)].array().square();
          const double sigma_c = (A2 * pt.phi).sum();
          dsigma[s](p) = (A2 * pt.hp).sum();
          poles[s].col(p) = -(A2 * pt.hp).rowwise().sum().matrix();
          const double sigma_x =
              -(1.0 - ax) * Bp.topRows(sp[s].nk).squaredNorm();
          const double e_rebuilt =
              sp[s].eps(pabs) + sigma_x - Vxc_mo[s](pabs, pabs) + sigma_c;
          result.qp_rebuild_error =
              std::max(result.qp_rebuild_error,
                       std::abs(e_rebuilt - in.qp_energies[s](p)));
        }
      }
      auto reverse = [&](const SpinVec& vq, bool accumulate) {
        SpinVec rho{Eigen::VectorXd::Zero(nr), Eigen::VectorXd::Zero(nr)};
        Eigen::MatrixXd Gt = Eigen::MatrixXd::Zero(S, S);
        Eigen::MatrixXd gB = Eigen::MatrixXd::Zero(S, naux);
        Eigen::VectorXd gDelta = Eigen::VectorXd::Zero(S);
        for (std::size_t s = 0; s < 2; ++s) {
          const Index nk_s = sp[s].nk;
          for (Index p = 0; p < nq; ++p) {
            const double v = vq[s](p);
            if (v == 0.0) {
              continue;
            }
            const Eigen::MatrixXd Bp = gatherB(s, p);
            const Eigen::MatrixXd Kraw = Bp * Ball.transpose();
            const Eigen::MatrixXd& A = Aps[s][std::size_t(p)];
            const PoleTerms pt = poleTerms(s, p);
            const Eigen::ArrayXXd A2 = A.array().square();
            const Eigen::MatrixXd Aphi = (A.array() * pt.phi).matrix();
            Gt.noalias() += v * ((Aphi.transpose() * A - A.transpose() * Aphi)
                                     .cwiseProduct(invdl));
            Gt.diagonal() += v * (A2 * pt.dphi).colwise().sum().matrix();
            for (const auto& st : degenerate) {
              Gt(st.first, st.second) +=
                  v * (A.col(st.first).array() * A.col(st.second).array() *
                       pt.dphi.col(st.first))
                          .sum();
            }
            rho[s] += v * poles[s].col(p);
            const Eigen::MatrixXd gK =
                ((2.0 * v) * (A.array() * pt.phi)).matrix() * F.transpose();
            gDelta += (gK.array() * Kraw.array())
                          .colwise()
                          .sum()
                          .matrix()
                          .transpose()
                          .cwiseQuotient(2.0 * sD);
            const Eigen::MatrixXd gKraw = gK * sD.asDiagonal();
            gB.noalias() += gKraw.transpose() * Bp;
            if (accumulate) {
              w[s](q0 + p) += v;
              u[s](in.qpmin + p) -= v;
              const Eigen::MatrixXd gBp = gKraw * Ball;
              for (Index n = 0; n < nr; ++n) {
                for (Index P = 0; P < naux; ++P) {
                  double gpn = gBp(n, P);
                  if (n < nk_s) {  // Sigma_x
                    gpn += -2.0 * (1.0 - ax) * v * Bp(n, P);
                  }
                  g(s, P)(q0 + p, r0 + n) += gpn;
                }
              }
            }
          }
        }
        Eigen::MatrixXd GC = F * Gt * F.transpose();
        GC = (0.5 * (GC + GC.transpose())).eval();
        gDelta += (GC.cwiseProduct(Cm)).rowwise().sum().cwiseQuotient(Delta) +
                  GC.diagonal().cwiseProduct(Delta);
        gB.noalias() += 4.0 * (sD.asDiagonal() * GC * sD.asDiagonal()) * Ball;
        for (std::size_t s = 0; s < 2; ++s) {
          const Spin& q = sp[s];
          if (accumulate) {
            for (Index P = 0; P < naux; ++P) {
              for (Index d = 0; d < q.nd; ++d) {
                g(s, P).block(k0, q.c0 + d, q.nk, 1) +=
                    gB.col(P).segment(soff[s] + q.nk * d, q.nk);
              }
            }
          }
          for (Index d = 0; d < q.nd; ++d) {
            for (Index k = 0; k < q.nk; ++k) {
              const double t = gDelta(soff[s] + k + q.nk * d);
              rho[s](q.nk + d) += t;
              rho[s](k) -= t;
            }
          }
        }
        return rho;
      };
      finish(reverse, dsigma, poles);
    }
  }
  phase("QP-correction response");
  // ---- explicit derivative of the integrals B^s = (R|pq) L: metric term
  // (needs g and B), then the three-center term with gL
  Eigen::MatrixXd grad;
  if (!in.density_only) {
    Eigen::MatrixXd G = Eigen::MatrixXd::Zero(naux, naux);
    for (std::size_t s = 0; s < 2; ++s) {
      G.noalias() += gmat[s].transpose() * Bmat[s];
    }
    G = (0.5 * (G + G.transpose())).eval();
    grad = -0.5 * ContractCoulombMetricDerivatives(auxbasis_, Lmet * G * Lmet);
  }
  for (std::size_t s = 0; s < 2; ++s) {
    Bmat[s].resize(0, 0);
    gmat[s] = (gmat[s] * Lmet).eval();  // column R: sum_P L_RP g^P
  }
  if (!in.density_only) {
    grad += ContractThreeCenterDerivatives(
        auxbasis_, dftbasis_, [&](Index R, Eigen::MatrixXd& Gamma) {
          Gamma = Eigen::MatrixXd::Zero(sp[0].C.rows(), sp[0].C.rows());
          for (std::size_t s = 0; s < 2; ++s) {
            Gamma.noalias() += sp[s].Cw * (Eigen::Map<const Eigen::MatrixXd>(
                                               gmat[s].col(R).data(), nw, nw) *
                                           sp[s].Cw.transpose());
          }
        });
  }

  phase("integral derivatives of B");
  // ---- orbital part Q_s (all MOs r, window p)
  std::array<Eigen::MatrixXd, 2> Q{Eigen::MatrixXd::Zero(nmo, nmo),
                                   Eigen::MatrixXd::Zero(nmo, nmo)};
  {
    std::array<Eigen::MatrixXd, 2> Qw{Eigen::MatrixXd::Zero(nmo, nw),
                                      Eigen::MatrixXd::Zero(nmo, nw)};
    ForEachThreeCenterIntegral(
        auxbasis_, dftbasis_, [&](Index R, const Eigen::MatrixXd& I) {
          for (std::size_t s = 0; s < 2; ++s) {
            const Eigen::Map<const Eigen::MatrixXd> gLR(gmat[s].col(R).data(),
                                                        nw, nw);
            const Eigen::MatrixXd sLR = gLR + gLR.transpose();
            const Eigen::MatrixXd t =
                sp[s].C.transpose() * (I * (sp[s].Cw * sLR));
#pragma omp critical(bsegradient_uks_Q)
            {
              Qw[s] += t;
            }
          }
        });
    for (std::size_t s = 0; s < 2; ++s) {
      Q[s].middleCols(lo, nw) = Qw[s];
      gmat[s].resize(0, 0);
      if (Qxc[s].size() > 0) {
        Q[s] += Qxc[s];  // TDDFT: orbital part of the xc-kernel term
      }
    }
  }
  // XC kernel at the ground-state spin densities, for all Fock responses
  // below (Z-vector iterations, Gu, G[P])
  const Vxc_Potential<Vxc_Grid>::FXCKernelSpin fxc_kernel =
      vxc.PrepareFXCSpin(sp[0].P0, sp[1].P0);
  // v_xc expectation values (QP response): orbital part 2 u_p Vxc_rp, and
  // the XC-kernel response Gu_t = sum_s f_xc^{ts} U_s, U_s = C diag(u) C^T
  const bool has_u =
      u[0].cwiseAbs().maxCoeff() > 0.0 || u[1].cwiseAbs().maxCoeff() > 0.0;
  std::array<Eigen::MatrixXd, 2> Gu;
  if (has_u) {
    std::array<Eigen::MatrixXd, 2> Uao;
    for (std::size_t s = 0; s < 2; ++s) {
      Q[s] += 2.0 * Vxc_mo[s] * u[s].asDiagonal();
      Uao[s] = sp[s].C * u[s].asDiagonal() * sp[s].C.transpose();
    }
    const std::vector<std::array<Eigen::MatrixXd, 2>> G =
        vxc.ApplyFXCSpin(fxc_kernel, {Uao});
    for (std::size_t s = 0; s < 2; ++s) {
      Gu[s] = sp[s].C.transpose() * G[0][s] * sp[s].C;
    }
  }

  phase("orbital part Q, v_xc terms");
  // ---- same-space blocks and diagonal: D_s
  const double kDegenerate = 1e-8;
  // and the energy-weighted density W_s (overlap derivative, -Tr(W S^R)):
  // same-space and diagonal blocks as in bsegradient.cc
  std::array<Eigen::MatrixXd, 2> Dmo, Wmo;
  for (std::size_t s = 0; s < 2; ++s) {
    const Spin& q = sp[s];
    Eigen::VectorXd wfull = Eigen::VectorXd::Zero(nmo);
    wfull.segment(lo, nw) = w[s];
    Dmo[s] = Eigen::MatrixXd::Zero(nmo, nmo);
    Wmo[s] = Eigen::MatrixXd::Zero(nmo, nmo);
    auto same_space = [&](Index first, Index n) {
      for (Index r = first; r < first + n; ++r) {
        for (Index p = first; p < first + n; ++p) {
          if (r == p) {
            Dmo[s](p, p) = wfull(p);
            Wmo[s](p, p) = 0.5 * Q[s](p, p) + wfull(p) * q.eps(p);
            continue;
          }
          const double de = q.eps(p) - q.eps(r);
          if (std::abs(de) < kDegenerate) {
            Wmo[s](r, p) = 0.25 * (Q[s](r, p) + Q[s](p, r));
            continue;
          }
          Dmo[s](r, p) = (Q[s](r, p) - Q[s](p, r)) / (2.0 * de);
          Wmo[s](r, p) =
              (Q[s](r, p) * q.eps(p) - Q[s](p, r) * q.eps(r)) / (2.0 * de);
        }
      }
    };
    same_space(0, nocc[s]);
    same_space(nocc[s], nmo - nocc[s]);
  }

  // UKS Fock response G_s[d] (MO in, MO out) to symmetric MO spin densities
  auto fock_response = [&](const std::array<Eigen::MatrixXd, 2>& d) {
    std::array<Eigen::MatrixXd, 2> dao;
    for (std::size_t s = 0; s < 2; ++s) {
      dao[s] = sp[s].C * d[s] * sp[s].C.transpose();
    }
    std::vector<std::array<Eigen::MatrixXd, 2>> G =
        vxc.ApplyFXCSpin(fxc_kernel, {dao});
    const Eigen::MatrixXd J = ERIs_.CalculateERIs_3c(dao[0] + dao[1]);
    std::array<Eigen::MatrixXd, 2> out;
    for (std::size_t s = 0; s < 2; ++s) {
      Eigen::MatrixXd Gs = G[0][s] + J;
      if (ScaHFX_ > 0) {
        Gs += ScaHFX_ * ERIs_.CalculateEXX_3c(Eigen::MatrixXd(0, 0), dao[s]);
      }
      out[s] = sp[s].C.transpose() * Gs * sp[s].C;
    }
    return out;
  };

  // ---- Z-vector: (Delta eps + G o d) Z = L, preconditioned CG over both
  // spins (vo blocks, nvirt_s x nocc_s)
  std::array<Eigen::MatrixXd, 2> Lvo, Z, Dinv;
  {
    const std::array<Eigen::MatrixXd, 2> GD = fock_response(Dmo);
    for (std::size_t s = 0; s < 2; ++s) {
      const Index no = nocc[s], nv = nmo - nocc[s];
      Lvo[s] = Q[s].block(no, 0, nv, no) -
               Q[s].block(0, no, no, nv).transpose() +
               2.0 * GD[s].block(no, 0, nv, no);
      if (has_u) {
        Lvo[s] += 2.0 * Gu[s].block(no, 0, nv, no);
      }
      if (Kxc[s].size() > 0) {
        // TDDFT: the kernel's dependence on the spin density
        Lvo[s] += 2.0 * Kxc[s].block(no, 0, nv, no);
      }
      Dinv[s].resize(nv, no);
      for (Index a = 0; a < nv; ++a) {
        for (Index i = 0; i < no; ++i) {
          Dinv[s](a, i) = 1.0 / (sp[s].eps(no + a) - sp[s].eps(i));
        }
      }
    }
  }
  auto apply = [&](const std::array<Eigen::MatrixXd, 2>& v) {
    std::array<Eigen::MatrixXd, 2> d;
    for (std::size_t s = 0; s < 2; ++s) {
      const Index no = nocc[s], nv = nmo - nocc[s];
      d[s] = Eigen::MatrixXd::Zero(nmo, nmo);
      d[s].block(no, 0, nv, no) = v[s];
      d[s].block(0, no, no, nv) = v[s].transpose();
    }
    const std::array<Eigen::MatrixXd, 2> G = fock_response(d);
    std::array<Eigen::MatrixXd, 2> out;
    for (std::size_t s = 0; s < 2; ++s) {
      const Index no = nocc[s], nv = nmo - nocc[s];
      out[s] = v[s].cwiseQuotient(Dinv[s]) + G[s].block(no, 0, nv, no);
    }
    return out;
  };
  auto dot = [](const std::array<Eigen::MatrixXd, 2>& a,
                const std::array<Eigen::MatrixXd, 2>& b) {
    return a[0].cwiseProduct(b[0]).sum() + a[1].cwiseProduct(b[1]).sum();
  };
  {
    std::array<Eigen::MatrixXd, 2> r = Lvo, zr, p;
    for (std::size_t s = 0; s < 2; ++s) {
      Z[s] = Lvo[s].cwiseProduct(Dinv[s]);
    }
    const std::array<Eigen::MatrixXd, 2> AZ = apply(Z);
    for (std::size_t s = 0; s < 2; ++s) {
      r[s] = Lvo[s] - AZ[s];
      zr[s] = r[s].cwiseProduct(Dinv[s]);
    }
    p = zr;
    double rz = dot(r, zr);
    const double lnorm = std::sqrt(dot(Lvo, Lvo));
    const double tol = 1e-8 * std::max(lnorm, 1e-30);
    Index it = 0;
    for (; it < 200 && std::sqrt(dot(r, r)) > tol; ++it) {
      const std::array<Eigen::MatrixXd, 2> Ap = apply(p);
      const double alpha = rz / dot(p, Ap);
      for (std::size_t s = 0; s < 2; ++s) {
        Z[s] += alpha * p[s];
        r[s] -= alpha * Ap[s];
        zr[s] = r[s].cwiseProduct(Dinv[s]);
      }
      const double rz_new = dot(r, zr);
      for (std::size_t s = 0; s < 2; ++s) {
        p[s] = zr[s] + (rz_new / rz) * p[s];
      }
      rz = rz_new;
    }
    result.zvector_iterations = it;
    if (std::sqrt(dot(r, r)) > tol) {
      XTP_LOG(Log::error, *pLog_)
          << TimeStamp() << " WARNING: UKS Z-vector not converged, residual "
          << std::sqrt(dot(r, r)) << std::flush;
    }
  }

  phase("Z-vector");
  // ---- relaxed density
  result.relaxed_density =
      Eigen::MatrixXd::Zero(sp[0].C.rows(), sp[0].C.rows());
  for (std::size_t s = 0; s < 2; ++s) {
    const Index no = nocc[s], nv = nmo - nocc[s];
    Eigen::MatrixXd Pmo = Dmo[s];
    Pmo.block(no, 0, nv, no) = -0.5 * Z[s];
    Pmo.block(0, no, no, nv) = -0.5 * Z[s].transpose();
    result.relaxed_density_spin[s] = sp[s].C * Pmo * sp[s].C.transpose();
    result.relaxed_density += result.relaxed_density_spin[s];
  }
  if (!in.density_only) {
    // ---- energy-weighted density: occ-occ block += G[P] + Gu (both from
    // the occupied-space response), occ-virt 1/2 (Q_ia - Z_ai eps_i)
    std::array<Eigen::MatrixXd, 2> Pmo;
    for (std::size_t s = 0; s < 2; ++s) {
      const Index no = nocc[s], nv = nmo - nocc[s];
      Pmo[s] = Dmo[s];
      Pmo[s].block(no, 0, nv, no) = -0.5 * Z[s];
      Pmo[s].block(0, no, no, nv) = -0.5 * Z[s].transpose();
    }
    const std::array<Eigen::MatrixXd, 2> GP = fock_response(Pmo);
    Eigen::MatrixXd Wao = Eigen::MatrixXd::Zero(sp[0].C.rows(), sp[0].C.rows());
    std::array<Eigen::MatrixXd, 2> Pxc;
    for (std::size_t s = 0; s < 2; ++s) {
      const Index no = nocc[s], nv = nmo - nocc[s];
      Wmo[s].topLeftCorner(no, no) += GP[s].topLeftCorner(no, no);
      if (has_u) {
        Wmo[s].topLeftCorner(no, no) += Gu[s].topLeftCorner(no, no);
      }
      for (Index i = 0; i < no; ++i) {
        for (Index a = 0; a < nv; ++a) {
          const double wai =
              0.5 * (Q[s](i, no + a) - Z[s](a, i) * sp[s].eps(i));
          Wmo[s](no + a, i) = wai;
          Wmo[s](i, no + a) = wai;
        }
      }
      Wao += sp[s].C * Wmo[s] * sp[s].C.transpose();
      Pxc[s] = result.relaxed_density_spin[s] +
               sp[s].C * u[s].asDiagonal() * sp[s].C.transpose();
    }
    const Eigen::MatrixXd& Pao = result.relaxed_density;
    // ---- sum_s Tr(P_s h^R) - Tr(W S^R)
    grad += ContractAODerivatives(ComputeKineticDerivatives(dftbasis_), Pao);
    grad += ContractAODerivatives(
        ComputeNuclearAttractionDerivatives(dftbasis_, mol), Pao);
    grad -= ContractAODerivatives(ComputeOverlapDerivatives(dftbasis_), Wao);
    // RI-J with the total densities (exact: quadratic in the density)
    const Eigen::MatrixXd D0 = sp[0].P0 + sp[1].P0;
    grad += 0.5 * (DFTGradient::RIJGradient(D0 + Pao, auxbasis_, dftbasis_) -
                   DFTGradient::RIJGradient(D0 - Pao, auxbasis_, dftbasis_));
    // exact exchange per spin: -a_x sum_s P_s K^R[C_occ,s C_occ,s^T]
    if (ScaHFX_ > 0) {
      for (std::size_t s = 0; s < 2; ++s) {
        const SymmetricEigenSystem es =
            SymmetricEigen(result.relaxed_density_spin[s]);
        const double cutoff = 1e-12 * es.values.cwiseAbs().maxCoeff();
        std::vector<Index> keep;
        for (Index k = 0; k < es.values.size(); ++k) {
          if (std::abs(es.values(k)) > cutoff) {
            keep.push_back(k);
          }
        }
        Eigen::MatrixXd Uk(es.vectors.rows(), Index(keep.size()));
        Eigen::VectorXd lambda(Index(keep.size()));
        for (Index k = 0; k < Index(keep.size()); ++k) {
          Uk.col(k) = es.vectors.col(keep[std::size_t(k)]);
          lambda(k) = es.values(keep[std::size_t(k)]);
        }
        grad -= ScaHFX_ * DFTGradient::RIPairGradient(Uk, lambda,
                                                      sp[s].C.leftCols(nocc[s]),
                                                      auxbasis_, dftbasis_);
      }
    }
    // XC: d/dt of the UKS ground-state XC gradient along P_s + U_s
    grad += vxc.GradientResponseUKS(sp[0].P0, sp[1].P0, Pxc[0], Pxc[1], mol);
    result.gradient = grad;
  }
  phase(in.density_only ? "relaxed density" : "relaxed density, gradient");
  {
    double total = 0.0;
    for (const auto& pt : phase_times) {
      total += pt.second;
    }
    XTP_LOG(Log::info, *pLog_)
        << TimeStamp() << " UKS Lagrangian timing (s), total " << total
        << std::flush;
    for (const auto& pt : phase_times) {
      XTP_LOG(Log::info, *pLog_)
          << "   " << pt.first << ": " << pt.second << std::flush;
    }
  }
  XTP_LOG(Log::error, *pLog_)
      << TimeStamp()
      << " UKS relaxed density: " << (has_bse ? "Omega" : "QP energy")
      << " rebuilt " << result.omega << " Ha, Z-vector in "
      << result.zvector_iterations << " iterations" << std::flush;
  if (in.qp_response) {
    XTP_LOG(Log::error, *pLog_)
        << TimeStamp() << " UKS QP response: max deviation of the rebuilt QP "
        << "energies " << result.qp_rebuild_error << " Ha" << std::flush;
    if (in.qp_selfconsistent) {
      XTP_LOG(Log::error, *pLog_)
          << TimeStamp() << " UKS QP response: max deviation of the rebuilt "
          << "RPA energies " << result.rpa_rebuild_error << " Ha" << std::flush;
    }
  }
  return result;
}

DFTEngine::BSEGradientInputUKS DFTEngine::BSEGradientInputUKSFromOrbitals(
    const Orbitals& orb, Index index) {
  if (!orb.hasBetaMOs()) {
    throw std::runtime_error("UKS BSE relaxed density: needs a UKS GW-BSE run");
  }
  if (orb.GetFlagUseHqpOffdiag()) {
    throw std::runtime_error(
        "UKS BSE relaxed density: needs the diagonal QP Hamiltonian "
        "(bse.use_Hqp_offdiag false)");
  }
  if (orb.isQSGW()) {
    throw std::runtime_error("UKS BSE relaxed density: QSGW is not supported");
  }
  const tools::EigenSystem& es = orb.BSEUKS();
  if (index < 0 || index >= es.eigenvalues().size()) {
    throw std::runtime_error("UKS BSE relaxed density: state " +
                             std::to_string(index) + " was not computed");
  }
  BSEGradientInputUKS in;
  in.vmin = orb.getBSEvmin();
  in.cmax = orb.getBSEcmax();
  in.rpamin = orb.getRPAmin();
  in.rpamax = orb.getRPAmax();
  in.X = es.eigenvectors().col(index);
  if (!orb.getTDAApprox()) {
    in.Y = es.eigenvectors2().col(index);
  }
  const Index qpmin = orb.getGWAmin();
  const Index qpmax = orb.getGWAmax();
  for (std::size_t s = 0; s < 2; ++s) {
    const Eigen::VectorXd& rpa =
        (s == 0) ? orb.RPAInputEnergiesAlpha() : orb.RPAInputEnergiesBeta();
    const tools::EigenSystem& qp =
        (s == 0) ? orb.QPdiagAlpha() : orb.QPdiagBeta();
    if (rpa.size() != in.rpamax - in.rpamin + 1) {
      throw std::runtime_error(
          "UKS BSE relaxed density: no RPA input energies in orb");
    }
    const Eigen::MatrixXd& V = qp.eigenvectors();
    const Eigen::VectorXd hqp_diag = V.cwiseProduct(V) * qp.eigenvalues();
    if (hqp_diag.size() != qpmax - qpmin + 1) {
      throw std::runtime_error(
          "UKS BSE relaxed density: no QP Hamiltonian in orb");
    }
    in.energies_rpa[s] = rpa;
    in.energies_bse[s].resize(in.cmax - in.vmin + 1);
    for (Index p = in.vmin; p <= in.cmax; ++p) {
      in.energies_bse[s](p - in.vmin) =
          (p >= qpmin && p <= qpmax) ? hqp_diag(p - qpmin) : rpa(p - in.rpamin);
    }
  }
  return in;
}

DFTEngine::BSEGradientInputUKS DFTEngine::QPGradientInputUKSFromOrbitals(
    const Orbitals& orb, Index level, Index spin) {
  if (!orb.hasBetaMOs()) {
    throw std::runtime_error("UKS QP relaxed density: needs a UKS GW run");
  }
  if (orb.isQSGW()) {
    throw std::runtime_error("UKS QP relaxed density: QSGW is not supported");
  }
  BSEGradientInputUKS in;
  in.rpamin = orb.getRPAmin();
  in.rpamax = orb.getRPAmax();
  // no BSE: the window is that of the screening
  in.vmin = in.rpamin;
  in.cmax = in.rpamax;
  const Index qpmin = orb.getGWAmin();
  const Index qpmax = orb.getGWAmax();
  if (level < qpmin || level > qpmax) {
    throw std::runtime_error(
        "UKS QP relaxed density: level " + std::to_string(level) +
        " is outside the QP window " + std::to_string(qpmin) + ":" +
        std::to_string(qpmax));
  }
  for (std::size_t s = 0; s < 2; ++s) {
    const Eigen::VectorXd& rpa =
        (s == 0) ? orb.RPAInputEnergiesAlpha() : orb.RPAInputEnergiesBeta();
    const Eigen::MatrixXd& qp =
        (s == 0) ? orb.QPpertEnergiesAlpha() : orb.QPpertEnergiesBeta();
    if (rpa.size() != in.rpamax - in.rpamin + 1) {
      throw std::runtime_error(
          "UKS QP relaxed density: no RPA input energies in orb");
    }
    if (qp.rows() != qpmax - qpmin + 1 || qp.cols() < 1) {
      throw std::runtime_error("UKS QP relaxed density: no QP energies in orb");
    }
    in.energies_rpa[s] = rpa;
    in.energies_bse[s] = rpa;
    in.energies_bse[s].segment(qpmin - in.rpamin, qp.rows()) = qp.col(0);
  }
  in.qp_level = level;
  in.qp_spin = spin;
  return in;
}

bool DFTEngine::ConfigureQPResponseUKS(BSEGradientInputUKS& input,
                                       const Orbitals& orb,
                                       const tools::Property& gwbse,
                                       Logger* log) {
  const std::string mode = gwbse.get("gw.mode").as<std::string>();
  const std::string integrator =
      gwbse.get("gw.sigma_integrator").as<std::string>();
  if (!(mode == "G0W0" || mode == "evGW") ||
      !(integrator == "ppm" || integrator == "exact")) {
    return false;
  }
  input.qp_response = true;
  input.sigma_integrator = integrator;
  input.qp_selfconsistent = (mode == "evGW");
  if (input.qp_selfconsistent) {
    input.out_of_window_shift =
        gwbse.get("gw.out_of_window_shift").as<std::string>();
    input.out_of_window_fit_fraction =
        gwbse.get("gw.out_of_window_fit_fraction").as<double>();
    if (log != nullptr && input.out_of_window_shift == "max" &&
        (orb.getGWAmax() < orb.getRPAmax() ||
         orb.getGWAmin() > orb.getRPAmin())) {
      XTP_LOG(Log::error, *log)
          << TimeStamp()
          << " WARNING: evGW with gw.out_of_window_shift max: the energy "
             "is not differentiable where the level with the largest "
             "correction changes"
          << std::flush;
    }
  }
  input.qpmin = orb.getGWAmin();
  input.qpmax = orb.getGWAmax();
  const Index nq = input.qpmax - input.qpmin + 1;
  for (std::size_t s = 0; s < 2; ++s) {
    const Eigen::MatrixXd& qp =
        (s == 0) ? orb.QPpertEnergiesAlpha() : orb.QPpertEnergiesBeta();
    if (qp.rows() != nq || qp.cols() < 1) {
      throw std::runtime_error(
          "UKS QP-correction response: no QP energies in orb");
    }
    input.qp_energies[s] = qp.col(0);
  }
  input.sigma_eta = gwbse.get("gw.eta").as<double>();
  return true;
}

}  // namespace xtp
}  // namespace votca
