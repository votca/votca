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
// with static RPA screening and fixed QP corrections: the open-shell version
// of the Lagrangian in bsegradient.cc, without the nuclear gradient.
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
#include "votca/xtp/eigen.h"
#include "votca/xtp/orbitals.h"
#include "votca/xtp/riderivatives.h"
#include "votca/xtp/screening_kernels.h"

// Standard includes
#include <array>
#include <cmath>

namespace votca {
namespace xtp {

DFTEngine::BSEGradientResultUKS DFTEngine::BSEExcitationRelaxedDensityUKS(
    const Orbitals& orb, const BSEGradientInputUKS& in) {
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
  const bool full = in.Y.size() > 0;
  if (in.X.size() != offset || (full && in.Y.size() != offset)) {
    throw std::runtime_error(
        "BSEExcitationRelaxedDensityUKS: amplitudes do not match the alpha "
        "and beta BSE windows");
  }
  double norm = 0.0;
  for (Spin& q : sp) {
    q.X = Eigen::Map<const Eigen::MatrixXd>(in.X.data() + q.offset, q.ct, q.vt)
              .transpose();
    q.Y = full ? Eigen::MatrixXd(Eigen::Map<const Eigen::MatrixXd>(
                                     in.Y.data() + q.offset, q.ct, q.vt)
                                     .transpose())
               : Eigen::MatrixXd::Zero(q.vt, q.ct);
    norm += q.X.squaredNorm() - q.Y.squaredNorm();
  }
  if (norm <= 0.0) {
    throw std::runtime_error("BSEExcitationRelaxedDensityUKS: X X - Y Y <= 0");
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
  std::array<Eigen::VectorXd, 2> w{Eigen::VectorXd::Zero(nw),
                                   Eigen::VectorXd::Zero(nw)};

  // QP part: weights on the BSE energies (fixed corrections: on eps)
  double omega_qp = 0.0;
  for (std::size_t s = 0; s < 2; ++s) {
    const Spin& q = sp[s];
    for (Index v = 0; v < q.vt; ++v) {
      for (Index c = 0; c < q.ct; ++c) {
        const double x2 = q.X(v, c) * q.X(v, c) + q.Y(v, c) * q.Y(v, c);
        omega_qp += x2 * (q.eA(q.c0 + c) - q.eA(v0 + v));
        w[s](q.c0 + c) += x2;
        w[s](v0 + v) -= x2;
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
  const double omega_x = x.squaredNorm();
  for (std::size_t s = 0; s < 2; ++s) {
    const Spin& q = sp[s];
    const Eigen::MatrixXd XpY = q.X + q.Y;
    for (Index P = 0; P < naux; ++P) {
      g(s, P).block(v0, q.c0, q.vt, q.ct) += 2.0 * x(P) * XpY;
    }
  }

  // static RPA screening, spin summed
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
    epsilon.noalias() += Bkd[s].transpose() * f[s].asDiagonal() * Bkd[s];
  }
  Eigen::MatrixXd M;
  {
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
  const double omega_d = -(M.cwiseProduct(GammaW)).sum();
  GammaW = 0.5 * (GammaW + GammaW.transpose()).eval();
  {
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
  BSEGradientResultUKS result;
  result.omega = (omega_qp + omega_x + omega_d) / norm;
  for (std::size_t s = 0; s < 2; ++s) {
    gmat[s] /= norm;
    w[s] /= norm;
    Bmat[s].resize(0, 0);
    gmat[s] = (gmat[s] * Lmet).eval();  // column R: sum_P L_RP g^P
  }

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
            { Qw[s] += t; }
          }
        });
    for (std::size_t s = 0; s < 2; ++s) {
      Q[s].middleCols(lo, nw) = Qw[s];
      gmat[s].resize(0, 0);
    }
  }

  // ---- same-space blocks and diagonal: D_s
  const double kDegenerate = 1e-8;
  std::array<Eigen::MatrixXd, 2> Dmo;
  for (std::size_t s = 0; s < 2; ++s) {
    const Spin& q = sp[s];
    Eigen::VectorXd wfull = Eigen::VectorXd::Zero(nmo);
    wfull.segment(lo, nw) = w[s];
    Dmo[s] = Eigen::MatrixXd::Zero(nmo, nmo);
    auto same_space = [&](Index first, Index n) {
      for (Index r = first; r < first + n; ++r) {
        for (Index p = first; p < first + n; ++p) {
          if (r == p) {
            Dmo[s](p, p) = wfull(p);
            continue;
          }
          const double de = q.eps(p) - q.eps(r);
          if (std::abs(de) < kDegenerate) {
            continue;
          }
          Dmo[s](r, p) = (Q[s](r, p) - Q[s](p, r)) / (2.0 * de);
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
        vxc.IntegrateFXCSpin(sp[0].P0, sp[1].P0, {dao});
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
    std::array<Eigen::MatrixXd, 2> r = Lvo, zr, p, Ap;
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
      Ap = apply(p);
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
  XTP_LOG(Log::error, *pLog_)
      << TimeStamp() << " UKS relaxed density: Omega rebuilt " << result.omega
      << " Ha, Z-vector in " << result.zvector_iterations << " iterations"
      << std::flush;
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

}  // namespace xtp
}  // namespace votca
