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

// Analytic nuclear gradient of a BSE excitation energy (TDA or full) with
// static RPA screening; QP corrections fixed or with their response
// (qp_response), optionally screened by an environment
// (setScreeningEnvironment).
//
// Notation. p, q, r: MOs; i, j, k: occupied, a, b: virtual (all MOs of the
// closed-shell KS reference); v, c: occupied/virtual levels of the BSE window
// [vmin, cmax]; k, d: occupied/virtual levels of the RPA window
// [rpamin, rpamax]. B^P_pq = sum_R L_RP (R|pq) with L L^T = V^-1 (here
// L = V^-1/2; the energy is invariant under orthogonal rotations of the aux
// index, so VOTCA's Pseudo_InvSqrt_GWBSE frame gives the same Omega).
//
// Energy, written here for the TDA (X normalized, kappa = 1 for singlets, 0
// for triplets; the full BSE adds Y, see the amplitude section below):
//   Omega = sum_vc X_vc^2 (e_c - e_v) + 2 kappa |x|^2
//           - sum_{vc,v'c'} X_vc X_v'c' B_vv'^T M B_cc',
//   x^P = sum_vc X_vc B^P_vc,  M = eps^-1,
//   eps = 1 + sum_kd f(Delta_kd) b_kd b_kd^T,  f(D) = 4 D / (D^2 + eta^2),
//   Delta_kd = e'_d - e'_k,
// with e_p = eps_p + a_p (BSE) and e'_p = eps_p + pi_p (RPA), a and pi fixed.
// By Hellmann-Feynman dOmega = X^T dH X, so Omega depends on the geometry
// through B (integrals and MO coefficients) and the KS energies eps_p:
//   dOmega = sum_P g^P . dB^P + sum_p w_p deps_p,
// g^P = dOmega/dB^P (exchange, direct, and screening response through M),
// w_p = dOmega/deps_p (diagonal of the BSE difference density and of the
// screening response density, cf. Holzer, arXiv:2611.12617).
//
// dB^P has an integral part (three-centre and metric derivatives at fixed
// MO coefficients, ContractThreeCenterDerivatives and
// ContractCoulombMetricDerivatives with
// Gamma^R = C (sum_P L_RP g^P) C^T and G = -1/2 L (g . B)_sym L^T) and an
// orbital part sum_rp U_rp Q_rp with Q_rp = sum_{P,q} B^P_rq (g^P_pq +
// g^P_qp) for the MO response C -> C (1 + U). The canonical KS orbitals
// respond as
//   same space, r != p:  U_rp = (F'_rp - eps_p S_rp) / (eps_p - eps_r)
//   diagonal:            U_pp = -S_pp / 2,  deps_p = F'_pp - eps_p S_pp
//   occupied-virtual:    U_ia = -S_ia - U_ai, U_ai from coupled-perturbed KS
// with S_pq = C_p^T dS C_q, F' = F^(R) + G[dD], F^(R) the derivative of the
// Fock matrix at fixed AO density and G the closed-shell Fock response
// (J + 1/2 a_x K + f_xc) to the density change dD (dD_ai = dD_ia = 2 U_ai,
// dD_jk = -2 S_jk). Collecting terms:
//   D_rp = (Q_rp - Q_pr) / (2 (eps_p - eps_r))    same space, r != p
//   D_pp = w_p
//   L_ai = Q_ai - Q_ia + 4 G_ai[D],   (A + B) Z = L  (Z-vector)
//   Ptilde = D (occ-occ, virt-virt),  Ptilde_ai = Ptilde_ia = -Z_ai / 2
//   W_rp = (Q_rp eps_p - Q_pr eps_r) / (2 (eps_p - eps_r))   same space
//   W_pp = Q_pp / 2 + w_p eps_p,  W_jk += 2 G_jk[Ptilde],
//   W_ai = W_ia = (Q_ia - Z_ai eps_i) / 2
// and
//   dOmega/dR = (integral part) + sum Ptilde_AO dF/dR|_D - sum W_AO dS/dR.
// The Fock derivative at fixed density contracted with Ptilde is split into
// the one-electron part, RI-J and RI-K (exact, both are bilinear) and XC
// (d/dt of the ground-state XC gradient at D + t Ptilde, analytic in
// Vxc_Potential::GradientResponse), which contains the f_xc term of the moving
// basis functions and grid. No g_xc is needed: the BSE kernel has no XC.
//
// Degenerate KS levels within a space get D_rp = 0 (the antisymmetric part
// of Q vanishes for symmetry-related partners, not for accidental
// degeneracies).

// Local VOTCA includes
#include "votca/xtp/aogaussiansites.h"
#include "votca/xtp/aomatrix.h"
#include "votca/xtp/aopotential.h"
#include "votca/xtp/chargeresponsesolver.h"
#include "votca/xtp/dftengine.h"
#include "votca/xtp/dftgradient.h"
#include "votca/xtp/eeinteractor.h"
#include "votca/xtp/eigen.h"
#include "votca/xtp/environmentscreening.h"
#include "votca/xtp/orbitals.h"
#include "votca/xtp/out_of_window_shift.h"
#include "votca/xtp/riderivatives.h"
#include "votca/xtp/screening_kernels.h"
#include <algorithm>
#include <chrono>
#include <functional>
#include <memory>

namespace votca {
namespace xtp {

// Defined in libint2_derivative_calls.cc.
using AOMatrixDerivative = std::array<Eigen::MatrixXd, 3>;
std::vector<AOMatrixDerivative> ComputeOverlapDerivatives(
    const AOBasis& aobasis);
std::vector<AOMatrixDerivative> ComputeKineticDerivatives(
    const AOBasis& aobasis);
Eigen::MatrixXd DensityFieldAtPoints(
    const AOBasis& aobasis, const Eigen::MatrixXd& D,
    const std::vector<Eigen::Vector3d>& points);
std::vector<AOMatrixDerivative> ComputeNuclearAttractionDerivatives(
    const AOBasis& aobasis, const QMMolecule& mol);
bool HasLibint2DerivativeSupport();

namespace {

Eigen::MatrixXd ContractAODerivatives(const std::vector<AOMatrixDerivative>& d,
                                      const Eigen::MatrixXd& P) {
  Eigen::MatrixXd grad = Eigen::MatrixXd::Zero(Index(d.size()), 3);
  for (Index a = 0; a < Index(d.size()); ++a) {
    for (Index xyz = 0; xyz < 3; ++xyz) {
      grad(a, xyz) = P.cwiseProduct(d[a][xyz]).sum();
    }
  }
  return grad;
}

// A <- A B for a square B, by blocks of rows (scratch of one block)
void RightMultiplyInPlace(Eigen::MatrixXd& A, const Eigen::MatrixXd& B) {
  const Index rows = A.rows();
  const Index block = std::max<Index>(1, std::min<Index>(rows, 4096));
  for (Index r0 = 0; r0 < rows; r0 += block) {
    const Index n = std::min(block, rows - r0);
    Eigen::MatrixXd tmp = A.middleRows(r0, n) * B;
    A.middleRows(r0, n) = tmp;
  }
}

}  // namespace

DFTEngine::BSEGradientResult DFTEngine::BSEExcitationGradient(
    const Orbitals& orb, const BSEGradientInput& in) {
  if (auxbasis_name_.empty()) {
    throw std::runtime_error(
        "BSEExcitationGradient: needs the RI ground state (auxbasisset)");
  }
  if (!ecp_name_.empty()) {
    throw std::runtime_error("BSEExcitationGradient: ECPs are not supported");
  }
  if (!in.density_only && !HasLibint2DerivativeSupport()) {
    throw std::runtime_error(
        "BSEExcitationGradient: libint2 lacks derivative integrals");
  }
  Orbitals work = orb;
  Prepare(work);
  if (num_alpha_electrons_ != num_beta_electrons_) {
    throw std::runtime_error(
        "BSEExcitationGradient: closed-shell ground states only");
  }
  const QMMolecule& mol = work.QMAtoms();
  const Vxc_Potential<Vxc_Grid> vxc = SetupVxc(mol);
  // wall time of the phases, reported at the end
  std::vector<std::pair<std::string, double>> phase_times;
  auto phase_start = std::chrono::steady_clock::now();
  auto phase = [&](const std::string& name) {
    const auto now = std::chrono::steady_clock::now();
    phase_times.emplace_back(
        name, std::chrono::duration<double>(now - phase_start).count());
    phase_start = now;
  };

  const Eigen::MatrixXd& C = orb.MOs().eigenvectors();
  const Eigen::VectorXd& eps = orb.MOs().eigenvalues();
  const Index nmo = C.cols();
  const Index nocc = num_docc_;
  const Index nvirt = nmo - nocc;
  const Index homo = nocc - 1;
  const Eigen::MatrixXd C_occ = C.leftCols(nocc);
  const Eigen::MatrixXd C_virt = C.rightCols(nvirt);
  const Eigen::MatrixXd D0 = 2.0 * C_occ * C_occ.transpose();

  // Polarizable environment converged against the ground state
  // (setEnvironmentResponse). With the induced dipoles mu as independent
  // variables, stationarity of E_GS + E_cl in mu and the Lagrangian
  // L = Omega + z.dE_GS/dkappa + lambda.dE_GS/dmu give, after eliminating
  // lambda, a Z-vector whose response contains the reaction field of the
  // environment, K_env[D] = V_{mu[D]}, mu[D] = -A^-1 t[D]: the coupling
  // t_i = Tr(V_i D) of the density to a dipole at site i, the Thole
  // response A^-1 and the potential of the induced dipoles back on the
  // electrons. It enters the source (D), the Z-vector and the W matrix
  // (P), and lambda = mu[P] of the relaxed density P adds the derivative
  // of its interaction with the ground-state charges (D0 and the nuclei) at
  // fixed D0. t and V are the exact AO couplings the QM Hamiltonian uses
  // (DensityFieldAtPoints, AOMultipole): an RI-fitted field is off by
  // several percent at sites in the tails of the density.
  const bool env_response = !env_segments_.empty();
  // the sites in segment order; with charge-response segments the joint
  // response is that of ChargeResponseSolver, x = M^1/2 A^-1 M^1/2 c with
  // unknowns (induced charges of the charge-response sites, dipoles of all
  // sites), else the Thole operator alone
  std::vector<PolarSegment> env_segs = env_segments_;  // the solver keeps refs
  const eeInteractor env_interactor(env_exp_damp_);
  std::vector<const PolarSite*> env_sites;
  for (const PolarSegment& seg : env_segs) {
    for (const PolarSite& site : seg) {
      env_sites.push_back(&site);
    }
  }
  const Index env_n = Index(env_sites.size());
  bool env_cr = false;
  for (const PolarSegment& seg : env_segs) {
    env_cr = env_cr || seg.hasChargeResponse();
  }
  std::unique_ptr<ChargeResponseSolver> env_solver;
  Index env_nq = 0;
  std::vector<Eigen::Vector3d> env_point_pos;  // point (Thole) sites
  std::vector<Index> env_point_site;
  std::vector<Eigen::Vector3d> env_cr_pos;  // charge-response sites
  std::vector<double> env_cr_width;
  std::vector<Index> env_cr_site;
  for (Index k = 0; k < env_n; ++k) {
    const PolarSite& site = *env_sites[std::size_t(k)];
    if (site.isChargeResponse()) {
      env_cr_pos.push_back(site.getPos());
      env_cr_width.push_back(site.CRWidth());
      env_cr_site.push_back(k);
    } else {
      env_point_pos.push_back(site.getPos());
      env_point_site.push_back(k);
    }
  }
  CholeskyFactor env_A;
  if (env_response) {
    if (env_cr) {
      env_solver =
          std::make_unique<ChargeResponseSolver>(env_segs, env_interactor);
      env_nq = env_solver->NumCharges();
      env_A.compute(env_solver->DenseOperator());
    } else {
      env_A.compute(
          EnvironmentScreening::TholeMatrix(env_segments_, env_exp_damp_));
    }
    if (!env_A.ok()) {
      throw std::runtime_error(
          "BSEExcitationGradient: the response operator of the environment "
          "is not positive definite");
    }
  }
  // couplings t_j = d Tr(D H_m)/d m_j of an AO electron density to unit
  // moments, in the unknowns' order: Gaussian charge and dipole of a
  // charge-response site (AOGaussianSites: H = -Potential, so minus the
  // potential seen by the Gaussian and minus its gradient), point dipole
  // of a Thole site (DensityFieldAtPoints)
  auto env_couplings = [&](const Eigen::MatrixXd& Dao) {
    Eigen::VectorXd t = Eigen::VectorXd::Zero(env_nq + 3 * env_n);
    if (!env_point_pos.empty()) {
      const Eigen::MatrixXd tp =
          DensityFieldAtPoints(dftbasis_, Dao, env_point_pos);
      for (std::size_t i = 0; i < env_point_site.size(); ++i) {
        t.segment<3>(env_nq + 3 * env_point_site[i]) =
            tp.row(Index(i)).transpose();
      }
    }
    if (!env_cr_pos.empty()) {
      const Eigen::MatrixXd pg = AOGaussianSites::PotentialAndGradientAt(
          dftbasis_, Dao, env_cr_pos, env_cr_width);
      for (std::size_t i = 0; i < env_cr_site.size(); ++i) {
        const Index k = env_cr_site[i];
        t(env_solver->ChargeIndex(k)) = -pg(Index(i), 0);
        t.segment<3>(env_nq + 3 * k) = -pg.block<1, 3>(Index(i), 1).transpose();
      }
    }
    return t;
  };
  // induced moments of the environment for an AO electron density
  auto env_moments = [&](const Eigen::MatrixXd& Dao) {
    const Eigen::VectorXd t = env_couplings(Dao);
    if (!env_cr) {
      return Eigen::VectorXd(-env_A.Solve(t));
    }
    const Eigen::MatrixXd y =
        env_A.Solve(env_solver->ApplyMhalf(Eigen::MatrixXd(t)));
    return Eigen::VectorXd(-env_solver->ApplyMhalf(y).col(0));
  };
  // sites carrying given induced moments, as the QM Hamiltonian sees them
  auto moment_sites = [&](const Eigen::VectorXd& m) {
    std::vector<std::unique_ptr<StaticSite>> sites;
    for (Index k = 0; k < env_n; ++k) {
      const PolarSite& ref = *env_sites[std::size_t(k)];
      const Eigen::Vector3d mu = m.segment<3>(env_nq + 3 * k);
      if (ref.isChargeResponse()) {
        auto site = std::make_unique<PolarSite>(k, "X", ref.getPos());
        site->setChargeResponse(ref.CRWidth(), ref.CRTholeDipoles());
        site->setInduced_Charge(m(env_solver->ChargeIndex(k)));
        site->setInduced_Dipole(mu);
        sites.push_back(std::move(site));
      } else {
        auto site = std::make_unique<StaticSite>(k, "X", ref.getPos());
        Vector9d moments = Vector9d::Zero();
        moments.segment<3>(1) = mu;
        site->setMultipole(moments, 1);
        sites.push_back(std::move(site));
      }
    }
    return sites;
  };
  // the electron operator of given induced moments (as
  // IntegrateExternalMultipoles builds it, without its log)
  auto env_kernel = [&](const Eigen::MatrixXd& Dao) {
    const Eigen::VectorXd m = env_moments(Dao);
    std::vector<std::unique_ptr<StaticSite>> points;
    std::vector<AOGaussianSites::Source> gaussians;
    for (Index k = 0; k < env_n; ++k) {
      const PolarSite& ref = *env_sites[std::size_t(k)];
      const Eigen::Vector3d mu = m.segment<3>(env_nq + 3 * k);
      if (ref.isChargeResponse()) {
        gaussians.push_back(
            {ref.getPos(), ref.CRWidth(), m(env_solver->ChargeIndex(k)), mu});
      } else {
        auto site = std::make_unique<StaticSite>(k, "X", ref.getPos());
        Vector9d moments = Vector9d::Zero();
        moments.segment<3>(1) = mu;
        site->setMultipole(moments, 1);
        points.push_back(std::move(site));
      }
    }
    Eigen::MatrixXd H =
        Eigen::MatrixXd::Zero(dftbasis_.AOBasisSize(), dftbasis_.AOBasisSize());
    if (!points.empty()) {
      AOMultipole potential;
      potential.FillPotential(dftbasis_, points);
      H += potential.Matrix();
    }
    if (!gaussians.empty()) {
      H -= AOGaussianSites::Potential(dftbasis_, gaussians);
    }
    return H;
  };

  // TDDFT: no RPA screening; the RPA window is the excitation window
  const bool tddft = in.tddft;
  if (tddft && (!in.density_only || !in.qp_levels.empty() || in.qp_response ||
                !screening_env_.empty() || !env_segments_.empty())) {
    throw std::runtime_error(
        "BSEExcitationGradient: tddft only for the relaxed density "
        "(density_only) of an excitation, without QP response or "
        "environment");
  }
  const Index rpamin = tddft ? in.vmin : in.rpamin;
  const Index rpamax = tddft ? in.cmax : in.rpamax;
  // windows
  if (in.vmin < 0 || in.vmin > homo || in.cmax <= homo || in.cmax >= nmo ||
      rpamin < 0 || rpamin > homo || rpamax <= homo || rpamax >= nmo) {
    throw std::runtime_error("BSEExcitationGradient: invalid windows");
  }
  const Index vt = homo - in.vmin + 1;
  const Index ct = in.cmax - homo;
  // targets: the BSE excitation energy, or the energies of QP levels
  const bool has_bse = in.qp_levels.empty();
  if ((has_bse && in.X.size() != vt * ct) ||
      (has_bse && in.Y.size() != 0 && in.Y.size() != vt * ct) ||
      in.energies_bse.size() != in.cmax - in.vmin + 1 ||
      (!tddft && in.energies_rpa.size() != in.rpamax - in.rpamin + 1)) {
    throw std::runtime_error("BSEExcitationGradient: input sizes");
  }
  if (in.qp_response &&
      (in.qpmin < in.rpamin || in.qpmax > in.rpamax || in.qpmin > in.qpmax ||
       in.qp_energies.size() != in.qpmax - in.qpmin + 1)) {
    throw std::runtime_error(
        "BSEExcitationGradient: QP window must lie in the RPA window");
  }
  for (Index level : in.qp_levels) {
    if (level < in.vmin || level > in.cmax) {
      throw std::runtime_error(
          "BSEExcitationGradient: QP level outside the window");
    }
  }
  const Index lo = std::min(in.vmin, rpamin);
  const Index hi = std::max(in.cmax, rpamax);
  const Index nw = hi - lo + 1;
  const Eigen::MatrixXd Cw = C.middleCols(lo, nw);
  const Index v0 = in.vmin - lo;   // window offsets
  const Index c0 = homo + 1 - lo;  // first virtual
  const Index k0 = rpamin - lo;
  const Index nk = homo - rpamin + 1;
  const Index nd = rpamax - homo;
  const double kappa = in.singlet ? 1.0 : 0.0;

  // energies used in the Hamiltonian, by window position
  Eigen::VectorXd eA = Eigen::VectorXd::Zero(nw);
  eA.segment(v0, in.cmax - in.vmin + 1) = in.energies_bse;
  Eigen::VectorXd eP = Eigen::VectorXd::Zero(nw);
  eP.segment(k0, rpamax - rpamin + 1) =
      tddft ? in.energies_bse : in.energies_rpa;

  // ---- B^P_pq over the window, L = V^-1/2
  AOCoulomb aocoulomb;
  aocoulomb.Fill(auxbasis_);
  const Index naux = auxbasis_.AOBasisSize();
  Eigen::MatrixXd L;
  Eigen::MatrixXd Linv;  // V^1/2
  {
    const SymmetricEigenSystem es = SymmetricEigen(aocoulomb.Matrix());
    if (es.values.minCoeff() <= 0.0) {
      throw std::runtime_error(
          "BSEExcitationGradient: aux Coulomb metric not positive definite");
    }
    L = es.vectors * es.values.cwiseInverse().cwiseSqrt().asDiagonal() *
        es.vectors.transpose();
    Linv = es.vectors * es.values.cwiseSqrt().asDiagonal() *
           es.vectors.transpose();
  }
  // Screened GW-BSE (setScreeningEnvironment): B = J K with K = L S (Kfit),
  // S = (1 + R)^1/2, R = L B_env L, so that K K^T = V^-1 + V^-1 B_env V^-1
  // =: u, the effective interaction between the fit functions. The energy
  // depends on the auxiliary representation only through u (it is
  // invariant under rotations of the auxiliary index), which gives its
  // derivative from G = B^T g: dOmega/du = 1/2 K^-T G K^-1.
  const bool screened = !screening_env_.empty();
  Eigen::MatrixXd Kfit = L;
  Eigen::MatrixXd Kfit_inv = Linv;
  Eigen::MatrixXd Benv;
  Eigen::MatrixXd Rfit;  // R = L B_env L
  Eigen::MatrixXd Sinv;  // (1 + R)^-1/2: bare B = dressed B S^-1
  if (screened) {
    Benv = EnvironmentScreening::Kernel(auxbasis_, screening_env_);
    Benv = 0.5 * (Benv + Benv.transpose()).eval();
    Rfit = L * Benv * L;
    Rfit = (0.5 * (Rfit + Rfit.transpose())).eval();
    const SymmetricEigenSystem es = SymmetricEigen(
        Eigen::MatrixXd(Eigen::MatrixXd::Identity(naux, naux) + Rfit));
    if (es.values.minCoeff() <= 0.0) {
      throw std::runtime_error(
          "BSEExcitationGradient: 1 + R not positive definite");
    }
    const Eigen::MatrixXd S = es.vectors * es.values.cwiseSqrt().asDiagonal() *
                              es.vectors.transpose();
    Sinv = es.vectors * es.values.cwiseSqrt().cwiseInverse().asDiagonal() *
           es.vectors.transpose();
    Kfit = L * S;
    Kfit_inv = Sinv * Linv;
  }
  // (R|pq) first, then B = J L in place by blocks of rows: one array of
  // nw^2 x Naux (the size of the GW-BSE integrals) instead of two
  Eigen::MatrixXd Bmat(nw * nw, naux);
  ForEachThreeCenterIntegral(
      auxbasis_, dftbasis_,
      [&Cw, &Bmat, nw](Index R, const Eigen::MatrixXd& I) {
        Eigen::MatrixXd m = Cw.transpose() * (I * Cw);
        Bmat.col(R) = Eigen::Map<const Eigen::VectorXd>(m.data(), nw * nw);
      });
  RightMultiplyInPlace(Bmat, Kfit);
  auto B = [&Bmat, nw](Index P) {
    return Eigen::Map<const Eigen::MatrixXd>(Bmat.col(P).data(), nw, nw);
  };

  // X (and Y for the full BSE) as (v, c); the energy functional
  //   Omega = (X A X + Y A Y + 2 X B Y) / (X X - Y Y)
  // is stationary in X, Y, so dOmega = (X dA X + Y dA Y + 2 X dB Y) / N
  const bool full = has_bse && in.Y.size() > 0;
  const Eigen::MatrixXd Xvc =
      has_bse ? Eigen::MatrixXd(
                    Eigen::Map<const Eigen::MatrixXd>(in.X.data(), ct, vt)
                        .transpose())
              : Eigen::MatrixXd::Zero(vt, ct);
  const Eigen::MatrixXd Yvc =
      full ? Eigen::MatrixXd(
                 Eigen::Map<const Eigen::MatrixXd>(in.Y.data(), ct, vt)
                     .transpose())
           : Eigen::MatrixXd::Zero(vt, ct);
  const double norm = has_bse ? Xvc.squaredNorm() - Yvc.squaredNorm() : 1.0;
  if (norm <= 0.0) {
    throw std::runtime_error("BSEExcitationGradient: X X - Y Y <= 0");
  }

  phase("three-index integrals B");
  // ---- energy and its partial derivatives g^P (nw x nw per P), w
  Eigen::MatrixXd gmat = Eigen::MatrixXd::Zero(nw * nw, naux);
  auto g = [&gmat, nw](Index P) {
    return Eigen::Map<Eigen::MatrixXd>(gmat.col(P).data(), nw, nw);
  };
  Eigen::VectorXd w = Eigen::VectorXd::Zero(nw);  // dOmega/deps, window

  // dOmega/de of the BSE energies (wA) and of the RPA energies (w)
  Eigen::VectorXd wA = Eigen::VectorXd::Zero(nw);
  double omega_qp = 0.0;
  for (Index v = 0; v < vt; ++v) {
    for (Index c = 0; c < ct; ++c) {
      const double x2 = Xvc(v, c) * Xvc(v, c) + Yvc(v, c) * Yvc(v, c);
      omega_qp += x2 * (eA(c0 + c) - eA(v0 + v));
      wA(c0 + c) += x2;
      wA(v0 + v) -= x2;
    }
  }

  // exchange, A and B: 2 kappa |x + y|^2
  const Eigen::MatrixXd XpY = Xvc + Yvc;
  Eigen::VectorXd x(naux);
  for (Index P = 0; P < naux; ++P) {
    x(P) = XpY.cwiseProduct(B(P).block(v0, c0, vt, ct)).sum();
  }
  // Screened without K_reac (include_kreac false): the BSE exchange is
  // with the bare v, 2 kappa x_J^T V^-1 x_J with x_J = sum XpY J = K^-T x,
  // which is not a function of the dressed integrals; its derivative is
  // taken in J directly (zx = V^-1 x_J, applied downstream). The direct
  // term needs nothing new: W_tot = (u^-1 + eps - 1)^-1 with the bare
  // integrals (BSE::ScreenedInteraction) gives the same B W B^T as
  // eps^-1 with the dressed ones.
  const bool bare_exchange = screened && !screening_env_.include_kreac;
  Eigen::VectorXd zx;
  double omega_x = 0.0;
  if (bare_exchange) {
    const Eigen::VectorXd xJ = Kfit_inv.transpose() * x;
    zx = L * (L * xJ);
    omega_x = 2.0 * kappa * xJ.dot(zx);
  } else {
    omega_x = 2.0 * kappa * x.squaredNorm();
    for (Index P = 0; P < naux; ++P) {
      g(P).block(v0, c0, vt, ct) += 4.0 * kappa * x(P) * XpY;
    }
  }

  // static RPA screening (TDDFT: none, M = a_x)
  Eigen::MatrixXd Bkd(tddft ? 0 : nk * nd, naux);
  Eigen::VectorXd f(nk * nd);
  Eigen::VectorXd fprime(nk * nd);
  const double eta2 = in.eta * in.eta;
  for (Index d = 0; d < (tddft ? 0 : nd); ++d) {
    for (Index k = 0; k < nk; ++k) {
      const double Delta = eP(c0 + d) - eP(k0 + k);
      const double den = Delta * Delta + eta2;
      f(k + nk * d) = 4.0 * Delta / den;
      fprime(k + nk * d) = 4.0 * (eta2 - Delta * Delta) / (den * den);
    }
  }
  for (Index P = 0; P < (tddft ? 0 : naux); ++P) {
    const auto b = B(P);
    for (Index d = 0; d < nd; ++d) {
      Bkd.col(P).segment(nk * d, nk) = b.block(k0, c0 + d, nk, 1);
    }
  }
  Eigen::MatrixXd M;
  Eigen::MatrixXd epsilon;  // the QP response (ppm) reuses it
  if (tddft) {
    M = ScaHFX_ * Eigen::MatrixXd::Identity(naux, naux);
  } else {
    epsilon = Bkd.transpose() * f.asDiagonal() * Bkd;
    epsilon.diagonal().array() += 1.0;
    SymmetricEigenSystem es = SymmetricEigen(epsilon);
    for (Index i = 0; i < es.values.size(); ++i) {
      es.values(i) = (es.values(i) > 1e-8) ? 1.0 / es.values(i) : 0.0;
    }
    M = es.vectors * es.values.asDiagonal() * es.vectors.transpose();
  }

  double omega_d = 0.0;
  if (has_bse) {
    // direct term of A: Y^Q = X B^Q_cc X^T + Y B^Q_cc Y^T (v x v),
    // Z^P = X^T B^P_vv X + Y^T B^P_vv Y (c x c)
    Eigen::MatrixXd Bvv(vt * vt, naux);
    Eigen::MatrixXd Ymat(vt * vt, naux);
    Eigen::MatrixXd Zmat(ct * ct, naux);
    for (Index P = 0; P < naux; ++P) {
      const auto b = B(P);
      const Eigen::MatrixXd bvv = b.block(v0, v0, vt, vt);
      const Eigen::MatrixXd bcc = b.block(c0, c0, ct, ct);
      Eigen::MatrixXd Yq = Xvc * bcc * Xvc.transpose();
      Eigen::MatrixXd Zc = Xvc.transpose() * bvv * Xvc;
      if (full) {
        Yq += Yvc * bcc * Yvc.transpose();
        Zc += Yvc.transpose() * bvv * Yvc;
      }
      Bvv.col(P) = Eigen::Map<const Eigen::VectorXd>(bvv.data(), vt * vt);
      Ymat.col(P) = Eigen::Map<const Eigen::VectorXd>(Yq.data(), vt * vt);
      Zmat.col(P) = Eigen::Map<const Eigen::VectorXd>(Zc.data(), ct * ct);
    }
    Eigen::MatrixXd GammaW = Bvv.transpose() * Ymat;  // G_PQ = B^P . Y^Q
    {
      const Eigen::MatrixXd MY = Ymat * M;
      const Eigen::MatrixXd MZ = Zmat * M;
      for (Index P = 0; P < naux; ++P) {
        g(P).block(v0, v0, vt, vt) -=
            Eigen::Map<const Eigen::MatrixXd>(MY.col(P).data(), vt, vt);
        g(P).block(c0, c0, ct, ct) -=
            Eigen::Map<const Eigen::MatrixXd>(MZ.col(P).data(), ct, ct);
      }
    }
    // direct term of B (full BSE): 2 X Hd2 Y with
    // Hd2(v1c1, v2c2) = -B_{v1c2}^T M B_{v2c1}, i.e.
    //   -2 sum_PQ M_PQ B^P_vc . T^Q,  T^Q = X (B^Q_vc)^T Y  (v x c)
    // and dT^Q/dB^Q gives T'^P = Y (B^P_vc)^T X.
    if (full) {
      Eigen::MatrixXd Bvc(vt * ct, naux);
      Eigen::MatrixXd Tmat(vt * ct, naux);
      Eigen::MatrixXd Tpmat(vt * ct, naux);
      for (Index P = 0; P < naux; ++P) {
        const Eigen::MatrixXd bvc = B(P).block(v0, c0, vt, ct);
        const Eigen::MatrixXd T = Xvc * bvc.transpose() * Yvc;
        const Eigen::MatrixXd Tp = Yvc * bvc.transpose() * Xvc;
        Bvc.col(P) = Eigen::Map<const Eigen::VectorXd>(bvc.data(), vt * ct);
        Tmat.col(P) = Eigen::Map<const Eigen::VectorXd>(T.data(), vt * ct);
        Tpmat.col(P) = Eigen::Map<const Eigen::VectorXd>(Tp.data(), vt * ct);
      }
      GammaW += 2.0 * Bvc.transpose() * Tmat;
      const Eigen::MatrixXd MT = (Tmat + Tpmat) * M;
      for (Index P = 0; P < naux; ++P) {
        g(P).block(v0, c0, vt, ct) -=
            2.0 * Eigen::Map<const Eigen::MatrixXd>(MT.col(P).data(), vt, ct);
      }
    }
    omega_d = -(M.cwiseProduct(GammaW)).sum();
    GammaW = 0.5 * (GammaW + GammaW.transpose()).eval();
    // screening response: dOmega = Tr(Gbar d eps), Gbar = M GammaW M
    if (!tddft) {
      const Eigen::MatrixXd Gbar = M * GammaW * M;
      const Eigen::MatrixXd GB = Bkd * Gbar;  // (kd x P)
      for (Index P = 0; P < naux; ++P) {
        for (Index d = 0; d < nd; ++d) {
          g(P).block(k0, c0 + d, nk, 1) +=
              2.0 *
              f.segment(nk * d, nk).cwiseProduct(GB.col(P).segment(nk * d, nk));
        }
      }
      const Eigen::VectorXd bGb = Bkd.cwiseProduct(GB).rowwise().sum();
      for (Index d = 0; d < nd; ++d) {
        for (Index k = 0; k < nk; ++k) {
          const double t = fprime(k + nk * d) * bGb(k + nk * d);
          w(c0 + d) += t;
          w(k0 + k) -= t;
        }
      }
    }
  }

  // TDDFT: the xc kernel in A and B, Omega_xc = (X+Y)^T F (X+Y) with
  // F = (vc| f_aa + s f_ab |v'c') at the spin densities D0/2 (s = +1
  // singlets, -1 triplets), evaluated as <T, G_a> with the transition
  // density T = sym(C_v (X+Y) C_c^T) and G_s the kernel applied to (T, sT).
  // Its derivative has an orbital part, 2 <G_a, dT> (Qxc, added to Q), and
  // a part through D0 in the kernel, 1/4 Tr((K_a + K_b) dD0) with
  // K_s = d/dt G_s at the spin densities D0/2 + t (T, sT) (third functional
  // derivative, by central differences), which enters the Z-vector source
  // like the response of the v_xc expectation values (Kxc, MO).
  double omega_xc = 0.0;
  Eigen::MatrixXd Qxc;
  Eigen::MatrixXd Kxc;
  if (tddft && has_bse) {
    const Eigen::MatrixXd Cv = C.middleCols(in.vmin, vt);
    const Eigen::MatrixXd Cc = C.middleCols(homo + 1, ct);
    const Eigen::MatrixXd XpYvc = Xvc + Yvc;
    const Eigen::MatrixXd half = Cv * XpYvc * Cc.transpose();
    const Eigen::MatrixXd T = 0.5 * (half + half.transpose());
    const double sgn = in.singlet ? 1.0 : -1.0;
    const Eigen::MatrixXd Ph = 0.5 * D0;
    auto kernel_on_T = [&](double t) {
      const Vxc_Potential<Vxc_Grid>::FXCKernelSpin k =
          vxc.PrepareFXCSpin(Ph + t * T, Ph + (sgn * t) * T);
      return vxc.ApplyFXCSpin(k, {{T, Eigen::MatrixXd(sgn * T)}})[0];
    };
    const std::array<Eigen::MatrixXd, 2> G = kernel_on_T(0.0);
    omega_xc = T.cwiseProduct(G[0]).sum();
    Qxc = Eigen::MatrixXd::Zero(nmo, nmo);
    const Eigen::MatrixXd CG = C.transpose() * G[0];
    Qxc.middleCols(in.vmin, vt) = 2.0 * CG * Cc * XpYvc.transpose();
    Qxc.middleCols(homo + 1, ct) = 2.0 * CG * Cv * XpYvc;
    const double h = 1e-4;
    const std::array<Eigen::MatrixXd, 2> Gp = kernel_on_T(h);
    const std::array<Eigen::MatrixXd, 2> Gm = kernel_on_T(-h);
    const Eigen::MatrixXd Ksum = (Gp[0] + Gp[1] - Gm[0] - Gm[1]) / (2.0 * h);
    Kxc = C.transpose() * Ksum * C;
    Qxc /= norm;
    Kxc /= norm;
  }

  phase("BSE energy and partial derivatives");
  // normalization of the full BSE (1 for TDA and normalized vectors)
  gmat /= norm;
  if (zx.size() > 0) {
    zx /= std::sqrt(norm);  // enters quadratically below
  }
  w /= norm;
  wA /= norm;
  BSEGradientResult result;
  result.omega = (omega_qp + omega_x + omega_d + omega_xc) / norm;

  // u_p: coefficients of sum_p u_p <p|V_xc|p> in the energy (QP response)
  Eigen::VectorXd u = Eigen::VectorXd::Zero(nmo);
  // Screened route with QP response: the static self-energies are not
  // functions of the dressed integrals. (1 - a_x) Sigma_x is with the bare
  // v, Sigma_reac (static COH+SEX of v_reac, GW::CalculateGWPerturbation)
  // with v_reac = V^-1 B_env V^-1 between the fit functions. In bare
  // B = J L (= dressed B S^-1) they are
  //   Sigma_x,p = -sum_k B_pk B_pk^T,  Sigma_reac,p = 1/2 sum_n s_n B_pn R
  //   B_pn^T (s_n = -1 occupied, +1 virtual, RPA window),
  // so their derivatives are kept apart from g: gstat (d/dB at fixed L and
  // R, per QP level nr x Naux) and the kernel weights Yv = sum c B^T B of
  // the bare v and Yr of R. Downstream turns them into J coefficients
  // (gstat L), the metric term -Tr(L (Yv + R Yr + Yr R) L dV) and the
  // environment term Tr(L Yr L dB_env).
  std::vector<Eigen::MatrixXd> gstat;
  Eigen::MatrixXd Yv;
  Eigen::MatrixXd Yr;
  auto reset_static = [&]() {
    gstat.clear();
    Yv.resize(0, 0);
    Yr.resize(0, 0);
  };

  // ---- from the partial derivatives g, w, u of one target to its gradient
  // relaxed difference densities of the targets (AO, both spins), filled
  // by downstream next to the gradients
  std::vector<Eigen::MatrixXd> relaxed_densities;
  // gradients with respect to the external sites (setExternalcharges)
  std::vector<Eigen::MatrixXd> site_gradients;
  auto downstream = [&](bool last) -> Eigen::MatrixXd {
    // ---- integral part of sum g . dB
    // metric term first (needs g and B), then B is released (after the last
    // target) and g becomes
    // gL (column R: sum_P L_RP g^P) in place; the integral derivatives and
    // the orbital part Q (with s^R = gL^R + gL^R^T) both use gL
    Eigen::MatrixXd grad;
    if (in.density_only) {
      if (last) {
        Bmat.resize(0, 0);
      }
    } else {
      Eigen::MatrixXd G = gmat.transpose() * Bmat;
      if (last) {
        Bmat.resize(0, 0);
      }
      G = (0.5 * (G + G.transpose())).eval();
      if (screened) {
        // dOmega = Tr(Gamma du), Gamma = 1/2 K^-T G K^-1, with
        // du = -V^-1 dV V^-1 (1 + B_env V^-1) - V^-1 B_env V^-1 dV V^-1
        //      + V^-1 dB_env V^-1; Z = V^-1 Gamma V^-1
        const Eigen::MatrixXd Vinv = L * L;
        const Eigen::MatrixXd Gamma = 0.5 * Kfit_inv.transpose() * G * Kfit_inv;
        const Eigen::MatrixXd Z = Vinv * Gamma * Vinv;
        const Eigen::MatrixXd ZBV = Z * Benv * Vinv;
        grad = -ContractCoulombMetricDerivatives(auxbasis_,
                                                 Z + ZBV + ZBV.transpose());
        // the environment term is linear in its weight: one call for the
        // dressed integrals and Sigma_reac together
        Eigen::MatrixXd Zenv = Z;
        if (Yv.size() > 0) {
          const Eigen::MatrixXd Mv = L * (Yv + Rfit * Yr + Yr * Rfit) * L;
          grad -= ContractCoulombMetricDerivatives(
              auxbasis_, Eigen::MatrixXd(0.5 * (Mv + Mv.transpose())));
          Zenv += L * Yr * L;
        }
        grad += EnvironmentScreening::KernelGradient(
            auxbasis_, screening_env_,
            Eigen::MatrixXd(0.5 * (Zenv + Zenv.transpose())));
        if (zx.size() > 0) {
          // bare exchange: 2 kappa x_J^T dV^-1 x_J = -2 kappa Tr(zx zx^T dV)
          grad -= ContractCoulombMetricDerivatives(
              auxbasis_, Eigen::MatrixXd(2.0 * kappa * zx * zx.transpose()));
        }
      } else {
        // the same for K = L: -Tr(Z dV), Z = 1/2 L G L
        grad = -0.5 * ContractCoulombMetricDerivatives(auxbasis_, L * G * L);
      }
    }
    // g K^T (= g L without screening): the coefficients of the raw
    // three-centre integrals J in B = J K
    RightMultiplyInPlace(gmat, Eigen::MatrixXd(Kfit.transpose()));
    // static self-energies of the screened route: J coefficients gstat L
    for (std::size_t p = 0; p < gstat.size(); ++p) {
      if (gstat[p].size() == 0) {
        continue;
      }
      const Eigen::MatrixXd gJ = gstat[p] * L;
      for (Index n = 0; n < gJ.rows(); ++n) {
        gmat.row((in.qpmin - lo + Index(p)) + nw * (k0 + n)) += gJ.row(n);
      }
    }
    reset_static();
    if (zx.size() > 0) {
      // bare exchange: J coefficients 4 kappa zx XpY on the (v, c) block
      // (zx carries 1/sqrt(norm), XpY the other one)
      const Eigen::RowVectorXd zrow =
          (4.0 * kappa / std::sqrt(norm)) * zx.transpose();
      for (Index c = 0; c < ct; ++c) {
        for (Index v = 0; v < vt; ++v) {
          gmat.row((v0 + v) + nw * (c0 + c)) += XpY(v, c) * zrow;
        }
      }
    }
    const Eigen::MatrixXd& gL = gmat;
    if (!in.density_only) {
      grad += ContractThreeCenterDerivatives(
          auxbasis_, dftbasis_,
          [&gL, &Cw, nw](Index R, Eigen::MatrixXd& Gamma) {
            Gamma = Cw * (Eigen::Map<const Eigen::MatrixXd>(gL.col(R).data(),
                                                            nw, nw) *
                          Cw.transpose());
          });
    }

    phase("integral derivatives of B");
    // ---- orbital part: Q_rp = sum_{P,q} B^P_rq s^P_qp, s^P = g^P + g^P^T,
    // for all r (all MOs), p in the window
    Eigen::MatrixXd Q = Eigen::MatrixXd::Zero(nmo, nmo);
    {
      Eigen::MatrixXd Qw = Eigen::MatrixXd::Zero(nmo, nw);
      ForEachThreeCenterIntegral(
          auxbasis_, dftbasis_, [&](Index R, const Eigen::MatrixXd& I) {
            const Eigen::Map<const Eigen::MatrixXd> gLR(gL.col(R).data(), nw,
                                                        nw);
            const Eigen::MatrixXd sLR = gLR + gLR.transpose();
            const Eigen::MatrixXd t = C.transpose() * (I * (Cw * sLR));
#pragma omp critical(bsegradient_Q)
            {
              Qw += t;
            }
          });
      Q.middleCols(lo, nw) = Qw;
    }
    if (Qxc.size() > 0) {
      Q += Qxc;  // TDDFT: orbital part of the xc-kernel term
    }
    gmat.resize(0, 0);
    // v_xc expectation values (QP response): orbital part 2 u_p Vxc_rp
    const bool has_u = u.cwiseAbs().maxCoeff() > 0.0;
    if (has_u) {
      const Eigen::MatrixXd Vxc_mo =
          C.transpose() * vxc.IntegrateVXC(D0).matrix() * C;
      Q += 2.0 * Vxc_mo * u.asDiagonal();
    }
    Eigen::VectorXd wfull = Eigen::VectorXd::Zero(nmo);
    wfull.segment(lo, nw) = w;

    phase("orbital part Q");
    // ---- D, Theta (same-space blocks and diagonal)
    const double kDegenerate = 1e-8;
    Eigen::MatrixXd Dmo = Eigen::MatrixXd::Zero(nmo, nmo);
    Eigen::MatrixXd Wmo = Eigen::MatrixXd::Zero(nmo, nmo);
    auto same_space = [&](Index first, Index n) {
      for (Index r = first; r < first + n; ++r) {
        for (Index p = first; p < first + n; ++p) {
          if (r == p) {
            Dmo(p, p) = wfull(p);
            Wmo(p, p) = 0.5 * Q(p, p) + wfull(p) * eps(p);
            continue;
          }
          const double de = eps(p) - eps(r);
          if (std::abs(de) < kDegenerate) {
            Wmo(r, p) = 0.25 * (Q(r, p) + Q(p, r));
            continue;
          }
          Dmo(r, p) = (Q(r, p) - Q(p, r)) / (2.0 * de);
          Wmo(r, p) = (Q(r, p) * eps(p) - Q(p, r) * eps(r)) / (2.0 * de);
        }
      }
    };
    same_space(0, nocc);
    same_space(nocc, nvirt);

    // closed-shell Fock response G[X] (MO in, MO out) to a symmetric MO
    // density change X
    auto fock_response = [&](const Eigen::MatrixXd& Xmo) {
      const Eigen::MatrixXd Xao = C * Xmo * C.transpose();
      Eigen::MatrixXd G = vxc.IntegrateFXC(D0, {Xao})[0];
      G += ERIs_.CalculateERIs_3c(Xao);
      if (ScaHFX_ > 0) {
        G += 0.5 * ScaHFX_ * ERIs_.CalculateEXX_3c(Eigen::MatrixXd(0, 0), Xao);
      }
      if (env_response) {
        G += env_kernel(Xao);
      }
      return Eigen::MatrixXd(C.transpose() * G * C);
    };

    // XC-kernel response alone (the v_xc expectation values), MO in and out
    Eigen::MatrixXd Gu;
    if (has_u) {
      const Eigen::MatrixXd Uao = C * u.asDiagonal() * C.transpose();
      Gu = C.transpose() * vxc.IntegrateFXC(D0, {Uao})[0] * C;
    }

    phase("Fock responses");
    // ---- Z-vector: (A + B) Z = L
    Eigen::MatrixXd Zvo;
    {
      const Eigen::MatrixXd GD = fock_response(Dmo);
      Eigen::MatrixXd Lvo = Q.block(nocc, 0, nvirt, nocc) -
                            Q.block(0, nocc, nocc, nvirt).transpose() +
                            4.0 * GD.block(nocc, 0, nvirt, nocc);
      if (has_u) {
        Lvo += 4.0 * Gu.block(nocc, 0, nvirt, nocc);
      }
      if (Kxc.size() > 0) {
        // TDDFT: the kernel's dependence on D0, dD0_ai = dD0_ia = 2 U_ai
        Lvo += Kxc.block(nocc, 0, nvirt, nocc);
      }
      // StaticResponse solves (A + B) U = -C_v^T h C_o
      AOOverlap overlap;
      overlap.Fill(dftbasis_);
      const Eigen::MatrixXd& S = overlap.Matrix();
      Eigen::MatrixXd h = -(S * C_virt * Lvo * C_occ.transpose() * S);
      h = (h + h.transpose()).eval();
      // the gradient error is linear in the Z residual: 1e-6 relative (the
      // default of zvector_tolerance) changed the forces of pyridine + 6 H2O
      // by 1e-8 Ha/Bohr against 1e-8 (three iterations fewer), far below the
      // optimizer thresholds
      std::function<Eigen::MatrixXd(const Eigen::MatrixXd&)> extra;
      if (env_response) {
        extra = env_kernel;
      }
      std::vector<Eigen::MatrixXd> dP =
          StaticResponse(orb, {h}, in.zvector_tolerance, 200, extra);
      Zvo = 0.5 * C_virt.transpose() * S * dP[0] * S * C_occ;
    }

    phase("Z-vector");
    // ---- relaxed density Ptilde and energy-weighted density W
    Eigen::MatrixXd Pmo = Dmo;
    Pmo.block(nocc, 0, nvirt, nocc) = -0.5 * Zvo;
    Pmo.block(0, nocc, nocc, nvirt) = -0.5 * Zvo.transpose();
    {
      const Eigen::MatrixXd GP = fock_response(Pmo);
      Wmo.topLeftCorner(nocc, nocc) += 2.0 * GP.topLeftCorner(nocc, nocc);
      if (has_u) {
        Wmo.topLeftCorner(nocc, nocc) += 2.0 * Gu.topLeftCorner(nocc, nocc);
      }
    }
    for (Index i = 0; i < nocc; ++i) {
      for (Index a = 0; a < nvirt; ++a) {
        const double wai = 0.5 * (Q(i, nocc + a) - Zvo(a, i) * eps(i));
        Wmo(nocc + a, i) = wai;
        Wmo(i, nocc + a) = wai;
      }
    }
    const Eigen::MatrixXd Pao = C * Pmo * C.transpose();
    const Eigen::MatrixXd Wao = C * Wmo * C.transpose();
    relaxed_densities.push_back(Pao);
    if (in.density_only) {
      return grad;
    }

    phase("energy-weighted density");
    // ---- sum Ptilde dF/dR|_D - sum W dS/dR
    grad += ContractAODerivatives(ComputeKineticDerivatives(dftbasis_), Pao);
    grad += ContractAODerivatives(
        ComputeNuclearAttractionDerivatives(dftbasis_, mol), Pao);
    grad -= ContractAODerivatives(ComputeOverlapDerivatives(dftbasis_), Wao);
    // external sites (frozen moments): a one-electron operator, contracted
    // with the relaxed density like the nuclear attraction; the sites get
    // the field of the density change
    {
      Eigen::MatrixXd site_grad;
      grad += ExternalPotentialGradient(mol, Pao, false, site_grad);
      site_gradients.push_back(site_grad);
    }
    // environment converged against the ground state: the dipoles lambda
    // that the relaxed density induces, interacting with the ground-state
    // charges (see env_response above)
    if (env_response) {
      const std::vector<std::unique_ptr<StaticSite>> lambda_sites =
          moment_sites(env_moments(Pao));
      Eigen::MatrixXd unused;
      grad += SitesGradient(mol, D0, true, lambda_sites, unused);
    }
    phase("one-electron and overlap derivatives");
    // RI-J, exact: the Hartree energy is quadratic in the density
    grad += 0.5 * (DFTGradient::RIJGradient(D0 + Pao, auxbasis_, dftbasis_) -
                   DFTGradient::RIJGradient(D0 - Pao, auxbasis_, dftbasis_));
    if (ScaHFX_ > 0) {
      const SymmetricEigenSystem es = SymmetricEigen(Pao);
      const double cutoff = 1e-12 * es.values.cwiseAbs().maxCoeff();
      std::vector<Index> keep;
      for (Index k = 0; k < es.values.size(); ++k) {
        if (std::abs(es.values(k)) > cutoff) {
          keep.push_back(k);
        }
      }
      Eigen::MatrixXd U(es.vectors.rows(), Index(keep.size()));
      Eigen::VectorXd lambda(Index(keep.size()));
      for (Index k = 0; k < Index(keep.size()); ++k) {
        U.col(k) = es.vectors.col(keep[std::size_t(k)]);
        lambda(k) = es.values(keep[std::size_t(k)]);
      }
      grad -= ScaHFX_ * DFTGradient::RIPairGradient(U, lambda, C_occ, auxbasis_,
                                                    dftbasis_);
    }
    phase("RI-J and RI-K");
    // XC: d/dt of the ground-state XC gradient at D0 + t (Ptilde + U), with
    // U = sum_p u_p |p><p| from the v_xc expectation values (analytic, one
    // grid pass)
    {
      const Eigen::MatrixXd Pxc = Pao + C * u.asDiagonal() * C.transpose();
      grad += vxc.GradientResponse(D0, Pxc, mol);
    }
    phase("XC");
    return grad;
  };

  // ---- targets: the BSE excitation energy, or one QP level after the
  // other (g = 0, weight 1 on the level; KS-degenerate levels share the
  // weight, since only the gradient of their mean is defined). The
  // integrals B and the self-energy model are shared.
  std::vector<Eigen::MatrixXd> gradients;
  auto run_targets = [&](const std::function<void()>& qp_response) {
    if (has_bse) {
      qp_response();
      phase("QP-correction response");
      gradients.push_back(downstream(true));
      return;
    }
    for (std::size_t t = 0; t < in.qp_levels.size(); ++t) {
      const Index level = in.qp_levels[t];
      gmat = Eigen::MatrixXd::Zero(nw * nw, naux);
      w.setZero();
      wA.setZero();
      u.setZero();
      reset_static();
      std::vector<Index> partners;
      const Index first = (level <= homo) ? in.vmin : homo + 1;
      const Index last = (level <= homo) ? homo : in.cmax;
      for (Index j = first; j <= last; ++j) {
        if (std::abs(eps(j) - eps(level)) < 1e-6) {
          partners.push_back(j);
        }
      }
      for (Index j : partners) {
        wA(j - lo) = 1.0 / double(partners.size());
      }
      if (partners.size() > 1) {
        XTP_LOG(Log::error, *pLog_)
            << TimeStamp() << " QP level " << level << " is one of "
            << partners.size()
            << " degenerate KS levels: gradient of their mean energy"
            << std::flush;
      }
      qp_response();
      phase("QP-correction response");
      gradients.push_back(downstream(t + 1 == in.qp_levels.size()));
    }
  };

  if (!in.qp_response) {
    // all energies are KS energies plus fixed shifts
    run_targets([&] { w += wA; });
  } else {
    // ---- response of the QP corrections, plasmon-pole model of VOTCA
    // (Sigma_PPM, PPM::PPM_construct_parameters). The QP energies E of
    // qpmin..qpmax solve E_p = eps_p + sigma_p(E_p; R), sigma = (1 - a_x)
    // Sigma_x - v_xc + Sigma_c, with the screening and the poles of G at
    // the RPA energies R: G0W0: R = KS energies plus fixed shifts; evGW:
    // R = E in the QP window and, outside, KS energies plus the
    // out-of-window shift of the corrections E - eps (OutOfWindowShift).
    // With the weights W of dOmega on E, the adjoint (1 - J)^T v = W,
    // J = dsigma/dE (through omega_p = E_p and, for evGW, R), turns
    // W . dE into sum_p v_p (deps_p + dsigma_p|_{omega, R}) plus the
    // explicit dependence of R on eps; G0W0: v_p = Z_p W_p.
    // Sigma_c(omega) = sum_i a_i sum_n (Bt^i_pn)^2 h(omega - e_n +- Omega_i),
    // h(t) = t / (t^2 + eta^2), a_i = w_i Omega_i / 2, Bt = B Phi with
    // eps(0) = Phi diag(lambda) Phi^T, w_i = 1 - 1/lambda_i,
    // Omega_i^2 = -nu^2 (y_i - 1) / (y_i - 1 + w_i), y_i = phi_i^T eps(i nu)^-1
    // phi_i; + for occupied, - for virtual n. The reverse pass goes through
    // all of these down to B and R.
    const Index q0 = in.qpmin - lo;
    const Index nq = in.qpmax - in.qpmin + 1;
    const Index r0 = k0;
    const Index nr = in.rpamax - in.rpamin + 1;
    const Index qr = in.qpmin - in.rpamin;  // QP level p is RPA level qr + p
    const double nu2 = in.ppm_imag * in.ppm_imag;
    const double seta2 = in.sigma_eta * in.sigma_eta;
    const double ax = ScaHFX_;

    using ReversePass =
        std::function<Eigen::VectorXd(const Eigen::VectorXd&, bool)>;
    // the adjoint and the bookkeeping of the energy weights, the same for
    // all self-energy models: dsigma = Sigma_c'(E_p), reverse(v, accumulate)
    // the reverse pass of sum_p v_p sigma_p(omega_p; R) at fixed omega
    // (returns d/dR; with accumulate also adds d/dB, d/deps_p and v_xc),
    // poles (nr x nq): column p the part of d sigma_p/dR through the pole
    // energies of G alone (cheap, preconditioner of the evGW adjoint)
    auto finish = [&](const Eigen::VectorXd& dsigma, const ReversePass& reverse,
                      const Eigen::MatrixXd& poles) {
      // weights of dOmega: wE on the QP energies, wR on the RPA energies
      // (screening of the BSE; BSE levels outside the QP window use R)
      Eigen::VectorXd wR = w.segment(r0, nr);
      w.setZero();
      Eigen::VectorXd wE = wA.segment(q0, nq);
      for (Index j = 0; j < nw; ++j) {
        if (j >= q0 && j < q0 + nq) {
          continue;
        }
        if (j < r0 || j >= r0 + nr) {
          if (wA(j) != 0.0) {
            throw std::runtime_error(
                "BSEExcitationGradient: BSE level outside the RPA window");
          }
          continue;
        }
        wR(j - r0) += wA(j);
      }

      if (!in.qp_selfconsistent) {
        // G0W0: R = eps + fixed shifts
        const Eigen::VectorXd v =
            wE.cwiseQuotient((1.0 - dsigma.array()).matrix());
        const Eigen::VectorXd rho = reverse(v, true);
        w.segment(r0, nr) += wR + rho;
      } else {
        // evGW: Jacobian of the out-of-window RPA energies with respect to
        // the corrections c = E - eps of the QP window (piecewise linear in c)
        OutOfWindowShift shift;
        shift.mode = OutOfWindowShift::Parse(in.out_of_window_shift);
        shift.fit_fraction = in.out_of_window_fit_fraction;
        // R(c, eps): the linear shift also depends on the KS energies (the
        // abscissae of its fit), so both Jacobians are taken
        auto rpa_energies_eps = [&](const Eigen::VectorXd& c,
                                    const Eigen::VectorXd& e) {
          Eigen::VectorXd R = e.segment(in.rpamin, nr);
          R.segment(qr, nq) += c;
          shift.Apply(R, e, in.rpamin, in.rpamax, homo, in.qpmin, in.qpmax);
          return R;
        };
        auto rpa_energies = [&](const Eigen::VectorXd& c) {
          return rpa_energies_eps(c, eps);
        };
        const Eigen::VectorXd c_ref =
            in.qp_energies - eps.segment(in.qpmin, nq);
        const Eigen::VectorXd R_ref = rpa_energies(c_ref);
        result.rpa_rebuild_error =
            (R_ref - in.energies_rpa).cwiseAbs().maxCoeff();
        Eigen::MatrixXd Js = Eigen::MatrixXd::Zero(nr, nq);  // dR/dc
        const double dc = 1e-7;
        for (Index q = 0; q < nq; ++q) {
          Eigen::VectorXd cp = c_ref;
          cp(q) += dc;
          Eigen::VectorXd cm = c_ref;
          cm(q) -= dc;
          Js.col(q) = (rpa_energies(cp) - rpa_energies(cm)) / (2.0 * dc);
        }
        Js.middleRows(qr, nq).setZero();  // inside the window R = E itself
        // W . dE with W_q = wE_q + wR_{window q} + sum_o wR_o Js_oq
        const Eigen::VectorXd Wbar =
            wE + wR.segment(qr, nq) + Js.transpose() * wR;
        // adjoint: v_q (1 - Sigma_c'_q) - rho_q(v) - sum_o rho_o(v) Js_oq =
        // Wbar_q, linear in v. A fixed-point iteration need not converge (it
        // mirrors the evGW iteration, which VOTCA stabilizes by mixing), so
        // GMRES, right-preconditioned with the same operator restricted to
        // the pole energies of G (screening frozen); one reverse pass per
        // iteration. Fallback: the matrix column by column (nq passes).
        const Eigen::VectorXd diag1 = (1.0 - dsigma.array()).matrix();
        auto apply = [&](const Eigen::VectorXd& vin) {
          const Eigen::VectorXd rho = reverse(vin, false);
          return Eigen::VectorXd(vin.cwiseProduct(diag1) - rho.segment(qr, nq) -
                                 Js.transpose() * rho);
        };
        Eigen::MatrixXd Mpre =
            -poles.middleRows(qr, nq) - Js.transpose() * poles;
        Mpre.diagonal() += diag1;
        const Eigen::PartialPivLU<Eigen::MatrixXd> luM(Mpre);
        const double bnorm = Wbar.norm();
        const double tol = 1e-11 * std::max(1.0, bnorm);
        Eigen::VectorXd v = Eigen::VectorXd::Zero(nq);
        Index iterations = 0;
        bool converged = (bnorm == 0.0);
        if (!converged) {
          const Index max_krylov = std::min<Index>(nq, 60);
          Eigen::MatrixXd Vk(nq, max_krylov + 1);
          Eigen::MatrixXd Hk =
              Eigen::MatrixXd::Zero(max_krylov + 1, max_krylov);
          Vk.col(0) = Wbar / bnorm;
          for (Index j = 0; j < max_krylov; ++j) {
            Eigen::VectorXd z = apply(luM.solve(Vk.col(j)));
            for (Index pass = 0; pass < 2; ++pass) {  // Gram-Schmidt, twice
              for (Index i = 0; i <= j; ++i) {
                const double hij = Vk.col(i).dot(z);
                Hk(i, j) += hij;
                z -= hij * Vk.col(i);
              }
            }
            Hk(j + 1, j) = z.norm();
            iterations = j + 1;
            // least squares min |bnorm e1 - H y|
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
              << TimeStamp() << " evGW adjoint: GMRES converged in "
              << iterations << " iterations" << std::flush;
        } else {
          XTP_LOG(Log::error, *pLog_)
              << TimeStamp() << " evGW adjoint: GMRES did not converge in "
              << iterations << " iterations, building the matrix" << std::flush;
          Eigen::MatrixXd A(nq, nq);
          for (Index q = 0; q < nq; ++q) {
            Eigen::VectorXd e = Eigen::VectorXd::Zero(nq);
            e(q) = 1.0;
            A.col(q) = apply(e);
          }
          const Eigen::PartialPivLU<Eigen::MatrixXd> lu(A);
          v = lu.solve(Wbar);
          if ((A * v - Wbar).cwiseAbs().maxCoeff() >
              1e-8 * std::max(1.0, Wbar.cwiseAbs().maxCoeff())) {
            throw std::runtime_error(
                "BSEExcitationGradient: the evGW adjoint equation is "
                "singular");
          }
        }
        const Eigen::VectorXd rho = reverse(v, true);
        // explicit eps dependence of the out-of-window R at fixed E (the dE
        // part is in the adjoint): K_ok = dR_o/deps_k with c = E - eps
        Eigen::VectorXd wRo = wR + rho;
        wRo.segment(qr, nq).setZero();
        Eigen::MatrixXd K = Eigen::MatrixXd::Zero(nr, nr);
        const double de = 1e-7;
        for (Index k = 0; k < nr; ++k) {
          Eigen::VectorXd ep = eps;
          ep(in.rpamin + k) += de;
          Eigen::VectorXd em = eps;
          em(in.rpamin + k) -= de;
          const Eigen::VectorXd cp = in.qp_energies - ep.segment(in.qpmin, nq);
          const Eigen::VectorXd cm = in.qp_energies - em.segment(in.qpmin, nq);
          K.col(k) = (rpa_energies_eps(cp, ep) - rpa_energies_eps(cm, em)) /
                     (2.0 * de);
        }
        w.segment(r0, nr) += K.transpose() * wRo;
      }
    };

    // the static part of sigma_p: (1 - a_x) Sigma_x and, screened,
    // Sigma_reac; Bp = rows of the integrals as stored (dressed if screened)
    auto sigmaStatic = [&](const Eigen::MatrixXd& Bp) {
      if (!screened) {
        return -(1.0 - ax) * Bp.topRows(nk).squaredNorm();
      }
      const Eigen::MatrixXd Bb = Bp * Sinv;
      const Eigen::MatrixXd BR = Bb * Rfit;
      return -(1.0 - ax) * Bb.topRows(nk).squaredNorm() +
             0.5 * (BR.cwiseProduct(Bb).bottomRows(nr - nk).sum() -
                    BR.cwiseProduct(Bb).topRows(nk).sum());
    };
    // screened: weight v on sigma_p into gstat, Yv, Yr (unscreened the
    // Sigma_x term goes into g with the correlation part)
    auto accumulateStatic = [&](Index p, double v, const Eigen::MatrixXd& Bp) {
      if (!screened) {
        return;
      }
      if (gstat.empty()) {
        gstat.assign(std::size_t(nq), Eigen::MatrixXd());
        Yv = Eigen::MatrixXd::Zero(naux, naux);
        Yr = Eigen::MatrixXd::Zero(naux, naux);
      }
      const Eigen::MatrixXd Bb = Bp * Sinv;
      Eigen::VectorXd s = Eigen::VectorXd::Ones(nr);
      s.head(nk).setConstant(-1.0);
      Eigen::MatrixXd gb = (v * s).asDiagonal() * (Bb * Rfit);
      gb.topRows(nk) += (-2.0 * (1.0 - ax) * v) * Bb.topRows(nk);
      if (gstat[std::size_t(p)].size() == 0) {
        gstat[std::size_t(p)] = gb;
      } else {
        gstat[std::size_t(p)] += gb;
      }
      Yv.noalias() +=
          (-(1.0 - ax) * v) * Bb.topRows(nk).transpose() * Bb.topRows(nk);
      Yr.noalias() += Bb.transpose() * ((0.5 * v) * s).asDiagonal() * Bb;
    };

    // reaction_shift_in_g (G0W0, screened): the poles of G sit at
    // R + s, s_n = Sigma_reac of the QP level shift_src(n) (the level itself
    // in the QP window, outside the nearest window level of its kind, -1:
    // none), as GW::ShiftPolesOfG sets them. s depends on the geometry
    // through Sigma_reac: the weight of dsigma/dR through the poles goes to
    // the Sigma_reac of the source levels (accumulateReac).
    const bool shift_g =
        in.reaction_shift_in_g && screened && !in.qp_selfconsistent;
    auto gatherRows = [&](Index p) {
      Eigen::MatrixXd Bp(nr, naux);
      for (Index n = 0; n < nr; ++n) {
        Bp.row(n) = Bmat.row((q0 + p) + nw * (r0 + n));
      }
      return Bp;
    };
    std::vector<Index> shift_src(std::size_t(nr), -1);
    Eigen::VectorXd gshift = Eigen::VectorXd::Zero(nr);
    if (shift_g) {
      Eigen::VectorXd sreac(nq);
      for (Index p = 0; p < nq; ++p) {
        const Eigen::MatrixXd Bb = gatherRows(p) * Sinv;
        const Eigen::MatrixXd BR = Bb * Rfit;
        sreac(p) = 0.5 * (BR.cwiseProduct(Bb).bottomRows(nr - nk).sum() -
                          BR.cwiseProduct(Bb).topRows(nk).sum());
      }
      for (Index n = 0; n < nr; ++n) {
        const Index level = in.rpamin + n;
        Index q = level - in.qpmin;
        if (q < 0 || q >= nq) {
          const bool occupied = level <= homo;
          const Index first =
              occupied ? in.qpmin : std::max(in.qpmin, homo + 1);
          const Index last = occupied ? std::min(in.qpmax, homo) : in.qpmax;
          if (first > last) {
            continue;
          }
          q = std::clamp(level, first, last) - in.qpmin;
        }
        shift_src[std::size_t(n)] = q;
        gshift(n) = sreac(q);
      }
    }
    // weight v on the Sigma_reac part of sigma_p alone (no Sigma_x)
    auto accumulateReac = [&](Index p, double v, const Eigen::MatrixXd& Bp) {
      if (gstat.empty()) {
        gstat.assign(std::size_t(nq), Eigen::MatrixXd());
        Yv = Eigen::MatrixXd::Zero(naux, naux);
        Yr = Eigen::MatrixXd::Zero(naux, naux);
      }
      const Eigen::MatrixXd Bb = Bp * Sinv;
      Eigen::VectorXd s = Eigen::VectorXd::Ones(nr);
      s.head(nk).setConstant(-1.0);
      const Eigen::MatrixXd gb = (v * s).asDiagonal() * (Bb * Rfit);
      if (gstat[std::size_t(p)].size() == 0) {
        gstat[std::size_t(p)] = gb;
      } else {
        gstat[std::size_t(p)] += gb;
      }
      Yr.noalias() += Bb.transpose() * ((0.5 * v) * s).asDiagonal() * Bb;
    };
    // d/dR through the poles (rho_pole, RPA window) -> Sigma_reac of the
    // source levels
    auto chainShift = [&](const Eigen::VectorXd& rho_pole) {
      Eigen::VectorXd uq = Eigen::VectorXd::Zero(nq);
      for (Index n = 0; n < nr; ++n) {
        if (shift_src[std::size_t(n)] >= 0) {
          uq(shift_src[std::size_t(n)]) += rho_pole(n);
        }
      }
      for (Index q = 0; q < nq; ++q) {
        if (uq(q) != 0.0) {
          accumulateReac(q, uq(q), gatherRows(q));
        }
      }
    };

    if (in.sigma_integrator == "ppm") {

      const SymmetricEigenSystem es0 = SymmetricEigen(epsilon);
      const Eigen::MatrixXd& Phi = es0.vectors;
      const Eigen::VectorXd& lam = es0.values;
      Eigen::VectorXd fi(nk * nd);
      Eigen::VectorXd fiprime(nk * nd);
      for (Index d = 0; d < nd; ++d) {
        for (Index k = 0; k < nk; ++k) {
          const double Delta = eP(c0 + d) - eP(k0 + k);
          const double den = Delta * Delta + nu2;
          fi(k + nk * d) = 4.0 * Delta / den;
          fiprime(k + nk * d) = 4.0 * (nu2 - Delta * Delta) / (den * den);
        }
      }
      Eigen::MatrixXd epsi = Bkd.transpose() * fi.asDiagonal() * Bkd;
      epsi.diagonal().array() += 1.0;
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
      const Eigen::VectorXd epole = eP.segment(r0, nr) + gshift;
      Eigen::VectorXd s_n = -Eigen::VectorXd::Ones(nr);
      s_n.head(nk).setOnes();

      const Eigen::MatrixXd Vxc_mo =
          C.transpose() * vxc.IntegrateVXC(D0).matrix() * C;

      // per QP level: B_pn (rows of B), Bt = B_p Phi (stored, nr x Naux per
      // level), pole factors h, h' (recomputed when needed), Sigma_c'(E_p)
      auto gatherB = [&](Index p) {
        Eigen::MatrixXd Bp(nr, naux);
        for (Index n = 0; n < nr; ++n) {
          Bp.row(n) = Bmat.row((q0 + p) + nw * (r0 + n));
        }
        return Bp;
      };
      auto poleFactors = [&](Index p, Eigen::ArrayXXd& H, Eigen::ArrayXXd& Hp) {
        const double omega_p = in.qp_energies(p);
        H.resize(nr, naux);
        Hp.resize(nr, naux);
        for (Index i = 0; i < naux; ++i) {
          for (Index n = 0; n < nr; ++n) {
            const double t = omega_p - epole(n) + s_n(n) * Om(i);
            const double den = t * t + seta2;
            H(n, i) = t / den;
            Hp(n, i) = (seta2 - t * t) / (den * den);
          }
        }
      };
      std::vector<Eigen::MatrixXd> Bts(static_cast<std::size_t>(nq));
      Eigen::VectorXd dsigma(nq);
      Eigen::MatrixXd poles(nr, nq);
      for (Index p = 0; p < nq; ++p) {
        const Index pabs = in.qpmin + p;
        const double omega_p = in.qp_energies(p);
        const Eigen::MatrixXd Bp = gatherB(p);
        Bts[std::size_t(p)] = Bp * Phi;
        Eigen::ArrayXXd H, Hp;
        poleFactors(p, H, Hp);
        const Eigen::ArrayXXd aBt2 =
            Bts[std::size_t(p)].array().square().rowwise() *
            a.transpose().array();
        const double sigma_c = (aBt2 * H).sum();
        dsigma(p) = (aBt2 * Hp).sum();
        poles.col(p) = -(aBt2 * Hp).rowwise().sum().matrix();
        const double e_rebuilt =
            eps(pabs) + sigmaStatic(Bp) - Vxc_mo(pabs, pabs) + sigma_c;
        result.qp_rebuild_error =
            std::max(result.qp_rebuild_error, std::abs(e_rebuilt - omega_p));
      }

      // reverse pass of sum_p v_p sigma_p(omega_p; R) at fixed omega: returns
      // its derivative with respect to R (rho, RPA window); with accumulate,
      // also adds the derivatives with respect to B (g), eps_p and v_xc
      auto reverse = [&](const Eigen::VectorXd& vq, bool accumulate) {
        Eigen::VectorXd rho = Eigen::VectorXd::Zero(nr);
        Eigen::VectorXd rho_pole = Eigen::VectorXd::Zero(nr);
        Eigen::VectorXd gOm = Eigen::VectorXd::Zero(naux);
        Eigen::VectorXd gw = Eigen::VectorXd::Zero(naux);
        Eigen::MatrixXd GPhi = Eigen::MatrixXd::Zero(naux, naux);
        for (Index p = 0; p < nq; ++p) {
          const double v = vq(p);
          if (v == 0.0) {
            continue;
          }
          const Eigen::MatrixXd Bp = gatherB(p);
          const Eigen::MatrixXd& Bt = Bts[std::size_t(p)];
          Eigen::ArrayXXd H, Hp;
          poleFactors(p, H, Hp);
          const Eigen::ArrayXXd Bt2 = Bt.array().square();
          const Eigen::ArrayXXd aBt2 = Bt2.rowwise() * a.transpose().array();
          const Eigen::ArrayXXd BtH = Bt.array() * H;
          const Eigen::MatrixXd GBt =
              (2.0 * v) * (BtH.rowwise() * a.transpose().array()).matrix();
          if (accumulate) {
            w(q0 + p) += v;        // eps_p
            u(in.qpmin + p) -= v;  // -v_xc
            accumulateStatic(p, v, Bp);
            const Eigen::MatrixXd gBp = GBt * Phi.transpose();
            for (Index n = 0; n < nr; ++n) {
              for (Index P = 0; P < naux; ++P) {
                double gpn = gBp(n, P);
                if (n < nk && !screened) {
                  // Sigma_x: -(1 - a_x) sum_{i occ} (B_pi)^2
                  gpn += -2.0 * (1.0 - ax) * v * Bp(n, P);
                }
                g(P)(q0 + p, r0 + n) += gpn;
              }
            }
          }
          GPhi.noalias() += Bp.transpose() * GBt;
          rho += v * poles.col(p);
          if (accumulate && shift_g) {
            rho_pole += v * poles.col(p);
          }
          for (Index i = 0; i < naux; ++i) {
            if (wppm(i) == 0.0) {
              continue;
            }
            double sH = 0.0;
            double sHp = 0.0;
            for (Index n = 0; n < nr; ++n) {
              sH += Bt2(n, i) * H(n, i);
              sHp += Bt2(n, i) * s_n(n) * Hp(n, i);
            }
            gOm(i) += v * (0.5 * wppm(i) * sH + a(i) * sHp);
            gw(i) += v * 0.5 * Om(i) * sH;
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
        // eps = 1 + sum_kd f(Delta_kd) b b^T for both frequencies
        const Eigen::MatrixXd GB0 = Bkd * Geps0;
        const Eigen::MatrixXd GBi = Bkd * Gepsi;
        if (accumulate) {
          for (Index P = 0; P < naux; ++P) {
            for (Index d = 0; d < nd; ++d) {
              g(P).block(k0, c0 + d, nk, 1) +=
                  2.0 * (f.segment(nk * d, nk)
                             .cwiseProduct(GB0.col(P).segment(nk * d, nk)) +
                         fi.segment(nk * d, nk)
                             .cwiseProduct(GBi.col(P).segment(nk * d, nk)));
            }
          }
        }
        const Eigen::VectorXd bGb0 = Bkd.cwiseProduct(GB0).rowwise().sum();
        const Eigen::VectorXd bGbi = Bkd.cwiseProduct(GBi).rowwise().sum();
        for (Index d = 0; d < nd; ++d) {
          for (Index k = 0; k < nk; ++k) {
            const Index kd = k + nk * d;
            const double t = fprime(kd) * bGb0(kd) + fiprime(kd) * bGbi(kd);
            rho(nk + d) += t;
            rho(k) -= t;
          }
        }
        if (accumulate && shift_g) {
          chainShift(rho_pole);
        }
        return rho;
      };

      run_targets([&] { finish(dsigma, reverse, poles); });
    } else if (in.sigma_integrator == "exact") {
      // Sigma_c of Sigma_Exact: the RPA pair eigenproblem
      // C = Delta^1/2 (Delta + 4 b b^T) Delta^1/2 = F diag(Omega^2) F^T over
      // the RPA transitions (k, d), modes Z_s = sum_kd b_kd (X+Y)_kd,s with
      // (X+Y)_s = Delta^1/2 F_s Omega_s^-1/2, and
      //   Sigma_c(omega) = 2 sum_s sum_n (B_pn . Z_s)^2 h(omega - e_n +-
      //   Omega_s)
      // = 2 sum_n k_n^T phi_n(C) k_n, k_n = (B_pn . b_kd) Delta_kd^1/2,
      // phi_n(lambda) = lambda^-1/2 h(omega - e_n +- lambda^1/2): a matrix
      // function of C, differentiated with the divided differences of
      // phi_n in the eigenbasis of C (Daleckii-Krein).
      const Index S = nk * nd;
      Eigen::VectorXd Delta(S);
      for (Index d = 0; d < nd; ++d) {
        for (Index k = 0; k < nk; ++k) {
          Delta(k + nk * d) = eP(c0 + d) - eP(k0 + k);
        }
      }
      const Eigen::VectorXd sD = Delta.cwiseSqrt();
      Eigen::MatrixXd Cm = 4.0 * Bkd * Bkd.transpose();
      Cm.diagonal() += Delta;
      Cm = (sD.asDiagonal() * Cm * sD.asDiagonal()).eval();
      const SymmetricEigenSystem esC = SymmetricEigen(Cm);
      const Eigen::MatrixXd& F = esC.vectors;
      const Eigen::VectorXd& lamC = esC.values;
      if (lamC.minCoeff() <= 0.0) {
        throw std::runtime_error(
            "BSEExcitationGradient: non-positive RPA eigenvalue");
      }
      const Eigen::ArrayXd OmC = lamC.array().sqrt();
      // 1/(lambda_s - lambda_t), zero for (near) degenerate pairs, which
      // are handled with the derivative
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
      const Eigen::VectorXd epole = eP.segment(r0, nr) + gshift;
      Eigen::ArrayXd s_n = -Eigen::ArrayXd::Ones(nr);
      s_n.head(nk).setOnes();
      const Eigen::MatrixXd Vxc_mo =
          C.transpose() * vxc.IntegrateVXC(D0).matrix() * C;

      // per QP level: a_n = F^T k_n stored (nr x S); B_pn, k_n and the
      // pole terms h, h', phi_n(lambda_s), phi_n'(lambda_s) at omega_p are
      // recomputed when needed
      auto gatherB = [&](Index p) {
        Eigen::MatrixXd Bp(nr, naux);
        for (Index n = 0; n < nr; ++n) {
          Bp.row(n) = Bmat.row((q0 + p) + nw * (r0 + n));
        }
        return Bp;
      };
      struct PoleTerms {
        Eigen::ArrayXXd phi, dphi, hp;
      };
      auto poleTerms = [&](Index p) {
        const double omega_p = in.qp_energies(p);
        PoleTerms pt;
        pt.phi.resize(nr, S);
        pt.dphi.resize(nr, S);
        pt.hp.resize(nr, S);
        for (Index s2 = 0; s2 < S; ++s2) {
          const double om = OmC(s2);
          for (Index n = 0; n < nr; ++n) {
            const double t = omega_p - epole(n) + s_n(n) * om;
            const double den = t * t + seta2;
            const double h = t / den;
            const double hp = (seta2 - t * t) / (den * den);
            pt.phi(n, s2) = h / om;
            pt.hp(n, s2) = hp / om;  // h' / Omega
            pt.dphi(n, s2) =
                -h / (2.0 * om * om * om) + s_n(n) * hp / (2.0 * om * om);
          }
        }
        return pt;
      };
      std::vector<Eigen::MatrixXd> Aps(static_cast<std::size_t>(nq));
      Eigen::VectorXd dsigma(nq);
      Eigen::MatrixXd poles(nr, nq);
      for (Index p = 0; p < nq; ++p) {
        const Index pabs = in.qpmin + p;
        const double omega_p = in.qp_energies(p);
        const Eigen::MatrixXd Bp = gatherB(p);
        Aps[std::size_t(p)] =
            ((Bp * Bkd.transpose()) * sD.asDiagonal()) * F;  // a_n = F^T k_n
        const PoleTerms pt = poleTerms(p);
        const Eigen::ArrayXXd A2 = Aps[std::size_t(p)].array().square();
        const double sigma_c = 2.0 * (A2 * pt.phi).sum();
        dsigma(p) = 2.0 * (A2 * pt.hp).sum();
        poles.col(p) = -2.0 * (A2 * pt.hp).rowwise().sum().matrix();
        const double e_rebuilt =
            eps(pabs) + sigmaStatic(Bp) - Vxc_mo(pabs, pabs) + sigma_c;
        result.qp_rebuild_error =
            std::max(result.qp_rebuild_error, std::abs(e_rebuilt - omega_p));
      }

      auto reverse = [&](const Eigen::VectorXd& vq, bool accumulate) {
        Eigen::VectorXd rho = Eigen::VectorXd::Zero(nr);
        Eigen::VectorXd rho_pole = Eigen::VectorXd::Zero(nr);
        Eigen::MatrixXd Gt = Eigen::MatrixXd::Zero(S, S);     // eigenbasis of C
        Eigen::MatrixXd gB = Eigen::MatrixXd::Zero(S, naux);  // d/db_kd
        Eigen::VectorXd gDelta = Eigen::VectorXd::Zero(S);
        for (Index p = 0; p < nq; ++p) {
          const double v = vq(p);
          if (v == 0.0) {
            continue;
          }
          const Eigen::MatrixXd Bp = gatherB(p);
          const Eigen::MatrixXd Kraw = Bp * Bkd.transpose();  // (n, kd)
          const Eigen::MatrixXd& A = Aps[std::size_t(p)];
          const PoleTerms pt = poleTerms(p);
          const Eigen::ArrayXXd A2 = A.array().square();
          // d/dC through phi_n(C): divided differences in the eigenbasis
          const Eigen::MatrixXd Aphi = (A.array() * pt.phi).matrix();
          Gt.noalias() +=
              (2.0 * v) * ((Aphi.transpose() * A - A.transpose() * Aphi)
                               .cwiseProduct(invdl));
          Gt.diagonal() += (2.0 * v) * (A2 * pt.dphi).colwise().sum().matrix();
          for (const auto& st : degenerate) {
            Gt(st.first, st.second) +=
                2.0 * v *
                (A.col(st.first).array() * A.col(st.second).array() *
                 pt.dphi.col(st.first))
                    .sum();
          }
          // pole energies e_n
          rho += v * poles.col(p);
          if (accumulate && shift_g) {
            rho_pole += v * poles.col(p);
          }
          // k_n = Kraw_n * Delta^1/2, a_n = F^T k_n
          const Eigen::MatrixXd gK =
              ((4.0 * v) * (A.array() * pt.phi)).matrix() * F.transpose();
          gDelta += (gK.array() * Kraw.array())
                        .colwise()
                        .sum()
                        .matrix()
                        .transpose()
                        .cwiseQuotient(2.0 * sD);
          const Eigen::MatrixXd gKraw = gK * sD.asDiagonal();  // d/d(B_pn.b)
          gB.noalias() += gKraw.transpose() * Bp;
          if (accumulate) {
            w(q0 + p) += v;        // eps_p
            u(in.qpmin + p) -= v;  // -v_xc
            accumulateStatic(p, v, Bp);
            const Eigen::MatrixXd gBp = gKraw * Bkd;  // d/dB_pn
            for (Index n = 0; n < nr; ++n) {
              for (Index P = 0; P < naux; ++P) {
                double gpn = gBp(n, P);
                if (n < nk && !screened) {  // Sigma_x
                  gpn += -2.0 * (1.0 - ax) * v * Bp(n, P);
                }
                g(P)(q0 + p, r0 + n) += gpn;
              }
            }
          }
        }
        // C = Delta^1/2 (Delta + 4 b b^T) Delta^1/2
        Eigen::MatrixXd GC = F * Gt * F.transpose();
        GC = (0.5 * (GC + GC.transpose())).eval();
        gDelta += (GC.cwiseProduct(Cm)).rowwise().sum().cwiseQuotient(Delta) +
                  GC.diagonal().cwiseProduct(Delta);
        gB.noalias() += 8.0 * (sD.asDiagonal() * GC * sD.asDiagonal()) * Bkd;
        if (accumulate) {
          for (Index P = 0; P < naux; ++P) {
            for (Index d = 0; d < nd; ++d) {
              g(P).block(k0, c0 + d, nk, 1) += gB.col(P).segment(nk * d, nk);
            }
          }
        }
        for (Index d = 0; d < nd; ++d) {
          for (Index k = 0; k < nk; ++k) {
            const double t = gDelta(k + nk * d);
            rho(nk + d) += t;
            rho(k) -= t;
          }
        }
        if (accumulate && shift_g) {
          chainShift(rho_pole);
        }
        return rho;
      };

      run_targets([&] { finish(dsigma, reverse, poles); });
    } else {
      throw std::runtime_error(
          "BSEExcitationGradient: QP response only for the ppm and exact "
          "self-energies");
    }
  }

  {
    // phases of several targets are added up
    std::vector<std::pair<std::string, double>> summed;
    double total = 0.0;
    for (const auto& pt : phase_times) {
      total += pt.second;
      auto it = std::find_if(
          summed.begin(), summed.end(),
          [&pt](const auto& entry) { return entry.first == pt.first; });
      if (it == summed.end()) {
        summed.push_back(pt);
      } else {
        it->second += pt.second;
      }
    }
    phase_times = summed;
    XTP_LOG(Log::error, *pLog_)
        << TimeStamp() << " BSE gradient timing (s), total " << total
        << std::flush;
    for (const auto& pt : phase_times) {
      XTP_LOG(Log::error, *pLog_)
          << "   " << pt.first << ": " << pt.second << std::flush;
    }
  }
  if (has_bse) {
    result.gradient = gradients[0];
    result.relaxed_density = relaxed_densities[0];
    if (!site_gradients.empty()) {
      result.site_gradient = site_gradients[0];
    }
  } else {
    result.qp_gradients = gradients;
    result.qp_relaxed_densities = relaxed_densities;
    result.qp_site_gradients = site_gradients;
  }
  return result;
}

DFTEngine::BSEGradientInput DFTEngine::BSEGradientInputFromOrbitals(
    const Orbitals& orb, bool singlet, Index index) {
  if (orb.hasBetaMOs()) {
    throw std::runtime_error(
        "BSE gradient: closed-shell (RKS) GW-BSE runs only");
  }
  if (orb.GetFlagUseHqpOffdiag()) {
    throw std::runtime_error(
        "BSE gradient: needs the diagonal QP Hamiltonian "
        "(bse.use_Hqp_offdiag false)");
  }
  if (orb.isQSGW()) {
    throw std::runtime_error("BSE gradient: QSGW is not supported");
  }
  const tools::EigenSystem& es =
      singlet ? orb.BSESinglets() : orb.BSETriplets();
  if (index < 0 || index >= es.eigenvalues().size()) {
    throw std::runtime_error("BSE gradient: state " + std::to_string(index) +
                             " was not computed");
  }
  BSEGradientInput in;
  in.singlet = singlet;
  in.vmin = orb.getBSEvmin();
  in.cmax = orb.getBSEcmax();
  in.rpamin = orb.getRPAmin();
  in.rpamax = orb.getRPAmax();
  in.X = es.eigenvectors().col(index);
  if (!orb.getTDAApprox()) {
    in.Y = es.eigenvectors2().col(index);
  }

  const Eigen::VectorXd& rpa = orb.RPAInputEnergies();
  if (rpa.size() != in.rpamax - in.rpamin + 1) {
    throw std::runtime_error("BSE gradient: no RPA input energies in orb");
  }
  in.energies_rpa = rpa;
  // diagonal of Hqp = V diag(e) V^T (QPdiag), as GWBSE builds it
  const Eigen::MatrixXd& V = orb.QPdiag().eigenvectors();
  const Eigen::VectorXd hqp_diag =
      V.cwiseProduct(V) * orb.QPdiag().eigenvalues();
  const Index qpmin = orb.getGWAmin();
  const Index qpmax = orb.getGWAmax();
  if (hqp_diag.size() != qpmax - qpmin + 1) {
    throw std::runtime_error("BSE gradient: no QP Hamiltonian in orb");
  }
  in.energies_bse.resize(in.cmax - in.vmin + 1);
  for (Index p = in.vmin; p <= in.cmax; ++p) {
    in.energies_bse(p - in.vmin) =
        (p >= qpmin && p <= qpmax) ? hqp_diag(p - qpmin) : rpa(p - in.rpamin);
  }
  return in;
}

DFTEngine::BSEGradientInput DFTEngine::QPGradientInputFromOrbitals(
    const Orbitals& orb, const std::vector<Index>& levels) {
  if (orb.hasBetaMOs()) {
    throw std::runtime_error("QP gradient: closed-shell (RKS) GW runs only");
  }
  if (orb.isQSGW()) {
    throw std::runtime_error("QP gradient: QSGW is not supported");
  }
  BSEGradientInput in;
  in.rpamin = orb.getRPAmin();
  in.rpamax = orb.getRPAmax();
  // no BSE: the window is that of the screening
  in.vmin = in.rpamin;
  in.cmax = in.rpamax;
  const Eigen::VectorXd& rpa = orb.RPAInputEnergies();
  if (rpa.size() != in.rpamax - in.rpamin + 1) {
    throw std::runtime_error("QP gradient: no RPA input energies in orb");
  }
  in.energies_rpa = rpa;
  const Index qpmin = orb.getGWAmin();
  const Index qpmax = orb.getGWAmax();
  const Eigen::VectorXd& qp = orb.QPpertEnergies();
  if (qp.size() != qpmax - qpmin + 1) {
    throw std::runtime_error("QP gradient: no QP energies in orb");
  }
  in.energies_bse = rpa;
  in.energies_bse.segment(qpmin - in.rpamin, qp.size()) = qp;
  if (levels.empty()) {
    throw std::runtime_error("QP gradient: no levels");
  }
  for (Index level : levels) {
    if (level < qpmin || level > qpmax) {
      throw std::runtime_error("QP gradient: level " + std::to_string(level) +
                               " is outside the QP window " +
                               std::to_string(qpmin) + ":" +
                               std::to_string(qpmax));
    }
  }
  in.qp_levels = levels;
  return in;
}

bool DFTEngine::ConfigureQPResponse(BSEGradientInput& input,
                                    const Orbitals& orb,
                                    const tools::Property& gwbse, Logger* log) {
  const std::string mode = gwbse.get("gw.mode").as<std::string>();
  const std::string integrator =
      gwbse.get("gw.sigma_integrator").as<std::string>();
  if (!(mode == "G0W0" || mode == "evGW") ||
      !(integrator == "ppm" || integrator == "exact")) {
    return false;
  }
  input.reaction_shift_in_g =
      mode == "G0W0" && gwbse.ifExistsReturnElseReturnDefault<bool>(
                            "gw.reaction_shift_in_g", true);
  input.qp_response = true;
  input.sigma_integrator = integrator;
  input.qp_selfconsistent = (mode == "evGW");
  if (input.qp_selfconsistent) {
    input.out_of_window_shift =
        gwbse.get("gw.out_of_window_shift").as<std::string>();
    if (log != nullptr && input.out_of_window_shift == "max" &&
        (orb.getGWAmax() < orb.getRPAmax() ||
         orb.getGWAmin() > orb.getRPAmin())) {
      // max of the window corrections: the energy has kinks where the
      // level with the largest correction changes; the gradients are those
      // of the branch at the geometry, and optimizations can stall at such
      // a kink (formaldehyde S1, PBE0/def2-TZVPP)
      XTP_LOG(Log::error, *log)
          << TimeStamp()
          << " WARNING: evGW with gw.out_of_window_shift max: the energy "
             "is not differentiable where the level with the largest "
             "correction changes; use nearest for geometry optimizations"
          << std::flush;
    }
    input.out_of_window_fit_fraction =
        gwbse.get("gw.out_of_window_fit_fraction").as<double>();
  }
  input.qpmin = orb.getGWAmin();
  input.qpmax = orb.getGWAmax();
  input.qp_energies = orb.QPpertEnergies();
  input.sigma_eta = gwbse.get("gw.eta").as<double>();
  return true;
}

Eigen::MatrixXd DFTEngine::RelaxedDensityMatrix(const Orbitals& orb,
                                                const QMState& state,
                                                const tools::Property& gwbse,
                                                bool qp_response) {
  if (orb.getCalculationType() != "NoEmbedding") {
    throw std::runtime_error(
        "RelaxedDensityMatrix: not for truncated or embedded (PbE) bases");
  }
  const QMStateType type = state.Type();
  if (type == QMStateType::ExcitonUKS || type == QMStateType::PQPstateAlpha ||
      type == QMStateType::PQPstateBeta) {
    // UKS: an exciton or a perturbative QP level of one spin
    const bool exciton = (type == QMStateType::ExcitonUKS);
    const Index spin = (type == QMStateType::PQPstateBeta) ? 1 : 0;
    BSEGradientInputUKS uin =
        exciton ? BSEGradientInputUKSFromOrbitals(orb, state.StateIdx())
                : QPGradientInputUKSFromOrbitals(orb, state.StateIdx(), spin);
    const bool response =
        qp_response && ConfigureQPResponseUKS(uin, orb, gwbse, pLog_);
    if (pLog_ != nullptr) {
      XTP_LOG(Log::error, *pLog_)
          << TimeStamp() << " Relaxed density of " << state.ToString()
          << (response ? " (UKS: orbital and QP-correction response)"
                       : " (UKS: orbital response, fixed QP corrections)")
          << std::flush;
    }
    const BSEGradientResultUKS res = BSEExcitationRelaxedDensityUKS(orb, uin);
    if (exciton) {
      const double omega = orb.BSEUKS().eigenvalues()(state.StateIdx());
      if (std::abs(res.omega - omega) > 1e-4) {
        throw std::runtime_error(
            "RelaxedDensityMatrix: the UKS excitation energy rebuilt from "
            "the orb data (" +
            std::to_string(res.omega) + " Ha) differs from the BSE one (" +
            std::to_string(omega) +
            " Ha); this GW-BSE setup is not covered (e.g. environment "
            "screening)");
      }
    }
    if (response &&
        (res.qp_rebuild_error > 1e-4 || res.rpa_rebuild_error > 1e-4)) {
      throw std::runtime_error(
          "RelaxedDensityMatrix: the UKS QP energies rebuilt from the orb "
          "data differ from the GW ones by " +
          std::to_string(
              std::max(res.qp_rebuild_error, res.rpa_rebuild_error)) +
          " Ha");
    }
    // removing an electron from an occupied level of that spin
    const Index homo_s = (spin == 0) ? orb.getNumberOfAlphaElectrons() - 1
                                     : orb.getNumberOfBetaElectrons() - 1;
    const double sign = (!exciton && state.StateIdx() <= homo_s) ? -1.0 : 1.0;
    return orb.DensityMatrixGroundState() + sign * res.relaxed_density;
  }
  BSEGradientInput in;
  double sign = 1.0;
  if (type == QMStateType::Singlet || type == QMStateType::Triplet) {
    in = BSEGradientInputFromOrbitals(orb, type == QMStateType::Singlet,
                                      state.StateIdx());
  } else if (type == QMStateType::PQPstate) {
    in = QPGradientInputFromOrbitals(orb, {state.StateIdx()});
    // removing an electron from an occupied level: E(N-1) - E(N) = -E_p
    sign = (state.StateIdx() <= orb.getHomo()) ? -1.0 : 1.0;
  } else {
    throw std::runtime_error(
        "RelaxedDensityMatrix: only singlet or triplet BSE states and "
        "perturbative QP levels (e.g. s1, t1, pqp5), not " +
        type.ToLongString());
  }
  const bool response =
      qp_response && ConfigureQPResponse(in, orb, gwbse, pLog_);
  in.density_only = true;
  if (pLog_ != nullptr) {
    XTP_LOG(Log::error, *pLog_)
        << TimeStamp() << " Relaxed density of " << state.ToString()
        << (response ? " (orbital and QP-correction response)"
                     : " (orbital response, fixed QP corrections)")
        << std::flush;
  }
  const BSEGradientResult result = BSEExcitationGradient(orb, in);

  // the density belongs to the energy rebuilt from orb; a different setup
  // (environment screening, dynamical screening of the BSE kernel, other
  // options than those of the run) shows up as a deviation
  if (type.isExciton()) {
    const double omega =
        (type == QMStateType::Singlet ? orb.BSESinglets() : orb.BSETriplets())
            .eigenvalues()(state.StateIdx());
    const double error = std::abs(result.omega - omega);
    if (error > 1e-4) {
      throw std::runtime_error(
          "RelaxedDensityMatrix: the excitation energy rebuilt from the orb "
          "data (" +
          std::to_string(result.omega) + " Ha) differs from the BSE one (" +
          std::to_string(omega) +
          " Ha); this GW-BSE setup is not covered (e.g. environment "
          "screening)");
    }
  }
  if (response && result.qp_rebuild_error > 1e-4) {
    throw std::runtime_error(
        "RelaxedDensityMatrix: the QP energies rebuilt from the orb data "
        "differ from the GW ones by " +
        std::to_string(result.qp_rebuild_error) + " Ha");
  }
  const Eigen::MatrixXd& P = type.isExciton()
                                 ? result.relaxed_density
                                 : result.qp_relaxed_densities.front();
  return orb.DensityMatrixGroundState() + sign * P;
}

Eigen::MatrixXd DFTEngine::RelaxedDensityMatrixTDDFT(const Orbitals& orb,
                                                     const QMState& state) {
  if (!orb.hasTDDFT()) {
    throw std::runtime_error("RelaxedDensityMatrixTDDFT: no TDDFT data in orb");
  }
  const Orbitals::TDDFTData& td = orb.TDDFT();
  // (a different auxiliary basis shows up in the rebuilt energy below)
  if (td.functional != xc_functional_name_ || td.grid != grid_name_) {
    throw std::runtime_error(
        "RelaxedDensityMatrixTDDFT: the TDDFT run (functional " +
        td.functional + ", grid " + td.grid +
        ") differs from this ground state (functional " + xc_functional_name_ +
        ", grid " + grid_name_ + ")");
  }
  const QMStateType type = state.Type();
  const bool uks = orb.hasUnrestrictedOrbitals();
  const tools::EigenSystem* es = nullptr;
  if (uks && type == QMStateType::ExcitonUKS) {
    es = &td.uks;
  } else if (!uks && type == QMStateType::Singlet) {
    es = &td.singlets;
  } else if (!uks && type == QMStateType::Triplet) {
    es = &td.triplets;
  } else {
    throw std::runtime_error(
        "RelaxedDensityMatrixTDDFT: TDDFT states are s/t (closed shell) or "
        "xu (UKS), not " +
        state.ToString());
  }
  const Index index = state.StateIdx();
  if (index < 0 || index >= es->eigenvalues().size()) {
    throw std::runtime_error("RelaxedDensityMatrixTDDFT: state " +
                             state.ToString() + " was not computed");
  }
  if (pLog_ != nullptr) {
    XTP_LOG(Log::error, *pLog_)
        << TimeStamp() << " Relaxed density of TDDFT state " << state.ToString()
        << std::flush;
  }
  const double omega = es->eigenvalues()(index);
  double rebuilt = 0.0;
  Eigen::MatrixXd P;
  const Index n = td.cmax - td.vmin + 1;
  if (uks) {
    BSEGradientInputUKS in;
    in.tddft = true;
    in.density_only = true;
    in.vmin = td.vmin;
    in.cmax = td.cmax;
    in.X = es->eigenvectors().col(index);
    if (!td.tda) {
      in.Y = es->eigenvectors2().col(index);
    }
    in.energies_bse[0] = orb.MOs().eigenvalues().segment(td.vmin, n);
    in.energies_bse[1] = orb.MOs_beta().eigenvalues().segment(td.vmin, n);
    const BSEGradientResultUKS res = BSEExcitationRelaxedDensityUKS(orb, in);
    rebuilt = res.omega;
    P = res.relaxed_density;
  } else {
    BSEGradientInput in;
    in.tddft = true;
    in.density_only = true;
    in.singlet = (type == QMStateType::Singlet);
    in.vmin = td.vmin;
    in.cmax = td.cmax;
    in.X = es->eigenvectors().col(index);
    if (!td.tda) {
      in.Y = es->eigenvectors2().col(index);
    }
    in.energies_bse = orb.MOs().eigenvalues().segment(td.vmin, n);
    const BSEGradientResult res = BSEExcitationGradient(orb, in);
    rebuilt = res.omega;
    P = res.relaxed_density;
  }
  if (std::abs(rebuilt - omega) > 1e-5) {
    throw std::runtime_error(
        "RelaxedDensityMatrixTDDFT: the excitation energy rebuilt from the "
        "orb data (" +
        std::to_string(rebuilt) + " Ha) differs from the TDDFT one (" +
        std::to_string(omega) + " Ha)");
  }
  return orb.DensityMatrixGroundState() + P;
}

}  // namespace xtp
}  // namespace votca
