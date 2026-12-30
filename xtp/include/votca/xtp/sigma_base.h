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

#pragma once
#ifndef VOTCA_XTP_SIGMA_BASE_H
#define VOTCA_XTP_SIGMA_BASE_H

#include <functional>
#include <memory>
#include <string>

// Local VOTCA includes
#include "eigen.h"
#include "exact_pole_sums.h"
#include "screening_kernels.h"

namespace votca {
namespace xtp {

class TCMatrix_gwbse;
class RPA;

class Sigma_base {
 public:
  Sigma_base(TCMatrix_gwbse& Mmn, const RPA& rpa) : Mmn_(Mmn), rpa_(rpa) {};

  virtual ~Sigma_base() = default;

  struct options {
    Index residue_block_size = 0;
    Index homo = 0;
    Index qpmin = 0;
    Index qpmax = 0;
    Index rpamin = 0;
    Index rpamax = 0;
    double eta = 0.0;
    std::string quadrature_scheme;  // Gaussian-quadrature scheme to use in CDA
    Index order = 0;  // used in numerical integration of CDA Sigma
    double alpha = 0.0;
    // projected RPA (sigma_integrator prpa): the 2 prpa_poles imaginary
    // frequencies 0 and prpa_nu * prpa_ratio^(l - prpa_poles),
    // l = 1..2 prpa_poles - 1; subspace truncation prpa_tol
    Index prpa_poles = 3;
    double prpa_nu = 1.0;
    double prpa_ratio = 2.0;
    double prpa_tol = 1e-3;
    // multi-pole plasmon-pole model (sigma_integrator ppmk): ppmk_poles
    // poles per mode at the frequencies 0 and ppmk_nu * ppmk_ratio^(l - K),
    // with or without the mode coupling
    Index ppmk_poles = 3;
    double ppmk_nu = 1.0;
    double ppmk_ratio = 2.0;
    bool ppmk_offdiagonal = true;
  };

  void configure(options opt) {
    opt_ = opt;
    qptotal_ = opt.qpmax - opt.qpmin + 1;
    rpatotal_ = opt.rpamax - opt.rpamin + 1;
  }

  // Calculates full exchange matrix
  Eigen::MatrixXd CalcExchangeMatrix() const;
  /// Hartree matrix of the active occupied levels (rpamin..homo) in the QP
  /// window, in the current orbitals of the integrals:
  ///   J_mn = 2 sum_{i occ} (mn|ii) = 2 sum_PQ M_mn,P v_PQ d_Q,
  ///   d = sum_{i occ} M_ii
  /// (the frozen core below rpamin is not included). QSGW uses the change
  /// of J between the DFT and the QP orbitals.
  ///
  /// Without R the interaction is the bare v. With R, the reaction field of
  /// a static environment in the FILL-TIME auxiliary frame (as for
  /// CalcReactionFieldMatrix), it is u = v + v_reac, i.e. the kernel 1 + R:
  ///   J^u_mn = 2 sum_PQ M_mn,P (1 + R)_PQ d_Q,
  /// which adds the potential of the dipoles the environment induces in
  /// response to the density. Both are evaluated in whatever frame the
  /// integrals are in now (rotated, dressed or not).
  Eigen::MatrixXd CalcHartreeMatrix(
      const Eigen::MatrixXd& R = Eigen::MatrixXd()) const;

  /**
   * \brief Static self-energy of an environment reaction field: the
   * COH+SEX pair for v_reac, in the QP window.
   *
   * With the reaction field v_reac = v_12 chi^(2) v_21 of a static
   * environment folded into the screened interaction, W = W_dyn + v_reac,
   * and the frequency-independent part contributes
   *
   *   Sigma^SEX_nn' = - sum_{i occ} (ni|v_reac|n'i)
   *   Sigma^COH_nn' = 1/2 sum_{m}   (nm|v_reac|n'm)
   *
   *   Sigma^reac_nn' = 1/2 sum_m s_m (nm|v_reac|n'm),  s_m = -1 occ, +1 virt,
   *
   * with (nm|v_reac|n'm) = M_nm R M_n'm^T. SEX alone would move the HOMO by
   * twice the polarization energy and leave the LUMO where it is; with COH
   * a level of density psi_n^2 moves by -+ 1/2 (nn|v_reac|nn): occupied
   * levels up, virtual ones down, which is the familiar P_h + P_e gap
   * closing of a polarizable environment.
   *
   * The m-sum runs over the RPA window. COH needs it complete -- it is a
   * closure relation -- so with rpamax below the last MO the result is
   * truncated. v_reac is smooth over the molecule, so that converges fast,
   * but it is not exact.
   *
   * R must be in the FILL-TIME auxiliary frame, R = T^T B T as
   * EnvironmentScreening::SymmetrizedReactionField returns it; it is
   * brought into the frame of the integrals here.
   */
  Eigen::MatrixXd CalcReactionFieldMatrix(const Eigen::MatrixXd& R) const;
  // Calculates correlation diagonal
  Eigen::VectorXd CalcCorrelationDiag(const Eigen::VectorXd& frequencies) const;
  // Calculates correlation off-diagonal (diagonal left zero)
  virtual Eigen::MatrixXd CalcCorrelationOffDiag(
      const Eigen::VectorXd& frequencies) const;

  /// Static correlation self-energy of SRG-regularized QSGW (Marie and
  /// Loos, arXiv:2303.05984, eq. 44), diagonal and off-diagonal, from the
  /// pole form (exact and ppm): with D_n(p) = w_n - z_p,
  ///   S_n1n2 = prefactor sum_p c_p r_n1(p) r_n2(p) (D1 + D2) / (D1^2 + D2^2)
  ///            [1 - exp(-s (D1^2 + D2^2))],
  /// on the diagonal (1 - exp(-2 s D^2)) / D. Hermitian without
  /// symmetrisation; s -> infinity gives the eta -> 0 limit of the
  /// symmetrised form on the diagonal. Throws without a pole form.
  virtual Eigen::MatrixXd CalcCorrelationSRG(const Eigen::VectorXd& frequencies,
                                             double s) const;

  // Only update pairs with at least one active index (empty mask: all).
  virtual void UpdateSRGPairs(const Eigen::VectorXd& frequencies, double s,
                              const std::vector<char>& mask,
                              Eigen::MatrixXd& result) const;

  // Sets up the screening parametrisation
  virtual void PrepareScreening() = 0;

  /// One line about the screening just prepared (empty if nothing to say).
  virtual std::string ScreeningSummary() const { return ""; }
  /// False if CalcCorrelationOffDiag only returns zeros (CDA).
  virtual bool HasOffDiagonal() const { return true; }

  /// Pole form of the diagonal correlation self-energy (ppm and exact):
  ///   Sigma_c,nn(w) = prefactor sum_{m,s} c_s r_n(m,s)^2 f(w - z_ms),
  ///   z_ms = e_m - Omega_s (m occupied), e_m + Omega_s (m virtual),
  ///   f(t) = t / (t^2 + eta^2),
  /// with r_n = residues (B x S, column-major), c_s = mode_factors (nullptr:
  /// all 1). The references point into the evaluator and the RPA; they are
  /// valid until the next PrepareScreening or RPA energy update.
  struct DiagPoleForm {
    ExactPoles poles;
    const double* residues;
    const double* mode_factors;
    double prefactor;
    // Keep on-demand residues alive across other level requests.
    std::shared_ptr<const Eigen::MatrixXd> storage = nullptr;
  };
  virtual bool HasPoleForm() const { return false; }
  virtual DiagPoleForm PoleForm(Index gw_level) const;
  /// CalcCorrelationSRG from the pole forms of all levels of the window
  /// (shared with Sigma_base_UKS).
  static Eigen::MatrixXd SRGFromPoleForms(
      const std::vector<DiagPoleForm>& forms,
      const Eigen::VectorXd& frequencies, double s);

  /// The screening W_c = W - v in modes s, for the self-energy dump.
  /// Frame: the eigenvectors phi_i of eps^-1(0) in the auxiliary basis of
  /// the integrals (the plasmon-pole frame); W_c in it,
  ///   eps^-1_ii(i nu) - 1 = - sum_s a_is Omega_s / (nu^2 + Omega_s^2),
  /// with a_is = 4 (phi_i^T Z_s)^2 (exact; Z_s the aux vector of RPA mode s)
  /// or a_ii = w_i Omega_i (plasmon pole: one pole per mode).
  struct ScreeningData {
    Eigen::VectorXd omegas;         // Omega_s
    Eigen::VectorXd strength;       // sum_i a_is / Omega_s: share of mode s in
                                    // -Tr[eps^-1(0) - 1]
    Eigen::VectorXd frame_weights;  // w_i = 1 - 1/eps_i(0) = -(eps^-1(0)-1)_ii
    Eigen::MatrixXd frame_moments;  // (i, k): sum_s a_is Omega_s^(k-1),
                                    // k = 0, 1, 2 (k = 0 equals w_i)
    Eigen::MatrixXd frame_eps_inv_imag;  // (i, j): eps^-1_ii(i nu_j) - 1
    Eigen::VectorXd energies;            // RPA input energies W was built with
  };
  /// Keep what ScreeningDump needs from the next PrepareScreening on (the
  /// exact evaluator then keeps the aux x modes array Z).
  void setKeepScreeningData(bool keep) { keep_screening_data_ = keep; }
  virtual ScreeningData ScreeningDump(const Eigen::VectorXd& nu) const;
  /// ScreeningData from modes a_is given as (phi^T Z)^2-like weights:
  /// fills frame_moments and frame_eps_inv_imag from the weights
  /// a (frame x modes) and the mode frequencies (also used by the UKS
  /// evaluators).
  static void FrameSums(const Eigen::MatrixXd& a, const Eigen::VectorXd& omegas,
                        const Eigen::VectorXd& nu, ScreeningData& data);
  // Calculates Sigma_c diagonal elements
  virtual double CalcCorrelationDiagElementDerivative(
      Index gw_level, double frequency) const = 0;
  virtual double CalcCorrelationDiagElement(Index gw_level,
                                            double frequency) const = 0;
  /// Diagonal element at several frequencies. The default evaluates them one
  /// by one; implementations may do all of them in one pass over the
  /// integrals.
  virtual Eigen::VectorXd CalcCorrelationDiagElements(
      Index gw_level, const Eigen::VectorXd& frequencies) const {
    Eigen::VectorXd result(frequencies.size());
    for (Index i = 0; i < frequencies.size(); ++i) {
      result(i) = CalcCorrelationDiagElement(gw_level, frequencies(i));
    }
    return result;
  }
  // Calculates Sigma_c off-diagonal elements
  virtual double CalcCorrelationOffDiagElement(Index gw_level1, Index gw_level2,
                                               double frequency1,
                                               double frequency2) const = 0;

  /// Memory (bytes) for the level block and the integral chunk of
  /// PairContraction; smaller values only mean more passes.
  void setPairContractionMemory(double block_bytes, double chunk_bytes) {
    block_bytes_ = block_bytes;
    chunk_bytes_ = chunk_bytes;
  }

  /// Times the parts of PrepareScreening in these timings (optional).
  void setTimings(DFTTimings* timings) { timings_ = timings; }

  void ResetDiagEvalCounter() const { diag_eval_counter_.store(0); }
  std::size_t GetDiagEvalCounter() const { return diag_eval_counter_.load(); }

 protected:
  options opt_;
  TCMatrix_gwbse& Mmn_;
  const RPA& rpa_;
  DFTTimings* timings_ = nullptr;

  Index qptotal_ = 0;
  Index rpatotal_ = 0;
  bool keep_screening_data_ = false;

  void CountDiagEval() const { diag_eval_counter_.fetch_add(1); }

  /// A(m,n) = sum_{l < nrows, P} X_m(l,P) M_n(l,P) for all pairs of QP
  /// levels m, n, with M_n = Mmn_[n] (QP-window numbering) and X_m from
  /// makeX(m, X) (nrows x auxsize). Evaluated as matrix products over blocks
  /// of m and chunks of the auxiliary index, so the three-centre integrals
  /// are streamed a few times instead of once per pair.
  Eigen::MatrixXd PairContraction(
      Index nrows,
      const std::function<void(Index, Eigen::MatrixXd&)>& makeX) const;

 private:
  double block_bytes_ = 4e9;
  double chunk_bytes_ = 5e8;
  mutable std::atomic<std::size_t> diag_eval_counter_{0};
};
}  // namespace xtp
}  // namespace votca

#endif  // VOTCA_XTP_SIGMA_BASE_H
