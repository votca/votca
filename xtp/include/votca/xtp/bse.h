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
#ifndef VOTCA_XTP_BSE_H
#define VOTCA_XTP_BSE_H

// Standard includes
#include <memory>

// Local VOTCA includes
#include "logger.h"
#include "orbitals.h"
#include "qmstate.h"
#include "screening_kernels.h"
#include "tddft_kernel.h"
#include "threecenter.h"

namespace votca {
namespace xtp {
class SymmetricTiles;
struct BSE_Population;
template <Index cqp, Index cx, Index cd, Index cd2>
class BSE_OPERATOR;
typedef BSE_OPERATOR<1, 2, 1, 0> SingletOperator_TDA;
typedef BSE_OPERATOR<1, 0, 1, 0> TripletOperator_TDA;
template <class T>
class QMFragment;

class BSE {

 public:
  //  BSE(Logger& log, TCMatrix_gwbse& Mmn, const Eigen::MatrixXd& Hqp_in)
  //    :  log_(log),  Mmn_(Mmn),  Hqp_in_(Hqp_in){};
  BSE(Logger& log, TCMatrix_gwbse& Mmn) : log_(log), Mmn_(Mmn) {};

  struct options {
    bool useTDA;
    Index homo;
    Index rpamin;
    Index rpamax;
    Index qpmin;
    Index qpmax;
    Index vmin;
    Index cmax;
    Index nmax;  // number of eigenvectors to calculat
    std::string davidson_correction;
    std::string davidson_tolerance;
    std::string davidson_update;
    Index davidson_maxiter;
    double min_print_weight;  // minimium contribution for state to print it
    bool use_Hqp_offdiag;
    Index max_dyn_iter;
    double dyn_tolerance;
  };

  void configure(const options& opt, const Eigen::VectorXd& RPAEnergies,
                 const Eigen::MatrixXd& Hqp_in);

  /**
   * \brief Screen by a static polarizable environment (embedded BSE).
   *
   * R as for GW::setReactionField. Call before configure, which sets up
   * the screened interaction. The kernel becomes
   *
   *   K = Kx[v] + K_reac[v_reac] + Kd[W_tot],
   *   W_tot = [(1 + R)^-1 + eps - 1]^-1  (in the metric of M),
   *
   * Kd with the environment-screened W: the environment's response to the
   * charge an excitation rearranges (state-specific in solvation terms).
   * K_reac = (ia|v_reac|jb) has the index structure of Kx: the
   * environment's response to the transition density, i.e. its Hartree
   * part, which moves bright singlets (linear response in solvation
   * terms). Triplets have no Kx and so no K_reac.
   *
   * include_kreac = true runs the whole kernel on integrals dressed with
   * (1 + R)^(1/2) (TCMatrix_gwbse::DressAuxIndex), where Kx + K_reac and
   * Kd[W_tot] come out of the unchanged operators. false keeps them bare
   * and diagonalizes W_tot itself instead of eps, so Kx stays v. Either
   * way the first-order K_reac of each singlet is logged after solving.
   * An empty R (the default) leaves everything as it was.
   */
  void setReactionField(const Eigen::MatrixXd& R, bool include_kreac);

  /// Linear-response TDDFT instead of the BSE: with the Kohn-Sham energies
  /// as Hqp and the unscreened interaction scaled by a_x as the screening,
  /// the BSE operators hold the Coulomb and exact-exchange parts of the
  /// TDDFT matrices; the kernel adds f_xc to A and B. Not owned; null (the
  /// default) is the BSE.
  void setTDDFTKernel(const TDDFTKernel* kernel) { xc_kernel_ = kernel; }

  // <K_reac> of each singlet in es to first order, 2 (X+Y)^T K_reac (X+Y):
  // its linear-response environment shift, whether or not K_reac is in the
  // kernel. Needs a reaction field.
  Eigen::VectorXd ReactionFieldExchange(const tools::EigenSystem& es,
                                        bool tda) const;

  void configure_with_precomputed_screening(
      const options& opt, const Eigen::VectorXd& RPAEnergies,
      const Eigen::MatrixXd& Hqp_in, const Eigen::VectorXd& epsilon_0_inv);

  void Solve_singlets(Orbitals& orb) const;
  void Solve_triplets(Orbitals& orb) const;

  Eigen::MatrixXd getHqp() const { return Hqp_; };

  SingletOperator_TDA getSingletOperator_TDA() const;
  TripletOperator_TDA getTripletOperator_TDA() const;

  void Analyze_singlets(std::vector<QMFragment<BSE_Population>> fragments,
                        const Orbitals& orb) const;
  void Analyze_triplets(std::vector<QMFragment<BSE_Population>> fragments,
                        const Orbitals& orb) const;

  void Perturbative_DynamicalScreening(const QMStateType& type, Orbitals& orb);

  /// Bytes for the intermediates of one pass when the dynamical screening
  /// builds its per-state matrices; smaller values only mean more passes.
  static void setStateMatrixMemory(double bytes) {
    state_matrix_bytes_ = bytes;
  }
  static double StateMatrixMemory() { return state_matrix_bytes_; }

 private:
  const TDDFTKernel* xc_kernel_ = nullptr;
  options opt_;

  struct Interaction {
    Eigen::VectorXd exchange_contrib;
    Eigen::VectorXd direct_contrib;
    Eigen::VectorXd qp_contrib;
  };

  struct ExpectationValues {
    Eigen::VectorXd direct_term;
    Eigen::VectorXd cross_term;
  };

  static double state_matrix_bytes_;

  Logger& log_;
  Index bse_vmax_;
  Index bse_cmin_;
  Index bse_size_;
  Index bse_vtotal_;
  Index bse_ctotal_;

  Index max_dyn_iter_;
  double dyn_tolerance_;

  Eigen::VectorXd epsilon_0_inv_;

  TCMatrix_gwbse& Mmn_;
  Eigen::MatrixXd Hqp_;

  Eigen::MatrixXd reaction_field_;  // R, fill-time aux frame; empty: off
  Eigen::MatrixXd dressing_;        // (1 + R)^(1/2)
  bool include_kreac_ = true;

  tools::EigenSystem Solve_singlets_TDA() const;
  tools::EigenSystem Solve_singlets_BTDA() const;

  tools::EigenSystem Solve_triplets_TDA() const;
  tools::EigenSystem Solve_triplets_BTDA() const;

  void PrintWeights(const Eigen::VectorXd& weights) const;

  template <typename BSE_OPERATOR>
  void configureBSEOperator(
      BSE_OPERATOR& H, std::shared_ptr<SymmetricTiles> cache = nullptr) const;

  // The screened direct terms Hd and Hd2 kept as symmetric matrices (lower
  // triangle) for all operators of this BSE that contain them: the singlet
  // and triplet solves and the analysis. Null if not kept. Decided from the
  // memory budget the first time a solve needs them, then reused; dropped
  // when the screening changes.
  struct DirectCaches {
    std::shared_ptr<SymmetricTiles> hd;
    std::shared_ptr<SymmetricTiles> hd2;
    bool hd_decided = false;
    bool hd2_decided = false;
  };
  mutable DirectCaches direct_caches_;
  // Decides (and logs) whether Hd (and, with coupling, Hd2) are kept.
  void DecideDirectCaches(bool coupling) const;
  void ReleaseDirectCaches() const;

  template <typename BSE_OPERATOR>
  tools::EigenSystem solve_hermitian(BSE_OPERATOR& h) const;

  template <typename BSE_OPERATOR_ApB, typename BSE_OPERATOR_AmB>
  tools::EigenSystem Solve_nonhermitian(BSE_OPERATOR_ApB& apb,
                                        BSE_OPERATOR_AmB&) const;

  template <typename BSE_OPERATOR_A, typename BSE_OPERATOR_B>
  tools::EigenSystem Solve_nonhermitian_Davidson(BSE_OPERATOR_A& Aop,
                                                 BSE_OPERATOR_B& Bop) const;

  void printFragInfo(const std::vector<QMFragment<BSE_Population>>& frags,
                     Index state) const;
  void printWeights(Index i_bse, double weight) const;
  void RotateIntoScreeningFrame(const Eigen::MatrixXd& U);
  void MatchDressingToRoute();
  SymmetricEigenSystem ScreenedInteraction(
      const Eigen::VectorXd& RPAInputEnergies, double energy,
      DFTTimings& timings, Index* n_negative = nullptr) const;
  Eigen::MatrixXd DirectTermDensity(
      const std::vector<std::pair<const Eigen::VectorXd*,
                                  const Eigen::VectorXd*>>& pairs) const;
  Eigen::MatrixXd CouplingTermDensity(const Eigen::VectorXd& Avec,
                                      const Eigen::VectorXd& Bvec) const;
  void SetupDirectInteractionOperator(const Eigen::VectorXd& DFTenergies,
                                      double energy);

  Eigen::MatrixXd AdjustHqpSize(const Eigen::MatrixXd& Hqp_in,
                                const Eigen::VectorXd& RPAInputEnergies);

  Interaction Analyze_eh_interaction(const QMStateType& type,
                                     const Orbitals& orb) const;
  template <typename BSE_OPERATOR>
  ExpectationValues ExpectationValue_Operator(const QMStateType& type,
                                              const Orbitals& orb,
                                              const BSE_OPERATOR& H) const;

  tools::EigenSystem& GetBSEEigenSystem(const QMStateType& type,
                                        Orbitals& orb) const;
  const tools::EigenSystem& GetBSEEigenSystem(const QMStateType& type,
                                              const Orbitals& orb) const;

  std::string StateEnergiesHeader(const QMStateType& type) const;
  std::string StateShortLabel(const QMStateType& type) const;
  std::string StateDynamicLabel(const QMStateType& type) const;
  double ExchangePrefactor(const QMStateType& type) const;
};
}  // namespace xtp
}  // namespace votca

#endif  // VOTCA_XTP_BSE_H
