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

#pragma once
#ifndef VOTCA_XTP_TDDFT_KERNEL_H
#define VOTCA_XTP_TDDFT_KERNEL_H

// Standard includes
#include <memory>
#include <string>

// Local VOTCA includes
#include "aobasis.h"
#include "eigen.h"
#include "matrixfreeoperator.h"
#include "qmmolecule.h"
#include "vxc_grid.h"
#include "vxc_potential.h"

namespace votca {
namespace xtp {

/**
 * \brief Exchange-correlation kernel of adiabatic linear-response TDDFT
 *
 * The semilocal (LDA/GGA) part of the TDDFT coupling matrices,
 *
 *   (ia s| f_xc^{st} |jb t) = int phi_i phi_a f_xc^{st}[rho] phi_j phi_b,
 *
 * applied to vectors in the layout of the BSE product space: per spin,
 * index (v - vmin) * ctotal + (c - homo - 1), the alpha block first for
 * unrestricted references. The Coulomb term and the exact exchange of a
 * hybrid are those of the BSE operators (the exchange term and the direct
 * term with the unscreened interaction scaled by a_x); this kernel adds
 * f_xc to both A and B (real orbitals, adiabatic kernel).
 *
 * Kinds: UKS (all four spin blocks), Singlet and Triplet (closed shell:
 * f_aa + f_ab and f_aa - f_ab, evaluated at the unpolarized density).
 *
 * The ground-state part of f_xc is prepared once; every application
 * evaluates the transition densities on the grid. The last application is
 * kept, so that A and B of the full problem, which the solvers apply to
 * the same vectors, cost one grid pass.
 */
class TDDFTKernel {
 public:
  enum class Kind { UKS, Singlet, Triplet };

  /// C_alpha, C_beta: MO coefficients (AO x MO); for closed shells pass the
  /// same matrix and homo twice.
  TDDFTKernel(const QMMolecule& mol, const AOBasis& basis,
              const std::string& functional, const std::string& grid,
              const Eigen::MatrixXd& C_alpha, const Eigen::MatrixXd& C_beta,
              Index homo_alpha, Index homo_beta, Index vmin, Index cmax);
  ~TDDFTKernel();

  /// f_xc applied to the columns of X (kind UKS: alpha and beta blocks,
  /// otherwise one closed-shell block)
  Eigen::MatrixXd matmul(const Eigen::MatrixXd& X, Kind kind) const;

  /// diagonal (ia|f_xc|ia) is not formed; the solvers use the diagonal of
  /// the BSE operator, a preconditioner only
  Index Size(Kind kind) const {
    return (kind == Kind::UKS) ? size_alpha_ + size_beta_ : size_alpha_;
  }
  Index GridPoints() const;
  /// vectors f_xc was applied to (cached repeats not counted) and the time
  Index Applications() const { return applications_; }
  double Seconds() const { return seconds_; }

 private:
  struct SpinBlock {
    Eigen::MatrixXd C_occ;   // AO x vtotal
    Eigen::MatrixXd C_virt;  // AO x ctotal
    Index vtotal = 0;
    Index ctotal = 0;
  };
  // transition density of one block of x (v-major): 1/2 (Cv X Cc^T + h.c.)
  static Eigen::MatrixXd Density(const SpinBlock& b, const double* x);
  // (C_v^T G C_c) written v-major into y
  static void Project(const SpinBlock& b, const Eigen::MatrixXd& G, double* y);

  std::unique_ptr<Vxc_Grid> grid_;
  std::unique_ptr<Vxc_Potential<Vxc_Grid>> vxc_;
  std::unique_ptr<Vxc_Potential<Vxc_Grid>::FXCKernelSpin> kernel_;
  SpinBlock alpha_;
  SpinBlock beta_;
  Index size_alpha_ = 0;
  Index size_beta_ = 0;

  mutable Eigen::MatrixXd last_in_;
  mutable Eigen::MatrixXd last_out_;
  mutable Kind last_kind_ = Kind::UKS;
  mutable Index applications_ = 0;
  mutable double seconds_ = 0.0;
};

/**
 * \brief A BSE operator plus the xc kernel of TDDFT
 *
 * Wraps the A (or B) operator of the BSE, built with the Kohn-Sham energies
 * and the unscreened, a_x-scaled direct term, and adds f_xc. Provides what
 * the Davidson solvers and the dense small-system path use.
 */
template <class Op>
class XCAugmentedOperator final : public MatrixFreeOperator {
 public:
  XCAugmentedOperator(const Op& op, const TDDFTKernel& kernel,
                      TDDFTKernel::Kind kind)
      : op_(op), kernel_(kernel), kind_(kind) {
    set_size(op.rows());
  }
  Eigen::VectorXd diagonal() const override { return op_.diagonal(); }
  Eigen::MatrixXd matmul(const Eigen::MatrixXd& input) const override {
    return op_.matmul(input) + kernel_.matmul(input, kind_);
  }
  Eigen::MatrixXd dense_matrix() const {
    const Eigen::MatrixXd id = Eigen::MatrixXd::Identity(rows(), rows());
    return op_.dense_matrix() + kernel_.matmul(id, kind_);
  }

 private:
  const Op& op_;
  const TDDFTKernel& kernel_;
  TDDFTKernel::Kind kind_;
};

}  // namespace xtp
}  // namespace votca

#endif  // VOTCA_XTP_TDDFT_KERNEL_H
