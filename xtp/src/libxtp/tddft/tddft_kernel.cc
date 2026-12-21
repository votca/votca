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
#include <chrono>

// Local VOTCA includes
#include "votca/xtp/tddft_kernel.h"

namespace votca {
namespace xtp {

namespace {
using RowMajor =
    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
}

TDDFTKernel::TDDFTKernel(const QMMolecule& mol, const AOBasis& basis,
                         const std::string& functional, const std::string& grid,
                         const Eigen::MatrixXd& C_alpha,
                         const Eigen::MatrixXd& C_beta, Index homo_alpha,
                         Index homo_beta, Index vmin, Index cmax) {
  grid_ = std::make_unique<Vxc_Grid>();
  grid_->GridSetup(grid, mol, basis);
  vxc_ = std::make_unique<Vxc_Potential<Vxc_Grid>>(*grid_);
  vxc_->setXCfunctional(functional);

  auto block = [&](const Eigen::MatrixXd& C, Index homo) {
    SpinBlock b;
    b.vtotal = homo - vmin + 1;
    b.ctotal = cmax - homo;
    b.C_occ = C.middleCols(vmin, b.vtotal);
    b.C_virt = C.middleCols(homo + 1, b.ctotal);
    return b;
  };
  alpha_ = block(C_alpha, homo_alpha);
  beta_ = block(C_beta, homo_beta);
  size_alpha_ = alpha_.vtotal * alpha_.ctotal;
  size_beta_ = beta_.vtotal * beta_.ctotal;

  // ground-state spin densities (all occupied orbitals, not only the
  // excitation window)
  const Eigen::MatrixXd Ca = C_alpha.leftCols(homo_alpha + 1);
  const Eigen::MatrixXd Cb = C_beta.leftCols(homo_beta + 1);
  kernel_ = std::make_unique<Vxc_Potential<Vxc_Grid>::FXCKernelSpin>(
      vxc_->PrepareFXCSpin(Ca * Ca.transpose(), Cb * Cb.transpose()));
}

TDDFTKernel::~TDDFTKernel() = default;

Index TDDFTKernel::GridPoints() const { return grid_->getGridSize(); }

Eigen::MatrixXd TDDFTKernel::Density(const SpinBlock& b, const double* x) {
  const Eigen::Map<const RowMajor> X(x, b.vtotal, b.ctotal);
  const Eigen::MatrixXd half = b.C_occ * X * b.C_virt.transpose();
  return 0.5 * (half + half.transpose());
}

void TDDFTKernel::Project(const SpinBlock& b, const Eigen::MatrixXd& G,
                          double* y) {
  Eigen::Map<RowMajor> Y(y, b.vtotal, b.ctotal);
  Y = b.C_occ.transpose() * G * b.C_virt;
}

Eigen::MatrixXd TDDFTKernel::matmul(const Eigen::MatrixXd& X, Kind kind) const {
  if (kind == last_kind_ && X.rows() == last_in_.rows() &&
      X.cols() == last_in_.cols() && X == last_in_) {
    return last_out_;
  }
  const auto start = std::chrono::steady_clock::now();
  const Index n = Size(kind);
  if (X.rows() != n) {
    throw std::runtime_error("TDDFTKernel: vector length does not match");
  }
  std::vector<std::array<Eigen::MatrixXd, 2>> dP(std::size_t(X.cols()));
  for (Index k = 0; k < X.cols(); ++k) {
    const double* x = X.col(k).data();
    std::array<Eigen::MatrixXd, 2>& d = dP[std::size_t(k)];
    if (kind == Kind::UKS) {
      d[0] = Density(alpha_, x);
      d[1] = Density(beta_, x + size_alpha_);
    } else {
      // closed shell: the same transition density in both spins (singlet)
      // or with opposite sign (triplet)
      d[0] = Density(alpha_, x);
      d[1] = (kind == Kind::Singlet) ? d[0] : Eigen::MatrixXd(-d[0]);
    }
  }
  const std::vector<std::array<Eigen::MatrixXd, 2>> G =
      vxc_->ApplyFXCSpin(*kernel_, dP);
  Eigen::MatrixXd Y(n, X.cols());
  for (Index k = 0; k < X.cols(); ++k) {
    double* y = Y.col(k).data();
    const std::array<Eigen::MatrixXd, 2>& g = G[std::size_t(k)];
    Project(alpha_, g[0], y);
    if (kind == Kind::UKS) {
      Project(beta_, g[1], y + size_alpha_);
    }
  }
  last_in_ = X;
  last_out_ = Y;
  last_kind_ = kind;
  applications_ += X.cols();
  seconds_ +=
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
          .count();
  return Y;
}

}  // namespace xtp
}  // namespace votca
