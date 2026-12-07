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

// Standard includes
#include <algorithm>

// Local VOTCA includes
#include "votca/xtp/bse_screening_densities.h"

namespace votca {
namespace xtp {
namespace bse_screening {

namespace {
using RowMajorMatrix =
    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

// Number of hole levels per pass, so that the stacked intermediates of one
// pass stay within the given bytes.
Index HoleChunk(Index vtotal, Index ctotal, Index auxsize, double bytes) {
  const double per_level =
      8.0 * double(auxsize) * double(ctotal + 2 * std::max(vtotal, ctotal));
  return std::clamp<Index>(Index(bytes / per_level), 1, vtotal);
}
}  // namespace

double ContractScreened(const SymmetricEigenSystem& W,
                        const Eigen::MatrixXd& G) {
  const Eigen::MatrixXd GPhi = G * W.vectors;
  return (W.vectors.cwiseProduct(GPhi).colwise().sum().transpose().array() *
          W.values.array())
      .sum();
}

SymmetricEigenSystem InverseDielectric(const Eigen::MatrixXd& epsilon,
                                       Index* n_negative) {
  SymmetricEigenSystem es = SymmetricEigen(epsilon);
  Index negative = 0;
  for (Index i = 0; i < es.values.size(); ++i) {
    if (es.values(i) < -1e-8) {
      ++negative;
    }
    es.values(i) = (es.values(i) > 1e-8) ? 1.0 / es.values(i) : 0.0;
  }
  if (n_negative != nullptr) {
    *n_negative = negative;
  }
  return es;
}

// G with <A|Hd|B> = -sum_PQ W_PQ G_PQ, summed over the pairs (A, B), for the
// screened direct term Hd(v1c1, v2c2) = -M[c1](c2,:) W M[v1](v2,:)^T:
//   G = sum_{v1 v2} b_{v1v2} a_{v1v2}^T,  a_{v1v2} = M[v1](v2,:),
//   b_{v1v2} = sum_{c1 c2} A(v1,c1) B(v2,c2) M[c1](c2,:).
Eigen::MatrixXd DirectTermDensity(
    const TCMatrix_gwbse& Mmn_, const BSEWindow& w,
    const std::vector<
        std::pair<const Eigen::VectorXd*, const Eigen::VectorXd*>>& pairs,
    double bytes) {
  const Index vmin = w.vmin;
  const Index cmin = w.cmin;
  const Index vt = w.vtotal;
  const Index ct = w.ctotal;
  const Index N = Mmn_.auxsize();
  const Index chunk = HoleChunk(vt, ct, N, bytes);
  Eigen::MatrixXd G = Eigen::MatrixXd::Zero(N, N);
  for (Index v0 = 0; v0 < vt; v0 += chunk) {
    const Index nc = std::min(chunk, vt - v0);
    // rows j * vt + v1: b_{v1, v0 + j}
    Eigen::MatrixXd b = Eigen::MatrixXd::Zero(nc * vt, N);
    for (const auto& pair : pairs) {
      // coefficient vectors as (c, v) matrices, index v * ct + c
      Eigen::Map<const Eigen::MatrixXd> A(pair.first->data(), ct, vt);
      Eigen::Map<const Eigen::MatrixXd> B(pair.second->data(), ct, vt);
      const Eigen::MatrixXd Bchunk = B.middleCols(v0, nc).transpose();
      // T[j](c1, :) = sum_c2 B(v0 + j, c2) M[c1](c2, :)
      std::vector<RowMajorMatrix> T(std::size_t(nc), RowMajorMatrix(ct, N));
#pragma omp parallel for schedule(dynamic)
      for (Index c1 = 0; c1 < ct; ++c1) {
        const Eigen::MatrixXd t = Bchunk * Mmn_[c1 + cmin].middleRows(cmin, ct);
        for (Index j = 0; j < nc; ++j) {
          T[std::size_t(j)].row(c1) = t.row(j);
        }
      }
#pragma omp parallel for schedule(dynamic)
      for (Index j = 0; j < nc; ++j) {
        b.middleRows(j * vt, vt).noalias() += A.transpose() * T[std::size_t(j)];
      }
    }
    Eigen::MatrixXd a(nc * vt, N);
#pragma omp parallel for schedule(dynamic)
    for (Index v1 = 0; v1 < vt; ++v1) {
      for (Index j = 0; j < nc; ++j) {
        a.row(j * vt + v1) = Mmn_[v1 + vmin].row(vmin + v0 + j);
      }
    }
    G.noalias() += b.transpose() * a;
  }
  return G;
}

// G with <A|Hd2|B> = -sum_PQ W_PQ G_PQ for the screened coupling term
// Hd2(v1c1, v2c2) = -M[v1](c2,:) W M[c1](v2,:)^T:
//   G = sum_{c1 v2} b_{c1v2} a_{c1v2}^T,  a_{c1v2} = M[c1](v2,:),
//   b_{c1v2} = sum_{v1 c2} A(v1,c1) B(v2,c2) M[v1](c2,:).
Eigen::MatrixXd CouplingTermDensity(const TCMatrix_gwbse& Mmn_,
                                    const BSEWindow& w,
                                    const Eigen::VectorXd& Avec,
                                    const Eigen::VectorXd& Bvec, double bytes) {
  const Index vmin = w.vmin;
  const Index cmin = w.cmin;
  const Index vt = w.vtotal;
  const Index ct = w.ctotal;
  const Index N = Mmn_.auxsize();
  const Index chunk = HoleChunk(vt, ct, N, bytes);
  Eigen::Map<const Eigen::MatrixXd> A(Avec.data(), ct, vt);
  Eigen::Map<const Eigen::MatrixXd> B(Bvec.data(), ct, vt);
  Eigen::MatrixXd G = Eigen::MatrixXd::Zero(N, N);
  for (Index v0 = 0; v0 < vt; v0 += chunk) {
    const Index nc = std::min(chunk, vt - v0);
    const Eigen::MatrixXd Bchunk = B.middleCols(v0, nc).transpose();
    // U[j](v1, :) = sum_c2 B(v0 + j, c2) M[v1](c2, :)
    std::vector<RowMajorMatrix> U(std::size_t(nc), RowMajorMatrix(vt, N));
#pragma omp parallel for schedule(dynamic)
    for (Index v1 = 0; v1 < vt; ++v1) {
      const Eigen::MatrixXd u = Bchunk * Mmn_[v1 + vmin].middleRows(cmin, ct);
      for (Index j = 0; j < nc; ++j) {
        U[std::size_t(j)].row(v1) = u.row(j);
      }
    }
    // rows j * ct + c1: b_{c1, v0 + j} and a_{c1, v0 + j}
    Eigen::MatrixXd b(nc * ct, N);
#pragma omp parallel for schedule(dynamic)
    for (Index j = 0; j < nc; ++j) {
      b.middleRows(j * ct, ct).noalias() = A * U[std::size_t(j)];
    }
    Eigen::MatrixXd a(nc * ct, N);
#pragma omp parallel for schedule(dynamic)
    for (Index c1 = 0; c1 < ct; ++c1) {
      for (Index j = 0; j < nc; ++j) {
        a.row(j * ct + c1) = Mmn_[c1 + cmin].row(vmin + v0 + j);
      }
    }
    G.noalias() += b.transpose() * a;
  }
  return G;
}

}  // namespace bse_screening
}  // namespace xtp
}  // namespace votca
