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
#include <algorithm>
#include <iomanip>
#include <sstream>
#include <stdexcept>

// Local VOTCA includes
#include "votca/xtp/nto.h"
#include "votca/xtp/orbitals.h"

namespace votca {
namespace xtp {

namespace {
NTOChannel ChannelNTOsImpl(const Eigen::Ref<const Eigen::VectorXd>& x, Index nv,
                           Index nc, const Eigen::MatrixXd* C_v,
                           const Eigen::MatrixXd* C_c) {
  NTOChannel ch;
  // stored column-major (c, v): T^T
  const Eigen::Map<const Eigen::MatrixXd> Tt(x.data(), nc, nv);
  const Eigen::MatrixXd T = Tt.transpose();  // (v, c)
  if (C_v == nullptr) {
    Eigen::JacobiSVD<Eigen::MatrixXd> svd(T);
    ch.weights = svd.singularValues().cwiseAbs2();
    return ch;
  }
#if EIGEN_VERSION_AT_LEAST(3, 5, 0)
  // Eigen >= 3.5: the options are template parameters
  Eigen::BDCSVD<Eigen::MatrixXd, Eigen::ComputeThinU | Eigen::ComputeThinV> svd(
      T);
#else
  Eigen::BDCSVD<Eigen::MatrixXd> svd(T,
                                     Eigen::ComputeThinU | Eigen::ComputeThinV);
#endif
  ch.weights = svd.singularValues().cwiseAbs2();
  ch.hole = (*C_v) * svd.matrixU();
  ch.particle = (*C_c) * svd.matrixV();
  return ch;
}

std::vector<NTOChannel> NTOsImpl(const Orbitals& orb, QMStateType type,
                                 Index state, bool coefficients) {
  const Index vmin = orb.getBSEvmin();
  const Index cmax = orb.getBSEcmax();
  std::vector<NTOChannel> out;
  Eigen::VectorXd x;
  if (type == QMStateType::ExcitonUKS) {
    const tools::EigenSystem& es = orb.BSEUKS();
    if (state < 0 || state >= es.eigenvectors().cols()) {
      throw std::runtime_error("NTOs: no UKS exciton " +
                               std::to_string(state + 1));
    }
    x = es.eigenvectors().col(state);
    const Index na = orb.getNumberOfAlphaElectrons();
    const Index nb = orb.getNumberOfBetaElectrons();
    const Index va = na - vmin, ca = cmax - na + 1;
    const Index vb = nb - vmin, cb = cmax - nb + 1;
    if (x.size() != va * ca + vb * cb) {
      throw std::runtime_error(
          "NTOs: UKS exciton size does not match the BSE windows");
    }
    x /= x.norm();
    Eigen::MatrixXd Ca, Cb;
    if (coefficients) {
      Ca = orb.BSEOrbitalsAlpha();
      Cb = orb.BSEOrbitalsBeta();
    }
    const Eigen::MatrixXd Cav =
        coefficients ? Ca.middleCols(vmin, va) : Eigen::MatrixXd();
    const Eigen::MatrixXd Cac =
        coefficients ? Ca.middleCols(na, ca) : Eigen::MatrixXd();
    const Eigen::MatrixXd Cbv =
        coefficients ? Cb.middleCols(vmin, vb) : Eigen::MatrixXd();
    const Eigen::MatrixXd Cbc =
        coefficients ? Cb.middleCols(nb, cb) : Eigen::MatrixXd();
    out.push_back(ChannelNTOsImpl(x.head(va * ca), va, ca,
                                  coefficients ? &Cav : nullptr,
                                  coefficients ? &Cac : nullptr));
    out.back().spin = "alpha";
    out.push_back(ChannelNTOsImpl(x.segment(va * ca, vb * cb), vb, cb,
                                  coefficients ? &Cbv : nullptr,
                                  coefficients ? &Cbc : nullptr));
    out.back().spin = "beta";
    return out;
  }
  const tools::EigenSystem* es = nullptr;
  if (type == QMStateType::Singlet) {
    es = &orb.BSESinglets();
  } else if (type == QMStateType::Triplet) {
    es = &orb.BSETriplets();
  } else {
    throw std::runtime_error("NTOs: state type " + type.ToString() +
                             " is not an exciton");
  }
  if (state < 0 || state >= es->eigenvectors().cols()) {
    throw std::runtime_error("NTOs: no exciton " + std::to_string(state + 1) +
                             " of type " + type.ToString());
  }
  x = es->eigenvectors().col(state);
  const Index homo = orb.getHomo();
  const Index nv = homo - vmin + 1;
  const Index nc = cmax - homo;
  if (x.size() != nv * nc) {
    throw std::runtime_error(
        "NTOs: exciton size does not match the BSE window");
  }
  x /= x.norm();
  Eigen::MatrixXd Cv, Cc;
  if (coefficients) {
    const Eigen::MatrixXd C = orb.BSEOrbitals();
    Cv = C.middleCols(vmin, nv);
    Cc = C.middleCols(homo + 1, nc);
  }
  out.push_back(ChannelNTOsImpl(x, nv, nc, coefficients ? &Cv : nullptr,
                                coefficients ? &Cc : nullptr));
  return out;
}
}  // namespace

NTOChannel ChannelNTOs(const Eigen::Ref<const Eigen::VectorXd>& x, Index nv,
                       Index nc, const Eigen::MatrixXd& C_v,
                       const Eigen::MatrixXd& C_c) {
  return ChannelNTOsImpl(x, nv, nc, &C_v, &C_c);
}

NTOChannel ChannelNTOWeights(const Eigen::Ref<const Eigen::VectorXd>& x,
                             Index nv, Index nc, const std::string& spin) {
  NTOChannel ch = ChannelNTOsImpl(x, nv, nc, nullptr, nullptr);
  ch.spin = spin;
  return ch;
}

std::vector<NTOChannel> ExcitonNTOs(const Orbitals& orb, QMStateType type,
                                    Index state) {
  return NTOsImpl(orb, type, state, true);
}

std::vector<NTOChannel> ExcitonNTOWeights(const Orbitals& orb, QMStateType type,
                                          Index state) {
  return NTOsImpl(orb, type, state, false);
}

std::string NTOSummary(const std::vector<NTOChannel>& ntos, double min_weight) {
  double sum = 0.0;
  double sum2 = 0.0;
  for (const NTOChannel& ch : ntos) {
    sum += ch.weights.sum();
    sum2 += ch.weights.squaredNorm();
  }
  // channels with the larger leading weight first
  std::vector<const NTOChannel*> order;
  for (const NTOChannel& ch : ntos) {
    order.push_back(&ch);
  }
  std::stable_sort(order.begin(), order.end(),
                   [](const NTOChannel* a, const NTOChannel* b) {
                     const double wa = a->weights.size() ? a->weights(0) : 0.0;
                     const double wb = b->weights.size() ? b->weights(0) : 0.0;
                     return wa > wb;
                   });
  std::ostringstream os;
  os << std::fixed << std::setprecision(1);
  bool first = true;
  for (const NTOChannel* ch : order) {
    std::ostringstream w;
    w << std::fixed << std::setprecision(1);
    bool any = false;
    for (Index k = 0; k < ch->weights.size(); ++k) {
      const double wk = ch->weights(k) / sum;
      if (wk < min_weight) {
        break;
      }
      w << (any ? " " : "") << 100.0 * wk << "%";
      any = true;
    }
    if (!any) {
      continue;
    }
    os << (first ? "" : " | ") << (ch->spin.empty() ? "" : ch->spin + " ")
       << w.str();
    first = false;
  }
  os << std::setprecision(2) << "  (PR " << (sum2 > 0 ? sum * sum / sum2 : 0.0)
     << ")";
  return os.str();
}

}  // namespace xtp
}  // namespace votca
