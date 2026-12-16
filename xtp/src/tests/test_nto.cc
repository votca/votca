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
#define BOOST_TEST_MAIN

#define BOOST_TEST_MODULE nto_test

// Third party includes
#include <boost/test/unit_test.hpp>

// Local VOTCA includes
#include "votca/xtp/nto.h"
#include "votca/xtp/orbitals.h"

using namespace votca::xtp;
using votca::Index;

BOOST_AUTO_TEST_SUITE(nto_test)

namespace {
// T = 0.8 u1 v1^T + 0.6 u2 v2^T with orthonormal u (3) and v (4), stored
// column-major (c, v) as the BSE vectors
Eigen::VectorXd TwoPairAmplitudes(Eigen::MatrixXd& U, Eigen::MatrixXd& V) {
  U = Eigen::MatrixXd::Zero(3, 2);
  V = Eigen::MatrixXd::Zero(4, 2);
  U.col(0) << 1, 1, 0;
  U.col(1) << 1, -1, 1;
  V.col(0) << 0, 1, 1, 0;
  V.col(1) << 1, 0, 0, 1;
  U.colwise().normalize();
  V.colwise().normalize();
  const Eigen::MatrixXd T = 0.8 * U.col(0) * V.col(0).transpose() +
                            0.6 * U.col(1) * V.col(1).transpose();
  const Eigen::MatrixXd Tt = T.transpose();  // (c, v)
  return Eigen::Map<const Eigen::VectorXd>(Tt.data(), Tt.size());
}
}  // namespace

BOOST_AUTO_TEST_CASE(channel_svd) {
  Eigen::MatrixXd U, V;
  const Eigen::VectorXd x = TwoPairAmplitudes(U, V);
  const Eigen::MatrixXd C = Eigen::MatrixXd::Identity(7, 7);
  const NTOChannel ch = ChannelNTOs(x, 3, 4, C.leftCols(3), C.rightCols(4));
  BOOST_REQUIRE_EQUAL(ch.weights.size(), 3);
  BOOST_CHECK_CLOSE(ch.weights(0), 0.64, 1e-8);
  BOOST_CHECK_CLOSE(ch.weights(1), 0.36, 1e-8);
  BOOST_CHECK_SMALL(ch.weights(2), 1e-12);
  // hole = C_v u1 (up to sign), particle = C_c v1
  Eigen::VectorXd h = Eigen::VectorXd::Zero(7);
  h.head(3) = U.col(0);
  Eigen::VectorXd p = Eigen::VectorXd::Zero(7);
  p.tail(4) = V.col(0);
  BOOST_CHECK_CLOSE(std::abs(ch.hole.col(0).dot(h)), 1.0, 1e-8);
  BOOST_CHECK_CLOSE(std::abs(ch.particle.col(0).dot(p)), 1.0, 1e-8);
  // the pair reproduces T: sum_k sigma_k hole_k particle_k^T
  const Eigen::MatrixXd T = ch.hole.topRows(3) *
                            ch.weights.cwiseSqrt().asDiagonal() *
                            ch.particle.bottomRows(4).transpose();
  const Eigen::MatrixXd Tt = T.transpose();
  BOOST_CHECK((Eigen::Map<const Eigen::VectorXd>(Tt.data(), Tt.size()) - x)
                  .cwiseAbs()
                  .maxCoeff() < 1e-12);
}

BOOST_AUTO_TEST_CASE(uks_exciton_and_summary) {
  // UKS exciton: alpha channel 2 occ x 3 virt (10 %, one pair), beta
  // channel 1 occ x 4 virt (90 %), nmo = 5, BSE window all levels
  Orbitals orb;
  orb.setNumberOfAlphaElectrons(2);
  orb.setNumberOfBetaElectrons(1);
  orb.setBSEindices(0, 4);
  orb.MOs().eigenvectors() = Eigen::MatrixXd::Identity(5, 5);
  orb.MOs().eigenvalues() = Eigen::VectorXd::LinSpaced(5, -1.0, 1.0);
  orb.MOs_beta() = orb.MOs();
  Eigen::VectorXd x = Eigen::VectorXd::Zero(2 * 3 + 1 * 4);
  // alpha (c, v) column-major: v = 1, c = 0 -> index 3
  x(3) = std::sqrt(0.1);
  // beta: v = 0, c = 2 -> index 6 + 2
  x(8) = std::sqrt(0.9);
  orb.BSEUKS().eigenvalues() = Eigen::VectorXd::Ones(1);
  orb.BSEUKS().eigenvectors() = 2.0 * x;  // normalization is redone
  const std::vector<NTOChannel> ntos =
      ExcitonNTOs(orb, QMStateType(QMStateType::ExcitonUKS), 0);
  BOOST_REQUIRE_EQUAL(ntos.size(), 2);
  BOOST_CHECK_EQUAL(ntos[0].spin, "alpha");
  BOOST_CHECK_CLOSE(ntos[0].weights(0), 0.1, 1e-8);
  BOOST_CHECK_CLOSE(ntos[1].weights(0), 0.9, 1e-8);
  // beta hole is MO 0, particle MO 3 (= LUMO+2 of beta)
  BOOST_CHECK_CLOSE(std::abs(ntos[1].hole(0, 0)), 1.0, 1e-8);
  BOOST_CHECK_CLOSE(std::abs(ntos[1].particle(3, 0)), 1.0, 1e-8);
  const std::string s = NTOSummary(ntos);
  BOOST_TEST_MESSAGE(s);
  BOOST_CHECK(s.find("beta 90.0%") == 0);
  BOOST_CHECK(s.find("alpha 10.0%") != std::string::npos);
  BOOST_CHECK(s.find("PR 1.22") != std::string::npos);
  // weights only
  const std::vector<NTOChannel> w =
      ExcitonNTOWeights(orb, QMStateType(QMStateType::ExcitonUKS), 0);
  BOOST_CHECK_CLOSE(w[1].weights(0), 0.9, 1e-8);
  BOOST_CHECK_EQUAL(w[1].hole.size(), 0);
}

BOOST_AUTO_TEST_SUITE_END()
