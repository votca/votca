/*
 * Copyright 2009-2020 The VOTCA Development Team (http://www.votca.org)
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 *
 *     http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 *
 */
#define BOOST_TEST_MAIN

#define BOOST_TEST_MODULE bse_test

// Standard includes
#include <algorithm>
#include <fstream>

// Third party includes
#include <boost/test/unit_test.hpp>

// Local VOTCA includes
#include "votca/xtp/bse_operator.h"
#include "votca/xtp/bse_operator_uks.h"
#include "votca/xtp/logger.h"
#include "votca/xtp/orbitals.h"
#include "votca/xtp/symmetric_tiles.h"
#include "xtp_libint2.h"
#include <votca/tools/eigenio_matrixmarket.h>
using namespace votca::xtp;
using namespace std;

BOOST_AUTO_TEST_SUITE(bse_operator_test)

BOOST_AUTO_TEST_CASE(bse_operator) {
  libint2::initialize();
  Orbitals orbitals;
  orbitals.QMAtoms().LoadFromFile(std::string(XTP_TEST_DATA_FOLDER) +
                                  "/bse/molecule.xyz");
  orbitals.SetupDftBasis(std::string(XTP_TEST_DATA_FOLDER) + "/bse/3-21G.xml");
  AOBasis aobasis = orbitals.getDftBasis();

  orbitals.setNumberOfOccupiedLevels(4);
  Eigen::MatrixXd& MOs = orbitals.MOs().eigenvectors();
  MOs = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/bse_operator/MOs.mm");

  Eigen::MatrixXd Hqp = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/bse_operator/Hqp.mm");

  Eigen::VectorXd& mo_energy = orbitals.MOs().eigenvalues();
  mo_energy = Eigen::VectorXd::Zero(17);
  mo_energy << -0.612601, -0.341755, -0.341755, -0.341755, 0.137304, 0.16678,
      0.16678, 0.16678, 0.671592, 0.671592, 0.671592, 0.974255, 1.01205,
      1.01205, 1.01205, 1.64823, 19.4429;
  Logger log;
  TCMatrix_gwbse Mmn;
  Mmn.Initialize(aobasis.AOBasisSize(), 0, 16, 0, 16);
  Mmn.Fill(aobasis, aobasis, MOs);

  Eigen::MatrixXd rpa_op = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/bse_operator/rpa_op.mm");

  Eigen::VectorXd epsilon_inv = Eigen::VectorXd::Zero(aobasis.AOBasisSize());
  Mmn.MultiplyRightWithAuxMatrix(rpa_op);
  epsilon_inv << 0.999807798016267, 0.994206065211371, 0.917916768047073,
      0.902913813951883, 0.902913745974602, 0.902913584797742,
      0.853352878674581, 0.853352727016914, 0.853352541699637, 0.79703468058566,
      0.797034577207669, 0.797034400395582, 0.787701833916331,
      0.518976361745313, 0.518975064844033, 0.518973712898761,
      0.459286057710524;

  BSEOperator_Options opt;
  opt.cmax = 8;
  opt.homo = 4;
  opt.qpmin = 0;
  opt.rpamin = 0;
  opt.vmin = 0;

  orbitals.setBSEindices(0, 16);
  HqpOperator Hqp_op(epsilon_inv, Mmn, Hqp);
  Hqp_op.configure(opt);
  const Eigen::MatrixXd identity =
      Eigen::MatrixXd::Identity(Hqp_op.rows(), Hqp_op.cols());
  Eigen::MatrixXd hqp_mat = Hqp_op * identity;

  Eigen::MatrixXd hqp_ref = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/bse_operator/hqp_ref.mm");

  bool check_hqp = hqp_mat.isApprox(hqp_ref, 0.001);
  BOOST_CHECK_EQUAL(check_hqp, true);
  bool check_hqpdiag = hqp_mat.diagonal().isApprox(Hqp_op.diagonal(), 0.001);
  BOOST_CHECK_EQUAL(check_hqpdiag, true);
  HxOperator Hx(epsilon_inv, Mmn, Hqp);
  Hx.configure(opt);
  Eigen::MatrixXd hx_mat = Hx * identity;
  Eigen::MatrixXd hx_ref = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/bse_operator/hx_ref.mm");

  bool check_hx = hx_mat.isApprox(hx_ref, 0.001);
  BOOST_CHECK_EQUAL(check_hx, true);
  if (!check_hx) {
    cout << "hx ref" << endl;
    cout << hx_ref << endl;
    cout << "hx result" << endl;
    cout << hx_mat << endl;
  }

  bool check_hxdiag = hx_mat.diagonal().isApprox(Hx.diagonal(), 0.001);
  BOOST_CHECK_EQUAL(check_hxdiag, true);
  HdOperator Hd(epsilon_inv, Mmn, Hqp);
  Hd.configure(opt);
  Eigen::MatrixXd hd_mat = Hd * identity;

  Eigen::MatrixXd hd_ref = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/bse_operator/hd_ref.mm");

  bool check_hd = hd_mat.isApprox(hd_ref, 0.001);

  if (!check_hd) {
    cout << "hd ref" << endl;
    cout << hd_ref << endl;
    cout << "hd result" << endl;
    cout << hd_mat << endl;
  }
  BOOST_CHECK_EQUAL(check_hd, true);

  bool check_hddiag = hd_mat.diagonal().isApprox(Hd.diagonal(), 0.001);
  BOOST_CHECK_EQUAL(check_hddiag, true);

  Hd2Operator Hd2(epsilon_inv, Mmn, Hqp);
  Hd2.configure(opt);
  Eigen::MatrixXd hd2_mat = Hd2 * identity;
  Eigen::MatrixXd hd2_ref = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/bse_operator/hd2_ref.mm");

  bool check_hd2 = hd2_mat.isApprox(hd2_ref, 0.001);
  if (!check_hd2) {
    cout << "hd2 ref" << endl;
    cout << hd2_ref << endl;
    cout << "hd2 result" << endl;
    cout << hd2_mat << endl;
  }
  BOOST_CHECK_EQUAL(check_hd2, true);
  bool check_hd2diag = hd2_mat.diagonal().isApprox(Hd2.diagonal(), 0.001);
  BOOST_CHECK_EQUAL(check_hd2diag, true);

  libint2::finalize();
}

// For a closed-shell reference with identical alpha and beta orbitals, the
// spin-unrestricted BSE must reproduce the restricted singlet and triplet
// spectra: TDA eigenvalues of A, and the full-BSE excitation energies from
// (A-B)(A+B).
BOOST_AUTO_TEST_CASE(uks_closed_shell_equals_singlets_and_triplets) {
  libint2::initialize();
  Orbitals orbitals;
  orbitals.QMAtoms().LoadFromFile(std::string(XTP_TEST_DATA_FOLDER) +
                                  "/bse/molecule.xyz");
  orbitals.SetupDftBasis(std::string(XTP_TEST_DATA_FOLDER) + "/bse/3-21G.xml");
  AOBasis aobasis = orbitals.getDftBasis();
  orbitals.setNumberOfOccupiedLevels(4);
  Eigen::MatrixXd& MOs = orbitals.MOs().eigenvectors();
  MOs = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/bse_operator/MOs.mm");
  const Eigen::MatrixXd Hqp = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/bse_operator/Hqp.mm");

  TCMatrix_gwbse Mmn;
  Mmn.Initialize(aobasis.AOBasisSize(), 0, 16, 0, 16);
  Mmn.Fill(aobasis, aobasis, MOs);
  const Eigen::MatrixXd rpa_op = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/bse_operator/rpa_op.mm");
  Mmn.MultiplyRightWithAuxMatrix(rpa_op);
  // a strongly screened, non-uniform epsilon^-1, so that W and v differ
  Eigen::VectorXd epsilon_inv(aobasis.AOBasisSize());
  for (votca::Index i = 0; i < epsilon_inv.size(); ++i) {
    epsilon_inv(i) = 0.3 + 0.6 * double(i) / double(epsilon_inv.size());
  }

  BSEOperator_Options opt;
  opt.cmax = 8;
  opt.homo = 4;
  opt.qpmin = 0;
  opt.rpamin = 0;
  opt.vmin = 0;
  BSEOperatorUKS_Options uopt;
  uopt.homo_alpha = opt.homo;
  uopt.homo_beta = opt.homo;
  uopt.rpamin = opt.rpamin;
  uopt.qpmin = opt.qpmin;
  uopt.vmin = opt.vmin;
  uopt.cmax = opt.cmax;

  TCMatrix_gwbse_spin Mspin;
  Mspin.alpha = Mmn;
  Mspin.beta = Mmn;

  auto Dense = [](auto& op) {
    return Eigen::MatrixXd(op *
                           Eigen::MatrixXd::Identity(op.rows(), op.cols()));
  };
  auto Sorted = [](Eigen::VectorXd v) {
    std::sort(v.data(), v.data() + v.size());
    return v;
  };
  auto Concat = [](const Eigen::VectorXd& a, const Eigen::VectorXd& b) {
    Eigen::VectorXd c(a.size() + b.size());
    c << a, b;
    return c;
  };
  // squared full-BSE excitation energies, eigenvalues of (A-B)(A+B)
  auto FullBSESquared = [](const Eigen::MatrixXd& A, const Eigen::MatrixXd& B) {
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> amb(A - B);
    const Eigen::MatrixXd root = amb.operatorSqrt();
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(root * (A + B) * root);
    return Eigen::VectorXd(es.eigenvalues());
  };

  SingletOperator_TDA singlet_A(epsilon_inv, Mmn, Hqp);
  singlet_A.configure(opt);
  TripletOperator_TDA triplet_A(epsilon_inv, Mmn, Hqp);
  triplet_A.configure(opt);
  SingletOperator_BTDA_B singlet_B(epsilon_inv, Mmn, Hqp);
  singlet_B.configure(opt);
  BSE_OPERATOR<0, 0, 0, 1> triplet_B(epsilon_inv, Mmn, Hqp);
  triplet_B.configure(opt);

  ExcitonUKSOperator_TDA uks_A(epsilon_inv, Mspin, Hqp, Hqp);
  uks_A.configure(uopt);
  ExcitonUKSOperator_BTDA_B uks_B(epsilon_inv, Mspin, Hqp, Hqp);
  uks_B.configure(uopt);

  const Eigen::MatrixXd SA = Dense(singlet_A);
  const Eigen::MatrixXd TA = Dense(triplet_A);
  const Eigen::MatrixXd SB = Dense(singlet_B);
  const Eigen::MatrixXd TB = Dense(triplet_B);
  const Eigen::MatrixXd UA = Dense(uks_A);
  const Eigen::MatrixXd UB = Dense(uks_B);
  BOOST_REQUIRE_EQUAL(UA.rows(), 2 * SA.rows());
  BOOST_CHECK_SMALL((UA - UA.transpose()).cwiseAbs().maxCoeff(), 1e-12);
  BOOST_CHECK_SMALL((UB - UB.transpose()).cwiseAbs().maxCoeff(), 1e-12);
  BOOST_CHECK_SMALL((uks_A.diagonal() - UA.diagonal()).cwiseAbs().maxCoeff(),
                    1e-12);

  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es_s(SA);
  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es_t(TA);
  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es_u(UA);
  const Eigen::VectorXd tda_ref =
      Sorted(Concat(es_s.eigenvalues(), es_t.eigenvalues()));
  const Eigen::VectorXd tda_uks = Sorted(es_u.eigenvalues());
  BOOST_CHECK_SMALL((tda_uks - tda_ref).cwiseAbs().maxCoeff(), 1e-10);

  const Eigen::VectorXd full_ref =
      Sorted(Concat(FullBSESquared(SA, SB), FullBSESquared(TA, TB)));
  const Eigen::VectorXd full_uks = Sorted(FullBSESquared(UA, UB));
  BOOST_CHECK_SMALL((full_uks - full_ref).cwiseAbs().maxCoeff(), 1e-10);
  libint2::finalize();
}

// Open shell (homo_alpha != homo_beta, different alpha and beta orbitals):
// the UKS operators against the explicit sums of the unrestricted kernel,
//   A(ia s, jb s') = delta_ss' [Hqp_s(a,b) delta_ij - Hqp_s(i,j) delta_ab
//                    - sum_P M_a(b,P) w_P M_i(j,P)] + sum_P M_i(a,P) M_j(b,P)
//   B(ia s, jb s') = sum_P M_i(a,P) M_j(b,P)
//                    - delta_ss' sum_P M_a(j,P) w_P M_i(b,P),
// with and without the kept direct terms.
BOOST_AUTO_TEST_CASE(uks_open_shell_operators_equal_explicit_sums) {
  libint2::initialize();
  Orbitals orbitals;
  orbitals.QMAtoms().LoadFromFile(std::string(XTP_TEST_DATA_FOLDER) +
                                  "/bse/molecule.xyz");
  orbitals.SetupDftBasis(std::string(XTP_TEST_DATA_FOLDER) + "/bse/3-21G.xml");
  AOBasis aobasis = orbitals.getDftBasis();
  const Eigen::MatrixXd MOs = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/bse_operator/MOs.mm");
  // beta orbitals: a rotation of the alpha ones, so that the spins differ
  std::srand(7);
  const votca::Index nmo = MOs.cols();
  const Eigen::MatrixXd U = (Eigen::MatrixXd::Identity(nmo, nmo) +
                             0.2 * Eigen::MatrixXd::Random(nmo, nmo))
                                .householderQr()
                                .householderQ();
  const Eigen::MatrixXd MOs_beta = MOs * U;
  TCMatrix_gwbse_spin M;
  M.alpha.Initialize(aobasis.AOBasisSize(), 0, 16, 0, 16);
  M.alpha.Fill(aobasis, aobasis, MOs);
  M.beta.Initialize(aobasis.AOBasisSize(), 0, 16, 0, 16);
  M.beta.Fill(aobasis, aobasis, MOs_beta);
  Eigen::VectorXd w(aobasis.AOBasisSize());
  for (votca::Index i = 0; i < w.size(); ++i) {
    w(i) = 0.3 + 0.6 * double(i) / double(w.size());
  }
  BSEOperatorUKS_Options opt;
  opt.homo_alpha = 4;
  opt.homo_beta = 3;
  opt.rpamin = 0;
  opt.qpmin = 0;
  opt.vmin = 1;
  opt.cmax = 9;
  const votca::Index nlev = opt.cmax - opt.vmin + 1;
  Eigen::MatrixXd Hqp_a = Eigen::MatrixXd::Random(nlev, nlev);
  Hqp_a = (Hqp_a + Hqp_a.transpose()).eval();
  Eigen::MatrixXd Hqp_b = Eigen::MatrixXd::Random(nlev, nlev);
  Hqp_b = (Hqp_b + Hqp_b.transpose()).eval();

  struct Block {
    const TCMatrix_gwbse* M;
    const Eigen::MatrixXd* Hqp;
    votca::Index homo, nv, nc, offset;
  };
  const votca::Index nv_a = opt.homo_alpha - opt.vmin + 1;
  const votca::Index nc_a = opt.cmax - opt.homo_alpha;
  const votca::Index nv_b = opt.homo_beta - opt.vmin + 1;
  const votca::Index nc_b = opt.cmax - opt.homo_beta;
  const std::array<Block, 2> blocks{
      Block{&M.alpha, &Hqp_a, opt.homo_alpha, nv_a, nc_a, 0},
      Block{&M.beta, &Hqp_b, opt.homo_beta, nv_b, nc_b, nv_a * nc_a}};
  const votca::Index n = nv_a * nc_a + nv_b * nc_b;
  Eigen::MatrixXd A = Eigen::MatrixXd::Zero(n, n);
  Eigen::MatrixXd B = Eigen::MatrixXd::Zero(n, n);
  for (std::size_t s1 = 0; s1 < 2; ++s1) {
    const Block& b1 = blocks[s1];
    for (std::size_t s2 = 0; s2 < 2; ++s2) {
      const Block& b2 = blocks[s2];
      for (votca::Index i = 0; i < b1.nv; ++i) {
        for (votca::Index a = 0; a < b1.nc; ++a) {
          const votca::Index I = opt.vmin + i;  // MO indices (rpamin = 0)
          const votca::Index Aa = b1.homo + 1 + a;
          const votca::Index r = b1.offset + i * b1.nc + a;
          for (votca::Index j = 0; j < b2.nv; ++j) {
            for (votca::Index b = 0; b < b2.nc; ++b) {
              const votca::Index J = opt.vmin + j;
              const votca::Index Bb = b2.homo + 1 + b;
              const votca::Index c = b2.offset + j * b2.nc + b;
              const double x = (*b1.M)[I].row(Aa).dot((*b2.M)[J].row(Bb));
              double a_rc = x;
              double b_rc = x;
              if (s1 == s2) {
                const auto& Mm = *b1.M;
                const Eigen::MatrixXd& H = *b1.Hqp;
                // Hqp rows: occupied vmin..homo, then the virtuals
                if (i == j) {
                  a_rc += H(b1.nv + a, b1.nv + b);
                }
                if (a == b) {
                  a_rc -= H(i, j);
                }
                a_rc -= (Mm[Aa].row(Bb).array() * w.transpose().array() *
                         Mm[I].row(J).array())
                            .sum();
                b_rc -= (Mm[Aa].row(J).array() * w.transpose().array() *
                         Mm[I].row(Bb).array())
                            .sum();
              }
              A(r, c) = a_rc;
              B(r, c) = b_rc;
            }
          }
        }
      }
    }
  }
  auto Dense = [](auto& op) {
    return Eigen::MatrixXd(op *
                           Eigen::MatrixXd::Identity(op.rows(), op.cols()));
  };
  for (bool cached : {false, true}) {
    ExcitonUKSOperator_TDA uA(w, M, Hqp_a, Hqp_b);
    ExcitonUKSOperator_BTDA_B uB(w, M, Hqp_a, Hqp_b);
    if (cached) {
      uA.set_direct_caches(std::make_shared<SymmetricTiles>(),
                           std::make_shared<SymmetricTiles>());
      uB.set_direct_caches(std::make_shared<SymmetricTiles>(),
                           std::make_shared<SymmetricTiles>());
    }
    uA.configure(opt);
    uB.configure(opt);
    BOOST_REQUIRE_EQUAL(uA.rows(), n);
    const Eigen::MatrixXd DA = Dense(uA);
    const Eigen::MatrixXd DB = Dense(uB);
    BOOST_CHECK_SMALL((DA - A).cwiseAbs().maxCoeff(), 1e-12);
    BOOST_CHECK_SMALL((DB - B).cwiseAbs().maxCoeff(), 1e-12);
    BOOST_CHECK_SMALL((uA.diagonal() - A.diagonal()).cwiseAbs().maxCoeff(),
                      1e-12);
    BOOST_CHECK_SMALL((uB.diagonal() - B.diagonal()).cwiseAbs().maxCoeff(),
                      1e-12);
  }
  libint2::finalize();
}

// The cached dense direct term must give the same products as the row loop.
BOOST_AUTO_TEST_CASE(direct_term_cache_equals_row_loop) {
  libint2::initialize();
  Orbitals orbitals;
  orbitals.QMAtoms().LoadFromFile(std::string(XTP_TEST_DATA_FOLDER) +
                                  "/bse/molecule.xyz");
  orbitals.SetupDftBasis(std::string(XTP_TEST_DATA_FOLDER) + "/bse/3-21G.xml");
  AOBasis aobasis = orbitals.getDftBasis();
  orbitals.setNumberOfOccupiedLevels(4);
  Eigen::MatrixXd& MOs = orbitals.MOs().eigenvectors();
  MOs = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/bse_operator/MOs.mm");
  const Eigen::MatrixXd Hqp = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/bse_operator/Hqp.mm");
  TCMatrix_gwbse Mmn;
  Mmn.Initialize(aobasis.AOBasisSize(), 0, 16, 0, 16);
  Mmn.Fill(aobasis, aobasis, MOs);
  Eigen::VectorXd epsilon_inv(aobasis.AOBasisSize());
  for (votca::Index i = 0; i < epsilon_inv.size(); ++i) {
    epsilon_inv(i) = 0.3 + 0.6 * double(i) / double(epsilon_inv.size());
  }
  BSEOperator_Options opt;
  opt.cmax = 8;
  opt.homo = 4;
  opt.qpmin = 0;
  opt.rpamin = 0;
  opt.vmin = 0;

  std::srand(9);
  auto Compare = [&](auto& plain, auto& cached) {
    plain.configure(opt);
    cached.configure(opt);
    cached.set_direct_cache(std::make_shared<SymmetricTiles>());
    const Eigen::MatrixXd X = Eigen::MatrixXd::Random(plain.rows(), 5);
    const Eigen::MatrixXd ref = plain.matmul(X);
    const Eigen::MatrixXd first = cached.matmul(X);
    BOOST_CHECK(cached.direct_term_cached());
    BOOST_CHECK(!plain.direct_term_cached());
    const Eigen::MatrixXd second = cached.matmul(X);
    BOOST_CHECK_SMALL((first - ref).cwiseAbs().maxCoeff(), 1e-13);
    BOOST_CHECK_SMALL((second - ref).cwiseAbs().maxCoeff(), 1e-13);
  };
  SingletOperator_TDA s_plain(epsilon_inv, Mmn, Hqp);
  SingletOperator_TDA s_cached(epsilon_inv, Mmn, Hqp);
  Compare(s_plain, s_cached);
  SingletOperator_BTDA_B b_plain(epsilon_inv, Mmn, Hqp);
  SingletOperator_BTDA_B b_cached(epsilon_inv, Mmn, Hqp);
  Compare(b_plain, b_cached);

  // one kept Hd shared by the singlet and triplet A and the analysis
  // operator, built once; Hd2 shared by B and its analysis operator; a
  // cache holding the other term is refused
  auto hd = std::make_shared<SymmetricTiles>();
  auto hd2 = std::make_shared<SymmetricTiles>();
  const Eigen::MatrixXd X = Eigen::MatrixXd::Random(s_plain.rows(), 3);
  auto CheckShared = [&](auto& plain, auto& shared,
                         std::shared_ptr<SymmetricTiles> cache) {
    plain.configure(opt);
    shared.configure(opt);
    shared.set_direct_cache(cache);
    BOOST_CHECK_SMALL(
        (shared.matmul(X) - plain.matmul(X)).cwiseAbs().maxCoeff(), 1e-13);
  };
  SingletOperator_TDA s1(epsilon_inv, Mmn, Hqp), s2(epsilon_inv, Mmn, Hqp);
  CheckShared(s1, s2, hd);
  BOOST_CHECK(hd->built());  // the next operators use it as it is
  TripletOperator_TDA t1(epsilon_inv, Mmn, Hqp), t2(epsilon_inv, Mmn, Hqp);
  CheckShared(t1, t2, hd);
  HdOperator d1(epsilon_inv, Mmn, Hqp), d2(epsilon_inv, Mmn, Hqp);
  CheckShared(d1, d2, hd);
  SingletOperator_BTDA_B b1(epsilon_inv, Mmn, Hqp), b2(epsilon_inv, Mmn, Hqp);
  CheckShared(b1, b2, hd2);
  Hd2Operator e1(epsilon_inv, Mmn, Hqp), e2(epsilon_inv, Mmn, Hqp);
  CheckShared(e1, e2, hd2);
  Hd2Operator wrong(epsilon_inv, Mmn, Hqp);
  wrong.configure(opt);
  auto fresh_hd = std::make_shared<SymmetricTiles>();
  fresh_hd->Allocate(s1.rows(), HdOperator::DirectKind());
  wrong.set_direct_cache(fresh_hd);
  BOOST_CHECK_THROW(wrong.matmul(X), std::runtime_error);
  libint2::finalize();
}

// Lower-triangle tile storage: products and elements equal those of the
// dense symmetric matrix, for sizes that are and are not multiples of the
// tile size, and the byte count matches the tiles.
BOOST_AUTO_TEST_CASE(symmetric_tiles_equal_dense) {
  std::srand(5);
  BOOST_CHECK_EQUAL(SymmetricTiles::Bytes(37, 8), 8.0 * 825.0);
  for (votca::Index n : {1, 16, 37}) {
    Eigen::MatrixXd A = Eigen::MatrixXd::Random(n, n);
    A = (A + A.transpose()).eval();
    SymmetricTiles S;
    S.Allocate(n, 1, 8);
    for (votca::Index r = 0; r < n; ++r) {
      const Eigen::VectorXd row = A.row(r).transpose();
      S.SetRowLower(r, row.data());
    }
    BOOST_CHECK(!S.built());
    S.FinishBuild();
    BOOST_CHECK(S.built());
    double maxdiff = 0.0;
    for (votca::Index i = 0; i < n; ++i) {
      for (votca::Index j = 0; j < n; ++j) {
        maxdiff = std::max(maxdiff, std::abs(S(i, j) - A(i, j)));
      }
    }
    BOOST_CHECK_EQUAL(maxdiff, 0.0);
    const Eigen::MatrixXd X = Eigen::MatrixXd::Random(n, 4);
    BOOST_CHECK_SMALL((S.Multiply(X, -2.0) + 2.0 * A * X).cwiseAbs().maxCoeff(),
                      1e-13);
  }
}

// The block kernel of the direct term (all v1 for one c1 at a time) must give
// the same products as the row kernel, for the direct (cd) and coupling (cd2)
// parts and for BSE windows that do not start at the lowest level.
BOOST_AUTO_TEST_CASE(direct_term_blocks_equal_rows) {
  libint2::initialize();
  Orbitals orbitals;
  orbitals.QMAtoms().LoadFromFile(std::string(XTP_TEST_DATA_FOLDER) +
                                  "/bse/molecule.xyz");
  orbitals.SetupDftBasis(std::string(XTP_TEST_DATA_FOLDER) + "/bse/3-21G.xml");
  AOBasis aobasis = orbitals.getDftBasis();
  Eigen::MatrixXd MOs = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/bse_operator/MOs.mm");
  const Eigen::MatrixXd Hqp_full =
      votca::tools::EigenIO_MatrixMarket::ReadMatrix(
          std::string(XTP_TEST_DATA_FOLDER) + "/bse_operator/Hqp.mm");
  Eigen::VectorXd epsilon_inv(aobasis.AOBasisSize());
  for (votca::Index i = 0; i < epsilon_inv.size(); ++i) {
    epsilon_inv(i) = 0.3 + 0.6 * double(i) / double(epsilon_inv.size());
  }
  std::srand(11);
  for (votca::Index rpamin : {0, 1}) {
    TCMatrix_gwbse Mmn;
    Mmn.Initialize(aobasis.AOBasisSize(), rpamin, 16, rpamin, 16);
    Mmn.Fill(aobasis, aobasis, MOs);
    for (auto [vmin, cmax] : {std::pair<votca::Index, votca::Index>{1, 8},
                              std::pair<votca::Index, votca::Index>{2, 13}}) {
      BSEOperator_Options opt;
      opt.cmax = cmax;
      opt.homo = 4;
      opt.qpmin = vmin;
      opt.rpamin = rpamin;
      opt.vmin = vmin;
      const votca::Index nqp = cmax - vmin + 1;
      const Eigen::MatrixXd Hqp = Hqp_full.topLeftCorner(nqp, nqp);
      auto Compare = [&](auto& rows, auto& blocks) {
        rows.configure(opt);
        blocks.configure(opt);
        rows.use_row_kernel(true);
        const Eigen::MatrixXd X = Eigen::MatrixXd::Random(rows.rows(), 7);
        const Eigen::MatrixXd ref = rows.matmul(X);
        const Eigen::MatrixXd first = blocks.matmul(X);
        const Eigen::MatrixXd second = blocks.matmul(X);  // stacked reused
        BOOST_CHECK_SMALL((first - ref).cwiseAbs().maxCoeff(),
                          1e-12 * ref.cwiseAbs().maxCoeff());
        BOOST_CHECK_SMALL((second - ref).cwiseAbs().maxCoeff(),
                          1e-12 * ref.cwiseAbs().maxCoeff());
      };
      SingletOperator_TDA s_rows(epsilon_inv, Mmn, Hqp);
      SingletOperator_TDA s_blocks(epsilon_inv, Mmn, Hqp);
      Compare(s_rows, s_blocks);
      SingletOperator_BTDA_B b_rows(epsilon_inv, Mmn, Hqp);
      SingletOperator_BTDA_B b_blocks(epsilon_inv, Mmn, Hqp);
      Compare(b_rows, b_blocks);
      Hd2Operator d2_rows(epsilon_inv, Mmn, Hqp);
      Hd2Operator d2_blocks(epsilon_inv, Mmn, Hqp);
      Compare(d2_rows, d2_blocks);
    }
  }
  libint2::finalize();
}

BOOST_AUTO_TEST_SUITE_END()
