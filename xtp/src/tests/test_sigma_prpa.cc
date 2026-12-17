/*
 * Copyright 2009-2026 The VOTCA Development Team (http://www.votca.org)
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
#include "votca/xtp/sigma_base.h"
#include "xtp_libint2.h"
#define BOOST_TEST_MAIN

#define BOOST_TEST_MODULE sigma_test
#define BOOST_TEST_MAIN

#define BOOST_TEST_MODULE sigma_prpa_test

// Standard includes
#include <iostream>

// Third party includes
#include <boost/test/unit_test.hpp>

// VOTCA includes
#include <votca/tools/eigenio_matrixmarket.h>

// Local VOTCA includes
#include "votca/xtp/aobasis.h"
#include "votca/xtp/orbitals.h"
#include "votca/xtp/rpa.h"
#include "votca/xtp/sigma_base.h"
#include "votca/xtp/sigmafactory.h"
#include "votca/xtp/threecenter.h"
#include "votca/xtp/vc2index.h"
#include "xtp_libint2.h"

using namespace votca::xtp;
using namespace votca;

namespace {

// the sigma_exact test system: 17 MOs, homo 4, 60 transitions
struct System {
  Orbitals orbitals;
  AOBasis aobasis;
  Eigen::VectorXd mo_energy = Eigen::VectorXd::Zero(17);
  TCMatrix_gwbse Mmn;
  Logger log;
  System() {
    orbitals.QMAtoms().LoadFromFile(std::string(XTP_TEST_DATA_FOLDER) +
                                    "/sigma_exact/molecule.xyz");
    BasisSet basis;
    basis.Load(std::string(XTP_TEST_DATA_FOLDER) + "/sigma_exact/3-21G.xml");
    aobasis.Fill(basis, orbitals.QMAtoms());
    mo_energy << 0.0468207, 0.0907801, 0.0907801, 0.104563, 0.592491, 0.663355,
        0.663355, 0.768373, 1.69292, 1.97724, 1.97724, 2.50877, 2.98732, 3.4418,
        3.4418, 4.81084, 17.1838;
    Eigen::MatrixXd MOs = tools::EigenIO_MatrixMarket::ReadMatrix(
        std::string(XTP_TEST_DATA_FOLDER) + "/sigma_exact/MOs.mm");
    Mmn.Initialize(aobasis.AOBasisSize(), 0, 16, 0, 16);
    Mmn.Fill(aobasis, aobasis, MOs);
  }
  Sigma_base::options Options() const {
    Sigma_base::options opt;
    opt.homo = 4;
    opt.qpmin = 0;
    opt.qpmax = 16;
    opt.rpamin = 0;
    opt.rpamax = 16;
    opt.eta = 1e-3;
    return opt;
  }
};

}  // namespace

BOOST_AUTO_TEST_SUITE(sigma_prpa_test)

// With 2K x aux >= the number of transitions and no truncation the projected
// subspace is the whole transition space: prpa equals exact.
BOOST_AUTO_TEST_CASE(prpa_full_space_equals_exact) {
  libint2::initialize();
  System s;
  RPA rpa(s.log, s.Mmn);
  rpa.setRPAInputEnergies(s.mo_energy);
  rpa.configure(4, 0, 16);

  std::unique_ptr<Sigma_base> exact =
      SigmaFactory().Create("exact", s.Mmn, rpa);
  exact->configure(s.Options());
  exact->PrepareScreening();
  Eigen::MatrixXd c_exact = exact->CalcCorrelationOffDiag(s.mo_energy);
  c_exact.diagonal() = exact->CalcCorrelationDiag(s.mo_energy);

  Sigma_base::options opt = s.Options();
  opt.prpa_poles = 3;  // 6 x aux >= 60 transitions
  opt.prpa_tol = 0.0;
  std::unique_ptr<Sigma_base> prpa = SigmaFactory().Create("prpa", s.Mmn, rpa);
  prpa->configure(opt);
  prpa->PrepareScreening();
  Eigen::MatrixXd c = prpa->CalcCorrelationOffDiag(s.mo_energy);
  c.diagonal() = prpa->CalcCorrelationDiag(s.mo_energy);

  const double dev = (c - c_exact).cwiseAbs().maxCoeff();
  if (dev > 1e-7) {
    std::cout << "prpa - exact max " << dev << std::endl
              << prpa->ScreeningSummary() << std::endl;
  }
  BOOST_CHECK_LT(dev, 1e-7);
  libint2::finalize();
}

// In a truncated subspace W_c(i nu) is still exact at the frequencies.
BOOST_AUTO_TEST_CASE(prpa_interpolates_w) {
  libint2::initialize();
  System s;
  RPA rpa(s.log, s.Mmn);
  rpa.setRPAInputEnergies(s.mo_energy);
  rpa.configure(4, 0, 16);
  Eigen::VectorXd freq(2);
  freq << 0.0, 1.0;  // K = 1: a subspace of at most 2 x aux < 60
  const RPA::rpa_eigensolution sol = rpa.Diagonalize_H2p_Projected(freq, 1e-6);
  BOOST_CHECK_LT(sol.omega.size(), 60);
  BOOST_CHECK_GT(sol.omega.minCoeff(), 0.0);

  // Z = M^T (X+Y), rows of M as the transitions of the RPA
  const Index n_occ = 5, n_unocc = 12;
  Eigen::MatrixXd M(n_occ * n_unocc, s.Mmn.auxsize());
  vc2index vc(0, 0, n_unocc);
  for (Index v = 0; v < n_occ; ++v) {
    M.middleRows(vc.I(v, 0), n_unocc) = s.Mmn[v].middleRows(n_occ, n_unocc);
  }
  const Eigen::MatrixXd Z = M.transpose() * sol.XpY;
  for (Index l = 0; l < freq.size(); ++l) {
    const double nu = freq(l);
    const Eigen::VectorXd g =
        (4.0 * sol.omega.array() / (nu * nu + sol.omega.array().square()))
            .matrix();
    const Eigen::MatrixXd W = -Z * g.asDiagonal() * Z.transpose();
    Eigen::MatrixXd W_ref = rpa.calculate_epsilon_i(nu).inverse();
    W_ref.diagonal().array() -= 1.0;
    const double dev = (W - W_ref).cwiseAbs().maxCoeff();
    if (dev > 1e-8) {
      std::cout << "W at nu " << nu << ": max dev " << dev << std::endl;
    }
    BOOST_CHECK_LT(dev, 1e-8);
  }
  libint2::finalize();
}

BOOST_AUTO_TEST_SUITE_END()
