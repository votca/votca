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

#define BOOST_TEST_MODULE sigma_ppmk_test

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

BOOST_AUTO_TEST_SUITE(sigma_ppmk_test)

// K = 1 at fit_nu 0.5 Ha without mode coupling is the plasmon-pole model.
BOOST_AUTO_TEST_CASE(ppmk_one_pole_equals_ppm) {
  libint2::initialize();
  System s1, s2;  // ppm and ppmk rotate their own integrals
  RPA rpa1(s1.log, s1.Mmn), rpa2(s2.log, s2.Mmn);
  for (RPA* r : {&rpa1, &rpa2}) {
    r->setRPAInputEnergies(s1.mo_energy);
    r->configure(4, 0, 16);
  }
  std::unique_ptr<Sigma_base> ppm = SigmaFactory().Create("ppm", s1.Mmn, rpa1);
  ppm->configure(s1.Options());
  ppm->PrepareScreening();
  Sigma_base::options opt = s2.Options();
  opt.ppmk_poles = 1;
  opt.ppmk_nu = 0.5;
  opt.ppmk_offdiagonal = false;
  std::unique_ptr<Sigma_base> ppmk =
      SigmaFactory().Create("ppmk", s2.Mmn, rpa2);
  ppmk->configure(opt);
  ppmk->PrepareScreening();

  const Eigen::VectorXd w = s1.mo_energy;
  const double d_diag =
      (ppm->CalcCorrelationDiag(w) - ppmk->CalcCorrelationDiag(w))
          .cwiseAbs()
          .maxCoeff();
  const double d_off =
      (ppm->CalcCorrelationOffDiag(w) - ppmk->CalcCorrelationOffDiag(w))
          .cwiseAbs()
          .maxCoeff();
  double d_der = 0.0;
  for (Index n = 0; n < 17; ++n) {
    d_der = std::max(
        d_der, std::abs(ppm->CalcCorrelationDiagElementDerivative(n, w(n)) -
                        ppmk->CalcCorrelationDiagElementDerivative(n, w(n))));
  }
  if (d_diag > 1e-8 || d_off > 1e-8 || d_der > 1e-7) {
    std::cout << "ppmk(K=1) - ppm: diag " << d_diag << " offdiag " << d_off
              << " derivative " << d_der << std::endl;
  }
  BOOST_CHECK_LT(d_diag, 1e-8);
  BOOST_CHECK_LT(d_off, 1e-8);
  BOOST_CHECK_LT(d_der, 1e-7);
  libint2::finalize();
}

// With K poles and the mode coupling: batched and single evaluations agree,
// the off-diagonal matrix agrees with its elements, and the SRG form has the
// diagonal of the eta form for large s.
BOOST_AUTO_TEST_CASE(ppmk_consistency) {
  libint2::initialize();
  System s;
  RPA rpa(s.log, s.Mmn);
  rpa.setRPAInputEnergies(s.mo_energy);
  rpa.configure(4, 0, 16);
  Sigma_base::options opt = s.Options();
  opt.ppmk_poles = 2;
  std::unique_ptr<Sigma_base> sigma = SigmaFactory().Create("ppmk", s.Mmn, rpa);
  sigma->configure(opt);
  sigma->PrepareScreening();

  Eigen::VectorXd freqs(5);
  freqs << -0.4, -0.1, 0.05, 0.3, 0.9;
  double d_batch = 0.0;
  for (Index n = 0; n < 17; ++n) {
    const Eigen::VectorXd b = sigma->CalcCorrelationDiagElements(n, freqs);
    for (Index k = 0; k < freqs.size(); ++k) {
      d_batch = std::max(
          d_batch,
          std::abs(b(k) - sigma->CalcCorrelationDiagElement(n, freqs(k))));
    }
  }
  BOOST_CHECK_LT(d_batch, 1e-10);

  const Eigen::VectorXd w = s.mo_energy;
  const Eigen::MatrixXd off = sigma->CalcCorrelationOffDiag(w);
  double d_off = 0.0;
  for (Index n1 = 0; n1 < 17; ++n1) {
    for (Index n2 = 0; n2 < 17; ++n2) {
      if (n1 != n2) {
        d_off = std::max(
            d_off, std::abs(off(n1, n2) - sigma->CalcCorrelationOffDiagElement(
                                              n1, n2, w(n1), w(n2))));
      }
    }
  }
  BOOST_CHECK_LT(d_off, 1e-10);

  // SRG diagonal: (1 - exp(-2 s d^2)) / d, for large s the eta -> 0 limit
  // of the diagonal (compare with eta = 1e-9; the screening stays)
  const Eigen::VectorXd w_shift = w.array() + 0.0123;  // away from poles
  const Eigen::MatrixXd srg = sigma->CalcCorrelationSRG(w_shift, 1e10);
  opt.eta = 1e-9;
  sigma->configure(opt);
  double d_srg = 0.0;
  for (Index n = 0; n < 17; ++n) {
    const double ref = sigma->CalcCorrelationDiagElement(n, w_shift(n));
    d_srg = std::max(d_srg, std::abs(srg(n, n) - ref) / (1.0 + std::abs(ref)));
  }
  if (d_batch > 1e-10 || d_off > 1e-10 || d_srg > 1e-8) {
    std::cout << "batch " << d_batch << " offdiag " << d_off << " srg " << d_srg
              << std::endl;
  }
  BOOST_CHECK_LT(d_srg, 1e-8);
  libint2::finalize();
}

BOOST_AUTO_TEST_SUITE_END()
