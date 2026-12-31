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
#include "votca/xtp/sigmafactory_uks.h"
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
  const auto direct =
      rpa.ProjectedSolution(freq, 1e-6, ProjectedRPAOutput::ScreeningModes);
  BOOST_REQUIRE_EQUAL(direct.transitions, M.rows());
  BOOST_REQUIRE_EQUAL(direct.XpY.size(), 0);
  // The two solutions come from different algorithms. Single weak poles react
  // to rounding, W does not (strict limits below).
  BOOST_CHECK(direct.omega.isApprox(sol.omega, 1e-4));
  BOOST_REQUIRE_EQUAL(direct.modes.rows(), M.cols());
  BOOST_REQUIRE_EQUAL(direct.modes.cols(), sol.omega.size());
  auto W_from = [](const Eigen::VectorXd& omega, const Eigen::MatrixXd& modes,
                   double nu) {
    const Eigen::VectorXd g =
        4.0 * omega.array() / (nu * nu + omega.array().square());
    return Eigen::MatrixXd(-modes * g.asDiagonal() * modes.transpose());
  };
  // both solutions, each with its own poles, also agree between and above the
  // frequencies
  for (double nu : {0.1, 0.37, 2.5, 10.0}) {
    const Eigen::MatrixXd diff =
        W_from(sol.omega, Z, nu) - W_from(direct.omega, direct.modes, nu);
    BOOST_CHECK_SMALL(diff.norm(), 1e-9);
  }
  for (Index l = 0; l < freq.size(); ++l) {
    const double nu = freq(l);
    const Eigen::MatrixXd W = W_from(sol.omega, Z, nu);
    const Eigen::MatrixXd W_direct = W_from(direct.omega, direct.modes, nu);
    BOOST_CHECK_SMALL((W - W_direct).norm(), 1e-11);
    Eigen::MatrixXd W_ref = rpa.calculate_epsilon_i(nu).inverse();
    W_ref.diagonal().array() -= 1.0;
    const double dev = (W - W_ref).cwiseAbs().maxCoeff();
    if (dev > 1e-8) {
      std::cout << "W at nu " << nu << ": max dev " << dev << std::endl;
    }
    BOOST_CHECK_LT(dev, 1e-8);
    BOOST_CHECK_LT((W_direct - W_ref).cwiseAbs().maxCoeff(), 1e-8);
  }
  libint2::finalize();
}

// Compare the two independent ways to build W for unequal spin occupations.
// Requesting H2p first forces reconstruction from transition amplitudes.
BOOST_AUTO_TEST_CASE(uks_projected_modes) {
  libint2::initialize();
  System s;
  TCMatrix_gwbse_spin spin{s.Mmn, s.Mmn};
  RPA_UKS direct(s.log, spin), reference(s.log, spin);
  const Eigen::Vector2d freq(0., 1.);
  for (auto* rpa : {&direct, &reference}) {
    rpa->configure(4, 3, 0, 16);
    rpa->setRPAInputEnergies(s.mo_energy, 1.1 * s.mo_energy);
    rpa->setProjection(freq, 1e-6);
  }
  BOOST_REQUIRE_EQUAL(reference.Diagonalize_H2p().XpY.rows(), 5 * 12 + 4 * 13);
  const auto a = direct.ScreeningSnapshot();
  const auto b = reference.ScreeningSnapshot();
  BOOST_REQUIRE_GT(a->omega.size(), 0);
  BOOST_REQUIRE(a->omega.isApprox(b->omega, 1e-7));
  BOOST_CHECK(a == direct.ScreeningSnapshot());
  auto W_from = [](const RPA_UKS::Screening& x, double nu) {
    const Eigen::VectorXd g =
        2. * x.omega.array() / (x.omega.array().square() + nu * nu);
    return Eigen::MatrixXd(x.modes * g.asDiagonal() * x.modes.transpose());
  };
  for (double nu : {0., 0.37, 1., 10.}) {
    BOOST_CHECK_SMALL((W_from(*a, nu) - W_from(*b, nu)).norm(), 1e-10);
  }
  direct.setRPAInputEnergies(1.2 * s.mo_energy, 1.1 * s.mo_energy);
  const auto updated = direct.ScreeningSnapshot();
  BOOST_CHECK(a != updated);
  BOOST_CHECK(!a->omega.isApprox(updated->omega));
  BOOST_CHECK(a->omega.isApprox(b->omega, 1e-7));
  libint2::finalize();
}

// The solver without arrays in the space of transitions against the one with
// a stored basis, and the same through RPA and RPA_UKS.
BOOST_AUTO_TEST_CASE(modes_without_transition_space) {
  libint2::initialize();
  System s;
  auto compare = [](const Eigen::VectorXd& omega, const Eigen::MatrixXd& modes,
                    const Eigen::VectorXd& omega_ref,
                    const Eigen::MatrixXd& modes_ref) {
    BOOST_REQUIRE_EQUAL(omega.size(), omega_ref.size());
    // single weak poles react to rounding
    BOOST_CHECK_SMALL((omega - omega_ref).cwiseAbs().maxCoeff(), 1e-6);
    // W does not, at, between and above the frequencies
    auto W = [](const Eigen::VectorXd& o, const Eigen::MatrixXd& Z, double nu) {
      const Eigen::VectorXd g = o.array() / (o.array().square() + nu * nu);
      return Eigen::MatrixXd(Z * g.asDiagonal() * Z.transpose());
    };
    const double scale = W(omega_ref, modes_ref, 0.).norm();
    for (double nu : {0., 0.1, 0.37, 1., 2.5, 10.}) {
      const Eigen::MatrixXd diff =
          W(omega, modes, nu) - W(omega_ref, modes_ref, nu);
      BOOST_CHECK_SMALL(diff.norm() / scale, 1e-9);
    }
  };
  const Eigen::VectorXd freq = ProjectedRPAFrequencies(1, 1.0, 2.0);
  const double tol = 1e-3;

  // transitions of the closed-shell system
  const Index n_occ = 5, n_unocc = 12;
  Eigen::MatrixXd M(n_occ * n_unocc, s.Mmn.auxsize());
  Eigen::VectorXd delta(M.rows());
  vc2index vc(0, 0, n_unocc);
  for (Index v = 0; v < n_occ; ++v) {
    M.middleRows(vc.I(v, 0), n_unocc) = s.Mmn[v].middleRows(n_occ, n_unocc);
    delta.segment(vc.I(v, 0), n_unocc) =
        s.mo_energy.tail(n_unocc).array() - s.mo_energy(v);
  }
  auto response =
      [&](const std::function<Eigen::ArrayXd(const Eigen::ArrayXd&)>& weight) {
        const Eigen::VectorXd w = weight(delta.array());
        return Eigen::MatrixXd(M.transpose() * w.asDiagonal() * M);
      };
  const auto direct =
      SolveProjectedRPAModes(M.rows(), 4.0, response, freq, tol, s.log, "test");
  BOOST_REQUIRE(direct.has_value());
  BOOST_CHECK_EQUAL(direct->transitions, M.rows());
  BOOST_CHECK_EQUAL(direct->XpY.size(), 0);

  RPA rpa(s.log, s.Mmn);
  rpa.setRPAInputEnergies(s.mo_energy);
  rpa.configure(4, 0, 16);
  // transition vectors always come from the stored basis
  const auto ref = rpa.Diagonalize_H2p_Projected(freq, tol);
  const Eigen::MatrixXd Z = M.transpose() * ref.XpY;
  compare(direct->omega, direct->modes, ref.omega, Z);
  const auto r =
      rpa.ProjectedSolution(freq, tol, ProjectedRPAOutput::ScreeningModes);
  compare(r.omega, r.modes, ref.omega, Z);

  TCMatrix_gwbse_spin spin{s.Mmn, s.Mmn};
  RPA_UKS uks(s.log, spin), uks_ref(s.log, spin);
  for (auto* u : {&uks, &uks_ref}) {
    u->configure(4, 3, 0, 16);
    u->setRPAInputEnergies(s.mo_energy, 1.1 * s.mo_energy);
    u->setProjection(freq, tol);
  }
  uks_ref.Diagonalize_H2p();  // modes from the transition vectors
  const auto a = uks.ScreeningSnapshot();
  const auto b = uks_ref.ScreeningSnapshot();
  compare(a->omega, a->modes, b->omega, b->modes);

  // The overlap matrices cannot resolve small thresholds with many
  // frequencies; RPA then uses the stored basis.
  const Eigen::VectorXd freq3 = ProjectedRPAFrequencies(3, 1.0, 2.0);
  BOOST_CHECK(!SolveProjectedRPAModes(M.rows(), 4.0, response, freq3, 1e-6,
                                      s.log, "test")
                   .has_value());
  const auto ref3 = rpa.Diagonalize_H2p_Projected(freq3, 1e-6);
  const auto r3 =
      rpa.ProjectedSolution(freq3, 1e-6, ProjectedRPAOutput::ScreeningModes);
  compare(r3.omega, r3.modes, ref3.omega, M.transpose() * ref3.XpY);

  // Nearly coincident frequencies: F_i - F_j cancels in the overlaps.
  for (double ratio : {1.0, 1.0 + 1e-12, 1.0 + 1e-10, 1.0 + 1e-9, 1.0 + 1e-8,
                       1.0 + 1e-6, 1.01}) {
    const Eigen::VectorXd close = ProjectedRPAFrequencies(3, 1.0, ratio);
    if (ratio < 1.0 + 1e-7) {
      BOOST_CHECK(!SolveProjectedRPAModes(M.rows(), 4.0, response, close, tol,
                                          s.log, "test")
                       .has_value());
    }
    const auto ref_close = rpa.Diagonalize_H2p_Projected(close, tol);
    const auto r_close =
        rpa.ProjectedSolution(close, tol, ProjectedRPAOutput::ScreeningModes);
    compare(r_close.omega, r_close.modes, ref_close.omega,
            M.transpose() * ref_close.XpY);
  }
  libint2::finalize();
}

BOOST_AUTO_TEST_CASE(uks_closed_shell_limit) {
  libint2::initialize();
  System s;
  TCMatrix_gwbse_spin spin{s.Mmn, s.Mmn};
  RPA_UKS u(s.log, spin);
  RPA r(s.log, s.Mmn);
  r.configure(4, 0, 16);
  r.setRPAInputEnergies(s.mo_energy);
  u.configure(4, 4, 0, 16);
  u.setRPAInputEnergies(s.mo_energy, s.mo_energy);
  for (const std::string model : {"exact", "prpa"}) {
    auto opt = s.Options();
    opt.prpa_poles = 1;
    opt.prpa_tol = 1e-6;
    if (model == "prpa") u.setProjection(Eigen::Vector2d(0., 1.), opt.prpa_tol);
    auto sigma = SigmaFactory().Create(model, s.Mmn, r);
    sigma->configure(opt);
    sigma->PrepareScreening();
    const auto energies = s.mo_energy;
    const auto diag = sigma->CalcCorrelationDiag(energies);
    const auto off = sigma->CalcCorrelationOffDiag(energies);
    const auto srg = sigma->CalcCorrelationSRG(energies, 100.);
    for (auto channel :
         {TCMatrix::SpinChannel::Alpha, TCMatrix::SpinChannel::Beta}) {
      auto usigma = SigmaFactory_UKS().Create(model, spin, u,
                                              TCMatrix::SpinChannel(channel));
      Sigma_base_UKS::options o;
      o.homo = opt.homo;
      o.qpmax = opt.qpmax;
      o.rpamax = opt.rpamax;
      o.eta = opt.eta;
      for (Index width : {0, 7}) {
        o.residue_block_size = width;
        usigma->configure(o);
        usigma->PrepareScreening();
        BOOST_CHECK_SMALL((diag - usigma->CalcCorrelationDiag(energies)).norm(),
                          1e-7);
        BOOST_CHECK_SMALL(
            (off - usigma->CalcCorrelationOffDiag(energies)).norm(), 1e-7);
        BOOST_CHECK_SMALL(
            (srg - usigma->CalcCorrelationSRG(energies, 100.)).norm(), 1e-8);
      }
    }
  }
  libint2::finalize();
}

BOOST_AUTO_TEST_CASE(residue_blocks_match_full_storage) {
  libint2::initialize();
  System s;
  RPA rpa(s.log, s.Mmn);
  rpa.configure(4, 0, 16);
  rpa.setRPAInputEnergies(s.mo_energy);
  for (const std::string model : {"exact", "prpa"}) {
    auto opt = s.Options();
    opt.qpmin = 2;
    opt.qpmax = 12;
    const Eigen::VectorXd w = s.mo_energy.segment(2, 11);
    auto full = SigmaFactory().Create(model, s.Mmn, rpa);
    full->configure(opt);
    full->setKeepScreeningData(true);
    full->PrepareScreening();
    const auto ref = full->CalcCorrelationSRG(w, 100.);
    const auto off = full->CalcCorrelationOffDiag(w);
    const auto diag = full->CalcCorrelationDiag(w);
    const auto dump = full->ScreeningDump(Eigen::Vector2d(0., 1.));
    for (Index width : {1, 7, 128}) {
      auto sigma = SigmaFactory().Create(model, s.Mmn, rpa);
      opt.residue_block_size = width;
      sigma->configure(opt);
      sigma->setKeepScreeningData(true);
      sigma->PrepareScreening();
      const auto a = sigma->PoleForm(0);
      const Eigen::VectorXd saved =
          Eigen::Map<const Eigen::VectorXd>(a.residues, a.poles.npoles());
      const auto b = sigma->PoleForm(1);
      BOOST_CHECK(b.residues != a.residues);
      BOOST_CHECK(saved.isApprox(
          Eigen::Map<const Eigen::VectorXd>(a.residues, a.poles.npoles())));
      BOOST_CHECK_SMALL((diag - sigma->CalcCorrelationDiag(w)).norm(), 1e-10);
      BOOST_CHECK_SMALL((off - sigma->CalcCorrelationOffDiag(w)).norm(), 1e-10);
      // the interpolation in SRGPairs groups the poles differently
      BOOST_CHECK_SMALL((ref - sigma->CalcCorrelationSRG(w, 100.)).norm(),
                        1e-8);
      BOOST_CHECK_SMALL(
          sigma->CalcCorrelationOffDiagElement(1, 2, w[1], w[2]) - off(1, 2),
          1e-10);
      BOOST_CHECK_SMALL(
          full->CalcCorrelationDiagElementDerivative(0, w[0]) -
              sigma->CalcCorrelationDiagElementDerivative(0, w[0]),
          1e-9);
      BOOST_CHECK_SMALL((dump.strength -
                         sigma->ScreeningDump(Eigen::Vector2d(0., 1.)).strength)
                            .norm(),
                        1e-10);
      std::vector<char> mask(w.size(), 0);
      mask[2] = 1;
      Eigen::MatrixXd partial =
          Eigen::MatrixXd::Constant(w.size(), w.size(), 7.);
      sigma->UpdateSRGPairs(w, 100., mask, partial);
      Eigen::MatrixXd expected =
          Eigen::MatrixXd::Constant(w.size(), w.size(), 7.);
      expected.row(2) = ref.row(2);
      expected.col(2) = ref.col(2);
      BOOST_CHECK_SMALL((partial - expected).norm(), 1e-8);
    }
  }
  libint2::finalize();
}

BOOST_AUTO_TEST_SUITE_END()
