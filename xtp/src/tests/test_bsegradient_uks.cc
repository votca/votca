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

// DFTEngine::BSEExcitationRelaxedDensityUKS and the UKS excitation and
// QP-level gradients: against the RKS results for a closed shell and
// against finite fields and finite differences for the water cation (PBE0,
// def2-SVP / aux-def2-SVP). Helpers shared with test_bsegradient.cc.

#include "xtp_libint2.h"
#define BOOST_TEST_MAIN

#define BOOST_TEST_MODULE bsegradient_uks_test

// Third party includes
#include <boost/test/unit_test.hpp>

// Local VOTCA includes
#include "bsegradient_test_common.h"

using namespace bsegradient_common;

BOOST_AUTO_TEST_SUITE(bsegradient_uks_test)

namespace {
// UKS BSE of the converged UKS ground state in orb with the fixed shifts
// of SolveBSE (per spin, the same functions of the level index relative to
// that spin's HOMO); returns the lowest exciton and its amplitudes.
double SolveBSE_UKS(Orbitals& orb, const Windows& w, bool tda,
                    DFTEngine::BSEGradientInputUKS* in = nullptr) {
  QMMolecule mol = orb.QMAtoms();
  BasisSet dftset;
  dftset.Load(DataFile("def2-svp.xml"));
  BasisSet auxset;
  auxset.Load(DataFile("aux-def2-svp.xml"));
  AOBasis dftbasis;
  dftbasis.Fill(dftset, mol);
  AOBasis auxbasis;
  auxbasis.Fill(auxset, mol);
  const std::array<Index, 2> homo{orb.getNumberOfAlphaElectrons() - 1,
                                  orb.getNumberOfBetaElectrons() - 1};
  std::array<Eigen::VectorXd, 2> ebse, erpa;
  std::array<Eigen::MatrixXd, 2> Hqp;
  for (std::size_t s = 0; s < 2; ++s) {
    const Eigen::VectorXd& eps =
        (s == 0) ? orb.MOs().eigenvalues() : orb.MOs_beta().eigenvalues();
    const Index nmo = eps.size();
    const Eigen::VectorXd a = ShiftBSE(nmo, homo[s]);
    const Eigen::VectorXd pi = ShiftRPA(nmo, homo[s]);
    const Index nqp = w.cmax - w.vmin + 1;
    ebse[s] = eps.segment(w.vmin, nqp) + a.segment(w.vmin, nqp);
    erpa[s] = eps.segment(w.rpamin, w.rpamax - w.rpamin + 1) +
              pi.segment(w.rpamin, w.rpamax - w.rpamin + 1);
    Hqp[s] = ebse[s].asDiagonal();
  }
  TCMatrix_gwbse_spin Mmn;
  Mmn.alpha.Initialize(auxbasis.AOBasisSize(), w.rpamin, w.rpamax, w.rpamin,
                       w.rpamax);
  Mmn.beta.Initialize(auxbasis.AOBasisSize(), w.rpamin, w.rpamax, w.rpamin,
                      w.rpamax);
  Mmn.alpha.Fill(auxbasis, dftbasis, orb.MOs().eigenvectors());
  Mmn.beta.Fill(auxbasis, dftbasis, orb.MOs_beta().eigenvectors());
  RPA_UKS rpa(TestLog(), Mmn);
  rpa.configure(homo[0], homo[1], w.rpamin, w.rpamax);
  rpa.setRPAInputEnergies(erpa[0], erpa[1]);
  const SymmetricEigenSystem es = SymmetricEigen(rpa.calculate_epsilon_r(0.0));
  Eigen::VectorXd einv = Eigen::VectorXd::Zero(es.values.size());
  for (Index i = 0; i < es.values.size(); ++i) {
    einv(i) = (es.values(i) > 1e-8) ? 1.0 / es.values(i) : 0.0;
  }
  BSE_UKS::options o;
  o.useTDA = tda;
  o.rpamin = w.rpamin;
  o.rpamax = w.rpamax;
  o.qpmin = w.vmin;
  o.qpmax = w.cmax;
  o.vmin = w.vmin;
  o.cmax = w.cmax;
  o.nmax = 3;
  o.davidson_correction = "DPR";
  o.davidson_tolerance = "lapack";
  o.davidson_update = "safe";
  o.davidson_maxiter = 100;
  o.min_print_weight = 0.5;
  o.use_Hqp_offdiag = false;
  o.max_dyn_iter = 0;
  o.dyn_tolerance = 1e-5;
  orb.setBSEindices(w.vmin, w.cmax);
  orb.setTDAApprox(tda);
  BSE_UKS bse(TestLog(), Mmn);
  bse.configure_with_precomputed_screening(
      o, homo[0], homo[1], erpa[0], erpa[1], Hqp[0], Hqp[1], einv, es.vectors);
  bse.Solve_excitons_uks(orb);
  if (in != nullptr) {
    in->vmin = w.vmin;
    in->cmax = w.cmax;
    in->rpamin = w.rpamin;
    in->rpamax = w.rpamax;
    in->X = orb.BSEUKS().eigenvectors().col(0);
    in->Y = tda ? Eigen::VectorXd() : orb.BSEUKS().eigenvectors2().col(0);
    in->energies_bse = ebse;
    in->energies_rpa = erpa;
  }
  return orb.BSEUKS().eigenvalues()(0);
}
}  // namespace

// Closed shell through the UKS code: the excitons [X; X]/sqrt2 (singlet)
// and [X; -X]/sqrt2 (triplet, M_S = 0) of the RKS BSE have the RKS singlet
// and triplet relaxed densities and excitation energies (TDA and full).
BOOST_AUTO_TEST_CASE(uks_relaxed_density_closed_shell_equals_rks) {
  libint2::initialize();
  const std::string functional = "XC_HYB_GGA_XC_PBEH";
  const Windows w{0, 23, 0, 23};
  DFTEngine dft;
  InitializeEngine(dft, functional);
  Orbitals orb = RunSCF(WaterPositions(), dft);
  const Eigen::VectorXd& eps = orb.MOs().eigenvalues();
  const Index nmo = eps.size();
  const Index homo = orb.getHomo();
  for (bool tda : {true, false}) {
    for (bool singlet : {true, false}) {
      if (!kAllCases && tda != singlet) {
        continue;  // Debug: TDA singlet and full-BSE triplet
      }
      Orbitals o = orb;
      Eigen::VectorXd X, Y;
      const double omega = SolveBSE(o, w, singlet, tda, &X, &Y);
      DFTEngine::BSEGradientInput in;
      in.singlet = singlet;
      in.vmin = w.vmin;
      in.cmax = w.cmax;
      in.rpamin = w.rpamin;
      in.rpamax = w.rpamax;
      in.X = X;
      in.Y = tda ? Eigen::VectorXd() : Y;
      in.energies_bse =
          eps.segment(w.vmin, w.cmax - w.vmin + 1) +
          ShiftBSE(nmo, homo).segment(w.vmin, w.cmax - w.vmin + 1);
      in.energies_rpa =
          eps.segment(w.rpamin, w.rpamax - w.rpamin + 1) +
          ShiftRPA(nmo, homo).segment(w.rpamin, w.rpamax - w.rpamin + 1);
      in.density_only = true;
      const DFTEngine::BSEGradientResult rks =
          dft.BSEExcitationGradient(orb, in);

      Orbitals u = orb;
      u.MOs_beta() = u.MOs();
      u.setNumberOfAlphaElectrons(homo + 1);
      u.setNumberOfBetaElectrons(homo + 1);
      DFTEngine::BSEGradientInputUKS uin;
      uin.vmin = w.vmin;
      uin.cmax = w.cmax;
      uin.rpamin = w.rpamin;
      uin.rpamax = w.rpamax;
      const double r = 1.0 / std::sqrt(2.0);
      const double sign = singlet ? 1.0 : -1.0;
      uin.X.resize(2 * X.size());
      uin.X << r * X, sign * r * X;
      if (!tda) {
        uin.Y.resize(2 * Y.size());
        uin.Y << r * Y, sign * r * Y;
      }
      uin.energies_bse = {in.energies_bse, in.energies_bse};
      uin.energies_rpa = {in.energies_rpa, in.energies_rpa};
      const DFTEngine::BSEGradientResultUKS uks =
          dft.BSEExcitationRelaxedDensityUKS(u, uin);
      const double dev =
          (uks.relaxed_density - rks.relaxed_density).cwiseAbs().maxCoeff();
      std::cout << "  closed shell tda " << tda << " singlet " << singlet
                << ": omega RKS " << rks.omega << " UKS " << uks.omega
                << " (BSE " << omega << "), max |P_UKS - P_RKS| " << dev
                << ", |P| " << rks.relaxed_density.cwiseAbs().maxCoeff()
                << std::endl;
      BOOST_CHECK_SMALL(uks.omega - rks.omega, 1e-10);
      BOOST_CHECK_SMALL(uks.omega - omega, 1e-7);
      BOOST_CHECK_SMALL(dev, 1e-7);
      BOOST_CHECK_SMALL(
          (uks.relaxed_density_spin[0] - uks.relaxed_density_spin[1])
              .cwiseAbs()
              .maxCoeff(),
          1e-7);
    }
  }
  libint2::finalize();
}

// QP-correction response (ppm, G0W0 and evGW) for a closed shell: the UKS
// Lagrangian with C_a = C_b equals the RKS one, for an exciton and for a QP
// level (the derivative of the QP energies taken as given; the QP equation
// need not hold for the comparison)
BOOST_AUTO_TEST_CASE(uks_qp_response_closed_shell_equals_rks) {
  libint2::initialize();
  const std::string functional = "XC_HYB_GGA_XC_PBEH";
  const Windows w{0, 23, 0, 23};
  DFTEngine dft;
  InitializeEngine(dft, functional);
  Orbitals orb = RunSCF(WaterPositions(), dft);
  const Eigen::VectorXd& eps = orb.MOs().eigenvalues();
  const Index nmo = eps.size();
  const Index homo = orb.getHomo();
  const Index qpmin = 1;
  const Index qpmax = 12;
  Orbitals u = orb;
  u.MOs_beta() = u.MOs();
  u.setNumberOfAlphaElectrons(homo + 1);
  u.setNumberOfBetaElectrons(homo + 1);
  Orbitals o = orb;
  Eigen::VectorXd X, Y;
  SolveBSE(o, w, true, true, &X, &Y);
  const Eigen::VectorXd ebse =
      eps.segment(w.vmin, w.cmax - w.vmin + 1) +
      ShiftBSE(nmo, homo).segment(w.vmin, w.cmax - w.vmin + 1);
  const Eigen::VectorXd erpa =
      eps.segment(w.rpamin, w.rpamax - w.rpamin + 1) +
      ShiftRPA(nmo, homo).segment(w.rpamin, w.rpamax - w.rpamin + 1);
  for (const std::string integrator : {"ppm", "exact"}) {
    for (bool evgw : {false, true}) {
      for (bool level : {false, true}) {
        // Debug: ppm G0W0 exciton and exact evGW QP level only
        if (!kAllCases && !((integrator == "ppm" && !evgw && !level) ||
                            (integrator == "exact" && evgw && level))) {
          continue;
        }
        DFTEngine::BSEGradientInput in;
        in.vmin = w.vmin;
        in.cmax = w.cmax;
        in.rpamin = w.rpamin;
        in.rpamax = w.rpamax;
        if (level) {
          in.qp_levels = {homo};
        } else {
          in.singlet = true;
          in.X = X;
        }
        in.energies_bse = ebse;
        in.energies_rpa = erpa;
        in.qp_response = true;
        in.qpmin = qpmin;
        in.qpmax = qpmax;
        in.qp_energies = ebse.segment(qpmin - w.vmin, qpmax - qpmin + 1);
        in.sigma_eta = 1e-3;
        in.sigma_integrator = integrator;
        in.qp_selfconsistent = evgw;
        in.out_of_window_shift = "nearest";
        in.density_only = true;
        const DFTEngine::BSEGradientResult rks =
            dft.BSEExcitationGradient(orb, in);
        const Eigen::MatrixXd& Prks =
            level ? rks.qp_relaxed_densities.front() : rks.relaxed_density;

        DFTEngine::BSEGradientInputUKS uin;
        uin.vmin = w.vmin;
        uin.cmax = w.cmax;
        uin.rpamin = w.rpamin;
        uin.rpamax = w.rpamax;
        if (level) {
          uin.qp_level = homo;
          uin.qp_spin = 0;
        } else {
          const double r = 1.0 / std::sqrt(2.0);
          uin.X.resize(2 * X.size());
          uin.X << r * X, r * X;
        }
        uin.energies_bse = {ebse, ebse};
        uin.energies_rpa = {erpa, erpa};
        uin.qp_response = true;
        uin.qpmin = qpmin;
        uin.qpmax = qpmax;
        uin.qp_energies = {in.qp_energies, in.qp_energies};
        uin.sigma_eta = in.sigma_eta;
        uin.sigma_integrator = integrator;
        uin.qp_selfconsistent = evgw;
        uin.out_of_window_shift = "nearest";
        const DFTEngine::BSEGradientResultUKS uks =
            dft.BSEExcitationRelaxedDensityUKS(u, uin);
        // a QP level of one spin: the RKS level density is that of one
        // electron of either spin
        const double dev = (uks.relaxed_density - Prks).cwiseAbs().maxCoeff();
        std::cout << "  QP response " << integrator << " evGW " << evgw
                  << " level " << level << ": max |P_UKS - P_RKS| " << dev
                  << ", |P| " << Prks.cwiseAbs().maxCoeff()
                  << ", QP rebuild RKS " << rks.qp_rebuild_error << " UKS "
                  << uks.qp_rebuild_error << std::endl;
        BOOST_CHECK_SMALL(dev, 1e-7);
        BOOST_CHECK_SMALL(uks.qp_rebuild_error - rks.qp_rebuild_error, 1e-9);
      }
    }
  }
  libint2::finalize();
}

// Open shell (water cation, doublet): dOmega/dF_k = -Tr(r_k P) of the
// lowest UKS exciton against finite fields, TDA and full BSE.
BOOST_AUTO_TEST_CASE(uks_relaxed_density_finite_field) {
  libint2::initialize();
  const std::string functional = "XC_HYB_GGA_XC_PBEH";
  const Windows w{0, 23, 0, 23};
  DFTEngine dft;
  InitializeEngine(dft, functional, Eigen::Vector3d::Zero(), 1, 2);
  Orbitals orb = RunSCF(WaterPositions(), dft, 1, 2);
  BOOST_REQUIRE(orb.hasUnrestrictedOrbitals());
  BasisSet dftset;
  dftset.Load(DataFile("def2-svp.xml"));
  AOBasis dftbasis;
  dftbasis.Fill(dftset, orb.QMAtoms());
  AODipole dipole;
  dipole.setCenter(orb.QMAtoms().getPos());
  dipole.Fill(dftbasis);
  AOOverlap overlap;
  overlap.Fill(dftbasis);
  for (bool tda : {true, false}) {
    if (!kAllCases && !tda) {
      continue;  // Debug: TDA only
    }
    Orbitals o = orb;
    DFTEngine::BSEGradientInputUKS in;
    const double omega = SolveBSE_UKS(o, w, tda, &in);
    const DFTEngine::BSEGradientResultUKS res =
        dft.BSEExcitationRelaxedDensityUKS(orb, in);
    BOOST_CHECK_SMALL(res.omega - omega, 1e-7);
    BOOST_CHECK_SMALL(
        (res.relaxed_density.cwiseProduct(overlap.Matrix())).sum(), 1e-8);
    const double f = 2e-4;
    for (Index k :
         kAllCases ? std::vector<Index>{2, 0} : std::vector<Index>{2}) {
      const Eigen::MatrixXd& rk = dipole.Matrix()[k];
      Eigen::Vector3d field = Eigen::Vector3d::Zero();
      field(k) = f;
      DFTEngine dp;
      InitializeEngine(dp, functional, field, 1, 2);
      Orbitals op = RunSCF(WaterPositions(), dp, 1, 2);
      DFTEngine dm;
      InitializeEngine(dm, functional, -field, 1, 2);
      Orbitals om = RunSCF(WaterPositions(), dm, 1, 2);
      const double fd =
          (SolveBSE_UKS(op, w, tda) - SolveBSE_UKS(om, w, tda)) / (2.0 * f);
      const double analytic = -(rk.cwiseProduct(res.relaxed_density)).sum();
      std::cout << "  cation tda " << tda << " field " << k
                << ": dOmega/dF analytic " << analytic << ", finite field "
                << fd << " (Z-vector " << res.zvector_iterations
                << " iterations)" << std::endl;
      BOOST_CHECK_SMALL(std::abs(analytic - fd), 1e-5 + 1e-4 * std::abs(fd));
    }
  }
  libint2::finalize();
}

// UKS nuclear gradient. Closed shell: the UKS Lagrangian with C_a = C_b and
// the exciton [X; X]/sqrt2 gives the RKS singlet gradient, with fixed
// corrections and with the QP response (G0W0, evGW), also for a QP level.
BOOST_AUTO_TEST_CASE(uks_gradient_closed_shell_equals_rks) {
  if (!HasLibint2DerivativeSupport()) {
    std::cout << "SKIPPING: this libint2 build lacks derivative integrals"
              << std::endl;
    return;
  }
  libint2::initialize();
  const std::string functional = "XC_HYB_GGA_XC_PBEH";
  const Windows w{0, 23, 0, 23};
  DFTEngine dft;
  InitializeEngine(dft, functional);
  Orbitals orb = RunSCF(WaterPositions(), dft);
  const Eigen::VectorXd& eps = orb.MOs().eigenvalues();
  const Index nmo = eps.size();
  const Index homo = orb.getHomo();
  Orbitals u = orb;
  u.MOs_beta() = u.MOs();
  u.setNumberOfAlphaElectrons(homo + 1);
  u.setNumberOfBetaElectrons(homo + 1);
  for (bool tda : {true, false}) {
    Orbitals o = orb;
    Eigen::VectorXd X, Y;
    SolveBSE(o, w, true, tda, &X, &Y);
    const Eigen::VectorXd ebse =
        eps.segment(w.vmin, w.cmax - w.vmin + 1) +
        ShiftBSE(nmo, homo).segment(w.vmin, w.cmax - w.vmin + 1);
    const Eigen::VectorXd erpa =
        eps.segment(w.rpamin, w.rpamax - w.rpamin + 1) +
        ShiftRPA(nmo, homo).segment(w.rpamin, w.rpamax - w.rpamin + 1);
    // 0: fixed, 1: G0W0 response, 2: evGW response, 3: G0W0 QP level,
    // 4, 5: G0W0 and evGW with the exact self-energy
    for (int mode = 0; mode < (tda ? 6 : 1); ++mode) {
      if (!kAllCases && (!tda || (mode != 3 && mode != 5))) {
        continue;  // Debug: the QP level and exact evGW (TDA)
      }
      const bool level = (mode == 3);
      DFTEngine::BSEGradientInput in;
      in.vmin = w.vmin;
      in.cmax = w.cmax;
      in.rpamin = w.rpamin;
      in.rpamax = w.rpamax;
      if (level) {
        in.qp_levels = {homo};
      } else {
        in.singlet = true;
        in.X = X;
        in.Y = tda ? Eigen::VectorXd() : Y;
      }
      in.energies_bse = ebse;
      in.energies_rpa = erpa;
      DFTEngine::BSEGradientInputUKS uin;
      uin.vmin = w.vmin;
      uin.cmax = w.cmax;
      uin.rpamin = w.rpamin;
      uin.rpamax = w.rpamax;
      if (level) {
        uin.qp_level = homo;
      } else {
        const double r = 1.0 / std::sqrt(2.0);
        uin.X.resize(2 * X.size());
        uin.X << r * X, r * X;
        if (!tda) {
          uin.Y.resize(2 * Y.size());
          uin.Y << r * Y, r * Y;
        }
      }
      uin.energies_bse = {ebse, ebse};
      uin.energies_rpa = {erpa, erpa};
      if (mode > 0) {
        in.qp_response = uin.qp_response = true;
        in.qpmin = uin.qpmin = 1;
        in.qpmax = uin.qpmax = 12;
        in.qp_energies = ebse.segment(1 - w.vmin, 12);
        uin.qp_energies = {in.qp_energies, in.qp_energies};
        in.qp_selfconsistent = uin.qp_selfconsistent = (mode == 2 || mode == 5);
        in.sigma_integrator = uin.sigma_integrator =
            (mode >= 4) ? "exact" : "ppm";
        in.out_of_window_shift = uin.out_of_window_shift = "nearest";
      }
      uin.density_only = false;
      const DFTEngine::BSEGradientResult rks =
          dft.BSEExcitationGradient(orb, in);
      const Eigen::MatrixXd& grks =
          level ? rks.qp_gradients.front() : rks.gradient;
      const DFTEngine::BSEGradientResultUKS uks =
          dft.BSEExcitationRelaxedDensityUKS(u, uin);
      const double dev = (uks.gradient - grks).cwiseAbs().maxCoeff();
      std::cout << "  closed-shell gradient tda " << tda << " mode " << mode
                << ": max |g_UKS - g_RKS| " << dev << ", |g| "
                << grks.cwiseAbs().maxCoeff() << std::endl;
      BOOST_CHECK_SMALL(dev, 1e-7);
    }
  }
  libint2::finalize();
}

// Open shell (water cation): directional finite differences of the lowest
// UKS exciton with fixed corrections, TDA and full BSE.
BOOST_AUTO_TEST_CASE(uks_gradient_finite_differences) {
  if (!HasLibint2DerivativeSupport()) {
    std::cout << "SKIPPING: this libint2 build lacks derivative integrals"
              << std::endl;
    return;
  }
  libint2::initialize();
  const std::string functional = "XC_HYB_GGA_XC_PBEH";
  const Windows w{0, 23, 0, 23};
  DFTEngine dft;
  InitializeEngine(dft, functional, Eigen::Vector3d::Zero(), 1, 2);
  Orbitals orb = RunSCF(WaterPositions(), dft, 1, 2);
  const double h = 5e-4;  // Angstrom
  Eigen::Matrix3d d;
  d << 0.31, -0.52, 0.17,  //
      -0.44, 0.08, 0.61,   //
      0.23, 0.57, -0.29;
  d /= d.norm();
  for (bool tda : {true, false}) {
    if (!kAllCases && !tda) {
      continue;  // Debug: TDA only
    }
    Orbitals o = orb;
    DFTEngine::BSEGradientInputUKS in;
    const double omega = SolveBSE_UKS(o, w, tda, &in);
    in.density_only = false;
    const DFTEngine::BSEGradientResultUKS res =
        dft.BSEExcitationRelaxedDensityUKS(orb, in);
    BOOST_CHECK_SMALL(res.omega - omega, 1e-7);
    DFTEngine dp;
    InitializeEngine(dp, functional, Eigen::Vector3d::Zero(), 1, 2);
    Orbitals op = RunSCF(WaterPositions() + h * d, dp, 1, 2);
    DFTEngine dm;
    InitializeEngine(dm, functional, Eigen::Vector3d::Zero(), 1, 2);
    Orbitals om = RunSCF(WaterPositions() - h * d, dm, 1, 2);
    const double fd = (SolveBSE_UKS(op, w, tda) - SolveBSE_UKS(om, w, tda)) /
                      (2.0 * h) * kAngstromPerBohr;
    const double analytic = (res.gradient.array() * d.array()).sum();
    std::cout << "  cation tda " << tda << ": dOmega/dR.d analytic " << analytic
              << ", finite difference " << fd << "\n"
              << res.gradient << std::endl;
    BOOST_CHECK_SMALL(res.gradient.colwise().sum().cwiseAbs().maxCoeff(), 1e-6);
    BOOST_CHECK_SMALL(std::abs(analytic - fd) / res.gradient.norm(), 5e-5);
  }
  libint2::finalize();
}

// Root following of UKS excitons (water cation): the overlaps of a state
// with all states at the same geometry are the unit vector, and after a
// small distortion the same state dominates.
BOOST_AUTO_TEST_CASE(uks_exciton_overlaps_root_following) {
  libint2::initialize();
  const std::string functional = "XC_HYB_GGA_XC_PBEH";
  const Windows w{0, 23, 0, 23};
  for (bool tda : {true, false}) {
    if (!kAllCases && !tda) {
      continue;  // Debug: TDA only
    }
    DFTEngine d0;
    InitializeEngine(d0, functional, Eigen::Vector3d::Zero(), 1, 2);
    Orbitals o0 = RunSCF(WaterPositions(), d0, 1, 2);
    SolveBSE_UKS(o0, w, tda);
    Eigen::Matrix3d bent = WaterPositions();
    bent(1, 0) += 0.02;
    bent(2, 1) -= 0.015;
    DFTEngine d1;
    InitializeEngine(d1, functional, Eigen::Vector3d::Zero(), 1, 2);
    Orbitals o1 = RunSCF(bent, d1, 1, 2);
    SolveBSE_UKS(o1, w, tda);
    for (Index k = 0; k < 3; ++k) {
      const QMState sk(QMStateType::ExcitonUKS, k, false);
      const Eigen::VectorXd same =
          ExcitonOverlaps(o0, sk, o0, QMStateType::ExcitonUKS);
      for (Index i = 0; i < same.size(); ++i) {
        BOOST_CHECK_SMALL(same(i) - (i == k ? 1.0 : 0.0), 1e-8);
      }
      const Eigen::VectorXd b =
          ExcitonOverlaps(o0, sk, o1, QMStateType::ExcitonUKS);
      std::cout << (tda ? "TDA" : "full BSE") << " XU" << k + 1
                << " overlaps, distorted: " << b.transpose() << std::endl;
      BOOST_CHECK_LT(b.maxCoeff(), 1.0 + 1e-6);
      // the higher states of the full BSE reorder here (XU2 leaves the
      // three lowest states); XU1 is followed in both cases
      if (k == 0 || tda) {
        Index best = 0;
        b.maxCoeff(&best);
        BOOST_CHECK_EQUAL(best, k);
        BOOST_CHECK_GT(b(k), 0.9);
      }
    }
  }
  libint2::finalize();
}

// Gradients of QP levels of one spin (water cation) with fixed corrections:
// derivatives of that spin's KS energies, against finite differences of the
// UKS eigenvalues (alpha HOMO, beta HOMO and LUMO).
BOOST_AUTO_TEST_CASE(uks_level_gradients_finite_differences) {
  if (!HasLibint2DerivativeSupport()) {
    std::cout << "SKIPPING: this libint2 build lacks derivative integrals"
              << std::endl;
    return;
  }
  libint2::initialize();
  const std::string functional = "XC_HYB_GGA_XC_PBEH";
  const Windows w{0, 23, 0, 23};
  DFTEngine dft;
  InitializeEngine(dft, functional, Eigen::Vector3d::Zero(), 1, 2);
  Orbitals orb = RunSCF(WaterPositions(), dft, 1, 2);
  const double h = 5e-4;  // Angstrom
  Eigen::Matrix3d d;
  d << -0.12, 0.35, 0.48,  //
      0.27, -0.63, 0.09,   //
      0.54, 0.14, -0.38;
  d /= d.norm();
  DFTEngine dp;
  InitializeEngine(dp, functional, Eigen::Vector3d::Zero(), 1, 2);
  Orbitals op = RunSCF(WaterPositions() + h * d, dp, 1, 2);
  DFTEngine dm;
  InitializeEngine(dm, functional, Eigen::Vector3d::Zero(), 1, 2);
  Orbitals om = RunSCF(WaterPositions() - h * d, dm, 1, 2);
  const Index homo_a = orb.getNumberOfAlphaElectrons() - 1;
  const Index homo_b = orb.getNumberOfBetaElectrons() - 1;
  const std::vector<std::pair<Index, Index>> targets{
      {homo_a, 0}, {homo_b, 1}, {homo_b + 1, 1}};
  for (const auto& target : targets) {
    const Index level = target.first;
    const Index spin = target.second;
    if (!kAllCases && !(spin == 1 && level == homo_b + 1)) {
      continue;  // Debug: beta LUMO only
    }
    Orbitals o = orb;
    DFTEngine::BSEGradientInputUKS in;
    SolveBSE_UKS(o, w, true, &in);
    in.X.resize(0);
    in.qp_level = level;
    in.qp_spin = spin;
    in.density_only = false;
    const DFTEngine::BSEGradientResultUKS res =
        dft.BSEExcitationRelaxedDensityUKS(orb, in);
    auto e = [&](const Orbitals& x) {
      return (spin == 0 ? x.MOs() : x.MOs_beta()).eigenvalues()(level);
    };
    const double fd = (e(op) - e(om)) / (2.0 * h) * kAngstromPerBohr;
    const double analytic = (res.gradient.array() * d.array()).sum();
    std::cout << "  cation level " << level << " spin " << spin << ": analytic "
              << analytic << ", finite difference " << fd << std::endl;
    BOOST_CHECK_SMALL(res.gradient.colwise().sum().cwiseAbs().maxCoeff(), 1e-6);
    // as CheckLevelGradients: SCF and grid noise of this harness ~5e-6
    BOOST_CHECK_SMALL(std::abs(analytic - fd),
                      5e-5 * res.gradient.norm() + 1e-5);
  }
  libint2::finalize();
}

BOOST_AUTO_TEST_SUITE_END()
