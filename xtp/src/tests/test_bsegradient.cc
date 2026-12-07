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

// DFTEngine::BSEExcitationGradient against central finite differences of
// the TDA BSE excitation energy (BSE class, static RPA screening) with fixed
// QP corrections, for water with def2-SVP / aux-def2-SVP and PBE0. The
// corrections are arbitrary, level-dependent and different in the BSE
// Hamiltonian and the screening, so that all energy-weight terms are
// exercised.

#include "xtp_libint2.h"
#define BOOST_TEST_MAIN

#define BOOST_TEST_MODULE bsegradient_test

// Standard includes
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <vector>

// Third party includes
#include <boost/test/unit_test.hpp>

// Local VOTCA includes
#include "votca/xtp/aomatrix.h"
#include "votca/xtp/basisset.h"
#include "votca/xtp/bse.h"
#include "votca/xtp/bse_uks.h"
#include "votca/xtp/dftengine.h"
#include "votca/xtp/excitonfollow.h"
#include "votca/xtp/orbitals.h"
#include "votca/xtp/rpa_uks.h"
#include "votca/xtp/threecenter.h"

using namespace votca::xtp;
using votca::Index;

BOOST_AUTO_TEST_SUITE(bsegradient_test)

namespace {

constexpr double kAngstromPerBohr = 0.52917721090380;

std::string DataFile(const std::string& name) {
  return std::string(XTP_TEST_DATA_FOLDER) + "/diabatization/" + name;
}

QMMolecule BuildWater(const Eigen::Matrix3d& pos) {
  QMMolecule mol(" ", 0);
  const char* names[3] = {"O", "H", "H"};
  std::ostringstream xyz;
  xyz.precision(12);
  xyz << "3\n\n";
  for (Index a = 0; a < 3; ++a) {
    xyz << names[a] << " " << pos(a, 0) << " " << pos(a, 1) << " " << pos(a, 2)
        << "\n";
  }
  std::string path = "/tmp/xtp_test_bsegradient_water.xyz";
  std::ofstream out(path);
  out << xyz.str();
  out.close();
  mol.LoadFromFile(path);
  return mol;
}

Eigen::Matrix3d WaterPositions() {
  Eigen::Matrix3d pos;
  pos << 0.0, 0.0, 0.1, 0.96, 0.05, 0.0, -0.24, 0.93, -0.07;
  return pos;
}

votca::xtp::Logger& TestLog() {
  static votca::xtp::Logger log;
  return log;
}

// field: a homogeneous electric field (a.u.), H0 -= F . r (DFTEngine
// externalfield)
void InitializeEngine(DFTEngine& dft, const std::string& functional,
                      const Eigen::Vector3d& field = Eigen::Vector3d::Zero(),
                      Index charge = 0, Index spin = 1) {
  dft.setLogger(&TestLog());
  std::string xml_path = "/tmp/xtp_test_bsegradient_dft.xml";
  std::ofstream xml(xml_path);
  xml << "<dftpackage>\n<spin>" << spin << "</spin>\n<name>xtp</name>\n<charge>"
      << charge << "</charge>\n";
  if (!field.isZero()) {
    xml.precision(17);
    xml << "<externalfield>" << field(0) << " " << field(1) << " " << field(2)
        << "</externalfield>\n";
  }
  xml << "<functional>" << functional << "</functional>\n";
  xml << "<basisset>" << DataFile("def2-svp.xml") << "</basisset>\n";
  xml << "<auxbasisset>" << DataFile("aux-def2-svp.xml") << "</auxbasisset>\n";
  xml << "<initial_guess>independent</initial_guess>\n<xtpdft>\n";
  xml << "<screening_eps>1e-12</screening_eps>\n";
  xml << "<fock_matrix_reset>3</fock_matrix_reset>\n<convergence>\n";
  xml << "  <energy>1e-12</energy>\n  <method>DIIS</method>\n";
  xml << "  <DIIS_start>0.002</DIIS_start>\n  <ADIIS_start>0.8</ADIIS_start>\n";
  xml << "  <DIIS_length>20</DIIS_length>\n  <levelshift>0.0</levelshift>\n";
  xml << "  <levelshift_end>0.2</levelshift_end>\n";
  xml << "  <max_iterations>200</max_iterations>\n  <error>1e-10</error>\n";
  xml << "  <DIIS_maxout>false</DIIS_maxout>\n  <mixing>0.7</mixing>\n";
  xml << "  <mixing_max>0.98</mixing_max>\n  <mixing_end>0.8</mixing_end>\n";
  xml << "  <davidson_max_iter>50</davidson_max_iter>\n</convergence>\n";
  xml << "<integration_grid>fine</integration_grid>\n";
  xml << "<max_iterations>200</max_iterations>\n</xtpdft>\n</dftpackage>\n";
  xml.close();
  votca::tools::Property prop;
  prop.LoadFromXML(xml_path);
  dft.Initialize(prop.get("dftpackage"));
}

struct Windows {
  Index vmin, cmax, rpamin, rpamax;
};

// Fixed corrections, absolute levels: different in the BSE Hamiltonian and
// the screening.
Eigen::VectorXd ShiftBSE(Index nmo, Index homo) {
  Eigen::VectorXd a(nmo);
  for (Index p = 0; p < nmo; ++p) {
    a(p) = (p <= homo) ? -0.04 - 0.01 * double(homo - p)
                       : 0.06 + 0.004 * double(p - homo);
  }
  return a;
}
Eigen::VectorXd ShiftRPA(Index nmo, Index homo) {
  Eigen::VectorXd a(nmo);
  for (Index p = 0; p < nmo; ++p) {
    a(p) = (p <= homo) ? -0.02 + 0.003 * double(homo - p)
                       : 0.03 + 0.002 * double(p - homo);
  }
  return a;
}

// Lowest TDA BSE state for the converged ground state in orb.
double SolveBSE(Orbitals& orb, const Windows& w, bool singlet, bool tda,
                Eigen::VectorXd* X = nullptr, Eigen::VectorXd* Y = nullptr) {
  QMMolecule mol = orb.QMAtoms();
  BasisSet dftset;
  dftset.Load(DataFile("def2-svp.xml"));
  BasisSet auxset;
  auxset.Load(DataFile("aux-def2-svp.xml"));
  AOBasis dftbasis;
  dftbasis.Fill(dftset, mol);
  AOBasis auxbasis;
  auxbasis.Fill(auxset, mol);

  const Eigen::VectorXd& eps = orb.MOs().eigenvalues();
  const Index nmo = eps.size();
  const Index homo = orb.getHomo();
  const Eigen::VectorXd a = ShiftBSE(nmo, homo);
  const Eigen::VectorXd pi = ShiftRPA(nmo, homo);

  TCMatrix_gwbse Mmn;
  Mmn.Initialize(auxbasis.AOBasisSize(), w.rpamin, w.rpamax, w.rpamin,
                 w.rpamax);
  Mmn.Fill(auxbasis, dftbasis, orb.MOs().eigenvectors());

  BSE::options opt;
  opt.useTDA = tda;
  opt.homo = homo;
  opt.rpamin = w.rpamin;
  opt.rpamax = w.rpamax;
  opt.qpmin = w.vmin;
  opt.qpmax = w.cmax;
  opt.vmin = w.vmin;
  opt.cmax = w.cmax;
  opt.nmax = 3;
  opt.davidson_correction = "DPR";
  opt.davidson_tolerance = "lapack";
  opt.davidson_update = "safe";
  opt.davidson_maxiter = 100;
  opt.min_print_weight = 0.5;
  opt.use_Hqp_offdiag = false;
  opt.max_dyn_iter = 0;
  opt.dyn_tolerance = 1e-5;

  const Index nqp = w.cmax - w.vmin + 1;
  Eigen::MatrixXd Hqp =
      (eps.segment(w.vmin, nqp) + a.segment(w.vmin, nqp)).asDiagonal();
  Eigen::VectorXd rpa_energies =
      eps.segment(w.rpamin, w.rpamax - w.rpamin + 1) +
      pi.segment(w.rpamin, w.rpamax - w.rpamin + 1);

  orb.setBSEindices(w.vmin, w.cmax);
  orb.setTDAApprox(tda);
  orb.RPAInputEnergies() = rpa_energies;
  BSE bse(TestLog(), Mmn);
  bse.configure(opt, rpa_energies, Hqp);
  const votca::tools::EigenSystem* es;
  if (singlet) {
    bse.Solve_singlets(orb);
    es = &orb.BSESinglets();
  } else {
    bse.Solve_triplets(orb);
    es = &orb.BSETriplets();
  }
  if (X != nullptr) {
    *X = es->eigenvectors().col(0);
  }
  if (Y != nullptr && !tda) {
    *Y = es->eigenvectors2().col(0);
  }
  return es->eigenvalues()(0);
}

Orbitals RunSCF(const Eigen::Matrix3d& pos, DFTEngine& dft, Index charge = 0,
                Index spin = 1) {
  Orbitals orb;
  orb.QMAtoms() = BuildWater(pos);
  orb.setChargeAndSpin(charge, spin);
  BOOST_REQUIRE(dft.Evaluate(orb));
  return orb;
}

void CheckGradient(const std::string& functional, const Windows& w,
                   bool singlet, bool tda = true) {
  // the gradient needs first derivatives of the one-body, 2- and 3-centre
  // integrals; libint2 builds without them throw in BSEExcitationGradient
  if (!HasLibint2DerivativeSupport()) {
    std::cout << "SKIPPING: this libint2 build lacks derivative integrals"
              << std::endl;
    return;
  }
  DFTEngine dft;
  InitializeEngine(dft, functional);
  Orbitals orb = RunSCF(WaterPositions(), dft);
  Eigen::VectorXd X;
  Eigen::VectorXd Y;
  const double omega_ref = SolveBSE(orb, w, singlet, tda, &X, &Y);

  const Eigen::VectorXd& eps = orb.MOs().eigenvalues();
  const Index nmo = eps.size();
  const Index homo = orb.getHomo();
  DFTEngine::BSEGradientInput in;
  in.singlet = singlet;
  in.vmin = w.vmin;
  in.cmax = w.cmax;
  in.rpamin = w.rpamin;
  in.rpamax = w.rpamax;
  in.X = X;
  in.Y = Y;
  in.energies_bse = eps.segment(w.vmin, w.cmax - w.vmin + 1) +
                    ShiftBSE(nmo, homo).segment(w.vmin, w.cmax - w.vmin + 1);
  in.energies_rpa =
      eps.segment(w.rpamin, w.rpamax - w.rpamin + 1) +
      ShiftRPA(nmo, homo).segment(w.rpamin, w.rpamax - w.rpamin + 1);
  DFTEngine::BSEGradientResult res = dft.BSEExcitationGradient(orb, in);

  BOOST_CHECK_SMALL(res.omega - omega_ref, 1e-9);

  // Directional finite differences: each direction costs two SCF + BSE
  // runs instead of 18 for the full 3x3 gradient, which timed out in CI
  // Debug builds (unit_test_bsegradient > 1500 s on fedora:latest). Fixed,
  // non-symmetric displacements of all atoms, so an error in any gradient
  // component shows up; Debug builds check only the first.
  // Angstrom; smaller steps are limited by SCF and grid noise (~5e-6)
  const double h = 5e-4;
  std::vector<Eigen::Matrix3d> directions(2);
  directions[0] << 0.31, -0.52, 0.17,  //
      -0.44, 0.08, 0.61,               //
      0.23, 0.57, -0.29;
  directions[1] << -0.12, 0.35, 0.48,  //
      0.27, -0.63, 0.09,               //
      0.54, 0.14, -0.38;
#ifndef NDEBUG
  directions.resize(1);
#endif
  const double gnorm = res.gradient.norm();
  double err = 0.0;
  for (const Eigen::Matrix3d& d0 : directions) {
    const Eigen::Matrix3d d = d0 / d0.norm();
    DFTEngine dp;
    InitializeEngine(dp, functional);
    Orbitals op = RunSCF(WaterPositions() + h * d, dp);
    DFTEngine dm;
    InitializeEngine(dm, functional);
    Orbitals om = RunSCF(WaterPositions() - h * d, dm);
    // gradient rows are atoms, columns x,y,z (Hartree/Bohr), as d
    const double fd =
        (SolveBSE(op, w, singlet, tda) - SolveBSE(om, w, singlet, tda)) /
        (2.0 * h) * kAngstromPerBohr;
    const double analytic = (res.gradient.array() * d.array()).sum();
    err = std::max(err, std::abs(analytic - fd) / gnorm);
    std::cout << "  direction derivative: analytic " << analytic
              << ", finite difference " << fd << std::endl;
  }
  std::cout << functional << (singlet ? " singlet" : " triplet")
            << (tda ? " TDA" : " full BSE") << " windows " << w.vmin << "-"
            << w.cmax << " / " << w.rpamin << "-" << w.rpamax << ": Omega "
            << res.omega << ", max rel. error " << err << "\nanalytic\n"
            << res.gradient << std::endl;
  BOOST_CHECK_SMALL(res.gradient.colwise().sum().cwiseAbs().maxCoeff(), 1e-6);
  BOOST_CHECK_SMALL(err, 5e-5);
}

// Gradients of single levels (the QP-level targets) with fixed corrections:
// then they are the derivatives of the KS energies, checked against finite
// differences of the SCF eigenvalues.
void CheckLevelGradients(const std::string& functional, const Windows& w) {
  if (!HasLibint2DerivativeSupport()) {
    std::cout << "SKIPPING: this libint2 build lacks derivative integrals"
              << std::endl;
    return;
  }
  DFTEngine dft;
  InitializeEngine(dft, functional);
  Orbitals orb = RunSCF(WaterPositions(), dft);
  const Eigen::VectorXd& eps = orb.MOs().eigenvalues();
  const Index nmo = eps.size();
  const Index homo = orb.getHomo();
  DFTEngine::BSEGradientInput in;
  in.vmin = w.vmin;
  in.cmax = w.cmax;
  in.rpamin = w.rpamin;
  in.rpamax = w.rpamax;
  in.energies_bse = eps.segment(w.vmin, w.cmax - w.vmin + 1) +
                    ShiftBSE(nmo, homo).segment(w.vmin, w.cmax - w.vmin + 1);
  in.energies_rpa =
      eps.segment(w.rpamin, w.rpamax - w.rpamin + 1) +
      ShiftRPA(nmo, homo).segment(w.rpamin, w.rpamax - w.rpamin + 1);
  in.qp_levels = {homo - 1, homo, homo + 1, homo + 3};
  const DFTEngine::BSEGradientResult res = dft.BSEExcitationGradient(orb, in);
  BOOST_REQUIRE_EQUAL(res.qp_gradients.size(), in.qp_levels.size());
  BOOST_CHECK_EQUAL(res.gradient.size(), 0);

  const double h = 5e-4;
  Eigen::Matrix3d d;
  d << 0.31, -0.52, 0.17,  //
      -0.44, 0.08, 0.61,   //
      0.23, 0.57, -0.29;
  d /= d.norm();
  DFTEngine dp;
  InitializeEngine(dp, functional);
  const Orbitals op = RunSCF(WaterPositions() + h * d, dp);
  DFTEngine dm;
  InitializeEngine(dm, functional);
  const Orbitals om = RunSCF(WaterPositions() - h * d, dm);
  for (std::size_t l = 0; l < in.qp_levels.size(); ++l) {
    const Index p = in.qp_levels[l];
    const double fd = (op.MOs().eigenvalues()(p) - om.MOs().eigenvalues()(p)) /
                      (2.0 * h) * kAngstromPerBohr;
    const Eigen::MatrixXd& grad = res.qp_gradients[l];
    const double analytic = (grad.array() * d.array()).sum();
    std::cout << "  level " << p << ": analytic " << analytic
              << ", finite difference " << fd << std::endl;
    // The finite differences carry an absolute noise of up to ~3e-6
    // Hartree/Bohr (SCF eigenvalues reproducible to ~1e-9 Hartree, depending
    // on the thread count); the HOMO derivative along d is only ~2e-4, so a
    // purely relative check fails on the noise (seen in CI with one thread).
    BOOST_CHECK_SMALL(std::abs(analytic - fd), 5e-5 * grad.norm() + 1e-5);
    BOOST_CHECK_SMALL(grad.colwise().sum().cwiseAbs().maxCoeff(), 1e-6);
  }
}

// The relaxed densities of BSEExcitationGradient: with H0 -= F . r, the
// response of the BSE excitation energy (and of single levels) to the field
// is dOmega/dF_k = -Tr(r_k P), checked against finite fields.
void CheckRelaxedDensities(const std::string& functional, const Windows& w,
                           bool singlet, bool tda) {
  if (!HasLibint2DerivativeSupport()) {
    std::cout << "SKIPPING: this libint2 build lacks derivative integrals"
              << std::endl;
    return;
  }
  DFTEngine dft;
  InitializeEngine(dft, functional);
  Orbitals orb = RunSCF(WaterPositions(), dft);
  Eigen::VectorXd X;
  Eigen::VectorXd Y;
  SolveBSE(orb, w, singlet, tda, &X, &Y);
  const Eigen::VectorXd& eps = orb.MOs().eigenvalues();
  const Index nmo = eps.size();
  const Index homo = orb.getHomo();
  DFTEngine::BSEGradientInput in;
  in.singlet = singlet;
  in.vmin = w.vmin;
  in.cmax = w.cmax;
  in.rpamin = w.rpamin;
  in.rpamax = w.rpamax;
  in.X = X;
  in.Y = Y;
  in.energies_bse = eps.segment(w.vmin, w.cmax - w.vmin + 1) +
                    ShiftBSE(nmo, homo).segment(w.vmin, w.cmax - w.vmin + 1);
  in.energies_rpa =
      eps.segment(w.rpamin, w.rpamax - w.rpamin + 1) +
      ShiftRPA(nmo, homo).segment(w.rpamin, w.rpamax - w.rpamin + 1);
  const DFTEngine::BSEGradientResult res = dft.BSEExcitationGradient(orb, in);
  {
    // density_only: the same density without the integral derivatives
    DFTEngine::BSEGradientInput din = in;
    din.density_only = true;
    const DFTEngine::BSEGradientResult dres =
        dft.BSEExcitationGradient(orb, din);
    BOOST_CHECK_EQUAL(dres.gradient.size(), 0);
    BOOST_CHECK_SMALL(
        (dres.relaxed_density - res.relaxed_density).cwiseAbs().maxCoeff(),
        1e-12);
  }
  DFTEngine::BSEGradientInput lin = in;
  lin.X.resize(0);
  lin.Y.resize(0);
  lin.qp_levels = {homo, homo + 1};
  const DFTEngine::BSEGradientResult lres = dft.BSEExcitationGradient(orb, lin);
  BOOST_REQUIRE_EQUAL(lres.qp_relaxed_densities.size(), 2);

  BasisSet dftset;
  dftset.Load(DataFile("def2-svp.xml"));
  AOBasis dftbasis;
  dftbasis.Fill(dftset, orb.QMAtoms());
  AODipole dipole;
  dipole.setCenter(orb.QMAtoms().getPos());
  dipole.Fill(dftbasis);
  AOOverlap overlap;
  overlap.Fill(dftbasis);
  // difference densities: no change of the electron number
  BOOST_CHECK_SMALL((res.relaxed_density.cwiseProduct(overlap.Matrix())).sum(),
                    1e-8);

  const double f = 2e-4;  // a.u.
#ifdef NDEBUG
  const std::vector<Index> directions = {2, 0};
#else
  const std::vector<Index> directions = {2};  // Debug: one direction
#endif
  for (Index k : directions) {
    const Eigen::MatrixXd& rk = dipole.Matrix()[k];
    Eigen::Vector3d field = Eigen::Vector3d::Zero();
    field(k) = f;
    DFTEngine dp;
    InitializeEngine(dp, functional, field);
    Orbitals op = RunSCF(WaterPositions(), dp);
    DFTEngine dm;
    InitializeEngine(dm, functional, -field);
    Orbitals om = RunSCF(WaterPositions(), dm);
    const double fd =
        (SolveBSE(op, w, singlet, tda) - SolveBSE(om, w, singlet, tda)) /
        (2.0 * f);
    const double analytic = -(rk.cwiseProduct(res.relaxed_density)).sum();
    std::cout << "  field " << k << ": dOmega/dF analytic " << analytic
              << ", finite field " << fd << std::endl;
    BOOST_CHECK_SMALL(std::abs(analytic - fd), 1e-5 + 1e-4 * std::abs(fd));
    for (Index l = 0; l < 2; ++l) {
      const Index p = lin.qp_levels[std::size_t(l)];
      const double fdl =
          (op.MOs().eigenvalues()(p) - om.MOs().eigenvalues()(p)) / (2.0 * f);
      const double al =
          -(rk.cwiseProduct(lres.qp_relaxed_densities[std::size_t(l)])).sum();
      std::cout << "  field " << k << ": level " << p << " analytic " << al
                << ", finite field " << fdl << std::endl;
      BOOST_CHECK_SMALL(std::abs(al - fdl), 1e-5 + 1e-4 * std::abs(fdl));
    }
  }
}

}  // namespace

// Debug builds (Eigen without optimisation) are 50 to 60 times slower than
// Release here: with all cases the test ran for more than 1500 s in the CI
// Debug jobs. They keep the level gradients, the two full-BSE gradients,
// which also go through the TDA terms, and the TDA part of the
// root-following test. The UKS tests keep one representative of each
// path: the TDA (and for the closed-shell density one full-BSE) cases,
// one field direction, ppm G0W0 and exact evGW, one QP level.
#ifdef NDEBUG
const bool kAllCases = true;
#else
const bool kAllCases = false;
#endif

BOOST_AUTO_TEST_CASE(pbe0_level_gradients) {
  libint2::initialize();
  CheckLevelGradients("XC_HYB_GGA_XC_PBEH", Windows{1, 12, 0, 23});
  libint2::finalize();
}

BOOST_AUTO_TEST_CASE(pbe0_relaxed_densities) {
  libint2::initialize();
  CheckRelaxedDensities("XC_HYB_GGA_XC_PBEH", Windows{0, 23, 0, 23}, true,
                        false);
  libint2::finalize();
}

BOOST_AUTO_TEST_CASE(pbe0_singlet_full_windows) {
  if (!kAllCases) {
    std::cout << "SKIPPING pbe0_singlet_full_windows in a Debug build"
              << std::endl;
    return;
  }
  libint2::initialize();
  CheckGradient("XC_HYB_GGA_XC_PBEH", Windows{0, 23, 0, 23}, true);
  libint2::finalize();
}

BOOST_AUTO_TEST_CASE(pbe0_singlet_reduced_windows) {
  if (!kAllCases) {
    std::cout << "SKIPPING pbe0_singlet_reduced_windows in a Debug build"
              << std::endl;
    return;
  }
  libint2::initialize();
  CheckGradient("XC_HYB_GGA_XC_PBEH", Windows{1, 20, 1, 22}, true);
  libint2::finalize();
}

BOOST_AUTO_TEST_CASE(pbe0_triplet_reduced_windows) {
  if (!kAllCases) {
    std::cout << "SKIPPING pbe0_triplet_reduced_windows in a Debug build"
              << std::endl;
    return;
  }
  libint2::initialize();
  // core level outside the BSE window, highest virtuals outside both
  CheckGradient("XC_HYB_GGA_XC_PBEH", Windows{1, 18, 0, 21}, false);
  libint2::finalize();
}

BOOST_AUTO_TEST_CASE(pbe0_singlet_full_bse) {
  libint2::initialize();
  CheckGradient("XC_HYB_GGA_XC_PBEH", Windows{1, 20, 0, 22}, true, false);
  libint2::finalize();
}

BOOST_AUTO_TEST_CASE(pbe0_triplet_full_bse) {
  libint2::initialize();
  CheckGradient("XC_HYB_GGA_XC_PBEH", Windows{0, 23, 0, 23}, false, false);
  libint2::finalize();
}

// Root following (ExcitonOverlaps): unit overlap with itself and zero with
// the other states at the same geometry; the mixed AO overlap against the
// joint basis of two geometries; the same state stays dominant after a
// small translation and a small distortion.
BOOST_AUTO_TEST_CASE(exciton_overlaps_root_following) {
  libint2::initialize();
  const Windows w{0, 23, 0, 23};
  for (bool tda : {true, false}) {
    if (!tda && !kAllCases) {
      continue;
    }
    DFTEngine d0;
    InitializeEngine(d0, "XC_HYB_GGA_XC_PBEH");
    Orbitals o0 = RunSCF(WaterPositions(), d0);
    SolveBSE(o0, w, true, tda);
    for (Index k = 0; k < 3; ++k) {
      const Eigen::VectorXd ov =
          ExcitonOverlaps(o0, QMState(QMStateType::Singlet, k, false), o0,
                          QMStateType::Singlet);
      for (Index i = 0; i < ov.size(); ++i) {
        BOOST_CHECK_SMALL(ov(i) - (i == k ? 1.0 : 0.0), 1e-8);
      }
    }
    Eigen::Matrix3d shifted = WaterPositions();
    shifted.rowwise() += Eigen::RowVector3d(0.03, -0.02, 0.01);
    DFTEngine d1;
    InitializeEngine(d1, "XC_HYB_GGA_XC_PBEH");
    Orbitals o1 = RunSCF(shifted, d1);
    SolveBSE(o1, w, true, tda);
    {
      // the mixed overlap is the off-diagonal block of the overlap of the
      // basis on both geometries together
      QMMolecule both(" ", 0);
      for (Index i = 0; i < 3; ++i) {
        both.push_back(
            QMAtom(i, o0.QMAtoms()[i].getElement(), o0.QMAtoms()[i].getPos()));
      }
      for (Index i = 0; i < 3; ++i) {
        both.push_back(QMAtom(3 + i, o1.QMAtoms()[i].getElement(),
                              o1.QMAtoms()[i].getPos()));
      }
      BasisSet bs;
      bs.Load(DataFile("def2-svp.xml"));
      AOBasis basis;
      basis.Fill(bs, both);
      AOOverlap joint;
      joint.Fill(basis);
      const Index n = o0.getBasisSetSize();
      BOOST_CHECK_SMALL(
          (MixedAOOverlap(o0, o1) - joint.Matrix().block(0, n, n, n))
              .cwiseAbs()
              .maxCoeff(),
          1e-12);
    }
    Eigen::Matrix3d bent = WaterPositions();
    bent(1, 0) += 0.03;
    bent(2, 1) -= 0.02;
    DFTEngine d2;
    InitializeEngine(d2, "XC_HYB_GGA_XC_PBEH");
    Orbitals o2 = RunSCF(bent, d2);
    SolveBSE(o2, w, true, tda);
    for (Index k = 0; k < 3; ++k) {
      const QMState sk(QMStateType::Singlet, k, false);
      const Eigen::VectorXd t =
          ExcitonOverlaps(o0, sk, o1, QMStateType::Singlet);
      const Eigen::VectorXd b =
          ExcitonOverlaps(o0, sk, o2, QMStateType::Singlet);
      std::cout << (tda ? "TDA" : "full BSE") << " S" << k + 1
                << " overlaps, translated: " << t.transpose()
                << "  distorted: " << b.transpose() << std::endl;
      // the true overlap drops with any displacement (core-like parts of
      // the AOs), but the state stays the dominant one
      Index best = 0;
      t.maxCoeff(&best);
      BOOST_CHECK_EQUAL(best, k);
      BOOST_CHECK_GT(t(k), 0.9);
      b.maxCoeff(&best);
      BOOST_CHECK_EQUAL(best, k);
      BOOST_CHECK_GT(b(k), 0.9);
    }
  }
  libint2::finalize();
}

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
