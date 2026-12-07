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
#include <functional>
#include <iostream>
#include <sstream>
#include <vector>

// Third party includes
#include <boost/test/unit_test.hpp>

// Local VOTCA includes
#include "votca/xtp/aogaussiansites.h"
#include "votca/xtp/aomatrix.h"
#include "votca/xtp/aopotential.h"
#include "votca/xtp/basisset.h"
#include "votca/xtp/bse.h"
#include "votca/xtp/bse_uks.h"
#include "votca/xtp/chargeresponse.h"
#include "votca/xtp/dftengine.h"
#include "votca/xtp/eeinteractor.h"
#include "votca/xtp/environmentscreening.h"
#include "votca/xtp/excitonfollow.h"
#include "votca/xtp/gaussiankernel.h"
#include "votca/xtp/orbitals.h"
#include "votca/xtp/polarsite.h"
#include "votca/xtp/rpa_uks.h"
#include "votca/xtp/threecenter.h"
#include "votca/xtp/vxc_grid.h"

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
                      Index charge = 0, Index spin = 1, bool forces = false) {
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
  if (forces) {
    xml << "<compute_forces>true</compute_forces>\n";
  }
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
                Eigen::VectorXd* X = nullptr, Eigen::VectorXd* Y = nullptr,
                const ScreeningEnvironment* screening = nullptr) {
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
  if (screening != nullptr) {
    // as GWBSE: R in the metric of the stored integrals; dressed route, or
    // the bare one (W_tot explicit, exchange with v) without K_reac
    const Eigen::MatrixXd Bk =
        EnvironmentScreening::Kernel(auxbasis, *screening);
    bse.setReactionField(
        EnvironmentScreening::SymmetrizedReactionField(Bk, Mmn.InvSqrt()),
        screening->include_kreac);
  }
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

// External sites around water (bohr): a static site with charge, dipole
// and quadrupole, a point polar site with an induced dipole and a
// charge-response site with Gaussian induced charge and dipole; frozen
// moments, positions shifted by h * dir (nsites x 3).
std::vector<std::unique_ptr<StaticSite>> EmbeddingSites(
    const Eigen::MatrixXd& shift = Eigen::MatrixXd::Zero(3, 3)) {
  std::vector<std::unique_ptr<StaticSite>> sites;
  {
    auto s = std::make_unique<StaticSite>(
        0, "O", Eigen::Vector3d(3.6, -1.2, 1.5) + shift.row(0).transpose());
    Vector9d Q;
    Q << 0.30, 0.10, -0.15, 0.20, 0.25, -0.10, 0.15, 0.05, -0.20;
    s->setMultipole(Q, 2);
    sites.push_back(std::move(s));
  }
  {
    auto p = std::make_unique<PolarSite>(
        1, "H", Eigen::Vector3d(-2.8, 2.6, -1.0) + shift.row(1).transpose());
    Vector9d Q = Vector9d::Zero();
    Q(0) = -0.20;
    p->setMultipole(Q, 0);
    p->setInduced_Dipole(Eigen::Vector3d(0.05, -0.08, 0.03));
    sites.push_back(std::move(p));
  }
  {
    auto c = std::make_unique<PolarSite>(
        2, "C", Eigen::Vector3d(0.5, -3.4, -2.2) + shift.row(2).transpose());
    Vector9d Q = Vector9d::Zero();
    Q(0) = 0.10;
    c->setMultipole(Q, 0);
    c->setChargeResponse(1.2, false);
    c->setInduced_Charge(-0.15);
    c->setInduced_Dipole(Eigen::Vector3d(-0.04, 0.06, 0.02));
    sites.push_back(std::move(c));
  }
  return sites;
}

// fixed, non-symmetric directions for the atoms and the sites
Eigen::Matrix3d AtomDirection() {
  Eigen::Matrix3d d;
  d << 0.31, -0.52, 0.17, -0.44, 0.08, 0.61, 0.23, 0.57, -0.29;
  return d / d.norm();
}
Eigen::Matrix3d SiteDirection() {
  Eigen::Matrix3d d;
  d << -0.12, 0.35, 0.48, 0.27, -0.63, 0.09, 0.54, 0.14, -0.38;
  return d / d.norm();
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

// Ground-state forces on the atoms and on frozen external sites (charge,
// dipole, quadrupole, induced dipole, charge-response Gaussians) against
// directional finite differences of the total energy.
BOOST_AUTO_TEST_CASE(embedded_ground_state_forces) {
  libint2::initialize();
  if (!HasLibint2DerivativeSupport()) {
    std::cout << "SKIPPING: this libint2 build lacks derivative integrals"
              << std::endl;
    libint2::finalize();
    return;
  }
  const std::string xc = "XC_HYB_GGA_XC_PBEH";
  auto energy = [&](const Eigen::Matrix3d& pos, const Eigen::MatrixXd& shift) {
    std::vector<std::unique_ptr<StaticSite>> sites = EmbeddingSites(shift);
    DFTEngine dft;
    InitializeEngine(dft, xc);
    dft.setExternalcharges(&sites);
    return RunSCF(pos, dft).getDFTTotalEnergy();
  };
  std::vector<std::unique_ptr<StaticSite>> sites = EmbeddingSites();
  DFTEngine dft;
  InitializeEngine(dft, xc, Eigen::Vector3d::Zero(), 0, 1, true);
  dft.setExternalcharges(&sites);
  const Orbitals orb = RunSCF(WaterPositions(), dft);
  BOOST_REQUIRE(orb.hasSiteForces());
  const Eigen::MatrixXd& F = orb.getForces();
  const Eigen::MatrixXd& Fs = orb.getSiteForces();
  // forces in Hartree/Bohr, positions here in Angstrom (water) and bohr
  // (sites)
  const double h = 5e-4;
  const Eigen::Matrix3d da = AtomDirection();
  const double fd_atoms =
      (energy(WaterPositions() + h * da, Eigen::Matrix3d::Zero()) -
       energy(WaterPositions() - h * da, Eigen::Matrix3d::Zero())) /
      (2.0 * h) * kAngstromPerBohr;
  const double an_atoms = -(F.array() * da.array()).sum();
  const double hs = 1e-3;
  const Eigen::Matrix3d ds = SiteDirection();
  const double fd_sites =
      (energy(WaterPositions(), hs * ds) - energy(WaterPositions(), -hs * ds)) /
      (2.0 * hs);
  const double an_sites = -(Fs.array() * ds.array()).sum();
  const Eigen::Vector3d net = F.colwise().sum() + Fs.colwise().sum();
  std::cout << "embedded ground state: atoms analytic " << an_atoms << " FD "
            << fd_atoms << "; sites analytic " << an_sites << " FD " << fd_sites
            << "; net force " << net.transpose() << std::endl;
  BOOST_CHECK_SMALL(std::abs(an_atoms - fd_atoms), 5e-5 * F.norm() + 1e-6);
  BOOST_CHECK_SMALL(std::abs(an_sites - fd_sites), 5e-5 * Fs.norm() + 1e-6);
  BOOST_CHECK_SMALL(net.cwiseAbs().maxCoeff(), 1e-5);
  libint2::finalize();
}

// The same for the BSE excitation energy (fixed corrections): the external
// sites enter through the relaxed density.
BOOST_AUTO_TEST_CASE(embedded_bse_gradient) {
  if (!kAllCases) {
    std::cout << "SKIPPING embedded_bse_gradient in a Debug build" << std::endl;
    return;
  }
  libint2::initialize();
  if (!HasLibint2DerivativeSupport()) {
    std::cout << "SKIPPING: this libint2 build lacks derivative integrals"
              << std::endl;
    libint2::finalize();
    return;
  }
  const std::string xc = "XC_HYB_GGA_XC_PBEH";
  const Windows w{0, 23, 0, 23};
  auto omega = [&](const Eigen::Matrix3d& pos, const Eigen::MatrixXd& shift) {
    std::vector<std::unique_ptr<StaticSite>> sites = EmbeddingSites(shift);
    DFTEngine dft;
    InitializeEngine(dft, xc);
    dft.setExternalcharges(&sites);
    Orbitals o = RunSCF(pos, dft);
    return SolveBSE(o, w, true, true);
  };
  std::vector<std::unique_ptr<StaticSite>> sites = EmbeddingSites();
  DFTEngine dft;
  InitializeEngine(dft, xc);
  dft.setExternalcharges(&sites);
  Orbitals orb = RunSCF(WaterPositions(), dft);
  Eigen::VectorXd X;
  Eigen::VectorXd Y;
  const double omega_ref = SolveBSE(orb, w, true, true, &X, &Y);
  const Eigen::VectorXd& eps = orb.MOs().eigenvalues();
  const Index nmo = eps.size();
  const Index homo = orb.getHomo();
  DFTEngine::BSEGradientInput in;
  in.singlet = true;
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
  BOOST_CHECK_SMALL(res.omega - omega_ref, 1e-9);
  BOOST_REQUIRE_EQUAL(res.site_gradient.rows(), 3);

  const double h = 5e-4;
  const Eigen::Matrix3d da = AtomDirection();
  const double fd_atoms =
      (omega(WaterPositions() + h * da, Eigen::Matrix3d::Zero()) -
       omega(WaterPositions() - h * da, Eigen::Matrix3d::Zero())) /
      (2.0 * h) * kAngstromPerBohr;
  const double an_atoms = (res.gradient.array() * da.array()).sum();
  const double hs = 1e-3;
  const Eigen::Matrix3d ds = SiteDirection();
  const double fd_sites =
      (omega(WaterPositions(), hs * ds) - omega(WaterPositions(), -hs * ds)) /
      (2.0 * hs);
  const double an_sites = (res.site_gradient.array() * ds.array()).sum();
  const Eigen::Vector3d net = res.gradient.colwise().sum().transpose() +
                              res.site_gradient.colwise().sum().transpose();
  std::cout << "embedded BSE: atoms analytic " << an_atoms << " FD " << fd_atoms
            << "; sites analytic " << an_sites << " FD " << fd_sites << "; net "
            << net.transpose() << std::endl;
  BOOST_CHECK_SMALL(std::abs(an_atoms - fd_atoms),
                    5e-5 * res.gradient.norm() + 1e-6);
  BOOST_CHECK_SMALL(std::abs(an_sites - fd_sites),
                    5e-5 * res.site_gradient.norm() + 1e-6);
  BOOST_CHECK_SMALL(net.cwiseAbs().maxCoeff(), 1e-6);
  libint2::finalize();
}

// Homogeneous field and Ewald background: the other frozen external
// potentials. configure(dft, mol) installs the potential for the molecule
// at its current geometry (the field goes in through the options).
namespace {
using Configure = std::function<void(DFTEngine&, const QMMolecule&)>;

const Eigen::Vector3d kField(0.012, -0.020, 0.015);

// A smooth background potential: a few distant point charges (bohr),
// evaluated on the integration grid and at the nuclei as QMRegion does
// with EwaldRegion::PotentialAt.
struct Background {
  std::vector<std::pair<Eigen::Vector3d, double>> charges = {
      {Eigen::Vector3d(9.0, -2.0, 3.0), 0.8},
      {Eigen::Vector3d(-7.5, 6.0, -1.0), -0.6},
      {Eigen::Vector3d(1.0, -3.0, -9.5), 0.5}};
  double Phi(const Eigen::Vector3d& r) const {
    double phi = 0.0;
    for (const auto& c : charges) {
      phi += c.second / (r - c.first).norm();
    }
    return phi;
  }
  Eigen::Vector3d GradPhi(const Eigen::Vector3d& r) const {
    Eigen::Vector3d g = Eigen::Vector3d::Zero();
    for (const auto& c : charges) {
      const Eigen::Vector3d d = r - c.first;
      g -= c.second * d / std::pow(d.norm(), 3);
    }
    return g;
  }
};

void InstallBackground(DFTEngine& dft, const QMMolecule& mol) {
  const Background bg;
  BasisSet bs;
  bs.Load(DataFile("def2-svp.xml"));
  AOBasis basis;
  basis.Fill(bs, mol);
  Vxc_Grid grid;
  grid.GridSetup("fine", mol, basis);
  for (Index i = 0; i < grid.getBoxesSize(); ++i) {
    GridBox& box = grid[i];
    std::vector<double>& values = box.getPotentialValues();
    values.clear();
    for (const Eigen::Vector3d& r : box.getGridPoints()) {
      values.push_back(bg.Phi(r));
    }
  }
  double e_nuc = 0.0;
  Eigen::MatrixXd g_nuc(mol.size(), 3);
  for (Index a = 0; a < mol.size(); ++a) {
    const double z = double(mol[a].getNuccharge());
    e_nuc += z * bg.Phi(mol[a].getPos());
    g_nuc.row(a) = z * bg.GradPhi(mol[a].getPos()).transpose();
  }
  // only coordinates and values of the grid are read by the engine
  dft.setEwaldgrid(grid);
  dft.setEwaldNuclearEnergy(e_nuc);
  dft.setEwaldNuclearGradient(g_nuc);
}

// ground-state forces against finite differences of the total energy
void CheckExternalForces(const std::string& label, const Eigen::Vector3d& field,
                         const Configure& configure) {
  const std::string xc = "XC_HYB_GGA_XC_PBEH";
  auto energy = [&](const Eigen::Matrix3d& pos) {
    DFTEngine dft;
    InitializeEngine(dft, xc, field);
    configure(dft, BuildWater(pos));
    return RunSCF(pos, dft).getDFTTotalEnergy();
  };
  DFTEngine dft;
  InitializeEngine(dft, xc, field, 0, 1, true);
  configure(dft, BuildWater(WaterPositions()));
  const Orbitals orb = RunSCF(WaterPositions(), dft);
  BOOST_REQUIRE(orb.hasForces());
  const Eigen::MatrixXd& F = orb.getForces();
  const double h = 5e-4;
  const Eigen::Matrix3d da = AtomDirection();
  const double fd =
      (energy(WaterPositions() + h * da) - energy(WaterPositions() - h * da)) /
      (2.0 * h) * kAngstromPerBohr;
  const double an = -(F.array() * da.array()).sum();
  std::cout << label << " ground state: analytic " << an << " FD " << fd
            << "; net force " << F.colwise().sum() << std::endl;
  BOOST_CHECK_SMALL(std::abs(an - fd), 5e-5 * F.norm() + 1e-6);
}

// BSE excitation energy (fixed corrections) against finite differences
void CheckExternalBSEGradient(const std::string& label,
                              const Eigen::Vector3d& field,
                              const Configure& configure) {
  const std::string xc = "XC_HYB_GGA_XC_PBEH";
  const Windows w{0, 23, 0, 23};
  auto omega = [&](const Eigen::Matrix3d& pos) {
    DFTEngine dft;
    InitializeEngine(dft, xc, field);
    configure(dft, BuildWater(pos));
    Orbitals o = RunSCF(pos, dft);
    return SolveBSE(o, w, true, true);
  };
  DFTEngine dft;
  InitializeEngine(dft, xc, field);
  configure(dft, BuildWater(WaterPositions()));
  Orbitals orb = RunSCF(WaterPositions(), dft);
  Eigen::VectorXd X;
  Eigen::VectorXd Y;
  const double omega_ref = SolveBSE(orb, w, true, true, &X, &Y);
  const Eigen::VectorXd& eps = orb.MOs().eigenvalues();
  const Index nmo = eps.size();
  const Index homo = orb.getHomo();
  DFTEngine::BSEGradientInput in;
  in.singlet = true;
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
  BOOST_CHECK_SMALL(res.omega - omega_ref, 1e-9);
  const double h = 5e-4;
  const Eigen::Matrix3d da = AtomDirection();
  const double fd =
      (omega(WaterPositions() + h * da) - omega(WaterPositions() - h * da)) /
      (2.0 * h) * kAngstromPerBohr;
  const double an = (res.gradient.array() * da.array()).sum();
  std::cout << label << " BSE: analytic " << an << " FD " << fd << std::endl;
  BOOST_CHECK_SMALL(std::abs(an - fd), 5e-5 * res.gradient.norm() + 1e-6);
}

void NoExternal(DFTEngine&, const QMMolecule&) {}
}  // namespace

// Homogeneous field: the nuclei feel Z_A F, the electrons the field through
// the density; for the neutral molecule the net force vanishes.
BOOST_AUTO_TEST_CASE(field_forces) {
  libint2::initialize();
  if (!HasLibint2DerivativeSupport()) {
    std::cout << "SKIPPING: this libint2 build lacks derivative integrals"
              << std::endl;
    libint2::finalize();
    return;
  }
  CheckExternalForces("field", kField, NoExternal);
  if (kAllCases) {
    CheckExternalBSEGradient("field", kField, NoExternal);
  }
  libint2::finalize();
}

// Ewald background (a potential on the integration grid plus the nuclei in
// the same potential), here a smooth model potential.
BOOST_AUTO_TEST_CASE(ewald_background_forces) {
  libint2::initialize();
  if (!HasLibint2DerivativeSupport()) {
    std::cout << "SKIPPING: this libint2 build lacks derivative integrals"
              << std::endl;
    libint2::finalize();
    return;
  }
  CheckExternalForces("Ewald", Eigen::Vector3d::Zero(), InstallBackground);
  if (kAllCases) {
    CheckExternalBSEGradient("Ewald", Eigen::Vector3d::Zero(),
                             InstallBackground);
  }
  libint2::finalize();
}

// Polarizable embedding converged self-consistently, as in the iterative
// QM/MM scheme: one polarizable site (charge, isotropic polarizability)
// whose induced dipole mu = alpha F is iterated against the field F of the
// QM density (ground state) or of the relaxed S1 density (with
// qmregion.relaxed_density). The total energy E_QM(R, mu) + mu^2/(2 alpha)
// is then stationary in mu, so the forces at frozen moments are its exact
// derivatives: checked against finite differences of the converged total
// energy (mu re-converged at each displaced geometry).
namespace {
struct PolarizableResult {
  double energy;          // converged total energy (Hartree)
  Eigen::MatrixXd force;  // analytic force at frozen mu (Hartree/Bohr)
  Eigen::Vector3d mu;
};

// mode: ground state; S1 with the site converged against the relaxed S1
// density; S1 with the site converged against the ground state
enum class Polarization { Ground, ExcitedRelaxed, ExcitedOnGround };

PolarizableResult ConvergePolarizable(const Eigen::Matrix3d& pos,
                                      Polarization mode, bool forces) {
  const bool excited = mode == Polarization::ExcitedRelaxed;
  const std::string xc = "XC_HYB_GGA_XC_PBEH";
  const Windows w{0, 23, 0, 23};
  const double alpha = 8.0;
  const Eigen::Vector3d site_pos(3.2, -1.6, 1.4);
  Eigen::Vector3d mu = Eigen::Vector3d::Zero();
  PolarizableResult result;
  for (Index iter = 0; iter < 60; ++iter) {
    std::vector<std::unique_ptr<StaticSite>> sites;
    auto p = std::make_unique<PolarSite>(0, "O", site_pos);
    Vector9d Q = Vector9d::Zero();
    Q(0) = 0.4;
    p->setMultipole(Q, 0);
    p->setpolarization(alpha * Eigen::Matrix3d::Identity());
    p->setInduced_Dipole(mu);
    sites.push_back(std::move(p));
    DFTEngine dft;
    InitializeEngine(dft, xc, Eigen::Vector3d::Zero(), 0, 1, forces);
    dft.setExternalcharges(&sites);
    Orbitals orb = RunSCF(pos, dft);
    double energy = orb.getDFTTotalEnergy();
    Eigen::MatrixXd D = orb.DensityMatrixGroundState();
    Eigen::MatrixXd force = forces ? orb.getForces() : Eigen::MatrixXd();
    if (excited) {
      Eigen::VectorXd X;
      Eigen::VectorXd Y;
      const double omega = SolveBSE(orb, w, true, true, &X, &Y);
      energy += omega;
      const Eigen::VectorXd& eps = orb.MOs().eigenvalues();
      const Index nmo = eps.size();
      const Index homo = orb.getHomo();
      DFTEngine::BSEGradientInput in;
      in.singlet = true;
      in.vmin = w.vmin;
      in.cmax = w.cmax;
      in.rpamin = w.rpamin;
      in.rpamax = w.rpamax;
      in.X = X;
      in.Y = Y;
      in.energies_bse =
          eps.segment(w.vmin, w.cmax - w.vmin + 1) +
          ShiftBSE(nmo, homo).segment(w.vmin, w.cmax - w.vmin + 1);
      in.energies_rpa =
          eps.segment(w.rpamin, w.rpamax - w.rpamin + 1) +
          ShiftRPA(nmo, homo).segment(w.rpamin, w.rpamax - w.rpamin + 1);
      in.density_only = !forces;
      const DFTEngine::BSEGradientResult res =
          dft.BSEExcitationGradient(orb, in);
      D += res.relaxed_density;
      if (forces) {
        force -= res.gradient;
      }
    }
    // F = -dE_QM/dmu: electrons (D) and nuclei, linear in mu
    Eigen::Vector3d field;
    {
      BasisSet bs;
      bs.Load(DataFile("def2-svp.xml"));
      AOBasis basis;
      basis.Fill(bs, orb.QMAtoms());
      eeInteractor interactor;
      for (Index c = 0; c < 3; ++c) {
        StaticSite unit(0, "X", site_pos);
        Vector9d Qu = Vector9d::Zero();
        Qu.segment<3>(1) = Eigen::Vector3d::Unit(c);
        unit.setMultipole(Qu, 1);
        std::vector<std::unique_ptr<StaticSite>> u;
        u.push_back(std::make_unique<StaticSite>(unit));
        AOMultipole m;
        m.FillPotential(basis, u);
        double dE = m.Matrix().cwiseProduct(D).sum();
        for (const QMAtom& atom : orb.QMAtoms()) {
          StaticSite nucleus(atom, double(atom.getNuccharge()));
          dE += interactor.CalcStaticEnergy_site(unit, nucleus);
        }
        field(c) = -dE;
      }
    }
    const Eigen::Vector3d mu_new = alpha * field;
    result.energy = energy + 0.5 * mu.squaredNorm() / alpha;
    result.force = force;
    result.mu = mu;
    if ((mu_new - mu).cwiseAbs().maxCoeff() < 1e-9) {
      if (mode == Polarization::ExcitedOnGround) {
        // S1 on top of the ground-state polarized site; the gradient with
        // the response of the site through the ground state
        PolarSegment seg("site", 0);
        PolarSite site(0, "O", site_pos);
        site.setpolarization(alpha * Eigen::Matrix3d::Identity());
        seg.push_back(site);
        dft.setEnvironmentResponse({seg}, 0.39);
        Eigen::VectorXd X;
        Eigen::VectorXd Y;
        result.energy += SolveBSE(orb, w, true, true, &X, &Y);
        if (forces) {
          const Eigen::VectorXd& eps = orb.MOs().eigenvalues();
          const Index nmo = eps.size();
          const Index homo = orb.getHomo();
          DFTEngine::BSEGradientInput in;
          in.singlet = true;
          in.vmin = w.vmin;
          in.cmax = w.cmax;
          in.rpamin = w.rpamin;
          in.rpamax = w.rpamax;
          in.X = X;
          in.Y = Y;
          in.energies_bse =
              eps.segment(w.vmin, w.cmax - w.vmin + 1) +
              ShiftBSE(nmo, homo).segment(w.vmin, w.cmax - w.vmin + 1);
          in.energies_rpa =
              eps.segment(w.rpamin, w.rpamax - w.rpamin + 1) +
              ShiftRPA(nmo, homo).segment(w.rpamin, w.rpamax - w.rpamin + 1);
          result.force -= dft.BSEExcitationGradient(orb, in).gradient;
        }
      }
      break;
    }
    mu = mu_new;
  }
  return result;
}

// A charge-response molecule (two sites: Gaussian induced charges with
// charge flow Pi, Gaussian induced dipoles) converged against the ground
// state, S1 on top. Inside one charge-response segment there are no
// couplings, so its response to the QM charges is exact in closed form:
// dq = -Pi t_q, mu_k = -alpha_k t_mu,k, with t the couplings of the QM
// electrons and nuclei to unit Gaussian charges and dipoles; the classical
// energy is 1/2 dq Pi^+ dq + sum 1/2 mu^2 / alpha.
PolarizableResult ConvergeChargeResponse(const Eigen::Matrix3d& pos,
                                         bool forces) {
  const std::string xc = "XC_HYB_GGA_XC_PBEH";
  const Windows w{0, 23, 0, 23};
  const std::vector<Eigen::Vector3d> site_pos = {
      Eigen::Vector3d(3.4, -1.8, 1.5), Eigen::Vector3d(4.6, -0.4, 2.7)};
  const std::vector<double> q0 = {0.3, -0.3};
  const std::vector<double> alpha = {5.0, 3.0};
  const double width = 1.2;
  Eigen::Matrix2d pi;
  pi << 0.6, -0.6, -0.6, 0.6;
  const Eigen::Matrix2d pi_plus =
      Eigen::CompleteOrthogonalDecomposition<Eigen::Matrix2d>(pi)
          .pseudoInverse();
  auto segment = [&](const Eigen::Vector2d& dq,
                     const std::vector<Eigen::Vector3d>& mu) {
    PolarSegment seg("cr", 0);
    for (Index k = 0; k < 2; ++k) {
      PolarSite site(k, k == 0 ? "O" : "H", site_pos[std::size_t(k)]);
      Vector9d Q = Vector9d::Zero();
      Q(0) = q0[std::size_t(k)];
      site.setMultipole(Q, 0);
      site.setpolarization(alpha[std::size_t(k)] * Eigen::Matrix3d::Identity());
      site.setChargeResponse(width, false);
      site.setInduced_Charge(dq(k));
      site.setInduced_Dipole(mu[std::size_t(k)]);
      seg.push_back(site);
    }
    seg.setChargeResponse(ChargeResponse({"O", "H"}, Eigen::MatrixXd(pi)));
    return seg;
  };
  Eigen::Vector2d dq = Eigen::Vector2d::Zero();
  std::vector<Eigen::Vector3d> mu(2, Eigen::Vector3d::Zero());
  PolarizableResult result;
  for (Index iter = 0; iter < 80; ++iter) {
    const PolarSegment seg = segment(dq, mu);
    std::vector<std::unique_ptr<StaticSite>> sites;
    for (const PolarSite& site : seg) {
      sites.push_back(std::make_unique<PolarSite>(site));
    }
    DFTEngine dft;
    InitializeEngine(dft, xc, Eigen::Vector3d::Zero(), 0, 1, forces);
    dft.setExternalcharges(&sites);
    Orbitals orb = RunSCF(pos, dft);
    // couplings of the ground-state QM charges to the unit Gaussians
    BasisSet bs;
    bs.Load(DataFile("def2-svp.xml"));
    AOBasis basis;
    basis.Fill(bs, orb.QMAtoms());
    const Eigen::MatrixXd pg = AOGaussianSites::PotentialAndGradientAt(
        basis, orb.DensityMatrixGroundState(), site_pos, {width, width});
    Eigen::Vector2d tq;
    std::vector<Eigen::Vector3d> tmu(2);
    for (Index k = 0; k < 2; ++k) {
      tq(k) = -pg(k, 0);
      tmu[std::size_t(k)] = -pg.block<1, 3>(k, 1).transpose();
      for (const QMAtom& atom : orb.QMAtoms()) {
        const Eigen::Vector3d r = atom.getPos() - site_pos[std::size_t(k)];
        const GaussianKernel kern(r.norm(), width);
        tq(k) += double(atom.getNuccharge()) * kern.B0;
        tmu[std::size_t(k)] += double(atom.getNuccharge()) * kern.B1 * r;
      }
    }
    const Eigen::Vector2d dq_new = -pi * tq;
    std::vector<Eigen::Vector3d> mu_new(2);
    double change = (dq_new - dq).cwiseAbs().maxCoeff();
    double e_cl = 0.5 * dq.dot(pi_plus * dq);
    for (std::size_t k = 0; k < 2; ++k) {
      mu_new[k] = -alpha[k] * tmu[k];
      change = std::max(change, (mu_new[k] - mu[k]).cwiseAbs().maxCoeff());
      e_cl += 0.5 * mu[k].squaredNorm() / alpha[k];
    }
    result.energy = orb.getDFTTotalEnergy() + e_cl;
    result.force = forces ? orb.getForces() : Eigen::MatrixXd();
    result.mu = mu[0];
    if (change < 1e-9) {
      dft.setEnvironmentResponse({seg}, 0.39);
      Eigen::VectorXd X;
      Eigen::VectorXd Y;
      result.energy += SolveBSE(orb, w, true, true, &X, &Y);
      if (forces) {
        const Eigen::VectorXd& eps = orb.MOs().eigenvalues();
        const Index nmo = eps.size();
        const Index homo = orb.getHomo();
        DFTEngine::BSEGradientInput in;
        in.singlet = true;
        in.vmin = w.vmin;
        in.cmax = w.cmax;
        in.rpamin = w.rpamin;
        in.rpamax = w.rpamax;
        in.X = X;
        in.Y = Y;
        in.energies_bse =
            eps.segment(w.vmin, w.cmax - w.vmin + 1) +
            ShiftBSE(nmo, homo).segment(w.vmin, w.cmax - w.vmin + 1);
        in.energies_rpa =
            eps.segment(w.rpamin, w.rpamax - w.rpamin + 1) +
            ShiftRPA(nmo, homo).segment(w.rpamin, w.rpamax - w.rpamin + 1);
        result.force -= dft.BSEExcitationGradient(orb, in).gradient;
      }
      return result;
    }
    dq = dq_new;
    mu = mu_new;
  }
  BOOST_FAIL("charge-response site did not converge");
  return result;
}

void CheckChargeResponseOnGround() {
  const PolarizableResult ref = ConvergeChargeResponse(WaterPositions(), true);
  const double h = 5e-4;
  const Eigen::Matrix3d da = AtomDirection();
  const double ep =
      ConvergeChargeResponse(WaterPositions() + h * da, false).energy;
  const double em =
      ConvergeChargeResponse(WaterPositions() - h * da, false).energy;
  const double fd = -(ep - em) / (2.0 * h) * kAngstromPerBohr;
  const double analytic = (ref.force.array() * da.array()).sum();
  std::cout << "S1 (charge-response molecule on the ground state): directional "
               "force analytic "
            << analytic << ", FD " << fd << std::endl;
  BOOST_CHECK_SMALL(std::abs(analytic - fd), 5e-5 * ref.force.norm() + 1e-6);
}

// Screened GW-BSE (include_kreac): the S1 energy of water with the
// integrals dressed by the reaction field of a fixed environment, ground
// state in vacuum, QP corrections fixed. The environment acts only through
// R, so this isolates the derivatives of the dressed integrals and of the
// reaction field.
ScreeningEnvironment TholeScreening() {
  ScreeningEnvironment env;
  PolarSegment seg("pair", 0);
  const std::vector<Eigen::Vector3d> pos = {Eigen::Vector3d(3.6, -1.9, 1.4),
                                            Eigen::Vector3d(4.9, -0.8, 2.4)};
  for (Index k = 0; k < 2; ++k) {
    PolarSite site(k, "O", pos[std::size_t(k)]);
    site.setpolarization((k == 0 ? 6.0 : 3.0) * Eigen::Matrix3d::Identity());
    seg.push_back(site);
  }
  env.explicit_segments.push_back(seg);
  PolarSegment shell("shell", 1);
  PolarSite far(0, "C", Eigen::Vector3d(-5.5, 4.0, -3.0));
  far.setpolarization(9.0 * Eigen::Matrix3d::Identity());
  shell.push_back(far);
  env.shell_segments.push_back(shell);
  env.include_kreac = true;
  env.site_width = 0.5;
  return env;
}

ScreeningEnvironment ChargeResponseScreening() {
  ScreeningEnvironment env;
  PolarSegment seg("cr", 0);
  const std::vector<Eigen::Vector3d> pos = {Eigen::Vector3d(3.6, -1.9, 1.4),
                                            Eigen::Vector3d(4.9, -0.8, 2.4)};
  for (Index k = 0; k < 2; ++k) {
    PolarSite site(k, k == 0 ? "O" : "H", pos[std::size_t(k)]);
    site.setpolarization((k == 0 ? 5.0 : 3.0) * Eigen::Matrix3d::Identity());
    site.setChargeResponse(1.2, false);
    seg.push_back(site);
  }
  Eigen::MatrixXd pi(2, 2);
  pi << 0.6, -0.6, -0.6, 0.6;
  seg.setChargeResponse(ChargeResponse({"O", "H"}, pi));
  env.explicit_segments.push_back(seg);
  env.include_kreac = true;
  env.site_width = 0.5;
  return env;
}

void CheckScreenedGradient(const std::string& label,
                           const ScreeningEnvironment& env) {
  const std::string xc = "XC_HYB_GGA_XC_PBEH";
  const Windows w{0, 23, 0, 23};
  auto omega = [&](const Eigen::Matrix3d& pos) {
    DFTEngine dft;
    InitializeEngine(dft, xc);
    Orbitals o = RunSCF(pos, dft);
    return SolveBSE(o, w, true, true, nullptr, nullptr, &env);
  };
  DFTEngine dft;
  InitializeEngine(dft, xc);
  Orbitals orb = RunSCF(WaterPositions(), dft);
  Eigen::VectorXd X;
  Eigen::VectorXd Y;
  const double omega_ref = SolveBSE(orb, w, true, true, &X, &Y, &env);
  const double omega_vacuum = SolveBSE(orb, w, true, true);
  dft.setScreeningEnvironment(env);
  const Eigen::VectorXd& eps = orb.MOs().eigenvalues();
  const Index nmo = eps.size();
  const Index homo = orb.getHomo();
  DFTEngine::BSEGradientInput in;
  in.singlet = true;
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
  const double h = 5e-4;
  const Eigen::Matrix3d da = AtomDirection();
  const double fd =
      (omega(WaterPositions() + h * da) - omega(WaterPositions() - h * da)) /
      (2.0 * h) * kAngstromPerBohr;
  const double an = (res.gradient.array() * da.array()).sum();
  std::cout << label << " screened S1: Omega " << omega_ref << " (vacuum "
            << omega_vacuum << ", rebuilt " << res.omega
            << "); gradient analytic " << an << " FD " << fd << std::endl;
  BOOST_CHECK_SMALL(res.omega - omega_ref, 1e-8);
  BOOST_CHECK_GT(std::abs(omega_ref - omega_vacuum), 1e-4);
  BOOST_CHECK_SMALL(std::abs(an - fd), 5e-5 * res.gradient.norm() + 1e-6);
}

void CheckPolarizableStationarity(Polarization mode) {
  const PolarizableResult ref =
      ConvergePolarizable(WaterPositions(), mode, true);
  const double h = 5e-4;
  const Eigen::Matrix3d da = AtomDirection();
  const double ep =
      ConvergePolarizable(WaterPositions() + h * da, mode, false).energy;
  const double em =
      ConvergePolarizable(WaterPositions() - h * da, mode, false).energy;
  const double fd = -(ep - em) / (2.0 * h) * kAngstromPerBohr;
  const double analytic = (ref.force.array() * da.array()).sum();
  const char* label = mode == Polarization::Ground ? "ground state"
                      : mode == Polarization::ExcitedRelaxed
                          ? "S1 (site on the relaxed S1 density)"
                          : "S1 (site on the ground state)";
  std::cout << label
            << " in a self-consistent polarizable site: induced dipole "
            << ref.mu.transpose() << ", directional force analytic " << analytic
            << ", FD " << fd << std::endl;
  BOOST_CHECK_SMALL(std::abs(analytic - fd), 5e-5 * ref.force.norm() + 1e-6);
}
}  // namespace

BOOST_AUTO_TEST_CASE(polarizable_embedding_stationarity) {
  if (!kAllCases) {
    std::cout << "SKIPPING polarizable_embedding_stationarity in a Debug build"
              << std::endl;
    return;
  }
  libint2::initialize();
  if (!HasLibint2DerivativeSupport()) {
    std::cout << "SKIPPING: this libint2 build lacks derivative integrals"
              << std::endl;
    libint2::finalize();
    return;
  }
  CheckPolarizableStationarity(Polarization::Ground);
  CheckPolarizableStationarity(Polarization::ExcitedRelaxed);
  CheckPolarizableStationarity(Polarization::ExcitedOnGround);
  CheckChargeResponseOnGround();
  libint2::finalize();
}

BOOST_AUTO_TEST_CASE(screened_bse_gradient) {
  if (!kAllCases) {
    std::cout << "SKIPPING screened_bse_gradient in a Debug build" << std::endl;
    return;
  }
  libint2::initialize();
  if (!HasLibint2DerivativeSupport()) {
    std::cout << "SKIPPING: this libint2 build lacks derivative integrals"
              << std::endl;
    libint2::finalize();
    return;
  }
  CheckScreenedGradient("Thole (explicit + shell)", TholeScreening());
  CheckScreenedGradient("charge-response", ChargeResponseScreening());
  ScreeningEnvironment no_kreac = TholeScreening();
  no_kreac.include_kreac = false;
  CheckScreenedGradient("Thole without K_reac", no_kreac);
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
