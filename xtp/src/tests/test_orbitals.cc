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
#include "xtp_libint2.h"
#define BOOST_TEST_MAIN

#define BOOST_TEST_MODULE orbitals_test

// Standard includes
#include <fstream>

// Third party includes
#include <boost/test/unit_test.hpp>

// Local VOTCA includes
#include "votca/xtp/aomatrix.h"
#include "votca/xtp/convergenceacc.h"
#include "votca/xtp/orbitals.h"

// VOTCA includes
#include <votca/tools/eigenio_matrixmarket.h>

using namespace votca::xtp;
using votca::Index;
BOOST_AUTO_TEST_SUITE(orbitals_test)
BOOST_AUTO_TEST_CASE(readxyztest) {
  std::ofstream xyzfile("molecule.xyz");
  xyzfile << " C 0.0 3 1" << std::endl;
  xyzfile << " methane" << std::endl;
  xyzfile << " C            .000000     .000000     .000000" << std::endl;
  xyzfile << " H            .629118     .629118     .629118" << std::endl;
  xyzfile << " H           -.629118    -.629118     .629118" << std::endl;
  xyzfile << " H            .629118    -.629118    -.629118" << std::endl;
  xyzfile << " H           -.629118     .629118    -.629118" << std::endl;
  xyzfile.close();

  Orbitals orb;

  BOOST_CHECK_THROW(orb.QMAtoms().LoadFromFile("molecule.xyz"),
                    std::runtime_error);
}

BOOST_AUTO_TEST_CASE(sortEnergies) {

  Orbitals orb;
  Eigen::VectorXd Energies = Eigen::VectorXd::LinSpaced(10, -5, 5);
  Eigen::VectorXd switched = Energies;
  switched(3) = Energies(5);
  switched(5) = Energies(3);
  orb.MOs().eigenvalues() = switched;
  orb.MOs().eigenvectors() = Eigen::MatrixXd::Zero(10, 10);
  orb.setChargeAndSpin(0, 1);
  orb.OrderMOsbyEnergy();
  bool issorted = Energies.isApprox(orb.MOs().eigenvalues(), 0.001);
  if (!issorted) {
    std::cout << "before" << std::endl;
    std::cout << Energies << std::endl;
    std::cout << "after" << std::endl;
    std::cout << orb.MOs().eigenvalues() << std::endl;
  }
  BOOST_CHECK_EQUAL(issorted, true);
}

BOOST_AUTO_TEST_CASE(densmat_test) {
  libint2::initialize();
  Orbitals orb;
  orb.setNumberOfOccupiedLevels(4);
  orb.setNumberOfAlphaElectrons(4);
  orb.setNumberOfBetaElectrons(4);
  orb.setBSEindices(0, 9);
  orb.setChargeAndSpin(0, 1);
  orb.MOs().eigenvalues() = Eigen::VectorXd::Ones(17);
  orb.MOs().eigenvectors() = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/orbitals/MOs.mm");

  orb.QMAtoms().LoadFromFile(std::string(XTP_TEST_DATA_FOLDER) +
                             "/orbitals/molecule.xyz");
  QMState s = QMState("n");
  Eigen::MatrixXd dmat_gs = orb.DensityMatrixFull(s);

  Eigen::MatrixXd dmat_gs_ref = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/orbitals/dmat_gs_ref.mm");

  bool check_dmat_gs = dmat_gs.isApprox(dmat_gs_ref, 0.0001);
  if (!check_dmat_gs) {
    std::cout << "Result gs" << std::endl;
    std::cout << dmat_gs << std::endl;
    std::cout << "Ref" << std::endl;
    std::cout << dmat_gs_ref << std::endl;
  }
  BOOST_CHECK_EQUAL(check_dmat_gs, 1);
  orb.setTDAApprox(false);
  orb.BSESinglets().eigenvectors() =
      votca::tools::EigenIO_MatrixMarket::ReadMatrix(
          std::string(XTP_TEST_DATA_FOLDER) + "/orbitals/BSE_vectors1.mm");

  orb.BSESinglets().eigenvectors2() =
      votca::tools::EigenIO_MatrixMarket::ReadMatrix(
          std::string(XTP_TEST_DATA_FOLDER) + "/orbitals/BSE_vectors2.mm");

  QMState s1 = QMState("s1");
  Eigen::MatrixXd dmat_s1 = orb.DensityMatrixFull(s1);

  Eigen::MatrixXd dmat_s1_ref = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/orbitals/dmat_s1_ref.mm");

  bool check_dmat_s1 = dmat_s1.isApprox(dmat_s1_ref, 0.0001);
  if (!check_dmat_s1) {
    std::cout << "Result s1" << std::endl;
    std::cout << dmat_s1 << std::endl;
    std::cout << "Ref" << std::endl;
    std::cout << dmat_s1_ref << std::endl;
  }
  BOOST_CHECK_EQUAL(check_dmat_s1, 1);

  QMState n2s1 = QMState("n2s1");
  Eigen::MatrixXd dmat_n2s1 = orb.DensityMatrixFull(n2s1);
  Eigen::MatrixXd dmat_n2s1_ref =
      votca::tools::EigenIO_MatrixMarket::ReadMatrix(
          std::string(XTP_TEST_DATA_FOLDER) + "/orbitals/dmat_n2s1_ref.mm");

  bool check_dmat_n2s1 = dmat_n2s1.isApprox(dmat_n2s1_ref, 0.0001);
  if (!check_dmat_n2s1) {
    std::cout << "Result n2s1" << std::endl;
    std::cout << dmat_n2s1 << std::endl;
    std::cout << "Ref" << std::endl;
    std::cout << dmat_n2s1_ref << std::endl;
  }

  BOOST_CHECK_EQUAL(check_dmat_n2s1, 1);

  libint2::finalize();
}

BOOST_AUTO_TEST_CASE(dipole_test) {
  libint2::initialize();
  Orbitals orbitals;
  orbitals.QMAtoms().LoadFromFile(std::string(XTP_TEST_DATA_FOLDER) +
                                  "/orbitals/molecule.xyz");
  BasisSet basis;
  basis.Load(
      std::string(std::string(XTP_TEST_DATA_FOLDER) + "/orbitals/3-21G.xml"));
  orbitals.SetupDftBasis(std::string(XTP_TEST_DATA_FOLDER) +
                         "/orbitals/3-21G.xml");
  AOBasis aobasis;
  aobasis.Fill(basis, orbitals.QMAtoms());
  orbitals.setNumberOfOccupiedLevels(4);
  Eigen::MatrixXd& MOs = orbitals.MOs().eigenvectors();
  orbitals.MOs().eigenvalues() = Eigen::VectorXd::Ones(17);
  MOs = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/orbitals/MOs2.mm");

  orbitals.setBSEindices(0, 16);
  orbitals.setTDAApprox(true);
  orbitals.setChargeAndSpin(0, 1);

  Eigen::MatrixXd spsi_ref = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/orbitals/spsi_ref.mm");

  orbitals.BSESinglets().eigenvectors() = spsi_ref;
  QMState state_trans = QMState("n2s1");

  Eigen::Vector3d res_trans = orbitals.CalcElDipole(state_trans);
  Eigen::Vector3d ref_trans = Eigen::Vector3d::Zero();
  ref_trans << 0.118565, 0.0444239, -0.0505149;

  bool check_trans = ref_trans.isApprox(res_trans, 0.0001);
  if (!check_trans) {
    std::cout << "Result transition dipole" << std::endl;
    std::cout << res_trans << std::endl;
    std::cout << "Ref transition dipole" << std::endl;
    std::cout << ref_trans << std::endl;
  }
  BOOST_CHECK_EQUAL(check_trans, 1);

  QMState state_s1 = QMState("s1");
  Eigen::Vector3d res_s1 = orbitals.CalcElDipole(state_s1);
  Eigen::Vector3d ref_s1 = Eigen::Vector3d::Zero();
  ref_s1 << -0.15153501734, -0.42406579479, 0.033954362839;
  bool check_s1 = ref_s1.isApprox(res_s1, 0.0001);
  if (!check_s1) {
    std::cout << "Result s1 dipole" << std::endl;
    std::cout << res_s1 << std::endl;
    std::cout << "Ref s1 dipole" << std::endl;
    std::cout << ref_s1 << std::endl;
  }
  BOOST_CHECK_EQUAL(check_s1, 1);

  libint2::finalize();
}

BOOST_AUTO_TEST_CASE(osc_strength) {
  libint2::initialize();
  Orbitals orb;
  orb.QMAtoms().LoadFromFile(std::string(XTP_TEST_DATA_FOLDER) +
                             "/orbitals/molecule.xyz");
  orb.SetupDftBasis(std::string(XTP_TEST_DATA_FOLDER) + "/orbitals/3-21G.xml");

  QMState s("s1");
  orb.setNumberOfOccupiedLevels(4);
  orb.setBSEindices(0, 16);
  orb.setTDAApprox(true);
  orb.setChargeAndSpin(0, 1);

  Eigen::MatrixXd& MOs = orb.MOs().eigenvectors();
  orb.MOs().eigenvalues() = Eigen::VectorXd::Ones(17);
  MOs = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/orbitals/MOs3.mm");
  Eigen::VectorXd se_ref = Eigen::VectorXd::Zero(3);
  se_ref << 0.107455, 0.107455, 0.107455;
  orb.BSESinglets().eigenvalues() = se_ref;
  // reference coefficients
  Eigen::MatrixXd spsi_ref = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/orbitals/spsi_ref2.mm");

  orb.BSESinglets().eigenvectors() = spsi_ref;
  orb.CalcCoupledTransition_Dipoles();

  std::vector<Eigen::Vector3d> dipoles = orb.TransitionDipoles();
  std::vector<Eigen::Vector3d> dipoles_ref;
  dipoles_ref.push_back(Eigen::Vector3d(0.110512, 0.048776, -0.0515914));
  dipoles_ref.push_back(Eigen::Vector3d(-0.13408, 0.0969472, 0.0261392));
  dipoles_ref.push_back(Eigen::Vector3d(0.0586073, 0.121606, -0.0606862));

  for (Index i = 0; i < 3; i++) {
    bool check = dipoles[i].isApprox(dipoles_ref[i], 1e-5);
    BOOST_CHECK_EQUAL(check, true);
    if (!check) {
      std::cout << "ref" << i << std::endl;
      std::cout << dipoles_ref[i].transpose() << std::endl;
      std::cout << "result" << i << std::endl;
      std::cout << dipoles[i].transpose() << std::endl;
    }
  }

  Eigen::VectorXd oscs = orb.Oscillatorstrengths();
  Eigen::VectorXd oscs_ref = Eigen::VectorXd::Zero(3);
  oscs_ref << 0.001236, 0.00201008, 0.00156925;

  bool check_oscs = oscs.isApprox(oscs_ref, 1e-5);
  BOOST_CHECK_EQUAL(check_oscs, true);
  if (!check_oscs) {
    std::cout << "result" << std::endl;
    std::cout << oscs << std::endl;
    std::cout << "ref" << std::endl;
    std::cout << oscs_ref << std::endl;
  }

  libint2::finalize();
}

BOOST_AUTO_TEST_CASE(qsgw_setget) {
  Orbitals orb;
  orb.setQSGW(true);
  const bool check_isQSGW = orb.isQSGW();
  BOOST_CHECK_EQUAL(check_isQSGW, true);
}

// After QSGW the BSE vectors refer to the QSGW orbitals C_dft U. Everything
// built from them must be what one gets with those orbitals stored as MOs.
BOOST_AUTO_TEST_CASE(qsgw_bse_quantities_use_qsgw_orbitals) {
  libint2::initialize();
  auto setup = [](Orbitals& orb, const Eigen::MatrixXd& mos) {
    orb.QMAtoms().LoadFromFile(std::string(XTP_TEST_DATA_FOLDER) +
                               "/orbitals/molecule.xyz");
    orb.SetupDftBasis(std::string(XTP_TEST_DATA_FOLDER) +
                      "/orbitals/3-21G.xml");
    orb.setNumberOfOccupiedLevels(4);
    orb.setNumberOfAlphaElectrons(4);
    orb.setNumberOfBetaElectrons(4);
    orb.setChargeAndSpin(0, 1);
    orb.MOs().eigenvalues() = Eigen::VectorXd::Ones(17);
    orb.MOs().eigenvectors() = mos;
    orb.setBSEindices(0, 16);
    orb.setTDAApprox(true);
    orb.BSESinglets().eigenvectors() =
        votca::tools::EigenIO_MatrixMarket::ReadMatrix(
            std::string(XTP_TEST_DATA_FOLDER) + "/orbitals/spsi_ref.mm");
    orb.BSESinglets().eigenvalues() =
        Eigen::VectorXd::Ones(orb.BSESinglets().eigenvectors().cols());
  };
  const Eigen::MatrixXd C = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/orbitals/MOs2.mm");
  const Index qpmin = 1;
  const Index qpmax = 12;
  const Index window = qpmax - qpmin + 1;
  std::srand(3);
  const Eigen::MatrixXd U =
      Eigen::MatrixXd::Random(window, window).householderQr().householderQ();
  Eigen::MatrixXd C_qp = C;
  C_qp.middleCols(qpmin, window) = C.middleCols(qpmin, window) * U;

  Orbitals qsgw;
  setup(qsgw, C);
  qsgw.setGWindices(qpmin, qpmax);
  qsgw.QPdiag().eigenvalues() = Eigen::VectorXd::LinSpaced(window, -1, 1);
  qsgw.QPdiag().eigenvectors() = U;
  qsgw.setQSGW(true);
  Orbitals ref;
  setup(ref, C_qp);

  BOOST_CHECK_LE((qsgw.BSEOrbitals() - C_qp).cwiseAbs().maxCoeff(), 1e-14);
  BOOST_CHECK_LE((ref.BSEOrbitals() - C_qp).cwiseAbs().maxCoeff(), 0.0);

  const QMState trans("n2s1");
  BOOST_CHECK_LE((qsgw.CalcElDipole(trans) - ref.CalcElDipole(trans))
                     .cwiseAbs()
                     .maxCoeff(),
                 1e-12);
  const QMState s1("s1");
  const auto d_qsgw = qsgw.DensityMatrixExcitedState(s1);
  const auto d_ref = ref.DensityMatrixExcitedState(s1);
  for (std::size_t i = 0; i < 2; ++i) {
    BOOST_CHECK_LE((d_qsgw[i] - d_ref[i]).cwiseAbs().maxCoeff(), 1e-12);
  }
  qsgw.CalcCoupledTransition_Dipoles();
  ref.CalcCoupledTransition_Dipoles();
  BOOST_CHECK_LE((qsgw.TransitionDipoles()[0] - ref.TransitionDipoles()[0])
                     .cwiseAbs()
                     .maxCoeff(),
                 1e-12);
  // the rotation matters: without the QSGW flag the dipole differs
  qsgw.setQSGW(false);
  BOOST_CHECK_GT((qsgw.CalcElDipole(trans) - ref.CalcElDipole(trans))
                     .cwiseAbs()
                     .maxCoeff(),
                 1e-4);
  libint2::finalize();
}

BOOST_AUTO_TEST_CASE(forces_setget) {
  Orbitals orb;
  BOOST_CHECK_EQUAL(orb.hasForces(), false);

  Eigen::MatrixXd forces = Eigen::MatrixXd::Zero(2, 3);
  forces(0, 2) = -0.5;
  forces(1, 2) = 0.5;
  orb.setForces(forces);

  BOOST_CHECK_EQUAL(orb.hasForces(), true);
  BOOST_CHECK(orb.getForces().isApprox(forces, 1e-12));
}

// Exercises the actual HDF5 read/write wiring added for forces_ in
// WriteToCpt/ReadFromCpt, not just the in-memory setter/getter above --
// this is the part most likely to have a subtle bug (wrong group
// nesting, wrong handling of the empty/rows()==0 case, etc.), and it's
// also the part that actually matters for the ASE-handover use case this
// field exists for: reading a force back out of a real orb.hdf5 file
// after a separate process wrote it.
//
// Populates molecule + basis + MOs before writing, following the same
// pattern as the existing, validated round-trip test in test_hdf5.cc --
// deliberately NOT using a bare/empty Orbitals object, since there's no
// existing evidence that's safe to WriteToCpt (every other real
// checkpoint test in this codebase populates several fields first), and
// this hasn't been checked either way.
BOOST_AUTO_TEST_CASE(forces_checkpoint_roundtrip) {
  libint2::initialize();

  QMMolecule atoms = QMMolecule(" ", 0);
  atoms.LoadFromFile(std::string(XTP_TEST_DATA_FOLDER) + "/hdf5/molecule.xyz");

  Orbitals orb;
  orb.QMAtoms() = atoms;
  orb.SetupDftBasis(std::string(XTP_TEST_DATA_FOLDER) + "/hdf5/3-21G.xml");

  Index n_atoms = atoms.size();
  Eigen::MatrixXd forces = Eigen::MatrixXd::Zero(n_atoms, 3);
  for (Index i = 0; i < n_atoms; ++i) {
    forces(i, 2) = 0.01 * static_cast<double>(i + 1);
  }
  orb.setForces(forces);

  std::string tmp_path = "/tmp/xtp_test_forces_roundtrip.hdf5";
  orb.WriteToCpt(tmp_path);

  Orbitals orb_read;
  orb_read.ReadFromCpt(tmp_path);

  BOOST_CHECK_EQUAL(orb_read.hasForces(), true);
  BOOST_CHECK(orb_read.getForces().isApprox(forces, 1e-12));

  libint2::finalize();
}

// Confirms reading an orb.hdf5 file written WITHOUT the forces_ field
// (i.e. from before this field existed) does not crash, per the
// try/catch added around r(forces_, "forces") in ReadFromCpt -- this is
// the backward-compatibility path, exercised by simply never calling
// setForces() before writing. Same minimal-but-populated setup as above,
// for the same reason.
BOOST_AUTO_TEST_CASE(forces_checkpoint_backward_compatibility) {
  libint2::initialize();

  QMMolecule atoms = QMMolecule(" ", 0);
  atoms.LoadFromFile(std::string(XTP_TEST_DATA_FOLDER) + "/hdf5/molecule.xyz");

  Orbitals orb_no_forces;
  orb_no_forces.QMAtoms() = atoms;
  orb_no_forces.SetupDftBasis(std::string(XTP_TEST_DATA_FOLDER) +
                              "/hdf5/3-21G.xml");
  // deliberately not calling setForces()

  std::string tmp_path = "/tmp/xtp_test_forces_absent.hdf5";
  orb_no_forces.WriteToCpt(tmp_path);

  Orbitals orb_read;
  orb_read.ReadFromCpt(tmp_path);  // should not throw

  BOOST_CHECK_EQUAL(orb_read.hasForces(), false);

  libint2::finalize();
}

BOOST_AUTO_TEST_SUITE_END()

// Dipoles between BSE excitons (Orbitals::CalcExcitonTransitionDipoles).
// Reference: the dipole operator in the basis of singlet (or triplet)
// single-excitation CSFs from the Slater-Condon rules,
//   <Phi_v^c| r |Phi_v'^c'> - delta delta <0|r|0>
//       = delta_vv' <c|r|c'> - delta_cc' <v'|r|v>,
// contracted with the X (and Y) vectors. The hole term enters with a minus
// sign: the occupied orbital is a missing electron.
namespace {
void SetupExcitonOrbitals(Orbitals& orb) {
  orb.QMAtoms().LoadFromFile(std::string(XTP_TEST_DATA_FOLDER) +
                             "/orbitals/molecule.xyz");
  orb.SetupDftBasis(std::string(XTP_TEST_DATA_FOLDER) + "/orbitals/3-21G.xml");
  orb.setNumberOfOccupiedLevels(4);
  orb.setNumberOfAlphaElectrons(4);
  orb.setNumberOfBetaElectrons(4);
  orb.setChargeAndSpin(0, 1);
  orb.MOs().eigenvalues() = Eigen::VectorXd::Ones(17);
  orb.MOs().eigenvectors() = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/orbitals/MOs2.mm");
  orb.setBSEindices(0, 16);
}

std::array<Eigen::MatrixXd, 3> CSFReference(const Orbitals& orb,
                                            const Eigen::MatrixXd& X,
                                            const Eigen::MatrixXd& Y) {
  const Index nv = orb.getBSEvmax() - orb.getBSEvmin() + 1;
  const Index nc = orb.getBSEcmax() - orb.getBSEcmin() + 1;
  const Index v0 = orb.getBSEvmin();
  const Index c0 = orb.getBSEcmin();
  AODipole dip;
  dip.setCenter(orb.QMAtoms().getPos());
  dip.Fill(orb.getDftBasis());
  const Eigen::MatrixXd C = orb.BSEOrbitals();
  std::array<Eigen::MatrixXd, 3> ref;
  for (Index k = 0; k < 3; ++k) {
    const Eigen::MatrixXd r = C.transpose() * dip.Matrix()[k] * C;
    Eigen::MatrixXd M = Eigen::MatrixXd::Zero(nv * nc, nv * nc);
    // vector index of pair (v,c): c + nc * v (BSE storage)
    for (Index v = 0; v < nv; ++v) {
      for (Index c = 0; c < nc; ++c) {
        for (Index v2 = 0; v2 < nv; ++v2) {
          for (Index c2 = 0; c2 < nc; ++c2) {
            double m = 0.0;
            if (v == v2) {
              m += r(c0 + c, c0 + c2);
            }
            if (c == c2) {
              m -= r(v0 + v2, v0 + v);
            }
            M(c + nc * v, c2 + nc * v2) = m;
          }
        }
      }
    }
    ref[k] = -X.transpose() * M * X;
    if (Y.size() > 0) {
      ref[k] -= Y.transpose() * M * Y;
    }
  }
  return ref;
}

double MaxDiff(const std::array<Eigen::MatrixXd, 3>& a,
               const std::array<Eigen::MatrixXd, 3>& b) {
  double d = 0.0;
  for (Index k = 0; k < 3; ++k) {
    d = std::max(d, (a[k] - b[k]).cwiseAbs().maxCoeff());
  }
  return d;
}
}  // namespace

BOOST_AUTO_TEST_CASE(exciton_transition_dipoles_tda) {
  libint2::initialize();
  Orbitals orb;
  SetupExcitonOrbitals(orb);
  orb.setTDAApprox(true);
  const Index nvc = (orb.getBSEvmax() - orb.getBSEvmin() + 1) *
                    (orb.getBSEcmax() - orb.getBSEcmin() + 1);
  std::srand(11);
  const Eigen::MatrixXd Q =
      Eigen::MatrixXd::Random(nvc, nvc).householderQr().householderQ();
  const Eigen::MatrixXd X = Q.leftCols(4);
  for (QMStateType type :
       {QMStateType(QMStateType::Singlet), QMStateType(QMStateType::Triplet)}) {
    votca::tools::EigenSystem& es =
        (type == QMStateType::Singlet) ? orb.BSESinglets() : orb.BSETriplets();
    es.eigenvectors() = X;
    es.eigenvalues() = Eigen::VectorXd::LinSpaced(4, 0.1, 0.4);
    const auto d = orb.CalcExcitonTransitionDipoles(type, 0);
    const auto ref = CSFReference(orb, X, Eigen::MatrixXd());
    BOOST_CHECK_EQUAL(d[0].rows(), 4);
    BOOST_CHECK_LE(MaxDiff(d, ref), 1e-12);
    // fewer states: leading block
    const auto d2 = orb.CalcExcitonTransitionDipoles(type, 2);
    BOOST_CHECK_EQUAL(d2[0].rows(), 2);
    BOOST_CHECK_LE((d2[2] - d[2].topLeftCorner(2, 2)).cwiseAbs().maxCoeff(),
                   1e-14);
    // the matrix elements are not small, the test is not trivial
    BOOST_CHECK_GT(d[0].cwiseAbs().maxCoeff(), 1e-2);
  }

  // diagonal = dipole of the unrelaxed difference density (independent
  // code path: DensityMatrixWithoutGS)
  AODipole dip;
  dip.setCenter(orb.QMAtoms().getPos());
  dip.Fill(orb.getDftBasis());
  const auto d = orb.CalcExcitonTransitionDipoles(QMStateType::Singlet, 0);
  for (Index i = 0; i < 4; ++i) {
    const Eigen::MatrixXd dP =
        orb.DensityMatrixWithoutGS(QMState(QMStateType::Singlet, i, false));
    for (Index k = 0; k < 3; ++k) {
      const double dmu = -dP.cwiseProduct(dip.Matrix()[k]).sum();
      BOOST_CHECK_CLOSE_FRACTION(d[k](i, i), dmu, 1e-10);
    }
  }
  libint2::finalize();
}

BOOST_AUTO_TEST_CASE(exciton_transition_dipoles_full_bse) {
  libint2::initialize();
  Orbitals orb;
  SetupExcitonOrbitals(orb);
  orb.setTDAApprox(false);
  const Index nvc = (orb.getBSEvmax() - orb.getBSEvmin() + 1) *
                    (orb.getBSEcmax() - orb.getBSEcmin() + 1);
  std::srand(5);
  const Eigen::MatrixXd X = Eigen::MatrixXd::Random(nvc, 3);
  const Eigen::MatrixXd Y = 0.2 * Eigen::MatrixXd::Random(nvc, 3);
  orb.BSESinglets().eigenvectors() = X;
  orb.BSESinglets().eigenvectors2() = Y;
  orb.BSESinglets().eigenvalues() = Eigen::VectorXd::LinSpaced(3, 0.1, 0.3);
  const auto d = orb.CalcExcitonTransitionDipoles(QMStateType::Singlet, 0);
  BOOST_CHECK_LE(MaxDiff(d, CSFReference(orb, X, Y)), 1e-11);

  // symmetric, and the diagonal again equals the difference-density dipole
  AODipole dip;
  dip.setCenter(orb.QMAtoms().getPos());
  dip.Fill(orb.getDftBasis());
  for (Index k = 0; k < 3; ++k) {
    BOOST_CHECK_LE((d[k] - d[k].transpose()).cwiseAbs().maxCoeff(), 1e-14);
    for (Index i = 0; i < 3; ++i) {
      const Eigen::MatrixXd dP =
          orb.DensityMatrixWithoutGS(QMState(QMStateType::Singlet, i, false));
      BOOST_CHECK_CLOSE_FRACTION(
          d[k](i, i), -dP.cwiseProduct(dip.Matrix()[k]).sum(), 1e-10);
    }
  }

  // full BSE needs Y; UKS / other types are refused
  orb.BSESinglets().eigenvectors2() = Eigen::MatrixXd();
  BOOST_CHECK_THROW(orb.CalcExcitonTransitionDipoles(QMStateType::Singlet, 0),
                    std::runtime_error);
  BOOST_CHECK_THROW(
      orb.CalcExcitonTransitionDipoles(QMStateType::ExcitonUKS, 0),
      std::runtime_error);
  libint2::finalize();
}

// <S^2> of UKS excitons (Orbitals::ExcitonUKSSpinSquared): with identical
// alpha and beta orbitals of a closed shell, X_beta = +X_alpha is a singlet
// (0) and X_beta = -X_alpha the M_S = 0 triplet (2); the reference has
// <S^2> = 0, and with one more alpha electron S(S+1) = 3/4. The general
// open-shell expression was checked against pyscf.fci.spin_op.spin_square
// on CI vectors (UHF orbitals, to 1e-14).
BOOST_AUTO_TEST_CASE(exciton_uks_spin_squared_limits) {
  libint2::initialize();
  Orbitals orb;
  SetupExcitonOrbitals(orb);  // 4 alpha, 4 beta electrons, BSE 0..16
  {
    // the stored MOs are orthonormal to ~1e-6 only: Loewdin-orthonormalise
    AOOverlap ov;
    ov.Fill(orb.getDftBasis());
    Eigen::MatrixXd& C = orb.MOs().eigenvectors();
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(C.transpose() *
                                                      ov.Matrix() * C);
    C = (C * es.operatorInverseSqrt()).eval();
  }
  orb.MOs_beta() = orb.MOs();
  BOOST_REQUIRE(orb.hasUnrestrictedOrbitals());
  BOOST_CHECK_SMALL(orb.GroundStateSpinSquared(), 1e-10);

  const Index nv = 4, nc = 13, n = nv * nc;
  std::srand(13);
  Eigen::VectorXd x = Eigen::VectorXd::Random(n);
  x.normalize();
  Eigen::MatrixXd X(2 * n, 3);
  X.col(0) << x, x;              // singlet
  X.col(1) << x, -x;             // triplet M_S = 0
  X.col(2) << 3.0 * x, 3.0 * x;  // not normalised: the result is
  orb.BSEUKS().eigenvectors() = X;
  orb.BSEUKS().eigenvalues() = Eigen::VectorXd::Ones(3);
  orb.setTDAApprox(true);
  const Eigen::VectorXd s2 = orb.ExcitonUKSSpinSquared();
  BOOST_CHECK_SMALL(s2(0), 1e-10);
  BOOST_CHECK_CLOSE(s2(1), 2.0, 1e-8);
  BOOST_CHECK_SMALL(s2(2), 1e-10);

  // doublet reference with identical orbitals: exactly 3/4
  orb.setNumberOfAlphaElectrons(5);
  BOOST_CHECK_CLOSE(orb.GroundStateSpinSquared(), 0.75, 1e-8);
  libint2::finalize();
}

// UKS excitons: the dipole matrix is the sum of the two spin blocks.
// (a) closed shell with identical orbitals: UKS vectors (x, x)/sqrt2 give
//     the restricted singlet result, (x, -x)/sqrt2 triplets, and singlet-
//     triplet elements vanish; (b) open shell (5 alpha, 4 beta electrons,
//     rotated beta orbitals, full BSE): against the explicit spin-orbital
//     Slater-Condon matrix per spin block, and the diagonal against the
//     dipole of DensityMatrixWithoutGS.
BOOST_AUTO_TEST_CASE(exciton_transition_dipoles_uks) {
  libint2::initialize();
  Orbitals orb;
  SetupExcitonOrbitals(orb);
  {
    AOOverlap ov;
    ov.Fill(orb.getDftBasis());
    Eigen::MatrixXd& C = orb.MOs().eigenvectors();
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(C.transpose() *
                                                      ov.Matrix() * C);
    C = (C * es.operatorInverseSqrt()).eval();
  }
  const Index n = 4 * 13;
  std::srand(19);
  const Eigen::MatrixXd Q =
      Eigen::MatrixXd::Random(n, n).householderQr().householderQ();
  const Eigen::MatrixXd x = Q.leftCols(3);

  // (a) closed-shell limit
  orb.setTDAApprox(true);
  orb.BSESinglets().eigenvectors() = x;
  orb.BSESinglets().eigenvalues() = Eigen::VectorXd::LinSpaced(3, 0.1, 0.3);
  const auto d_rks = orb.CalcExcitonTransitionDipoles(QMStateType::Singlet, 0);
  orb.MOs_beta() = orb.MOs();
  Eigen::MatrixXd XU(2 * n, 4);
  const double r = 1.0 / std::sqrt(2.0);
  XU.col(0) << r * x.col(0), r * x.col(0);
  XU.col(1) << r * x.col(1), r * x.col(1);
  XU.col(2) << r * x.col(2), r * x.col(2);
  XU.col(3) << r * x.col(0), -r * x.col(0);  // triplet
  orb.BSEUKS().eigenvectors() = XU;
  orb.BSEUKS().eigenvalues() = Eigen::VectorXd::LinSpaced(4, 0.1, 0.4);
  const auto d_uks =
      orb.CalcExcitonTransitionDipoles(QMStateType::ExcitonUKS, 0);
  for (Index k = 0; k < 3; ++k) {
    BOOST_CHECK_SMALL(
        (d_uks[k].topLeftCorner(3, 3) - d_rks[k]).cwiseAbs().maxCoeff(), 1e-12);
    BOOST_CHECK_SMALL(d_uks[k].block(0, 3, 3, 1).cwiseAbs().maxCoeff(), 1e-12);
  }

  // (b) open shell, full BSE
  orb.setNumberOfAlphaElectrons(5);
  orb.setNumberOfBetaElectrons(4);
  {
    const Index nmo = orb.MOs().eigenvectors().cols();
    const Eigen::MatrixXd U = (Eigen::MatrixXd::Identity(nmo, nmo) +
                               0.2 * Eigen::MatrixXd::Random(nmo, nmo))
                                  .householderQr()
                                  .householderQ();
    orb.MOs_beta().eigenvectors() = orb.MOs().eigenvectors() * U;
  }
  orb.setTDAApprox(false);
  const Index na = 5 * 12, nb = 4 * 13;
  const Eigen::MatrixXd X = Eigen::MatrixXd::Random(na + nb, 3);
  const Eigen::MatrixXd Y = 0.2 * Eigen::MatrixXd::Random(na + nb, 3);
  orb.BSEUKS().eigenvectors() = X;
  orb.BSEUKS().eigenvectors2() = Y;
  orb.BSEUKS().eigenvalues() = Eigen::VectorXd::LinSpaced(3, 0.1, 0.3);
  const auto d = orb.CalcExcitonTransitionDipoles(QMStateType::ExcitonUKS, 0);

  AODipole dip;
  dip.setCenter(orb.QMAtoms().getPos());
  dip.Fill(orb.getDftBasis());
  for (Index k = 0; k < 3; ++k) {
    Eigen::MatrixXd ref = Eigen::MatrixXd::Zero(3, 3);
    Index offset = 0;
    for (int s = 0; s < 2; ++s) {
      const Eigen::MatrixXd& C =
          (s == 0) ? orb.MOs().eigenvectors() : orb.MOs_beta().eigenvectors();
      const Index nv = (s == 0) ? 5 : 4;
      const Index nc = 17 - nv;
      const Eigen::MatrixXd rmo = C.transpose() * dip.Matrix()[k] * C;
      Eigen::MatrixXd M = Eigen::MatrixXd::Zero(nv * nc, nv * nc);
      for (Index v = 0; v < nv; ++v) {
        for (Index c = 0; c < nc; ++c) {
          for (Index v2 = 0; v2 < nv; ++v2) {
            for (Index c2 = 0; c2 < nc; ++c2) {
              double m = 0.0;
              if (v == v2) {
                m += rmo(nv + c, nv + c2);
              }
              if (c == c2) {
                m -= rmo(v2, v);
              }
              M(c + nc * v, c2 + nc * v2) = m;
            }
          }
        }
      }
      const Eigen::MatrixXd Xs = X.middleRows(offset, nv * nc);
      const Eigen::MatrixXd Ys = Y.middleRows(offset, nv * nc);
      ref -= Xs.transpose() * M * Xs + Ys.transpose() * M * Ys;
      offset += nv * nc;
    }
    BOOST_CHECK_SMALL((d[k] - ref).cwiseAbs().maxCoeff(), 1e-11);
    BOOST_CHECK_GT(ref.cwiseAbs().maxCoeff(), 1e-2);
    for (Index i = 0; i < 3; ++i) {
      const Eigen::MatrixXd dP = orb.DensityMatrixWithoutGS(
          QMState(QMStateType::ExcitonUKS, i, false));
      BOOST_CHECK_CLOSE_FRACTION(
          d[k](i, i), -dP.cwiseProduct(dip.Matrix()[k]).sum(), 1e-10);
    }
  }
  libint2::finalize();
}
