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
#include <boost/test/tools/old/interface.hpp>
#include <ostream>
#include <sstream>
#define BOOST_TEST_MAIN

#define BOOST_TEST_MODULE statetracker_test

// Standard includes
#include <fstream>

// Third party includes
#include <boost/test/unit_test.hpp>

// VOTCA includes
#include <votca/tools/eigenio_matrixmarket.h>

// Local VOTCA includes
#include "votca/xtp/aomatrix.h"
#include "votca/xtp/statetracker.h"
#include "xtp_libint2.h"
using namespace votca::xtp;
using namespace std;
BOOST_AUTO_TEST_SUITE(statetracker_test)
BOOST_AUTO_TEST_CASE(osc) {
  libint2::initialize();
  Orbitals orb;
  orb.QMAtoms().LoadFromFile(std::string(XTP_TEST_DATA_FOLDER) +
                             "/statetracker/molecule.xyz");
  orb.SetupDftBasis(std::string(XTP_TEST_DATA_FOLDER) +
                    "/statetracker/3-21G.xml");
  Logger log;
  orb.setNumberOfOccupiedLevels(4);
  orb.setBSEindices(0, 16);
  orb.setTDAApprox(true);
  orb.setChargeAndSpin(0, 1);

  Eigen::MatrixXd& MOs = orb.MOs().eigenvectors();

  orb.MOs().eigenvalues() = Eigen::VectorXd::Ones(17);
  MOs = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/statetracker/MOs.mm");

  Eigen::VectorXd se_ref = Eigen::VectorXd::Zero(3);
  se_ref << 0.107455, 0.107455, 0.107455;
  orb.BSESinglets().eigenvalues() = se_ref;

  // reference coefficients
  Eigen::MatrixXd spsi_ref = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/statetracker/spsi_ref.mm");

  orb.BSESinglets().eigenvectors() = spsi_ref;
  orb.CalcCoupledTransition_Dipoles();

  {
    votca::tools::Property prop;
    prop.LoadFromXML(std::string(XTP_TEST_DATA_FOLDER) +
                     "/statetracker/statetracker.xml");
    StateTracker tracker;
    tracker.setLogger(&log);
    QMState s("s1");
    tracker.setInitialState(s);
    tracker.Initialize(prop.get("statetracker"));
    QMState newstate = tracker.CalcState(orb);
    BOOST_CHECK_EQUAL(newstate.Type().ToString(), "s");
    BOOST_CHECK_EQUAL(newstate.StateIdx(), 1);
  }
  libint2::finalize();
}

// The overlap filter on UKS excitons of a closed shell: the spin blocks
// [X/sqrt2; X/sqrt2] (singlet-like) and [X/sqrt2; -X/sqrt2] (triplet-like,
// M_S = 0) of the same spatial X are orthogonal, and each overlaps its
// predecessor fully, so the tracker stays on the singlet-like state.
BOOST_AUTO_TEST_CASE(overlap_uks_excitons) {
  libint2::initialize();
  Orbitals orb;
  orb.QMAtoms().LoadFromFile(std::string(XTP_TEST_DATA_FOLDER) +
                             "/statetracker/molecule.xyz");
  orb.SetupDftBasis(std::string(XTP_TEST_DATA_FOLDER) +
                    "/statetracker/3-21G.xml");
  Logger log;
  // HOMO 4 in both spins: 5 x 12 pairs per spin, as spsi_ref
  orb.setNumberOfAlphaElectrons(5);
  orb.setNumberOfBetaElectrons(5);
  orb.setNumberOfOccupiedLevels(5);
  orb.setNumberOfOccupiedLevelsBeta(5);
  orb.setBSEindices(0, 16);
  orb.setTDAApprox(true);
  orb.setChargeAndSpin(0, 1);
  orb.MOs().eigenvalues() = Eigen::VectorXd::Ones(17);
  orb.MOs().eigenvectors() = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/statetracker/MOs.mm");
  {
    // the stored MOs are not orthonormal in this basis; Loewdin, so that
    // overlaps of excitons in the AO metric are those of their vectors
    AOOverlap S;
    S.Fill(orb.getDftBasis());
    Eigen::MatrixXd& C = orb.MOs().eigenvectors();
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(C.transpose() *
                                                      S.Matrix() * C);
    C = (C * es.eigenvectors() *
         es.eigenvalues().cwiseInverse().cwiseSqrt().asDiagonal() *
         es.eigenvectors().transpose())
            .eval();
  }
  orb.MOs_beta() = orb.MOs();
  const Eigen::MatrixXd X = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/statetracker/spsi_ref.mm");
  const votca::Index n = X.rows();
  const votca::Index k = X.cols();
  Eigen::MatrixXd uks(2 * n, 2 * k);
  const double r = 1.0 / std::sqrt(2.0);
  uks.topLeftCorner(n, k) = r * X;  // triplet-like first
  uks.bottomLeftCorner(n, k) = -r * X;
  uks.topRightCorner(n, k) = r * X;  // then singlet-like
  uks.bottomRightCorner(n, k) = r * X;
  orb.BSEUKS().eigenvalues() = Eigen::VectorXd::LinSpaced(2 * k, 0.1, 0.2);
  orb.BSEUKS().eigenvectors() = uks;

  votca::tools::Property prop;
  prop.add("overlap", "0.9");
  StateTracker tracker;
  tracker.setLogger(&log);
  const QMState start("xu" + std::to_string(k + 1));
  tracker.setInitialState(start);
  tracker.Initialize(prop);
  BOOST_CHECK(tracker.CalcStateAndUpdate(orb) == start);  // no reference yet
  // the next step has the singlet-like states first: the tracker must find
  // its state at index 0 (only an overlap of ~1 passes the 0.9 threshold;
  // no state found would keep index k)
  Orbitals orb2 = orb;
  orb2.BSEUKS().eigenvectors().leftCols(k) = uks.rightCols(k);
  orb2.BSEUKS().eigenvectors().rightCols(k) = uks.leftCols(k);
  const QMState next = tracker.CalcStateAndUpdate(orb2);
  BOOST_CHECK(next.Type() == QMStateType::ExcitonUKS);
  BOOST_CHECK_EQUAL(next.StateIdx(), 0);
  libint2::finalize();
}

BOOST_AUTO_TEST_CASE(readwrite_hdf5) {
  votca::tools::Property prop;
  prop.LoadFromXML(std::string(XTP_TEST_DATA_FOLDER) +
                   "/statetracker/statetracker2.xml");

  Logger log;
  StateTracker tracker;
  tracker.setLogger(&log);
  QMState s("s1");
  tracker.setInitialState(s);
  tracker.Initialize(prop.get("statetracker"));
  tracker.PrintInfo();
  std::stringstream ss;
  ss << log << std::flush;

  std::string output1 = ss.str();

  {
    CheckpointFile f("statetracker_test.hdf5");
    CheckpointWriter w = f.getWriter();
    tracker.WriteToCpt(w);
  }
  StateTracker tracker2;
  CheckpointFile f("statetracker_test.hdf5");
  CheckpointReader r = f.getReader();
  tracker2.ReadFromCpt(r);
  tracker2.setLogger(&log);
  tracker2.PrintInfo();
  std::stringstream ss2;
  ss2 << log << std::flush;
  BOOST_CHECK_EQUAL(tracker.InitialState().ToString(),
                    tracker2.InitialState().ToString());

  BOOST_CHECK_EQUAL(output1, ss2.str());
}

BOOST_AUTO_TEST_SUITE_END()
