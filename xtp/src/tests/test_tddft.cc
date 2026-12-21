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

#define BOOST_TEST_MODULE tddft_test

// Standard includes
#include <fstream>

// Third party includes
#include <boost/test/unit_test.hpp>

// VOTCA includes
#include <votca/tools/constants.h>
#include <votca/tools/property.h>

// Local VOTCA includes
#include "votca/xtp/aomatrix.h"
#include "votca/xtp/dftengine.h"
#include "votca/xtp/logger.h"
#include "votca/xtp/orbitals.h"
#include "votca/xtp/qmstate.h"
#include "votca/xtp/tddft.h"
#include "xtp_libint2.h"

using namespace votca::xtp;
using votca::Index;

BOOST_AUTO_TEST_SUITE(tddft_test)

namespace {

// DFT options for water (charge, spin) in 3-21G with the def2-SVP fitting
// basis, optionally in a homogeneous field (H0 -= F . r)
votca::tools::Property DFTOptions(
    Index charge, Index spin,
    const std::string& functional = "XC_HYB_GGA_XC_PBEH",
    const Eigen::Vector3d& field = Eigen::Vector3d::Zero()) {
  const std::string basis =
      std::string(XTP_TEST_DATA_FOLDER) + "/hirshfeldpartition/3-21G.xml";
  const std::string file = "tddft_test.xml";
  {
    std::ofstream xml(file);
    xml.precision(17);
    xml << "<dftpackage>\n<spin>" << spin << "</spin>\n<name>xtp</name>\n"
        << "<charge>" << charge << "</charge>\n";
    if (!field.isZero()) {
      xml << "<externalfield>" << field(0) << " " << field(1) << " " << field(2)
          << "</externalfield>\n";
    }
    xml << "<functional>" << functional << "</functional>\n"
        << "<basisset>" << basis << "</basisset>\n"
        << "<auxbasisset>" << XTP_TEST_DATA_FOLDER
        << "/diabatization/aux-def2-svp.xml</auxbasisset>\n"
        << "<initial_guess>independent</initial_guess>\n"
        << "<xtpdft>\n<stability>none</stability>\n"
        << "<screening_eps>1e-12</screening_eps>\n"
        << "<fock_matrix_reset>5</fock_matrix_reset>\n<convergence>\n"
        << "<energy>1e-13</energy>\n<method>DIIS</method>\n"
        << "<DIIS_start>0.002</DIIS_start>\n<ADIIS_start>0.8</ADIIS_start>\n"
        << "<DIIS_length>20</DIIS_length>\n<levelshift>0.0</levelshift>\n"
        << "<levelshift_end>0.2</levelshift_end>\n"
        << "<max_iterations>100</max_iterations>\n<error>1e-11</error>\n"
        << "<DIIS_maxout>false</DIIS_maxout>\n<mixing>0.7</mixing>\n"
        << "<mixing_max>0.98</mixing_max>\n<mixing_end>0.8</mixing_end>\n"
        << "<davidson_max_iter>50</davidson_max_iter>\n"
        << "</convergence>\n<integration_grid>fine</integration_grid>\n"
        << "<max_iterations>200</max_iterations>\n"
        << "</xtpdft>\n</dftpackage>\n";
  }
  votca::tools::Property prop;
  prop.LoadFromXML(file);
  return prop.get("dftpackage");
}

// TDDFT options: nroots, TDA, singlets and triplets, optionally frozen core
votca::tools::Property TDDFTOptions(Index nroots, bool tda,
                                    const std::string& tolerance = "strict",
                                    bool frozen_core = false) {
  const std::string tfile = "tddft_test_options.xml";
  {
    std::ofstream xml(tfile);
    xml << "<tddft>\n<nroots>" << nroots << "</nroots>\n"
        << "<tda>" << (tda ? "true" : "false") << "</tda>\n"
        << "<spin>both</spin>\n"
        << "<ignore_corelevels>" << (frozen_core ? "true" : "false")
        << "</ignore_corelevels>\n"
        << "<davidson><tolerance>" << tolerance << "</tolerance></davidson>\n"
        << "</tddft>\n";
  }
  votca::tools::Property topt;
  topt.LoadFromXML(tfile);
  return topt.get("tddft");
}

// task tddft after the SCF of water (charge, spin)
Orbitals RunTDDFT(Index charge, Index spin, bool tda) {
  votca::tools::Property dftopt = DFTOptions(charge, spin);
  Logger log;
  DFTEngine dft;
  dft.setLogger(&log);
  dft.Initialize(dftopt);
  Orbitals orb;
  orb.QMAtoms().LoadFromFile(std::string(XTP_TEST_DATA_FOLDER) +
                             "/chargeresponse/water.xyz");
  orb.setChargeAndSpin(charge, spin);
  BOOST_REQUIRE(dft.Evaluate(orb));
  // BSE data from elsewhere must survive the TDDFT run
  orb.BSESinglets().eigenvalues() = Eigen::VectorXd::Constant(2, 42.0);

  votca::tools::Property topt = TDDFTOptions(4, tda);
  TDDFT tddft(orb);
  tddft.setLogger(&log);
  tddft.Initialize(topt);
  BOOST_REQUIRE(tddft.Evaluate());
  BOOST_CHECK_EQUAL(orb.BSESinglets().eigenvalues().size(), 2);
  BOOST_CHECK_EQUAL(orb.BSESinglets().eigenvalues()(0), 42.0);
  BOOST_CHECK(orb.BSEUKS().eigenvalues().size() == 0);
  BOOST_CHECK(orb.hasTDDFT());
  BOOST_CHECK_EQUAL(orb.TDDFT().tda, tda);

  // the BSE view of the TDDFT states, as the analysis tools use it
  {
    const Orbitals view = orb.TDDFTView();
    BOOST_CHECK_EQUAL(view.getBSEcmax(), orb.TDDFT().cmax);
    BOOST_CHECK_EQUAL(view.getTDAApprox(), tda);
    BOOST_CHECK_EQUAL(view.TransitionDipoles().size(),
                      orb.TDDFT().transition_dipoles.size());
    QMState state;
    if (orb.hasUnrestrictedOrbitals()) {
      BOOST_CHECK(
          view.BSEUKS().eigenvalues().isApprox(orb.TDDFT().uks.eigenvalues()));
      BOOST_CHECK_EQUAL(view.ExcitonUKSSpinSquared().size(), 4);
      BOOST_CHECK_EQUAL(
          view.Oscillatorstrengths(QMStateType(QMStateType::ExcitonUKS)).size(),
          4);
      state.FromString("xu1");
    } else {
      BOOST_CHECK(view.BSESinglets().eigenvalues().isApprox(
          orb.TDDFT().singlets.eigenvalues()));
      BOOST_CHECK_EQUAL(view.Oscillatorstrengths().size(), 4);
      state.FromString("s1");
    }
    // the difference density of the first state: symmetric, finite
    const Eigen::MatrixXd dP = view.DensityMatrixWithoutGS(state);
    BOOST_CHECK(dP.allFinite());
    BOOST_CHECK_SMALL((dP - dP.transpose()).cwiseAbs().maxCoeff(), 1e-10);
    BOOST_CHECK(dP.cwiseAbs().maxCoeff() > 1e-3);
  }
  // the TDDFT group survives the orb file
  const std::string cpt = "tddft_test.orb";
  orb.WriteToCpt(cpt);
  Orbitals read;
  read.ReadFromCpt(cpt);
  BOOST_REQUIRE(read.hasTDDFT());
  const Orbitals::TDDFTData& a = orb.TDDFT();
  const Orbitals::TDDFTData& r = read.TDDFT();
  BOOST_CHECK(r.singlets.eigenvalues().isApprox(a.singlets.eigenvalues()));
  BOOST_CHECK(r.triplets.eigenvalues().isApprox(a.triplets.eigenvalues()));
  BOOST_CHECK(r.uks.eigenvalues().isApprox(a.uks.eigenvalues()));
  // (an empty matrix reads back as 0 x 1, compare only stored vectors)
  if (a.uks.eigenvectors().size() > 0) {
    BOOST_CHECK(r.uks.eigenvectors().isApprox(a.uks.eigenvectors()));
  } else {
    BOOST_CHECK_EQUAL(r.uks.eigenvectors().size(), 0);
  }
  BOOST_CHECK_EQUAL(r.transition_dipoles.size(), a.transition_dipoles.size());
  BOOST_CHECK_EQUAL(r.functional, a.functional);
  BOOST_CHECK_EQUAL(r.tda, a.tda);
  BOOST_CHECK_EQUAL(r.cmax, a.cmax);
  // files without TDDFT read as empty
  Orbitals none = orb;
  none.clearTDDFT();
  none.WriteToCpt(cpt);
  Orbitals read_none;
  read_none.ReadFromCpt(cpt);
  BOOST_CHECK(!read_none.hasTDDFT());
  BOOST_CHECK_THROW(read_none.TDDFTView(), std::runtime_error);
  return orb;
}

void Compare(const Eigen::VectorXd& omega, const Eigen::VectorXd& ref_ev,
             double tol = 2e-3) {
  BOOST_REQUIRE(omega.size() >= ref_ev.size());
  for (Index i = 0; i < ref_ev.size(); ++i) {
    const double ev = omega(i) * votca::tools::conv::hrt2ev;
    BOOST_TEST_MESSAGE("root " << i << ": " << ev << " eV, PySCF "
                               << ref_ev(i));
    BOOST_CHECK_SMALL(ev - ref_ev(i), tol);
  }
}
}  // namespace

// References: PySCF 2.15 (RKS/UKS PBE0, 3-21G, DF with def2-SVP-RI, grid
// level 4) with tddft.TDDFT / tddft.TDA; the grids differ, hence 2 meV.
BOOST_AUTO_TEST_CASE(closed_shell_singlets_triplets) {
  libint2::initialize();
  for (bool tda : {false, true}) {
    const Orbitals orb = RunTDDFT(0, 1, tda);
    Eigen::VectorXd s(4), t(4);
    if (tda) {
      s << 8.35529, 10.48160, 10.68631, 13.16960;
      t << 7.42022, 9.26808, 9.78643, 11.38183;
    } else {
      s << 8.33022, 10.47373, 10.59478, 13.10194;
      t << 7.38772, 9.19053, 9.76025, 11.28995;
    }
    Compare(orb.TDDFT().singlets.eigenvalues(), s);
    Compare(orb.TDDFT().triplets.eigenvalues(), t);
  }
  libint2::finalize();
}

BOOST_AUTO_TEST_CASE(unrestricted_cation) {
  libint2::initialize();
  for (bool tda : {false, true}) {
    const Orbitals orb = RunTDDFT(1, 2, tda);
    BOOST_REQUIRE(orb.hasUnrestrictedOrbitals());
    Eigen::VectorXd ref(4);
    if (tda) {
      ref << 2.18783, 6.95360, 13.09784, 14.52831;
    } else {
      ref << 2.16889, 6.93645, 13.02761, 14.46315;
    }
    Compare(orb.TDDFT().uks.eigenvalues(), ref);
  }
  libint2::finalize();
}

// ignore_corelevels: the O 1s leaves the excitation space (vmin 1); the
// valence excitations move by up to 2 meV against the all-electron
// references (3-21G)
BOOST_AUTO_TEST_CASE(frozen_core) {
  libint2::initialize();
  Logger log;
  for (Index charge : {Index(0), Index(1)}) {
    DFTEngine dft;
    dft.setLogger(&log);
    votca::tools::Property opt = DFTOptions(charge, charge + 1);
    dft.Initialize(opt);
    Orbitals orb;
    orb.QMAtoms().LoadFromFile(std::string(XTP_TEST_DATA_FOLDER) +
                               "/chargeresponse/water.xyz");
    orb.setChargeAndSpin(charge, charge + 1);
    BOOST_REQUIRE(dft.Evaluate(orb));
    TDDFT tddft(orb);
    tddft.setLogger(&log);
    votca::tools::Property topt = TDDFTOptions(4, false, "strict", true);
    tddft.Initialize(topt);
    BOOST_REQUIRE(tddft.Evaluate());
    BOOST_CHECK_EQUAL(orb.TDDFT().vmin, 1);
    Eigen::VectorXd ref(4);
    if (charge == 0) {
      ref << 8.33022, 10.47373, 10.59478, 13.10194;
      Compare(orb.TDDFT().singlets.eigenvalues(), ref, 4e-3);
    } else {
      ref << 2.16889, 6.93645, 13.02761, 14.46315;
      Compare(orb.TDDFT().uks.eigenvalues(), ref, 4e-3);
    }
  }
  libint2::finalize();
}

namespace {
// SCF of water (charge, spin) in a field and TDDFT on it
Orbitals FieldTDDFT(DFTEngine& dft, Logger& log, Index charge, Index spin,
                    const std::string& functional, const Eigen::Vector3d& field,
                    bool tda, bool frozen_core = false) {
  dft.setLogger(&log);
  votca::tools::Property opt = DFTOptions(charge, spin, functional, field);
  dft.Initialize(opt);
  Orbitals orb;
  orb.QMAtoms().LoadFromFile(std::string(XTP_TEST_DATA_FOLDER) +
                             "/chargeresponse/water.xyz");
  orb.setChargeAndSpin(charge, spin);
  BOOST_REQUIRE(dft.Evaluate(orb));
  TDDFT tddft(orb);
  tddft.setLogger(&log);
  votca::tools::Property topt = TDDFTOptions(3, tda, "lapack", frozen_core);
  tddft.Initialize(topt);
  BOOST_REQUIRE(tddft.Evaluate());
  return orb;
}

double StateEnergy(const Orbitals& orb, const QMState& state) {
  const Orbitals::TDDFTData& td = orb.TDDFT();
  const votca::tools::EigenSystem& es =
      (state.Type() == QMStateType::ExcitonUKS) ? td.uks
      : (state.Type() == QMStateType::Singlet)  ? td.singlets
                                                : td.triplets;
  return es.eigenvalues()(state.StateIdx());
}

// The relaxed density of a TDDFT state of water (charge, spin): with
// H0 -= F . r, dOmega/dF_z = -Tr(z P), against finite fields along the
// dipole axis z (the other components vanish by symmetry)
void CheckRelaxedTDDFT(Index charge, Index spin, const std::string& functional,
                       const std::string& statename, bool tda,
                       bool frozen_core = false) {
  Logger log;
  DFTEngine dft;
  const Orbitals orb = FieldTDDFT(dft, log, charge, spin, functional,
                                  Eigen::Vector3d::Zero(), tda, frozen_core);
  QMState state;
  state.FromString(statename);
  const Eigen::MatrixXd P = dft.RelaxedDensityMatrixTDDFT(orb, state) -
                            orb.DensityMatrixGroundState();

  AOBasis basis = orb.getDftBasis();
  AODipole dipole;
  dipole.setCenter(orb.QMAtoms().getPos());
  dipole.Fill(basis);
  AOOverlap overlap;
  overlap.Fill(basis);
  BOOST_CHECK_SMALL(P.cwiseProduct(overlap.Matrix()).sum(), 1e-8);
  const double f = 2e-4;
  {
    const Index k = 2;
    Eigen::Vector3d field = Eigen::Vector3d::Zero();
    field(k) = f;
    DFTEngine dp, dm;
    const Orbitals op =
        FieldTDDFT(dp, log, charge, spin, functional, field, tda, frozen_core);
    const Orbitals om =
        FieldTDDFT(dm, log, charge, spin, functional, -field, tda, frozen_core);
    const double fd =
        (StateEnergy(op, state) - StateEnergy(om, state)) / (2.0 * f);
    const double analytic = -(dipole.Matrix()[k].cwiseProduct(P)).sum();
    BOOST_TEST_MESSAGE(functional << " " << statename
                                  << (tda ? " TDA" : " full") << " field " << k
                                  << ": analytic " << analytic
                                  << ", finite field " << fd);
    BOOST_CHECK_SMALL(analytic - fd, 5e-5);
  }
}
}  // namespace

// Debug builds (about 50 times slower) check one case per path: PBE0 S1
// full response (closed shell) and the UKS cation in the TDA with frozen
// core
#ifdef NDEBUG
const bool kAllCases = true;
#else
const bool kAllCases = false;
#endif

// without the xc-kernel terms of the gradient (orbital part and the
// third derivative through the ground-state density) the deviations are
// ~1e-3
BOOST_AUTO_TEST_CASE(relaxed_density_closed_shell) {
  libint2::initialize();
  const std::string pbe0 = "XC_HYB_GGA_XC_PBEH";
  CheckRelaxedTDDFT(0, 1, pbe0, "s1", false);
  if (kAllCases) {
    CheckRelaxedTDDFT(0, 1, pbe0, "t1", true);
    CheckRelaxedTDDFT(0, 1, pbe0, "s1", true);
    CheckRelaxedTDDFT(0, 1, pbe0, "t1", false);
    CheckRelaxedTDDFT(0, 1, "XC_GGA_X_PBE XC_GGA_C_PBE", "s1", false);
    CheckRelaxedTDDFT(0, 1, pbe0, "s1", false, true);  // frozen core
  }
  libint2::finalize();
}

BOOST_AUTO_TEST_CASE(relaxed_density_uks) {
  libint2::initialize();
  const std::string pbe0 = "XC_HYB_GGA_XC_PBEH";
  CheckRelaxedTDDFT(1, 2, pbe0, "xu1", true, true);  // frozen core
  if (kAllCases) {
    CheckRelaxedTDDFT(1, 2, pbe0, "xu1", false);
    CheckRelaxedTDDFT(1, 2, pbe0, "xu2", true);
    CheckRelaxedTDDFT(1, 2, "XC_GGA_X_PBE XC_GGA_C_PBE", "xu2", false);
  }
  libint2::finalize();
}

BOOST_AUTO_TEST_SUITE_END()
