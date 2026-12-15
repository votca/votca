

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

#define BOOST_TEST_MODULE dftengine_test

// Third party includes
#include <boost/test/unit_test.hpp>
#include <sstream>

// Local VOTCA includes
#include "votca/tools/eigenio_matrixmarket.h"
#include "votca/xtp/aobasis.h"
#include "votca/xtp/basisset.h"
#include "votca/xtp/dftengine.h"
#include "votca/xtp/orbitals.h"
#include "votca/xtp/polarsite.h"
#include "votca/xtp/vxc_grid.h"

using namespace votca::xtp;
using votca::Index;

BOOST_AUTO_TEST_SUITE(dftengine_test)

QMMolecule Water() {
  QMMolecule mol(" ", 1);
  mol.LoadFromFile(std::string(XTP_TEST_DATA_FOLDER) + "/espfit/molecule.xyz");
  return mol;
}

void WriteBasis321G() {
  std::ofstream basisfile("3-21G.xml");
  basisfile << "<basis name=\"3-21G\">" << std::endl;
  basisfile << "  <!--Basis set created by xtp_basisset from 3-21G.nwchem at "
               "Thu Sep 15 15:40:33 2016-->"
            << std::endl;
  basisfile << "  <element name=\"H\">" << std::endl;
  basisfile << "    <shell scale=\"1.0\" type=\"S\">" << std::endl;
  basisfile << "      <constant decay=\"5.447178e+00\">" << std::endl;
  basisfile << "        <contractions factor=\"1.562850e-01\" type=\"S\"/>"
            << std::endl;
  basisfile << "      </constant>" << std::endl;
  basisfile << "      <constant decay=\"8.245470e-01\">" << std::endl;
  basisfile << "        <contractions factor=\"9.046910e-01\" type=\"S\"/>"
            << std::endl;
  basisfile << "      </constant>" << std::endl;
  basisfile << "    </shell>" << std::endl;
  basisfile << "    <shell scale=\"1.0\" type=\"S\">" << std::endl;
  basisfile << "      <constant decay=\"1.831920e-01\">" << std::endl;
  basisfile << "        <contractions factor=\"1.000000e+00\" type=\"S\"/>"
            << std::endl;
  basisfile << "      </constant>" << std::endl;
  basisfile << "    </shell>" << std::endl;
  basisfile << "  </element>" << std::endl;
  basisfile << "  <element name=\"O\">" << std::endl;
  basisfile << "    <shell scale=\"1.0\" type=\"S\">" << std::endl;
  basisfile << "      <constant decay=\"3.220370e+02\">" << std::endl;
  basisfile << "        <contractions factor=\"5.923940e-02\" type=\"S\"/>"
            << std::endl;
  basisfile << "      </constant>" << std::endl;
  basisfile << "      <constant decay=\"4.843080e+01\">" << std::endl;
  basisfile << "        <contractions factor=\"3.515000e-01\" type=\"S\"/>"
            << std::endl;
  basisfile << "      </constant>" << std::endl;
  basisfile << "      <constant decay=\"1.042060e+01\">" << std::endl;
  basisfile << "        <contractions factor=\"7.076580e-01\" type=\"S\"/>"
            << std::endl;
  basisfile << "      </constant>" << std::endl;
  basisfile << "    </shell>" << std::endl;
  basisfile << "    <shell scale=\"1.0\" type=\"SP\">" << std::endl;
  basisfile << "      <constant decay=\"7.402940e+00\">" << std::endl;
  basisfile << "        <contractions factor=\"-4.044530e-01\" type=\"S\"/>"
            << std::endl;
  basisfile << "        <contractions factor=\"2.445860e-01\" type=\"P\"/>"
            << std::endl;
  basisfile << "      </constant>" << std::endl;
  basisfile << "      <constant decay=\"1.576200e+00\">" << std::endl;
  basisfile << "        <contractions factor=\"1.221560e+00\" type=\"S\"/>"
            << std::endl;
  basisfile << "        <contractions factor=\"8.539550e-01\" type=\"P\"/>"
            << std::endl;
  basisfile << "      </constant>" << std::endl;
  basisfile << "    </shell>" << std::endl;
  basisfile << "    <shell scale=\"1.0\" type=\"SP\">" << std::endl;
  basisfile << "      <constant decay=\"3.736840e-01\">" << std::endl;
  basisfile << "        <contractions factor=\"1.000000e+00\" type=\"S\"/>"
            << std::endl;
  basisfile << "        <contractions factor=\"1.000000e+00\" type=\"P\"/>"
            << std::endl;
  basisfile << "      </constant>" << std::endl;
  basisfile << "    </shell>" << std::endl;
  basisfile << "  </element>" << std::endl;
  basisfile << "</basis>" << std::endl;
  basisfile.close();
}

BOOST_AUTO_TEST_CASE(dft_full) {
  libint2::initialize();
  DFTEngine dft;

  WriteBasis321G();

  Orbitals orb;
  orb.QMAtoms() = Water();

  std::ofstream xml("dftengine2.xml");
  xml << "<dftpackage>" << std::endl;
  xml << "<spin>1</spin>" << std::endl;
  xml << "<name>xtp</name>" << std::endl;
  xml << "<charge>0</charge>" << std::endl;
  xml << "<functional>XC_HYB_GGA_XC_PBEH</functional>" << std::endl;
  xml << "<basisset>3-21G.xml</basisset>" << std::endl;
  xml << "<initial_guess>independent</initial_guess>" << std::endl;
  xml << "<xtpdft>" << std::endl;
  xml << "<screening_eps>1e-9</screening_eps>\n";
  xml << "<fock_matrix_reset>5</fock_matrix_reset>\n";
  xml << "<convergence>" << std::endl;
  xml << "    <energy>1e-7</energy>" << std::endl;
  xml << "    <method>DIIS</method>" << std::endl;
  xml << "    <DIIS_start>0.002</DIIS_start>" << std::endl;
  xml << "    <ADIIS_start>0.8</ADIIS_start>" << std::endl;
  xml << "    <DIIS_length>20</DIIS_length>" << std::endl;
  xml << "    <levelshift>0.0</levelshift>" << std::endl;
  xml << "    <levelshift_end>0.2</levelshift_end>" << std::endl;
  xml << "    <max_iterations>100</max_iterations>\n";
  xml << "    <error>1e-7</error>\n";
  xml << "    <DIIS_maxout>false</DIIS_maxout>\n";
  xml << "    <mixing>0.7</mixing>\n";
  xml << "    <mixing_max>0.98</mixing_max>\n";
  xml << "    <mixing_end>0.8</mixing_end>\n";
  xml << "    <davidson_max_iter>50</davidson_max_iter>\n";
  xml << "</convergence>" << std::endl;
  xml << "<integration_grid>xcoarse</integration_grid>" << std::endl;
  xml << "<max_iterations>200</max_iterations>" << std::endl;
  xml << "</xtpdft>" << std::endl;
  xml << "</dftpackage>" << std::endl;
  xml.close();
  votca::tools::Property prop;
  prop.LoadFromXML("dftengine2.xml");

  Logger log;
  dft.setLogger(&log);
  dft.Initialize(prop.get("dftpackage"));
  dft.Evaluate(orb);

  BOOST_CHECK_CLOSE(orb.getDFTTotalEnergy(), -75.891017293070945, 1e-5);

  Eigen::VectorXd MOs_energy_ref = Eigen::VectorXd::Zero(13);
  MOs_energy_ref << -19.0739, -1.01904, -0.520731, -0.341996, -0.27356,
      0.118834, 0.210783, 0.953576, 1.04314, 1.46895, 1.54729, 1.67293, 2.77584;
  bool check_eng = MOs_energy_ref.isApprox(orb.MOs().eigenvalues(), 1e-5);
  BOOST_CHECK_EQUAL(check_eng, true);
  if (!check_eng) {
    std::cout << "result eng" << std::endl;
    std::cout << orb.MOs().eigenvalues() << std::endl;
    std::cout << "ref eng" << std::endl;
    std::cout << MOs_energy_ref << std::endl;
  }

  Eigen::MatrixXd MOs_coeff_ref =
      votca::tools::EigenIO_MatrixMarket::ReadMatrix(
          std::string(XTP_TEST_DATA_FOLDER) + "/dftengine/MOs_coeff_ref.mm");

  AOBasis basis = orb.getDftBasis();
  AOOverlap overlap;
  overlap.Fill(basis);
  Eigen::MatrixXd proj = MOs_coeff_ref.leftCols(5).transpose() *
                         overlap.Matrix() *
                         orb.MOs().eigenvectors().leftCols(5);
  Eigen::VectorXd norms = proj.colwise().norm();
  bool check_coeff = norms.isApproxToConstant(1, 1e-5);
  BOOST_CHECK_EQUAL(check_coeff, true);
  if (!check_coeff) {
    std::cout << "result coeff" << std::endl;
    std::cout << orb.MOs().eigenvectors() << std::endl;
    std::cout << "ref coeff" << std::endl;
    std::cout << MOs_coeff_ref << std::endl;
  }

  libint2::finalize();
}

BOOST_AUTO_TEST_CASE(density_guess) {
  libint2::initialize();
  DFTEngine dft;

  std::unique_ptr<StaticSite> s =
      std::make_unique<StaticSite>(0, "C", 3 * Eigen::Vector3d::UnitX());
  Vector9d multipoles;
  multipoles << 1.0, 0.5, 1.0, -1.0, 0.1, -0.2, 0.333, 0.1, 0.15;
  s->setMultipole(multipoles, 2);
  std::vector<std::unique_ptr<StaticSite>> multipole_vec;
  multipole_vec.push_back(std::move(s));

  dft.setExternalcharges(&multipole_vec);

  WriteBasis321G();

  Orbitals orb;
  orb.QMAtoms() = Water();

  std::ofstream xml("dftengine.xml");

  xml << "<dftpackage>" << std::endl;
  xml << "<spin>1</spin>" << std::endl;
  xml << "<name>xtp</name>" << std::endl;
  xml << "<charge>0</charge>" << std::endl;
  xml << "<functional>XC_HYB_GGA_XC_PBEH</functional>" << std::endl;
  xml << "<basisset>3-21G.xml</basisset>" << std::endl;
  xml << "<initial_guess>atom</initial_guess>" << std::endl;
  xml << "<xtpdft>" << std::endl;
  xml << "<screening_eps>1e-9</screening_eps>\n";
  xml << "<fock_matrix_reset>5</fock_matrix_reset>\n";
  xml << "<convergence>" << std::endl;
  xml << "    <energy>1e-7</energy>" << std::endl;
  xml << "    <method>DIIS</method>" << std::endl;
  xml << "    <DIIS_start>0.002</DIIS_start>" << std::endl;
  xml << "    <ADIIS_start>0.8</ADIIS_start>" << std::endl;
  xml << "    <DIIS_length>20</DIIS_length>" << std::endl;
  xml << "    <levelshift>0.0</levelshift>" << std::endl;
  xml << "    <levelshift_end>0.2</levelshift_end>" << std::endl;
  xml << "    <max_iterations>100</max_iterations>\n";
  xml << "    <error>1e-7</error>\n";
  xml << "    <DIIS_maxout>false</DIIS_maxout>\n";
  xml << "    <mixing>0.7</mixing>\n";
  xml << "    <mixing_max>0.98</mixing_max>\n";
  xml << "    <mixing_end>0.8</mixing_end>\n";
  xml << "    <davidson_max_iter>50</davidson_max_iter>\n";
  xml << "</convergence>" << std::endl;
  xml << "<integration_grid>xcoarse</integration_grid>" << std::endl;
  xml << "<max_iterations>1</max_iterations>" << std::endl;
  xml << "</xtpdft>" << std::endl;
  xml << "</dftpackage>" << std::endl;
  xml.close();
  votca::tools::Property prop;
  prop.LoadFromXML("dftengine.xml");

  Logger log;
  dft.setLogger(&log);
  dft.Initialize(prop.get("dftpackage"));
  dft.Evaluate(orb);

  BOOST_CHECK_CLOSE(orb.getDFTTotalEnergy(), -75.891684954029387, 1e-5);

  Eigen::VectorXd MOs_energy_ref = Eigen::VectorXd::Zero(13);
  MOs_energy_ref << -19.3481, -1.30585, -0.789203, -0.59822, -0.555272,
      -0.150066, -0.0346099, 0.687671, 0.766599, 1.17942, 1.28947, 1.41871,
      2.49675;

  bool check_eng = MOs_energy_ref.isApprox(orb.MOs().eigenvalues(), 1e-5);
  BOOST_CHECK_EQUAL(check_eng, true);
  if (!check_eng) {
    std::cout << "result eng" << std::endl;
    std::cout << orb.MOs().eigenvalues() << std::endl;
    std::cout << "ref eng" << std::endl;
    std::cout << MOs_energy_ref << std::endl;
  }

  Eigen::MatrixXd MOs_coeff_ref =
      votca::tools::EigenIO_MatrixMarket::ReadMatrix(
          std::string(XTP_TEST_DATA_FOLDER) + "/dftengine/MOs_coeff_ref2.mm");

  AOBasis basis = orb.getDftBasis();
  AOOverlap overlap;
  overlap.Fill(basis);
  Eigen::MatrixXd proj = MOs_coeff_ref.leftCols(5).transpose() *
                         overlap.Matrix() *
                         orb.MOs().eigenvectors().leftCols(5);
  Eigen::VectorXd norms = proj.colwise().norm();
  bool check_coeff = norms.isApproxToConstant(1, 1e-5);
  BOOST_CHECK_EQUAL(check_coeff, true);
  if (!check_coeff) {
    std::cout << "result coeff" << std::endl;
    std::cout << orb.MOs().eigenvectors() << std::endl;
    std::cout << "ref coeff" << std::endl;
    std::cout << MOs_coeff_ref << std::endl;
  }

  libint2::finalize();
}

BOOST_AUTO_TEST_CASE(huckel_guess) {
  libint2::initialize();
  DFTEngine dft;

  WriteBasis321G();

  Orbitals orb;
  orb.QMAtoms() = Water();

  std::ofstream xml("dftengine_huckel.xml");

  xml << "<dftpackage>" << std::endl;
  xml << "<spin>1</spin>" << std::endl;
  xml << "<name>xtp</name>" << std::endl;
  xml << "<charge>0</charge>" << std::endl;
  xml << "<functional>XC_HYB_GGA_XC_PBEH</functional>" << std::endl;
  xml << "<basisset>3-21G.xml</basisset>" << std::endl;
  xml << "<initial_guess>huckel</initial_guess>" << std::endl;
  xml << "<xtpdft>" << std::endl;
  xml << "<screening_eps>1e-9</screening_eps>\n";
  xml << "<fock_matrix_reset>5</fock_matrix_reset>\n";
  xml << "<convergence>" << std::endl;
  xml << "    <energy>1e-7</energy>" << std::endl;
  xml << "    <method>DIIS</method>" << std::endl;
  xml << "    <DIIS_start>0.002</DIIS_start>" << std::endl;
  xml << "    <ADIIS_start>0.8</ADIIS_start>" << std::endl;
  xml << "    <DIIS_length>20</DIIS_length>" << std::endl;
  xml << "    <levelshift>0.0</levelshift>" << std::endl;
  xml << "    <levelshift_end>0.2</levelshift_end>" << std::endl;
  xml << "    <max_iterations>100</max_iterations>\n";
  xml << "    <error>1e-7</error>\n";
  xml << "    <DIIS_maxout>false</DIIS_maxout>\n";
  xml << "    <mixing>0.7</mixing>\n";
  xml << "    <mixing_max>0.98</mixing_max>\n";
  xml << "    <mixing_end>0.8</mixing_end>\n";
  xml << "    <davidson_max_iter>50</davidson_max_iter>\n";
  xml << "</convergence>" << std::endl;
  xml << "<integration_grid>xcoarse</integration_grid>" << std::endl;
  xml << "<max_iterations>1</max_iterations>" << std::endl;
  xml << "</xtpdft>" << std::endl;
  xml << "</dftpackage>" << std::endl;
  xml.close();
  votca::tools::Property prop;
  prop.LoadFromXML("dftengine_huckel.xml");

  Logger log;
  dft.setLogger(&log);
  dft.Initialize(prop.get("dftpackage"));
  dft.Evaluate(orb);

  BOOST_CHECK_CLOSE(orb.getDFTTotalEnergy(), -75.89101729307095, 1e-5);

  Eigen::VectorXd MOs_energy_ref = Eigen::VectorXd::Zero(13);
  MOs_energy_ref << -19.0739, -1.01904, -0.520731, -0.341996, -0.27356,
      0.118834, 0.210783, 0.953576, 1.04314, 1.46895, 1.54729, 1.67293, 2.77584;

  bool check_eng = MOs_energy_ref.isApprox(orb.MOs().eigenvalues(), 1e-5);
  BOOST_CHECK_EQUAL(check_eng, true);
  if (!check_eng) {
    std::cout << "result eng" << std::endl;
    std::cout << orb.MOs().eigenvalues() << std::endl;
    std::cout << "ref eng" << std::endl;
    std::cout << MOs_energy_ref << std::endl;
  }

  Eigen::MatrixXd MOs_coeff_ref =
      votca::tools::EigenIO_MatrixMarket::ReadMatrix(
          std::string(XTP_TEST_DATA_FOLDER) + "/dftengine/MOs_coeff_ref3.mm");

  AOBasis basis = orb.getDftBasis();
  AOOverlap overlap;
  overlap.Fill(basis);
  Eigen::MatrixXd proj = MOs_coeff_ref.leftCols(5).transpose() *
                         overlap.Matrix() *
                         orb.MOs().eigenvectors().leftCols(5);
  Eigen::VectorXd norms = proj.colwise().norm();
  bool check_coeff = norms.isApproxToConstant(1, 1e-5);
  BOOST_CHECK_EQUAL(check_coeff, true);
  if (!check_coeff) {
    std::cout << "result coeff" << std::endl;
    std::cout << orb.MOs().eigenvectors() << std::endl;
    std::cout << "ref coeff" << std::endl;
    std::cout << MOs_coeff_ref << std::endl;
  }

  libint2::finalize();
}

BOOST_AUTO_TEST_CASE(huckel_dft_guess) {
  libint2::initialize();
  DFTEngine dft;

  WriteBasis321G();

  Orbitals orb;
  orb.QMAtoms() = Water();

  std::ofstream xml("dftengine_huckel_dft.xml");

  xml << "<dftpackage>" << std::endl;
  xml << "<spin>1</spin>" << std::endl;
  xml << "<name>xtp</name>" << std::endl;
  xml << "<charge>0</charge>" << std::endl;
  xml << "<functional>XC_HYB_GGA_XC_PBEH</functional>" << std::endl;
  xml << "<basisset>3-21G.xml</basisset>" << std::endl;
  xml << "<initial_guess>huckel_dft</initial_guess>" << std::endl;
  xml << "<xtpdft>" << std::endl;
  xml << "<screening_eps>1e-9</screening_eps>\n";
  xml << "<fock_matrix_reset>5</fock_matrix_reset>\n";
  xml << "<convergence>" << std::endl;
  xml << "    <energy>1e-7</energy>" << std::endl;
  xml << "    <method>DIIS</method>" << std::endl;
  xml << "    <DIIS_start>0.002</DIIS_start>" << std::endl;
  xml << "    <ADIIS_start>0.8</ADIIS_start>" << std::endl;
  xml << "    <DIIS_length>20</DIIS_length>" << std::endl;
  xml << "    <levelshift>0.0</levelshift>" << std::endl;
  xml << "    <levelshift_end>0.2</levelshift_end>" << std::endl;
  xml << "    <max_iterations>100</max_iterations>\n";
  xml << "    <error>1e-7</error>\n";
  xml << "    <DIIS_maxout>false</DIIS_maxout>\n";
  xml << "    <mixing>0.7</mixing>\n";
  xml << "    <mixing_max>0.98</mixing_max>\n";
  xml << "    <mixing_end>0.8</mixing_end>\n";
  xml << "    <davidson_max_iter>50</davidson_max_iter>\n";
  xml << "</convergence>" << std::endl;
  xml << "<integration_grid>xcoarse</integration_grid>" << std::endl;
  xml << "</xtpdft>" << std::endl;
  xml << "</dftpackage>" << std::endl;
  xml.close();
  votca::tools::Property prop;
  prop.LoadFromXML("dftengine_huckel_dft.xml");

  Logger log;
  dft.setLogger(&log);
  dft.Initialize(prop.get("dftpackage"));
  dft.Evaluate(orb);

  BOOST_CHECK_CLOSE(orb.getDFTTotalEnergy(), -75.89101729307095, 1e-5);

  Eigen::VectorXd MOs_energy_ref = Eigen::VectorXd::Zero(13);
  MOs_energy_ref << -19.0739, -1.01904, -0.520731, -0.341996, -0.27356,
      0.118834, 0.210783, 0.953576, 1.04314, 1.46895, 1.54729, 1.67293, 2.77584;

  bool check_eng = MOs_energy_ref.isApprox(orb.MOs().eigenvalues(), 1e-5);
  BOOST_CHECK_EQUAL(check_eng, true);
  if (!check_eng) {
    std::cout << "result eng" << std::endl;
    std::cout << orb.MOs().eigenvalues() << std::endl;
    std::cout << "ref eng" << std::endl;
    std::cout << MOs_energy_ref << std::endl;
  }

  Eigen::MatrixXd MOs_coeff_ref =
      votca::tools::EigenIO_MatrixMarket::ReadMatrix(
          std::string(XTP_TEST_DATA_FOLDER) + "/dftengine/MOs_coeff_ref4.mm");

  AOBasis basis = orb.getDftBasis();
  AOOverlap overlap;
  overlap.Fill(basis);
  Eigen::MatrixXd proj = MOs_coeff_ref.leftCols(5).transpose() *
                         overlap.Matrix() *
                         orb.MOs().eigenvectors().leftCols(5);
  Eigen::VectorXd norms = proj.colwise().norm();
  bool check_coeff = norms.isApproxToConstant(1, 1e-5);
  BOOST_CHECK_EQUAL(check_coeff, true);
  if (!check_coeff) {
    std::cout << "result coeff" << std::endl;
    std::cout << orb.MOs().eigenvectors() << std::endl;
    std::cout << "ref coeff" << std::endl;
    std::cout << MOs_coeff_ref << std::endl;
  }

  libint2::finalize();
}

BOOST_AUTO_TEST_CASE(dft_cation) {
  libint2::initialize();
  DFTEngine dft;

  WriteBasis321G();

  Orbitals orb;
  orb.QMAtoms() = Water();

  std::ofstream xml("dftengine_cation.xml");

  xml << "<dftpackage>" << std::endl;
  xml << "<spin>2</spin>" << std::endl;
  xml << "<name>xtp</name>" << std::endl;
  xml << "<charge>1</charge>" << std::endl;
  xml << "<functional>XC_HYB_GGA_XC_PBEH</functional>" << std::endl;
  xml << "<basisset>3-21G.xml</basisset>" << std::endl;
  xml << "<initial_guess>huckel_dft</initial_guess>" << std::endl;
  xml << "<xtpdft>" << std::endl;
  xml << "<screening_eps>1e-9</screening_eps>\n";
  xml << "<fock_matrix_reset>5</fock_matrix_reset>\n";
  xml << "<convergence>" << std::endl;
  xml << "    <energy>1e-7</energy>" << std::endl;
  xml << "    <method>DIIS</method>" << std::endl;
  xml << "    <DIIS_start>0.002</DIIS_start>" << std::endl;
  xml << "    <ADIIS_start>0.8</ADIIS_start>" << std::endl;
  xml << "    <DIIS_length>20</DIIS_length>" << std::endl;
  xml << "    <levelshift>0.0</levelshift>" << std::endl;
  xml << "    <levelshift_end>0.2</levelshift_end>" << std::endl;
  xml << "    <max_iterations>100</max_iterations>\n";
  xml << "    <error>1e-7</error>\n";
  xml << "    <DIIS_maxout>false</DIIS_maxout>\n";
  xml << "    <mixing>0.7</mixing>\n";
  xml << "    <mixing_max>0.98</mixing_max>\n";
  xml << "    <mixing_end>0.8</mixing_end>\n";
  xml << "    <davidson_max_iter>50</davidson_max_iter>\n";
  xml << "</convergence>" << std::endl;
  xml << "<integration_grid>xcoarse</integration_grid>" << std::endl;
  xml << "</xtpdft>" << std::endl;
  xml << "</dftpackage>" << std::endl;
  xml.close();
  votca::tools::Property prop;
  prop.LoadFromXML("dftengine_cation.xml");

  Logger log;
  dft.setLogger(&log);
  dft.Initialize(prop.get("dftpackage"));
  orb.setChargeAndSpin(1, 2);
  dft.Evaluate(orb);

  BOOST_CHECK_CLOSE(orb.getDFTTotalEnergy(), -75.456593793657646, 1e-5);

  Eigen::VectorXd MOs_energy_ref = Eigen::VectorXd::Zero(13);
  MOs_energy_ref << -19.6958, -1.58537, -1.03212, -0.899489, -0.873537,
      -0.255014, -0.169427, 0.548747, 0.609376, 0.899063, 1.05047, 1.18105,
      2.23438;

  Eigen::VectorXd MOs_energy_ref_beta = Eigen::VectorXd::Zero(13);
  MOs_energy_ref_beta << -19.668, -1.50742, -1.00909, -0.837772, -0.588854,
      -0.242175, -0.161593, 0.547669, 0.616913, 1.02967, 1.07354, 1.2038,
      2.29571;

  bool check_eng = MOs_energy_ref.isApprox(orb.MOs().eigenvalues(), 1e-5);
  BOOST_CHECK_EQUAL(check_eng, true);
  if (!check_eng) {
    std::cout << "result eng" << std::endl;
    std::cout << orb.MOs().eigenvalues() << std::endl;

    std::cout << "ref eng" << std::endl;
    std::cout << MOs_energy_ref << std::endl;
  }

  bool check_eng_beta =
      MOs_energy_ref_beta.isApprox(orb.MOs_beta().eigenvalues(), 1e-5);
  BOOST_CHECK_EQUAL(check_eng_beta, true);
  if (!check_eng_beta) {
    std::cout << "result eng beta" << std::endl;
    std::cout << orb.MOs_beta().eigenvalues() << std::endl;

    std::cout << "ref eng beta" << std::endl;
    std::cout << MOs_energy_ref_beta << std::endl;
  }

  Eigen::MatrixXd MOs_coeff_ref =
      votca::tools::EigenIO_MatrixMarket::ReadMatrix(
          std::string(XTP_TEST_DATA_FOLDER) +
          "/dftengine/MOs_coeff_cation_alpha.mm");

  Eigen::MatrixXd MOs_coeff_beta_ref =
      votca::tools::EigenIO_MatrixMarket::ReadMatrix(
          std::string(XTP_TEST_DATA_FOLDER) +
          "/dftengine/MOs_coeff_cation_beta.mm");

  AOBasis basis = orb.getDftBasis();
  AOOverlap overlap;
  overlap.Fill(basis);
  Eigen::MatrixXd proj = MOs_coeff_ref.leftCols(5).transpose() *
                         overlap.Matrix() *
                         orb.MOs().eigenvectors().leftCols(5);
  Eigen::VectorXd norms = proj.colwise().norm();
  bool check_coeff = norms.isApproxToConstant(1, 1e-5);
  BOOST_CHECK_EQUAL(check_coeff, true);
  if (!check_coeff) {
    std::cout << "result coeff" << std::endl;
    std::cout << orb.MOs().eigenvectors() << std::endl;
    std::cout << "ref coeff" << std::endl;
    std::cout << MOs_coeff_ref << std::endl;
  }

  Eigen::MatrixXd proj_beta = MOs_coeff_beta_ref.leftCols(5).transpose() *
                              overlap.Matrix() *
                              orb.MOs_beta().eigenvectors().leftCols(5);
  Eigen::VectorXd norms_beta = proj_beta.colwise().norm();
  bool check_coeff_beta = norms_beta.isApproxToConstant(1, 1e-5);
  BOOST_CHECK_EQUAL(check_coeff_beta, true);
  if (!check_coeff_beta) {
    std::cout << "result coeff beta" << std::endl;
    std::cout << orb.MOs_beta().eigenvectors() << std::endl;
    std::cout << "ref coeff beta" << std::endl;
    std::cout << MOs_coeff_beta_ref << std::endl;
  }

  libint2::finalize();
}

namespace {
void WriteDimerGuessXML(const std::string& filename, const std::string& guess,
                        const std::string& extra) {
  std::ofstream xml(filename);
  xml << "<dftpackage>\n";
  xml << "<spin>1</spin>\n";
  xml << "<name>xtp</name>\n";
  xml << "<charge>0</charge>\n";
  xml << "<functional>XC_HYB_GGA_XC_PBEH</functional>\n";
  xml << "<basisset>3-21G.xml</basisset>\n";
  xml << "<initial_guess>" << guess << "</initial_guess>\n";
  xml << extra;
  xml << "<xtpdft>\n";
  xml << "<screening_eps>1e-9</screening_eps>\n";
  xml << "<fock_matrix_reset>5</fock_matrix_reset>\n";
  xml << "<convergence>\n";
  xml << "    <energy>1e-8</energy>\n";
  xml << "    <method>DIIS</method>\n";
  xml << "    <DIIS_start>0.002</DIIS_start>\n";
  xml << "    <ADIIS_start>0.8</ADIIS_start>\n";
  xml << "    <DIIS_length>20</DIIS_length>\n";
  xml << "    <levelshift>0.0</levelshift>\n";
  xml << "    <levelshift_end>0.2</levelshift_end>\n";
  xml << "    <max_iterations>100</max_iterations>\n";
  xml << "    <error>1e-7</error>\n";
  xml << "    <DIIS_maxout>false</DIIS_maxout>\n";
  xml << "    <mixing>0.7</mixing>\n";
  xml << "    <mixing_max>0.98</mixing_max>\n";
  xml << "    <mixing_end>0.8</mixing_end>\n";
  xml << "    <davidson_max_iter>50</davidson_max_iter>\n";
  xml << "</convergence>\n";
  xml << "<integration_grid>xcoarse</integration_grid>\n";
  xml << "</xtpdft>\n";
  xml << "</dftpackage>\n";
}

QMMolecule WaterDimer(const Eigen::Vector3d& shift) {
  QMMolecule dimer(" ", 1);
  QMMolecule a = Water();
  QMMolecule b = Water();
  b.Translate(shift);
  Index id = 0;
  for (const QMAtom& at : a) {
    dimer.push_back(QMAtom(id++, at.getElement(), at.getPos()));
  }
  for (const QMAtom& at : b) {
    dimer.push_back(QMAtom(id++, at.getElement(), at.getPos()));
  }
  return dimer;
}

Index SCFIterations(const std::string& log) {
  // the SCF loop logs one "Iteration" line per step
  Index count = 0;
  std::size_t pos = 0;
  while ((pos = log.find(" Iteration ", pos)) != std::string::npos) {
    ++count;
    ++pos;
  }
  return count;
}
}  // namespace

// Closed-shell dimer guess for a restricted run: two converged water monomers
// placed 10 bohr apart. The guess must converge to the same state as a
// standard guess, and in fewer iterations.
BOOST_AUTO_TEST_CASE(dimer_guess_closed_shell) {
  libint2::initialize();
  WriteBasis321G();

  {
    Orbitals mono;
    mono.QMAtoms() = Water();
    WriteDimerGuessXML("dftengine_monomer.xml", "atom", "");
    votca::tools::Property prop;
    prop.LoadFromXML("dftengine_monomer.xml");
    Logger log;
    DFTEngine dft;
    dft.setLogger(&log);
    dft.Initialize(prop.get("dftpackage"));
    BOOST_REQUIRE(dft.Evaluate(mono));
    mono.WriteToCpt("water_monomer.orb");
  }

  const Eigen::Vector3d shift(10.0, 0.0, 0.0);

  auto RunDimer = [&](const std::string& guess, const std::string& extra,
                      Index& iterations) {
    Orbitals orb;
    orb.QMAtoms() = WaterDimer(shift);
    WriteDimerGuessXML("dftengine_dimer.xml", guess, extra);
    votca::tools::Property prop;
    prop.LoadFromXML("dftengine_dimer.xml");
    Logger log;
    log.setReportLevel(votca::Log::info);
    DFTEngine dft;
    dft.setLogger(&log);
    dft.Initialize(prop.get("dftpackage"));
    BOOST_REQUIRE(dft.Evaluate(orb));
    std::stringstream ss;
    ss << log;
    iterations = SCFIterations(ss.str());
    return orb.getDFTTotalEnergy();
  };

  Index it_atom = 0;
  Index it_dimer = 0;
  double e_atom = RunDimer("atom", "", it_atom);
  double e_dimer = RunDimer("dimer_guess",
                            "<dimer_guess_orbA>water_monomer.orb</"
                            "dimer_guess_orbA>\n<dimer_guess_orbB>water_"
                            "monomer.orb</dimer_guess_orbB>\n",
                            it_dimer);
  BOOST_CHECK_SMALL(e_dimer - e_atom, 1e-6);
  BOOST_TEST_MESSAGE("SCF iterations: atom guess "
                     << it_atom << ", dimer guess " << it_dimer);
  BOOST_CHECK_LT(it_dimer, it_atom);

  libint2::finalize();
}

// QM/MM warm start: the converged orbitals handed back in reach the same
// energy in a few iterations, for closed and open shells; orbitals that do not
// fit (here: none at all) fall back to the configured guess.
BOOST_AUTO_TEST_CASE(warm_start_from_previous_orbitals) {
  libint2::initialize();
  WriteBasis321G();

  for (const std::string charge_spin : {"0 1", "1 2"}) {
    std::istringstream cs(charge_spin);
    int charge, spin;
    cs >> charge >> spin;
    WriteDimerGuessXML("dftengine_warm.xml", "atom", "");
    votca::tools::Property prop;
    prop.LoadFromXML("dftengine_warm.xml");
    prop.set("dftpackage.charge", std::to_string(charge));
    prop.set("dftpackage.spin", std::to_string(spin));

    auto Run = [&](Orbitals& orb, bool warm, Index& iterations,
                   std::string& logtext) {
      Logger log;
      log.setReportLevel(votca::Log::info);
      DFTEngine dft;
      dft.setLogger(&log);
      dft.Initialize(prop.get("dftpackage"));
      dft.setWarmStart(warm);
      BOOST_REQUIRE(dft.Evaluate(orb));
      std::stringstream ss;
      ss << log;
      logtext = ss.str();
      iterations = SCFIterations(logtext);
      return orb.getDFTTotalEnergy();
    };

    Orbitals orb;
    orb.QMAtoms() = Water();
    orb.setChargeAndSpin(charge, spin);
    Index it_cold = 0;
    std::string log_cold;
    const double e_cold = Run(orb, false, it_cold, log_cold);

    Index it_warm = 0;
    std::string log_warm;
    const double e_warm = Run(orb, true, it_warm, log_warm);
    BOOST_CHECK(log_warm.find("Starting from the orbitals of the previous") !=
                std::string::npos);
    BOOST_CHECK_SMALL(e_warm - e_cold, 1e-7);
    BOOST_CHECK_LE(it_warm, 3);
    BOOST_TEST_MESSAGE("charge " << charge << ": cold " << it_cold
                                 << " iterations, warm " << it_warm);

    Orbitals fresh;
    fresh.QMAtoms() = Water();
    fresh.setChargeAndSpin(charge, spin);
    Index it_fresh = 0;
    std::string log_fresh;
    const double e_fresh = Run(fresh, true, it_fresh, log_fresh);
    BOOST_CHECK(log_fresh.find("not usable as guess (no MOs)") !=
                std::string::npos);
    BOOST_CHECK(log_fresh.find("Starting from the orbitals of the previous") ==
                std::string::npos);
    BOOST_CHECK_SMALL(e_fresh - e_cold, 1e-7);
    // The iteration counts of the cold and the fallback run are not compared:
    // with several threads, summation order differs from run to run and can
    // change the SCF path (seen for the cation: 10 or 16 iterations).
    BOOST_TEST_MESSAGE("charge " << charge << ": fallback " << it_fresh
                                 << " iterations");
  }
  libint2::finalize();
}

// The RI integrals kept in a DFTSetupCache (QM/MM keeps them across its
// inter-region iterations) are reused only for the same basis sets and
// geometry, and give the same energy as integrals built anew.
BOOST_AUTO_TEST_CASE(setup_cache_reuses_ri_integrals) {
  libint2::initialize();
  WriteBasis321G();
  WriteDimerGuessXML("dftengine_cache.xml", "atom",
                     "<auxbasisset>3-21G.xml</auxbasisset>\n");
  votca::tools::Property prop;
  prop.LoadFromXML("dftengine_cache.xml");

  auto Run = [&](const QMMolecule& mol, DFTSetupCache* cache,
                 std::string& logtext) {
    Logger log;
    log.setReportLevel(votca::Log::error);
    DFTEngine dft;
    dft.setLogger(&log);
    dft.Initialize(prop.get("dftpackage"));
    if (cache != nullptr) {
      dft.setSetupCache(cache);
    }
    Orbitals orb;
    orb.QMAtoms() = mol;
    BOOST_REQUIRE(dft.Evaluate(orb));
    dft.ReturnSetupCache();
    std::stringstream ss;
    ss << log;
    logtext = ss.str();
    return orb.getDFTTotalEnergy();
  };
  const std::string reuse = "Reusing the RI integrals";

  const QMMolecule water = Water();
  std::string log;
  const double e_plain = Run(water, nullptr, log);

  DFTSetupCache cache;
  const double e_first = Run(water, &cache, log);
  BOOST_CHECK(log.find(reuse) == std::string::npos);
  BOOST_CHECK(cache.has_eris);
  BOOST_CHECK_SMALL(e_first - e_plain, 1e-10);

  const double e_second = Run(water, &cache, log);
  BOOST_CHECK(log.find(reuse) != std::string::npos);
  BOOST_CHECK(cache.has_eris);
  BOOST_CHECK_SMALL(e_second - e_plain, 1e-10);

  // a different geometry: the cached integrals must not be used
  QMMolecule moved = water;
  moved[0].setPos(moved[0].getPos() + Eigen::Vector3d(0.05, 0.0, 0.0));
  const double e_moved_plain = Run(moved, nullptr, log);
  const double e_moved = Run(moved, &cache, log);
  BOOST_CHECK(log.find(reuse) == std::string::npos);
  BOOST_CHECK_SMALL(e_moved - e_moved_plain, 1e-10);
  BOOST_CHECK_GT(std::abs(e_moved - e_plain), 1e-6);

  // An external Ewald potential on the grid: its AO matrix is reused for
  // the same basis, grid and potential values only.
  BasisSet basisset;
  basisset.Load("3-21G.xml");
  AOBasis aobasis;
  aobasis.Fill(basisset, water);
  auto EwaldGrid = [&](double strength) {
    Vxc_Grid grid;
    grid.GridSetup("xcoarse", water, aobasis);
    for (Index b = 0; b < grid.getBoxesSize(); ++b) {
      GridBox& box = grid[b];
      std::vector<double>& values = box.getPotentialValues();
      values.clear();
      for (const Eigen::Vector3d& r : box.getGridPoints()) {
        values.push_back(strength * (r.x() + 0.5 * r.y()));
      }
    }
    return grid;
  };
  auto RunEwald = [&](double strength, DFTSetupCache* run_cache,
                      std::string& logtext) {
    Logger elog;
    elog.setReportLevel(votca::Log::error);
    DFTEngine dft;
    dft.setLogger(&elog);
    dft.Initialize(prop.get("dftpackage"));
    dft.setEwaldgrid(EwaldGrid(strength));
    if (run_cache != nullptr) {
      dft.setSetupCache(run_cache);
    }
    Orbitals orb;
    orb.QMAtoms() = water;
    BOOST_REQUIRE(dft.Evaluate(orb));
    dft.ReturnSetupCache();
    std::stringstream ss;
    ss << elog;
    logtext = ss.str();
    return orb.getDFTTotalEnergy();
  };
  const std::string reuse_ewald = "Reusing the Ewald potential matrix";
  DFTSetupCache ecache;
  const double e_ewald_plain = RunEwald(0.01, nullptr, log);
  RunEwald(0.01, &ecache, log);
  BOOST_CHECK(log.find(reuse_ewald) == std::string::npos);
  const double e_ewald = RunEwald(0.01, &ecache, log);
  BOOST_CHECK(log.find(reuse_ewald) != std::string::npos);
  BOOST_CHECK(log.find(reuse) != std::string::npos);
  BOOST_CHECK_SMALL(e_ewald - e_ewald_plain, 1e-10);
  BOOST_CHECK_GT(std::abs(e_ewald_plain - e_plain), 1e-6);
  // different potential values: rebuilt
  const double e_ewald2_plain = RunEwald(0.02, nullptr, log);
  const double e_ewald2 = RunEwald(0.02, &ecache, log);
  BOOST_CHECK(log.find(reuse_ewald) == std::string::npos);
  BOOST_CHECK_SMALL(e_ewald2 - e_ewald2_plain, 1e-10);

  // External multipoles: the permanent part is reused as long as positions
  // and permanent moments are unchanged; induced dipoles may change.
  std::vector<std::unique_ptr<StaticSite>> sites;
  for (Index i = 0; i < 4; ++i) {
    auto site = std::make_unique<PolarSite>(
        i, "O", Eigen::Vector3d(6.0 + 1.5 * double(i), 2.0, -1.0));
    Vector9d m = Vector9d::Zero();
    m(0) = (i % 2 == 0) ? 0.4 : -0.4;
    m.segment<3>(1) = Eigen::Vector3d(0.1, -0.05, 0.02 * double(i));
    m.segment<5>(4) = 0.05 * Eigen::VectorXd::Ones(5);
    site->setMultipole(m, 2);
    site->setInduced_Dipole(Eigen::Vector3d(0.02, 0.01, -0.03));
    sites.push_back(std::move(site));
  }
  auto RunSites = [&](DFTSetupCache* run_cache, std::string& logtext) {
    Logger mlog;
    mlog.setReportLevel(votca::Log::error);
    DFTEngine dft;
    dft.setLogger(&mlog);
    dft.Initialize(prop.get("dftpackage"));
    dft.setExternalcharges(&sites);
    if (run_cache != nullptr) {
      dft.setSetupCache(run_cache);
    }
    Orbitals orb;
    orb.QMAtoms() = water;
    BOOST_REQUIRE(dft.Evaluate(orb));
    dft.ReturnSetupCache();
    std::stringstream ss;
    ss << mlog;
    logtext = ss.str();
    return orb.getDFTTotalEnergy();
  };
  const std::string reuse_mp = "Reusing the permanent multipole potential";
  DFTSetupCache mcache;
  const double e_mp_plain = RunSites(nullptr, log);
  const double e_mp_first = RunSites(&mcache, log);
  BOOST_CHECK(log.find(reuse_mp) == std::string::npos);
  BOOST_CHECK_SMALL(e_mp_first - e_mp_plain, 1e-10);
  BOOST_CHECK_GT(std::abs(e_mp_plain - e_plain), 1e-6);
  // new induced dipoles: permanent part reused, result equals a plain run
  for (auto& site : sites) {
    static_cast<PolarSite&>(*site).setInduced_Dipole(
        Eigen::Vector3d(-0.04, 0.03, 0.05));
  }
  const double e_ind_plain = RunSites(nullptr, log);
  const double e_ind = RunSites(&mcache, log);
  BOOST_CHECK(log.find(reuse_mp) != std::string::npos);
  BOOST_CHECK_SMALL(e_ind - e_ind_plain, 1e-10);
  BOOST_CHECK_GT(std::abs(e_ind_plain - e_mp_plain), 1e-7);
  // a changed permanent moment: rebuilt
  Vector9d q = sites[1]->Q();
  q(0) += 0.1;
  sites[1]->setMultipole(q, 2);
  const double e_perm_plain = RunSites(nullptr, log);
  const double e_perm = RunSites(&mcache, log);
  BOOST_CHECK(log.find(reuse_mp) == std::string::npos);
  BOOST_CHECK_SMALL(e_perm - e_perm_plain, 1e-10);
  libint2::finalize();
}

namespace {
// Water, PBE0/3-21G, 4-centre integrals, with the given second_order
// setting; returns the converged energy and the number of SCF iterations.
std::pair<double, Index> RunSecondOrder(const std::string& second_order,
                                        Index charge, Index spin,
                                        const std::string& guess) {
  libint2::initialize();
  DFTEngine dft;
  WriteBasis321G();
  Orbitals orb;
  orb.QMAtoms() = Water();
  std::ofstream xml("dftengine_second_order.xml");
  xml << "<dftpackage>\n<spin>" << spin << "</spin>\n<name>xtp</name>\n";
  xml << "<charge>" << charge << "</charge>\n";
  xml << "<functional>XC_HYB_GGA_XC_PBEH</functional>\n";
  xml << "<basisset>3-21G.xml</basisset>\n";
  xml << "<initial_guess>" << guess << "</initial_guess>\n<xtpdft>\n";
  xml << "<screening_eps>1e-9</screening_eps>\n";
  xml << "<fock_matrix_reset>5</fock_matrix_reset>\n<convergence>\n";
  xml << "<energy>1e-7</energy>\n<method>DIIS</method>\n";
  xml << "<DIIS_start>0.002</DIIS_start>\n<ADIIS_start>0.8</ADIIS_start>\n";
  xml << "<DIIS_length>20</DIIS_length>\n<levelshift>0.0</levelshift>\n";
  xml << "<levelshift_end>0.2</levelshift_end>\n";
  xml << "<max_iterations>100</max_iterations>\n<error>1e-7</error>\n";
  xml << "<DIIS_maxout>false</DIIS_maxout>\n<mixing>0.7</mixing>\n";
  xml << "<mixing_max>0.98</mixing_max>\n<mixing_end>0.8</mixing_end>\n";
  xml << "<davidson_max_iter>50</davidson_max_iter>\n";
  xml << "<second_order>" << second_order << "</second_order>\n";
  xml << "</convergence>\n<integration_grid>xcoarse</integration_grid>\n";
  xml << "</xtpdft>\n</dftpackage>\n";
  xml.close();
  votca::tools::Property prop;
  prop.LoadFromXML("dftengine_second_order.xml");
  Logger log;
  log.setReportLevel(votca::Log::warning);
  dft.setLogger(&log);
  dft.Initialize(prop.get("dftpackage"));
  orb.setChargeAndSpin(int(charge), int(spin));
  BOOST_REQUIRE(dft.Evaluate(orb));
  std::stringstream ss;
  ss << log;
  const std::string text = ss.str();
  Index iterations = 0;
  for (std::size_t pos = text.find(" Iteration "); pos != std::string::npos;
       pos = text.find(" Iteration ", pos + 1)) {
    ++iterations;
  }
  BOOST_CHECK(second_order != "always" ||
              text.find("TRAH step") != std::string::npos);
  libint2::finalize();
  return {orb.getDFTTotalEnergy(), iterations};
}
}  // namespace

BOOST_AUTO_TEST_CASE(second_order_scf_closed_shell) {
  // TRAH from the first iteration (exact closed-shell Hessian) reaches the
  // DIIS energy of dft_full, in fewer iterations.
  auto [e_diis, it_diis] = RunSecondOrder("off", 0, 1, "independent");
  auto [e_trah, it_trah] = RunSecondOrder("always", 0, 1, "independent");
  BOOST_TEST_MESSAGE("closed shell: DIIS " << it_diis << " iterations, TRAH "
                                           << it_trah);
  BOOST_CHECK_CLOSE(e_diis, -75.891017293070945, 1e-5);
  BOOST_CHECK_CLOSE(e_trah, e_diis, 1e-6);
  BOOST_CHECK_LT(it_trah, it_diis);
}

BOOST_AUTO_TEST_CASE(second_order_scf_open_shell) {
  // UKS TRAH (finite-difference Hessian products) reaches the energy of
  // dft_cation.
  auto [e_trah, it_trah] = RunSecondOrder("always", 1, 2, "huckel_dft");
  BOOST_TEST_MESSAGE("open shell: TRAH " << it_trah << " iterations");
  BOOST_CHECK_CLOSE(e_trah, -75.456593793657646, 1e-5);
}

namespace {
// Water cation, PBE0/3-21G, 4-centre integrals; with orbfile_guess the SCF
// starts from the orbitals in orb. Returns the converged energy and the log.
std::pair<double, std::string> RunCationStability(Orbitals& orb,
                                                  const std::string& stability,
                                                  bool orbfile_guess) {
  DFTEngine dft;
  // 3-21G under the name of its file, so that the orbfile guess (which
  // compares the basis name of the orbitals with the option) accepts it
  WriteBasis321G();
  {
    std::ifstream in("3-21G.xml");
    std::stringstream buf;
    buf << in.rdbuf();
    std::string text = buf.str();
    const std::string from = "name=\"3-21G\"";
    text.replace(text.find(from), from.size(), "name=\"stability-3-21G.xml\"");
    std::ofstream out("stability-3-21G.xml");
    out << text;
  }
  std::ofstream xml("dftengine_stability.xml");
  xml << "<dftpackage>\n<spin>2</spin>\n<name>xtp</name>\n";
  xml << "<charge>1</charge>\n";
  xml << "<functional>XC_HYB_GGA_XC_PBEH</functional>\n";
  xml << "<basisset>stability-3-21G.xml</basisset>\n";
  xml << "<initial_guess>" << (orbfile_guess ? "orbfile" : "huckel_dft")
      << "</initial_guess>\n<xtpdft>\n";
  xml << "<screening_eps>1e-9</screening_eps>\n";
  xml << "<fock_matrix_reset>5</fock_matrix_reset>\n";
  xml << "<stability>" << stability << "</stability>\n<convergence>\n";
  xml << "<energy>1e-8</energy>\n<method>DIIS</method>\n";
  xml << "<DIIS_start>0.002</DIIS_start>\n<ADIIS_start>0.8</ADIIS_start>\n";
  xml << "<DIIS_length>20</DIIS_length>\n<levelshift>0.0</levelshift>\n";
  xml << "<levelshift_end>0.2</levelshift_end>\n";
  xml << "<max_iterations>100</max_iterations>\n<error>1e-7</error>\n";
  xml << "<DIIS_maxout>false</DIIS_maxout>\n<mixing>0.7</mixing>\n";
  xml << "<mixing_max>0.98</mixing_max>\n<mixing_end>0.8</mixing_end>\n";
  xml << "<davidson_max_iter>50</davidson_max_iter>\n";
  xml << "<second_order>off</second_order>\n";
  xml << "</convergence>\n<integration_grid>xcoarse</integration_grid>\n";
  xml << "</xtpdft>\n</dftpackage>\n";
  xml.close();
  votca::tools::Property prop;
  prop.LoadFromXML("dftengine_stability.xml");
  Logger log;
  log.setReportLevel(votca::Log::error);
  dft.setLogger(&log);
  dft.Initialize(prop.get("dftpackage"));
  orb.setChargeAndSpin(1, 2);
  BOOST_REQUIRE(dft.Evaluate(orb));
  std::stringstream ss;
  ss << log;
  return {orb.getDFTTotalEnergy(), ss.str()};
}
}  // namespace

BOOST_AUTO_TEST_CASE(uks_stability_check_and_follow) {
  // The 2B1 ground state of H2O+ is stable. Moving the beta hole from 1b1
  // into 3a1 gives a converged 2A1 solution (DIIS keeps the symmetry),
  // which is a saddle point: check flags it, follow returns to 2B1.
  libint2::initialize();
  Orbitals orb;
  orb.QMAtoms() = Water();
  auto [e_ground, log_ground] = RunCationStability(orb, "check", false);
  BOOST_CHECK_CLOSE(e_ground, -75.456593793657646, 1e-5);
  BOOST_CHECK(log_ground.find("the solution is stable") != std::string::npos);
  BOOST_CHECK(log_ground.find("UNSTABLE") == std::string::npos);

  // beta orbitals: swap the HOMO (hole after the swap) and HOMO-1
  const Index homo_b = orb.getNumberOfBetaElectrons() - 1;
  Orbitals excited = orb;
  excited.MOs_beta().eigenvectors().col(homo_b).swap(
      excited.MOs_beta().eigenvectors().col(homo_b + 1));
  Orbitals start = excited;
  auto [e_saddle, log_saddle] = RunCationStability(excited, "check", true);
  BOOST_TEST_MESSAGE("H2O+ ground " << e_ground << " saddle " << e_saddle);
  BOOST_CHECK_GT(e_saddle, e_ground + 1e-3);
  BOOST_CHECK(log_saddle.find("UNSTABLE") != std::string::npos);

  auto [e_follow, log_follow] = RunCationStability(start, "follow", true);
  BOOST_CHECK(log_follow.find("following the instability") !=
              std::string::npos);
  BOOST_CHECK_CLOSE(e_follow, e_ground, 1e-6);
  libint2::finalize();
}

BOOST_AUTO_TEST_SUITE_END()
