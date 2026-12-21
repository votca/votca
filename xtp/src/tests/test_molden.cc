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

#define BOOST_TEST_MODULE moldenreader_test

// Third party includes
#include <boost/test/unit_test.hpp>
#include <fstream>
#include <iterator>
#include <sstream>
#include <vector>

// VOTCA includes
#include <votca/tools/eigenio_matrixmarket.h>
#include <votca/tools/filesystem.h>

// Local VOTCA includes
#include "votca/xtp/logger.h"
#include "votca/xtp/molden.h"
#include "votca/xtp/orbitals.h"

using namespace votca::xtp;
using namespace votca;
using namespace std;

BOOST_AUTO_TEST_SUITE(molden_test)

BOOST_AUTO_TEST_CASE(moldenreader_test) {
  libint2::initialize();
  Eigen::MatrixXd coeffs_ref = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/molden/orbitalsMOs_ref.mm");

  Orbitals orbitals_ref;
  orbitals_ref.QMAtoms().LoadFromFile(std::string(XTP_TEST_DATA_FOLDER) +
                                      "/molden/benzene.xyz");

  Logger log;
  Molden molden(log);
  molden.setBasissetInfo(
      std::string(XTP_TEST_DATA_FOLDER) + "/molden/def2-tzvp.xml",
      std::string(XTP_TEST_DATA_FOLDER) + "/molden/aux-def2-tzvp.xml");
  molden.setConvention(MoldenConvention::orca);  // written by ORCA
  Orbitals orbitals;
  molden.parseMoldenFile(
      std::string(XTP_TEST_DATA_FOLDER) + "/molden/benzene.molden.input",
      orbitals);

  // Check if eigenvalues are equal
  orbitals_ref.MOs().eigenvalues() =
      votca::tools::EigenIO_MatrixMarket::ReadMatrix(
          std::string(XTP_TEST_DATA_FOLDER) +
          "/molden/orbitals_eigenvalues.mm");

  BOOST_CHECK(orbitals.MOs().eigenvalues().isApprox(
      orbitals_ref.MOs().eigenvalues(), 1e-4));

  // Check if MO's are read correctly
  BOOST_CHECK(orbitals.MOs().eigenvectors().isApprox(coeffs_ref, 1e-4));

  // Check if atoms are read correctly
  BOOST_CHECK(orbitals.QMAtoms().size() == orbitals_ref.QMAtoms().size());
  for (int i = 0; i < orbitals.QMAtoms().size(); i++) {
    BOOST_CHECK(orbitals.QMAtoms()[i].getPos().isApprox(
        orbitals_ref.QMAtoms()[i].getPos(), 1e-3));
  }

  libint2::finalize();
}

BOOST_AUTO_TEST_CASE(moldenwriter_test) {
  libint2::initialize();
  // Setup orbitals object
  Orbitals orbitals_ref;
  orbitals_ref.QMAtoms().LoadFromFile(std::string(XTP_TEST_DATA_FOLDER) +
                                      "/molden/benzene.xyz");
  orbitals_ref.setNumberOfOccupiedLevels(21);
  orbitals_ref.MOs().eigenvectors() =
      votca::tools::EigenIO_MatrixMarket::ReadMatrix(
          std::string(XTP_TEST_DATA_FOLDER) + "/molden/orbitalsMOs_ref.mm");
  orbitals_ref.MOs().eigenvalues() =
      votca::tools::EigenIO_MatrixMarket::ReadMatrix(
          std::string(XTP_TEST_DATA_FOLDER) +
          "/molden/orbitals_eigenvalues.mm");
  orbitals_ref.SetupDftBasis(std::string(XTP_TEST_DATA_FOLDER) +
                             "/molden/def2-tzvp.xml");
  orbitals_ref.SetupAuxBasis(std::string(XTP_TEST_DATA_FOLDER) +
                             "/molden/aux-def2-tzvp.xml");

  // write orbitals object to molden file
  Logger log;
  Molden molden(log);
  molden.WriteFile("moldenFile.molden", orbitals_ref);

  // read in written molden file
  molden.setBasissetInfo(
      std::string(XTP_TEST_DATA_FOLDER) + "/molden/def2-tzvp.xml",
      std::string(XTP_TEST_DATA_FOLDER) + "/molden/aux-def2-tzvp.xml");
  Orbitals orbitals;
  molden.parseMoldenFile("moldenFile.molden", orbitals);

  Eigen::MatrixXd coeffs_ref = votca::tools::EigenIO_MatrixMarket::ReadMatrix(
      std::string(XTP_TEST_DATA_FOLDER) + "/molden/orbitalsMOs_ref.mm");

  // Check if MO's are equal
  bool mos_equal = coeffs_ref.isApprox(orbitals.MOs().eigenvectors(), 1e-5);
  BOOST_CHECK(mos_equal);

  if (!mos_equal) {
    std::cout << "ref" << std::endl;
    std::cout << coeffs_ref << std::endl;

    std::cout << "results" << std::endl;
    std::cout << orbitals.MOs().eigenvectors() << std::endl;
  }

  // Check if atoms are equal
  BOOST_CHECK(orbitals.QMAtoms().size() == orbitals_ref.QMAtoms().size());
  for (int i = 0; i < orbitals.QMAtoms().size(); i++) {
    BOOST_CHECK(orbitals.QMAtoms()[i].getPos().isApprox(
        orbitals_ref.QMAtoms()[i].getPos(), 1e-3));
  }

  libint2::finalize();
}

BOOST_AUTO_TEST_CASE(moldenwriter_unrestricted_test) {
  libint2::initialize();
  Orbitals orbitals_ref;
  orbitals_ref.QMAtoms().LoadFromFile(std::string(XTP_TEST_DATA_FOLDER) +
                                      "/molden/benzene.xyz");
  orbitals_ref.MOs().eigenvectors() =
      votca::tools::EigenIO_MatrixMarket::ReadMatrix(
          std::string(XTP_TEST_DATA_FOLDER) + "/molden/orbitalsMOs_ref.mm");
  orbitals_ref.MOs().eigenvalues() =
      votca::tools::EigenIO_MatrixMarket::ReadMatrix(
          std::string(XTP_TEST_DATA_FOLDER) +
          "/molden/orbitals_eigenvalues.mm");
  // a cation-like UKS set: beta = alpha with two orbitals swapped
  orbitals_ref.MOs_beta() = orbitals_ref.MOs();
  orbitals_ref.MOs_beta().eigenvectors().col(20).swap(
      orbitals_ref.MOs_beta().eigenvectors().col(21));
  orbitals_ref.MOs_beta().eigenvalues()(20) += 0.01;
  orbitals_ref.setNumberOfAlphaElectrons(21);
  orbitals_ref.setNumberOfBetaElectrons(20);
  orbitals_ref.SetupDftBasis(std::string(XTP_TEST_DATA_FOLDER) +
                             "/molden/def2-tzvp.xml");

  Logger log;
  Molden molden(log);
  molden.WriteFile("moldenFile_uks.molden", orbitals_ref);

  // the file has both spin blocks with single occupations
  std::ifstream in("moldenFile_uks.molden");
  std::string text((std::istreambuf_iterator<char>(in)),
                   std::istreambuf_iterator<char>());
  BOOST_CHECK(text.find("Spin= Beta") != std::string::npos);
  BOOST_CHECK(text.find("Occup= 2") == std::string::npos);

  molden.setBasissetInfo(
      std::string(XTP_TEST_DATA_FOLDER) + "/molden/def2-tzvp.xml",
      std::string(XTP_TEST_DATA_FOLDER) + "/molden/aux-def2-tzvp.xml");
  Orbitals orbitals;
  orbitals.setChargeAndSpin(1, 2);  // the reader needs to know it is open shell
  molden.parseMoldenFile("moldenFile_uks.molden", orbitals);
  BOOST_CHECK(orbitals_ref.MOs().eigenvectors().isApprox(
      orbitals.MOs().eigenvectors(), 1e-5));
  BOOST_CHECK(orbitals_ref.MOs_beta().eigenvectors().isApprox(
      orbitals.MOs_beta().eigenvectors(), 1e-5));
  BOOST_CHECK_CLOSE(orbitals.Occupations().col(0).sum(), 21.0, 1e-10);
  BOOST_CHECK_CLOSE(orbitals.Occupations().col(1).sum(), 20.0, 1e-10);
  libint2::finalize();
}

namespace {
std::string LogText(Logger& log) {
  std::stringstream ss;
  ss << log;
  return ss.str();
}
// MO coefficient values of a molden file, in file order
std::vector<double> MoldenCoefficients(const std::string& file) {
  std::ifstream in(file);
  std::string line;
  bool in_mo = false;
  std::vector<double> c;
  while (std::getline(in, line)) {
    std::istringstream is(line);
    std::string first;
    is >> first;
    if (first == "[MO]") {
      in_mo = true;
      continue;
    }
    if (!in_mo || first.empty() || first.find('=') != std::string::npos) {
      continue;
    }
    double v;
    if (is >> v) {
      c.push_back(v);
    }
  }
  return c;
}
const std::string kFG = std::string(XTP_TEST_DATA_FOLDER) + "/molden/fg_test";
}  // namespace

// fg_test_pyscf.molden: three H atoms with one s, p, d, f and g shell each
// (fg_test_basis.xml), 75 random orthonormal MOs, written by PySCF 2.15
// (molden.header + orbital_coeff), i.e. in the standard sign convention
BOOST_AUTO_TEST_CASE(molden_standard_convention_external) {
  libint2::initialize();
  Logger log;
  Molden molden(log);
  molden.setBasissetInfo(kFG + "_basis.xml");
  molden.setConvention(MoldenConvention::standard);
  Orbitals orb;
  molden.parseMoldenFile(kFG + "_pyscf.molden", orb);
  const std::string text = LogText(log);
  BOOST_CHECK(text.find("MOs read in the standard sign convention") !=
              std::string::npos);
  BOOST_CHECK(text.find("WARNING") == std::string::npos);
  std::ifstream ein(kFG + "_energies.txt");
  for (Index i = 0; i < orb.MOs().eigenvalues().size(); ++i) {
    double e;
    ein >> e;
    BOOST_CHECK_SMALL(orb.MOs().eigenvalues()(i) - e, 1e-8);  // printed digits
  }
  // written back in the standard convention: the same coefficients as PySCF
  molden.WriteFile("fg_test_votca.molden", orb);
  const std::vector<double> a = MoldenCoefficients(kFG + "_pyscf.molden");
  const std::vector<double> b = MoldenCoefficients("fg_test_votca.molden");
  BOOST_REQUIRE_EQUAL(a.size(), b.size());
  double maxdiff = 0.0;
  for (std::size_t k = 0; k < a.size(); ++k) {
    maxdiff = std::max(maxdiff, std::abs(a[k] - b[k]));
  }
  BOOST_CHECK_SMALL(maxdiff, 1e-10);
  libint2::finalize();
}

BOOST_AUTO_TEST_CASE(molden_convention_detected) {
  // the PySCF file read assuming ORCA's convention: the MOs are not
  // orthonormal, the reader switches to standard (with a warning) and gets
  // the same orbitals
  libint2::initialize();
  Logger log0;
  Molden ref(log0);
  ref.setBasissetInfo(kFG + "_basis.xml");
  Orbitals orb0;
  ref.parseMoldenFile(kFG + "_pyscf.molden", orb0);

  Logger log;
  Molden molden(log);
  molden.setBasissetInfo(kFG + "_basis.xml");
  molden.setConvention(MoldenConvention::orca);
  Orbitals orb;
  molden.parseMoldenFile(kFG + "_pyscf.molden", orb);
  const std::string text = LogText(log);
  BOOST_CHECK(text.find("WARNING") != std::string::npos);
  BOOST_CHECK(text.find("MOs read in the standard sign convention") !=
              std::string::npos);
  BOOST_CHECK(
      orb.MOs().eigenvectors().isApprox(orb0.MOs().eigenvectors(), 1e-12));
  libint2::finalize();
}

BOOST_AUTO_TEST_CASE(molden_roundtrip_conventions) {
  // write in each convention and read back with the other one configured:
  // the title of the file decides, no warning, same orbitals. Then the
  // same without the convention in the title: detected by orthonormality.
  libint2::initialize();
  Logger log0;
  Molden ref(log0);
  ref.setBasissetInfo(kFG + "_basis.xml");
  Orbitals orb0;
  ref.parseMoldenFile(kFG + "_pyscf.molden", orb0);
  for (MoldenConvention c :
       {MoldenConvention::standard, MoldenConvention::orca}) {
    const MoldenConvention other = (c == MoldenConvention::standard)
                                       ? MoldenConvention::orca
                                       : MoldenConvention::standard;
    Logger logw;
    Molden writer(logw);
    writer.setConvention(c);
    const std::string file = "fg_roundtrip_" + Molden::ToString(c) + ".molden";
    writer.WriteFile(file, orb0);

    Logger logr;
    Molden reader(logr);
    reader.setBasissetInfo(kFG + "_basis.xml");
    reader.setConvention(other);
    Orbitals orb;
    reader.parseMoldenFile(file, orb);
    const std::string text = LogText(logr);
    BOOST_CHECK(text.find("WARNING") == std::string::npos);
    BOOST_CHECK(text.find("MOs read in the " + Molden::ToString(c)) !=
                std::string::npos);
    BOOST_CHECK(
        orb.MOs().eigenvectors().isApprox(orb0.MOs().eigenvectors(), 1e-10));

    // without the convention in the title (as from another program)
    std::ifstream in(file);
    std::string all((std::istreambuf_iterator<char>(in)),
                    std::istreambuf_iterator<char>());
    const std::size_t pos = all.find(" (sign convention");
    BOOST_REQUIRE(pos != std::string::npos);
    all.erase(pos, all.find('\n', pos) - pos);
    const std::string file2 = "fg_notitle_" + Molden::ToString(c) + ".molden";
    std::ofstream(file2) << all;
    Logger logn;
    Molden reader2(logn);
    reader2.setBasissetInfo(kFG + "_basis.xml");
    reader2.setConvention(other);
    Orbitals orb2;
    reader2.parseMoldenFile(file2, orb2);
    const std::string text2 = LogText(logn);
    BOOST_CHECK(text2.find("WARNING") != std::string::npos);
    BOOST_CHECK(
        orb2.MOs().eigenvectors().isApprox(orb0.MOs().eigenvectors(), 1e-10));
  }
  libint2::finalize();
}

BOOST_AUTO_TEST_CASE(molden_wrong_basis_fails) {
  // the f/g file read with a basis that does not match: no convention
  // makes the MOs orthonormal, reading fails
  libint2::initialize();
  std::ifstream in(kFG + "_basis.xml");
  std::string text((std::istreambuf_iterator<char>(in)),
                   std::istreambuf_iterator<char>());
  const std::string from = "decay=\"7.000000e-01\"";
  text.replace(text.find(from), from.size(), "decay=\"2.000000e+00\"");
  std::ofstream("fg_wrong_basis.xml") << text;
  Logger log;
  Molden molden(log);
  molden.setBasissetInfo("fg_wrong_basis.xml");
  Orbitals orb;
  BOOST_CHECK_THROW(molden.parseMoldenFile(kFG + "_pyscf.molden", orb),
                    std::runtime_error);
  libint2::finalize();
}
}