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
#define BOOST_TEST_MAIN

#define BOOST_TEST_MODULE corelevels_test

// Third party includes
#include <boost/test/unit_test.hpp>

// Local VOTCA includes
#include "votca/xtp/ecpbasisset.h"
#include "votca/xtp/gwbse.h"
#include "votca/xtp/orbitals.h"

using namespace votca::xtp;
using votca::Index;

BOOST_AUTO_TEST_SUITE(corelevels_test)

BOOST_AUTO_TEST_CASE(all_electron) {
  CoreLevelCounter counter("");
  BOOST_CHECK_EQUAL(counter.CoreElectrons("H"), 0);
  BOOST_CHECK_EQUAL(counter.CoreElectrons("C"), 2);
  BOOST_CHECK_EQUAL(counter.CoreElectrons("Cl"), 10);
  BOOST_CHECK_EQUAL(counter.CoreElectrons("Ti"), 10);
  BOOST_CHECK_EQUAL(counter.CoreElectrons("Cu"), 10);
  BOOST_CHECK_EQUAL(counter.CoreElectrons("Br"), 28);
  BOOST_CHECK_EQUAL(counter.CoreElectrons("Rb"), 36);
  BOOST_CHECK_EQUAL(counter.CoreElectrons("Ag"), 28);
  BOOST_CHECK_EQUAL(counter.CoreElectrons("I"), 36);
  BOOST_CHECK_EQUAL(counter.CoreElectrons("Xe"), 36);
}

BOOST_AUTO_TEST_CASE(def2_ecp) {
  // def2-ecp replaces 28 electrons of Rb, Ag, I and Xe
  CoreLevelCounter counter("def2-ecp");
  BOOST_CHECK_EQUAL(counter.CoreElectrons("C"), 2);
  BOOST_CHECK_EQUAL(counter.CoreElectrons("Ti"), 10);
  BOOST_CHECK_EQUAL(counter.CoreElectrons("Rb"), 8);
  BOOST_CHECK_EQUAL(counter.CoreElectrons("Ag"), 0);
  BOOST_CHECK_EQUAL(counter.CoreElectrons("I"), 8);
  BOOST_CHECK_EQUAL(counter.CoreElectrons("Xe"), 8);
}

BOOST_AUTO_TEST_CASE(gwbse_count) {
  // CH3I: with the ECP, iodine keeps 4s4p (4 levels) frozen and carbon its
  // 1s; before, any ECP switched the frozen core off for all atoms
  Orbitals orb;
  orb.QMAtoms().push_back(QMAtom(0, "C", Eigen::Vector3d::Zero()));
  orb.QMAtoms().push_back(QMAtom(1, "I", Eigen::Vector3d(4.0, 0, 0)));
  for (Index i = 0; i < 3; i++) {
    orb.QMAtoms().push_back(
        QMAtom(2 + i, "H", Eigen::Vector3d(-1.0, double(i), 0.0)));
  }
  BOOST_CHECK_EQUAL(GWBSE::CountCoreLevels(orb), 1 + 18);
  orb.setECPName("def2-ecp");
  BOOST_CHECK_EQUAL(GWBSE::CountCoreLevels(orb), 1 + 4);
}

BOOST_AUTO_TEST_CASE(missing_element) {
  CoreLevelCounter counter("def2-ecp");
  BOOST_CHECK_THROW(counter.CoreElectrons("U"), std::runtime_error);
}

BOOST_AUTO_TEST_SUITE_END()
