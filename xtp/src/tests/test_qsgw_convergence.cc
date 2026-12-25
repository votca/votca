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

#define BOOST_TEST_MODULE qsgw_convergence_test

// Third party includes
#include <boost/test/unit_test.hpp>

// Local VOTCA includes
#include "votca/xtp/qsgw_convergence.h"

using namespace votca::xtp;

BOOST_AUTO_TEST_SUITE(qsgw_convergence_test)

// Delta of Kaplan et al.: 1/N^2 sum |G_nn(0) - G_nn^old(0)|, a level
// weighted by about 1/e^2: the same change counts far less for a deep level
BOOST_AUTO_TEST_CASE(greens_function_change) {
  Eigen::VectorXd e(4);
  e << -20.0, -0.5, 0.1, 5.0;
  const double eta = 1e-3;
  BOOST_CHECK_EQUAL(QSGWGreensFunctionChange(e, e, 2, eta), 0.0);

  // HOMO by 1 mHa: about 1e-3 / 0.25 / 16
  Eigen::VectorXd e1 = e;
  e1(1) += 1e-3;
  const double d_homo = QSGWGreensFunctionChange(e1, e, 2, eta);
  BOOST_CHECK_CLOSE(d_homo, 1e-3 / (0.5 * 0.499) / 16.0, 1e-3);

  // core by the same amount: 1600 times less
  Eigen::VectorXd e2 = e;
  e2(0) += 1e-3;
  const double d_core = QSGWGreensFunctionChange(e2, e, 2, eta);
  BOOST_CHECK_CLOSE(d_core, 1e-3 / (20.0 * 19.999) / 16.0, 1e-3);
  BOOST_CHECK_GT(d_homo / d_core, 1000.0);

  // exact form with the broadening, occupied and virtual
  Eigen::VectorXd e3 = e;
  e3(2) = 0.2;
  const std::complex<double> g_new(-0.2, eta);
  const std::complex<double> g_old(-0.1, eta);
  BOOST_CHECK_CLOSE(QSGWGreensFunctionChange(e3, e, 2, eta),
                    std::abs(1.0 / g_new - 1.0 / g_old) / 16.0, 1e-10);
}

BOOST_AUTO_TEST_SUITE_END()
