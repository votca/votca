/*
 * Copyright 2009-2026 The VOTCA Development Team (http://www.votca.org)
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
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

#define BOOST_TEST_MODULE srg_pairs_test

// Standard includes
#include <algorithm>
#include <cmath>
#include <random>
#include <vector>

// Third party includes
#include <boost/test/unit_test.hpp>

// Local private VOTCA includes
#include "../libxtp/gwbse/srg_pairs.h"

using namespace votca::xtp;
using votca::Index;

namespace {

struct Poles {
  Eigen::VectorXd w, z, c;
  Eigen::MatrixXd R;
  // levels between -20 and 25 Ha, npoles poles around them, residues such
  // that sum_i |R_ip R_iq| is of the order of 1
  Poles(Index npoles, unsigned seed) {
    std::mt19937 gen(seed);
    std::uniform_real_distribution<double> flat(0., 1.);
    std::normal_distribution<double> normal(0., 1. / std::sqrt(double(npoles)));
    w.resize(24);
    w << -20., -19.9, -1.2, -0.8, -0.55, -0.5, -0.45, -0.3, -0.05, 0., 0.02,
        0.02, 0.1, 0.4, 0.7, 1.1, 1.5, 2.3, 3.7, 5., 5.01, 9., 14., 25.;
    std::vector<double> x;
    for (Index i = 0; i < npoles; ++i) {
      const double u = flat(gen);
      // half of the poles close to the frontier levels, some degenerate, one
      // on a level
      x.push_back(i % 2 == 0 ? 4. * u - 2. : 90. * u - 45.);
      if (i % 50 < 7) x.back() = 0.123456;
    }
    x[0] = w(5);
    std::sort(x.begin(), x.end());
    z = Eigen::Map<Eigen::VectorXd>(x.data(), npoles);
    c = Eigen::VectorXd::NullaryExpr(npoles, [&]() { return 0.5 + flat(gen); });
    R = Eigen::MatrixXd::NullaryExpr(npoles, w.size(),
                                     [&]() { return normal(gen); });
  }
  // the bound of the interpolation error, plus rounding
  Eigen::MatrixXd Bound(double s) const {
    const Eigen::MatrixXd a = R.cwiseAbs();
    return ((2e-9 * std::sqrt(2. * s)) * a.transpose() * c.asDiagonal() * a)
               .array() +
           1e-12 * std::sqrt(2. * s);
  }
  Eigen::MatrixXd Direct(double s) const {
    Eigen::MatrixXd T = Eigen::MatrixXd::Zero(w.size(), w.size());
    for (Index p = 0; p < w.size(); ++p) {
      for (Index q = 0; q < w.size(); ++q) {
        for (Index i = 0; i < z.size(); ++i) {
          const double a = w(p) - z(i);
          const double b = w(q) - z(i);
          const double D = a * a + b * b;
          const double f = s * D < 1e-12 ? s : -std::expm1(-s * D) / D;
          T(p, q) += c(i) * R(i, p) * R(i, q) * (a + b) * f;
        }
      }
    }
    return T;
  }
  Eigen::MatrixXd Fast(double s, Index chunk, const std::vector<char>& active,
                       Eigen::MatrixXd result) const {
    SRGPairs pairs(w, s, active);
    for (Index i = 0; i < z.size(); i += chunk) {
      const Index n = std::min(chunk, z.size() - i);
      Eigen::MatrixXd rows(n, pairs.size());
      for (Index k = 0; k < pairs.size(); ++k) {
        rows.col(k) = R.col(pairs.Level(k)).segment(i, n);
      }
      pairs.Add(z.segment(i, n), c.segment(i, n), rows);
    }
    pairs.Write(1., result);
    return result;
  }
};

}  // namespace

BOOST_AUTO_TEST_SUITE(srg_pairs_test)

BOOST_AUTO_TEST_CASE(matches_direct_sums) {
  // few poles per interval (exact sums) up to many (interpolation)
  for (Index npoles : {20, 1500, 40000}) {
    const Poles poles(npoles, 7);
    const Eigen::MatrixXd start =
        Eigen::MatrixXd::Constant(poles.w.size(), poles.w.size(), 99.);
    for (double s : {1., 100., 500., 1e6}) {
      const Eigen::MatrixXd ref = poles.Direct(s);
      for (Index chunk : {npoles, Index(3333)}) {
        const Eigen::MatrixXd T = poles.Fast(s, chunk, {}, start);
        const double dev = (T - ref).cwiseAbs().maxCoeff();
        BOOST_TEST_MESSAGE("poles " << npoles << " s " << s << " chunk "
                                    << chunk << " max dev " << dev);
        BOOST_CHECK_LE(
            (T - ref).cwiseAbs().cwiseQuotient(poles.Bound(s)).maxCoeff(), 1.);
        BOOST_CHECK((T - T.transpose()).norm() == 0.);
      }
    }
  }
}

BOOST_AUTO_TEST_CASE(partial_update) {
  const Poles poles(5000, 3);
  const Index n = poles.w.size();
  const Eigen::MatrixXd ref = poles.Direct(100.);
  const Eigen::MatrixXd bound = poles.Bound(100.);
  std::vector<char> active(n, 0);
  const Eigen::MatrixXd start = Eigen::MatrixXd::Constant(n, n, 99.);
  BOOST_CHECK(poles.Fast(100., 5000, active, start) == start);
  active[2] = active[11] = active[23] = 1;
  const Eigen::MatrixXd T = poles.Fast(100., 5000, active, start);
  for (Index p = 0; p < n; ++p) {
    for (Index q = 0; q < n; ++q) {
      if (active[p] || active[q]) {
        BOOST_CHECK_LE(std::abs(T(p, q) - ref(p, q)), bound(p, q));
      } else {
        BOOST_CHECK_EQUAL(T(p, q), 99.);
      }
    }
  }
}

BOOST_AUTO_TEST_SUITE_END()
