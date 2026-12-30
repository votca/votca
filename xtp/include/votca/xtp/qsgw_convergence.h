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

#pragma once
#ifndef VOTCA_XTP_QSGW_CONVERGENCE_H
#define VOTCA_XTP_QSGW_CONVERGENCE_H

// Standard includes
#include <complex>

// Local VOTCA includes
#include "eigen.h"

namespace votca {
namespace xtp {

/**
 * \brief Change of the QSGW Green's function at E = 0 between two iterations,
 * the convergence measure of Kaplan et al., JCTC 12, 2528 (2016), eq 20:
 *
 *   Delta = 1/N^2 sum_n |G_nn(0) - G_nn^old(0)|,
 *   G_nn(0) = 1 / (-e_n + i eta sgn(e_n - mu)),
 *
 * in the QP eigenbasis (G diagonal), N levels. A level contributes about
 * |de_n| / e_n^2 / N^2: the frontier levels dominate, core levels and high
 * virtuals hardly count. The first nocc levels are occupied.
 */
inline double QSGWGreensFunctionChange(const Eigen::VectorXd& e_new,
                                       const Eigen::VectorXd& e_old, Index nocc,
                                       double eta) {
  const Index n = e_new.size();
  if (n == 0 || e_old.size() != n) {
    return 0.0;
  }
  double sum = 0.0;
  for (Index i = 0; i < n; ++i) {
    const double s = (i < nocc) ? -1.0 : 1.0;
    const std::complex<double> g_new(-e_new(i), s * eta);
    const std::complex<double> g_old(-e_old(i), s * eta);
    sum += std::abs(1.0 / g_new - 1.0 / g_old);
  }
  return sum / (double(n) * double(n));
}

}  // namespace xtp
}  // namespace votca

#endif  // VOTCA_XTP_QSGW_CONVERGENCE_H
