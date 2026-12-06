/*
 *            Copyright 2009-2020 The VOTCA Development Team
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

// Standard includes
#include <algorithm>
#include <cmath>

// Local VOTCA includes
#include "votca/xtp/sigma_dump.h"

namespace votca {
namespace xtp {

SigmaDumpGrid MakeSigmaDumpGrid(double mu, double eta, Index imag_points,
                                double imag_scale, double spectral_min,
                                double spectral_max, double binwidth) {
  SigmaDumpGrid g;
  g.mu = mu;
  g.eta2 = eta * eta;
  // Gauss-Legendre nodes on (-1, 1) (Golub-Welsch), mapped to (0, inf):
  // nu = s (1+x)/(1-x)
  const Index nimag = imag_points;
  g.nu = Eigen::VectorXd::Zero(nimag);
  g.nu_weights = Eigen::VectorXd::Zero(nimag);
  if (nimag > 0) {
    Eigen::MatrixXd J = Eigen::MatrixXd::Zero(nimag, nimag);
    for (Index k = 1; k < nimag; k++) {
      const double kd = double(k);
      J(k, k - 1) = J(k - 1, k) = kd / std::sqrt(4.0 * kd * kd - 1.0);
    }
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(J);
    for (Index k = 0; k < nimag; k++) {
      const double x = es.eigenvalues()(k);
      const double w = 2.0 * std::pow(es.eigenvectors()(0, k), 2);
      g.nu(k) = imag_scale * (1.0 + x) / (1.0 - x);
      g.nu_weights(k) = w * imag_scale * 2.0 / ((1.0 - x) * (1.0 - x));
    }
  }
  g.spectral_min = spectral_min;
  g.binwidth = binwidth;
  g.nbins = std::max<Index>(
      1, Index(std::round((spectral_max - spectral_min) / binwidth)));
  g.bin_edges.resize(g.nbins + 1);
  for (Index b = 0; b <= g.nbins; b++) {
    g.bin_edges(b) = spectral_min + double(b) * binwidth;
  }
  return g;
}

}  // namespace xtp
}  // namespace votca
