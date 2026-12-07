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

#pragma once
#ifndef VOTCA_XTP_SIGMA_DUMP_H
#define VOTCA_XTP_SIGMA_DUMP_H

// Standard includes
#include <cmath>

// Local VOTCA includes
#include "eigen.h"
#include "exact_pole_sums.h"

namespace votca {
namespace xtp {

/// Grids of the self-energy dump (GW::DumpSigma, GW_UKS::DumpSigma)
struct SigmaDumpGrid {
  double mu = 0.0;     // reference of the imaginary axis mu + i nu
  Eigen::VectorXd nu;  // Gauss-Legendre points mapped to (0, inf)
  Eigen::VectorXd nu_weights;
  double spectral_min = 0.0;
  double binwidth = 0.0;
  Index nbins = 1;
  Eigen::VectorXd bin_edges;
  double eta2 = 0.0;  // broadening of the QP solver, squared
};

/// imag_points Gauss-Legendre nodes on (-1, 1) (Golub-Welsch) mapped to
/// nu = scale (1+x)/(1-x), the pole histogram bins, and mu, eta
SigmaDumpGrid MakeSigmaDumpGrid(double mu, double eta, Index imag_points,
                                double imag_scale, double spectral_min,
                                double spectral_max, double binwidth);

/// Per-level dump data of one spin channel
struct SigmaDumpLevels {
  Eigen::VectorXd sigma_check, dsigma, d2sigma, sigma_dft;
  Eigen::MatrixXf spectral;
  Eigen::VectorXd weight_below, weight_above, weight_total, first_moment;
  Eigen::MatrixXd imag_re, imag_im;
};

/// From the pole form of an evaluator (Sigma_base or Sigma_base_UKS):
/// Sigma_c and its second derivative at the QP solution from the pole sum,
/// dSigma_c/dw there and Sigma_c at the DFT energy from the evaluator, and
/// for the first nspec levels the binned pole spectrum and Sigma_c on the
/// imaginary axis.
template <class Sigma>
SigmaDumpLevels ComputeSigmaDumpLevels(const Sigma& sigma,
                                       const Eigen::VectorXd& qp_solution,
                                       const Eigen::VectorXd& e_dft,
                                       Index nspec, const SigmaDumpGrid& g) {
  const Index qptotal = qp_solution.size();
  const Index nimag = g.nu.size();
  const Index nbins = g.nbins;
  SigmaDumpLevels d;
  d.sigma_check = Eigen::VectorXd::Zero(qptotal);
  d.dsigma = Eigen::VectorXd::Zero(qptotal);
  d.d2sigma = Eigen::VectorXd::Zero(qptotal);
  d.sigma_dft = Eigen::VectorXd::Zero(qptotal);
  d.spectral = Eigen::MatrixXf::Zero(nspec, nbins);
  d.weight_below = Eigen::VectorXd::Zero(nspec);
  d.weight_above = Eigen::VectorXd::Zero(nspec);
  d.weight_total = Eigen::VectorXd::Zero(nspec);
  d.first_moment = Eigen::VectorXd::Zero(nspec);
  d.imag_re = Eigen::MatrixXd::Zero(nspec, nimag);
  d.imag_im = Eigen::MatrixXd::Zero(nspec, nimag);
#pragma omp parallel for schedule(dynamic)
  for (Index n = 0; n < qptotal; n++) {
    const auto pf = sigma.PoleForm(n);
    const ExactPoles& poles = pf.poles;
    const Index B = poles.nlevels();
    const double eqp = qp_solution(n);
    const bool spec = (n < nspec);
    double s_qp = 0.0, d2 = 0.0, wsum = 0.0, m1 = 0.0, below = 0.0, above = 0.0;
    Eigen::VectorXd hist = Eigen::VectorXd::Zero(spec ? nbins : 0);
    Eigen::ArrayXd re = Eigen::ArrayXd::Zero(spec ? nimag : 0);
    Eigen::ArrayXd im = Eigen::ArrayXd::Zero(spec ? nimag : 0);
    // work arrays of the level, allocated once (per-mode temporaries
    // serialise the threads in malloc on macOS)
    Eigen::ArrayXd z(B), a(B), x(B), x2(B), den(B), xm(B), xm2(B), ad(B);
    for (Index s = 0; s < poles.nmodes(); ++s) {
      const double c =
          pf.prefactor * (pf.mode_factors ? pf.mode_factors[s] : 1.0);
      if (c == 0.0) {
        continue;
      }
      const double omega = poles.omegas(s);
      const double* r = pf.residues + B * s;
      for (Index m = 0; m < B; ++m) {
        z(m) = poles.energies(m) + ((m < poles.n_occ) ? -omega : omega);
        a(m) = c * r[m] * r[m];
      }
      // real axis at the QP solution, same broadening as the QP solver
      x = eqp - z;
      x2 = x.square();
      den = x2 + g.eta2;
      s_qp += (a * x / den).sum();
      d2 += (a * 2.0 * x * (x2 - 3.0 * g.eta2) / (den.square() * den)).sum();
      if (!spec) {
        continue;
      }
      wsum += a.sum();
      m1 += (a * z).sum();
      for (Index m = 0; m < B; ++m) {
        const double b = std::floor((z(m) - g.spectral_min) / g.binwidth);
        if (b < 0) {
          below += a(m);
        } else if (b >= double(nbins)) {
          above += a(m);
        } else {
          hist(Index(b)) += a(m);
        }
      }
      // imaginary axis mu + i nu: sum_p a_p / (mu + i nu - z_p)
      xm = g.mu - z;
      xm2 = xm.square();
      for (Index k = 0; k < nimag; k++) {
        ad = a / (xm2 + g.nu(k) * g.nu(k));
        re(k) += (ad * xm).sum();
        im(k) -= g.nu(k) * ad.sum();
      }
    }
    d.sigma_check(n) = s_qp;
    d.d2sigma(n) = d2;
    d.dsigma(n) = sigma.CalcCorrelationDiagElementDerivative(n, eqp);
    d.sigma_dft(n) = sigma.CalcCorrelationDiagElement(n, e_dft(n));
    if (spec) {
      d.spectral.row(n) = hist.transpose().cast<float>();
      d.weight_below(n) = below;
      d.weight_above(n) = above;
      d.weight_total(n) = wsum;
      d.first_moment(n) = m1;
      d.imag_re.row(n) = re.matrix().transpose();
      d.imag_im.row(n) = im.matrix().transpose();
    }
  }
  return d;
}

}  // namespace xtp
}  // namespace votca

#endif  // VOTCA_XTP_SIGMA_DUMP_H
