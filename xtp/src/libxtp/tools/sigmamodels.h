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
#ifndef VOTCA_XTP_SIGMAMODELS_H
#define VOTCA_XTP_SIGMAMODELS_H

// Standard includes
#include <string>
#include <vector>

// Local VOTCA includes
#include "votca/xtp/logger.h"
#include "votca/xtp/qmtool.h"

namespace votca {
namespace xtp {

/**
 * \brief Diagonal correlation self-energy of a finished RKS G0W0/evGW run in
 * several models of the screened interaction W.
 *
 * Reads the orb file and the gw.sigma_dump file of the run, rebuilds the
 * three-centre integrals and the RPA with the energies W was built with
 * (w_energies of the dump) and evaluates Sigma_c,nn(w) with the energies in
 * G of the last QP solve (g_energies). All models are pole sums
 *
 *   Sigma_c,nn(w) = sum_{m,p} r_n(m,p)^2 t / (t^2 + eta^2),  t = w - z_mp,
 *   z_mp = e_m - Omega_p (m occupied), e_m + Omega_p (m virtual).
 *
 * In the plasmon-pole frame (eigenvectors phi_i of eps^-1(0) - 1 =
 * -4 Z Omega^-1 Z^T, Z_s the auxiliary vector of RPA mode s) with
 * Mt_n = M_n phi and c_is = phi_i^T Z_s, a_is = 4 c_is^2:
 *
 *   exact        r_n(m,s)^2 = 2 (sum_i Mt_n(m,i) c_is)^2
 *   diag         r_n(m,s)^2 = 2 sum_i Mt_n(m,i)^2 c_is^2
 *                (W diagonal in the frame, all poles of each mode kept)
 *   ppm          VOTCA's plasmon-pole model (own frame, fit at i 0.5 Ha)
 *   gaussK       W diagonal in the frame, K poles per mode: Gauss quadrature
 *                of the spectral measure of eps^-1_ii in x = Omega^2,
 *                weights a_is/Omega_s; exact static limit and the moments
 *                sum_s a_is Omega_s^(2j-1), j = 0..2K-1. gauss1 is the
 *                moment-matched plasmon pole, Omega_i^2 = M_2/M_0.
 *
 *   fitK         W diagonal in the frame, K poles per mode interpolating
 *                eps^-1_ii(i nu) at nu = 0 and 2K-1 imaginary frequencies
 *                fit_nu * fit_ratio^(l-K), l = 1..2K-1 (multipoint Pade of a
 *                Stieltjes function); fit1 is VOTCA's PPM in the exact frame.
 *
 *   BASE+off     adds the off-diagonal part of W_c in the frame (zero at
 *                nu = 0), interpolated at the 2K fit frequencies of fitK with
 *                2K shared poles (the positive fit frequencies and fit_ratio
 *                times the largest) and matrix residues A_k; level weights
 *                1/2 Mt_m A_k Mt_m^T (signed). fitK+off uses the K of the
 *                base, diag+offK isolates the off-diagonal fit.
 *
 * So exact - diag is the mode-mode coupling that every frame-diagonal model
 * drops, diag - gaussK the error of K poles per mode, and gauss1 - ppm the
 * choice of the single-pole fit.
 */
class SigmaModels final : public QMTool {
 public:
  SigmaModels() = default;
  ~SigmaModels() = default;

  std::string Identify() const { return "sigmamodels"; }

 protected:
  void ParseOptions(const tools::Property& options);
  bool Run();

 private:
  std::string orbfile_;
  std::string dumpfile_;
  std::string outfile_;
  std::string auxbasis_name_;  // empty: the one in the orb file
  std::vector<std::string> models_;
  Index n_occ_levels_ = 5;
  Index n_virt_levels_ = 5;
  double virt_emax_ = 0.0;  // eV above the DFT LUMO, 0: off
  double qp_window_ = 0.5;  // Ha, QP root search around the dump's solution
  double qp_step_ = 0.001;  // Ha
  bool curves_ = true;
  bool write_modes_ = false;  // write c_is (aux x S) to /frame
  double fit_nu_ = 0.5;       // Ha, middle imaginary frequency of fitK
  double fit_ratio_ = 2.0;    // ratio of neighbouring fit frequencies
  Logger log_;
};

}  // namespace xtp
}  // namespace votca

#endif  // VOTCA_XTP_SIGMAMODELS_H
