/* Copyright 2026 The VOTCA Development Team
 * Licensed under the Apache License, Version 2.0
 */
#pragma once
#include "self_energy_evaluators/sigma_ppmk.h"
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <vector>

namespace votca {
namespace xtp {

// Opt-in diagnostics for one calculation per working directory. Reuse
// screened poles in a separate O(levels * poles) pass. No full matrices.
class SlopeTrace {
 public:
  static bool SeedRequested() {
    const char* v = std::getenv("VOTCA_XTP_QSGW_SLOPES");
    return v && std::string(v) == "ks";
  }
  SlopeTrace() : SlopeTrace("qsgw_slopes.tsv", Enabled()) {}
  SlopeTrace(const char* path, bool enabled) {
    if (!enabled) return;
    out_.exceptions(std::ios::badbit | std::ios::failbit);
    out_.open(path);
    out_ << std::setprecision(17) << "iter\tspin\tlevel\tocc\tenergy_Ha\tD"
         << "\tpos\tpos_z\tpos_weight\tpos_m\tpos_mode\tpos_branch"
         << "\tneg\tneg_z\tneg_weight\tneg_m\tneg_mode\tneg_branch\n";
  }
  explicit operator bool() const { return out_.is_open(); }

  template <class Sigma, class Options>
  void Write(const Sigma& sigma, const Eigen::VectorXd& e, const Options& opt,
             Index iter, const char* spin, Index homo) {
    const auto slopes = Compute(sigma, e, opt);
    Print(e, opt, iter, spin, homo, slopes);
  }

  template <class Sigma, class Options>
  static std::vector<PoleSlope> Compute(const Sigma& sigma,
                                        const Eigen::VectorXd& e,
                                        const Options& opt) {
    const double s = opt.qsgw_regularization == "srg" ? opt.qsgw_srg_s : 0.;
    const auto* multi = dynamic_cast<const Sigma_PPMK*>(&sigma);
    if (!multi && !sigma.HasPoleForm()) {
      throw std::runtime_error("Slope diagnostics require pole-based Sigma");
    }
    std::vector<PoleSlope> slopes(static_cast<std::size_t>(e.size()));
#pragma omp parallel for schedule(static)
    for (Index n = 0; n < e.size(); ++n) {
      auto& v = slopes[std::size_t(n)];
      if (multi) {
        v = multi->FrozenSlope(n, e[n], s);
        continue;
      }
      const auto f = sigma.PoleForm(n);
      const auto& p = f.poles;
      for (Index k = 0; k < p.nmodes(); ++k) {
        const double fac =
            f.prefactor * (f.mode_factors ? f.mode_factors[k] : 1.);
        if (fac == 0.) continue;
        const double omega = p.omegas(k);
        for (Index m = 0; m < p.nlevels(); ++m) {
          const double r = f.residues[k * p.nlevels() + m];
          const double z = p.energies(m) + (m < p.n_occ ? -omega : omega);
          v.Add(e[n], z, fac * r * r, p.eta, s, m, k, -1);
        }
      }
    }
    return slopes;
  }

 private:
  template <class Options>
  void Print(const Eigen::VectorXd& e, const Options& opt, Index iter,
             const char* spin, Index homo,
             const std::vector<PoleSlope>& slopes) {
    for (Index n = 0; n < e.size(); ++n) {
      const auto& v = slopes[std::size_t(n)];
      out_ << iter << '\t' << spin << '\t' << n + opt.qpmin << '\t'
           << (n + opt.qpmin <= homo) << '\t' << e[n] << '\t' << v.total;
      for (const auto& t : {v.positive, v.negative}) {
        out_ << '\t' << t.value << '\t' << t.pole << '\t' << t.weight << '\t'
             << (t.m < 0 ? -1 : t.m + opt.rpamin) << '\t' << t.mode << '\t'
             << t.branch;
      }
      out_ << '\n';
    }
    out_.flush();
  }

  static bool Enabled() {
    const char* v = std::getenv("VOTCA_XTP_QSGW_SLOPES");
    return v && std::string(v) == "1";
  }
  std::ofstream out_;
};

}  // namespace xtp
}  // namespace votca
