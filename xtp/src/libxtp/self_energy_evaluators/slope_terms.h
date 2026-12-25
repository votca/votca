/* Copyright 2026 The VOTCA Development Team
 * Licensed under the Apache License, Version 2.0
 */
#pragma once
#include <cmath>
#include <Eigen/Core>

namespace votca {
namespace xtp {

// Frozen external-frequency response only. Pole positions, residues and
// orbitals are held fixed. A zero flow parameter selects the eta kernel.
struct PoleSlope {
  using Id = Eigen::Index;
  struct Term {
    double value = 0., pole = 0., weight = 0.;
    Id m = -1, mode = -1, branch = -1;
  };
  double total = 0.;
  Term positive, negative;

  static double Derivative(double x, double eta, double s) {
    const double d = x * x;
    if (s == 0.) {
      const double h = eta * eta;
      return (h - d) / ((d + h) * (d + h));
    }
    const double y = 2. * s * d;
    if (y < 1e-6) return 2. * s * (1. - 1.5 * y + (5. / 6.) * y * y);
    if (y > 50.) return -1. / d;
    return 4. * s * std::exp(-y) + std::expm1(-y) / d;
  }
  void Add(double e, double z, double w, double eta, double s, Id m,
           Id mode, Id branch) {
    const double v = w * Derivative(e - z, eta, s);
    total += v;
    if (v > positive.value) positive = {v, z, w, m, mode, branch};
    if (v < negative.value) negative = {v, z, w, m, mode, branch};
  }
};

}  // namespace xtp
}  // namespace votca
