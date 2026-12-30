/*
 * Copyright 2009-2023 The VOTCA Development Team (http://www.votca.org)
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
#define BOOST_TEST_MODULE qp_solver_utils_test

#include <algorithm>
#include <cmath>
#include <vector>

#include <boost/test/unit_test.hpp>

#include "votca/tools/types.h"
#include "votca/xtp/qp_solver_utils.h"

using votca::Index;
using namespace votca::xtp::qp_solver;

namespace {

constexpr double kTol = 1e-10;

struct DummyOpt {
  Index qp_grid_steps = 0;
  double qp_grid_spacing = 0.0;

  double qp_full_window_half_width = -1.0;
  double qp_dense_spacing = -1.0;
  double qp_adaptive_shell_width = -1.0;
  Index qp_adaptive_shell_count = 0;
};

struct LinearAcceptedFunc {
  explicit LinearAcceptedFunc(double root_) : root(root_) {}

  double value(double omega, EvalStage /*stage*/) const { return root - omega; }

  double deriv(double /*omega*/) const { return -1.0; }

  double root;
};

struct LinearRejectedFunc {
  explicit LinearRejectedFunc(double root_) : root(root_) {}

  double value(double omega, EvalStage /*stage*/) const { return omega - root; }

  double deriv(double /*omega*/) const { return 1.0; }

  double root;
};

struct TwoRootAcceptedFunc {
  TwoRootAcceptedFunc(double root1_, double root2_)
      : root1(root1_), root2(root2_) {}

  double value(double omega, EvalStage /*stage*/) const {
    return (omega - root1) * (omega - root2);
  }

  // Deliberately constant and negative so both refined roots are "accepted"
  // by the Z criterion. This is a mock unit-test function meant to isolate
  // the root-selection logic, not a physical self-energy model.
  double deriv(double /*omega*/) const { return -1.0; }

  double root1;
  double root2;
};

// f(w) = c + a Re[1/(w - z + i eta)] - w: one pole of Sigma_c at z with two
// QP roots, one just above the pole (-0.398) and one below (-0.430). With
// the shell nodes of the test the root above lies in the same shell interval
// as the pole, without a net sign change across it.
struct PoleFunc {
  double c = -0.428;
  double z = -0.40;
  double a = 6e-5;
  double eta = 1e-5;
  double value(double omega, EvalStage /*stage*/) const {
    const double x = omega - z;
    return c + a * x / (x * x + eta * eta) - omega;
  }
  double deriv(double omega) const {
    const double x = omega - z;
    const double d = x * x + eta * eta;
    return a * (eta * eta - x * x) / (d * d) - 1.0;
  }
};

}  // namespace

BOOST_AUTO_TEST_SUITE(qp_solver_utils_test)

BOOST_AUTO_TEST_CASE(legacy_full_window_half_width_mapping) {
  DummyOpt opt;
  opt.qp_grid_steps = 201;
  opt.qp_grid_spacing = 0.01;

  const double half_width = LegacyFullWindowHalfWidth(opt);
  BOOST_CHECK_CLOSE_FRACTION(half_width, 1.0, kTol);
}

BOOST_AUTO_TEST_CASE(legacy_adaptive_shell_width_mapping) {
  DummyOpt opt;
  opt.qp_grid_steps = 201;
  opt.qp_grid_spacing = 0.01;

  // full width = (201 - 1) * 0.01 = 2.0
  // base_coarse_steps = max(21, 201 / 4) = max(21, 50) = 50
  // legacy shell width = 2.0 / (50 - 1)
  const double shell_width = LegacyAdaptiveShellWidth(opt);
  BOOST_CHECK_CLOSE_FRACTION(shell_width, 2.0 / 49.0, kTol);
}

BOOST_AUTO_TEST_CASE(normalize_uses_new_defaults_when_nothing_is_set) {
  DummyOpt opt;

  NormalizeGridSearchOptions(opt);

  BOOST_CHECK_CLOSE_FRACTION(opt.qp_full_window_half_width, 0.75, kTol);
  BOOST_CHECK_CLOSE_FRACTION(opt.qp_dense_spacing, 0.002, kTol);
  BOOST_CHECK_CLOSE_FRACTION(opt.qp_adaptive_shell_width, 0.025, kTol);
  BOOST_CHECK_EQUAL(opt.qp_adaptive_shell_count, 0);
}

BOOST_AUTO_TEST_CASE(normalize_legacy_values_fill_unset_new_controls) {
  DummyOpt opt;
  opt.qp_grid_steps = 201;
  opt.qp_grid_spacing = 0.01;

  NormalizeGridSearchOptions(opt);

  BOOST_CHECK_CLOSE_FRACTION(opt.qp_full_window_half_width, 1.0, kTol);
  BOOST_CHECK_CLOSE_FRACTION(opt.qp_dense_spacing, 0.01, kTol);
  BOOST_CHECK_CLOSE_FRACTION(opt.qp_adaptive_shell_width, 2.0 / 49.0, kTol);
  BOOST_CHECK_EQUAL(opt.qp_adaptive_shell_count, 0);
}

BOOST_AUTO_TEST_CASE(normalize_preserves_explicit_new_values_over_legacy) {
  DummyOpt opt;
  opt.qp_grid_steps = 201;
  opt.qp_grid_spacing = 0.01;

  opt.qp_full_window_half_width = 0.75;
  opt.qp_dense_spacing = 0.002;
  opt.qp_adaptive_shell_width = 0.03;
  opt.qp_adaptive_shell_count = 0;

  NormalizeGridSearchOptions(opt);

  BOOST_CHECK_CLOSE_FRACTION(opt.qp_full_window_half_width, 0.75, kTol);
  BOOST_CHECK_CLOSE_FRACTION(opt.qp_dense_spacing, 0.002, kTol);
  BOOST_CHECK_CLOSE_FRACTION(opt.qp_adaptive_shell_width, 0.03, kTol);
  BOOST_CHECK_EQUAL(opt.qp_adaptive_shell_count, 0);
}

BOOST_AUTO_TEST_CASE(shell_count_overrides_shell_width) {
  SolverOptions opt;
  opt.qp_full_window_half_width = 0.75;
  opt.qp_adaptive_shell_width = 0.03;
  opt.qp_adaptive_shell_count = 30;

  const double shell_width = EffectiveAdaptiveShellWidth(opt);
  BOOST_CHECK_CLOSE_FRACTION(shell_width, 0.75 / 30.0, kTol);
}

BOOST_AUTO_TEST_CASE(accept_root_applies_residual_and_Z_criteria) {
  SolverOptions opt;
  opt.g_sc_limit = 1e-5;
  opt.min_accepted_Z = 0.05;
  opt.max_accepted_Z = 1.5;

  RootCandidate good;
  good.omega = 0.12;
  good.residual = 1e-7;
  good.deriv = -1.25;
  good.Z = 0.8;
  good.distance_to_ref = 0.12;
  BOOST_CHECK(AcceptRoot(good, opt));

  RootCandidate bad_residual = good;
  bad_residual.residual = 1e-3;
  BOOST_CHECK(!AcceptRoot(bad_residual, opt));

  RootCandidate bad_small_Z = good;
  bad_small_Z.Z = 0.01;
  BOOST_CHECK(!AcceptRoot(bad_small_Z, opt));

  RootCandidate bad_large_Z = good;
  bad_large_Z.Z = 2.0;
  BOOST_CHECK(!AcceptRoot(bad_large_Z, opt));

  RootCandidate bad_negative_Z = good;
  bad_negative_Z.Z = -0.5;
  BOOST_CHECK(!AcceptRoot(bad_negative_Z, opt));
}

BOOST_AUTO_TEST_CASE(windowed_solver_finds_simple_root_with_bisection) {
  LinearAcceptedFunc fqp(0.23);

  SolverOptions opt;
  opt.g_sc_limit = 1e-8;
  opt.qp_bisection_max_iter = 200;
  opt.qp_full_window_half_width = 0.5;
  opt.qp_dense_spacing = 0.002;
  opt.qp_adaptive_shell_width = 0.05;
  opt.qp_adaptive_shell_count = 0;

  WindowDiagnostics diag;
  std::vector<RootCandidate> accepted_roots;
  std::vector<RootCandidate> rejected_roots;

  boost::optional<double> root =
      SolveQP_Grid_Windowed(fqp, 0.0, -0.5, 0.5, 1, opt, &diag, &accepted_roots,
                            &rejected_roots, false);

  BOOST_REQUIRE(root);
  BOOST_CHECK_CLOSE_FRACTION(*root, 0.23, 1e-6);

  BOOST_CHECK_EQUAL(accepted_roots.size(), 1);
  BOOST_CHECK_EQUAL(rejected_roots.size(), 0);

  BOOST_CHECK(accepted_roots.front().accepted);
  BOOST_CHECK_CLOSE_FRACTION(accepted_roots.front().Z, 1.0, kTol);

  BOOST_CHECK_EQUAL(diag.first_interval_shell, 5);
  BOOST_CHECK_EQUAL(diag.first_accepted_shell, 5);
  BOOST_CHECK_EQUAL(diag.chosen_shell, 5);
  BOOST_CHECK_EQUAL(diag.intervals_found, 1);
  BOOST_CHECK_GE(diag.shells_explored, 5);
}

BOOST_AUTO_TEST_CASE(windowed_solver_finds_simple_root_with_brent) {
  LinearAcceptedFunc fqp(0.23);

  SolverOptions opt;
  opt.g_sc_limit = 1e-8;
  opt.qp_bisection_max_iter = 200;
  opt.qp_full_window_half_width = 0.5;
  opt.qp_dense_spacing = 0.002;
  opt.qp_adaptive_shell_width = 0.05;
  opt.qp_adaptive_shell_count = 0;

  WindowDiagnostics diag;
  std::vector<RootCandidate> accepted_roots;
  std::vector<RootCandidate> rejected_roots;

  boost::optional<double> root =
      SolveQP_Grid_Windowed(fqp, 0.0, -0.5, 0.5, 1, opt, &diag, &accepted_roots,
                            &rejected_roots, true);

  BOOST_REQUIRE(root);
  BOOST_CHECK_CLOSE_FRACTION(*root, 0.23, 1e-10);

  BOOST_CHECK_EQUAL(accepted_roots.size(), 1);
  BOOST_CHECK_EQUAL(rejected_roots.size(), 0);
  BOOST_CHECK_EQUAL(diag.intervals_found, 1);
  BOOST_CHECK_GE(diag.shells_explored, 5);
}

BOOST_AUTO_TEST_CASE(windowed_solver_returns_nearest_accepted_root) {
  TwoRootAcceptedFunc fqp(0.12, 0.62);

  SolverOptions opt;
  opt.g_sc_limit = 1e-8;
  opt.qp_bisection_max_iter = 200;
  opt.qp_full_window_half_width = 0.8;
  opt.qp_dense_spacing = 0.002;
  opt.qp_adaptive_shell_width = 0.05;
  opt.qp_adaptive_shell_count = 0;

  WindowDiagnostics diag;
  std::vector<RootCandidate> accepted_roots;
  std::vector<RootCandidate> rejected_roots;

  boost::optional<double> root =
      SolveQP_Grid_Windowed(fqp, 0.0, -0.2, 0.8, 1, opt, &diag, &accepted_roots,
                            &rejected_roots, false);

  BOOST_REQUIRE(root);
  BOOST_CHECK_CLOSE_FRACTION(*root, 0.12, 1e-6);

  BOOST_CHECK_EQUAL(accepted_roots.size(), 2);
  BOOST_CHECK_EQUAL(rejected_roots.size(), 0);
  BOOST_CHECK_GE(diag.intervals_found, 2);
  BOOST_CHECK(diag.first_accepted_shell >= 0);
  BOOST_CHECK(diag.chosen_shell >= 0);
}

BOOST_AUTO_TEST_CASE(
    windowed_solver_returns_rejected_root_if_no_accepted_root_exists) {
  LinearRejectedFunc fqp(0.23);

  SolverOptions opt;
  opt.g_sc_limit = 1e-8;
  opt.qp_bisection_max_iter = 200;
  opt.qp_full_window_half_width = 0.5;
  opt.qp_dense_spacing = 0.002;
  opt.qp_adaptive_shell_width = 0.05;
  opt.qp_adaptive_shell_count = 0;

  WindowDiagnostics diag;
  std::vector<RootCandidate> accepted_roots;
  std::vector<RootCandidate> rejected_roots;

  boost::optional<double> root =
      SolveQP_Grid_Windowed(fqp, 0.0, -0.5, 0.5, 1, opt, &diag, &accepted_roots,
                            &rejected_roots, false);

  BOOST_REQUIRE(root);
  BOOST_CHECK_CLOSE_FRACTION(*root, 0.23, 1e-6);

  BOOST_CHECK_EQUAL(accepted_roots.size(), 0);
  BOOST_CHECK_EQUAL(rejected_roots.size(), 1);
  BOOST_CHECK(!rejected_roots.front().accepted);
  BOOST_CHECK_LT(rejected_roots.front().Z, 0.0);

  BOOST_CHECK_EQUAL(diag.first_interval_shell, 5);
  BOOST_CHECK_EQUAL(diag.first_accepted_shell, -1);
  BOOST_CHECK_EQUAL(diag.chosen_shell, 5);
  BOOST_CHECK_EQUAL(diag.intervals_found, 1);
}

// Largest weight by default; with prefer_nearest_root the root closest to
// the reference (the previous solution). Two roots with Z within a factor
// two are reported as competing.
BOOST_AUTO_TEST_CASE(select_root_and_competing_roots) {
  RootCandidate a;
  a.omega = 0.1;
  a.Z = 0.6;
  a.distance_to_ref = 0.4;
  RootCandidate b;
  b.omega = 0.5;
  b.Z = 0.4;
  b.distance_to_ref = 0.0;
  const std::vector<RootCandidate> roots{a, b};

  SolverOptions opt;
  BOOST_CHECK_CLOSE(SelectRoot(roots, opt).omega, 0.1, 1e-12);
  opt.prefer_nearest_root = true;
  BOOST_CHECK_CLOSE(SelectRoot(roots, opt).omega, 0.5, 1e-12);

  const CompetingRoots c = CheckCompetingRoots(roots, 0.1);
  BOOST_CHECK(c.competing);
  BOOST_CHECK_CLOSE(c.omega, 0.1, 1e-12);
  BOOST_CHECK_CLOSE(c.Z, 0.6, 1e-12);
  BOOST_CHECK_CLOSE(c.omega_alt, 0.5, 1e-12);
  BOOST_CHECK_CLOSE(c.Z_alt, 0.4, 1e-12);

  b.Z = 0.2;  // less than half: one clear quasiparticle
  BOOST_CHECK(!CheckCompetingRoots({a, b}, 0.1).competing);
  BOOST_CHECK(!CheckCompetingRoots({a}, 0.1).competing);
}

BOOST_AUTO_TEST_CASE(largest_residuals_lists_levels_by_residual) {
  Eigen::VectorXd input(4);
  Eigen::VectorXd solution(4);
  input << -0.5, -0.3, 0.1, 0.4;
  solution << -0.5001, -0.3, 0.13, 0.399;
  BOOST_CHECK_EQUAL(LargestResiduals(solution, input, 9, 2),
                    "11: +0.100000 -> +0.130000 (+3.0e-02), "
                    "12: +0.400000 -> +0.399000 (-1.0e-03)");
  // fewer levels than requested
  BOOST_CHECK_EQUAL(LargestResiduals(solution.head(1), input.head(1), 0, 5),
                    "0: -0.500000 -> -0.500100 (-1.0e-04)");
}

// A root with small weight (Z = 0.1, slope -10) inside a satellite-like
// curvature: the refinement must locate it well enough to pass the residual
// test of AcceptRoot, with bisection and with Brent, wherever the root lies
// in the bracket. (Stopping at a bracket of g_sc_limit left residuals up to
// 10 g_sc_limit and rejected such roots, Brent more often than bisection.)
struct SteepRootFunc {
  explicit SteepRootFunc(double root_) : root(root_) {}
  double value(double omega, EvalStage /*stage*/) const {
    const double x = omega - root;
    return -10.0 * x - 400.0 * x * x * x;
  }
  double deriv(double omega) const {
    const double x = omega - root;
    return -10.0 - 1200.0 * x * x;
  }
  double root;
};

BOOST_AUTO_TEST_CASE(refinement_accepts_small_weight_roots) {
  SolverOptions opt;
  opt.g_sc_limit = 1e-5;
  for (bool brent : {false, true}) {
    for (int k = 0; k < 50; ++k) {
      const double root = 0.3 + 0.002 * (double(k) + 0.37) / 50.0;
      SteepRootFunc f(root);
      const double a = 0.3;
      const double b = 0.302;
      auto cand =
          RefineQPInterval(a, f.value(a, EvalStage::Scan), b,
                           f.value(b, EvalStage::Scan), f, root, opt, brent);
      BOOST_REQUIRE(cand);
      BOOST_CHECK_LE(std::abs(cand->residual), opt.g_sc_limit);
      BOOST_CHECK(cand->accepted);
      BOOST_CHECK_CLOSE(cand->Z, 0.1, 1e-3);
      BOOST_CHECK_SMALL(cand->omega - root, 1.1e-6);
    }
  }
}

BOOST_AUTO_TEST_CASE(linearised_root_is_a_newton_step) {
  // f(w) = 0.3 - 1.25 (w - 0.1): f' = -1.25 (Z = 0.8), root at 0.34
  const double w0 = 0.1;
  auto w = LinearisedRoot(w0, 0.3, -1.25);
  BOOST_REQUIRE(w);
  BOOST_CHECK_CLOSE(*w, 0.34, 1e-12);
  BOOST_CHECK(!LinearisedRoot(w0, 0.3, 0.0));
}

// A sign change without a zero (a pole of Sigma_c between two grid points)
// and a tolerance that the bracket cannot reach: both refinements must stop
// and return a candidate that AcceptRoot rejects. Non-finite brackets are
// skipped.
struct JumpFunc {
  double value(double omega, EvalStage /*stage*/) const {
    return omega < 0.3 ? 1.0 : -1.0;
  }
  double deriv(double /*omega*/) const { return -1.0; }
};

BOOST_AUTO_TEST_CASE(refinement_terminates_without_root) {
  SolverOptions opt;
  opt.g_sc_limit = 0.0;
  opt.qp_bisection_max_iter = 200;
  JumpFunc f;
  for (bool brent : {false, true}) {
    auto cand = RefineQPInterval(0.25, 1.0, 0.35, -1.0, f, 0.3, opt, brent);
    if (cand) {
      BOOST_CHECK(!cand->accepted);
    }
  }
  const double nan = std::numeric_limits<double>::quiet_NaN();
  for (bool brent : {false, true}) {
    BOOST_CHECK(!RefineQPInterval(0.25, nan, 0.35, -1.0, f, 0.3, opt, brent));
    BOOST_CHECK(!RefineQPInterval(nan, 1.0, 0.35, -1.0, f, 0.3, opt, brent));
  }
}

// A root next to a pole of Sigma_c, in the same shell interval and without a
// net sign change across it, is found: the shell interval is mini-scanned
// because f falls by less than its width there. All roots are kept.
BOOST_AUTO_TEST_CASE(windowed_solver_finds_root_next_to_pole) {
  PoleFunc fqp;
  SolverOptions opt;
  opt.g_sc_limit = 1e-8;
  opt.qp_full_window_half_width = 0.3;
  opt.qp_dense_spacing = 0.002;
  opt.qp_adaptive_shell_width = 0.025;

  std::vector<RootCandidate> accepted_roots;
  std::vector<RootCandidate> rejected_roots;
  WindowDiagnostics diag;
  boost::optional<double> root =
      SolveQP_Grid_Windowed(fqp, -0.27, -0.57, 0.03, 1, opt, &diag,
                            &accepted_roots, &rejected_roots, true);
  BOOST_REQUIRE(root);
  BOOST_REQUIRE_EQUAL(accepted_roots.size(), 2);
  std::vector<double> omegas;
  for (const RootCandidate& r : accepted_roots) {
    omegas.push_back(r.omega);
  }
  std::sort(omegas.begin(), omegas.end());
  const double u = std::sqrt(6e-5 + 0.014 * 0.014);
  BOOST_CHECK_SMALL(omegas[0] - (-0.414 - u), 1e-6);
  BOOST_CHECK_SMALL(omegas[1] - (-0.414 + u), 1e-5);
  // the larger weight wins: the root below the pole (Z ~ 0.94)
  BOOST_CHECK_SMALL(*root - (-0.414 - u), 1e-6);
  // the pole crossing itself is refined and rejected (Z < 0)
  BOOST_CHECK_GE(rejected_roots.size(), 1);
}

// The inner edge of shell 11 lies exactly at the pole-search cutoff. The
// extra root is in the same interval as the pole, with no net sign change.
// Forming (center + 0.25) - center can round either way across a power of 2.
BOOST_AUTO_TEST_CASE(pole_scan_boundary_independent_of_energy_origin) {
  SolverOptions opt;
  opt.g_sc_limit = 1e-8;
  opt.qp_adaptive_shell_width = 0.025;
  opt.qp_pole_scan_halfwidth = 0.25;
  for (double sign : {-1., 1.}) {
    PoleFunc f;
    f.c = sign * 2.178;
    f.z = sign * 2.15;
    for (double x : {1.895, std::nextafter(1.895, 2.),
                     std::nextafter(1.895, 1.)}) {
      const double center = sign * x;
      for (bool brent : {false, true}) {
        for (double cutoff : {0.25, 0.249}) {
          opt.qp_pole_scan_halfwidth = cutoff;
          std::vector<RootCandidate> roots;
          auto root = SolveQP_Grid_Windowed(f, center, center - 0.3,
                                            center + 0.3, 1, opt, nullptr,
                                            &roots, nullptr, brent);
          BOOST_REQUIRE(root);
          BOOST_CHECK_EQUAL(roots.size(), cutoff == 0.25 ? 2 : 1);
        }
      }
    }
  }
}

BOOST_AUTO_TEST_SUITE_END()
