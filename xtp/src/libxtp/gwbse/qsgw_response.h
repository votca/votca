/* Copyright 2026 The VOTCA Development Team
 * Licensed under the Apache License, Version 2.0
 */
#pragma once
#include <Eigen/Dense>
#include <cstdlib>
#include <deque>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>

namespace votca {
namespace xtp {

// A single outer budget covers all stages. Only the requested final
// flow parameter is eligible for convergence.
class QSGWFlow {
 public:
  using I = Eigen::Index;
  QSGWFlow(bool enabled, double target, I budget, bool fine = false)
      : target_(target),
        stage_(enabled ? 0 : 3),
        last_(enabled && fine ? 6 : 3),
        limit_(std::min<I>(12, budget / (last_ == 6 ? 8 : 6))) {
    if (enabled && (budget < (last_ == 6 ? 16 : 12) || !(target > 0.) ||
                    !std::isfinite(target)))
      throw std::runtime_error(
          "SRG continuation requires a positive finite target and at least 12 "
          "iterations (16 for fine steps)");
  }
  bool Final() const { return stage_ == last_; }
  double Value() const {
    if (Final()) return target_;
    constexpr double factors[] = {.125, .25, .5, .75, .875, .9375};
    return target_ * factors[stage_];
  }
  I Stage() const { return stage_; }
  I Local(I iter) const { return iter - start_; }
  bool AtLimit(I iter) const { return !Final() && Local(iter) + 1 >= limit_; }
  bool Advance(I iter, double residual, double delta, const Eigen::VectorXd& in,
               Eigen::VectorXd& next) {
    if (Final() || iter == 0) return false;
    if (residual < best_) {
      best_ = residual;
      best_input_ = in;
    }
    const bool ready = residual < 5.e-4 && delta < 5.e-4;
    if (!ready && !AtLimit(iter)) return false;
    if (!ready) {
      if (!best_input_.size())
        throw std::runtime_error("No finite SRG warm start");
      next = best_input_;
    }
    ++stage_;
    start_ = iter + 1;
    best_ = std::numeric_limits<double>::infinity();
    best_input_.resize(0);
    return true;
  }

 private:
  double target_;
  I stage_, last_, limit_, start_ = 0;
  double best_ = std::numeric_limits<double>::infinity();
  Eigen::VectorXd best_input_;
};

// Experimental RKS response of the unprojected static map in a fixed
// DFT frame. Include the complete real symmetric block of a multiplet.
class QSGWResponse {
  using V = Eigen::VectorXd;
  using M = Eigen::MatrixXd;
  using I = Eigen::Index;

 public:
  QSGWResponse() {
    const char* mode = std::getenv("VOTCA_XTP_QSGW_RESPONSE");
    if (!mode) return;
    probe_ = std::string(mode) == "probe";
    fine_ = std::string(mode) == "continuation_fine";
    continuation_ = fine_ || std::string(mode) == "continuation";
    history_ = continuation_ || std::string(mode) == "history";
    if (!history_ && !probe_ && std::string(mode) != "adaptive")
      throw std::runtime_error(
          "Expected probe, history, continuation, continuation_fine or "
          "adaptive for QSGW "
          "response");
    log_.exceptions(std::ios::failbit | std::ios::badbit);
    log_.open("qsgw_response.tsv");
    if (history_) {
      log_ << std::setprecision(16)
           << "iter\tfirst\tblock_dim\trank\tsecants\tDmean\tres_Ha\ttrial_"
              "Ha\tanderson_Ha\taccepted\textra_maps\n";
      return;
    }
    log_ << std::setprecision(16)
         << "iter\tfirst\tsize\tDmax\tres_Ha\ttrial_Ha\taccepted\textra_"
            "maps\tJ_row_major\n";
  }
  bool Fine() const { return fine_; }
  bool Continuation() const { return continuation_; }
  void ResetStage() {
    dx_.clear();
    dy_.clear();
    prev_x_.resize(0);
    prev_r_.resize(0);
    best_ = std::numeric_limits<double>::infinity();
    best_iter_ = last_ = count_ = 0;
  }
  bool History() const { return history_; }
  void Remember(const V& x, const V& r) {
    if (!history_) return;
    if (prev_x_.size()) {
      V dx = x - prev_x_;
      double length = dx.norm();
      if (length > 1.e-12) {
        if (dx_.size() == 8) {
          dx_.pop_front();
          dy_.pop_front();
        }
        dx_.push_back(dx / length);
        dy_.push_back((prev_r_ - r) / length);
      }
    }
    prev_x_ = x;
    prev_r_ = r;
  }

  // Fit A = I - F' to normalized secants A dx = -dr. Work in a
  // thin basis, never allocate the square Jacobian in matrix space.
  static V HistoryStep(const M& b, double slope, const V& r,
                       const std::deque<V>& dx, const std::deque<V>& dy,
                       I& rank) {
    M q(r.size(), b.cols() + 1 + 2 * dx.size());
    rank = 0;
    auto add = [&](V v) {
      double norm = v.norm();
      if (norm < 1.e-14) return;
      for (int pass = 0; pass < 2; ++pass) {
        if (rank) {
          V a = q.leftCols(rank).transpose() * v;
          v.noalias() -= q.leftCols(rank) * a;
        }
      }
      if (v.norm() > 1.e-9 * norm) q.col(rank++) = v.normalized();
    };
    for (I i = 0; i < b.cols(); ++i) add(b.col(i));
    add(r);
    for (const V& v : dx) add(v);
    for (const V& v : dy) add(v);
    q.conservativeResize(Eigen::NoChange, rank);
    M x(rank, dx.size()), y(rank, dx.size());
    for (I k = 0; k < x.cols(); ++k) {
      x.col(k) = q.transpose() * dx[k];
      y.col(k) = q.transpose() * dy[k];
    }
    const M id = M::Identity(rank, rank);
    M a = id / .7;
    a.diagonal().head(b.cols()).setConstant(1. - slope);
    if (x.cols()) {
      M fit = (x * x.transpose() + .001 * id).ldlt().solve(x);
      a += (y - a * x).eval() * fit.transpose();
    }
    V rhs = a.transpose() * (q.transpose() * r);
    V step = q * (a.transpose() * a + .0001 * id).ldlt().solve(rhs);
    double radius = std::min(.15, 4. * r.norm());
    if (step.norm() > radius) step *= radius / step.norm();
    return step;
  }

  template <class Map>
  bool Compare(I iter, I first, const M& b, double slope, const V& x,
               const V& r, V& next, Map evaluate) {
    I rank;
    V step = HistoryStep(b, slope, r, dx_, dy_, rank);
    double base = r.cwiseAbs().maxCoeff();
    double trial = std::numeric_limits<double>::quiet_NaN(), anderson = trial;
    bool accepted = false;
    int calls = 0;
    if (step.allFinite() && step.norm() > 1.e-12) {
      V candidate = x + step;
      V rt = evaluate(candidate) - candidate;
      ++calls;
      trial = rt.cwiseAbs().maxCoeff();
      if (rt.allFinite() && trial < .95 * base && rt.norm() < r.norm()) {
        V ra = evaluate(next) - next;
        ++calls;
        anderson = ra.cwiseAbs().maxCoeff();
        if (ra.allFinite() && trial < .95 * anderson && rt.norm() < ra.norm()) {
          next = candidate;
          accepted = true;
        }
      }
    }
    log_ << iter << '\t' << first << '\t' << b.cols() << '\t' << rank << '\t'
         << dx_.size() << '\t' << slope << '\t' << base << '\t' << trial << '\t'
         << anderson << '\t' << accepted << '\t' << calls << std::endl;
    return accepted;
  }
  bool Enabled() const { return log_.is_open(); }
  bool Due(I iter, double r, double tol) {
    if (!Enabled() || iter == 0) return false;
    if (probe_) return iter == 1;
    if (r < best_) {
      best_ = r;
      best_iter_ = iter;
    }
    if (r < tol || iter < 6 || iter - last_ < 5 || count_ >= 6) return false;
    if (iter - best_iter_ < 3 && r < 2 * best_) return false;
    last_ = iter;
    ++count_;
    return true;
  }
  // Frobenius orthonormal: common, traceless diagonal, then shears.
  static M Basis(const M& u) {
    const I n = u.rows(), k = u.cols();
    M b(n * n, k * (k + 1) / 2);
    auto put = [&](I j, const M& x) {
      b.col(j) = Eigen::Map<const V>(x.data(), n * n);
    };
    M p = u.col(0) * u.col(0).transpose();
    for (I i = 1; i < k; ++i) {
      M q = u.col(i) * u.col(i).transpose();
      put(i, (p - i * q) / std::sqrt(double(i * (i + 1))));
      p += q;
    }
    put(0, p / std::sqrt(double(k)));
    I j = k;
    for (I i = 0; i < k; ++i)
      for (I l = 0; l < i; ++l) {
        M q = u.col(i) * u.col(l).transpose();
        put(j++, (q + q.transpose()) / std::sqrt(2.));
      }
    return b;
  }
  static V Correction(const M& j, const V& r) {
    M a = M::Identity(j.rows(), j.cols()) - j;
    // Tikhonov filter and trust radius in Ha.
    V d = (a.transpose() * a + 1.e-6 * M::Identity(j.rows(), j.cols()))
              .ldlt()
              .solve(a.transpose() * r);
    const double radius = std::min(.05, 4. * r.norm());
    if (d.norm() > radius) d *= radius / d.norm();
    return d;
  }
  template <class Map>
  bool Update(I iter, I offset, I occ, const V& e, const M& u, const V& slopes,
              const V& x, const V& r, V& next, Map evaluate) {
    I p;
    const I n = e.size();
    if (probe_)
      slopes.maxCoeff(&p);
    else {
      // Evaluate the inner product first: GCC on aarch64 reports a false
      // -Wmaybe-uninitialized for the lazily nested (u^T * Map) * u.
      const M ru = Eigen::Map<const M>(r.data(), n, n) * u;
      M rq = u.transpose() * ru;
      V score =
          rq.rowwise().norm().array() * (1. + slopes.array().abs().min(2.));
      score.maxCoeff(&p);
    }
    I lo = p, hi = p + 1;
    while (lo > 0 && lo != occ && e[lo] - e[lo - 1] < 1.e-4) --lo;
    while (hi < n && hi != occ && e[hi] - e[hi - 1] < 1.e-4) ++hi;
    const double base = r.cwiseAbs().maxCoeff();
    if (history_) {
      if (hi - lo > 3) return false;
      return Compare(iter, lo + offset, Basis(u.middleCols(lo, hi - lo)),
                     slopes.segment(lo, hi - lo).mean(), x, r, next, evaluate);
    }
    log_ << iter << '\t' << lo + offset << '\t' << hi - lo << '\t'
         << slopes.segment(lo, hi - lo).maxCoeff() << '\t' << base;
    if (hi - lo > 3) {
      log_ << "\tnan\t0\t1\tskipped\n";
      return false;
    }
    const M b = Basis(u.middleCols(lo, hi - lo));
    M j(b.cols(), b.cols());
    constexpr double h = 1.e-5;
    for (I i = 0; i < b.cols(); ++i) {
      V plus = evaluate(x + h * b.col(i));
      V minus = evaluate(x - h * b.col(i));
      j.col(i) = b.transpose() * (plus - minus) / (2 * h);
    }
    int calls = 2 * int(b.cols());
    bool accepted = false;
    double trial = std::numeric_limits<double>::quiet_NaN();
    if (!probe_ && j.allFinite()) {
      V g = b.transpose() * r;
      V step = .35 * r + b * (Correction(j, g) - .35 * g);
      for (double f : {1., .5}) {
        V t = x + f * step;
        V raw = evaluate(t) - t;
        ++calls;
        trial = raw.cwiseAbs().maxCoeff();
        if (raw.allFinite() && trial < .95 * base && raw.norm() < r.norm()) {
          next = t;
          accepted = true;
          break;
        }
      }
    }
    log_ << '\t' << trial << '\t' << accepted << '\t' << (calls + 1) << '\t';
    for (I i = 0; i < j.rows(); ++i)
      for (I k = 0; k < j.cols(); ++k) log_ << (i || k ? "," : "") << j(i, k);
    log_ << std::endl;
    return accepted;
  }

 private:
  std::ofstream log_;
  bool fine_ = false;
  bool continuation_ = false;
  bool history_ = false;
  std::deque<V> dx_, dy_;
  V prev_x_, prev_r_;
  bool probe_ = false;
  double best_ = std::numeric_limits<double>::infinity();
  I last_ = 0, best_iter_ = 0, count_ = 0;
};

}  // namespace xtp
}  // namespace votca
