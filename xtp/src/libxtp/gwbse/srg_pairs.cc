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

// Standard includes
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

// VOTCA includes
#include <votca/tools/constants.h>

// Local VOTCA includes
#include "srg_pairs.h"

namespace votca {
namespace xtp {

SRGPairs::SRGPairs(const Eigen::VectorXd& w, double s,
                   const std::vector<char>& active)
    : s_(s) {
  const Index n = w.size();
  if (!(s > 0.0) || (!active.empty() && Index(active.size()) != n)) {
    throw std::runtime_error("SRGPairs: invalid flow parameter or level mask");
  }
  for (Index q = 0; q < n; ++q) {
    if (active.empty() || active[q]) {
      order_.push_back(q);
    }
  }
  nactive_ = Index(order_.size());
  for (Index q = 0; q < n; ++q) {
    if (!active.empty() && !active[q]) {
      order_.push_back(q);
    }
  }
  w_.resize(n);
  for (Index k = 0; k < n; ++k) {
    w_(k) = w(order_[k]);
  }
  sorted_.assign(w.data(), w.data() + n);
  std::sort(sorted_.begin(), sorted_.end());
  sums_.assign(OPENMP::getMaxThreads(), Eigen::MatrixXd());
}

double SRGPairs::Scale(double z) const {
  const auto next = std::lower_bound(sorted_.begin(), sorted_.end(), z);
  double d = std::numeric_limits<double>::max();
  if (next != sorted_.end()) {
    d = *next - z;
  }
  if (next != sorted_.begin()) {
    d = std::min(d, z - *(next - 1));
  }
  return std::hypot(d, std::sqrt(0.5 / s_));
}

std::vector<SRGPairs::Interval> SRGPairs::Split(const Eigen::VectorXd& z,
                                                double alpha) const {
  std::vector<Interval> result;
  for (Index i = 0; i < z.size();) {
    const double low = z(i);
    // the scale can be smaller at the upper end
    double length = alpha * Scale(low);
    length = std::min(length, alpha * Scale(low + length));
    Index end = i + 1;
    while (end < z.size() && z(end) <= low + length) {
      ++end;
    }
    result.push_back({i, end - i, low, length});
    i = end;
  }
  return result;
}

void SRGPairs::Add(const Eigen::VectorXd& z, const Eigen::VectorXd& c,
                   const Eigen::MatrixXd& R) {
  const Index nlevels = size();
  if (nactive_ == 0 || z.size() == 0) {
    return;
  }
  // Number of points and interval length in units of Scale() with the same
  // largest interpolation error of g, 2e-9 sqrt(2s) (max |g| is
  // 0.64 sqrt(2s)). More points allow for longer intervals, which pays off
  // for few poles. The evaluation of g at one point for all pairs takes about
  // as long as adding 16 poles.
  struct Choice {
    Index points;
    double alpha;
  };
  Index points = 0;
  std::vector<Interval> intervals;
  double cost = std::numeric_limits<double>::max();
  for (const Choice& choice :
       {Choice{4, 0.02}, {5, 0.055}, {6, 0.11}, {7, 0.19}, {8, 0.28}}) {
    std::vector<Interval> trial = Split(z, choice.alpha);
    double estimate = 0.0;
    for (const Interval& i : trial) {
      estimate += double(std::min(choice.points, i.size)) * double(i.size + 16);
    }
    if (estimate < cost) {
      cost = estimate;
      points = choice.points;
      intervals = std::move(trial);
    }
  }
  // pieces for the threads
  constexpr Index max_rows = 1024;
  constexpr Index column_block = 96;
  std::vector<Interval> pieces;
  for (const Interval& i : intervals) {
    const Index parts = (i.size + max_rows - 1) / max_rows;
    for (Index p = 0; p < parts; ++p) {
      const Index begin = i.size * p / parts;
      const Index end = i.size * (p + 1) / parts;
      pieces.push_back({i.first + begin, end - begin, i.low, i.length});
    }
  }

#pragma omp parallel
  {
    Eigen::MatrixXd& sum = sums_[OPENMP::getThreadId()];
    if (sum.size() == 0) {
      sum = Eigen::MatrixXd::Zero(nlevels, nactive_);
    }
    Eigen::MatrixXd T(nlevels, nactive_);
    Eigen::MatrixXd weighted;
    Eigen::ArrayXd b(nlevels), D(nlevels), g(nlevels);
    Eigen::VectorXd node(points);
#pragma omp for schedule(dynamic)
    for (Index ip = 0; ip < Index(pieces.size()); ++ip) {
      const Interval& piece = pieces[ip];
      const auto rows = R.middleRows(piece.first, piece.size);
      const auto zi = z.segment(piece.first, piece.size).array();
      const auto ci = c.segment(piece.first, piece.size).array();
      const bool exact = piece.size <= points;
      const Index nk = exact ? piece.size : points;
      for (Index k = 0; k < nk; ++k) {
        node(k) = exact ? zi(k)
                        : piece.low + 0.5 * piece.length *
                                          (1.0 - std::cos(tools::conv::Pi *
                                                          double(2 * k + 1) /
                                                          double(2 * points)));
      }
      for (Index k = 0; k < nk; ++k) {
        if (!exact) {
          Eigen::ArrayXd lagrange = ci;
          for (Index j = 0; j < nk; ++j) {
            if (j != k) {
              lagrange *= (zi - node(j)) / (node(k) - node(j));
            }
          }
          weighted.noalias() =
              lagrange.matrix().asDiagonal() * rows.leftCols(nactive_);
          for (Index a = 0; a < nactive_; a += column_block) {
            const Index na = std::min(column_block, nactive_ - a);
            T.block(a, a, nlevels - a, na).noalias() =
                rows.rightCols(nlevels - a).transpose() *
                weighted.middleCols(a, na);
          }
        }
        for (Index q = 0; q < nactive_; ++q) {
          const Index n = nlevels - q;
          const double a = w_(q) - node(k);
          b.head(n) = w_.tail(n).array() - node(k);
          D.head(n) = a * a + b.head(n).square();
          g.head(n) = (b.head(n) + a) /
                      D.head(n).max(std::numeric_limits<double>::min());
          // 1 - exp(-x) = 1 in double precision for x > 40
          for (Index i = 0; i < n; ++i) {
            const double x = s_ * D(i);
            if (x < 1e-12) {
              g(i) = (a + b(i)) * s_;
            } else if (x < 40.0) {
              g(i) *= -std::expm1(-x);
            }
          }
          if (exact) {
            const double rq = ci(k) * rows(k, q);
            sum.col(q).tail(n).array() +=
                rq * rows.row(k).tail(n).transpose().array() * g.head(n);
          } else {
            sum.col(q).tail(n).array() += T.col(q).tail(n).array() * g.head(n);
          }
        }
      }
    }
  }
}

void SRGPairs::Write(double prefactor, Eigen::MatrixXd& result) const {
  Eigen::MatrixXd total = Eigen::MatrixXd::Zero(size(), nactive_);
  for (const Eigen::MatrixXd& sum : sums_) {
    if (sum.size() > 0) {
      total += sum;
    }
  }
  for (Index q = 0; q < nactive_; ++q) {
    for (Index p = q; p < size(); ++p) {
      const double value = prefactor * total(p, q);
      result(order_[p], order_[q]) = value;
      result(order_[q], order_[p]) = value;
    }
  }
}

}  // namespace xtp
}  // namespace votca
