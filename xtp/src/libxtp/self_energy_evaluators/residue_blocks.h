// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <algorithm>
#include <map>
#include <memory>
#include <mutex>
#include <numeric>
#include <stdexcept>
#include <thread>
#include <vector>

#include "../gwbse/srg_pairs.h"
#include "votca/xtp/sigma_base.h"
#include "votca/xtp/threecenter.h"

namespace votca {
namespace xtp {

// The orbital index is local to the QP window. Each column has pole
// ordering m + B*s. The integrals must stay in the current screening frame
// until the next PrepareScreening, just as for the RPA input energies.
class ResidueBlocks {
 public:
  void Prepare(const TCMatrix_gwbse& integrals, const Eigen::MatrixXd& modes,
               Index offset, Index levels, Index width) {
    slots_.clear();
    integrals_ = &integrals;
    offset_ = offset;
    levels_ = levels;
    width_ = width;
    if (Blocked()) {
      full_.resize(0, 0);
    } else {
      Fill(full_, modes, 0, modes.cols());
    }
  }

  bool Blocked() const { return width_ > 0; }

  Sigma_base::DiagPoleForm Form(const ExactPoles& poles,
                                const Eigen::MatrixXd& modes, Index level,
                                double factor) const {
    if (!Blocked()) {
      return {poles, full_.col(level).data(), nullptr, factor};
    }
    // Repeated root searches reuse the last column on this worker. Hold
    // ownership in the returned form so a second query cannot invalidate it.
    Slot* slot;
    {
      std::lock_guard<std::mutex> guard(mutex_);
      slot = &slots_[std::this_thread::get_id()];
    }
    if (slot->level != level) {
      auto column = std::make_shared<Eigen::MatrixXd>();
      column->noalias() = (*integrals_)[offset_ + level] * modes;
      slot->column = std::move(column);
      slot->level = level;
    }
    return {poles, slot->column->data(), nullptr, factor, slot->column};
  }

  Eigen::MatrixXd OffDiagonal(const ExactPoles& poles,
                              const Eigen::MatrixXd& modes,
                              const Eigen::VectorXd& w) const {
    if (!Blocked()) {
      return exact_pole_sums::OffDiagonal(poles, full_, w);
    }
    Eigen::MatrixXd sum = Eigen::MatrixXd::Zero(levels_, levels_);
    Panels(poles, modes,
           [&](const ExactPoles& p, const Eigen::MatrixXd& panel) {
             sum += exact_pole_sums::OffDiagonal(p, panel, w);
           });
    return sum;
  }

  // The poles z = e_m -/+ Omega_s of one internal level m are ordered in s.
  // SRGPairs needs many poles of similar energy at a time, so that the blocks
  // consist of a few internal levels with all modes here. This also reads the
  // integrals only once.
  void UpdateSRG(const ExactPoles& poles, const Eigen::MatrixXd& modes,
                 const Eigen::VectorXd& w, double s, double factor,
                 const std::vector<char>& mask, Eigen::MatrixXd& result) const {
    if (!(s > 0.) || w.size() != levels_ ||
        (!mask.empty() && Index(mask.size()) != levels_)) {
      throw std::runtime_error("Invalid SRG flow, frequencies or pair mask");
    }
    {
      // release the columns of the diagonal queries
      std::lock_guard<std::mutex> guard(mutex_);
      slots_.clear();
    }
    const Index B = poles.nlevels();
    const Index S = poles.nmodes();
    const Index nblock = std::min(B, LevelsPerBlock(B, S));
    SRGPairs pairs(w, s, mask);
    Eigen::MatrixXd R;
    for (Index first = 0; first < B; first += nblock) {
      const Index n = std::min(nblock, B - first);
      // poles of the block in ascending order, i = m + n s
      Eigen::VectorXd z(n * S);
      for (Index mode = 0; mode < S; ++mode) {
        for (Index m = 0; m < n; ++m) {
          z(m + n * mode) =
              poles.energies(first + m) +
              ((first + m < poles.n_occ) ? -1.0 : 1.0) * poles.omegas(mode);
        }
      }
      std::vector<Index> order(z.size());
      std::iota(order.begin(), order.end(), Index(0));
      std::sort(order.begin(), order.end(),
                [&](Index a, Index b) { return z(a) < z(b); });
      Eigen::VectorXd z_sorted(z.size());
      for (Index i = 0; i < z.size(); ++i) {
        z_sorted(i) = z(order[i]);
      }
      R.resize(z.size(), levels_);
      // several external levels at a time for the matrix product
      const Index nlevels = std::max<Index>(8, 64 / n);
      const Index nchunks = (levels_ + nlevels - 1) / nlevels;
#pragma omp parallel for schedule(dynamic)
      for (Index chunk = 0; chunk < nchunks; ++chunk) {
        const Index begin = chunk * nlevels;
        const Index end = std::min(levels_, begin + nlevels);
        Eigen::MatrixXd rows(modes.rows(), n * (end - begin));
        for (Index k = begin; k < end; ++k) {
          rows.middleCols(n * (k - begin), n) =
              (*integrals_)[offset_ + pairs.Level(k)]
                  .middleRows(first, n)
                  .transpose();
        }
        const Eigen::MatrixXd residues = modes.transpose() * rows;
        for (Index k = begin; k < end; ++k) {
          for (Index i = 0; i < R.rows(); ++i) {
            const Index p = order[i];
            R(i, k) = residues(p / n, n * (k - begin) + p % n);
          }
        }
      }
      pairs.Add(z_sorted, Eigen::VectorXd::Ones(z.size()), R);
    }
    pairs.Write(factor, result);
  }

 private:
  void Fill(Eigen::MatrixXd& panel, const Eigen::MatrixXd& modes, Index first,
            Index count) const {
    const Index B = integrals_->nsize();
    panel.resize(B * count, levels_);
#pragma omp parallel for schedule(static)
    for (Index i = 0; i < levels_; ++i) {
      Eigen::Map<Eigen::MatrixXd>(panel.col(i).data(), B, count).noalias() =
          (*integrals_)[offset_ + i] * modes.middleCols(first, count);
    }
  }

  // At least the memory of width_ modes for all internal levels. SRGPairs is
  // efficient from about 1e5 poles at a time, which are used if they do not
  // need more than 2 GB.
  Index LevelsPerBlock(Index B, Index S) const {
    const Index modes = std::max<Index>(1, S);
    const Index affordable = 250000000 / (modes * levels_);
    return std::max<Index>(
        {1, width_ * B / modes, std::min(affordable, 100000 / modes + 1)});
  }

  template <class F>
  void Panels(const ExactPoles& poles, const Eigen::MatrixXd& modes,
              F consume) const {
    if (!Blocked()) {
      consume(poles, full_);
      return;
    }
    Eigen::MatrixXd panel;
    for (Index j = 0; j < poles.nmodes();) {
      const Index count = std::min(width_, poles.nmodes() - j);
      Fill(panel, modes, j, count);
      const Eigen::VectorXd omega = poles.omegas.segment(j, count);
      consume(ExactPoles{poles.energies, poles.n_occ, omega, poles.eta}, panel);
      j += count;
    }
  }

  struct Slot {
    Index level = -1;
    std::shared_ptr<const Eigen::MatrixXd> column;
  };
  mutable std::mutex mutex_;
  mutable std::map<std::thread::id, Slot> slots_;
  const TCMatrix_gwbse* integrals_ = nullptr;
  Index offset_ = 0, levels_ = 0, width_ = 0;
  Eigen::MatrixXd full_;
};

}  // namespace xtp
}  // namespace votca
