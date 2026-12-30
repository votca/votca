// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <algorithm>
#include <map>
#include <memory>
#include <mutex>
#include <thread>

#include "../gwbse/qsgw_downfold.h"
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

  void UpdateSRG(const ExactPoles& poles, const Eigen::MatrixXd& modes,
                 const Eigen::VectorXd& w, double s, double factor,
                 const std::vector<char>& mask, Eigen::MatrixXd& result) const {
    if (!(s > 0.) || w.size() != levels_ ||
        (!mask.empty() && Index(mask.size()) != levels_)) {
      throw std::runtime_error("Invalid SRG flow, frequencies or pair mask");
    }
    Eigen::MatrixXd part = Eigen::MatrixXd::Zero(levels_, levels_);
    for (Index i = 0; i < levels_; ++i) {
      for (Index j = 0; j < levels_; ++j) {
        if (mask.empty() || mask[i] || mask[j]) result(i, j) = 0.;
      }
    }
    Panels(poles, modes,
           [&](const ExactPoles& p, const Eigen::MatrixXd& panel) {
             std::vector<Sigma_base::DiagPoleForm> forms;
             forms.reserve(levels_);
             for (Index i = 0; i < levels_; ++i) {
               forms.push_back({p, panel.col(i).data(), nullptr, factor});
             }
             QSGWUpdatePairs(forms, w, s, mask, part);
             result += part;
           });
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
