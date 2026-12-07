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
#ifndef VOTCA_XTP_EXCITONTRANSITIONDIPOLES_H
#define VOTCA_XTP_EXCITONTRANSITIONDIPOLES_H

// Standard includes
#include <array>

// VOTCA includes
#include <votca/tools/property.h>

// Local VOTCA includes
#include "eigen.h"
#include "logger.h"
#include "qmstate.h"

namespace votca {
namespace xtp {

class Orbitals;

/**
 * Dipole matrix elements between BSE excitons of one spin type, for
 * excited-state absorption (S_i -> S_j, T_i -> T_j) and the unrelaxed
 * dipole change of each exciton. See Orbitals::CalcExcitonTransitionDipoles
 * for the definition. Used by the gwbse option bse.exciton_dipoles and the
 * xtp_tools tool excitondipoles.
 */
class ExcitonTransitionDipoles {
 public:
  ExcitonTransitionDipoles(const Orbitals& orb, const QMStateType& type,
                           Index nstates);

  const QMStateType& Type() const { return type_; }
  Index NumStates() const { return omega_.size(); }
  /// static BSE excitation energies of the states, Hartree
  const Eigen::VectorXd& Omega() const { return omega_; }
  /// <S_i|d|S_j> - delta_ij <0|d|0>, e*bohr
  Eigen::Vector3d Dipole(Index i, Index j) const {
    return Eigen::Vector3d(d_[0](i, j), d_[1](i, j), d_[2](i, j));
  }
  /// f_ij = 2/3 (Omega_j - Omega_i) |<S_i|d|S_j>|^2 (absorption i -> j for
  /// Omega_j > Omega_i); zero on the diagonal
  Eigen::MatrixXd OscillatorStrengths() const;

  /// table of the unrelaxed dipole changes and of all transitions i < j
  void Print(Logger& log) const;
  /// adds an exciton_dipoles element with state and transition entries
  void AddToProperty(tools::Property& parent) const;

 private:
  QMStateType type_;
  Eigen::VectorXd omega_;
  std::array<Eigen::MatrixXd, 3> d_;
};

}  // namespace xtp
}  // namespace votca

#endif  // VOTCA_XTP_EXCITONTRANSITIONDIPOLES_H
