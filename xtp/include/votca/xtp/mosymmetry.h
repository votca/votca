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
#ifndef VOTCA_XTP_MOSYMMETRY_H
#define VOTCA_XTP_MOSYMMETRY_H

// Standard includes
#include <array>
#include <string>
#include <vector>

// Local VOTCA includes
#include "eigen.h"
#include "qmstate.h"

namespace votca {
namespace xtp {

class AOBasis;
class QMMolecule;
class Orbitals;

/**
 * Symmetry labels of orbitals and excited states in the largest subgroup of
 * D2h whose elements are the coordinate axes and planes of the input frame,
 * through the centre of nuclear charge (as most quantum-chemistry codes
 * label states in an abelian subgroup).
 *
 * An operation Q maps an AO onto the AOs of the same shell of the image
 * atom: chi_mu(Q^-1 (r - A')) = sum_nu T_nu,mu chi_nu(r - A'), with T
 * found from the AO values at a few probe points (exact for solid
 * harmonics). The representation of a set of orbitals C is then exact,
 * D(R) = C^T S R C, without a grid. Characters of states are taken from
 * these matrices (excitons: D_occ (x) D_virt, times the character of the
 * reference determinant for open shells).
 *
 * Linear molecules along z with a degenerate open shell (Pi radicals): the
 * UKS determinant occupies some combination of the pi pair, so it is only
 * symmetric under the planes through z turned by an angle phi. The planes
 * (and the other operations) are then turned by the phi that makes the
 * reference determinant symmetric (scan + refinement).
 *
 * Degenerate sets (energies within a tolerance) are labelled together: the
 * commuting matrices of the operations are diagonalized jointly in the set
 * and the labels of the set are joined, e.g. "B1+B2" for a Pi pair in C2v.
 * Labels follow the Mulliken convention with the C2 axis as z (C2v, C2h,
 * C2): if the molecule's C2 axis is x or y, the frame is permuted
 * cyclically so that it plays the role of z. "?" marks characters that are
 * not close to +-1 (geometry only approximately symmetric, or a degenerate
 * set cut by a window).
 */
class MOSymmetry {
 public:
  /// operations (besides E): coordinate sign flips (x, y, z)
  static constexpr std::array<std::array<int, 3>, 7> kOps = {
      {{-1, -1, 1},   // C2(z)
       {-1, 1, -1},   // C2(y)
       {1, -1, -1},   // C2(x)
       {-1, -1, -1},  // i
       {1, 1, -1},    // sigma(xy)
       {1, -1, 1},    // sigma(xz)
       {-1, 1, 1}}};  // sigma(yz)
  static const std::array<std::string, 7> kOpNames;

  /// tol: largest distance (bohr) of a mapped atom from its image; phi:
  /// the operations are turned by phi about the z axis (through the centre)
  MOSymmetry(const QMMolecule& mol, const AOBasis& basis, double tol = 5e-3,
             double phi = 0.0);

  /// all atoms on the z axis through the centre of nuclear charge
  static bool IsLinearAlongZ(const QMMolecule& mol, double tol = 5e-3);

  const std::string& GroupName() const { return group_; }
  bool IsTrivial() const { return ops_.empty(); }
  /// indices into kOps of the operations of the group
  const std::vector<Index>& Operations() const { return ops_; }

  /// coefficients of R psi for every column psi of C (AO basis)
  Eigen::MatrixXd Apply(Index op, const Eigen::MatrixXd& C) const;

  /// D(R) = C^T S P(R) C, one matrix per group operation
  std::vector<Eigen::MatrixXd> Representations(const Eigen::MatrixXd& C,
                                               const Eigen::MatrixXd& S) const;

  /// irrep of one character vector (one entry per group operation)
  std::string Label(const Eigen::VectorXd& chars) const;

  /// labels of a set of states from their representation matrices
  /// (rep[k](m, n) = <m|R_k|n>); states with energies within degen_tol form
  /// a set and get the joined labels of the set
  std::vector<std::string> LabelStates(const std::vector<Eigen::MatrixXd>& rep,
                                       const Eigen::VectorXd& energies,
                                       double degen_tol) const;

 private:
  struct ShellImage {
    Index from_start, to_start, nfunc, l;
  };
  std::vector<Index> ops_;
  std::string group_ = "C1";
  // per group operation: the shells and their images, and the AO transform
  // of each angular momentum
  std::vector<std::vector<ShellImage>> images_;
  std::vector<std::vector<Eigen::MatrixXd>> transform_;
  // axis permutation used for the names: role_[k] = input axis playing k
  std::array<Index, 3> role_ = {0, 1, 2};
};

/// labels of the (DFT) MOs of one spin channel; group returned in group
std::vector<std::string> MOSymmetryLabels(const Orbitals& orb, bool beta,
                                          std::string& group);

/// labels of the BSE states of a type (Singlet, Triplet, ExcitonUKS), from
/// the orbitals the BSE was solved in; group returned in group
std::vector<std::string> ExcitonSymmetryLabels(const Orbitals& orb,
                                               QMStateType type,
                                               std::string& group);

}  // namespace xtp
}  // namespace votca

#endif  // VOTCA_XTP_MOSYMMETRY_H
