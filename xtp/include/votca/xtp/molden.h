/*
 *            Copyright 2009-2020 The VOTCA Development Team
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
#ifndef VOTCA_XTP_MOLDEN_H
#define VOTCA_XTP_MOLDEN_H

// Local VOTCA includes
#include "votca/xtp/logger.h"
#include "votca/xtp/nto.h"
#include "votca/xtp/orbitals.h"
#include "votca/xtp/orbreorder.h"
#include "votca/xtp/qmtool.h"
#include <fstream>

namespace votca {
namespace xtp {
/// Sign convention of the spherical f and g functions in molden files.
/// standard: the molden format as written and read by most programs
/// (Molden, PySCF, Jmol, ...); orca: as ORCA's orca_2mkl -molden, with the
/// signs of f(m=+-3) and g(m=+-3,+-4) flipped.
enum class MoldenConvention { standard, orca };

class Molden {
 public:
  Molden(Logger& log) : log_(log) {};

  ~Molden() = default;

  /// MOs (closed shell: doubly occupied; UKS: alpha and beta blocks)
  void WriteFile(const std::string& filename, const Orbitals& orbitals) const;

  /// natural transition orbitals of one exciton: per spin channel the
  /// pairs with weight >= min_weight, holes (Occup 1) then particles
  /// (Occup 0), Ene = weight, Sym = hole_k / particle_k
  void WriteNTOFile(const std::string& filename, const Orbitals& orbitals,
                    const std::vector<NTOChannel>& ntos,
                    double min_weight = 0.01) const;

  void setBasissetInfo(const std::string& basisset_name,
                       const std::string& aux_basisset_name = "") {
    basisset_name_ = basisset_name;
    aux_basisset_name_ = aux_basisset_name;
  }

  void parseMoldenFile(const std::string& filename, Orbitals& orbitals) const;

  /// convention for writing, and the one assumed for reading files that do
  /// not state it (files written by VOTCA name theirs in the title). After
  /// reading, the orbitals are checked for orthonormality with VOTCA's
  /// overlap matrix; if they are orthonormal only in the other convention,
  /// that one is used (with a warning); if in neither, reading fails.
  void setConvention(MoldenConvention c) { convention_ = c; }
  MoldenConvention getConvention() const { return convention_; }
  static MoldenConvention ConventionFromString(const std::string& name);
  static std::string ToString(MoldenConvention c);

 private:
  // clang-format off
  Logger&  log_;

  std::array<Index,49>  multipliers_={{
            1, //s
            1,1,1, //p
            1,1,1,1,1, //d
            -1,1,1,1,1,1,-1, //f 
            -1,-1,1,1,1,1,1,-1,-1, //g
            -1,-1,-1,1,1,1,1,1,-1,-1,-1, //h
            -1,-1,-1,-1,1,1,1,1,1,-1,-1,-1,-1 //i
            }};
  std::array<Index, 49>  reorderList_={{
            0, //s
            1,-1,0, //p
            0,1,-1,2,-2, //d
            0,1,-1,2,-2,3,-3, //f 
            0,1,-1,2,-2,3,-3,4,-4, //g
            0,1,-1,2,-2,3,-3,4,-4,5,-5, //h
            0,1,-1,2,-2,3,-3,4,-4,5,-5,6,-6 //i
            }};
  // clang-format on
  MoldenConvention convention_ = MoldenConvention::standard;
  // orthonormality error below which the convention is accepted as is,
  // and above which reading fails
  static constexpr double kOrthonormalityOK = 1e-4;
  static constexpr double kOrthonormalityFail = 1e-2;
  std::array<Index, 49> Multipliers(MoldenConvention c) const;
  /// orthonormality error max|C^T S C - 1| of the MOs (both spins)
  double OrthonormalityError(const Orbitals& orbitals) const;
  std::string basisset_name_ = "";
  std::string aux_basisset_name_ = "";

  void writeAtoms(const Orbitals& orbitals, std::ofstream& outFile) const;
  void writeMOs(const Orbitals& orbitals, std::ofstream& outFile) const;
  void writeHeader(const Orbitals& orbitals, std::ofstream& outFile) const;
  void writeMOBlock(const Orbitals& orbitals, const Eigen::MatrixXd& C,
                    const Eigen::VectorXd& energies,
                    const Eigen::VectorXd& occupations, const std::string& spin,
                    const std::vector<std::string>& sym,
                    std::ofstream& outFile) const;
  void writeBasisSet(const Orbitals& orbitals, std::ofstream& outFile) const;

  std::string readAtoms(QMMolecule& mol, const std::string& units,
                        std::ifstream& input_file) const;
  // reads the MO coefficients in the order of the file (not reordered)
  std::string readMOs(Orbitals& orbitals, std::ifstream& input_file) const;
  void addBasissetInfo(Orbitals& orbitals) const;
};

}  // namespace xtp
}  // namespace votca

#endif  // VOTCA_XTP_MOLDEN_H
