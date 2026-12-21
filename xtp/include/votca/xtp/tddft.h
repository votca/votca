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
#ifndef VOTCA_XTP_TDDFT_H
#define VOTCA_XTP_TDDFT_H

// Standard includes
#include <string>
#include <vector>

// VOTCA includes
#include <votca/tools/property.h>

// Local VOTCA includes
#include "logger.h"
#include "orbitals.h"

namespace votca {
namespace xtp {

/**
 * \brief Linear-response TDDFT on the DFT orbitals of an orb file
 *
 * Adiabatic TDDFT (LDA, GGA, global hybrids; full response or TDA) for
 * closed shells (singlets and/or triplets) and unrestricted references.
 * The TDDFT matrices have the structure of the BSE with the Kohn-Sham
 * energies in place of the quasiparticle energies and a_x v in place of W,
 * plus the xc kernel: the BSE classes are driven with these inputs (RI
 * integrals in the auxiliary basis, a screening with all eigenvalues a_x in
 * the unrotated frame) and TDDFTKernel adds f_xc. The work is done on a
 * copy of the orbitals; the results go to Orbitals::TDDFT(), so BSE data
 * in the same file are not touched.
 */
class TDDFT {
 public:
  explicit TDDFT(Orbitals& orbitals) : orbitals_(orbitals) {}

  void setLogger(Logger* log) { pLog_ = log; }
  void Initialize(tools::Property& options);
  bool Evaluate();
  /// summary of the excitations (a TDDFT element with tddft_singlets,
  /// tddft_triplets or tddft_uks levels, as the BSE levels)
  void addoutput(tools::Property& summary) const;

 private:
  struct Level {
    double omega = 0.0;  // Hartree
    double f = 0.0;
    double s2 = 0.0;
    bool has_f = false;
    bool has_s2 = false;
    std::string sym;
  };
  struct Block {
    std::string name;
    std::string point_group;
    std::vector<Level> levels;
  };

  Orbitals& orbitals_;
  Logger* pLog_ = nullptr;

  Index nroots_ = 10;
  bool tda_ = false;
  bool singlets_ = true;
  bool triplets_ = false;
  Index vmin_ = 0;
  bool ignore_corelevels_ = false;
  Index cmax_ = -1;
  std::string auxbasis_name_;
  std::string grid_;
  std::string davidson_correction_ = "DPR";
  std::string davidson_tolerance_ = "normal";
  std::string davidson_update_ = "safe";
  Index davidson_maxiter_ = 50;
  double print_weight_ = 0.1;

  double reference_s2_ = 0.0;
  std::vector<Block> results_;
};

}  // namespace xtp
}  // namespace votca

#endif  // VOTCA_XTP_TDDFT_H
