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
#ifndef VOTCA_XTP_EXCITONDIPOLES_H
#define VOTCA_XTP_EXCITONDIPOLES_H

// Local VOTCA includes
#include "votca/xtp/logger.h"
#include "votca/xtp/qmtool.h"

namespace votca {
namespace xtp {

/// Dipoles between BSE excitons from an existing .orb file: state-to-state
/// transition dipoles and oscillator strengths (excited-state absorption)
/// and the unrelaxed dipole change of each state, written to XML and the log.
class ExcitonDipoles final : public QMTool {
 public:
  ExcitonDipoles() = default;
  ~ExcitonDipoles() = default;

  std::string Identify() const { return "excitondipoles"; }

 protected:
  void ParseOptions(const tools::Property& options);
  bool Run();

 private:
  std::string orbfile_;
  std::string outfile_;
  std::string spin_;
  bool tddft_ = false;
  Index nstates_ = 0;
  Logger log_;
};

}  // namespace xtp
}  // namespace votca

#endif  // VOTCA_XTP_EXCITONDIPOLES_H
