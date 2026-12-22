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
#include <fstream>
#include <vector>

// Local VOTCA includes
#include "excitondipoles.h"
#include "votca/xtp/excitontransitiondipoles.h"
#include "votca/xtp/orbitals.h"

namespace votca {
namespace xtp {

void ExcitonDipoles::ParseOptions(const tools::Property& options) {
  orbfile_ = options.ifExistsReturnElseReturnDefault<std::string>(
      ".input", job_name_ + ".orb");
  outfile_ = options.ifExistsReturnElseReturnDefault<std::string>(
      ".output", job_name_ + "_excitondipoles.xml");
  spin_ = options.get(".spin").as<std::string>();
  nstates_ = options.get(".nstates").as<Index>();
  tddft_ = options.ifExistsReturnElseReturnDefault<bool>(".tddft", false);
}

bool ExcitonDipoles::Run() {
  log_.setReportLevel(Log::current_level);
  log_.setMultithreading(true);
  log_.setCommonPreface("\n... ...");

  Orbitals orbitals;
  XTP_LOG(Log::error, log_) << "Loading data from " << orbfile_ << std::flush;
  orbitals.ReadFromCpt(orbfile_);
  if (tddft_) {
    XTP_LOG(Log::error, log_) << "Using the TDDFT excitations" << std::flush;
    orbitals = orbitals.TDDFTView();
  }

  std::vector<QMStateType> types;
  if (orbitals.hasUnrestrictedOrbitals()) {
    // open shell: the UKS excitons, whatever spin says
    if (!orbitals.hasBSEUKS()) {
      throw std::runtime_error("excitondipoles: no UKS BSE excitons in " +
                               orbfile_);
    }
    XTP_LOG(Log::error, log_)
        << "Unrestricted reference: UKS excitons (option spin ignored)"
        << std::flush;
    types.push_back(QMStateType(QMStateType::ExcitonUKS));
  } else if (spin_ == "singlet" || spin_ == "all") {
    if (!orbitals.hasBSESinglets()) {
      throw std::runtime_error("excitondipoles: no BSE singlets in " +
                               orbfile_);
    }
    types.push_back(QMStateType(QMStateType::Singlet));
  }
  if (!orbitals.hasUnrestrictedOrbitals() &&
      (spin_ == "triplet" || spin_ == "all")) {
    if (!orbitals.hasBSETriplets()) {
      throw std::runtime_error("excitondipoles: no BSE triplets in " +
                               orbfile_);
    }
    types.push_back(QMStateType(QMStateType::Triplet));
  }
  if (orbitals.isQSGW()) {
    XTP_LOG(Log::error, log_)
        << "QSGW run: dipoles in the QSGW-rotated orbitals" << std::flush;
  }

  tools::Property root;
  tools::Property& out = root.add("excitondipoles", "");
  out.setAttribute("orbfile", orbfile_);
  out.setAttribute("excitations", tddft_ ? "TDDFT" : "BSE");
  out.setAttribute("bse", orbitals.getTDAApprox() ? "TDA" : "full");
  for (const QMStateType& type : types) {
    ExcitonTransitionDipoles dipoles(orbitals, type, nstates_);
    dipoles.Print(log_);
    dipoles.AddToProperty(out);
  }

  std::ofstream ofs(outfile_);
  if (!ofs.is_open()) {
    throw std::runtime_error("excitondipoles: cannot write " + outfile_);
  }
  ofs << out;
  XTP_LOG(Log::error, log_) << "Wrote " << outfile_ << std::flush;
  return true;
}

}  // namespace xtp
}  // namespace votca
