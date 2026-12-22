#include "orb2mol.h"

#include "votca/xtp/molden.h"
#include "votca/xtp/nto.h"
#include "votca/xtp/qmstate.h"
#include <boost/format.hpp>

namespace votca {
namespace xtp {

void Orb2Mol::ParseOptions(const tools::Property& options) {

  nto_state_ = options.get(".nto").as<std::string>();
  convention_ = options.get(".convention").as<std::string>();
  nto_min_weight_ = options.get(".nto_min_weight").as<double>();
  tddft_ = options.ifExistsReturnElseReturnDefault<bool>(".tddft", false);
  moldenfile_ = job_name_ + ".molden.input";
  orbfile_ = job_name_ + ".orb";
  xyzfile_ = job_name_ + ".xyz";
}

bool Orb2Mol::Run() {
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

  XTP_LOG(Log::error, log_) << "Start parsing" << std::flush;

  Molden writer(log_);
  writer.setConvention(Molden::ConventionFromString(convention_));
  if (nto_state_.empty() || nto_state_ == "none") {
    writer.WriteFile(moldenfile_, orbitals);
  } else {
    const QMState state(nto_state_);
    const std::string file = job_name_ + "_nto_" + state.ToString() + ".molden";
    const std::vector<NTOChannel> ntos =
        ExcitonNTOs(orbitals, state.Type(), state.StateIdx());
    XTP_LOG(Log::error, log_) << "NTOs of " << state.ToLongString() << ": "
                              << NTOSummary(ntos) << std::flush;
    writer.WriteNTOFile(file, orbitals, ntos, nto_min_weight_);
  }

  XTP_LOG(Log::error, log_) << "Done parsing \n" << std::flush;

  return true;
}

}  // namespace xtp
}  // namespace votca
