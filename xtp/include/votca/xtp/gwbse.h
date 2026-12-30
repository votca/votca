/*
 *            Copyright 2009-2022 The VOTCA Development Team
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
#ifndef VOTCA_XTP_GWBSE_H
#define VOTCA_XTP_GWBSE_H

// Standard includes
#include <fstream>
#include <utility>

// VOTCA includes
#include <votca/tools/property.h>

// Local VOTCA includes
#include "bse.h"
#include "bse_uks.h"
#include "eigen.h"
#include "environmentscreening.h"
#include "gw.h"
#include "gw_uks.h"
#include "inactivescreening.h"
#include "logger.h"
#include "qmfragment.h"

namespace votca {
namespace xtp {
class Orbitals;
class AOBasis;
/**
 * \brief Electronic excitations from GW-BSE
 *
 * Evaluates electronic excitations in molecular systems based on
 * many-body Green's functions theory within the GW approximation and
 * the Bethe-Salpeter equation. Requires molecular orbitals
 *
 *  B. Baumeier, Y. Ma, D. Andrienko, M. Rohlfing
 *  J. Chem. Theory Comput. 8, 997-1002 (2012)
 *
 *  B. Baumeier, D. Andrienko, M. Rohlfing
 *  J. Chem. Theory Comput. 8, 2790-2795 (2012)
 *
 */

class GWBSE {
 public:
  GWBSE(Orbitals& orbitals) : orbitals_(orbitals) {};
  void Initialize(tools::Property& options);

  std::string Identify() { return "gwbse"; }

  void setLogger(Logger* pLog) { pLog_ = pLog; }

  // Screen GW and BSE by a static polarizable environment (embedded
  // GW-BSE). R is built in Evaluate, once the auxiliary basis and its
  // metric exist. Closed shell only.
  void setScreeningEnvironment(const ScreeningEnvironment& env) {
    environment_ = env;
  }

  /// Static screening by the inactive region of a projection-based
  /// embedding (InactiveScreening::Prepare, from the full reference MOs).
  /// Its mode must match the gwbse option inactive_screening.
  void setInactiveScreening(InactiveScreeningInput input) {
    inactive_ = std::move(input);
  }

  bool Evaluate();

  void addoutput(tools::Property& summary);

  /// Core levels of the molecule in orb (corelevels.xml; none with ECPs;
  /// for a projection-based embedding the cores of the active atoms), as
  /// ignore_corelevels excludes them (also used by the task tddft)
  static Index CountCoreLevels(const Orbitals& orb);

 private:
  Eigen::MatrixXd CalculateVXC(const AOBasis& dftbasis);
  std::pair<Eigen::MatrixXd, Eigen::MatrixXd> CalculateVXCSpinResolved(
      const AOBasis& dftbasis);
  Logger* pLog_;
  Orbitals& orbitals_;
  // program tasks

  bool do_gw_ = false;
  bool compute_qp_hamiltonian_ = true;
  bool do_bse_singlets_ = false;
  bool do_bse_triplets_ = false;
  bool do_dynamical_screening_bse_ = false;
  bool do_bse_exciton_uks_ = false;
  // bse.exciton_dipoles: dipoles between the lowest N excitons (0 = off)
  Index exciton_dipole_states_ = 0;

  // options for own Vxc calculation
  std::string functional_;
  std::string grid_;

  GW::options gwopt_;
  BSE::options bseopt_;

  std::string sigma_plot_states_;
  // frozen-core GW (rpamin > 0): include the exchange with the core levels
  // in Sigma_x (gw.core_exchange)
  bool core_exchange_ = true;
  Index sigma_plot_steps_;
  double sigma_plot_spacing_;
  std::string sigma_plot_filename_;

  bool do_sigma_dump_ = false;
  GW::sigma_dump_options sigma_dump_opt_;

  // basis sets
  std::string auxbasis_name_;
  std::string dftbasis_name_;

  std::vector<QMFragment<BSE_Population> > fragments_;

  ScreeningEnvironment environment_;
  InactiveScreeningInput::Mode inactive_mode_ =
      InactiveScreeningInput::Mode::None;
  double inactive_chunk_bytes_ = 0.0;     // 0: from the --memory budget
  double inactive_virtual_cutoff_ = 0.0;  // Ha above the LUMO; 0: all
  // stream_rpa: occupied levels below the QP/BSE windows are not stored;
  // their response is streamed (InactiveScreening::Responses). For UKS the
  // same number of levels in both spin channels; C and homo of the channel,
  // the response with the closed-shell factor 4 (UKS: times 1/2 per spin)
  bool stream_rpa_ = false;
  Index streamed_holes_ = 0;
  Eigen::MatrixXd StreamedResponse(const AOBasis& auxbasis,
                                   const AOBasis& dftbasis,
                                   const TCMatrix_gwbse& Mmn,
                                   const Eigen::MatrixXd& C, Index homo,
                                   const Eigen::VectorXd& rpa_energies,
                                   const std::vector<double>& frequencies,
                                   std::vector<Eigen::MatrixXd>& Y) const;
  InactiveScreeningInput inactive_;
};
}  // namespace xtp
}  // namespace votca

#endif  // VOTCA_XTP_GWBSE_H
