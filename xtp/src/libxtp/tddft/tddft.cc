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

// Linear-response TDDFT (task tddft).
//
// The TDDFT matrices of a hybrid functional,
//
//   A_ia,jb = (e_a - e_i) d + (ia|jb) - a_x (ij|ab) + (ia|f_xc|jb),
//   B_ia,jb =                 (ia|jb) - a_x (ib|ja) + (ia|f_xc|jb),
//
// (per spin; closed shells with the singlet/triplet spin factors) have the
// structure of the BSE with the quasiparticle energies replaced by the
// Kohn-Sham energies and the screened interaction W by a_x v, plus f_xc.
// The BSE classes provide the first two parts with these inputs (Hqp, a
// screening with all eigenvalues a_x in the frame of the auxiliary basis);
// TDDFTKernel adds f_xc. Solvers, normalisation, <S^2>, transition dipoles,
// symmetry labels and the printout are those of the BSE. They act on a copy
// of the orbitals, whose BSE slots receive the roots; the results are then
// moved to Orbitals::TDDFT().

// Third party includes
#include <boost/format.hpp>

// VOTCA includes
#include <votca/tools/constants.h>

// Local VOTCA includes
#include "votca/xtp/basisset.h"
#include "votca/xtp/bse.h"
#include "votca/xtp/bse_uks.h"
#include "votca/xtp/citations.h"
#include "votca/xtp/gwbse.h"
#include "votca/xtp/mosymmetry.h"
#include "votca/xtp/qmstate.h"
#include "votca/xtp/tddft.h"
#include "votca/xtp/tddft_kernel.h"
#include "votca/xtp/threecenter.h"
#include "votca/xtp/vxc_potential.h"

namespace votca {
namespace xtp {

void TDDFT::Initialize(tools::Property& options) {
  auto get = [&](const std::string& key, auto def) {
    return options.ifExistsReturnElseReturnDefault<decltype(def)>(key, def);
  };
  nroots_ = get(".nroots", Index(10));
  tda_ = get(".tda", false);
  const std::string spin = get(".spin", std::string("singlets"));
  singlets_ = (spin == "singlets" || spin == "both");
  triplets_ = (spin == "triplets" || spin == "both");
  if (!singlets_ && !triplets_) {
    throw std::runtime_error(
        "tddft.spin must be singlets, triplets or both, not '" + spin + "'");
  }
  vmin_ = get(".vmin", Index(0));
  ignore_corelevels_ = get(".ignore_corelevels", false);
  cmax_ = get(".cmax", Index(-1));
  print_weight_ = get(".print_weight", 0.1);
  davidson_correction_ = get(".davidson.correction", std::string("DPR"));
  davidson_tolerance_ = get(".davidson.tolerance", std::string("normal"));
  davidson_update_ = get(".davidson.update", std::string("safe"));
  davidson_maxiter_ = get(".davidson.maxiter", Index(50));

  // the auxiliary basis and grid of the DFT run unless given
  const std::string aux = get(".auxbasisset", std::string(""));
  if (!aux.empty()) {
    auxbasis_name_ = aux;
  } else if (orbitals_.hasAuxbasisName()) {
    auxbasis_name_ = orbitals_.getAuxbasisName();
  } else {
    auxbasis_name_ = "aux-" + orbitals_.getDFTbasisName();
    try {
      BasisSet b;
      b.Load(auxbasis_name_);
    } catch (std::runtime_error&) {
      throw std::runtime_error(
          "tddft: no auxiliary basis from the DFT run and none given "
          "(tddft.auxbasisset), and there is no " +
          auxbasis_name_);
    }
  }
  const std::string grid = get(".integration_grid", std::string(""));
  if (!grid.empty()) {
    grid_ = grid;
  } else if (!orbitals_.getXCGrid().empty()) {
    grid_ = orbitals_.getXCGrid();
  } else {
    grid_ = "medium";
  }
}

bool TDDFT::Evaluate() {
  citations::Cite("Casida:1995");
  if (pLog_ == nullptr) {
    throw std::runtime_error("TDDFT: no logger set");
  }
  Logger& log = *pLog_;
  const std::string functional = orbitals_.getXCFunctionalName();
  if (functional.empty()) {
    throw std::runtime_error(
        "tddft: the orb file holds no exchange-correlation functional");
  }
  if (!orbitals_.hasMOs()) {
    throw std::runtime_error("tddft: the orb file holds no orbitals");
  }
  const bool uks = orbitals_.hasUnrestrictedOrbitals();
  const Index nmo = orbitals_.MOs().eigenvalues().size();
  const Index cmax = (cmax_ < 0) ? nmo - 1 : cmax_;
  const Index homo_a = orbitals_.getHomoAlpha();
  const Index homo_b = uks ? orbitals_.getHomoBeta() : homo_a;
  // frozen core: the core levels (as GW-BSE's ignore_corelevels counts them)
  // leave the excitation space and the three-center integrals
  const Index ncore =
      ignore_corelevels_ ? GWBSE::CountCoreLevels(orbitals_) : 0;
  const Index vmin = std::max(vmin_, ncore);
  if (vmin < 0 || vmin > std::min(homo_a, homo_b) ||
      cmax <= std::max(homo_a, homo_b) || cmax >= nmo) {
    throw std::runtime_error("tddft: vmin/cmax outside the orbitals");
  }
  // throws for a functional libxc does not know (e.g. from another code)
  const double ax = Vxc_Potential<Vxc_Grid>::getExactExchange(functional);

  XTP_LOG(Log::error, log) << TimeStamp() << " Linear-response TDDFT ("
                           << functional << ", exact exchange a_x = " << ax
                           << ", " << (tda_ ? "TDA" : "full response") << ", "
                           << (uks ? "unrestricted" : "restricted")
                           << ") on DFT orbitals " << vmin << " to " << cmax
                           << std::flush;
  if (ignore_corelevels_) {
    XTP_LOG(Log::error, log)
        << TimeStamp() << " Ignoring " << ncore
        << " core levels (frozen core in the excitation space)" << std::flush;
  }
  XTP_LOG(Log::error, log)
      << TimeStamp() << " Auxiliary basis " << auxbasis_name_
      << ", xc kernel on grid " << grid_
      << "; BSE machinery with Kohn-Sham energies and a_x v for W"
      << std::flush;
  if (orbitals_.isQSGW()) {
    XTP_LOG(Log::error, log)
        << TimeStamp()
        << " The orb file holds QSGW orbitals; TDDFT uses the DFT orbitals"
        << std::flush;
  }

  // the BSE machinery works on a copy with the DFT orbitals as BSE orbitals
  Orbitals work = orbitals_;
  work.setQSGW(false);
  work.SetupAuxBasis(auxbasis_name_);
  work.setBSEindices(vmin, cmax);
  work.setTDAApprox(tda_);
  const AOBasis& dftbasis = work.getDftBasis();
  const AOBasis& auxbasis = work.getAuxBasis();

  // the three-center integrals, energies and "QP"/"RPA" windows of the BSE
  // machinery span vmin..cmax only (no RPA, no GW)
  auto window = [&](const Eigen::VectorXd& e) {
    return Eigen::VectorXd(e.segment(vmin, cmax - vmin + 1));
  };
  auto fill_options = [&](auto& o) {
    o.useTDA = tda_;
    o.rpamin = vmin;
    o.rpamax = cmax;
    o.qpmin = vmin;
    o.qpmax = cmax;
    o.vmin = vmin;
    o.cmax = cmax;
    o.nmax = nroots_;
    o.davidson_correction = davidson_correction_;
    o.davidson_tolerance = davidson_tolerance_;
    o.davidson_update = davidson_update_;
    o.davidson_maxiter = davidson_maxiter_;
    o.min_print_weight = print_weight_;
    o.use_Hqp_offdiag = false;
    o.max_dyn_iter = 0;
    o.dyn_tolerance = 0.0;
  };

  XTP_LOG(Log::error, log) << TimeStamp()
                           << " TDDFT: xc kernel on the integration grid"
                           << std::flush;
  const TDDFTKernel kernel(
      work.QMAtoms(), dftbasis, functional, grid_, work.MOs().eigenvectors(),
      uks ? work.MOs_beta().eigenvectors() : work.MOs().eigenvectors(), homo_a,
      homo_b, vmin, cmax);

  Orbitals::TDDFTData data;
  data.vmin = vmin;
  data.cmax = cmax;
  data.tda = tda_;
  data.functional = functional;
  data.auxbasis = auxbasis_name_;
  data.grid = grid_;
  results_.clear();
  reference_s2_ = uks ? work.GroundStateSpinSquared() : 0.0;

  // levels for the summary, from the BSE slots of the copy
  auto collect = [&](const std::string& name, const QMStateType& type,
                     const tools::EigenSystem& es, bool with_f, bool with_s2) {
    Block b;
    b.name = name;
    const std::vector<std::string> sym =
        ExcitonSymmetryLabels(work, type, b.point_group);
    Eigen::VectorXd f, s2;
    if (with_f) {
      f = work.Oscillatorstrengths(type);
    }
    if (with_s2) {
      s2 = work.ExcitonUKSSpinSquared();
    }
    for (Index i = 0; i < es.eigenvalues().size(); ++i) {
      Level l;
      l.omega = es.eigenvalues()(i);
      l.has_f = with_f && i < f.size();
      l.f = l.has_f ? f(i) : 0.0;
      l.has_s2 = with_s2 && i < s2.size();
      l.s2 = l.has_s2 ? s2(i) : 0.0;
      l.sym = i < Index(sym.size()) ? sym[i] : std::string("?");
      b.levels.push_back(l);
    }
    results_.push_back(b);
  };

  if (uks) {
    TCMatrix_gwbse_spin Mmn;
    Mmn.alpha.Initialize(auxbasis.AOBasisSize(), vmin, cmax, vmin, cmax);
    Mmn.beta.Initialize(auxbasis.AOBasisSize(), vmin, cmax, vmin, cmax);
    XTP_LOG(Log::error, log)
        << TimeStamp() << " TDDFT: alpha and beta Mmn (RI)" << std::flush;
    Mmn.alpha.Fill(auxbasis, dftbasis, work.MOs().eigenvectors());
    Mmn.beta.Fill(auxbasis, dftbasis, work.MOs_beta().eigenvectors());
    const Index naux = Mmn.alpha.auxsize();

    BSE_UKS::options o;
    fill_options(o);
    const Eigen::VectorXd ea = window(work.MOs().eigenvalues());
    const Eigen::VectorXd eb = window(work.MOs_beta().eigenvalues());
    BSE_UKS bse(log, Mmn);
    bse.configure_with_precomputed_screening(
        o, homo_a, homo_b, ea, eb, Eigen::MatrixXd(ea.asDiagonal()),
        Eigen::MatrixXd(eb.asDiagonal()), Eigen::VectorXd::Constant(naux, ax),
        Eigen::MatrixXd::Identity(naux, naux));
    bse.setTDDFTKernel(&kernel);
    bse.Solve_excitons_uks(work);
    XTP_LOG(Log::error, log)
        << TimeStamp() << " Solved unrestricted TDDFT" << std::flush;
    bse.Analyze_excitons_uks({}, work);
    data.uks = work.BSEUKS();
    data.transition_dipoles = work.TransitionDipoles();
    collect("tddft_uks", QMStateType(QMStateType::ExcitonUKS), data.uks, true,
            true);
  } else {
    TCMatrix_gwbse Mmn;
    Mmn.Initialize(auxbasis.AOBasisSize(), vmin, cmax, vmin, cmax);
    XTP_LOG(Log::error, log) << TimeStamp() << " TDDFT: Mmn (RI)" << std::flush;
    Mmn.Fill(auxbasis, dftbasis, work.MOs().eigenvectors());
    const Index naux = Mmn.auxsize();

    BSE::options o;
    fill_options(o);
    o.homo = homo_a;
    const Eigen::VectorXd e = window(work.MOs().eigenvalues());
    BSE bse(log, Mmn);
    bse.configure_with_precomputed_screening(
        o, e, Eigen::MatrixXd(e.asDiagonal()),
        Eigen::VectorXd::Constant(naux, ax));
    bse.setTDDFTKernel(&kernel);
    if (triplets_) {
      bse.Solve_triplets(work);
      XTP_LOG(Log::error, log)
          << TimeStamp() << " Solved TDDFT for triplets" << std::flush;
      bse.Analyze_triplets({}, work);
      data.triplets = work.BSETriplets();
      collect("tddft_triplets", QMStateType(QMStateType::Triplet),
              data.triplets, false, false);
    }
    if (singlets_) {
      bse.Solve_singlets(work);
      XTP_LOG(Log::error, log)
          << TimeStamp() << " Solved TDDFT for singlets" << std::flush;
      bse.Analyze_singlets({}, work);
      data.singlets = work.BSESinglets();
      data.transition_dipoles = work.TransitionDipoles();
      collect("tddft_singlets", QMStateType(QMStateType::Singlet),
              data.singlets, true, false);
    }
  }
  orbitals_.TDDFT() = data;
  XTP_LOG(Log::error, log) << TimeStamp() << " TDDFT: f_xc applied to "
                           << kernel.Applications() << " vectors in "
                           << kernel.Seconds() << " s (" << kernel.GridPoints()
                           << " grid points)" << std::flush;
  return true;
}

void TDDFT::addoutput(tools::Property& summary) const {
  const double hrt2ev = tools::conv::hrt2ev;
  const Orbitals::TDDFTData& data = orbitals_.TDDFT();
  tools::Property& top = summary.add("TDDFT", "");
  top.setAttribute("units", "eV");
  top.setAttribute("functional", data.functional);
  top.setAttribute("tda", data.tda ? "true" : "false");
  top.setAttribute("auxbasis", data.auxbasis);
  top.setAttribute("grid", data.grid);
  for (const Block& b : results_) {
    tools::Property& block = top.add(b.name, "");
    block.setAttribute("point_group", b.point_group);
    if (b.name == "tddft_uks") {
      block.setAttribute("reference_S2",
                         (boost::format("%1$.6f") % reference_s2_).str());
    }
    for (std::size_t i = 0; i < b.levels.size(); ++i) {
      const Level& l = b.levels[i];
      tools::Property& level = block.add("level", "");
      level.setAttribute("number", Index(i) + 1);
      level.add("omega",
                (boost::format("%1$+1.6f ") % (l.omega * hrt2ev)).str());
      if (l.has_s2) {
        level.add("S2", (boost::format("%1$.6f") % l.s2).str());
      }
      level.add("sym", l.sym);
      if (l.has_f) {
        level.add("f", (boost::format("%1$+1.6f ") % l.f).str());
      }
    }
  }
}

}  // namespace xtp
}  // namespace votca
