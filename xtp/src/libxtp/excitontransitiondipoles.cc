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

// Third party includes
#include <boost/format.hpp>

// VOTCA includes
#include <votca/tools/constants.h>

// Local VOTCA includes
#include "votca/xtp/excitontransitiondipoles.h"
#include "votca/xtp/orbitals.h"

namespace votca {
namespace xtp {

ExcitonTransitionDipoles::ExcitonTransitionDipoles(const Orbitals& orb,
                                                   const QMStateType& type,
                                                   Index nstates)
    : type_(type) {
  d_ = orb.CalcExcitonTransitionDipoles(type, nstates);
  const Index n = d_[0].rows();
  const Eigen::VectorXd& all =
      (type == QMStateType::ExcitonUKS)
          ? orb.BSEUKS().eigenvalues()
          : ((type == QMStateType::Singlet) ? orb.BSESinglets().eigenvalues()
                                            : orb.BSETriplets().eigenvalues());
  omega_ = all.head(n);
}

Eigen::MatrixXd ExcitonTransitionDipoles::OscillatorStrengths() const {
  const Index n = NumStates();
  Eigen::MatrixXd f = Eigen::MatrixXd::Zero(n, n);
  for (Index i = 0; i < n; ++i) {
    for (Index j = 0; j < n; ++j) {
      if (i != j) {
        f(i, j) =
            2.0 / 3.0 * (omega_(j) - omega_(i)) * Dipole(i, j).squaredNorm();
      }
    }
  }
  return f;
}

void ExcitonTransitionDipoles::Print(Logger& log) const {
  const double hrt2ev = tools::conv::hrt2ev;
  const std::string s = type_.ToString();  // "s" or "t"
  const Eigen::MatrixXd f = OscillatorStrengths();
  XTP_LOG(Log::error, log) << "  Exciton dipoles (" << type_.ToLongString()
                           << "s, length gauge, e*bohr, unrelaxed)\n"
                           << "  Dipole change on excitation <n|d|n> - <0|d|0>:"
                           << std::flush;
  for (Index i = 0; i < NumStates(); ++i) {
    const Eigen::Vector3d d = Dipole(i, i);
    XTP_LOG(Log::error, log)
        << (boost::format("  %1$s%2$-3d Omega = %3$+1.4f eV  dmu = %4$+1.4f "
                          "%5$+1.4f %6$+1.4f  |dmu| = %7$1.4f") %
            s % (i + 1) % (omega_(i) * hrt2ev) % d.x() % d.y() % d.z() %
            d.norm())
               .str()
        << std::flush;
  }
  XTP_LOG(Log::error, log)
      << "  Transitions <i|d|j> (f = 2/3 (Omega_j - Omega_i) |d|^2):"
      << std::flush;
  for (Index i = 0; i < NumStates(); ++i) {
    for (Index j = i + 1; j < NumStates(); ++j) {
      const Eigen::Vector3d d = Dipole(i, j);
      XTP_LOG(Log::error, log)
          << (boost::format("  %1$s%2$-3d -> %1$s%3$-3d dE = %4$+1.4f eV  "
                            "d = %5$+1.4f %6$+1.4f %7$+1.4f  f = %8$1.4f") %
              s % (i + 1) % (j + 1) % ((omega_(j) - omega_(i)) * hrt2ev) %
              d.x() % d.y() % d.z() % f(i, j))
                 .str()
          << std::flush;
    }
  }
}

namespace {
std::string Num(double x) { return (boost::format("%1$+1.6e") % x).str(); }
void SetVector(tools::Property& p, const Eigen::Vector3d& v) {
  p.setAttribute("x", Num(v.x()));
  p.setAttribute("y", Num(v.y()));
  p.setAttribute("z", Num(v.z()));
}
}  // namespace

void ExcitonTransitionDipoles::AddToProperty(tools::Property& parent) const {
  const double hrt2ev = tools::conv::hrt2ev;
  const Eigen::MatrixXd f = OscillatorStrengths();
  tools::Property& out = parent.add("exciton_dipoles", "");
  out.setAttribute("spin", type_.ToLongString());
  out.setAttribute("nstates", NumStates());
  out.setAttribute("energy_unit", "eV");
  out.setAttribute("dipole_unit", "e*bohr");
  out.setAttribute("gauge", "length");
  for (Index i = 0; i < NumStates(); ++i) {
    tools::Property& state = out.add("state", "");
    state.setAttribute("number", i + 1);
    state.setAttribute("omega", Num(omega_(i) * hrt2ev));
    tools::Property& dmu = state.add("dipole_change", "");
    SetVector(dmu, Dipole(i, i));
  }
  for (Index i = 0; i < NumStates(); ++i) {
    for (Index j = i + 1; j < NumStates(); ++j) {
      tools::Property& t = out.add("transition", "");
      t.setAttribute("from", i + 1);
      t.setAttribute("to", j + 1);
      t.setAttribute("omega", Num((omega_(j) - omega_(i)) * hrt2ev));
      t.setAttribute("f", Num(f(i, j)));
      SetVector(t, Dipole(i, j));
    }
  }
}

}  // namespace xtp
}  // namespace votca
