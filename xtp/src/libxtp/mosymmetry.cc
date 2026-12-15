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
#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>

// Local VOTCA includes
#include "votca/xtp/aobasis.h"
#include "votca/xtp/aomatrix.h"
#include "votca/xtp/mosymmetry.h"
#include "votca/xtp/orbitals.h"
#include "votca/xtp/qmmolecule.h"

namespace votca {
namespace xtp {

const std::array<std::string, 7> MOSymmetry::kOpNames = {
    "C2(z)", "C2(y)", "C2(x)", "i", "s(xy)", "s(xz)", "s(yz)"};

namespace {

Index OpIndex(const std::array<int, 3>& s) {
  for (Index k = 0; k < Index(MOSymmetry::kOps.size()); ++k) {
    if (MOSymmetry::kOps[k] == s) {
      return k;
    }
  }
  return -1;  // identity
}

bool IsC2(const std::array<int, 3>& s) { return (s[0] + s[1] + s[2]) == -1; }

}  // namespace

namespace {
Eigen::Vector3d CentreOfCharge(const QMMolecule& mol) {
  Eigen::Vector3d centre = Eigen::Vector3d::Zero();
  double qtot = 0.0;
  for (const QMAtom& atom : mol) {
    centre += double(atom.getElementNumber()) * atom.getPos();
    qtot += double(atom.getElementNumber());
  }
  return qtot > 0.0 ? Eigen::Vector3d(centre / qtot) : centre;
}

// transform of the functions of one shell under Q:
// chi_mu(Q^-1 p) = sum_nu T(nu, mu) chi_nu(p) (p relative to the centre)
Eigen::MatrixXd ShellTransform(const AOShell& shell, const Eigen::Matrix3d& Q) {
  const Index n = shell.getNumFunc();
  const Index npts = 4 * n + 4;
  Eigen::MatrixXd F0(npts, n);
  Eigen::MatrixXd F1(npts, n);
  const Eigen::Matrix3d Qinv = Q.transpose();
  for (Index k = 0; k < npts; ++k) {
    // directions spread over the sphere (golden spiral), radius 0.8 bohr
    const double z = 1.0 - 2.0 * (double(k) + 0.5) / double(npts);
    const double r = std::sqrt(std::max(0.0, 1.0 - z * z));
    const double phi = 2.399963229728653 * double(k);
    const Eigen::Vector3d p =
        0.8 * Eigen::Vector3d(r * std::cos(phi), r * std::sin(phi), z);
    F0.row(k) = shell.EvalAOspace(shell.getPos() + p).values.transpose();
    F1.row(k) = shell.EvalAOspace(shell.getPos() + Qinv * p).values.transpose();
  }
  return F0.colPivHouseholderQr().solve(F1);
}
}  // namespace

bool MOSymmetry::IsLinearAlongZ(const QMMolecule& mol, double tol) {
  const Eigen::Vector3d c = CentreOfCharge(mol);
  for (const QMAtom& atom : mol) {
    const Eigen::Vector3d d = atom.getPos() - c;
    if (std::hypot(d.x(), d.y()) > tol) {
      return false;
    }
  }
  return mol.size() > 0;
}

MOSymmetry::MOSymmetry(const QMMolecule& mol, const AOBasis& basis, double tol,
                       double phi) {
  const Eigen::Vector3d centre = CentreOfCharge(mol);

  // shells of each atom, in basis order
  std::map<Index, std::vector<const AOShell*>> shells_of_atom;
  for (const AOShell& shell : basis) {
    shells_of_atom[shell.getAtomIndex()].push_back(&shell);
  }
  // one representative shell per angular momentum (the angular functions
  // and their order depend on l only)
  std::map<Index, const AOShell*> shell_of_l;
  for (const AOShell& shell : basis) {
    shell_of_l.emplace(Index(shell.getL()), &shell);
  }

  const Eigen::Matrix3d Rz =
      Eigen::AngleAxisd(phi, Eigen::Vector3d::UnitZ()).toRotationMatrix();

  for (Index k = 0; k < Index(kOps.size()); ++k) {
    const Eigen::Vector3d s(kOps[k][0], kOps[k][1], kOps[k][2]);
    const Eigen::Matrix3d Q = Rz * s.asDiagonal() * Rz.transpose();
    // atom images
    std::vector<Index> image(mol.size(), -1);
    bool ok = true;
    for (Index a = 0; a < mol.size() && ok; ++a) {
      const Eigen::Vector3d r = centre + Q * (mol[a].getPos() - centre);
      for (Index b = 0; b < mol.size(); ++b) {
        if (mol[b].getElement() == mol[a].getElement() &&
            (mol[b].getPos() - r).norm() < tol) {
          image[a] = b;
          break;
        }
      }
      ok = image[a] >= 0;
    }
    if (!ok) {
      continue;
    }
    std::vector<ShellImage> images;
    for (const auto& [atom, shells] : shells_of_atom) {
      const std::vector<const AOShell*>& target = shells_of_atom[image[atom]];
      if (target.size() != shells.size()) {
        ok = false;
        break;
      }
      for (std::size_t sh = 0; sh < shells.size(); ++sh) {
        const AOShell& from = *shells[sh];
        const AOShell& to = *target[sh];
        if (from.getL() != to.getL() || from.getNumFunc() != to.getNumFunc()) {
          ok = false;
          break;
        }
        images.push_back({from.getStartIndex(), to.getStartIndex(),
                          from.getNumFunc(), Index(from.getL())});
      }
      if (!ok) {
        break;
      }
    }
    if (!ok) {
      continue;
    }
    std::vector<Eigen::MatrixXd> transforms(
        shell_of_l.empty() ? 0 : shell_of_l.rbegin()->first + 1);
    for (const auto& [l, shell] : shell_of_l) {
      transforms[l] = ShellTransform(*shell, Q);
    }
    ops_.push_back(k);
    images_.push_back(std::move(images));
    transform_.push_back(std::move(transforms));
  }

  // group and the frame used for the names (C2 axis -> z)
  Index nc2 = 0;
  Index c2axis = 2;
  bool has_i = false;
  for (Index k : ops_) {
    if (IsC2(kOps[k])) {
      ++nc2;
      for (Index ax = 0; ax < 3; ++ax) {
        if (kOps[k][ax] == 1) {
          c2axis = ax;
        }
      }
    }
    has_i = has_i || (k == 3);
  }
  if (nc2 == 1) {
    role_ = {(c2axis + 1) % 3, (c2axis + 2) % 3, c2axis};
  }
  const Index n = Index(ops_.size());
  if (n == 0) {
    group_ = "C1";
  } else if (n == 7) {
    group_ = "D2h";
  } else if (n == 3 && nc2 == 3) {
    group_ = "D2";
  } else if (n == 3 && has_i) {
    group_ = "C2h";
  } else if (n == 3) {
    group_ = "C2v";
  } else if (n == 1 && has_i) {
    group_ = "Ci";
  } else if (n == 1 && nc2 == 1) {
    group_ = "C2";
  } else if (n == 1) {
    group_ = "Cs";
  } else {
    group_ = "?";  // cannot happen for a group
  }
}

Eigen::MatrixXd MOSymmetry::Apply(Index op, const Eigen::MatrixXd& C) const {
  Eigen::MatrixXd RC = Eigen::MatrixXd::Zero(C.rows(), C.cols());
  for (const ShellImage& im : images_[op]) {
    RC.middleRows(im.to_start, im.nfunc) =
        transform_[op][im.l] * C.middleRows(im.from_start, im.nfunc);
  }
  return RC;
}

std::vector<Eigen::MatrixXd> MOSymmetry::Representations(
    const Eigen::MatrixXd& C, const Eigen::MatrixXd& S) const {
  std::vector<Eigen::MatrixXd> rep;
  const Eigen::MatrixXd SC = S * C;
  for (Index k = 0; k < Index(ops_.size()); ++k) {
    rep.push_back(SC.transpose() * Apply(k, C));
  }
  return rep;
}

std::string MOSymmetry::Label(const Eigen::VectorXd& chars) const {
  if (ops_.empty()) {
    return "A";
  }
  // characters of the canonical operations (frame permuted by role_)
  std::array<int, 7> c{};  // 0 = operation not in the group
  for (Index k = 0; k < Index(ops_.size()); ++k) {
    const double x = chars(k);
    if (std::abs(std::abs(x) - 1.0) > 0.2) {
      return "?";
    }
    const std::array<int, 3>& s = kOps[ops_[k]];
    const std::array<int, 3> canon = {s[role_[0]], s[role_[1]], s[role_[2]]};
    c[OpIndex(canon)] = (x > 0.0) ? 1 : -1;
  }
  const int c2z = c[0], c2y = c[1], c2x = c[2], inv = c[3], sxy = c[4],
            sxz = c[5], syz = c[6];
  if (group_ == "Ci") {
    return inv > 0 ? "Ag" : "Au";
  }
  if (group_ == "Cs") {
    const int sigma = sxy + sxz + syz;
    return sigma > 0 ? "A'" : "A''";
  }
  if (group_ == "C2") {
    return c2z > 0 ? "A" : "B";
  }
  if (group_ == "C2v") {
    if (c2z > 0) {
      return sxz > 0 ? "A1" : "A2";
    }
    return sxz > 0 ? "B1" : "B2";
  }
  if (group_ == "C2h") {
    const std::string g = inv > 0 ? "g" : "u";
    return (c2z > 0 ? "A" : "B") + g;
  }
  std::string d2;
  if (c2z > 0 && c2y > 0) {
    d2 = "A";
  } else if (c2z > 0) {
    d2 = "B1";
  } else if (c2y > 0) {
    d2 = "B2";
  } else {
    d2 = "B3";
  }
  if (group_ == "D2") {
    return d2;
  }
  if (group_ == "D2h") {
    (void)c2x;
    return d2 + (inv > 0 ? "g" : "u");
  }
  return "?";
}

std::vector<std::string> MOSymmetry::LabelStates(
    const std::vector<Eigen::MatrixXd>& rep, const Eigen::VectorXd& energies,
    double degen_tol) const {
  const Index n = energies.size();
  std::vector<std::string> labels(n, ops_.empty() ? "A" : "?");
  if (ops_.empty()) {
    return labels;
  }
  // sets of (near-)degenerate states, in the order given
  std::vector<Index> order(n);
  for (Index i = 0; i < n; ++i) {
    order[i] = i;
  }
  std::sort(order.begin(), order.end(),
            [&](Index a, Index b) { return energies(a) < energies(b); });
  Index start = 0;
  while (start < n) {
    Index end = start + 1;
    while (end < n &&
           energies(order[end]) - energies(order[end - 1]) < degen_tol) {
      ++end;
    }
    const Index m = end - start;
    std::vector<Index> set(order.begin() + start, order.begin() + end);
    std::vector<std::string> names;
    if (m == 1) {
      Eigen::VectorXd chars(ops_.size());
      for (Index k = 0; k < Index(ops_.size()); ++k) {
        chars(k) = rep[k](set[0], set[0]);
      }
      names.push_back(Label(chars));
    } else {
      // the operations commute: diagonalize a generic combination of their
      // (symmetrized) blocks, then read the characters off the eigenvectors
      std::vector<Eigen::MatrixXd> blocks;
      Eigen::MatrixXd A = Eigen::MatrixXd::Zero(m, m);
      for (Index k = 0; k < Index(ops_.size()); ++k) {
        Eigen::MatrixXd b(m, m);
        for (Index i = 0; i < m; ++i) {
          for (Index j = 0; j < m; ++j) {
            b(i, j) = rep[k](set[i], set[j]);
          }
        }
        b = 0.5 * (b + b.transpose()).eval();
        A += (1.0 + 0.37 * double(k) + 0.11 * double(k * k)) * b;
        blocks.push_back(std::move(b));
      }
      Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(A);
      for (Index j = 0; j < m; ++j) {
        const Eigen::VectorXd v = es.eigenvectors().col(j);
        Eigen::VectorXd chars(ops_.size());
        for (Index k = 0; k < Index(ops_.size()); ++k) {
          chars(k) = v.dot(blocks[k] * v);
        }
        names.push_back(Label(chars));
      }
      std::sort(names.begin(), names.end());
    }
    std::string joined;
    for (const std::string& s : names) {
      joined += (joined.empty() ? "" : "+") + s;
    }
    for (Index i : set) {
      labels[i] = joined;
    }
    start = end;
  }
  return labels;
}

namespace {
Eigen::MatrixXd Overlap(const Orbitals& orb) {
  AOOverlap ov;
  ov.Fill(orb.getDftBasis());
  return ov.Matrix();
}

// character of the reference determinant: det of the representation of the
// occupied orbitals (+-1)
Eigen::VectorXd DeterminantCharacters(const MOSymmetry& sym,
                                      const Eigen::MatrixXd& Cocc,
                                      const Eigen::MatrixXd& S) {
  const std::vector<Eigen::MatrixXd> rep = sym.Representations(Cocc, S);
  Eigen::VectorXd chars(rep.size());
  for (std::size_t k = 0; k < rep.size(); ++k) {
    chars(k) = rep[k].determinant();
  }
  return chars;
}
}  // namespace

namespace {
// the symmetry operations for the orbitals: for a linear open-shell molecule
// along z, the planes are turned to the angle at which the UKS reference
// determinant is symmetric
MOSymmetry MakeSymmetry(const Orbitals& orb) {
  const QMMolecule& mol = orb.QMAtoms();
  const AOBasis& basis = orb.getDftBasis();
  if (!orb.hasUnrestrictedOrbitals() || !MOSymmetry::IsLinearAlongZ(mol)) {
    return MOSymmetry(mol, basis);
  }
  AOOverlap ov;
  ov.Fill(basis);
  const Eigen::MatrixXd S = ov.Matrix();
  const Eigen::MatrixXd Ca =
      orb.MOs().eigenvectors().leftCols(orb.getNumberOfAlphaElectrons());
  const Eigen::MatrixXd Cb =
      orb.MOs_beta().eigenvectors().leftCols(orb.getNumberOfBetaElectrons());
  auto score = [&](double phi) {
    MOSymmetry sym(mol, basis, 5e-3, phi);
    const std::vector<Eigen::MatrixXd> ra = sym.Representations(Ca, S);
    const std::vector<Eigen::MatrixXd> rb = sym.Representations(Cb, S);
    double sc = 0.0;
    for (std::size_t k = 0; k < ra.size(); ++k) {
      sc += std::abs(ra[k].determinant() * rb[k].determinant());
    }
    return sc;
  };
  const double pi = 3.14159265358979323846;
  double best = 0.0;
  double best_score = -1.0;
  const Index nscan = 90;  // the planes repeat after 90 degrees
  for (Index i = 0; i < nscan; ++i) {
    const double phi = 0.5 * pi * double(i) / double(nscan);
    const double sc = score(phi);
    if (sc > best_score) {
      best_score = sc;
      best = phi;
    }
  }
  // golden-section refinement in +- one scan step
  double a = best - 0.5 * pi / double(nscan);
  double b = best + 0.5 * pi / double(nscan);
  const double g = 0.5 * (std::sqrt(5.0) - 1.0);
  for (Index it = 0; it < 40; ++it) {
    const double c = b - g * (b - a);
    const double d = a + g * (b - a);
    if (score(c) > score(d)) {
      b = d;
    } else {
      a = c;
    }
  }
  return MOSymmetry(mol, basis, 5e-3, 0.5 * (a + b));
}
}  // namespace

std::vector<std::string> MOSymmetryLabelsImpl(const Orbitals& orb, bool beta,
                                              std::string& group);
std::vector<std::string> ExcitonSymmetryLabelsImpl(const Orbitals& orb,
                                                   QMStateType type,
                                                   std::string& group);

std::vector<std::string> MOSymmetryLabels(const Orbitals& orb, bool beta,
                                          std::string& group) {
  try {
    return MOSymmetryLabelsImpl(orb, beta, group);
  } catch (const std::exception&) {
    group = "unknown";
    const Index n = (beta ? orb.MOs_beta() : orb.MOs()).eigenvalues().size();
    return std::vector<std::string>(n, "?");
  }
}

std::vector<std::string> ExcitonSymmetryLabels(const Orbitals& orb,
                                               QMStateType type,
                                               std::string& group) {
  try {
    return ExcitonSymmetryLabelsImpl(orb, type, group);
  } catch (const std::exception&) {
    group = "unknown";
    Index n = 0;
    if (type == QMStateType::Singlet) {
      n = orb.BSESinglets().eigenvalues().size();
    } else if (type == QMStateType::Triplet) {
      n = orb.BSETriplets().eigenvalues().size();
    } else if (type == QMStateType::ExcitonUKS) {
      n = orb.BSEUKS().eigenvalues().size();
    }
    return std::vector<std::string>(n, "?");
  }
}

std::vector<std::string> MOSymmetryLabelsImpl(const Orbitals& orb, bool beta,
                                              std::string& group) {
  const MOSymmetry sym = MakeSymmetry(orb);
  group = sym.GroupName();
  const tools::EigenSystem& mos = beta ? orb.MOs_beta() : orb.MOs();
  const Eigen::MatrixXd S = Overlap(orb);
  return sym.LabelStates(sym.Representations(mos.eigenvectors(), S),
                         mos.eigenvalues(), 1e-5);
}

std::vector<std::string> ExcitonSymmetryLabelsImpl(const Orbitals& orb,
                                                   QMStateType type,
                                                   std::string& group) {
  const MOSymmetry sym = MakeSymmetry(orb);
  group = sym.GroupName();
  const tools::EigenSystem* es = nullptr;
  if (type == QMStateType::Singlet) {
    es = &orb.BSESinglets();
  } else if (type == QMStateType::Triplet) {
    es = &orb.BSETriplets();
  } else if (type == QMStateType::ExcitonUKS) {
    es = &orb.BSEUKS();
  } else {
    throw std::runtime_error("ExcitonSymmetryLabels: no BSE state type");
  }
  const Index nstates = es->eigenvalues().size();
  if (sym.IsTrivial() || nstates == 0) {
    return std::vector<std::string>(nstates, "A");
  }
  const Eigen::MatrixXd S = Overlap(orb);
  const Index vmin = orb.getBSEvmin();
  const Index cmax = orb.getBSEcmax();

  struct Channel {
    Index offset, nv, nc;
    std::vector<Eigen::MatrixXd> Dv, Dc;
  };
  std::vector<Channel> channels;
  Eigen::VectorXd ref_chars = Eigen::VectorXd::Ones(sym.Operations().size());
  auto add_channel = [&](const Eigen::MatrixXd& C, Index nocc, Index offset) {
    Channel ch;
    ch.offset = offset;
    ch.nv = nocc - vmin;
    ch.nc = cmax - nocc + 1;
    ch.Dv = sym.Representations(C.middleCols(vmin, ch.nv), S);
    ch.Dc = sym.Representations(C.middleCols(nocc, ch.nc), S);
    channels.push_back(std::move(ch));
  };
  if (type == QMStateType::ExcitonUKS) {
    const Index na = orb.getNumberOfAlphaElectrons();
    const Index nb = orb.getNumberOfBetaElectrons();
    const Eigen::MatrixXd Ca = orb.BSEOrbitalsAlpha();
    const Eigen::MatrixXd Cb = orb.BSEOrbitalsBeta();
    add_channel(Ca, na, 0);
    add_channel(Cb, nb, (na - vmin) * (cmax - na + 1));
    ref_chars =
        DeterminantCharacters(sym, Ca.leftCols(na), S)
            .cwiseProduct(DeterminantCharacters(sym, Cb.leftCols(nb), S));
  } else {
    // closed shell: the reference is totally symmetric
    add_channel(orb.BSEOrbitals(), orb.getHomo() + 1, 0);
  }

  // R acting on one state vector (column-major (c, v) blocks per channel)
  auto apply = [&](Index k, const Eigen::VectorXd& x) {
    Eigen::VectorXd y = Eigen::VectorXd::Zero(x.size());
    for (const Channel& ch : channels) {
      const Eigen::Map<const Eigen::MatrixXd> X(x.data() + ch.offset, ch.nc,
                                                ch.nv);
      Eigen::Map<Eigen::MatrixXd> Y(y.data() + ch.offset, ch.nc, ch.nv);
      // c' = Dc c, v' = Dv v: X' = Dc X Dv^T
      Y = ch.Dc[k] * X * ch.Dv[k].transpose();
    }
    return y;
  };

  const Eigen::MatrixXd& X = es->eigenvectors();
  const Eigen::MatrixXd& Yv = es->eigenvectors2();
  const bool has_y = Yv.cols() == X.cols() && Yv.rows() == X.rows();
  std::vector<Eigen::MatrixXd> rep;
  for (Index k = 0; k < Index(sym.Operations().size()); ++k) {
    Eigen::MatrixXd RX(X.rows(), nstates);
    Eigen::MatrixXd RY;
    for (Index s = 0; s < nstates; ++s) {
      RX.col(s) = apply(k, X.col(s));
    }
    Eigen::MatrixXd M = X.transpose() * RX;
    Eigen::VectorXd norm = X.colwise().squaredNorm().transpose();
    if (has_y) {
      RY.resize(X.rows(), nstates);
      for (Index s = 0; s < nstates; ++s) {
        RY.col(s) = apply(k, Yv.col(s));
      }
      M += Yv.transpose() * RY;
      norm += Yv.colwise().squaredNorm().transpose();
    }
    for (Index i = 0; i < nstates; ++i) {
      for (Index j = 0; j < nstates; ++j) {
        M(i, j) *= ref_chars(k) / std::sqrt(norm(i) * norm(j));
      }
    }
    rep.push_back(std::move(M));
  }
  return sym.LabelStates(rep, es->eigenvalues(), 2e-5);
}

}  // namespace xtp
}  // namespace votca
