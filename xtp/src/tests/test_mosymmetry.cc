/*
 * Copyright 2009-2026 The VOTCA Development Team (http://www.votca.org)
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *     http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 *
 */
#include "xtp_libint2.h"
#define BOOST_TEST_MAIN

#define BOOST_TEST_MODULE mosymmetry_test

// Standard includes
#include <map>

// Third party includes
#include <boost/test/unit_test.hpp>

// Local VOTCA includes
#include "votca/xtp/aobasis.h"
#include "votca/xtp/aomatrix.h"
#include "votca/xtp/basisset.h"
#include "votca/xtp/mosymmetry.h"
#include "votca/xtp/qmmolecule.h"

using namespace votca::xtp;
using votca::Index;

struct LibintFixture {
  LibintFixture() { libint2::initialize(); }
  ~LibintFixture() { libint2::finalize(); }
};
BOOST_GLOBAL_FIXTURE(LibintFixture);

BOOST_AUTO_TEST_SUITE(mosymmetry_test)

namespace {

QMMolecule Molecule(
    const std::vector<std::pair<std::string, Eigen::Vector3d>>& atoms) {
  QMMolecule mol("mol", 0);
  Index id = 0;
  for (const auto& [el, pos] : atoms) {
    mol.push_back(QMAtom(id++, el, pos));
  }
  return mol;
}

AOBasis Basis(const QMMolecule& mol, const std::string& name) {
  BasisSet bs;
  bs.Load(name);
  AOBasis basis;
  basis.Fill(bs, mol);
  return basis;
}

std::map<std::string, Index> Count(const std::vector<std::string>& labels) {
  std::map<std::string, Index> c;
  for (const std::string& l : labels) {
    ++c[l];
  }
  return c;
}

// symmetry-adapted orbitals of the molecule: eigenvectors of the kinetic
// energy in the AO basis (T commutes with every point operation)
std::vector<std::string> KineticLabels(const QMMolecule& mol,
                                       const AOBasis& basis, std::string& group,
                                       double phi = 0.0) {
  AOOverlap ov;
  ov.Fill(basis);
  AOKinetic kin;
  kin.Fill(basis);
  Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::MatrixXd> es(kin.Matrix(),
                                                               ov.Matrix());
  MOSymmetry sym(mol, basis, 5e-3, phi);
  group = sym.GroupName();
  return sym.LabelStates(sym.Representations(es.eigenvectors(), ov.Matrix()),
                         es.eigenvalues(), 1e-8);
}

// water in the yz plane, C2 along z (as in the QUEST geometries)
const Eigen::Vector3d O(0.0, 0.0, 0.2226);
const Eigen::Vector3d H1(0.0, 1.4276, -0.8904);
const Eigen::Vector3d H2(0.0, -1.4276, -0.8904);

}  // namespace

BOOST_AUTO_TEST_CASE(single_atom_d2h) {
  // Ne cc-pVTZ (4s3p2d1f) at the origin: every AO is symmetry adapted.
  // s -> Ag; p -> B1u+B2u+B3u; d -> 2Ag+B1g+B2g+B3g; f -> Au+2(B1u+B2u+B3u)
  const QMMolecule mol = Molecule({{"Ne", Eigen::Vector3d::Zero()}});
  const AOBasis basis = Basis(mol, "cc-pvtz");
  MOSymmetry sym(mol, basis);
  BOOST_CHECK_EQUAL(sym.GroupName(), "D2h");
  AOOverlap ov;
  ov.Fill(basis);
  const Index n = basis.AOBasisSize();
  const Eigen::MatrixXd C = Eigen::MatrixXd::Identity(n, n);
  Eigen::VectorXd e(n);
  for (Index i = 0; i < n; ++i) {
    e(i) = double(i);  // no degeneracy: label every AO alone
  }
  // normalised AOs: D = C^T S P C has the parities on its diagonal
  const auto labels =
      sym.LabelStates(sym.Representations(C, ov.Matrix()), e, 1e-8);
  std::map<std::string, Index> c = Count(labels);
  BOOST_CHECK_EQUAL(c["Ag"], 8);
  BOOST_CHECK_EQUAL(c["B1g"], 2);
  BOOST_CHECK_EQUAL(c["B2g"], 2);
  BOOST_CHECK_EQUAL(c["B3g"], 2);
  BOOST_CHECK_EQUAL(c["Au"], 1);
  BOOST_CHECK_EQUAL(c["B1u"], 5);
  BOOST_CHECK_EQUAL(c["B2u"], 5);
  BOOST_CHECK_EQUAL(c["B3u"], 5);
  BOOST_CHECK_EQUAL(c["?"], 0);
}

BOOST_AUTO_TEST_CASE(water_c2v) {
  // 3-21G: O 1s 2s 2p 3s 3p, H 1s 2s.
  // A1: 3 s + 2 pz (O) + 2 (H sym) = 7; B1: 2 px; B2: 2 py + 2 (H antisym)
  const QMMolecule mol = Molecule({{"O", O}, {"H", H1}, {"H", H2}});
  const AOBasis basis = Basis(mol, "3-21G");
  std::string group;
  std::map<std::string, Index> c = Count(KineticLabels(mol, basis, group));
  BOOST_CHECK_EQUAL(group, "C2v");
  BOOST_CHECK_EQUAL(c["A1"], 7);
  BOOST_CHECK_EQUAL(c["A2"], 0);
  BOOST_CHECK_EQUAL(c["B1"], 2);
  BOOST_CHECK_EQUAL(c["B2"], 4);
  BOOST_CHECK_EQUAL(c["?"], 0);
}

BOOST_AUTO_TEST_CASE(water_c2_along_x) {
  // the same molecule with the frame permuted cyclically, C2 along x: the
  // labels are given in the frame where the C2 axis is z
  auto rot = [](const Eigen::Vector3d& r) {
    return Eigen::Vector3d(r.z(), r.x(), r.y());
  };
  const QMMolecule mol =
      Molecule({{"O", rot(O)}, {"H", rot(H1)}, {"H", rot(H2)}});
  const AOBasis basis = Basis(mol, "3-21G");
  std::string group;
  std::map<std::string, Index> c = Count(KineticLabels(mol, basis, group));
  BOOST_CHECK_EQUAL(group, "C2v");
  BOOST_CHECK_EQUAL(c["A1"], 7);
  BOOST_CHECK_EQUAL(c["B1"], 2);
  BOOST_CHECK_EQUAL(c["B2"], 4);
}

BOOST_AUTO_TEST_CASE(lower_symmetry) {
  // one H moved in the plane: only the molecular plane is left (Cs, 3-21G:
  // all 13 functions are A' as the molecule lies in that plane, except the
  // two out-of-plane O p functions)
  const QMMolecule mol =
      Molecule({{"O", O}, {"H", H1}, {"H", Eigen::Vector3d(0.0, -1.5, -0.8)}});
  const AOBasis basis = Basis(mol, "3-21G");
  std::string group;
  std::map<std::string, Index> c = Count(KineticLabels(mol, basis, group));
  BOOST_CHECK_EQUAL(group, "Cs");
  BOOST_CHECK_EQUAL(c["A'"], 11);
  BOOST_CHECK_EQUAL(c["A''"], 2);

  // out of plane as well: C1
  const QMMolecule mol2 =
      Molecule({{"O", O}, {"H", H1}, {"H", Eigen::Vector3d(0.3, -1.5, -0.8)}});
  const AOBasis basis2 = Basis(mol2, "3-21G");
  c = Count(KineticLabels(mol2, basis2, group));
  BOOST_CHECK_EQUAL(group, "C1");
  BOOST_CHECK_EQUAL(c["A"], 13);
}

BOOST_AUTO_TEST_CASE(degenerate_pair_linear) {
  // CO along z (C2v subgroup of C-inf-v): the pi pairs are labelled B1+B2
  const QMMolecule mol = Molecule(
      {{"C", Eigen::Vector3d(0, 0, -1.2)}, {"O", Eigen::Vector3d(0, 0, 0.9)}});
  const AOBasis basis = Basis(mol, "3-21G");
  std::string group;
  std::map<std::string, Index> c = Count(KineticLabels(mol, basis, group));
  BOOST_CHECK_EQUAL(group, "C2v");
  // 18 functions: 10 sigma (A1), 4 pi pairs
  BOOST_CHECK_EQUAL(c["A1"], 10);
  BOOST_CHECK_EQUAL(c["B1+B2"], 8);
  BOOST_CHECK_EQUAL(c["?"], 0);
}

BOOST_AUTO_TEST_CASE(turned_planes_linear) {
  // CO along z with the planes turned by 0.3 rad (as for Pi radicals):
  // still C2v, the same labels; and the shell transforms of d and f
  // functions under a general rotation keep the decomposition of an atom
  const QMMolecule mol = Molecule(
      {{"C", Eigen::Vector3d(0, 0, -1.2)}, {"O", Eigen::Vector3d(0, 0, 0.9)}});
  BOOST_CHECK(MOSymmetry::IsLinearAlongZ(mol));
  const AOBasis basis = Basis(mol, "cc-pvtz");
  std::string group;
  std::map<std::string, Index> c = Count(KineticLabels(mol, basis, group, 0.3));
  BOOST_CHECK_EQUAL(group, "C2v");
  BOOST_CHECK_EQUAL(c["?"], 0);
  std::map<std::string, Index> c0 = Count(KineticLabels(mol, basis, group));
  for (const char* lab : {"A1", "A2", "B1", "B2", "A1+A2", "B1+B2"}) {
    BOOST_CHECK_EQUAL(c[lab], c0[lab]);
  }
  BOOST_CHECK_EQUAL(c0["A1"], 20);
  BOOST_CHECK_EQUAL(c0["A1+A2"], 12);
  BOOST_CHECK_EQUAL(c0["B1+B2"], 28);
  BOOST_CHECK(
      !MOSymmetry::IsLinearAlongZ(Molecule({{"O", O}, {"H", H1}, {"H", H2}})));
}

BOOST_AUTO_TEST_SUITE_END()
