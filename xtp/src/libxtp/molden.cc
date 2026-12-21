#include <sstream>

#include "votca/xtp/aomatrix.h"
#include "votca/xtp/basisset.h"
#include "votca/xtp/molden.h"
#include <boost/algorithm/string.hpp>

namespace votca {
namespace xtp {

void Molden::writeAtoms(const Orbitals& orbitals,
                        std::ofstream& outFile) const {
  for (const auto& atom : orbitals.QMAtoms()) {
    const Eigen::Vector3d& pos = atom.getPos();
    outFile << boost::format("%-4s %5d %5d %22.12e %22.10e %22.10e\n") %
                   atom.getElement() % (atom.getId() + 1) %
                   atom.getElementNumber() % pos[0] % pos[1] % pos[2];
  }
}

void Molden::writeMOBlock(const Orbitals& orbitals, const Eigen::MatrixXd& C,
                          const Eigen::VectorXd& energies,
                          const Eigen::VectorXd& occupations,
                          const std::string& spin,
                          const std::vector<std::string>& sym,
                          std::ofstream& outFile) const {
  bool fromVotcaToExternal = true;
  OrbReorder reorder(reorderList_, Multipliers(convention_),
                     fromVotcaToExternal);
  Eigen::MatrixXd moCoefficients = C;
  reorder.reorderOrbitals(moCoefficients, orbitals.getDftBasis());
  for (Index i = 0; i < moCoefficients.cols(); i++) {  // over columns
    outFile << "Sym= " << (i < Index(sym.size()) ? sym[std::size_t(i)] : "")
            << "\n";
    outFile << boost::format("Ene= %-20.12e\n") % energies[i];
    outFile << "Spin= " << spin << "\n";
    outFile << boost::format("Occup= %-5.2f\n") % occupations[i];
    for (Index j = 0; j < moCoefficients.rows(); j++) {
      outFile << boost::format("%5d %22.12e\n") % (j + 1) %
                     moCoefficients(j, i);
    }
  }
}

void Molden::writeMOs(const Orbitals& orbitals, std::ofstream& outFile) const {
  const Index n = orbitals.getBasisSetSize();
  if (!orbitals.hasUnrestrictedOrbitals()) {
    Eigen::VectorXd occ = Eigen::VectorXd::Zero(n);
    occ.head(orbitals.getLumo()).setConstant(2.0);
    writeMOBlock(orbitals, orbitals.MOs().eigenvectors(),
                 orbitals.MOs().eigenvalues(), occ, "Alpha", {}, outFile);
    return;
  }
  // unrestricted: alpha and beta blocks, singly occupied
  Eigen::VectorXd occ_a = Eigen::VectorXd::Zero(n);
  occ_a.head(orbitals.getNumberOfAlphaElectrons()).setConstant(1.0);
  Eigen::VectorXd occ_b = Eigen::VectorXd::Zero(n);
  occ_b.head(orbitals.getNumberOfBetaElectrons()).setConstant(1.0);
  writeMOBlock(orbitals, orbitals.MOs().eigenvectors(),
               orbitals.MOs().eigenvalues(), occ_a, "Alpha", {}, outFile);
  writeMOBlock(orbitals, orbitals.MOs_beta().eigenvectors(),
               orbitals.MOs_beta().eigenvalues(), occ_b, "Beta", {}, outFile);
}

void Molden::writeBasisSet(const Orbitals& orbitals,
                           std::ofstream& outFile) const {
  AOBasis basis = orbitals.getDftBasis();
  for (const auto& atom : orbitals.QMAtoms()) {
    // The 0 in the format string of the next line is meaningless it
    // is included for backwards compatibility of molden files
    outFile << boost::format("%4d 0 \n") % (atom.getId() + 1);
    const std::vector<const AOShell*> shells =
        basis.getShellsofAtom(atom.getId());
    for (const AOShell* shell : shells) {
      // The 1.0 at the end of the next line is meaningless it
      // is included for backwards compatibility of molden files
      outFile << boost::format("%-3s %4d %3.1f \n") %
                     boost::to_lower_copy(EnumToString(shell->getL())) %
                     shell->getSize() % 1.0;
      for (const AOGaussianPrimitive& gaussian : *shell) {
        outFile << boost::format("%22.10e %22.10e\n") % gaussian.getDecay() %
                       gaussian.getContraction();
      }
    }
    outFile << " \n";
  }
}

void Molden::writeHeader(const Orbitals& orbitals,
                         std::ofstream& outFile) const {
  outFile << "[Molden Format]\n";
  outFile << "[Title]\n";
  outFile << "Molden file created by VOTCA-XTP (sign convention: "
          << ToString(convention_) << ")\n";
  outFile << " \n";
  outFile << "[Atoms] AU\n";
  writeAtoms(orbitals, outFile);
  outFile << "[GTO] \n";
  writeBasisSet(orbitals, outFile);
  // indicate spherical D F and G functions
  outFile << "[5D] \n[7F] \n[9G] \n";
}

void Molden::WriteFile(const std::string& filename,
                       const Orbitals& orbitals) const {
  if (!orbitals.hasDFTbasisName()) {
    throw std::runtime_error(".orb file does not contain a basisset name");
  }

  std::ofstream outFile(filename);
  if (outFile.is_open()) {

    XTP_LOG(Log::error, log_) << "Writing data to " << filename << std::flush;
    writeHeader(orbitals, outFile);
    outFile << "[MO]\n";
    writeMOs(orbitals, outFile);
    XTP_LOG(Log::error, log_)
        << "Finished writing to molden file." << std::flush;
  }
}

void Molden::WriteNTOFile(const std::string& filename, const Orbitals& orbitals,
                          const std::vector<NTOChannel>& ntos,
                          double min_weight) const {
  if (!orbitals.hasDFTbasisName()) {
    throw std::runtime_error(".orb file does not contain a basisset name");
  }
  double total = 0.0;
  for (const NTOChannel& ch : ntos) {
    total += ch.weights.sum();
  }
  std::ofstream outFile(filename);
  if (!outFile.is_open()) {
    throw std::runtime_error("Could not open " + filename);
  }
  XTP_LOG(Log::error, log_) << "Writing NTOs to " << filename << std::flush;
  writeHeader(orbitals, outFile);
  outFile << "[MO]\n";
  // per channel: the NTO pairs with weight >= min_weight; holes occupied,
  // particles empty; Ene = weight; Sym = hole_k / particle_k
  for (const NTOChannel& ch : ntos) {
    Index n = 0;
    while (n < ch.weights.size() && ch.weights(n) / total >= min_weight) {
      ++n;
    }
    if (n == 0) {
      continue;
    }
    const std::string spin = (ch.spin == "beta") ? "Beta" : "Alpha";
    const Eigen::VectorXd w = ch.weights.head(n) / total;
    std::vector<std::string> sym_h, sym_p;
    for (Index k = 0; k < n; ++k) {
      sym_h.push_back("hole_" + std::to_string(k + 1));
      sym_p.push_back("particle_" + std::to_string(k + 1));
    }
    writeMOBlock(orbitals, ch.hole.leftCols(n), w, Eigen::VectorXd::Ones(n),
                 spin, sym_h, outFile);
    writeMOBlock(orbitals, ch.particle.leftCols(n), w, Eigen::VectorXd::Zero(n),
                 spin, sym_p, outFile);
    XTP_LOG(Log::error, log_)
        << "  " << (ch.spin.empty() ? std::string("") : ch.spin + ": ") << n
        << " NTO pair(s), weights " << w.transpose() << std::flush;
  }
}

std::string Molden::readAtoms(QMMolecule& mol, const std::string& units,
                              std::ifstream& input_file) const {
  std::string line;
  std::istringstream iss(" ");
  while (std::getline(input_file, line)) {
    boost::trim(line);
    if (line == "" || line[0] == '[') {
      return line;
    }
    iss.str(line);
    iss.clear();

    // extract data
    double x, y, z;
    Index atom_id;
    std::string junk;
    std::string atom_type;
    iss >> atom_type >> atom_id >> junk >> x >> y >> z;
    atom_id =
        atom_id - 1;  // molden uses indexing from 1, we use indexing from 0

    // Add data to orbitals object
    Eigen::Vector3d pos(x, y, z);
    if (units == "Angs") {
      pos = tools::conv::ang2bohr * pos;
    }
    mol.push_back(QMAtom(atom_id, atom_type, pos));
  }
  return "";
}

// The returned string contains the line with the next section header
// or, if it is the last section, an empty string.
std::string Molden::readMOs(Orbitals& orbitals,
                            std::ifstream& input_file) const {

  // setup space to store everything
  Index basis_size = orbitals.getBasisSetSize();
  if (basis_size == 0) {
    throw std::runtime_error(
        "Basis size not set, atoms were not parsed first.");
  }
  orbitals.MOs().eigenvalues().resize(basis_size);
  orbitals.MOs().eigenvectors().resize(basis_size, basis_size);
  orbitals.Occupations() = Eigen::MatrixXd::Zero(basis_size, 2);

  // only if open-shell
  if (orbitals.isOpenShell()) {
    orbitals.MOs_beta().eigenvalues().resize(basis_size);
    orbitals.MOs_beta().eigenvectors().resize(basis_size, basis_size);
  }

  // actual parsing
  std::string line;
  std::string tempStr;
  double tempDouble;
  Index tempIndex;
  std::istringstream iss(" ");
  for (Index i = 0; i < basis_size; i++) {  // loop over mo's
    std::getline(input_file, line);         // skip symmetry label
    // energy line
    std::getline(input_file, line);
    iss.str(line);
    iss.clear();
    iss >> tempStr >> tempDouble;
    orbitals.MOs().eigenvalues()[i] = tempDouble;
    // spin channel line
    std::getline(input_file, line);
    iss.str(line);
    iss.clear();
    iss >> tempStr >> tempStr;
    // occupation line
    std::getline(input_file, line);
    iss.str(line);
    iss.clear();
    iss >> tempStr >> tempDouble;
    if ((int)tempDouble == 1 && !orbitals.isOpenShell()) {
      throw std::runtime_error(
          "Encountered occupation 1 for a closed-shell calculation.");
    }
    orbitals.Occupations()(i, 0) = tempDouble;

    // MO coefficients
    for (int j = 0; j < basis_size; j++) {  // loop over ao's
      std::getline(input_file, line);
      iss.str(line);
      iss.clear();
      iss >> tempIndex >> tempDouble;
      orbitals.MOs().eigenvectors()(j, i) = tempDouble;
    }
  }

  if (orbitals.isOpenShell()) {
    // read Spin Beta, if OpenShell
    for (Index i = 0; i < basis_size; i++) {  // loop over mo's
      std::getline(input_file, line);         // skip symmetry label
      // energy line
      std::getline(input_file, line);
      iss.str(line);
      iss.clear();
      iss >> tempStr >> tempDouble;
      orbitals.MOs_beta().eigenvalues()[i] = tempDouble;
      // spin channel line
      std::getline(input_file, line);
      iss.str(line);
      iss.clear();
      iss >> tempStr >> tempStr;
      // occupation line
      std::getline(input_file, line);
      iss.str(line);
      iss.clear();
      iss >> tempStr >> tempDouble;
      if ((int)tempDouble == 2) {
        throw std::runtime_error(
            "Encountered occupation 2 in an open-shell calculation.");
      }
      orbitals.Occupations()(i, 1) = tempDouble;
      // MO coefficients
      for (int j = 0; j < basis_size; j++) {  // loop over ao's
        std::getline(input_file, line);
        iss.str(line);
        iss.clear();
        iss >> tempIndex >> tempDouble;
        orbitals.MOs_beta().eigenvectors()(j, i) = tempDouble;
      }
    }
  }

  getline(input_file, line);
  return line;
}

MoldenConvention Molden::ConventionFromString(const std::string& name) {
  std::string n = name;
  boost::trim(n);
  boost::to_lower(n);
  if (n == "standard") {
    return MoldenConvention::standard;
  }
  if (n == "orca") {
    return MoldenConvention::orca;
  }
  throw std::runtime_error("Molden: unknown sign convention '" + name +
                           "' (standard or orca)");
}

std::string Molden::ToString(MoldenConvention c) {
  return c == MoldenConvention::orca ? "orca" : "standard";
}

std::array<Index, 49> Molden::Multipliers(MoldenConvention c) const {
  if (c == MoldenConvention::orca) {
    return multipliers_;
  }
  std::array<Index, 49> ones;
  ones.fill(1);
  return ones;
}

double Molden::OrthonormalityError(const Orbitals& orbitals) const {
  AOOverlap ov;
  ov.Fill(orbitals.getDftBasis());
  const Eigen::MatrixXd& S = ov.Matrix();
  auto err = [&](const Eigen::MatrixXd& C) {
    const Eigen::MatrixXd M = C.transpose() * S * C;
    return (M - Eigen::MatrixXd::Identity(M.rows(), M.cols()))
        .cwiseAbs()
        .maxCoeff();
  };
  double e = err(orbitals.MOs().eigenvectors());
  if (orbitals.isOpenShell() && orbitals.MOs_beta().eigenvectors().size()) {
    e = std::max(e, err(orbitals.MOs_beta().eigenvectors()));
  }
  return e;
}

void Molden::addBasissetInfo(Orbitals& orbitals) const {
  orbitals.SetupDftBasis(basisset_name_);
  if (aux_basisset_name_ != "") {
    orbitals.SetupAuxBasis(aux_basisset_name_);
  }
}

void Molden::parseMoldenFile(const std::string& filename,
                             Orbitals& orbitals) const {

  if (basisset_name_ == "") {
    throw std::runtime_error(
        "Basisset names should be set before reading the molden file.");
  }

  std::ifstream input_file(filename);
  // Check if succesfull
  if (input_file.fail()) {
    throw std::runtime_error("Could not open molden file with name: " +
                             filename);
  }

  MoldenConvention file_convention = convention_;
  bool has_file_convention = false;
  bool has_mos = false;

  std::string line;
  std::getline(input_file, line);
  while (input_file) {
    boost::trim(line);
    if (line[0] != '[') {  // ignore non-relevant lines
      std::getline(input_file, line);
      continue;
    }

    // Extract the part between square brackets
    long unsigned close = line.find("]");
    std::string sectionType = line.substr(1, close - 1);

    // Import data from relevant sections
    if (sectionType == "Atoms") {
      std::string units = line.substr(close + 1);
      boost::trim(units);
      XTP_LOG(Log::error, log_)
          << "Reading atoms using " << units << " units." << std::flush;
      orbitals.QMAtoms().clearAtoms();
      if (orbitals.QMAtoms().size() == 0) {
        line = readAtoms(orbitals.QMAtoms(), units, input_file);
      } else {
        throw std::runtime_error(
            "Could not clear QMAtoms while reading Molden file.");
      }
      addBasissetInfo(orbitals);
    } else if (sectionType == "GTO") {
      XTP_LOG(Log::error, log_)
          << "Basisset specification is ignored." << std::flush;
      XTP_LOG(Log::error, log_)
          << "Basissets are specified via the mol2orb.xml options file."
          << std::flush;
      std::getline(input_file, line);
    } else if (sectionType == "MO") {
      if (orbitals.QMAtoms().size() == 0) {
        throw std::runtime_error(
            "Atoms should be specified before MO coefficients.");
      } else {
        XTP_LOG(Log::error, log_)
            << "Reading molecular orbital coefficients" << std::flush;
        line = readMOs(orbitals, input_file);
        has_mos = true;
      }
    } else if (sectionType == "Title") {
      // VOTCA-written files name their sign convention in the title
      std::getline(input_file, line);
      const std::size_t pos = line.find("sign convention:");
      if (pos != std::string::npos) {
        std::string name = line.substr(pos + 16);
        const std::size_t paren = name.find(')');
        if (paren != std::string::npos) {
          name.resize(paren);
        }
        boost::trim(name);
        file_convention = ConventionFromString(name);
        has_file_convention = true;
      }
    } else if (sectionType == "STO") {
      throw std::runtime_error(
          "Slater Type Orbitals (STOs) are not supported in VOTCA-XTP.");
    } else {
      std::getline(input_file, line);
    }
  }

  if (has_mos) {
    // coefficients from the file order into VOTCA's, in the convention of
    // the file (if stated) or the configured one; then the orthonormality
    // check, which decides if the other convention fits instead
    const Eigen::MatrixXd raw_a = orbitals.MOs().eigenvectors();
    const Eigen::MatrixXd raw_b = orbitals.isOpenShell()
                                      ? orbitals.MOs_beta().eigenvectors()
                                      : Eigen::MatrixXd();
    auto apply = [&](MoldenConvention c) {
      OrbReorder reorder(reorderList_, Multipliers(c));
      orbitals.MOs().eigenvectors() = raw_a;
      reorder.reorderOrbitals(orbitals.MOs().eigenvectors(),
                              orbitals.getDftBasis());
      if (orbitals.isOpenShell()) {
        orbitals.MOs_beta().eigenvectors() = raw_b;
        reorder.reorderOrbitals(orbitals.MOs_beta().eigenvectors(),
                                orbitals.getDftBasis());
      }
      return OrthonormalityError(orbitals);
    };
    const MoldenConvention first = file_convention;
    const MoldenConvention other = (first == MoldenConvention::standard)
                                       ? MoldenConvention::orca
                                       : MoldenConvention::standard;
    const double err_first = apply(first);
    MoldenConvention used = first;
    double err = err_first;
    if (err_first > kOrthonormalityOK) {
      const double err_other = apply(other);
      if (err_other < err_first) {
        used = other;
        err = err_other;
        XTP_LOG(Log::error, log_)
            << "WARNING: the MOs are orthonormal in the " << ToString(other)
            << " sign convention (error " << err_other << "), not in the "
            << ToString(first) << " one (error " << err_first << ")"
            << (has_file_convention ? ", which the file states" : "")
            << "; using " << ToString(other) << std::flush;
      } else {
        apply(first);
      }
    }
    if (err > kOrthonormalityFail) {
      throw std::runtime_error(
          "Molden: the MOs read are not orthonormal with the overlap matrix "
          "of basis set " +
          basisset_name_ + " (max |C^T S C - 1| = " + std::to_string(err) +
          " in the " + ToString(used) +
          " sign convention). Wrong basis set, or a molden file with another "
          "function order.");
    }
    XTP_LOG(Log::error, log_)
        << "MOs read in the " << ToString(used)
        << " sign convention, orthonormality error " << err << std::flush;
  }

  XTP_LOG(Log::error, log_) << "Done parsing molden file" << std::flush;
}

}  // namespace xtp
}  // namespace votca
