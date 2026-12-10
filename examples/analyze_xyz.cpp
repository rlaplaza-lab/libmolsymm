#include "molsymm/molsymm.hpp"

#include <array>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

int atomic_number_from_symbol(const std::string& sym) {
  static constexpr std::array<const char*, 119> kSymbols = {
      "",   "H",  "He", "Li", "Be", "B",  "C",  "N",  "O",  "F",  "Ne", "Na", "Mg", "Al", "Si",
      "P",  "S",  "Cl", "Ar", "K",  "Ca", "Sc", "Ti", "V",  "Cr", "Mn", "Fe", "Co", "Ni", "Cu",
      "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y",  "Zr", "Nb", "Mo", "Tc", "Ru",
      "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I",  "Xe", "Cs", "Ba", "La", "Ce", "Pr",
      "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W",
      "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac",
      "Th", "Pa", "U",  "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf",
      "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og"};
  for (std::size_t z = 1; z < kSymbols.size(); ++z) {
    if (sym == kSymbols[z]) {
      return static_cast<int>(z);
    }
  }
  throw std::runtime_error("unknown element symbol: " + sym);
}

} // namespace

int main(int argc, char** argv) {
  try {
    if (argc < 2) {
      std::cerr << "usage: analyze_xyz file.xyz\n";
      return 1;
    }
    std::ifstream in(argv[1]);
    if (!in) {
      std::cerr << "cannot open " << argv[1] << "\n";
      return 1;
    }
    std::string line;
    if (!std::getline(in, line)) {
      throw std::runtime_error("empty XYZ file");
    }
    const int nat = std::stoi(line);
    if (nat <= 0) {
      throw std::runtime_error("invalid atom count in XYZ file");
    }
    if (!std::getline(in, line)) {
      throw std::runtime_error("missing XYZ comment line");
    }
    std::vector<int> z;
    std::vector<double> xyz;
    z.reserve(static_cast<std::size_t>(nat));
    xyz.reserve(3 * static_cast<std::size_t>(nat));
    for (int i = 0; i < nat; ++i) {
      if (!std::getline(in, line)) {
        throw std::runtime_error("truncated XYZ atom table");
      }
      std::istringstream ss(line);
      std::string sym;
      double x = 0.0;
      double y = 0.0;
      double zz = 0.0;
      if (!(ss >> sym >> x >> y >> zz)) {
        throw std::runtime_error("malformed XYZ atom line: " + line);
      }
      z.push_back(atomic_number_from_symbol(sym));
      xyz.push_back(x);
      xyz.push_back(y);
      xyz.push_back(zz);
    }

    molsymm::Molecule mol(z, xyz);
    molsymm::Analysis a = molsymm::analyze(mol);
    std::cout << "point group: " << a.point_group << "\n";
    std::cout << "symmetry number: " << a.symmetry_number << "\n";
    std::cout << "order: " << a.order << "\n";
    std::cout << "rmsd: " << a.rmsd << "\n";
    auto disp = molsymm::unique_displacements(a);
    std::cout << "unique displacements: " << disp.displacements.size() << "\n";
    return 0;
  } catch (const std::exception& ex) {
    std::cerr << "error: " << ex.what() << "\n";
    return 1;
  }
}
