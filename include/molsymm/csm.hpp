#pragma once

#include "molsymm/molecule.hpp"
#include "molsymm/types.hpp"

#include <string>
#include <string_view>
#include <vector>

namespace molsymm {

struct CsmOptions {
  bool mass_weighted = false; // standard Avnir-Zabrodsky CSM is unweighted
  int n_orientations = 64;    // deterministic SO(3) / S^2 multi-start budget
  int exact_bucket_limit = 8; // exact orbit B&B for small species buckets (0 disables)
};

struct CsmResult {
  std::string point_group;
  double value = 0.0;         // continuous symmetry measure S(G) in [0, 100]
  double rmsd = 0.0;          // unweighted/weighted RMS deviation to nearest G geometry (Å)
  Vec3 center = Vec3::Zero(); // geometric centroid (or COM if mass_weighted)
  Mat3 orientation = Mat3::Identity(); // maps centered input -> canonical Cotton frame of G
  std::vector<Vec3> positions;         // nearest exact G-symmetric geometry in input frame
  std::vector<Operation> operations; // exact G operations in centered input frame with permutations
};

/// Compute the Continuous Symmetry Measure S(G) for any point group G
/// (C1, Cs, Ci, Cn, Cnv, Cnh, Dn, Dnh, Dnd, Sn, T, Td, Th, O, Oh, I, Ih, Cinfv, Dinfh, Kh).
CsmResult
csm(const Molecule& molecule, std::string_view point_group, const CsmOptions& options = {});

} // namespace molsymm
