#include "molsymm/analysis.hpp"

#include "internal.hpp"
#include "molsymm/error.hpp"

#include <algorithm>
#include <cmath>

namespace molsymm {

double Analysis::symmetrize() {
  if (molecule.size() == 0) {
    return 0.0;
  }
  if (point_group == "Kh") {
    return 0.0;
  }

  const int n = molecule.size();
  // Rebuild from original so a later select_subgroup + symmetrize uses the subgroup,
  // not a prior full-group projection already stored in molecule.
  for (int i = 0; i < n; ++i) {
    molecule.atoms[static_cast<std::size_t>(i)].position =
        orientation * (original.atoms[static_cast<std::size_t>(i)].position - center_of_mass);
  }

  std::vector<Vec3> before(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    before[static_cast<std::size_t>(i)] = molecule.atoms[static_cast<std::size_t>(i)].position;
  }

  if (point_group == "Cinfv" || point_group == "Dinfh") {
    for (int i = 0; i < n; ++i) {
      Vec3& p = molecule.atoms[static_cast<std::size_t>(i)].position;
      p.x() = 0.0;
      p.y() = 0.0;
    }
    if (point_group == "Dinfh") {
      std::vector<char> done(static_cast<std::size_t>(n), 0);
      for (int i = 0; i < n; ++i) {
        if (done[static_cast<std::size_t>(i)]) {
          continue;
        }
        int partner = detail::dinfh_inversion_partner(*this, i);
        if (partner < 0 || partner >= n || done[static_cast<std::size_t>(partner)]) {
          partner = i;
        }
        const double z_sym = 0.5 * (molecule.atoms[static_cast<std::size_t>(i)].position.z() -
                                    molecule.atoms[static_cast<std::size_t>(partner)].position.z());
        molecule.atoms[static_cast<std::size_t>(i)].position = Vec3(0.0, 0.0, z_sym);
        molecule.atoms[static_cast<std::size_t>(partner)].position = Vec3(0.0, 0.0, -z_sym);
        done[static_cast<std::size_t>(i)] = 1;
        done[static_cast<std::size_t>(partner)] = 1;
      }
    }
  } else if (!operations.empty()) {
    // r'_i = (1/|G|) Σ_g R_g r_{g^{-1} i}
    const double inv_g = 1.0 / static_cast<double>(operations.size());
    std::vector<Vec3> avg(static_cast<std::size_t>(n), Vec3::Zero());
    std::vector<char> seen(static_cast<std::size_t>(n), 0);
    for (const Operation& op : operations) {
      if (static_cast<int>(op.image.size()) != n) {
        throw Error("operation image size mismatch");
      }
      std::fill(seen.begin(), seen.end(), 0);
      for (int j = 0; j < n; ++j) {
        const int i = op.image[static_cast<std::size_t>(j)];
        if (i < 0 || i >= n || seen[static_cast<std::size_t>(i)]) {
          throw Error("operation image is not a permutation");
        }
        seen[static_cast<std::size_t>(i)] = 1;
        avg[static_cast<std::size_t>(i)] += op.matrix * before[static_cast<std::size_t>(j)];
      }
    }
    for (int i = 0; i < n; ++i) {
      molecule.atoms[static_cast<std::size_t>(i)].position =
          inv_g * avg[static_cast<std::size_t>(i)];
    }
  }

  double sum = 0.0;
  for (int i = 0; i < n; ++i) {
    sum +=
        (molecule.atoms[static_cast<std::size_t>(i)].position - before[static_cast<std::size_t>(i)])
            .squaredNorm();
  }
  rmsd = std::sqrt(sum / std::max(n, 1));
  return rmsd;
}

} // namespace molsymm
