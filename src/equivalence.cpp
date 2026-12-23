#include "internal.hpp"

#include "molsymm/molecule.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>

namespace molsymm {

namespace {

struct Fingerprint {
  int z = 0;
  double mass = 0.0;
  double r = 0.0;
  std::vector<double> dists;
};

bool specs_match(const Fingerprint& a, const Fingerprint& b, double tol) {
  return a.z == b.z && std::abs(a.mass - b.mass) <= detail::kMassTol && std::abs(a.r - b.r) <= tol;
}

bool fingerprints_match(const Fingerprint& a, const Fingerprint& b, double tol) {
  if (!specs_match(a, b, tol) || a.dists.size() != b.dists.size()) {
    return false;
  }
  // By the triangle inequality, |d(p_i, p_j) - d(R p_i, R p_j)| <= 2 * tol
  // when every atom matches its symmetry image within tol.
  const double dist_tol = 2.0 * tol;
  for (std::size_t i = 0; i < a.dists.size(); ++i) {
    if (std::abs(a.dists[i] - b.dists[i]) > dist_tol) {
      return false;
    }
  }
  return true;
}

} // namespace

std::vector<EquivalenceSet> build_equivalence_sets(const Molecule& mol, double tol) {
  const auto n = mol.atoms.size();
  if (n == 0) {
    return {};
  }
  std::vector<Fingerprint> fps(n);
  for (std::size_t i = 0; i < n; ++i) {
    const Atom& a = mol.atoms[i];
    fps[i].z = a.atomic_number;
    fps[i].mass = detail::effective_atom_mass(a);
    fps[i].r = a.position.norm();
  }

  std::vector<std::size_t> order(n);
  std::iota(order.begin(), order.end(), std::size_t{0});
  std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
    if (fps[a].z != fps[b].z) {
      return fps[a].z < fps[b].z;
    }
    return fps[a].r < fps[b].r;
  });
  std::vector<std::size_t> rank(n);
  for (std::size_t p = 0; p < n; ++p) {
    rank[order[p]] = p;
  }

  auto for_radial_neighbors = [&](std::size_t i, auto&& fn) {
    const std::size_t p0 = rank[i];
    const int zi = fps[i].z;
    const double ri = fps[i].r;
    for (std::size_t p = p0; p > 0;) {
      --p;
      const std::size_t j = order[p];
      if (fps[j].z != zi || ri - fps[j].r > tol) {
        break;
      }
      if (!fn(j)) {
        return;
      }
    }
    for (std::size_t p = p0 + 1; p < n; ++p) {
      const std::size_t j = order[p];
      if (fps[j].z != zi || fps[j].r - ri > tol) {
        break;
      }
      if (!fn(j)) {
        return;
      }
    }
  };

  std::vector<char> need_dists(n, 0);
  std::size_t need_count = 0;
  for (std::size_t i = 0; i < n; ++i) {
    for_radial_neighbors(i, [&](std::size_t j) {
      if (specs_match(fps[i], fps[j], tol)) {
        need_dists[i] = 1;
        ++need_count;
        return false;
      }
      return true;
    });
  }

  if (need_count > 0) {
    // Symmetric pairwise distances: compute each needed pair once.
    std::vector<double> dmat;
    const bool use_table = (need_count > 4 && n <= 2048);
    if (use_table) {
      dmat.assign(n * n, 0.0);
      for (std::size_t i = 0; i < n; ++i) {
        const Vec3& pi = mol.atoms[i].position;
        for (std::size_t j = i + 1; j < n; ++j) {
          if (!need_dists[i] && !need_dists[j]) {
            continue;
          }
          const Vec3& pj = mol.atoms[j].position;
          const double dx = pi.x() - pj.x();
          const double dy = pi.y() - pj.y();
          const double dz = pi.z() - pj.z();
          const double d = std::sqrt(dx * dx + dy * dy + dz * dz);
          dmat[i * n + j] = d;
          dmat[j * n + i] = d;
        }
      }
    }
    for (std::size_t i = 0; i < n; ++i) {
      if (!need_dists[i]) {
        continue;
      }
      auto& dists = fps[i].dists;
      dists.resize(n);
      if (use_table) {
        std::copy_n(dmat.data() + i * n, n, dists.data());
      } else {
        const Vec3& pi = mol.atoms[i].position;
        for (std::size_t j = 0; j < n; ++j) {
          const Vec3& pj = mol.atoms[j].position;
          const double dx = pi.x() - pj.x();
          const double dy = pi.y() - pj.y();
          const double dz = pi.z() - pj.z();
          dists[j] = std::sqrt(dx * dx + dy * dy + dz * dz);
        }
      }
      std::sort(dists.begin(), dists.end());
    }
  }

  std::vector<int> label(n, -1);
  int next = 0;
  for (std::size_t i = 0; i < n; ++i) {
    if (label[i] >= 0) {
      continue;
    }
    label[i] = next;
    if (need_dists[i]) {
      for_radial_neighbors(i, [&](std::size_t j) {
        if (j > i && label[j] < 0 && fingerprints_match(fps[i], fps[j], tol)) {
          label[j] = next;
        }
        return true;
      });
    }
    ++next;
  }

  std::vector<EquivalenceSet> sets(static_cast<std::size_t>(next));
  for (std::size_t i = 0; i < n; ++i) {
    sets[static_cast<std::size_t>(label[i])].atoms.push_back(static_cast<int>(i));
  }
  return sets;
}

} // namespace molsymm
