#pragma once
#include <cstddef>

// ---------------------------------------------------------------------------
// 3-D (radial x surface) field indexing.
//
// The sources of the boundary integral always live on the unit sphere, so the
// geometry arrays (x, y, z, areas) and the boundary data (grad_r) stay
// one-dimensional with length n_surface. Only the evaluated fields acquire a
// radial dimension, laid out shell-major (radius slowest, surface index
// fastest):
//
//   value(shell k, surface point i)  ->  field[idx3(k, i, n_surface)]
//
// Consequences of this ordering:
//   * shell k occupies the contiguous range [k*n_surface, (k+1)*n_surface),
//     which is bit-for-bit the layout every surface-only module already
//     expects, so those modules operate on a slice unchanged;
//   * writing one CSV per shell is a contiguous read;
//   * the hot kernel's inner loop streams the same n_surface-length source
//     arrays for every target, independent of target ordering.
//
// Kokkos note: keep this the ONLY place the flattening is written down. The
// port replaces the flat buffer with
//
//   Kokkos::View<double**> potential("psi", n_radial, n_surface);
//
// with the layout deliberately left unspecified (LayoutRight on CPU,
// LayoutLeft on GPU) and iterated with MDRangePolicy<Rank<2>>. That is only
// valid if no call site assumes which index is contiguous -- hence the helper.
// ---------------------------------------------------------------------------
inline std::size_t idx3(int k, int i, int n_surface) {
  return static_cast<std::size_t>(k) * static_cast<std::size_t>(n_surface) +
         static_cast<std::size_t>(i);
}
