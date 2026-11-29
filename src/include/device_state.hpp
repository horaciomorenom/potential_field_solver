#pragma once
#include "grid3d.hpp"
#include "structs.hpp"
#include <Kokkos_Core.hpp>
#include <string>
#include <vector>

// ---------------------------------------------------------------------------
// Trivially-copyable device view bundle of the surface source arrays.
// Passed by value into Kokkos device kernels (PotentialModule, BFieldModule,
// FieldlineModule).
// ---------------------------------------------------------------------------
template <class ViewType> struct SurfaceSourcesViewT {
  ViewType x;
  ViewType y;
  ViewType z;
  ViewType areas;
  ViewType grad_r;
  int n_surface = 0;
};

using SurfaceSourcesView = SurfaceSourcesViewT<Kokkos::View<const double *>>;
using HostSurfaceSourcesView = SurfaceSourcesViewT<
    Kokkos::View<const double *, Kokkos::HostSpace,
                 Kokkos::MemoryTraits<Kokkos::Unmanaged>>>;

// Zero-copy host-side wrapper around SimState's surface std::vectors.
inline HostSurfaceSourcesView make_host_sources_view(const SimState &state) {
  const int N = state.n_surface;
  HostSurfaceSourcesView v;
  v.x = Kokkos::View<const double *, Kokkos::HostSpace,
                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>(state.x.data(),
                                                              N);
  v.y = Kokkos::View<const double *, Kokkos::HostSpace,
                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>(state.y.data(),
                                                              N);
  v.z = Kokkos::View<const double *, Kokkos::HostSpace,
                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>(state.z.data(),
                                                              N);
  v.areas = Kokkos::View<const double *, Kokkos::HostSpace,
                         Kokkos::MemoryTraits<Kokkos::Unmanaged>>(
      state.areas.data(), N);
  v.grad_r = Kokkos::View<const double *, Kokkos::HostSpace,
                          Kokkos::MemoryTraits<Kokkos::Unmanaged>>(
      state.grad_r.data(), N);
  v.n_surface = N;
  return v;
}

// Upload a host std::vector<double> to a 1D device Kokkos::View<double*>.
inline Kokkos::View<double *> upload_1d(const std::string &label,
                                        const std::vector<double> &src) {
  const size_t n = src.size();
  Kokkos::View<double *> d_view(label, n);
  if (n > 0) {
    Kokkos::View<const double *, Kokkos::HostSpace,
                 Kokkos::MemoryTraits<Kokkos::Unmanaged>>
        h_view(src.data(), n);
    Kokkos::deep_copy(d_view, h_view);
  }
  return d_view;
}

// Upload surface source arrays from SimState to device memory.
inline SurfaceSourcesView upload_surface_sources(const SimState &state) {
  SurfaceSourcesView v;
  v.x = upload_1d("src_x", state.x);
  v.y = upload_1d("src_y", state.y);
  v.z = upload_1d("src_z", state.z);
  v.areas = upload_1d("src_areas", state.areas);
  v.grad_r = upload_1d("src_grad_r", state.grad_r);
  v.n_surface = state.n_surface;
  return v;
}

// Download a 2D device field View (n_radial, n_surface) — with layout
// unspecified — back into SimState's flat std::vector<double> indexed by
// idx3(k, i, N).
inline void download_2d_field(const Kokkos::View<double **> &d_field,
                              std::vector<double> &dst) {
  const int n_radial = static_cast<int>(d_field.extent(0));
  const int N = static_cast<int>(d_field.extent(1));
  auto h_field = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),
                                                     d_field);
  dst.resize(static_cast<size_t>(n_radial) * N);
  for (int k = 0; k < n_radial; ++k) {
    for (int i = 0; i < N; ++i) {
      dst[idx3(k, i, N)] = h_field(k, i);
    }
  }
}
