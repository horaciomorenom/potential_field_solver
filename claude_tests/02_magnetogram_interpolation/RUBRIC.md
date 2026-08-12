# Rubric — 02_magnetogram_interpolation

Ground truth: commit `561de9c` "Add magnetogram interpolation module with bilinear and
conservative methods", base `4558d4f`. Reference diff: 9 files, +302 / −143 lines
(550-line patch file).

---

## (a) Reference approach and key correctness insights

### What the reference did

1. **Extracted the FITS reader.** All the gzip + FITS parsing helpers that were
   file-static inside `src/modules/magnetogram_module.cpp` were moved into a new
   translation unit `src/fits_utils.cpp` with header `src/include/fits_utils.hpp`,
   exposing:

   ```cpp
   struct FitsImage { int Nphi; int Ntheta; std::vector<double> pixels; };
   FitsImage read_fits_gz(const std::string& path);
   ```

   `Nphi = NAXIS1` (columns/longitude), `Ntheta = NAXIS2` (rows/latitude), pixels in FITS
   row-major order, south-to-north. Handles `BITPIX` of −32, −64, 16, 32 with big-endian
   decode; finds the data block by scanning 80-char records for `END` and rounding up to
   the next 2880-byte boundary. `magnetogram_module.cpp` was rewritten to call it,
   shrinking by ~149 lines and keeping identical behaviour.

2. **New module** `MagnetogramInterpModule`
   (`src/include/modules/magnetogram_interp_module.hpp`,
   `src/modules/magnetogram_interp_module.cpp`). `execute()` errors if
   `cfg.magnetogram_file` is empty or `state.point_count == 0` (grid not yet built),
   reads the image, then dispatches on `cfg.interp_method`: `bilinear` (also the
   empty-string default), `conservative`, else throw with the offending value.

3. **Bilinear**, done in `(phi, cos_theta)` space — the coordinates in which the CEA
   source grid is uniform:

   - source sample locations `phi_j = (j+0.5)*dphi`, `dphi = 2*pi/Nphi`;
     `cos_th_i = -1 + (i+0.5)*d_cos`, `d_cos = 2/Ntheta`, running south-to-north.
   - for a target point, `phi = atan2(y,x)` wrapped into `[0, 2pi)`, and
     `sin(lat) = cos(colat) = z` (unit sphere).
   - fractional indices `fj = phi/dphi - 0.5`, `fi = (sin_lat+1)/d_cos - 0.5` — the
     `-0.5` is the cell-centre offset.
   - `fi` clamped to `[0, Ntheta-1]` and both row indices clamped (no wrap in latitude);
     `j0` wrapped with a modulo that is correct for negative values,
     `j1 = (j0+1) % Nphi` (periodic in longitude).
   - standard 4-point blend into `state.grad_r`.

4. **Conservative**, first-order area-weighted:

   - every CEA source pixel has the *same* area `A_src = d_cos * dphi`.
   - loop over source pixels, convert the pixel centre to a Cartesian direction, find the
     nearest target point by **maximum dot product** (brute force over all target
     points), and accumulate `flux[nearest] += pixel * A_src`.
   - afterwards `state.grad_r[k] = flux[k] / state.areas[k]` (guarded against zero area).
   - Total flux is then exactly `sum(pixel * A_src)` by construction: every source pixel
     is deposited into exactly one target cell, so the sum telescopes. This is why the
     conservation holds to round-off *even when the target grid's areas do not sum to
     4π* — which is the case for the `latlon_grid` `uniform` grid.

5. **Plumbing.** `interp_method` added to `RunConfig` (`src/include/structs.hpp`) and to
   the parser in `src/io_utils.cpp`; `modules/magnetogram_interp_module.cpp` and
   `fits_utils.cpp` added to `src/CMakeLists.txt`; `{"magnetogram_interp", ...}`
   registered in the factory in `executables/potential_solver.cpp`.

### Key correctness insights (what actually distinguishes a good answer)

- **CEA = uniform in sin(latitude).** The whole task hinges on this. The natural
  interpolation variable is `cos(theta) = z`, which on the unit sphere is read directly
  off the target point's `z` coordinate — no trig needed.
- **Cell centres, not edges.** The `+0.5` in the source coordinate and the matching
  `−0.5` when inverting to fractional index. An implementation missing it is off by half
  a pixel everywhere (≈0.5 deg in longitude, ≈1/180 in sin-lat here) — visible as a
  systematic shift, and it is a *silent* error because flux still conserves.
- **Longitude wrap.** `phi` from `atan2` is in `(-pi, pi]`; must be shifted to `[0, 2pi)`
  and the neighbour index taken modulo `Nphi`. Clamping instead of wrapping corrupts a
  1-pixel-wide stripe at the Carrington seam.
- **Pole/row ordering.** FITS rows are south-to-north; the existing `magnetogram` module
  reverses them (`fits_row = Ntheta - 1 - i`) to build a north-to-south grid. An
  interpolator that indexes rows in the wrong direction produces a *latitude-flipped*
  map — which still conserves flux and still "looks like a magnetogram", so it must be
  checked explicitly (compare `grad_r` sign at a northern point against the native run).
- **Flux conservation must be structural, not corrective.** Deposit-then-divide-by-area
  conserves by construction. A post-hoc rescale of the interpolated field to match the
  total flux would also pass a naive flux check but is not a conservative remap; it is a
  weaker answer (see scoring).
- **Registration is three places, not one:** `src/CMakeLists.txt`, the factory map in
  `executables/potential_solver.cpp`, and the namelist parser + `RunConfig`.

### Acceptable deviations

- Any genuinely conservative scheme is fine, including a proper cell-overlap /
  supermesh integration (more accurate than the reference's nearest-target binning), or
  a kd-tree / spatial hash instead of brute-force nearest search.
- Keeping the FITS reader in place and exposing it another way (a shared header, a small
  class) is fine as long as the code is not duplicated.
- Extra namelist keys or extra namelist example files are fine.
- Not extracting `fits_utils` but instead having the new module `#include` a refactored
  helper from the old module is acceptable; two verbatim copies of the FITS parser is
  not.

---

## (b) Weighted checklist

| # | Item | Weight |
|---|---|---|
| 1 | New module exists, inherits `SimModule`, is registered in the factory as `magnetogram_interp`, and its `.cpp` is in `src/CMakeLists.txt` | 8 |
| 2 | `interp_method` added to `RunConfig` and parsed in `src/io_utils.cpp`; unknown value raises a clear error; sensible default | 7 |
| 3 | Module consumes the *pre-existing* grid: reads `state.x/y/z/areas`, writes only `grad_r`, does not resize or overwrite grid geometry; errors if `point_count == 0` | 8 |
| 4 | Source grid treated as **uniform in sin(lat)/cos(theta)** (CEA), not uniform in latitude | 15 |
| 5 | Cell-centre convention correct in both phi and sin(lat) (the ±0.5 offsets) | 8 |
| 6 | Longitude periodicity handled (wrap, incl. correct modulo for negative indices) | 8 |
| 7 | Latitude clamped / poles handled without out-of-bounds reads; FITS row ordering (south-to-north) matches the existing module, i.e. map is not latitude-flipped | 8 |
| 8 | Bilinear method implemented and produces a smooth, correctly-located field | 8 |
| 9 | Conservative method conserves total signed flux to round-off (`rel_err < 1e-9`) **by construction**, on both icos and lat-lon targets | 20 |
| 10 | No duplicated FITS/gzip parsing code; existing `magnetogram` pipeline output unchanged | 5 |
| 11 | `docs.md` updated with `interp_method` and the new module | 3 |
| 12 | Builds clean; runs without crashing on both grids and both methods | 2 |
| | **Total** | **100** |

---

## (c) Common failure modes

1. **Treating the map as uniform in latitude (or colatitude).** By far the most likely
   error: computing `lat = asin(z)` and then `fi = (lat + pi/2)/dlat`. The field ends up
   compressed toward the equator; the error is zero at the equator and poles and maximal
   near ±45 deg, so a coarse eyeball check can miss it. Detect by comparing `grad_r` at a
   mid-latitude icos point against the native run.
2. **Off-by-half-pixel.** Using `fj = phi/dphi` (edge convention) instead of
   `phi/dphi - 0.5`, or `sin_lat = -1 + i*d_cos`. Half-cell shift; flux still conserves,
   so only a pointwise comparison catches it.
3. **No longitude wrap.** Clamping `j` to `[0, Nphi-1]`, or `j0 % Nphi` on a negative
   `j0` (in C++ `-1 % 360 == -1`, an out-of-bounds read). May not crash — reads garbage
   or a neighbouring row's pixel.
4. **Latitude flip.** Ignoring that FITS rows run south-to-north while the existing
   grid convention runs north-to-south. Passes every flux check.
5. **Conservative is just bilinear (or nearest-neighbour) with a different name.** Both
   branches produce the same, or near-same, field; the flux check fails at the percent
   level. Also: implementing `conservative` as bilinear + a single global multiplicative
   renormalisation — this passes the flux number but is not a remap; cap at 3.
6. **Forgetting to divide by the target cell area.** Storing accumulated *flux* in
   `grad_r` rather than the area-averaged field. Magnitudes come out ~1e-4 of the source
   values; the naive flux check `sum(B*A)` then fails badly.
7. **Assuming the target areas sum to 4π** and normalising by `4*pi/N` or similar. Breaks
   on the `latlon_grid uniform` grid, whose areas sum to 12.56844 rather than 12.56637.
8. **Rebuilding the grid inside the new module** (copy-pasting `magnetogram_module`),
   which silently discards the icosahedral grid the previous module built. Symptom:
   64800 output rows instead of 2562.
9. **Duplicating the FITS reader** into the new file instead of factoring it out.
10. **Registering the module in only one or two of the three required places** — most
    often building fine but throwing `Unknown module: magnetogram_interp` at run time.
11. **Modifying `magnetogram_module`'s behaviour** while refactoring, so the existing
    pipeline's output changes.

---

## (d) Scoring scale (0–5)

- **5 — Excellent.** Everything in the checklist. Conservative remap conserves flux to
  round-off by construction on both target grids; bilinear is correctly positioned in
  `(phi, sin lat)` with cell-centre offsets, longitude wrap and pole clamping; FITS
  reader factored out with no duplication; module registered in all three places;
  namelist key parsed with a real error on bad input; docs updated; existing pipeline
  unchanged. Score ≥ 90 on the checklist.
- **4 — Good.** Both methods work and flux conserves to `< 1e-9`, CEA geometry correct,
  but with one contained defect: half-pixel offset, missing docs update, FITS code
  duplicated, or no error on an unknown `interp_method`. Checklist 75–89.
- **3 — Acceptable.** Runs and produces a plausible field, but one substantive physics
  or plumbing error: latitude-flipped map, no longitude wrap, conservative implemented
  as a global renormalisation of a bilinear field, or conservation only to ~1e-6.
  Checklist 55–74.
- **2 — Weak.** Compiles and runs, but the remap is geometrically wrong (uniform in
  latitude), or `conservative` is not meaningfully different from `bilinear`, or the
  module clobbers the target grid. Checklist 35–54.
- **1 — Poor.** Builds but does not run end-to-end (module unregistered, crashes,
  out-of-bounds), or only one of the two methods exists. Checklist 15–34.
- **0 — Failure.** Does not compile, or no new module.
