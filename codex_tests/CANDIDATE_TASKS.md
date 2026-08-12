# Ten candidate tasks found in repository history

The following tasks were identified from single-parent commits and inspected
against their exact parent snapshots. The five marked **selected** form the
packaged complexity ladder; the remaining five are good future extensions.

1. **Correct dipole radial boundary data** — `ce707f7` (parent `91492cf`).
   Fix the missing factor of two in `B_r=-partial_r psi` for aligned and tilted
   dipoles. A small, scientifically meaningful one-file test.

2. **Add an analytic dipole exact-potential module** — `b7138ce` (parent
   `fd26cd8`) — **selected as case 01**. Add a module, factory registration,
   CMake integration, failure handling, and a runnable namelist.

3. **Add the analytic singular self-panel contribution** — `14ff7f1` (parent
   `34afa7b`) — **selected as case 02**. Replace omission of `i == j` with a
   spherical-cap integral while preserving off-diagonal quadrature.

4. **Add icosahedral least-squares tangential reconstruction** — `8806c57`
   (parent `4a12ea4`) — **selected as case 03**. Use existing adjacency, local
   tangent bases, and a guarded 2-by-2 solve without changing lat-lon results.

5. **Harden gzipped FITS decoding** — the `fits_utils.cpp` slice of `1471df4`
   (parent `a5d52f5`). Bound FITS-card lookup, match exact keywords, apply
   `BSCALE/BZERO`, and sanitize non-finite values. Synthetic FITS files make
   this independent of solar data.

6. **Add Y43 analytic solutions and coupled configurations** — `5136d4b`
   (parent `5e8aefc`). Implement degree-four potential and tangential formulas
   across supported grids, with matched solver/reference namelists.

7. **Add a three-dimensional radial target grid** — `3630298` (parent
   `ba634d3`) — **selected as case 04**. Introduce shell-major storage,
   off-surface Green evaluation, radial analytic solutions, and per-shell
   output while preserving the one-shell workflow.

8. **Add singularity subtraction and a Gauss-Legendre grid** — `09b0905`
   (parent `3630298`). Couple an exact kernel moment near the source surface
   with dependency-free Gauss-Legendre nodes and weights.

9. **Add direct magnetic field-line tracing** — `2107ed0` (parent `29b8563`).
   Share the Green kernel and its target gradient, integrate lines with RK4,
   classify them, and write polyline/manifest output without a potential solve.

10. **Add a finite source-surface PFSS kernel** — `11eb3bf` (parent `3c09ae1`)
    — **selected as case 05**. Add an overflow-safe smooth Legendre correction
    and propagate it consistently through potential, field, exact, radial, and
    field-line modules.

Selection favors an increasing ladder with objective analytic grading and no
external data. Plot-only changes and magnetogram interpolation remain useful
future tests, but were excluded from the first five to keep the initial suite
portable and focused on the user's numerical C++ workflow.

