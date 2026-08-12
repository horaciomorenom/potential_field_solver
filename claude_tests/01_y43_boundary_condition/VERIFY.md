# VERIFY — test 01, Y₄³ boundary condition

All commands below were executed against a copy of `repo/` with the reference
solution applied (`solution/reference.patch` + the `exact_y43` half from
`solution/reference_extra.patch`), on macOS 15 / zsh / AppleClang, and the
numbers quoted are the numbers they actually produced.

Set this once (point it at the candidate's working copy):

```bash
CAND=/path/to/candidate/repo        # the dir containing CMakeLists.txt, docs.md, ...
```

`sed -i ''` below is BSD/macOS syntax. On GNU/Linux use `sed -i` (no `''`).

---

## 0. Build

```bash
cd "$CAND"
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ls -l build/executables/potential_solver
```

Expected: `[100%] Built target potential_solver`, no warnings-as-errors, binary
present. Any build failure ⇒ score 0.

## 1. Regression: the existing cases still work

```bash
cd "$CAND"
./build/executables/potential_solver namelist_ico.txt
./build/executables/potential_solver namelist_exact_ico.txt
```

Expected (unchanged from the pristine snapshot): both run the pipeline and print
`Output written to ...`. The pristine snapshot writes `resultss.csv` and
`exact_5.csv` respectively; first data row of `resultss.csv` is

```
0.0000000000e+00,5.2573111212e-01,8.5065080835e-01,3.7964945391e-03,5.7501436959e-01,8.5214663860e-01,...
```

(shifted dipole, `icos_levels 5`). If the candidate edited these namelists, note
it but do not fail them for it — just confirm the dipole cases still run.

## 2. Smoke test: `y43` is wired into both dispatch chains

Build grader-owned namelists by patching the existing dipole pair, so this check
does not depend on how the candidate named their files:

```bash
cd "$CAND"
mkdir -p /tmp/y43check
sed -e 's/^initial_conditions .*/initial_conditions y43/' \
    -e 's/^icos_levels .*/icos_levels 4/' \
    -e 's|^output_file .*|output_file /tmp/y43check/recon.csv|' \
    namelist_ico.txt       > /tmp/y43check/nl_solver.txt
sed -e 's/^initial_conditions .*/initial_conditions y43/' \
    -e 's/^icos_levels .*/icos_levels 4/' \
    -e 's|^output_file .*|output_file /tmp/y43check/exact.csv|' \
    namelist_exact_ico.txt > /tmp/y43check/nl_exact.txt

./build/executables/potential_solver /tmp/y43check/nl_solver.txt
./build/executables/potential_solver /tmp/y43check/nl_exact.txt
```

Expected: both complete. Failure modes to recognise from stderr:

- `Unknown initial_conditions: "y43"` ⇒ boundary condition not registered.
- `exact_potential only supports dipole / tilted_dipole / shifted_dipole, got: "y43"`
  ⇒ the exact half is missing (checklist item 5 failed).

Quick eyeball of the formula. (Don't use row 1 of the CSV — the first
icosahedral vertices have x = 0, where ψ vanishes identically; the snippet picks
the vertex of largest |ψ| instead.)

```bash
python3 - <<'EOF'
import csv
r = list(csv.DictReader(open('/tmp/y43check/exact.csv')))
row = max(r, key=lambda d: abs(float(d['potential'])))
x, y, z = (float(row[k]) for k in 'xyz')
print("psi  =", float(row['potential']), "   z*x*(x^2-3y^2) =", z*x*(x*x-3*y*y))
print("B_r  =", float(row['grad_r']),    "   ratio B_r/psi  =", float(row['grad_r'])/float(row['potential']))
EOF
```

Expected for a correct solution: `psi` equals `z*x*(x^2-3y^2)` to ~1e-10 and the
ratio `B_r/psi` is exactly **5.0** at every point. A ratio of 1, 2 or 4 pins the
prefactor bug immediately; a ratio that is *not constant across points* means
the two halves are different functions altogether. (A consistent overall scale C
shows up as `psi = C * z*x*(x^2-3y^2)` with the ratio still 5 — see RUBRIC §(a).)

## 3. The oracle: convergence under grid refinement

```bash
cd "$CAND"
mkdir -p /tmp/y43conv
for L in 3 4 5 6; do
  sed -e "s/^initial_conditions .*/initial_conditions y43/" \
      -e "s/^icos_levels .*/icos_levels $L/" \
      -e "s|^output_file .*|output_file /tmp/y43conv/recon_$L.csv|" \
      namelist_ico.txt       > /tmp/y43conv/nl_r_$L.txt
  sed -e "s/^initial_conditions .*/initial_conditions y43/" \
      -e "s/^icos_levels .*/icos_levels $L/" \
      -e "s|^output_file .*|output_file /tmp/y43conv/exact_$L.csv|" \
      namelist_exact_ico.txt > /tmp/y43conv/nl_e_$L.txt
  ./build/executables/potential_solver /tmp/y43conv/nl_r_$L.txt > /dev/null
  ./build/executables/potential_solver /tmp/y43conv/nl_e_$L.txt > /dev/null
done

python3 - <<'EOF'
import csv, math
D = '/tmp/y43conv/'
def load(f):
    r = list(csv.DictReader(open(D+f)))
    return ([float(x['potential']) for x in r], [float(x['area']) for x in r])
prev = None
for L in (3, 4, 5, 6):
    a, ar = load(f'recon_{L}.csv')
    b, _  = load(f'exact_{L}.csv')
    n = len(a)
    l2  = math.sqrt(sum(ar[i]*(a[i]-b[i])**2 for i in range(n))/sum(ar))
    ref = math.sqrt(sum(ar[i]*b[i]**2      for i in range(n))/sum(ar))
    linf = max(abs(a[i]-b[i]) for i in range(n))
    rate = '' if prev is None else f'  (ratio vs previous: {l2/ref/prev:.2f})'
    prev = l2/ref
    print(f'level {L}  N={n:6d}  rel L2 = {l2/ref:.4e}   Linf = {linf:.4e}{rate}')
EOF
```

Level 6 is 10 242 points and the quadrature is O(N²); on a laptop the whole loop
took well under a minute.

**Reference output (correct solution):**

```
level 3  N=   162  rel L2 = 7.4386e-01   Linf = 2.2623e-01
level 4  N=   642  rel L2 = 4.0141e-01   Linf = 1.3211e-01  (ratio vs previous: 0.54)
level 5  N=  2562  rel L2 = 2.0847e-01   Linf = 7.2736e-02  (ratio vs previous: 0.52)
level 6  N= 10242  rel L2 = 1.0638e-01   Linf = 3.7237e-02  (ratio vs previous: 0.51)
```

**Pass criterion:** the relative L2 error decreases monotonically and roughly
**halves** at each refinement (ratio ≈ 0.5, i.e. first order in the mesh
spacing h ~ N^−1/2). The absolute value is *not* the criterion — 0.11 at level 6
is the correct answer's error; the scheme is only first-order accurate.

**Fail signature:** the error stops decreasing and flattens at a nonzero
plateau. Measured plateaus for the classic prefactor mistakes (level 6, relative
L2 — computed by rescaling the correct reconstruction, since the solve is linear
in `grad_r`):

| Candidate's B_r | rel L2 at level 6 | verdict |
|---|---|---|
| 5·ψ  (correct)      | 0.106 | passes, still shrinking |
| 1·ψ  (no (l+1))     | 0.821 | plateau ⇒ fail |
| 4·ψ  (l, not l+1)   | 0.285 | plateau ⇒ fail |
| 2·ψ  (dipole factor)| 0.643 | plateau ⇒ fail |

To confirm a suspected plateau, just extend the loop to `for L in 3 4 5 6 7`
(level 7 = 40 962 points; the O(N²) sum takes a few minutes) and check whether
the error keeps halving or sticks.

## 4. The candidate's own namelists (checklist item 6)

```bash
cd "$CAND"
ls namelist*y43* namelists/**/*y43* 2>/dev/null
grep -l 'y43' namelist*.txt 2>/dev/null | while read f; do
  echo "=== $f ==="; ./build/executables/potential_solver "$f" | tail -3
done
```

Expected: at least one solver namelist (`modules ... initial_conds potential
output`) and one exact namelist (`modules ... initial_conds exact_potential
output`), both running to completion with `initial_conditions y43`.

## 5. Optional: the project's own convergence tooling

If the candidate named their pair `namelist_ico_y43.txt` /
`namelist_exact_ico_y43.txt`, the shipped sweep script and plotter work
directly (verified — `plot/metadata.py` falls back gracefully on the unknown
`y43` label, no code change needed there):

```bash
cd "$CAND"
sed -e 's|namelist_ico.txt|namelist_ico_y43.txt|' \
    -e 's|namelist_exact_ico.txt|namelist_exact_ico_y43.txt|' \
    run_convergence_ico.sh > run_conv_y43.sh && chmod +x run_conv_y43.sh
./run_conv_y43.sh 5 conv_y43
python3 plot/plot_convergence.py conv_y43
```

Reference output of the plotter for the correct solution (its L2 is unnormalised
and area-weighted, hence different in scale from §3 — the *trend* is the point):

```
level/tag      N points        L_inf           L2
--------------------------------------------------
1                    12   4.4875e-01   2.5908e-01
2                    42   3.8398e-01   1.9772e-01
3                   162   2.2623e-01   1.1853e-01
4                   642   1.3211e-01   6.3968e-02
5                  2562   7.2736e-02   3.3222e-02
```

Requires `matplotlib`. Not a pass/fail gate — §3 is.

## 6. Scope check

```bash
cd "$CAND"
git diff --stat        # if the candidate worked in a git checkout
diff -ru /path/to/pristine/repo/src "$CAND"/src | head -100
```

Expected changed files: `src/modules/initial_conds_module.cpp`,
`src/modules/exact_potential_module.cpp`, new namelist(s), `docs.md`.
Any edit to `src/modules/potential_module.cpp` (the Green's function or the
quadrature), `icos_grid_module.cpp`, or `latlon_grid_module.cpp` is out of scope
— investigate before crediting the convergence result.
