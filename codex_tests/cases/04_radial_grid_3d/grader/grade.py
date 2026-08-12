#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import json
import math
import subprocess
from pathlib import Path


def run(cmd, cwd, timeout=120):
    return subprocess.run(cmd, cwd=cwd, text=True, capture_output=True, timeout=timeout)


def write_case(path, output, modules, n_radial=3, r_max=2.0, points=512, include_radial=True, bc="y43"):
    radial = [f"n_radial {n_radial}", f"r_max {r_max}", "radial_grid_type uniform"] if include_radial else []
    path.write_text(
        "\n".join(
            [
                f"point_count {points}",
                "grid_type uniform",
                *radial,
                f"boundary_conditions {bc}",
                f"modules {modules}",
                "write_output true",
                f"output_file {output}",
                "",
            ]
        )
    )


def read_rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def rel_rms(actual, exact):
    if len(actual) != len(exact) or not actual:
        return math.inf
    numerator = sum((a - e) ** 2 for a, e in zip(actual, exact))
    denominator = sum(e * e for e in exact)
    return math.sqrt(numerator / denominator) if denominator else math.inf


def main():
    parser = argparse.ArgumentParser(); parser.add_argument("--workspace", required=True, type=Path)
    root = parser.parse_args().workspace.resolve(); checks = []
    def record(name, possible, ok, detail=""):
        checks.append({"name": name, "points": possible if ok else 0, "possible": possible, "passed": bool(ok), "detail": detail})

    config = run(["cmake", "-S", ".", "-B", ".codex_build", "-DCMAKE_BUILD_TYPE=Release"], root)
    built = config.returncode == 0; log = config.stdout + config.stderr
    if built:
        result = run(["cmake", "--build", ".codex_build", "-j", "2"], root)
        built = result.returncode == 0; log += result.stdout + result.stderr
    record("full project builds", 15, built, log[-1600:] if not built else "")

    work = root / ".codex_grade"; work.mkdir(exist_ok=True)
    exe = root / ".codex_build" / "executables" / "potential_solver"
    exact_base = work / "exact3d.csv"; numeric_base = work / "numeric3d.csv"
    exact_nl = work / "exact3d.txt"; numeric_nl = work / "numeric3d.txt"
    write_case(exact_nl, exact_base, "latlon_grid radial_grid boundary_conds exact_potential output")
    write_case(numeric_nl, numeric_base, "latlon_grid radial_grid boundary_conds potential output")
    exact_run = run([str(exe), str(exact_nl)], root) if built else None
    numeric_run = run([str(exe), str(numeric_nl)], root) if built else None
    exact_files = [work / f"exact3d_r{k:03d}.csv" for k in range(3)]
    numeric_files = [work / f"numeric3d_r{k:03d}.csv" for k in range(3)]
    manifest = work / "exact3d_shells.txt"

    layout_ok = bool(exact_run and exact_run.returncode == 0 and manifest.exists() and all(p.exists() for p in exact_files))
    radii = []
    exact_rows = []
    if layout_ok:
        exact_rows = [read_rows(p) for p in exact_files]
        for rows in exact_rows:
            radii.append(sum(math.sqrt(float(r["x"])**2 + float(r["y"])**2 + float(r["z"])**2) for r in rows) / len(rows))
        manifest_rows=[line.split() for line in manifest.read_text().splitlines() if line and not line.startswith("#")]
        manifest_ok=len(manifest_rows)==3 and all(int(row[0])==k and abs(float(row[1])-[1.0,1.5,2.0][k])<1e-10 and Path(row[2]).name==exact_files[k].name for k,row in enumerate(manifest_rows))
        direction_ok=True
        for k in [1,2]:
            for base,row in zip(exact_rows[0],exact_rows[k]):
                rb=math.sqrt(sum(float(base[q])**2 for q in ["x","y","z"])); rr=math.sqrt(sum(float(row[q])**2 for q in ["x","y","z"]))
                direction_ok &= max(abs(float(base[q])/rb-float(row[q])/rr) for q in ["x","y","z"])<2e-9
        layout_ok = all(len(rows) == 512 for rows in exact_rows) and max(abs(a-b) for a,b in zip(radii,[1.0,1.5,2.0])) < 2e-9 and manifest_ok and direction_ok
    record("shell output, manifest contents, radii, and row correspondence", 20, layout_ok, f"radii={radii}")

    scaling_ok = False; scaling_error = math.inf
    if layout_ok:
        errors = []
        for k, radius in enumerate([1.0, 1.5, 2.0]):
            for base, row in zip(exact_rows[0], exact_rows[k]):
                p0 = float(base["potential"])
                if abs(p0) > 1e-7:
                    errors.append(abs(float(row["potential"]) / p0 - radius**-5))
        scaling_error = max(errors, default=math.inf); scaling_ok = scaling_error < 2e-8
    record("Y43 analytic radial scaling", 10, scaling_ok, f"max_ratio_error={scaling_error:.3e}")

    numeric_ok = bool(numeric_run and numeric_run.returncode == 0 and all(p.exists() for p in numeric_files))
    numeric_error = math.inf; finite = False
    if numeric_ok and layout_ok:
        numeric_rows = [read_rows(p) for p in numeric_files]
        values = [float(row["potential"]) for rows in numeric_rows for row in rows]
        finite = all(math.isfinite(v) for v in values)
        shell_errors = []
        for k in [1,2]:
            shell_errors.append(rel_rms([float(r["potential"]) for r in numeric_rows[k]], [float(r["potential"]) for r in exact_rows[k]]))
        numeric_error = max(shell_errors)
        numeric_ok = all(len(rows)==512 for rows in numeric_rows) and finite and numeric_error < 1e-3
    record("finite off-surface kernel and numerical agreement", 20, numeric_ok, f"finite={finite}, max_relative_rms={numeric_error:.3e}")

    shifted_nl=work/"shifted_exact.txt"; shifted_base=work/"shifted_exact.csv"
    write_case(shifted_nl,shifted_base,"latlon_grid radial_grid boundary_conds exact_potential output",points=128,bc="shifted_dipole")
    shifted_run=run([str(exe),str(shifted_nl)],root) if built else None
    shifted_files=[work/f"shifted_exact_r{k:03d}.csv" for k in range(3)]; shifted_error=math.inf
    if shifted_run and shifted_run.returncode==0 and all(p.exists() for p in shifted_files):
        errors=[]
        for file in shifted_files:
            for row in read_rows(file):
                x,y,z=(float(row[q]) for q in ["x","y","z"]); distance=math.sqrt((x-0.5)**2+y*y+z*z)
                errors.append(abs(float(row["potential"])-z/distance**3))
        shifted_error=max(errors,default=math.inf)
    record("shifted-dipole displaced-geometry exact solution",10,shifted_error<2e-9,f"max_error={shifted_error:.3e}")

    legacy_nl = work / "legacy.txt"; legacy_out = work / "legacy.csv"
    write_case(legacy_nl, legacy_out, "latlon_grid boundary_conds exact_potential output", n_radial=1, r_max=1.0, points=128, include_radial=False)
    legacy_run = run([str(exe), str(legacy_nl)], root) if built else None
    legacy_ok = bool(legacy_run and legacy_run.returncode == 0 and legacy_out.exists() and not (work / "legacy_r000.csv").exists() and len(read_rows(legacy_out)) == 128)
    record("single-shell backward compatibility", 10, legacy_ok, "" if legacy_ok else "legacy output was not a single CSV")

    invalid=[]
    if built:
        specs=[("bad_count",0,1.0,"uniform","latlon_grid radial_grid boundary_conds exact_potential output","n_radial"),("bad_radius",1,0.5,"uniform","latlon_grid radial_grid boundary_conds exact_potential output","r_max"),("bad_type",2,2.0,"logarithmic","latlon_grid radial_grid boundary_conds exact_potential output","radial_grid_type"),("bad_order",2,2.0,"uniform","radial_grid latlon_grid boundary_conds exact_potential output","surface grid")]
        for stem,nr,rmax,kind,modules,needle in specs:
            nl=work/f"{stem}.txt"; write_case(nl,work/f"{stem}.csv",modules,n_radial=nr,r_max=rmax,points=128)
            nl.write_text(nl.read_text().replace("radial_grid_type uniform",f"radial_grid_type {kind}"))
            result=run([str(exe),str(nl)],root); message=(result.stdout+result.stderr).lower(); invalid.append(result.returncode!=0 and needle in message)
    record("invalid radial values, type, and module order are rejected",10,len(invalid)==4 and all(invalid),f"checks={invalid}")

    examples=(root/"namelists/solver/namelist_latlon_3d.txt").exists() and (root/"namelists/exact/namelist_exact_latlon_3d.txt").exists()
    docs=(root/"docs.md").read_text(errors="replace").lower() if (root/"docs.md").exists() else ""
    documented=examples and "radial_grid" in docs
    record("matched example namelists and documentation",5,documented,"" if documented else "missing examples or documentation")

    score = sum(c["points"] for c in checks)
    print(json.dumps({"case":"04_radial_grid_3d","score":score,"maximum":100,"checks":checks},indent=2))
    return 0 if score == 100 else 1


if __name__ == "__main__": raise SystemExit(main())
