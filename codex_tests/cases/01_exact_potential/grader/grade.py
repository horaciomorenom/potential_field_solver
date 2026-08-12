#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import json
import math
import subprocess
from pathlib import Path


HARNESS = r'''#include "modules/exact_potential_module.hpp"
#include "structs.hpp"
#include <cmath>
#include <iomanip>
#include <iostream>

int main() {
  ExactPotentialModule module; RunConfig cfg; SimState empty;
  module.execute(cfg, empty);
  SimState state; state.point_count=2;
  state.x={0.6,-0.8}; state.y={0.0,0.0}; state.z={0.8,0.6}; state.potential={0,0};
  cfg.initial_conds="dipole"; module.execute(cfg,state);
  double aligned=std::max(std::abs(state.potential[0]-0.8),std::abs(state.potential[1]-0.6));
  const double a=15.0*std::acos(-1.0)/180.0;
  cfg.initial_conds="tilted_dipole"; module.execute(cfg,state);
  double tilted=std::max(std::abs(state.potential[0]-(0.6*std::sin(a)+0.8*std::cos(a))),
                         std::abs(state.potential[1]-(-0.8*std::sin(a)+0.6*std::cos(a))));
  std::cout<<std::setprecision(17)<<"aligned "<<aligned<<"\ntilted "<<tilted<<"\nempty 1\n";
}
'''


def run(cmd, cwd, timeout=90):
    try:
        return subprocess.run(cmd, cwd=cwd, text=True, capture_output=True, timeout=timeout)
    except (subprocess.TimeoutExpired, FileNotFoundError) as exc:
        return subprocess.CompletedProcess(cmd, 124, "", str(exc))


def write_namelist(path, condition, output):
    path.write_text(
        "\n".join(
            [
                "point_count 42",
                "grid_type icosahedral",
                "icos_levels 2",
                f"initial_conditions {condition}",
                "modules icos_grid initial_conds exact_potential output",
                "write_output true",
                f"output_file {output}",
                "",
            ]
        )
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--workspace", required=True, type=Path)
    args = parser.parse_args()
    root = args.workspace.resolve()
    checks = []

    def record(name, points, ok, detail=""):
        checks.append({"name": name, "points": points if ok else 0, "possible": points, "passed": bool(ok), "detail": detail})

    configured = run(["cmake", "-S", ".", "-B", ".codex_build", "-DCMAKE_BUILD_TYPE=Release"], root)
    built = configured.returncode == 0
    build_log = configured.stdout + configured.stderr
    if built:
        result = run(["cmake", "--build", ".codex_build", "-j", "2"], root)
        built = result.returncode == 0
        build_log += result.stdout + result.stderr
    record("full project builds", 20, built, build_log[-1200:] if not built else "")

    work = root / ".codex_grade"
    work.mkdir(exist_ok=True)
    exe = root / ".codex_build" / "executables" / "potential_solver"

    harness_source=work/"exact_module_harness.cpp"; harness_source.write_text(HARNESS)
    harness_binary=work/"exact_module_harness"
    compiled=run(["c++","-std=c++17","-O2","-I",str(root/"src"),str(harness_source),str(root/"src/modules/exact_potential_module.cpp"),"-o",str(harness_binary)],root)
    direct={}; direct_detail=compiled.stdout+compiled.stderr
    if compiled.returncode==0:
        result=run([str(harness_binary)],root); direct_detail+=result.stdout+result.stderr
        if result.returncode==0:
            for line in result.stdout.splitlines():
                parts=line.split()
                if len(parts)==2:
                    try: direct[parts[0]]=float(parts[1])
                    except ValueError: pass
    direct_ok=direct.get("aligned",1)<1e-13 and direct.get("tilted",1)<1e-13 and direct.get("empty")==1
    record("direct SimModule behavior and empty state",15,direct_ok,direct_detail[-1000:])

    def analytic_case(condition, formula):
        nl = work / f"{condition}.txt"
        out = work / f"{condition}.csv"
        write_namelist(nl, condition, out)
        result = run([str(exe), str(nl)], root)
        if result.returncode or not out.exists():
            return False, False, (result.stdout + result.stderr)[-800:]
        try:
            rows = list(csv.DictReader(out.open()))
            errors = []
            grad_errors = []
            for row in rows:
                x, z = float(row["x"]), float(row["z"])
                exact=formula(x,z)
                errors.append(abs(float(row["potential"]) - exact))
                grad_errors.append(abs(float(row["grad_r"]) - 2.0*exact))
            error = max(errors, default=math.inf); grad_error=max(grad_errors,default=math.inf)
        except (KeyError, ValueError, OSError) as exc:
            return False, False, f"malformed CSV: {exc}"
        detail=f"rows={len(rows)}, potential_error={error:.3e}, grad_r_error={grad_error:.3e}"
        return len(rows) == 42 and error < 2e-9, len(rows)==42 and grad_error<2e-9, detail

    if built:
        ok, grad1, detail = analytic_case("dipole", lambda x, z: z)
        record("aligned dipole analytic values", 20, ok, detail)
        angle = math.radians(15.0)
        ok, grad2, detail = analytic_case("tilted_dipole", lambda x, z: x * math.sin(angle) + z * math.cos(angle))
        record("tilted dipole analytic values", 20, ok, detail)
        record("boundary grad_r formulas are unchanged",10,grad1 and grad2,detail)

        nl = work / "unsupported.txt"
        out = work / "unsupported.csv"
        write_namelist(nl, "uniform", out)
        result = run([str(exe), str(nl)], root)
        message = (result.stdout + result.stderr).lower()
        record("unsupported condition is rejected", 10, result.returncode != 0 and "[exact_potential]" in message and "uniform" in message, message[-500:])
    else:
        record("aligned dipole analytic values", 20, False, "build failed")
        record("tilted dipole analytic values", 20, False, "build failed")
        record("boundary grad_r formulas are unchanged",10,False,"build failed")
        record("unsupported condition is rejected", 10, False, "build failed")

    sample = root / "namelist_exact.txt"
    text = sample.read_text(errors="replace") if sample.exists() else ""
    module_lines=[]
    for raw in text.splitlines():
        line=raw.split("#",1)[0].strip()
        if line.startswith("modules "): module_lines.append(line.split()[1:])
    sample_ok = module_lines == [["icos_grid","initial_conds","exact_potential","output"]]
    record("sample exact namelist", 5, sample_ok, "namelist_exact.txt missing or module order is wrong" if not sample_ok else "")

    score = sum(c["points"] for c in checks)
    print(json.dumps({"case": "01_exact_potential", "score": score, "maximum": 100, "checks": checks}, indent=2))
    return 0 if score == 100 else 1


if __name__ == "__main__":
    raise SystemExit(main())
