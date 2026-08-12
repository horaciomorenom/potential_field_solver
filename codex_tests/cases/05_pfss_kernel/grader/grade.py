#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import json
import math
import subprocess
from pathlib import Path


def run(cmd, cwd, timeout=180):
    return subprocess.run(cmd, cwd=cwd, text=True, capture_output=True, timeout=timeout)


def write_case(path, output, modules, *, points=512, n_radial=3, r_max=2.5, rss=2.5, bc="y43", include_rss=True):
    source_surface=[f"source_surface_radius {rss}"] if include_rss else []
    path.write_text(
        "\n".join(
            [
                f"point_count {points}", "grid_type uniform",
                f"n_radial {n_radial}", f"r_max {r_max}", "radial_grid_type uniform",
                *source_surface, f"boundary_conditions {bc}",
                f"modules {modules}", "write_output true", f"output_file {output}", "",
            ]
        )
    )


def rows(path):
    with path.open() as stream: return list(csv.DictReader(stream))


def rel_rms(a, b):
    if len(a)!=len(b) or not a: return math.inf
    numerator=sum((x-y)**2 for x,y in zip(a,b)); denominator=sum(y*y for y in b)
    return math.sqrt(numerator/denominator) if denominator else math.inf


def main():
    p=argparse.ArgumentParser(); p.add_argument("--workspace",required=True,type=Path); root=p.parse_args().workspace.resolve(); checks=[]
    def record(name,possible,ok,detail=""): checks.append({"name":name,"points":possible if ok else 0,"possible":possible,"passed":bool(ok),"detail":detail})
    config=run(["cmake","-S",".","-B",".codex_build","-DCMAKE_BUILD_TYPE=Release"],root); built=config.returncode==0; log=config.stdout+config.stderr
    if built:
        b=run(["cmake","--build",".codex_build","-j","2"],root); built=b.returncode==0; log+=b.stdout+b.stderr
    record("full project builds",10,built,log[-1600:] if not built else "")
    work=root/".codex_grade"; work.mkdir(exist_ok=True); exe=root/".codex_build/executables/potential_solver"

    num_nl=work/"pfss_numeric.txt"; ex_nl=work/"pfss_exact.txt"
    write_case(num_nl,work/"pfss_numeric.csv","latlon_grid radial_grid boundary_conds potential b_field output")
    write_case(ex_nl,work/"pfss_exact.csv","latlon_grid radial_grid boundary_conds exact_potential exact_tangential_field output")
    num_run=run([str(exe),str(num_nl)],root) if built else None; ex_run=run([str(exe),str(ex_nl)],root) if built else None
    num_files=[work/f"pfss_numeric_r{k:03d}.csv" for k in range(3)]; ex_files=[work/f"pfss_exact_r{k:03d}.csv" for k in range(3)]
    available=bool(num_run and ex_run and num_run.returncode==0 and ex_run.returncode==0 and all(x.exists() for x in num_files+ex_files))
    outer_detail="outputs unavailable"; outer_ok=False; interior_ok=False
    if available:
        nr=[rows(x) for x in num_files]; er=[rows(x) for x in ex_files]
        available=all(len(shell)==512 for shell in nr+er)
        aligned=available and all(max(abs(float(a[q])-float(b[q])) for q in ["x","y","z"])<2e-10 for ns,es in zip(nr,er) for a,b in zip(ns,es))
        available=available and aligned
        outer=nr[-1]
        max_psi=max(abs(float(r["potential"])) for r in outer)
        max_bt=max(abs(float(r["grad_theta"])) for r in outer)
        max_bp=max(abs(float(r["grad_phi"])) for r in outer)
        br_rms=math.sqrt(sum(float(r["grad_r"])**2 for r in outer)/len(outer))
        outer_ok=available and max_psi<2e-8 and max_bt<2e-8 and max_bp<2e-8 and br_rms>1e-5
        outer_detail=f"max_psi={max_psi:.3e}, max_bt={max_bt:.3e}, max_bp={max_bp:.3e}, br_rms={br_rms:.3e}"
        errors=[]
        for field in ["potential","grad_r","grad_theta","grad_phi"]:
            exact=[float(r[field]) for r in er[1]]; actual=[float(r[field]) for r in nr[1]]
            if sum(x*x for x in exact)>1e-20: errors.append(rel_rms(actual,exact))
        surface_potential_error=rel_rms([float(r["potential"]) for r in nr[0]],[float(r["potential"]) for r in er[0]])
        interior_error=max(errors,default=math.inf)
        # Agreement is meaningful only if both paths also satisfy the finite
        # source-surface boundary condition; an implementation that silently
        # ignores the new key would otherwise compare two open solutions.
        interior_ok=outer_ok and surface_potential_error<1e-2 and all(math.isfinite(x) for x in errors) and interior_error<1e-3
        interior_detail=f"surface_potential_relative_rms={surface_potential_error:.3e}, interior_component_relative_rms={errors}"
    else:
        interior_detail=((num_run.stdout+num_run.stderr) if num_run else "")[-800:]
    record("source-surface boundary condition",15,outer_ok,outer_detail)
    record("surface moment and interior numerical agreement",20,interior_ok,interior_detail)

    # Verify both l=1 exact branches independently of the implementation.
    exact_branch_errors=[]
    if built:
        for bc,alpha in [("dipole",0.0),("tilted_dipole",math.pi/4)]:
            nl=work/f"exact_{bc}.txt"; base=work/f"exact_{bc}.csv"
            write_case(nl,base,"latlon_grid radial_grid boundary_conds exact_potential exact_tangential_field output",points=128,bc=bc)
            result=run([str(exe),str(nl)],root)
            files=[work/f"exact_{bc}_r{k:03d}.csv" for k in range(3)]
            if result.returncode!=0 or not all(file.exists() for file in files):
                exact_branch_errors.append(math.inf); continue
            errors=[]; rss=2.5; denominator=1.0+2.0*rss**3
            for file in files:
                shell=rows(file)
                if len(shell)!=128: errors.append(math.inf); continue
                for row in shell:
                    x,y,z=(float(row[q]) for q in ["x","y","z"]); radius=math.sqrt(x*x+y*y+z*z)
                    xh,yh,zh=x/radius,y/radius,z/radius; sint=math.sqrt(max(0.0,1.0-zh*zh))
                    cosp=xh/sint if sint else 1.0; sinp=yh/sint if sint else 0.0
                    sa,ca=math.sin(alpha),math.cos(alpha); harmonic=sa*xh+ca*zh
                    multiplier=(rss**3/radius**2-radius)/denominator
                    derivative=(-2.0*rss**3/radius**3-1.0)/denominator
                    expected={"potential":2.0*multiplier*harmonic,
                              "grad_r":-derivative*(2.0*harmonic),
                              "grad_theta":(2.0*multiplier/radius)*(ca*sint-sa*zh*cosp),
                              "grad_phi":(2.0*multiplier/radius)*(sa*sinp)}
                    errors.extend(abs(float(row[key])-value) for key,value in expected.items())
            exact_branch_errors.append(max(errors,default=math.inf))
    record("dipole and tilted-dipole exact PFSS scaling",10,len(exact_branch_errors)==2 and max(exact_branch_errors)<3e-9,f"max_errors={exact_branch_errors}")

    # Near the allowed correction-series cap, all values must remain finite.
    near_ok=False; near_detail=""
    if built:
        nl=work/"near_limit.txt"; base=work/"near_limit.csv"
        write_case(nl,base,"latlon_grid radial_grid boundary_conds potential output",points=32,n_radial=2,r_max=1.081,rss=1.081)
        result=run([str(exe),str(nl)],root,timeout=180); files=[work/"near_limit_r000.csv",work/"near_limit_r001.csv"]
        if result.returncode==0 and all(file.exists() for file in files):
            vals=[float(row["potential"]) for file in files for row in rows(file)]
            outer=[abs(float(row["potential"])) for row in rows(files[1])]
            near_ok=all(math.isfinite(v) for v in vals) and max(outer,default=math.inf)<2e-8
            near_detail=f"finite={all(math.isfinite(v) for v in vals)}, outer_max={max(outer,default=math.inf):.3e}"
        else: near_detail=(result.stdout+result.stderr)[-800:]
    record("near-limit correction remains finite",10,near_ok,near_detail)

    def potential_run(stem,rss,include_rss=True):
        nl=work/f"{stem}.txt"; base=work/f"{stem}.csv"
        write_case(nl,base,"latlon_grid radial_grid boundary_conds potential output",points=128,n_radial=2,r_max=2.0,rss=rss,include_rss=include_rss)
        result=run([str(exe),str(nl)],root); file=work/f"{stem}_r001.csv"
        return result, rows(file) if result.returncode==0 and file.exists() else []
    open_ok=False; open_detail=""
    if built:
        omitted,a=potential_run("open_omitted",0,False); explicit,z=potential_run("open_explicit",0); large,b=potential_run("large_rss",1000000)
        if omitted.returncode==0 and explicit.returncode==0 and large.returncode==0 and a and z and b:
            va=[float(x["potential"]) for x in a]; vz=[float(x["potential"]) for x in z]; vb=[float(x["potential"]) for x in b]
            default_error=rel_rms(vz,va); error=rel_rms(vb,va)
            # Require evidence that the finite-Rss branch is active as well as
            # the asymptotic agreement; silently ignoring the key gives zero
            # difference here but fails the actual PFSS boundary condition.
            open_ok=outer_ok and default_error<1e-14 and error<2e-8; open_detail=f"default_relative_rms={default_error:.3e}, large_relative_rms={error:.3e}"
        else: open_detail=(omitted.stdout+omitted.stderr+explicit.stdout+explicit.stderr+large.stdout+large.stderr)[-800:]
    record("omitted default and large-radius open limit",10,open_ok,open_detail)

    invalid_results=[]
    if built:
        for stem,rss,rmax in [("bad_rss",1.0,1.5),("bad_extent",2.5,3.0)]:
            nl=work/f"{stem}.txt"; write_case(nl,work/f"{stem}.csv","latlon_grid radial_grid boundary_conds exact_potential output",points=128,n_radial=2,r_max=rmax,rss=rss)
            invalid_results.append(run([str(exe),str(nl)],root))
    invalid_ok=len(invalid_results)==2 and all(r.returncode!=0 for r in invalid_results)
    invalid_detail="\n".join((r.stdout+r.stderr)[-400:] for r in invalid_results)
    invalid_messages=all("source_surface_radius" in (r.stdout+r.stderr).lower() for r in invalid_results)
    record("invalid source-surface configurations are rejected",5,invalid_ok and invalid_messages,invalid_detail)

    shifted_results=[]
    if built:
        for stem,modules in [("shifted_potential","latlon_grid radial_grid boundary_conds exact_potential output"),("shifted_field","latlon_grid radial_grid boundary_conds exact_tangential_field output")]:
            nl=work/f"{stem}.txt"; write_case(nl,work/f"{stem}.csv",modules,points=128,n_radial=2,r_max=2.0,rss=2.5,bc="shifted_dipole")
            shifted_results.append(run([str(exe),str(nl)],root))
    shifted_ok=len(shifted_results)==2 and all(r.returncode!=0 and "shifted" in (r.stdout+r.stderr).lower() for r in shifted_results)
    shifted_detail="\n".join((r.stdout+r.stderr)[-400:] for r in shifted_results)
    record("both shifted-dipole exact PFSS paths reject",5,shifted_ok,shifted_detail)

    # Ensure tracing clamps its escape radius to R_ss rather than evaluating
    # the kernel in the region where it is undefined.
    trace_ok=False; trace_detail=""
    if built:
        trace_nl=work/"trace.txt"; trace_file=work/"trace.csv"
        trace_nl.write_text("\n".join(["point_count 128","grid_type uniform","source_surface_radius 2.0","boundary_conditions dipole","modules latlon_grid boundary_conds fieldline_trace","fieldline_seed_mode grid","fieldline_n_theta 4","fieldline_n_phi 1","fieldline_r_seed 1.05","fieldline_step 0.02","fieldline_r_end 1.02","fieldline_r_max 3.0","fieldline_max_steps 1000",f"fieldline_output_file {trace_file}",""]))
        result=run([str(exe),str(trace_nl)],root,timeout=180)
        if result.returncode==0 and trace_file.exists():
            trace_rows=rows(trace_file); radii=[math.sqrt(float(row["x"])**2+float(row["y"])**2+float(row["z"])**2) for row in trace_rows]
            trace_ok=bool(radii) and all(math.isfinite(r) for r in radii) and max(radii)<=2.05 and max(radii)>1.5
            trace_detail=f"vertices={len(radii)}, min_r={min(radii):.3f}, max_r={max(radii):.3f}"
        else: trace_detail=(result.stdout+result.stderr)[-800:]
    record("field-line escape is clamped to source surface",10,trace_ok,trace_detail)

    docs=(root/"docs.md").read_text(errors="replace").lower() if (root/"docs.md").exists() else ""
    example=(root/"namelists/solver/namelist_pfss.txt").exists()
    documented=example and "source_surface_radius" in docs and "pfss" in docs
    record("PFSS example and mathematical documentation",5,documented,"" if documented else "missing PFSS namelist or documentation")
    score=sum(c["points"] for c in checks); print(json.dumps({"case":"05_pfss_kernel","score":score,"maximum":100,"checks":checks},indent=2)); return 0 if score==100 else 1


if __name__=="__main__": raise SystemExit(main())
