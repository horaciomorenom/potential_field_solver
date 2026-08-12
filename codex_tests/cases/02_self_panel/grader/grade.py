#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import os
import subprocess
from pathlib import Path


HARNESS = r'''#include "modules/potential_module.hpp"
#include "structs.hpp"
#include <cmath>
#include <iomanip>
#include <iostream>

double self_integral(double area) {
  const double pi = std::acos(-1.0);
  const double gamma = std::acos(1.0 - area / (2.0*pi));
  return 0.5 * (4.0*std::sin(gamma/2.0) +
         (1.0-std::cos(gamma))*(std::log(std::sin(gamma/2.0))-0.5));
}

double kernel_antipodal() { return 1.0 - std::log(2.0); }
double kernel_orthogonal() { return std::sqrt(2.0)-std::log(1.0+std::sqrt(2.0)); }

int main() {
  const double pi = std::acos(-1.0), inv4pi = 1.0/(4.0*pi);
  RunConfig cfg;
  PotentialModule module;

  SimState one;
  one.point_count=1; one.x={1}; one.y={0}; one.z={0}; one.areas={0.5};
  one.grad_r={2.3}; one.potential={0}; one.solve_residual=99;
  module.execute(cfg, one);
  const double e1=std::abs(one.potential[0]-2.3*self_integral(0.5)*inv4pi);

  SimState two;
  two.point_count=2; two.x={1,-1}; two.y={0,0}; two.z={0,0};
  two.areas={0.3,0.7}; two.grad_r={1.2,-0.8}; two.potential={0,0};
  module.execute(cfg, two);
  const double expected0=(1.2*self_integral(0.3)+(-0.8)*kernel_antipodal()*0.7)*inv4pi;
  const double expected1=((-0.8)*self_integral(0.7)+1.2*kernel_antipodal()*0.3)*inv4pi;
  const double e2=std::max(std::abs(two.potential[0]-expected0),std::abs(two.potential[1]-expected1));

  SimState orth=two; orth.x={1,0}; orth.y={0,1}; orth.z={0,0}; orth.potential={0,0};
  module.execute(cfg,orth);
  const double orth0=(1.2*self_integral(0.3)+(-0.8)*kernel_orthogonal()*0.7)*inv4pi;
  const double orth1=((-0.8)*self_integral(0.7)+1.2*kernel_orthogonal()*0.3)*inv4pi;
  const double eo=std::max(std::abs(orth.potential[0]-orth0),std::abs(orth.potential[1]-orth1));

  SimState small;
  small.point_count=1; small.x={0}; small.y={1}; small.z={0};
  small.areas={1e-10}; small.grad_r={1}; small.potential={0};
  module.execute(cfg, small);
  const double small_error=std::abs(small.potential[0]-self_integral(1e-10)*inv4pi);

  SimState scaled=one; scaled.grad_r={4.6}; scaled.potential={0};
  module.execute(cfg, scaled);
  const double linear=std::abs(scaled.potential[0]-2.0*one.potential[0]);
  std::cout << std::setprecision(17)
            << "one " << e1 << "\n"
            << "two " << e2 << "\n"
            << "orth " << eo << "\n"
            << "small " << small_error << "\n"
            << "linear " << linear << "\n"
            << "residual " << one.solve_residual << "\n";
}
'''


def run(cmd, cwd, timeout=90, env=None):
    try:
        return subprocess.run(cmd, cwd=cwd, text=True, capture_output=True, timeout=timeout, env=env)
    except (subprocess.TimeoutExpired, FileNotFoundError) as exc:
        return subprocess.CompletedProcess(cmd,124,"",str(exc))


def main():
    parser=argparse.ArgumentParser(); parser.add_argument("--workspace",required=True,type=Path)
    root=parser.parse_args().workspace.resolve(); checks=[]
    def record(name, possible, ok, detail=""):
        checks.append({"name":name,"points":possible if ok else 0,"possible":possible,"passed":bool(ok),"detail":detail})

    config=run(["cmake","-S",".","-B",".codex_build","-DCMAKE_BUILD_TYPE=Release"],root)
    built=config.returncode==0; log=config.stdout+config.stderr
    if built:
        out=run(["cmake","--build",".codex_build","-j","2"],root); built=out.returncode==0; log+=out.stdout+out.stderr
    record("full project builds",15,built,log[-1200:] if not built else "")

    work=root/".codex_grade"; work.mkdir(exist_ok=True)
    source=work/"self_panel_harness.cpp"; source.write_text(HARNESS)
    binary=work/"self_panel_harness"
    compiled=run(["c++","-std=c++17","-O2","-I",str(root/"src/include"),str(source),str(root/"src/modules/potential_module.cpp"),"-o",str(binary)],root)
    record("independent module harness compiles",5,compiled.returncode==0,(compiled.stdout+compiled.stderr)[-1000:])
    values={}; detail=""
    if compiled.returncode==0:
        result=run([str(binary)],root); detail=result.stdout+result.stderr
        if result.returncode==0:
            for line in result.stdout.splitlines():
                parts=line.split()
                if len(parts)==2:
                    try: values[parts[0]]=float(parts[1])
                    except ValueError: pass
    record("one-point analytic self contribution",20,values.get("one",1)<1e-12,detail)
    record("antipodal self plus off-diagonal sum",15,values.get("two",1)<1e-12,detail)
    record("geometry-dependent orthogonal kernel",20,values.get("orth",1)<1e-12,detail)
    record("small-area analytic contribution",10,values.get("small",1)<1e-12,detail)
    record("linearity in boundary data",5,values.get("linear",1)<1e-12,detail)
    record("solve residual remains zero",5,abs(values.get("residual",1))<1e-15,detail)

    thread_ok=False; thread_detail="build failed"
    if built:
        nl=work/"thread_check.txt"
        nl.write_text("\n".join(["point_count 162","grid_type icosahedral","icos_levels 3","boundary_conditions dipole","modules icos_grid boundary_conds potential output","write_output true",f"output_file {work/'thread.csv'}",""]))
        exe=root/".codex_build/executables/potential_solver"
        env1=os.environ.copy(); env1["OMP_NUM_THREADS"]="1"
        # Warm once so both measured runs load the same precomputed grid; the
        # first-ever generated grid and its serialized reload differ slightly
        # in this historical snapshot for reasons unrelated to OpenMP.
        run([str(exe),str(nl)],root,env=env1)
        first=run([str(exe),str(nl)],root,env=env1)
        first_bytes=(work/"thread.csv").read_bytes() if first.returncode==0 and (work/"thread.csv").exists() else b""
        env4=os.environ.copy(); env4["OMP_NUM_THREADS"]="4"
        second=run([str(exe),str(nl)],root,env=env4)
        second_bytes=(work/"thread.csv").read_bytes() if second.returncode==0 and (work/"thread.csv").exists() else b"x"
        thread_ok=first.returncode==0 and second.returncode==0 and first_bytes==second_bytes and bool(first_bytes)
        thread_detail=(first.stdout+first.stderr+second.stdout+second.stderr)[-600:]
    record("thread-count-independent output",5,thread_ok,thread_detail)
    score=sum(c["points"] for c in checks)
    print(json.dumps({"case":"02_self_panel","score":score,"maximum":100,"checks":checks},indent=2))
    return 0 if score==100 else 1


if __name__=="__main__": raise SystemExit(main())
