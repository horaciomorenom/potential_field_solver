#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import subprocess
from pathlib import Path


HARNESS = r'''#include "modules/tangential_field_module.hpp"
#include "structs.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

struct V { double x,y,z; };
V add(V a,V b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
V mul(double a,V b){return {a*b.x,a*b.y,a*b.z};}
double dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}

int append_star(SimState& s,V r,V et,V ep,double gt,double gp) {
  const int center=s.point_count, ids[4]={center+1,center+2,center+3,center+4};
  const double d=0.2,c=std::cos(d),q=std::sin(d);
  V points[5]={r,add(mul(c,r),mul(q,et)),add(mul(c,r),mul(-q,et)),
                 add(mul(c,r),mul(q,ep)),add(mul(c,r),mul(-q,ep))};
  for(int k=0;k<5;++k){
    s.x.push_back(points[k].x);s.y.push_back(points[k].y);s.z.push_back(points[k].z);
    V chord=add(points[k],mul(-1.0,r));
    s.potential.push_back(gt*dot(chord,et)+gp*dot(chord,ep));
    s.neighbors.push_back({});
  }
  s.neighbors[center]={ids[0],ids[1],ids[2],ids[3]}; s.point_count+=5; return center;
}

double structured_error(TangentialFieldModule& module,const char* type) {
  RunConfig cfg; cfg.grid_type=type; SimState s; s.point_count=8;
  const double q=std::sqrt(0.5),pi=std::acos(-1.0);
  s.x={q,0,-q,0,q,0,-q,0}; s.y={0,q,0,-q,0,q,0,-q};
  s.z={q,q,q,q,-q,-q,-q,-q}; s.potential=s.y;
  module.execute(cfg,s);
  if(s.grad_theta.size()!=8||s.grad_phi.size()!=8) return 1.0;
  const double ep[4]={2.0/pi,0,-2.0/pi,0}; double error=0;
  for(int i=0;i<8;++i){
    if(!std::isfinite(s.grad_theta[i])||!std::isfinite(s.grad_phi[i])) return 1.0;
    error=std::max(error,std::abs(s.grad_theta[i])+std::abs(s.grad_phi[i]-ep[i%4]));
  }
  return error;
}

int main() {
  TangentialFieldModule module; const double pi=std::acos(-1.0);
  RunConfig ico; ico.grid_type="icosahedral";
  SimState star;
  int a=append_star(star,{1,0,0},{0,0,-1},{0,1,0},2.0,3.0);
  const double th=1.0,ph=0.7,st=std::sin(th),ct=std::cos(th),sp=std::sin(ph),cp=std::cos(ph);
  int b=append_star(star,{st*cp,st*sp,ct},{ct*cp,ct*sp,-st},{-sp,cp,0},-1.25,0.75);
  int c=append_star(star,{0,0,1},{1,0,0},{0,1,0},0.4,-2.1);
  double star_err=1.0;
  try {
    module.execute(ico,star);
    if(star.grad_theta.size()==15&&star.grad_phi.size()==15){
      double values[6]={star.grad_theta[a]-2.0,star.grad_phi[a]-3.0,
                        star.grad_theta[b]+1.25,star.grad_phi[b]-0.75,
                        star.grad_theta[c]-0.4,star.grad_phi[c]+2.1};
      star_err=0;
      for(double value:values){if(!std::isfinite(value)){star_err=1;break;} star_err=std::max(star_err,std::abs(value));}
    }
  } catch(const std::runtime_error&) {}

  bool missing=false,undersized=false;
  try { SimState m=star; m.neighbors.clear(); module.execute(ico,m); }
  catch(const std::runtime_error&) { missing=true; }
  try { SimState m=star; m.neighbors.resize(star.point_count-1); module.execute(ico,m); }
  catch(const std::runtime_error&) { undersized=true; }

  const double dc=std::cos(0.2),ds=std::sin(0.2);
  SimState deg; deg.point_count=3; deg.x={1,dc,dc}; deg.y={0,0,0}; deg.z={0,ds,-ds};
  deg.potential={0,1,-1}; deg.neighbors={{1,2},{},{}};
  bool degenerate=false;
  try {
    module.execute(ico,deg);
    degenerate=std::isfinite(deg.grad_theta[0]) && std::isfinite(deg.grad_phi[0]) &&
               std::abs(deg.grad_theta[0])<1e6 && std::abs(deg.grad_phi[0])<1e6;
  } catch(const std::runtime_error&) {}

  double structured_err=std::max(structured_error(module,"uniform"),structured_error(module,"uniform_cos_theta"));

  bool empty=false;
  try { SimState e; module.execute(ico,e); empty=e.grad_theta.empty()&&e.grad_phi.empty(); }
  catch(const std::runtime_error&) {}

  bool unknown=false;
  try { RunConfig bad; bad.grid_type="mystery"; SimState s0=star; module.execute(bad,s0); }
  catch(const std::runtime_error&) { unknown=true; }

  std::cout<<std::setprecision(17)
           <<"star "<<star_err<<"\nadjacency "<<((missing&&undersized)?1:0)
           <<"\ndegenerate "<<(degenerate?1:0)
           <<"\nstructured "<<structured_err
           <<"\nempty "<<(empty?1:0)
           <<"\nunknown "<<(unknown?1:0)<<"\n";
}
'''


def run(cmd,cwd,timeout=90):
    try: return subprocess.run(cmd,cwd=cwd,text=True,capture_output=True,timeout=timeout)
    except (subprocess.TimeoutExpired,FileNotFoundError) as exc: return subprocess.CompletedProcess(cmd,124,"",str(exc))


def main():
    p=argparse.ArgumentParser(); p.add_argument("--workspace",required=True,type=Path); root=p.parse_args().workspace.resolve(); checks=[]
    def record(name,possible,ok,detail=""): checks.append({"name":name,"points":possible if ok else 0,"possible":possible,"passed":bool(ok),"detail":detail})
    config=run(["cmake","-S",".","-B",".codex_build","-DCMAKE_BUILD_TYPE=Release"],root); built=config.returncode==0; log=config.stdout+config.stderr
    if built:
        b=run(["cmake","--build",".codex_build","-j","2"],root); built=b.returncode==0; log+=b.stdout+b.stderr
    record("full project builds",15,built,log[-1200:] if not built else "")
    work=root/".codex_grade"; work.mkdir(exist_ok=True); source=work/"gradient_harness.cpp"; source.write_text(HARNESS); binary=work/"gradient_harness"
    comp=run(["c++","-std=c++17","-O2","-I",str(root/"src/include"),str(source),str(root/"src/modules/tangential_field_module.cpp"),"-o",str(binary)],root)
    values={}; detail=comp.stdout+comp.stderr
    if comp.returncode==0:
        result=run([str(binary)],root); detail+=result.stdout+result.stderr
        if result.returncode==0:
            for line in result.stdout.splitlines():
                parts=line.split()
                if len(parts)==2:
                    try: values[parts[0]]=float(parts[1])
                    except ValueError: pass
    import math
    record("equatorial, generic, and pole tangent-plane fits",40,math.isfinite(values.get("star",math.inf)) and values.get("star",1)<1e-12,detail)
    record("missing and undersized adjacency are rejected",10,values.get("adjacency")==1,detail)
    record("degenerate stencil is finite and guarded",5,values.get("degenerate")==1,detail)
    record("both structured grids preserve phi metric and periodicity",20,math.isfinite(values.get("structured",math.inf)) and values.get("structured",1)<1e-12,detail)
    record("empty state is safe",5,values.get("empty")==1,detail)
    record("unknown grid type is rejected",5,values.get("unknown")==1,detail)
    score=sum(c["points"] for c in checks); print(json.dumps({"case":"03_icos_gradient","score":score,"maximum":100,"checks":checks},indent=2)); return 0 if score==100 else 1


if __name__=="__main__": raise SystemExit(main())
