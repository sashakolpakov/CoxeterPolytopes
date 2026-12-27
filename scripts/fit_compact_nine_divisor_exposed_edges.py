"""Fit pairs of exposed edges in a divisor chamber independent of the Conway chamber."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from flint import arb,arb_mat,ctx
import networkx as nx

from check_conway_nine_intersecting_caps import stack
from search_compact_nine_shared_edge_cycle import finite_graph, fit, parity, possible_frames, shared_edges
from solve_compact_distance_lp import ROOT, inherited_lock


def main():
    inherited_lock()
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--pool",required=True,type=Path)
    ap.add_argument("--vertices",required=True,type=Path)
    ap.add_argument("--out",required=True,type=Path)
    args=ap.parse_args()
    pool,vertices,out=[(ROOT/f).resolve() for f in (args.pool,args.vertices,args.out)]
    if out.exists() or not __debug__ or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use fresh results and enabled assertions")
    data=json.loads(pool.read_bytes())
    source=json.loads(vertices.read_bytes())
    assert source["source_sha256"][pool.relative_to(ROOT).as_posix()]==sha256(pool.read_bytes()).hexdigest()
    ctx.prec=192
    root=arb(2).sqrt();half=arb(1)/2
    B=arb_mat([[1,-half,-half],[-half,1,-1/root],[-half,-1/root,1]])
    inv=B.inv()
    g=arb_mat([[B[i,j] if i<3 and j<3 else int(i==j) for j in range(10)] for i in range(10)])
    walls=[arb_mat([[root*int(i==j) for j in range(10)]]) for i in range(3)]
    for j in range(7):
        row=[0]*10
        if j<6:
            row[3+j],row[4+j]=-1,1
        else:
            row[8],row[9]=-1,-1
        walls.append(arb_mat([row]))
    def number(pair):
        a,b=map(Fraction,pair)
        return arb(a.numerator)/a.denominator+root*arb(b.numerator)/b.denominator
    for entry in data["compatible_caps"]:
        p,h=entry["triangle"],entry["transverse"]
        P=-(2*number(entry["A"])).sqrt()*arb_mat([p])*inv
        s=(2*number(entry["S"])).sqrt()
        walls.append(arb_mat([[P[0,i] for i in range(3)]+[s*v for v in h]]))
    n=len(walls)
    assert n==source["walls"] and n<=60
    products=stack(walls)*g*stack(walls).transpose()
    known={(i,j):m for i,j,m in source["finite_contacts"]}
    for i,j in combinations(range(n),2):
        if (i,j) in known:
            m=known[i,j]
            assert products[i,j].overlaps(0 if m==2 else -2*(arb.pi()/m).cos())
        else:
            assert products[i,j]<-2
    center=-arb_mat([[1,1,1]])*inv
    for j in range(3,60):
        eps=arb(1)/(2**j)
        interior=arb_mat([[center[0,i] for i in range(3)]+[eps*i for i in range(7,0,-1)]])
        if (interior*g*interior.transpose())[0,0]<0 and all((interior*g*w.transpose())[0,0]<0 for w in walls):
            break
    else:
        raise ValueError("No strict interior certified")
    frames={tuple(v) for v in source["frames"]}
    exposed,pairs=shared_edges(frames,products)
    pairs=[(*p[:-1],[set(range(n))]) for p in pairs]
    new,recs,trials=fit(g,walls,products,interior,pairs,96)
    thresholds=[arb(0)]+[-2*(arb.pi()/m).cos() for m in range(3,129)]
    raw=stack(walls+new)
    G=raw*g*raw.transpose()
    after=possible_frames(finite_graph(G,len(walls)+len(new),thresholds),G)
    for idx,rec in enumerate(recs,n):
        assert all(tuple(sorted((*t,idx))) in after for t in rec["edges"])
    result=parity(after)
    options=[n+i for i,r in enumerate(recs) if r["common_parent_retained"]]
    compatible=nx.Graph()
    compatible.add_nodes_from(options)
    compatible.add_edges_from((a,b) for a,b in combinations(options,2) if G[a,b]<-2)
    # Each retained option has certified finite or separated contacts with
    # all original walls; strict separation suffices between distinct options.
    chosen=[]
    for start in options:
        trial=[start]
        for i in sorted(set(options)-{start},key=lambda j:-compatible.degree(j)):
            if all(compatible.has_edge(j,i) for j in trial):
                trial.append(i)
        if len(trial)>len(chosen):
            chosen=trial
    report=dict(status="NO_COMPACT_SELECTION" if not result["relaxation_cycles"] else "CYCLE_REQUIRES_EXACT_CHECK",
                original_walls=n,original_finite_vertices=len(frames),exposed_edges=exposed,
                edge_pairs=len(pairs),fitted_systems=trials,new_mirrors=len(new),final_pool=n+len(new),
                distinct_completed_edges=len({tuple(t) for r in recs for t in r["edges"]}),
                individually_compatible_with_all_original=len(options),simultaneous_with_original=chosen,
                simultaneous_completed_edges=len({tuple(t) for i in chosen for t in recs[i-n]["edges"]}),
                cycle_test=result,mirror_records=recs,
                source_sha256={p.relative_to(ROOT).as_posix():sha256(p.read_bytes()).hexdigest() for p in
                (pool,vertices,Path(__file__).resolve(),Path(__file__).with_name("search_compact_nine_shared_edge_cycle.py").resolve())})
    out.write_text(json.dumps(report,indent=2)+"\n")
    print(report["status"],len(new),"new divisor mirrors;",len(chosen),"simultaneous;",result["peeling"])


if __name__=="__main__":
    main()
