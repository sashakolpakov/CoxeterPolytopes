"""Enumerate exact pole flats and allowable crossed edges in a rank-eleven K3 nef cone."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from math import prod
from pathlib import Path
import subprocess
import tempfile

from solve_compact_distance_lp import ROOT, inherited_lock
from search_compact_nine_k3_nef_transverse_sections import SOURCE, incidence_metric
from check_compact_nine_k3_section_pencils import local_graph


CPP=ROOT/"research/global_formulation/k3_transverse_flats.cpp"


def wall_actions(roots):
    loc={tuple(r):i for i,r in enumerate(roots)}
    all_actions=[]
    for p,q,swap in product(permutations([0,2,3]),permutations([0,2,3]),(False,True)):
        a,b=(6,2) if swap else (2,6)
        seq=(0,1)+tuple(a+j for j in (p[0],1,p[1],p[2]))+tuple(b+j for j in (q[0],1,q[1],q[2]))+(10,)
        all_actions.append(tuple(loc[tuple(z[h] for h in seq)] for z in roots))
    return all_actions


def valid_at_edge(ids,gram):
    ok=[0]*512
    for n in range(4):
        for subset in combinations(range(9),n):
            mask=sum(1<<k for k in subset)
            for signs in product((1,-1),repeat=n):
                if signs.count(1)>2 or signs.count(-1)>2:
                    continue
                ws=[0]*len(gram)
                for i,s in zip(subset,signs):
                    ws[ids[i]]=s
                if local_graph(ids,ws,gram) is not None:
                    ok[mask]=1
                    break
    return ok


def edge_tables(edges,actions,gram):
    ids_to_key={vs:k for k,(_,_,vs) in enumerate(edges)}
    assert len(ids_to_key)==len(edges)
    tables=[None]*len(edges)
    for k,(_,_,ids) in enumerate(edges):
        if tables[k] is not None:
            continue
        ok=valid_at_edge(ids,gram)
        for p in actions:
            img=[p[i] for i in ids]
            ordered=tuple(sorted(img))
            dst=ids_to_key[ordered]
            if tables[dst] is not None:
                continue
            dest=[ordered.index(i) for i in img]
            copied=[0]*512
            for m,val in enumerate(ok):
                if val:
                    copied[sum(1<<dest[i] for i in range(9) if m>>i&1)]=1
            tables[dst]=copied
    assert all(t is not None for t in tables)
    return tables


def main():
    inherited_lock()
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--out",required=True,type=Path)
    args=ap.parse_args()
    out=(ROOT/args.out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh result path with assertions enabled")
    data=json.loads(SOURCE.read_bytes())
    gram,vv,vw,ideal,edges=incidence_metric(data)
    roots=data["rank11_22_reconstruction"]["simple_roots"]
    actions=wall_actions(roots)
    # Every square minor is below p by Hadamard, since all Euclidean row
    # norms exceed one and the matrix has eleven columns. Thus the modular
    # row matroid returned by the C++ worker is exactly the rational one.
    bound=prod(sorted([sum(x*x for x in r) for r in roots],reverse=True)[:11])
    assert bound<1000000007**2
    tables=edge_tables(edges,actions,gram)
    def row(values):
        return " ".join(map(str,values))
    txt=[row(r) for r in roots]+[row([len(actions),len(vw),len(edges)])]+[row(p) for p in actions]
    for (i,j,ids),table in zip(edges,tables):
        txt.append(row([i,j,sum(1<<s for s in ids),*table]))
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/"k3-pole-flats"
        subprocess.run(["c++","-O3","-std=c++17",str(CPP),"-o",str(exe)],check=True)
        search=subprocess.run([str(exe)],input="\n".join(txt)+"\n",text=True,capture_output=True,check=True)
    ranks=[];survivors=[]
    for line in search.stdout.splitlines():
        tag,*values=line.split()
        v=list(map(int,values))
        if tag=="S":
            ranks.append(dict(rank=v[0],flats=v[1],orbits=v[2],survivors=v[3],surviving_orbits=v[4]))
        else:
            assert tag=="R"
            survivors.append(dict(flat=v[0],rank=v[1],orbit=v[2],components=v[3]))
    assert len(ranks)==5
    assert all(sum(s["orbit"] for s in survivors if s["rank"]==r["rank"])==r["survivors"] for r in ranks)
    sources=(Path(__file__).resolve(),CPP,SOURCE,Path(__file__).with_name("check_compact_nine_k3_section_pencils.py").resolve(),
             Path(__file__).with_name("search_compact_nine_k3_nef_transverse_sections.py").resolve())
    report=dict(parent="R11_UD4D4A1",vertices=len(vw),cusp_count=len(ideal),edges=len(edges),squared_hadamard_bound=bound,
                modulus=1000000007,ranks=ranks,surviving_flats=survivors,
                source_sha256={p.relative_to(ROOT).as_posix():sha256(p.read_bytes()).hexdigest() for p in sources})
    out.write_text(json.dumps(report,indent=2)+"\n")
    print("Closed pole flats",ranks,"surviving orbit representatives",len(survivors))


if __name__=="__main__":
    main()
