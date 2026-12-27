"""Prove or test whether heavy finite bonds can cover all Lannér supports of a seed."""

import argparse
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import sys
from time import monotonic

from solve_compact_distance_lp import ROOT, inherited_lock
sys.path.insert(0,str(ROOT/"src"))
from coxeter_polytopes.combinatorics.h9_14_coxeter_labels import lanner_placement_codes


def bits(n):
    while n:
        x=n & -n
        yield x.bit_length()-1
        n ^= x


def problem(data):
    clauses=[tuple(s) for s in data["minimal_nonfaces"] if len(s)>2]
    vertices=data["vertices"]
    triples={c for v in vertices for c in combinations(v,3)}
    pairs=sorted(set(p for c in clauses for p in combinations(c,2)))
    pair_index={p:i for i,p in enumerate(pairs)}
    covers=[0]*len(pairs)
    blocked=[0]*len(pairs)
    options=[]
    for j,s in enumerate(clauses):
        opts=0
        for p in combinations(s,2):
            i=pair_index[p]
            opts |= 1<<i
            covers[i] |= 1<<j
        options.append(opts)
    for i,p in enumerate(pairs):
        for j,q in enumerate(pairs[:i]):
            union=tuple(sorted(set(p)|set(q)))
            if len(union)==3 and union in triples:
                blocked[i] |= 1<<j
                blocked[j] |= 1<<i
    for rank in (4,5):
        assert all(max(code)>=4 for code in lanner_placement_codes(rank))
    return clauses,pairs,options,covers,blocked


def solve(clauses,pairs,options,covers,blocked,seconds,max_nodes):
    deadline=monotonic()+seconds
    memo={}
    nodes=[]
    witness=None
    visits=0

    class EndSearch(Exception):
        pass

    def dfs(pending,allowed,chosen):
        nonlocal visits,witness
        if not pending:
            witness=chosen
            raise EndSearch
        key=(pending,allowed)
        if key in memo:
            return memo[key]
        visits+=1
        if visits>max_nodes or monotonic()>deadline:
            raise EndSearch
        best=None
        for c in bits(pending):
            available=options[c]&allowed
            count=available.bit_count()
            if best is None or count<best[0]:
                best=(count,c,available)
                if not count:
                    break
        _,c,available=best
        children=[]
        for e in bits(available):
            child=dfs(pending & ~covers[e],allowed & ~blocked[e],chosen+(e,))
            children.append(child)
        idx=len(nodes)
        nodes.append((c,children))
        memo[key]=idx
        return idx
    pending=(1<<len(clauses))-1
    allowed=(1<<len(pairs))-1
    try:
        root=dfs(pending,allowed,())
    except EndSearch:
        if witness is None:
            return dict(status="bounded_search_unresolved",dfs_nodes=visits)
        assert all(any((1<<e)&o for e in witness) for o in options)
        assert all(not (blocked[e]>>f&1) for e,f in combinations(witness,2))
        return dict(status="heavy_coverage_feasible",dfs_nodes=visits,heavy_pairs=[pairs[i] for i in witness])

    # Replay each node using only its explicitly selected missing face
    # and the edge conflicts deduced from triples in the vertex list.
    @lru_cache(None)
    def verify(index,need,can):
        c,children=nodes[index]
        assert need>>c&1
        choices=list(bits(can&options[c]))
        assert len(children)==len(choices)
        for e,k in zip(choices,children):
            assert 0<=k<index
            verify(k,need&~covers[e],can&~blocked[e])
    verify(root,pending,allowed)
    return dict(status="exact_heavy_bond_contradiction",dfs_nodes=visits,proof_root=root,proof_nodes=nodes)


def full_tables(data,seconds):
    from fractions import Fraction
    from itertools import product
    from ortools.sat.python import cp_model
    from search_conway_nine_bugaenko_two_edge_caps import spherical

    missing=[tuple(m) for m in data["minimal_nonfaces"] if len(m)>2]
    vertices=data["vertices"]
    n=data["facets"]
    limits={}
    for m in missing:
        for p in combinations(m,2):
            limits[p]=min(limits.get(p,7),5 if len(m)>3 else 7)
    model=cp_model.CpModel()
    variables={p:model.NewIntVar(2,lim,f"edge_{p[0]}_{p[1]}") for p,lim in limits.items()}
    domains=list(product(range(2,8),repeat=3))
    sums={s:sum(Fraction(1,x) for x in s) for s in domains}
    hyp=[s for s in domains if sums[s]<1]
    fin=[s for s in domains if sums[s]>1]
    for s in missing:
        model.AddAllowedAssignments([variables[p] for p in combinations(s,2)],
                                    hyp if len(s)==3 else lanner_placement_codes(len(s)))
    for triple in sorted(set(t for v in vertices for t in combinations(v,3))):
        keys=list(combinations(triple,2))
        use=[i for i,p in enumerate(keys) if p in limits]
        if len(use)<2:
            continue
        allowed={tuple(t[i] for i in use) for t in fin if all(i in use or x==2 for i,x in enumerate(t))}
        model.AddAllowedAssignments([variables[keys[i]] for i in use],sorted(allowed))
    solver=cp_model.CpSolver()
    solver.parameters.num_search_workers=1
    deadline=monotonic()+seconds
    cuts=0
    while monotonic()<deadline:
        solver.parameters.max_time_in_seconds=max(0.01,deadline-monotonic())
        status=solver.Solve(model)
        if status==cp_model.INFEASIBLE:
            return dict(status="finite_local_label_solver_infeasible",added_cuts=cuts)
        if status not in (cp_model.FEASIBLE,cp_model.OPTIMAL):
            break
        order=[[2]*n for _ in range(n)]
        for (i,j),v in variables.items():
            order[i][j]=order[j][i]=solver.Value(v)
        nogoods=set()
        for vertex in vertices:
            if spherical(order,vertex):
                continue
            bad=list(vertex)
            for i in vertex:
                sub=[j for j in bad if i!=j]
                if not spherical(order,sub):
                    bad=sub
            pairs=tuple(p for p in combinations(bad,2) if p in variables)
            nogoods.add((pairs,tuple(order[i][j] for i,j in pairs)))
        if not nogoods:
            for pair in data["minimal_nonfaces"]:
                if len(pair)==2:
                    i,j=pair
                    order[i][j]=order[j][i]=-1
            return dict(status="all_vertex_and_missing_face_labels_satisfied",representative_labels=order,added_cuts=cuts)
        for pairs,vals in nogoods:
            model.AddForbiddenAssignments([variables[p] for p in pairs],[vals])
        cuts+=len(nogoods)
    return dict(status="bounded_local_label_search_unresolved",added_cuts=cuts)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    p.add_argument("--seconds",default=25,type=int)
    p.add_argument("--full-seconds",default=40,type=int)
    p.add_argument("--nodes",default=100000,type=int)
    args=p.parse_args()
    inherited_lock()
    if not __debug__ or args.out.exists() or not args.out.resolve().is_relative_to(ROOT/"results"):
        raise ValueError("Use fresh output with assertions enabled")
    content=args.input.read_bytes()
    data=json.loads(content)
    clauses,pairs,options,covers,blocked=problem(data)
    result=solve(clauses,pairs,options,covers,blocked,args.seconds,args.nodes)
    if result["status"]!="exact_heavy_bond_contradiction":
        result["full_tables"]=full_tables(data,args.full_seconds)
    result.update(input_sha256=sha256(content).hexdigest(),clauses=clauses,pairs=pairs)
    args.out.write_text(json.dumps(result,separators=(",",":"))+"\n")
    print({k:v for k,v in result.items() if k not in ("clauses","pairs","proof_nodes","heavy_pairs")})
