"""Find a Coxeter edge support on the 12-gon associahedron under cyclic symmetry."""
from argparse import ArgumentParser
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from ortools.sat.python import cp_model
from solve_compact_distance_lp import ROOT, inherited_lock


N = 12
CHORDS = tuple((a,b) for a,b in combinations(range(N),2) if 1 < b-a < N-1)
INDEX = {chord:i for i,chord in enumerate(CHORDS)}


def cross(i,j):
    a,b=CHORDS[i]
    c,d=CHORDS[j]
    return a<c<b<d or c<a<d<b


@cache
def triangulations(a,b):
    if b-a<2:
        return ((),)
    out=[]
    for k in range(a+1,b):
        extra=tuple(INDEX[ch] for ch in ((a,k),(k,b)) if ch in INDEX)
        for left in triangulations(a,k):
            for right in triangulations(k,b):
                out.append(tuple(sorted(left+right+extra)))
    return tuple(out)


def unit_spherical(edges,vertices):
    # A simply laced graph is spherical iff each connected component is ADE.
    adjacency={u:set() for u in vertices}
    for u,v in edges:
        adjacency[u].add(v)
        adjacency[v].add(u)
    done=set()
    for v in vertices:
        if v in done:
            continue
        stack=[v]
        component=set()
        while stack:
            u=stack.pop()
            if u not in component:
                component.add(u)
                stack.extend(adjacency[u]-component)
        done.update(component)
        degrees=[len(adjacency[u]) for u in component]
        if sum(degrees)!=2*(len(component)-1) or max(degrees)>3 or degrees.count(3)>1:
            return False
        if 3 not in degrees:
            continue
        center=next(u for u in component if len(adjacency[u])==3)
        lengths=[]
        for start in adjacency[center]:
            length=1
            cur,prev=start,center
            while len(adjacency[cur])==2:
                cur,prev=next(iter(adjacency[cur]-{prev})),cur
                length+=1
            lengths.append(length)
        i,j,k=sorted(lengths)
        if not (i==j==1 or (i==1 and j==2 and k<=4)):
            return False
    return True


def group_actions(stride,reflections):
    return [tuple(INDEX[tuple(sorted(((sgn*a+k)%N,(sgn*b+k)%N)))] for a,b in CHORDS)
            for k in range(0,N,stride) for sgn in ([1,-1] if reflections else [1])]


def main():
    inherited_lock()
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--stride",type=int,choices=[1,2,3,4,6,12],default=1)
    ap.add_argument("--rotations-only",action="store_true")
    ap.add_argument("--rounds",type=int,default=80)
    ap.add_argument("--seconds-per-round",type=int,default=10)
    a=ap.parse_args()
    out=(ROOT/a.out).resolve()
    if out.exists() or not out.is_relative_to(ROOT/"results") or not __debug__:
        raise ValueError("Use a fresh output path")
    actions=group_actions(a.stride,not a.rotations_only)
    pairs=list(combinations(range(len(CHORDS)),2))
    crossing=[e for e in pairs if cross(*e)]
    compatible=[e for e in pairs if not cross(*e)]
    ids={}
    representatives=[]
    for u,v in compatible:
        if (u,v) in ids:
            continue
        orbit={tuple(sorted((p[u],p[v]))) for p in actions}
        ids.update({e:len(representatives) for e in orbit})
        representatives.append((u,v))
    clauses=set()
    for (a1,a2),(b1,b2) in combinations(crossing,2):
        crosspairs=[tuple(sorted((u,v))) for u in (a1,a2) for v in (b1,b2)]
        if all(e in ids for e in crosspairs):
            clauses.add(tuple(sorted({ids[e] for e in crosspairs})))
    vertices=triangulations(0,N-1)
    assert len(vertices)==16796 and all(len(v)==9 for v in vertices) and len(set(vertices))==len(vertices)
    unique=sorted({min(tuple(sorted(p[i] for i in v)) for p in actions) for v in vertices})
    vdata=[(v,tuple((u,w,ids[u,w]) for u,w in combinations(v,2))) for v in unique]
    model=cp_model.CpModel()
    t=[model.new_bool_var(f"e{i}") for i in range(len(representatives))]
    for clause in sorted(clauses):
        model.add_bool_or([t[i] for i in clause])
    for v,edges in vdata:
        model.add(sum(t[i] for u,w,i in edges)<=8)
        for u in v:
            model.add(sum(t[i] for x,y,i in edges if x==u or y==u)<=3)
    solver=cp_model.CpSolver()
    solver.parameters.num_search_workers=1
    solver.parameters.max_time_in_seconds=a.seconds_per_round
    cuts=set()
    status="ROUND_LIMIT"
    support=None
    per_round=[]
    for step in range(a.rounds):
        code=solver.solve(model)
        if code==cp_model.INFEASIBLE:
            status="SCOPED_SUPPORT_INFEASIBLE"
            break
        if code not in (cp_model.OPTIMAL,cp_model.FEASIBLE):
            status="SOLVER_LIMIT"
            break
        enabled={i for i in range(len(t)) if solver.value(t[i])}
        assert all(set(c)&enabled for c in clauses)
        new=set()
        for v,edges in vdata:
            active=[(u,w) for u,w,i in edges if i in enabled]
            if unit_spherical(active,v):
                continue
            for e in active[:]:
                smaller=[z for z in active if z!=e]
                if not unit_spherical(smaller,v):
                    active=smaller
            new.add(tuple(sorted({ids[e] for e in active})))
        per_round.append(dict(enabled=len(enabled),new_cuts=len(new-cuts)))
        if not new:
            status="SPHERICAL_SUPPORT_SURVIVOR"
            support=[representatives[i] for i in sorted(enabled)]
            break
        assert new.isdisjoint(cuts)
        for c in sorted(new):
            model.add_bool_or([~t[i] for i in c])
        cuts.update(new)
    report=dict(status=status,scope="support invariant under the specified dihedral subgroup",
                source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                actions=len(actions),stride=a.stride,reflections=not a.rotations_only,
                chord_count=len(CHORDS),chords=CHORDS,crossing_pairs=len(crossing),compatible_pairs=len(compatible),
                vertices=len(vertices),vertex_orbits=len(unique),edge_orbits=len(representatives),
                square_clauses=len(clauses),negative_cuts=sorted(cuts),rounds=per_round,support=support)
    out.write_text(json.dumps(report,indent=2)+"\n")
    print(status,len(representatives),"edge orbits",len(cuts),"spherical cuts",len(per_round),"rounds",flush=True)


if __name__=="__main__":
    main()
