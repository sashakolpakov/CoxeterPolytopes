"""Shave faces of a compact simple nine-polytope to remove large minimal nonfaces."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
from time import monotonic

from solve_compact_distance_lp import ROOT, inherited_lock


def indices(mask):
    return [i for i in range(mask.bit_length()) if mask >> i & 1]


def mask(group):
    return sum(1 << i for i in group)


def missing_faces(vertices,n):
    faces = {0}
    for v in vertices:
        s = v
        while s:
            faces.add(s)
            s = (s-1)&v
    missing = set()
    for f in faces:
        for j in range(f.bit_length(),n):
            s = f | (1<<j)
            if s in faces:
                continue
            if all((s ^ (1<<i)) in faces for i in indices(f)):
                missing.add(s)
    return missing


def subdivide_missing(current,t,new):
    retained = {s for s in current if s&t!=t}
    differences = {s&~t for s in current if s&t}
    assert 0 not in differences
    minimal = set()
    for s in sorted(differences,key=int.bit_count):
        a = (s-1)&s
        while a and a not in minimal:
            a = (a-1)&s
        if not a:
            minimal.add(s)
    return retained | {t} | {new|s for s in minimal}


def rank_sizes(missing):
    sizes = Counter(s.bit_count() for s in missing)
    return [sizes[k] for k in range(10,5,-1)]


def candidate_cuts(missing,limit):
    large = [m for m in missing if m.bit_count()>5]
    counts = Counter(t for m in large for k in range(2,min(5,m.bit_count()-1)+1)
                     for inds in combinations(indices(m),k) for t in [mask(inds)])
    return sorted(counts,key=lambda t:(-counts[t],-t.bit_count(),t))[:limit]


def search(initial,n,depth,width,branch,seconds):
    beam = [(initial,())]
    best = beam[0]
    best_sizes = tuple(rank_sizes(initial))
    start = monotonic()
    evaluated = 0
    history = []
    for level in range(depth):
        following = []
        for current,path in beam:
            for t in candidate_cuts(current,branch):
                if monotonic()-start > seconds:
                    return best,history,evaluated,"time_limit"
                after = subdivide_missing(current,t,1<<(n+level))
                evaluated += 1
                sizes = tuple(rank_sizes(after))
                score = (sizes,len(after),t)
                following.append((score,after,path+(t,)))
                if sizes < best_sizes:
                    best = (after,path+(t,))
                    best_sizes = sizes
                if not any(sizes):
                    return (after,path+(t,)),history,evaluated,"all_missing_faces_at_most_five"
        following.sort(key=lambda x:(x[0],x[2]))
        seen = set()
        beam = []
        for score,current,path in following:
            key = frozenset(current)
            if key in seen:
                continue
            seen.add(key)
            beam.append((current,path))
            if len(beam)==width:
                break
        history.append(dict(depth=level+1,rank10_to_6=rank_sizes(beam[0][0]),total_missing=len(beam[0][0])))
    return best,history,evaluated,"depth_limit"


def decode_set(group):
    return [indices(m) for m in sorted(group,key=lambda m:(m.bit_count(),m))]


def run(data,args):
    vertices = {mask(v) for v in data["vertices"]}
    n = len(data["facet_forms"])
    original = missing_faces(vertices,n)
    (claimed,path),history,evaluated,status = search(original,n,args.depth,args.width,args.branch,args.seconds)
    steps=[]
    current=original
    for j,t in enumerate(path):
        new = 1<<(n+j)
        assert t.bit_count() in range(2,6) and not any(s&t==s for s in current)
        removed = {v for v in vertices if v&t==t}
        assert removed
        inserted = {(v^(1<<i))|new for v in removed for i in indices(t)}
        assert len(inserted)==len(removed)*t.bit_count()
        vertices = (vertices-removed)|inserted
        current = subdivide_missing(current,t,new)
        steps.append(dict(shaved_face=indices(t),cut_vertex_count=len(removed),result_vertices=len(vertices),
                          rank10_to_6=rank_sizes(current)))
    assert current == claimed == missing_faces(vertices,n+len(path))
    assert all(v.bit_count()==9 for v in vertices)
    assert set.union(*(set(indices(v)) for v in vertices)) == set(range(n+len(path)))
    return dict(status=status,initial_rank10_to_6=rank_sizes(original),search_history=history,
                examined_moves=evaluated,steps=steps,facets=n+len(path),vertex_count=len(vertices),
                disjoint_pairs=sum(s.bit_count()==2 for s in current),minimal_nonfaces=decode_set(current),
                vertices=decode_set(vertices),final_rank10_to_6=rank_sizes(current),
                cut_construction="At each step, in the same timelike affine chart u=1, cut by sum(L_i for i in T)>=delta, where delta is one half the smallest positive value of this sum on old vertices. The wall forms refer to the current cone.")


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    p.add_argument("--seconds",default=90,type=int)
    p.add_argument("--depth",default=14,type=int)
    p.add_argument("--width",default=5,type=int)
    p.add_argument("--branch",default=150,type=int)
    args=p.parse_args()
    inherited_lock()
    if not __debug__ or args.out.exists() or not args.out.resolve().is_relative_to(ROOT/"results") or not 1<=args.seconds<=500:
        raise ValueError("Use fresh output and a bounded search")
    result=run(json.loads(args.input.read_bytes()),args)
    result["input_sha256"]=sha256(args.input.read_bytes()).hexdigest()
    args.out.write_text(json.dumps(result,separators=(",",":"))+"\n")
    print({k:result[k] for k in ("status","examined_moves","initial_rank10_to_6","steps","facets","vertex_count","final_rank10_to_6")})
