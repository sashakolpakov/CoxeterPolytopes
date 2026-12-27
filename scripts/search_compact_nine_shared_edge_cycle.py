"""Fit one actual normal to two exposed eight-wall edges and test the enlarged pool."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from flint import arb,arb_mat,ctx
import networkx as nx

from check_conway_nine_intersecting_caps import frame,normalized,stack
from check_compact_finite_pool_cycle import boundary_kernel
from solve_compact_distance_lp import ROOT,inherited_lock


def original_pool():
    base=ROOT/"results/compact_nine_tetrahedron_caps_20261226.json"
    patch=ROOT/"results/conway_nine_two_face_patch_20261226.json"
    original=ROOT/"results/compact_nine_pooled_faces_20261226.json"
    rec,tile,certificate=[json.loads(p.read_bytes()) for p in (base,patch,original)]
    for name,digest in (rec["source_sha256"]|tile["source_sha256"]|certificate["source_sha256"]).items():
        assert sha256((ROOT/name).read_bytes()).hexdigest()==digest
    g,_,points,normal,walls,centers,s0=frame()
    dot=lambda v,w:(v*g*w.transpose())[0,0]
    for c in rec["choice_data"]:
        i=c["center"]
        s=arb(c["scale"]) if c["scale"] else -2*(arb.pi()/c["contact_order"]).cos()/dot(points[i],walls[c["contact_wall"]])
        assert not (c["scale"]==s0 and [[i,1]] in centers)
        walls.append(s*points[i]-(s*s+2).sqrt()*normal)
    q=normalized(points[0]+points[1]+points[2],g)
    u=points[0]+dot(points[0],q)*q
    u=u/dot(u,u).sqrt()
    v=points[1]+dot(points[1],q)*q-dot(points[1],u)*u
    v=v/dot(v,v).sqrt()
    s=arb(tile["scale"])
    h=1/(s*s)
    ct,st=(1+h).sqrt(),h.sqrt()
    ch=(1+3*h)/ct
    sh=(ch*ch-1).sqrt()
    for p in (ct*q+st*u,ct*q-st*u,ch*q+sh*v,ch*q-sh*v):
        walls.append(s*p-(s*s+2).sqrt()*normal)
    assert len(walls)==certificate["pool_size"]==83
    p0=normalized(sum(points[1:],points[0]),g)
    for j in range(2,24):
        interior=p0-arb(2)**(-j)*normal
        if dot(interior,interior)<0 and all(dot(interior,n)<0 for n in walls):
            return g,walls,interior,original
    raise AssertionError("No certified common interior")


def sub(g,indices):
    return arb_mat([[g[i,j] for j in indices] for i in indices])


def finite_graph(gram,n,thresholds):
    graph=nx.Graph()
    graph.add_nodes_from(range(n))
    for i,j in combinations(range(n),2):
        v=gram[i,j]
        if not v>0 and not v < -2 and (not v>thresholds[-1] or any(v.overlaps(c) for c in thresholds)):
            graph.add_edge(i,j)
    return graph


def possible_frames(graph,gram):
    all_frames=set()
    for clique in nx.find_cliques(graph):
        all_frames.update(combinations(sorted(clique),9))
    return {s for s in all_frames if not sub(gram,s).det()<0}


def parity(frames):
    remaining=set(frames)
    layers=[]
    while remaining:
        counts=Counter(t for s in remaining for t in combinations(s,8))
        dead={s for s in remaining if any(counts[t]==1 for t in combinations(s,8))}
        if not dead:
            break
        layers.append(len(dead))
        remaining-=dead
    rank,basis=boundary_kernel(sorted(remaining))
    return dict(upper_frames=len(frames),peeling=layers,residual=len(remaining),residual_rank=rank,
                relaxation_cycles=basis)


def shared_edges(frames,gram):
    owners=defaultdict(list)
    for f in frames:
        for t in combinations(f,8):
            owners[t].append(f)
    parents=(set(range(60)),set(range(60))|set(range(79,83)),set(range(22))|set(range(60,79)))
    exposed={}
    for t,v in sorted(owners.items()):
        if len(v)!=1:
            continue
        f=v[0]
        if not any(set(f)<=p for p in parents):
            continue
        if not all(sub(gram,f[:k]).det()>0 for k in range(1,10)):
            continue
        exposed[t]=f
    groups=defaultdict(list)
    for t in exposed:
        for seven in combinations(t,7):
            groups[seven].append(t)
    pairs=[]
    for seven,group in groups.items():
        for a,b in combinations(group,2):
            if exposed[a]==exposed[b]:
                continue
            union=tuple(sorted(set(a)|set(b)))
            joint=set(exposed[a])|set(exposed[b])
            valid=[p for p in parents if joint<=p]
            if len(union)==9 and valid:
                # Try edge strips of P8 first, then the other exposed pairs.
                priority=sum(i<11 for i in seven)
                pairs.append((-priority,a,b,union,exposed[a],exposed[b],valid))
    pairs.sort(key=lambda r:r[:3])
    return len(exposed),pairs


def fit(g,walls,gram,interior,pairs,limit):
    I=arb_mat([[int(i==j) for j in range(10)] for i in range(10)])
    dot=lambda v,w:(v*g*w.transpose())[0,0]
    ref=stack(walls)
    existing=ref*g
    proposed=[]
    records=[]
    covered=set()
    attempts=0
    for _,a,b,union,f1,f2,parents in pairs:
        if len(records)>=limit:
            break
        if a in covered and b in covered:
            continue
        Q=sub(gram,union)
        if Q.det().contains(0):
            continue
        inv=Q.inv()
        rows=stack([walls[i] for i in union])
        proj=I-g*rows.transpose()*inv*rows
        ci=max(range(10),key=lambda j:float(abs((proj*g*proj.transpose())[j,j])))
        perp=arb_mat([[proj[ci,j] for j in range(10)]])
        pp=dot(perp,perp)
        if pp.contains(0):
            continue
        # Contacts on the seven shared walls are right. Each of the two
        # remaining products may be 0,-1,-sqrt(2) (orders 2,3,4).
        ca=next(iter(set(a)-set(b)))
        cb=next(iter(set(b)-set(a)))
        loc={i:j for j,i in enumerate(union)}
        found=[]
        for ma,mb in ((2,2),(3,3),(3,2),(2,3),(4,2),(2,4),(3,4),(4,3),(4,4)):
            vals=[arb(0) for _ in union]
            for i,m in ((ca,ma),(cb,mb)):
                vals[loc[i]]={2:arb(0),3:arb(-1),4:-arb(2).sqrt()}[m]
            h=arb_mat([vals])
            v=h*inv*rows
            ratio=(2-dot(v,v))/pp
            if not ratio>0:
                continue
            if not all(2-(arb_mat([[vals[loc[i]] for i in t]])*sub(gram,t).inv()
                       *arb_mat([[vals[loc[i]]] for i in t]))[0,0]>0 for t in (a,b)):
                continue
            attempts+=1
            for sign in (1,-1):
                n=v+sign*ratio.sqrt()*perp
                if not dot(interior,n)<0:
                    continue
                ns=existing*n.transpose()
                if not all(ns[i,0].overlaps(vals[j]) for j,i in enumerate(union)):
                    raise AssertionError("Linear solve")
                other=(set(f1)|set(f2))-set(union)
                # Conservative sufficient condition on the two older endpoints.
                if not all(ns[i,0]<-2 for i in other):
                    continue
                if any(all((n[0,j]-othern[0,j]).contains(0) for j in range(10))
                       for othern in walls+proposed):
                    continue
                strict=[i for i in range(len(walls)) if ns[i,0]<-2]
                full=[p for p in parents if p<=set(strict)|set(union)]
                score=(bool(full),len(strict))
                found.append((score,n,dict(edges=[a,b],old_vertices=[f1,f2],joint_rows=union,
                               off_shared_orders=[[ca,ma],[cb,mb]],perpendicular_row=ci,branch=sign,
                               common_parent_retained=[sorted(p) for p in full],strict_separations=len(strict))))
        if found:
            _,n,rec=max(found,key=lambda x:x[0])
            proposed.append(n)
            records.append(rec)
            covered.update((a,b))
    return proposed,records,attempts


def main():
    inherited_lock()
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--out",required=True,type=Path)
    ap.add_argument("--limit",default=64,type=int)
    args=ap.parse_args()
    out=(ROOT/args.out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results") or not 1<=args.limit<=256:
        raise ValueError("Use a fresh result path and a bounded pool")
    ctx.prec=192
    g,walls,interior,original=original_pool()
    thresholds=[arb(0)]+[-2*(arb.pi()/m).cos() for m in range(3,129)]
    raw=stack(walls)
    gram=raw*g*raw.transpose()
    before=possible_frames(finite_graph(gram,len(walls),thresholds),gram)
    assert parity(before)["peeling"]==[184,41,2]
    exposed,pairs=shared_edges(before,gram)
    new,records,attempts=fit(g,walls,gram,interior,pairs,args.limit)
    enlarged=stack(walls+new)
    gram=enlarged*g*enlarged.transpose()
    after=possible_frames(finite_graph(gram,len(walls)+len(new),thresholds),gram)
    for idx,rec in enumerate(records,len(walls)):
        for t in rec["edges"]:
            assert tuple(sorted((*t,idx))) in after
    result=parity(after)
    report=dict(status="NO_COMPACT_SELECTION" if not result["relaxation_cycles"] else "RELAXED_CYCLES_REQUIRE_COMPATIBILITY",
                original_count=len(walls),certified_exposed_edges=exposed,eligible_pairs=len(pairs),
                attempted_contact_systems=attempts,new_normals=len(new),pool_size=len(walls)+len(new),
                distinct_edges_closed=len({tuple(t) for rec in records for t in rec["edges"]}),
                entirely_retained_parent_count=sum(bool(rec["common_parent_retained"]) for rec in records),
                new_mirror_records=records,cycle_test=result,
                parent_sha256=sha256(original.read_bytes()).hexdigest(),source_sha256=sha256(Path(__file__).read_bytes()).hexdigest())
    out.write_text(json.dumps(report,indent=2)+"\n")
    print(report["status"],len(new),"new shared mirrors,",report["distinct_edges_closed"],"old open edges,",result["peeling"],"cycle dimension",len(result["relaxation_cycles"]))


if __name__=="__main__":
    main()
