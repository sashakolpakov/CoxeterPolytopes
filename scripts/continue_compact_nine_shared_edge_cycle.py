"""Replay the shared mirrors and fit again on edges newly exposed by the first pass."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from flint import arb,arb_mat,ctx

from check_conway_nine_intersecting_caps import frame,normalized,stack
from search_compact_nine_shared_edge_cycle import finite_graph,fit,original_pool,parity,possible_frames,sub
from solve_compact_distance_lp import ROOT,inherited_lock


def replay(g,walls,recs):
    I=arb_mat([[int(i==j) for j in range(10)] for i in range(10)])
    for rec in recs:
        rows=stack([walls[i] for i in rec["joint_rows"]])
        Q=rows*g*rows.transpose()
        inv=Q.inv()
        orders=dict(rec["off_shared_orders"])
        vals=[{2:arb(0),3:arb(-1),4:-arb(2).sqrt()}[orders.get(i,2)] for i in rec["joint_rows"]]
        v=arb_mat([vals])*inv*rows
        proj=I-g*rows.transpose()*inv*rows
        u=arb_mat([[proj[rec["perpendicular_row"],j] for j in range(10)]])
        norm=lambda a:(a*g*a.transpose())[0,0]
        n=v+rec["branch"]*((2-norm(v))/norm(u)).sqrt()*u
        assert norm(n).contains(2)
        walls.append(n)


def pairs_with_new(frames,gram,records,n0):
    parents=(set(range(60)),set(range(60))|set(range(79,83)),set(range(22))|set(range(60,79)))
    exact={n0+j:set(rec["joint_rows"]) for j,rec in enumerate(records)}
    def compatible(group):
        for i,j in combinations(sorted(group),2):
            if gram[i,j]<-2:
                continue
            if j<n0:
                if any(i in s and j in s for s in parents):
                    continue
            elif i in exact[j]:
                continue
            return False
        return True
    owners=defaultdict(list)
    for f in frames:
        for t in combinations(f,8):
            owners[t].append(f)
    groups=defaultdict(list)
    for t,fam in sorted(owners.items()):
        if len(fam)!=1 or not compatible(fam[0]):
            continue
        f=fam[0]
        if not all(sub(gram,f[:k]).det()>0 for k in range(1,10)):
            continue
        for seven in combinations(t,7):
            groups[seven].append((t,f))
    pairs=[]
    for seven,group in groups.items():
        for (a,fa),(b,fb) in combinations(group,2):
            if fa==fb or max(a[-1],b[-1])<n0:
                continue
            union=tuple(sorted(set(a)|set(b)))
            if not compatible(set(fa)|set(fb)):
                continue
            pairs.append((-sum(i>=n0 for i in seven),a,b,union,fa,fb,[]))
    pairs.sort(key=lambda s:s[:3])
    return pairs


def ideal_witness(g,walls):
    _,vertices,points,a,_,_,_=frame()
    rest=stack(walls[12:])
    base=sum(points[1:],points[0])
    indices=list(range(41))
    weights=[None]+[[(i,1),(j,n)] for n in (1,2,4) for i,j in combinations(indices,2)]
    for ids in weights:
        q=base if ids is None else sum([p*points[i] for i,p in ids],0*points[0])
        # Moving into the interior gives strict products at the base sides as well.
        for size in (0,1000):
            p=normalized(q if size==0 else size*q+base,g)
            x=p-a
            vals=x*g*rest.transpose()
            if all(vals[0,j]<0 for j in range(vals.ncols())):
                return dict(vertex_weights=ids,all_vertex_sum_added=size!=0,
                            relative_weight=size or 1,strict_nonbase_margin=str(min((-vals[0,j]).lower() for j in range(vals.ncols()))))
    return None


def main():
    inherited_lock()
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--input",required=True,type=Path)
    ap.add_argument("--out",required=True,type=Path)
    ap.add_argument("--limit",default=48,type=int)
    args=ap.parse_args()
    inp=(ROOT/args.input).resolve()
    out=(ROOT/args.out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results") or not 1<=args.limit<=128:
        raise ValueError("Use a fresh result path and bounded pool size")
    ctx.prec=192
    data=json.loads(inp.read_bytes())
    g,walls,interior,original=original_pool()
    assert data["parent_sha256"]==sha256(original.read_bytes()).hexdigest()
    n0=len(walls)
    replay(g,walls,data["new_mirror_records"])
    assert len(walls)==data["pool_size"]
    thresholds=[arb(0)]+[-2*(arb.pi()/m).cos() for m in range(3,129)]
    G=stack(walls)*g*stack(walls).transpose()
    before=possible_frames(finite_graph(G,len(walls),thresholds),G)
    assert json.loads(json.dumps(parity(before)))==data["cycle_test"]
    pairs=pairs_with_new(before,G,data["new_mirror_records"],n0)
    new,records,attempts=fit(g,walls,G,interior,pairs,args.limit)
    G=stack(walls+new)*g*stack(walls+new).transpose()
    after=possible_frames(finite_graph(G,len(walls)+len(new),thresholds),G)
    for idx,rec in enumerate(records,len(walls)):
        assert all(tuple(sorted((*t,idx))) in after for t in rec["edges"])
    tests=parity(after)
    witness=ideal_witness(g,walls+new)
    result=dict(status="NO_COMPACT_SELECTION" if witness or not tests["relaxation_cycles"] else "UNDECIDED",
                input_pool=len(walls),pairs_with_new_edges=len(pairs),contact_systems=attempts,
                new_normals=len(new),final_pool=len(walls)+len(new),cycle_test=tests,
                new_mirror_records=records,common_ideal_point=witness,
                source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),input_sha256=sha256(inp.read_bytes()).hexdigest())
    out.write_text(json.dumps(result,indent=2)+"\n")
    print(result["status"],len(new),"second-round mirrors, peeling",tests["peeling"],"common ideal witness",witness,flush=True)


if __name__=="__main__":
    main()
