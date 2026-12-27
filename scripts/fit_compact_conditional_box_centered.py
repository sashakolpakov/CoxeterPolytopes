"""Fit the gated conditional-box SDP with additional exact centred congruences in the loss.

Each recovered matrix remains an original necessary cone. If w=m+hz, use
z^a/h^e in place of w^a on an axis with localizer exponent e. This turns
(w-l)(u-w) into h²(1-z²), so the new matrix has the identical measure on
[-1,1]. Apply the same congruence to the full rational matrix, including its
two rational label corrections. Only a separate unaltered original check can
accept the candidate. No alternate native solver or model is created.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb
from pathlib import Path
import gc
import os
import re
import sys

from register_compact_edge_dominance import ROOT, inherited_lock, read


MODEL=ROOT/"results/compact_distance_20261223/n9/conditionalBox1sdp"
PATTERN=re.compile(r"conditional_box_law_(D9|B9)_(\d+)_(\d+)_(left|right|2|3|4|5|6|tail)_"
                   r"(original_table|tilted_third_complement|left_marginal_complement)_([01]{1,2})")
STATUS="CENTERED_CONDITIONAL_BOX_CANDIDATE_REQUIRES_ORIGINAL_CHECK"


@lru_cache(maxsize=64)
def axis_change(l,u,e):
    assert 0<=l<u<=1 and e in (0,1)
    mid=(u+l)/2
    h=(u-l)/2
    n=3-e
    forward=[[comb(a,k)*(-mid)**(a-k)/h**(a+e) if k<=a else Q(0)
              for k in range(n)] for a in range(n)]
    inverse=[[comb(a,k)*mid**(a-k)*h**(k+e) if k<=a else Q(0)
              for k in range(n)] for a in range(n)]
    for first,second in ((forward,inverse),(inverse,forward)):
        assert all(sum(first[i][k]*second[k][j] for k in range(n))==int(i==j)
                   for i,j in product(range(n),repeat=2))
    for w in (l,mid,u,(3*l+u)/4):
        z=(w-mid)/h
        assert (w-l)*(u-w)==h*h*(1-z*z)
        assert all(sum(row[b]*w**b for b in range(n))==z**a/h**e for a,row in enumerate(forward))
    return forward,inverse


@lru_cache(maxsize=128)
def change(box,flags):
    pairs=[axis_change(l,u,e) for (l,u),e in zip(box,flags)]
    ids=list(product(*(range(3-e) for e in flags)))
    matrices=[]
    for s in (0,1):
        mat=[]
        for i in ids:
            row=[]
            for j in ids:
                v=Q(1)
                for a,b,p in zip(i,j,pairs):
                    v*=p[s][a][b]
                row.append(v)
            mat.append(row)
        matrices.append(mat)
    a,b=matrices
    assert all(sum(a[i][k]*b[k][j] for k in range(len(ids)))==int(i==j)
               for i,j in product(range(len(ids)),repeat=2))
    return [[(j,v) for j,v in enumerate(row) if v] for row in a]


def centered(block,box,flags,project,conic):
    transform=change(tuple(box),tuple(flags))
    source=block["entries"]
    order=len(transform)
    assert len(source)==order
    a=[[project(f) for f in row] for row in source]
    if not any(f for row in a for f in row):
        return None
    left=[[conic.plus(*(conic.times(v,a[k][j]) for k,v in row)) for j in range(order)]
          for row in transform]
    whole=[[conic.plus(*(conic.times(v,row[k]) for k,v in weights))
            for weights in transform] for row in left]
    assert all(whole[i][j]==whole[j][i] for i in range(order) for j in range(i))
    return whole


def supplement(model,ready,data,layout,names,conic,intervals):
    import numpy as np
    import scipy.sparse as sp
    original=conic.read_model(model/"model.json")
    boxes=[b for b in original["blocks"] if b["name"].startswith("conditional_box_")]
    assert len(boxes)==392
    del original
    gc.collect()
    raw=read(ready/"equilibrated_substitutions.exact.json")
    required={k for b in boxes for row in b["entries"] for f in row for k in f if k}
    maps={k:{v:Q(c) for v,c in raw[k].items()} for k in required}
    del raw
    @lru_cache(maxsize=8192)
    def mapped(pairs):
        return conic.plus(*({ "":v} if not k else conic.times(v,maps[k]) for k,v in pairs))
    def project(f):
        return mapped(tuple(sorted(f.items())))
    index={name:i for i,name in enumerate(names)}
    rr=[]
    cc=[]
    vv=[]
    rhs=[]
    orders=[]
    counts=Counter()
    for b in boxes:
        m=PATTERN.fullmatch(b["name"])
        assert m
        kind,i,j,_,scope,mask=m.groups()
        flags=tuple(map(int,mask))
        expected=1 if scope=="left_marginal_complement" else 2
        assert len(flags)==expected
        axes=(int(i),int(j))[:expected]
        box=[intervals[kind,k] if kind=="D9" else (Q(0),Q(1)) for k in axes]
        mat=centered(b,box,flags,project,conic)
        if mat is None:
            counts["exact_zero_after_original_substitution"]+=1
            continue
        counts["packed_"+scope]+=1
        n=len(mat)
        orders.append(n)
        for u in range(n):
            for v in range(u,n):
                f=mat[u][v]
                scale=1. if u==v else np.sqrt(2.)
                row=len(rhs)
                rhs.append(scale*float(f.get("",0)))
                for k,c in f.items():
                    if k:
                        num=-scale*float(c)
                        assert c and num and np.isfinite(num)
                        rr.append(row)
                        cc.append(index[k])
                        vv.append(num)
    excess=sp.csr_matrix((vv,(rr,cc)),shape=(len(rhs),len(names)))
    assert np.isfinite(rhs).all() and len(orders)+counts["exact_zero_after_original_substitution"]==392
    combined=dict(data,A=sp.vstack((data["A"],excess),format="csc"),b=np.r_[data["b"],rhs])
    packed=dict(layout,PSD_sizes=[*layout["PSD_sizes"],*orders],canonical_rows=len(combined["b"]))
    assert sum(n*(n+1)//2 for n in orders)==len(rhs)
    return combined,packed,dict(added_packed_rows=len(rhs),added_nonzeros=excess.nnz,
                               added_orders=dict(Counter(orders)),original_source_blocks=392,counts=dict(counts))


def initial(model,warm,start,preflight,cols,names,worker,gate,conic):
    import numpy as np
    seed,paths=worker.native_start(model/warm,preflight,cols)
    if start:
        folder=model/start
        assert folder.resolve().parent==model
        source=read(folder/"result.json")
        file=folder/"candidate.npz"
        assert source["verified_preflight"]==preflight and source["candidate_sha256"]==gate.file_digest(file)
        assert source["coordinate_order_sha256"]==conic.digest_bytes(conic.canonical(names))
        with np.load(file,allow_pickle=False) as saved:
            assert saved.files==["x"]
            seed=saved["x"]
        assert seed.shape==(cols,) and seed.dtype==np.float64 and np.isfinite(seed).all()
        paths.extend((folder/"result.json",file))
    return seed,paths


def main():
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT))
    sys.set_int_max_str_digits(300000)
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--action",choices=("fit","check"),required=True)
    parser.add_argument("--output",required=True)
    parser.add_argument("--candidate")
    parser.add_argument("--warm",default="native1")
    parser.add_argument("--start-from")
    parser.add_argument("--ready",default="ready1")
    parser.add_argument("--encoding",default="encoding1")
    parser.add_argument("--seconds",type=int,default=240)
    parser.add_argument("--iterations",type=int,default=1500)
    args=parser.parse_args()
    import numpy as np
    import fit_compact_cone_distance as worker
    from repair_compact_native_active_faces import variable_order
    from research.global_formulation import conic,solver_gate as gate
    from research.global_formulation.compact_half_edge_support import support

    def child(name):
        p=(MODEL/name).resolve()
        assert p.parent==MODEL
        return p
    out,ready,encoding=map(child,(args.output,args.ready,args.encoding))
    assert not out.exists() and 5<=args.seconds<=720 and 1<=args.iterations<=10000
    preflight,data,layout,paths=worker.inputs(MODEL,ready,encoding)
    reg=read(MODEL/"result.json")
    assert reg["status"]=="REGISTERED_FIXED_NINE_CONDITIONAL_EDGE_BOX_SDP" and reg["added_cones"]==392
    assert reg["model_sha256"]==preflight["frozen_input_sha256"]
    cols=data["A"].shape[1]
    names=variable_order(ready/"equilibrated.exact.json")
    assert len(names)==len(set(names))==cols
    paths.extend([Path(__file__).resolve(),MODEL/"result.json",ROOT/"research/global_formulation/compact_half_edge_support.py",
                  ROOT/"scripts/register_compact_conditional_box.py",ROOT/"scripts/check_compact_conditional_edge_pair_intervals.py"])
    control=worker.projection_control()
    if args.action=="fit":
        assert not args.candidate
        child(args.warm)
        seed,warm_paths=initial(MODEL,args.warm,args.start_from,preflight,cols,names,worker,gate,conic)
        paths.extend(warm_paths)
        pins=worker.pin(paths)
        augmented,packed,stats=supplement(MODEL,ready,data,layout,names,conic,support())
        out.mkdir()
        conic.write_json(out/"problem.json",dict(original_shape=data["A"].shape,fit_shape=augmented["A"].shape,**stats))
        x,search=worker.fit(augmented,packed,seed,out,args.seconds,args.iterations)
        file=out/"candidate.npz"
        np.savez_compressed(file,x=x)
        report=dict(status=STATUS,method="all original cones and rationally centred interval matrices",
                    search=search,warm_checkpoint=args.warm,start_from=args.start_from,
                    spec_sha256=gate.file_digest(out/"problem.json"),candidate_sha256=gate.file_digest(file),
                    coordinate_order_sha256=conic.digest_bytes(conic.canonical(names)),**stats)
    else:
        assert args.candidate and not args.start_from
        candidate=child(args.candidate)
        job=read(candidate/"result.json")
        assert job["status"]==STATUS and job["verified_preflight"]==preflight and job["projection_control"]==control
        child(job["warm_checkpoint"])
        _,warm_paths=initial(MODEL,job["warm_checkpoint"],job["start_from"],preflight,cols,names,worker,gate,conic)
        paths.extend(warm_paths)
        assert worker.pin(paths)==job["source_sha256"]
        assert job["spec_sha256"]==gate.file_digest(candidate/"problem.json")
        paths.extend([candidate/"candidate.npz",candidate/"problem.json",candidate/"result.json",
                      ROOT/"scripts/verify_compact_endpoint_primal_and_price.py"])
        pins=worker.pin(paths)
        del data,layout
        gc.collect()
        out.mkdir()
        report=worker.check_candidate(MODEL,ready,out,candidate,job,cols)
        report["candidate_sha256"]=job["candidate_sha256"]
    assert worker.pin(paths)==pins
    report.update(verified_preflight=preflight,source_sha256=pins,projection_control=control,
                  scientific_model_changed=False,accepted_bounds_changed=False)
    conic.write_json(out/"result.json",report)
    print(report["status"],flush=True)


if __name__=="__main__":
    main()
