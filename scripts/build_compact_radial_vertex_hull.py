"""Walk and certify the exact facet graph of the compact Klein hull of the 20 marked finite vertices."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from math import gcd,lcm
import gzip
import json
from pathlib import Path
import sys
from time import monotonic

from flint import fmpq,fmpq_mat,fmpz_mat
from build_compact_radial_pair_chamber import fm,rational_matrix
from solve_compact_distance_lp import ROOT,inherited_lock


def primitive(values):
    vals=[Q(int(a.numerator),int(a.denominator)) for a in values]
    d=lcm(*(a.denominator for a in vals))
    return primint([a.numerator*(d//a.denominator) for a in vals])


def primint(v):
    g=gcd(*v)
    assert g>0
    return tuple(x//g for x in v)


def main():
    inherited_lock();sys.path.insert(0,str(ROOT));sys.set_int_max_str_digits(500000)
    from research.global_formulation import conic
    parser=ArgumentParser(description=__doc__);parser.add_argument("--caps",type=Path,required=True);parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--seconds",type=int,default=300);parser.add_argument("--resume",type=Path)
    args=parser.parse_args();src=(ROOT/args.caps).resolve();out=(ROOT/args.out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):raise ValueError("Use a fresh result")
    cap=json.loads(src.read_bytes());assert cap["status"]=="EXACT_36_WALL_H9_COXETER_CHAMBER_WITH_ALL_MARKED_EDGES_CLOSED"
    ch=cap["chamber"];G=fm(cap["metric"]);W=fm(ch["outward_normals"])
    ends=[next(row["ray"] for row in ch["finite_vertices"] if row["walls"]==list(range(9*s,9*s+9))) for s in range(2)]
    ext=ch["marked_edge_new_vertices"];V=fm([ends[0],*ext[:9],ends[1],*ext[9:]])
    assert V.nrows()==20
    dot=V*G*V.transpose();signs=V*G*W.transpose()
    for i in range(20):
        assert V[i,0]==1 and dot[i,i]<0 and max(signs[i,k] for k in range(36))==0
        ids=[k for k in range(36) if not signs[i,k]]
        assert len(ids)==9 and fm([ch["outward_normals"][k] for k in ids]).rank()==9
    S=fmpq_mat(V.tolist()[:10]);S1=S.inv();projective=V*S1;Y=[primitive(row) for row in projective.tolist()]
    assert Y[:10]==[tuple(int(i==j) for j in range(10)) for i in range(10)]
    # V S^-1=[I;R], hence [-R^T;I] gives the actual (unscaled) affine
    # Gale rows of the twenty Klein points whose first coordinate is one.
    tail=fmpq_mat(projective.tolist()[10:])
    gale=fmpq_mat((-tail.transpose()).tolist()+[[int(i==j) for j in range(10)] for i in range(10)])
    assert gale.rank()==10 and all(not z for z in (V.transpose()*gale).entries())
    @lru_cache(maxsize=15000)
    def kernel(ids):
        keep=[j for j in range(10) if j not in ids]
        rows=[i for i in ids if i>=10]
        if not rows:
            return [tuple(int(j==v) for j in range(10)) for v in keep]
        K,dim=fmpz_mat([[Y[i][j] for j in keep] for i in rows]).nullspace()
        ans=[]
        for k in range(dim):
            v=[0]*10
            for t,j in enumerate(keep):v[j]=int(K[t,k])
            ans.append(primint(v))
        return ans
    def linear(c,v):return sum(a*b for a,b in zip(c,v) if a and b)
    def evalall(c):
        return list(c)+[linear(c,row) for row in Y[10:]]
    def ridge_form(F,I):
        basis=kernel(tuple(I))
        if len(basis)!=2:return None
        for d in basis:
            v=evalall(d);a=[v[i] for i in F]
            if min(a)==0 and max(a)==0:continue
            if min(a)<0<max(a):return None
            if max(a)>0:d=tuple(-x for x in d);v=[-x for x in v]
            assert min(v[i] for i in F)<0 and max(v[i] for i in F)==0
            return tuple(i for i in F if not v[i]),d,v
        raise AssertionError("The facet spans nine homogeneous dimensions")
    def ridges(F):
        results={}
        for I in combinations(F,8):
            z=ridge_form(F,I)
            if z:results[z[0]]=z[1:]
        return results
    s0=primitive((S*G*fm([ch["outward_normals"][0]]).transpose()).entries())
    vals=evalall(s0);assert max(vals)==0 and min(vals)<0
    F0=tuple(i for i,v in enumerate(vals) if not v)
    start=monotonic();digest=sha256(src.read_bytes()).hexdigest();state=out.with_suffix(".state.json.gz")
    if state.exists():raise ValueError("Use a fresh state file")
    if args.resume:
        prior=json.loads((ROOT/args.resume).read_bytes())
        assert prior["status"]=="PARTIAL_EXACT_COMPACT_HULL_FACE_WALK" and prior["caps_sha256"]==digest
        with gzip.open(ROOT/prior["state_file"],"rt") as f:st=json.load(f)
        assert st["caps_sha256"]==digest
        faces=[(tuple(i),tuple(v)) for i,v in st["faces"]];processed=st["processed"]
        rid={tuple(r):set(nn) for r,nn in st["ridges"]}
    else:faces=[(F0,s0)];processed=0;rid={}
    byface={f:i for i,(f,c) in enumerate(faces)}
    while processed<len(faces) and monotonic()-start<args.seconds:
        fid=processed;F,c=faces[fid];v=evalall(c);assert max(v)==0 and tuple(i for i,z in enumerate(v) if not z)==F
        for R,(d,g) in ridges(F).items():
            if R in rid:
                assert fid in rid[R] and len(rid[R])==2
                continue
            # g is zero on R, negative on the other F vertices. Rotate it
            # through R until the first vertex outside F comes into equality.
            outside=[j for j in range(20) if v[j]<0]
            top=outside[0]
            for j in outside[1:]:
                if g[j]*(-v[top])>g[top]*(-v[j]):top=j
            a,b=g[top],-v[top]
            nxt=primint([b*z+a*w for z,w in zip(d,c)])
            ev=evalall(nxt);assert max(ev)==0 and min(ev)<0
            FF=tuple(j for j,z in enumerate(ev) if not z)
            assert len(FF)>=9 and set(F).intersection(FF)==set(R) and FF!=F
            if FF in byface:
                other=byface[FF];assert faces[other][1]==nxt
            else:
                other=len(faces);faces.append((FF,nxt));byface[FF]=other
            rid[R]={fid,other}
        processed+=1
        if processed%250==0:print("Hull facets",processed,len(faces),len(rid),flush=True)
    record=dict(caps_sha256=digest,worker_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),finite_vertices=20,
                discovered_facets=len(faces),processed_facets=processed,discovered_ridges=len(rid),elapsed_seconds=monotonic()-start,
                accepted_bounds_changed=False)
    if processed<len(faces):
        with gzip.open(state,"xt") as f:json.dump(dict(caps_sha256=digest,processed=processed,faces=faces,ridges=[(r,sorted(nn)) for r,nn in rid.items()]),f)
        conic.write_json(out,dict(record,status="PARTIAL_EXACT_COMPACT_HULL_FACE_WALK",state_file=state.relative_to(ROOT).as_posix()))
        print("Hull checkpoint",processed,len(faces),flush=True);return
    # Every evaluated adjacency is exact. For each processed facet the
    # computed ridges exhaust all supports of rank eight on its own vertices.
    # Connectedness of the dual graph completes the facet enumeration.
    return_norm=G.inv()*S1
    normals=[];normsq=[];dual=[]
    for F,c in faces:
        l=fmpq_mat([[v] for v in c])
        raw=return_norm*l;normal=primint(primitive(raw.entries()));z=fmpq_mat([list(normal)])
        Z=z*G;d=(Z*z.transpose())[0,0];assert d>0
        ev=V*Z.transpose();assert all(ev[i,0]<=0 for i in range(20)) and {i for i in range(20) if ev[i,0]==0}==set(F)
        normals.append(normal);normsq.append(d);dual.append(Z)
    kinds=Counter();inc=[];example=None;maxrho=fmpq(0)
    typical={fmpq(0):"right",fmpq(1,4):"order_3",fmpq(1,2):"order_4",fmpq(3,4):"order_6"}
    for R,owners in sorted(rid.items()):
        i,j=sorted(owners);p=(dual[i]*fmpq_mat([[z] for z in normals[j]]))[0,0];rho=p*p/(normsq[i]*normsq[j])
        assert rho<1
        kind="obtuse" if p>0 else typical.get(rho,"non_Coxeter_acute")
        kinds[kind]+=1;inc.append([i,j,kind])
        if kind in ("obtuse","non_Coxeter_acute") and example is None:
            example=dict(facets=[i,j],shared_vertex_indices=R,normal_product=str(p),squared_cosine=str(rho),ridge_type=kind)
        maxrho=max(maxrho,rho)
    mesh=out.with_suffix(".shape.json.gz")
    with gzip.open(mesh,"xt") as f:
        json.dump(conic.plain(dict(metric=cap["metric"],klein_lifts=rational_matrix(V),affine_Gale_rows=rational_matrix(gale),vertex_order="p, its nine neighbors, q, its nine neighbors",
                      facets=[dict(vertices=F,primitive_outward_minkowski_normal=n) for (F,_),n in zip(faces,normals)],
                      ridge_adjacent_facets_and_types=inc)),f,separators=(",",":"))
    valences=[sum(i in F for F,c in faces) for i in range(20)]
    conic.write_json(out,dict(record,status="EXACT_COMPACT_20_VERTEX_KLEIN_HULL",all_20_vertices_extreme=True,
        hyperbolic_dimension=9,compact=True,coxeter=(example is None),ridge_types=dict(kinds),noncoxeter_ridge=example,
        affine_Gale_dimension=10,incident_facet_counts_at_vertices=valences,simple=all(d==9 for d in valences),
        shape_file=mesh.relative_to(ROOT).as_posix(),shape_sha256=sha256(mesh.read_bytes()).hexdigest(),
        maximum_facet_vertex_count=max(len(F) for F,c in faces),total_run_seconds=monotonic()-start))
    print("Exact compact hull",len(faces),len(rid),dict(kinds),flush=True)


if __name__=="__main__":main()
