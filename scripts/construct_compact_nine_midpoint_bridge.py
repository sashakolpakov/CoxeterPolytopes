"""Fit a shared Coxeter wall at two D9 ends and make it a facet of a compact middle section."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from flint import arb,ctx,fmpq,fmpq_mat
from check_compact_wall_example import example
from solve_compact_distance_lp import ROOT,inherited_lock


def rational(x):
    z=Fraction(x)
    return fmpq(z.numerator,z.denominator)


def interval(x):
    return arb(int(x.numerator))/int(x.denominator)


def model_centers():
    F,fixture,dot,normals,gram,vertices,points,norms,_=example()
    def field(z):
        return interval(rational(z.a))+arb(5).sqrt()*interval(rational(z.b))
    # Each candidate is the timelike normalization of the sum of all retained
    # vertex representatives on this facet, so lies in its relative interior.
    options=[]
    for side in range(11):
        ids=[i for i,v in enumerate(vertices) if side in v]
        x=[sum(points[i][j] for i in ids) for j in range(9)]
        norm=field(-dot(x,x)).sqrt()
        dist=[-field(dot(x,n))/(arb(2).sqrt()*norm) for n in normals]
        products=[field(z)/2 for z in gram[side]]
        assert all(dist[i]>0 for i in range(11) if i!=side)
        escape=next(i for i,v in enumerate(vertices) if side not in v)
        options.append((side,ids,dist,products,escape,vertices[escape]))
    return options


def frame(A,C,points,r,E0):
    for idx,f in points:
        if min(f)<=0:
            continue
        cf=[sum(C[i,j]*f[j] for j in range(9)) for i in range(9)]
        assert sum(x*y for x,y in zip(cf,f))==E0
        # Opposite end obtained by reflecting the initial D9 in the
        # perpendicular bisector of the marked geodesic.
        cross=[A[i,j]-(1+r)*f[i]*f[j]/(r*E0) for i in range(9) for j in range(9)]
        if max(cross)>=-1:
            continue
        lam=(1+r)/(E0*(1-r))
        D=[[C[i,j]-lam*cf[i]*cf[j] for j in range(9)] for i in range(9)]
        Etime=[interval(x)*interval((1-r)/(2*r*E0)).sqrt() for x in f]
        Espace=[interval(1-x*x/E0).sqrt() for x in f]
        yield idx,f,cf,D,max(cross),Etime,Espace


def bridges(C,cf,D,r,E0):
    # Besides the omitted wall, all old contacts are right, or just one is
    # order three. The omitted wall must be strictly ultraparallel.
    for i in range(9):
        for j in [-1]+[k for k in range(9) if k!=i]:
            c=fmpq(1,2) if j>=0 else fmpq(0)
            schur=1-c*c*(C[j,j]-C[i,j]*C[i,j]/C[i,i]) if j>=0 else 1
            if schur<=0:
                continue
            a=D[i][i]
            v=D[i][j]*c if j>=0 else fmpq(0)
            h=D[j][j]*c*c-1 if j>=0 else fmpq(-1)
            disc=v*v-a*h
            if a:
                if disc<0:
                    continue
                roots=[(branch,(-interval(v)+branch*interval(disc).sqrt())/interval(a)) for branch in (1,-1)]
            elif v:
                roots=[(0,interval(-h/(2*v)))]
            else:
                continue
            for branch,x in roots:
                if not x>1:
                    continue
                assert (interval(a)*x*x+2*interval(v)*x+interval(h)).contains(0)
                kf=interval(cf[i])*x+(interval(cf[j]*c) if j>=0 else 0)
                cs=interval(C[i,i])*x+(interval(C[i,j]*c) if j>=0 else 0)
                tt=interval((1+r)/(E0*(1-r))).sqrt()*kf
                edge_tanh=tt*interval(C[i,i]).sqrt()/cs
                if not (edge_tanh>0 and edge_tanh<1):
                    continue
                offset=interval(2*r/(E0*(1-r))).sqrt()*kf
                assert offset>0
                yield dict(axis=i,order_three_wall=j if j>=0 else None,root_branch=branch,
                           unknown_contact_quadratic=[str(a),str(2*v),str(h)],omitted_cosine=str(x),
                           spherical_schur=str(schur),edge_tanh=str(edge_tanh),midpoint_sinh_distance=str(offset)),offset


def belt(bridge_delta,time,space,options):
    if not all(t>s for t,s in zip(time,space)):
        return
    c=(1+bridge_delta*bridge_delta).sqrt()
    for facet,ids,d0,wallgram,escape,active in options:
        distances=[c*d0[j]+bridge_delta*wallgram[j] if j!=facet else bridge_delta for j in range(11)]
        if not all(v>0 for v in distances):
            continue
        bounds=[max((-t*d+(1+d*d).sqrt()*s).upper() for t,s in zip(time,space))
                for j,d in enumerate(distances) if j!=facet]
        if max(bounds)<-1:
            return dict(shared_belt_facet=facet,center_foot_vertex_indices=ids,
                        belt_side_sinh_distances=list(map(str,distances)),
                        maximum_end_product_for_other_ten_sides=str(max(bounds)),
                        minimum_timelike_projection_margin=str(min((t-s).lower() for t,s in zip(time,space))),
                        exposed_belt_vertex=escape,its_eight_belt_walls=list(active),
                        escape="Both unit null rays y+e and y-e at this vertex of the bisector chamber")


def main():
    inherited_lock()
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--out",required=True,type=Path)
    args=ap.parse_args();out=(ROOT/args.out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Require fresh output in results/")
    ctx.prec=256
    src=ROOT/"results/compact_divisor_radial_supported_covariances_20261226.json"
    receipt=ROOT/"results/compact_distance_20261223/n9/radialSphere1sdp/sphereSupported1/result.json"
    library=json.loads(src.read_bytes());verified=json.loads(receipt.read_bytes())
    digest=lambda path:sha256(path.read_bytes()).hexdigest()
    assert verified["atom_input_sha256"]==digest(src)
    law=library["candidates"][verified["chosen_index"]]
    assert law["label"]==verified["chosen_label"]=="heights_max_repaired"
    r0,E0=rational(library["r"]),rational(library["E"])
    assert r0==fmpq(1,10000) and E0==1-r0*r0 and len(law["points"])==52
    points=sorted(enumerate([list(map(rational,f)) for f in law["points"]]),key=lambda z:-min(z[1]))
    A=fmpq_mat(9,9)
    for i in range(9):A[i,i]=1
    for i,j in [(i,i+1) for i in range(7)]+[(6,8)]:A[i,j]=A[j,i]=fmpq(-1,2)
    C=A.inv()
    options=model_centers()
    results=[];first_bridge=None;winner=None
    for k in range(61):
        r=r0/10**k;eligible=0;bridged=0
        for idx,f,cf,D,oldmax,T,V in frame(A,C,points,r,E0):
            eligible+=1
            for spec,offset in bridges(C,cf,D,r,E0):
                bridged+=1
                extra=dict(atom=idx,reciprocal_diameter=str(r),height_multiplier_squared=str((1-r*r)/E0),
                           near_far_max_cross_product=str(oldmax),bridge=spec,source_atom=list(map(str,f)))
                if first_bridge is None:
                    first_bridge=extra
                close=belt(offset,T,V,options)
                if close:
                    winner=dict(**extra,belt=close)
                    break
            if winner:break
        results.append(dict(r=str(r),strict_dotted_frames_visited=eligible,bridges_visited=bridged,
                            tested_all_atoms_and_prescriptions=winner is None))
        if winner:break
    status="COMPACT_MIDDLE_SECTION_AND_BOTH_D9_EDGES_CLOSED" if winner else (
        "SHARED_TWO_EDGE_MIRROR" if first_bridge else "NO_FIT_IN_BOUNDED_FAMILY")
    sources=[src,receipt,ROOT/"data/known_examples/bugaenko_compact_h8.json",Path(__file__).resolve(),
             Path(__file__).with_name("check_compact_wall_example.py").resolve(),
             Path(__file__).with_name("check_arithmetic_dn_opposed_fork_models_20261019.py").resolve()]
    record=dict(status=status,reference_r=str(r0),law=law["label"],attempts=results,first_bridge=first_bridge,
                winner=winner,wall_count=29 if winner else None,admitted_compact_nine_polytope=False,
                source_sha256={p.relative_to(ROOT).as_posix():digest(p) for p in sources})
    out.write_text(json.dumps(record,indent=2)+"\n")
    print(status,"first bridge at",first_bridge and first_bridge["reciprocal_diameter"],
          "belt at",winner and winner["reciprocal_diameter"],"atom",winner and winner["atom"],flush=True)


if __name__=="__main__":
    main()
