"""Construct two D9 vertex cones in H9 from certified height-law atoms using rational Lorentz normals."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from math import comb
from pathlib import Path
import sys
from time import monotonic

from flint import fmpq,fmpq_mat
from solve_compact_distance_lp import ROOT,inherited_lock


def fm(rows):
    return fmpq_mat([[fmpq(Q(x).numerator,Q(x).denominator) for x in row] for row in rows])


def rational_matrix(mat):
    return [[Q(int(x.numerator),int(x.denominator)) for x in row] for row in mat.tolist()]


def construct(f,g,C,A,r,word=(),transverse_sign=1):
    """Rows p,q and both outward frames, in metric diag(-1,A); optional Weyl word before alignment."""
    C,A=fm(C),fm(A);n=9;r=fmpq(r.numerator,r.denominator);E=1-r*r
    f,g=fm([[x] for x in f]),fm([[x] for x in g])
    assert (f.transpose()*C*f)[0,0]==(g.transpose()*C*g)[0,0]==E
    eye=fmpq_mat([[int(i==j) for j in range(n)] for i in range(n)])
    unit=[fmpq_mat([[int(j==i)] for j in range(n)]) for i in range(n)]
    v=C*g;w=-C*f
    O=eye
    for axis in word:
        normal=unit[axis]
        O=(eye-2*normal*normal.transpose()*A)*O
    diff=O*v-w
    den=(diff.transpose()*A*diff)[0,0]
    if den:O=(eye-diff*diff.transpose()*A*(2/den))*O
    assert O*v==w and O.transpose()*A*O==A
    assert transverse_sign in (-1,1)
    # Each right normal has time g_j/r; its transverse component can be
    # reflected independently of the axis, preserving both frame and heights.
    right_spatial=w*g.transpose()*(1/(r*E))+transverse_sign*O*(eye-v*g.transpose()*(1/E))
    p=[1]+[0]*n;q=[1/r]+[w[i,0]/r for i in range(n)]
    L=fmpq_mat([[0]+[int(i==j) for j in range(n)] for i in range(n)])
    R=fmpq_mat([[g[j,0]/r]+[right_spatial[i,j] for i in range(n)] for j in range(n)])
    metric=fmpq_mat([[-1]+[0]*n]+[[0]+row for row in A.tolist()])
    pts=fmpq_mat([p,q])
    assert pts*metric*pts.transpose()==fmpq_mat([[-1,-1/r],[-1/r,-1]])
    assert L*metric*L.transpose()==R*metric*R.transpose()==A
    assert pts*metric*L.transpose()==fmpq_mat([[0]*n,[-f[i,0]/r for i in range(n)]])
    assert pts*metric*R.transpose()==fmpq_mat([[-g[i,0]/r for i in range(n)],[0]*n])
    return dict(metric=metric,endpoints=pts,left=L,right=R,cross=L*metric*R.transpose())


def sign_quadratic(a,b,n):
    """Sign of a+b/sqrt(n), where a,b,n are exact rationals and n>0."""
    assert n>0
    if not a:return (b>0)-(b<0)
    if not b or (a>0)==(b>0):return (a>0)-(a<0)
    diff=a*a*n-b*b
    return ((a>0)-(a<0))*((diff>0)-(diff<0))


def ideal_rows(result,C):
    C=fm(C);metric=result["metric"];p=result["endpoints"];L=result["left"];R=result["right"]
    allwalls=fmpq_mat(L.tolist()+R.tolist());records=[];strict=None
    def ray(base,frame,normal_slacks):
        vec=fmpq_mat([normal_slacks]);length=(vec*C*vec.transpose())[0,0]
        step=-vec*C*frame
        assert (step*metric*base.transpose())[0,0]==0 and (step*metric*step.transpose())[0,0]==length
        fixed=base*metric*allwalls.transpose();slope=step*metric*allwalls.transpose()
        signs=[sign_quadratic(fixed[0,i],slope[0,i],length) for i in range(18)]
        return dict(base=rational_matrix(base)[0],numerator=rational_matrix(step)[0],
                    squared_denominator=str(length),wall_signs=signs)
    for side,F in enumerate((L,R)):
        base=fmpq_mat([p.tolist()[side]])
        for axis in range(9):
            data=ray(base,F,[int(i==axis) for i in range(9)])
            assert [i for i,t in enumerate(data["wall_signs"]) if not t]==[9*side+i for i in range(9) if i!=axis]
            assert max(data["wall_signs"])==0
            records.append(dict(frame=side,axis=axis,**data))
    for j in range(1,128):
        strict=ray(fmpq_mat([p.tolist()[0]]),L,[fmpq(1,1<<j)+int(i==0) for i in range(9)])
        if max(strict["wall_signs"])<0:break
    else:raise AssertionError("Interior ideal ray search did not terminate")
    return records,strict


def main():
    inherited_lock();sys.path.insert(0,str(ROOT));sys.set_int_max_str_digits(250000)
    from research.global_formulation import conic,compact_diameter_pair as pair,compact_nine_traces as traces
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--law",required=True,type=Path);ap.add_argument("--replay",required=True,type=Path)
    ap.add_argument("--out",required=True,type=Path);ap.add_argument("--seconds",type=int,default=90)
    args=ap.parse_args()
    law,replay,out=[(ROOT/p).resolve() for p in (args.law,args.replay,args.out)]
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results") or not 1<=args.seconds<=300:
        raise ValueError("Fresh result and bounded time required")
    src=json.loads(law.read_bytes());prior=json.loads(replay.read_bytes())
    assert prior["status"]=="EXACT_FULL_REGISTERED_PRIMAL_WITH_FINITE_HEIGHT_SPHERE_LAW"
    assert prior["atom_input_sha256"]==sha256(law.read_bytes()).hexdigest()
    selected=src["candidates"][prior["chosen_index"]]
    assert prior["chosen_label"]==selected["label"]
    atoms=[list(map(Q,row)) for row in selected["points"]]
    weights=list(map(Q,selected["weights"]));h=list(map(Q,src["h"]))
    assert len(atoms)==len(weights) and min(weights)>0 and sum(weights)==1
    assert all(sum(w*v[i] for w,v in zip(weights,atoms))==h[i] for i in range(9))
    r,E=Q(src["r"]),Q(src["E"]);assert E==1-r*r and r>0
    C=traces.trace_forms()[2]["D9"];A=pair.metric("D9")
    assert all(min(v)>=0 and sum(C[i][j]*v[i]*v[j] for i in range(9) for j in range(9))==E for v in atoms)
    pool=sorted(range(len(atoms)),key=lambda i:(-min(atoms[i]),i))
    candidate_pairs=sorted(((i,j) for k,i in enumerate(pool) for j in pool[k:]),
                           key=lambda t:(t[0]==t[1],-min(atoms[t[0]])*min(atoms[t[1]]),t))
    # First examine the two natural transverse orientations of every atom
    # pair, then a bounded bank of exact Weyl isometries.
    words=[()]+[(i,) for i in range(9)]+[tuple(range(9)),tuple(reversed(range(9)))]
    winner=None;attempts=0;deadline=monotonic()+args.seconds
    for word in words:
        for i,j in candidate_pairs:
            if monotonic()>=deadline:break
            if not min(atoms[i]) or not min(atoms[j]):continue
            for sg in (1,-1):
                constructed=construct(atoms[i],atoms[j],C,A,r,word,sg);attempts+=1
                if all(x<-1 for x in constructed["cross"].entries()):
                    winner=(i,j,word,sg,constructed);break
            if winner:break
        if winner or monotonic()>=deadline:break
    base=dict(dimension=9,law_label=selected["label"],atom_count=len(atoms),r=r,energy=E,attempts=attempts,
              source_sha256={p.relative_to(ROOT).as_posix():sha256(p.read_bytes()).hexdigest() for p in
                             (law,replay,Path(__file__).resolve(),Path(pair.__file__).resolve(),Path(traces.__file__).resolve())})
    if not winner:
        conic.write_json(out,dict(base,status="NO_ALL_DOTTED_ATOM_PAIR_IN_TESTED_TRANSVERSE_MAPS"));return
    i,j,word,sg,result=winner;L,R=result["left"],result["right"]
    p,q=result["endpoints"].tolist()
    middle=fmpq_mat([[u+v for u,v in zip(p,q)]])
    walls=fmpq_mat(L.tolist()+R.tolist())
    assert (middle*result["metric"]*middle.transpose())[0,0]<0
    assert all(x<0 for x in (middle*result["metric"]*walls.transpose()).entries())
    edges,strict=ideal_rows(result,C)
    cross=result["cross"]
    record=dict(base,status="EXACT_NONCOMPACT_H9_COXETER_CHAMBER_WITH_TWO_D9_VERTICES",
                atom_indices=[i,j],heights=[atoms[i],atoms[j]],atom_weights=[weights[i],weights[j]],
                weyl_word=word,transverse_sign=sg,metric=rational_matrix(result["metric"]),
                endpoints=rational_matrix(result["endpoints"]),outward_unit_normals=rational_matrix(walls),
                strict_interior_ray=rational_matrix(middle)[0],cross_gram=rational_matrix(cross),
                largest_cross_product=str(max(cross.entries())),all_81_cross_pairs_ultraparallel=True,
                finite_vertices=2,edges=18,edges_with_two_finite_ends=0,edges_with_one_finite_end=18,
                parabolic_subdiagrams=0,open_ideal_patch=True,finite_volume=False,
                proper_faces_by_codimension={k:2*comb(9,k) for k in range(1,10)},
                edge_ideal_rays=edges,strict_ideal_ray=strict)
    conic.write_json(out,record)
    print(record["status"],"atoms",i,j,"18 open edges; strict ideal ray verified",flush=True)


if __name__=="__main__":
    main()
