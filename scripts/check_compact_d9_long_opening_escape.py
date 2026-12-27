"""Price every finite nonshared D9 long-tip second opening against its sole possible long-edge escape."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import sys

from solve_compact_distance_lp import ROOT,inherited_lock


def main():
    inherited_lock()
    sys.path.insert(0,str(ROOT))
    from flint import arb,ctx,fmpq,fmpq_mat
    from research.global_formulation import conic,solver_gate as gate
    from research.global_formulation.compact_nine_traces import trace_forms
    from check_compact_shared_wall_laws import ball,rational_floor
    ar=ArgumentParser(description=__doc__)
    ar.add_argument("--out",type=Path,required=True)
    opts=ar.parse_args()
    out=(ROOT/opts.out).resolve()
    assert __debug__ and out.parent==ROOT/"results" and not out.exists()
    ctx.prec=160
    C=trace_forms()[2]["D9"]
    old=fmpq_mat([[str(a) for a in row] for row in C]).inv()
    assert list(C[0])==[2,2,2,2,2,2,2,1,1]
    assert C[6][6]==14 and C[2][2]==6
    pi=Q(22,7)
    assert pi/64<Q(1,20)
    g=Q(799,800)
    assert 4*g*g+4*g+Q(1,2)>Q(291,100)**2 and 49<Q(286,100)**2*6
    for B,L in [(Q(79,128),Q(48,100)),(Q(439,800),Q(53,100)),
                (1-Q(98,100)**2/2,Q(58,100))]:
        assert ball(B).sqrt()-ball((1-B)*(2*B-1)).sqrt()>ball(L)
    assert Q(99,100)**2/(4*57)>(Q(4,100)+Q(1,70))**2
    assert pi*4445*3<42000
    # Static spherical subsets. The two-root high block is isolated whenever
    # present. All remaining contacts in a spherical subset are simple.
    nodes=range(11)
    simple={(i,j) for i,j in combinations(range(9),2) if old[i,j]<0}|{(2,10)}
    allpairs=simple|{(0,9),(1,10)}
    def connected(S):
        seen={S[0]}
        while True:
            grow=seen|{v for v in S if any(tuple(sorted((v,u))) in allpairs for u in seen)}
            if seen==grow:return len(S)==len(seen)
            seen=grow
    def rational_inverse(S):
        if not S:return []
        G=[[Q(i==j)-Q(tuple(sorted((i,j))) in simple,2) for j in S] for i in S]
        mat=fmpq_mat([[str(x) for x in row] for row in G])
        if not all(fmpq_mat([[str(x) for x in row[:k]] for row in G[:k]]).det()>0
                   for k in range(1,len(S)+1)):return None
        H=mat.inv()
        return [(i,j,arb(H[a,b])) for a,i in enumerate(S) for b,j in enumerate(S) if H[a,b]]
    records=[]
    for k in range(1,10):
        for S in combinations(nodes,k):
            if 0 in S and 9 in S:continue
            high=1 in S and 10 in S
            if high and (0 in S or 2 in S):continue
            rest=tuple(a for a in S if not high or a not in (1,10))
            inv=rational_inverse(rest)
            if inv is None:continue
            for j in nodes:
                if j in S or not connected(S+(j,)):continue
                contacts=[i for i in S if tuple(sorted((i,j))) in allpairs]
                if not contacts:continue
                terms=[(a,b,v) for a,b,v in inv if b in contacts]
                records.append((S,j,high,contacts,terms))
    candidates={}
    for m in range(7,64):
        gamma=arb.cos_pi_fmpq(fmpq(1,m));s2=1-gamma**2
        h=(4*gamma*gamma+4*gamma+arb(1)/2).sqrt()
        t1=(2*gamma+1)/(arb(2).sqrt()*h)
        c1=1/(1-t1*t1).sqrt();h1=t1*c1
        T=[arb(0)]*9+[h1,h]
        H=[arb(0)]*11
        H[2]=1/arb(6).sqrt();H[9]=h1-c1/arb(3).sqrt()
        H[10]=h-(4*gamma+3)/arb(6).sqrt()
        assert H[9]>0 and H[10]>0
        values={r:arb(1)/2 for r in simple}
        values[0,9]=c1/arb(2).sqrt();values[1,10]=gamma
        best=Q(0);row=None;unresolved=0
        for S,j,high,contacts,terms in records:
            vals={i:values[tuple(sorted((i,j)))] for i in contacts}
            w={a:arb(0) for a in S}
            for a,b,v in terms:w[a]+=v*vals[b]
            if high:
                t=vals.get(1,0);u=vals.get(10,0)
                w[1]=(t+gamma*u)/s2;w[10]=(u+gamma*t)/s2
            z=sum(w[i]*b for i,b in vals.items())-1
            if z<=0:continue
            if not z>0:
                unresolved+=1
                continue
            value=H[j]+sum(w[a]*H[a] for a in S if a in (2,9,10))
            diff=value-z.sqrt()
            if not diff>0:
                if not diff<=0:unresolved+=1
                continue
            time=T[j]+sum(w[a]*T[a] for a in S if a>=9)
            assert time>0
            margin=rational_floor(diff/time)
            if margin>best:
                best=margin;row=dict(subset=list(S),omitted=j,limiting_height_numerator_lower=rational_floor(value),
                                     squared_timelike_length_upper=-rational_floor(-z),
                                     separation_from_long_ray_lower=margin)
        candidates[m]=dict(separates=bool(row),positive_certificate=row,undecided_zero_or_sign_records=unresolved)
    paths=[Path(__file__),ROOT/"research/global_formulation/compact_d9_unbounded_length.md",
           ROOT/"research/global_formulation/compact_d9_compulsory_face_probe.md",ROOT/"research/global_formulation/compact_walls/joint_returns.md"]
    survivors=[m for m,r in candidates.items() if not r["separates"]]
    conic.write_json(out,dict(status="COMPLETE_D9_SECOND_LONG_OPENING_AXIS_TWO_ESCAPE_PRICED",tested_finite_orders=[7,63],
                               tail_excluded_from=64,possible_orders_after_pricing=survivors,rows=candidates,
                               projections_considered_per_order=len(records),accepted_bounds_changed=False,
                               source_sha256={str(p.resolve().relative_to(ROOT)):gate.file_digest(p) for p in paths}))
    print("Nonshared long second D9 opening: surviving finite orders for escape",survivors,flush=True)


if __name__=="__main__":
    main()
