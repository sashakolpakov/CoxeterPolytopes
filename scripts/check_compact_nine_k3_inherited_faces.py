"""Test all K3 section poles with prescribed inherited face by exact sign separation."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import json
from math import lcm
from pathlib import Path
from time import monotonic

import z3
from check_compact_nine_k3_section_pencils import local_graph
from check_compact_nine_k3_transverse_flats import wall_actions
from search_compact_nine_k3_nef_transverse_sections import SOURCE, incidence_metric
from solve_compact_distance_lp import ROOT, inherited_lock


def ident(v):
    return (v>0)-(v<0)


def solve_case(s,k,geom,seconds,limit):
    gram,vw,ideal,active,edge,opposite=geom
    cusp=next((i for i in sorted(ideal) if set(s)<=set(active[i])),None)
    if cusp is not None:
        return dict(status="forced_cusp",vertex=cusp)
    # Along the old edge opposite r_i, h has sign c_i at its other endpoint.
    # Fix the coefficient of the singleton positive side to 1.
    c=[z3.RealVal(1) if j==k else z3.Real("c%d"%j) for j in s]
    base=[v<0 for j,v in zip(s,c) if j!=k]
    def linear(row):
        return z3.simplify(z3.Sum([v*row[j] for j,v in zip(s,c)]))
    headings=[linear(row) for row in vw]
    tilts=[linear(row) for row in gram]
    base.extend(headings[i]!=0 for i in sorted(ideal))
    smt=z3.SolverFor("QF_LRA")
    smt.add(*base)
    deadline=monotonic()+seconds
    rules=Counter()
    def sign_condition(z,sign):
        return z>0 if sign>0 else z<0 if sign<0 else z==0
    def forbidden(rule,conditions):
        smt.add(z3.Not(z3.And(conditions)))
        rules[rule]+=1
    def violation(ids,ws):
        plus=[i for i in ids if ws[i]>0]
        minus=[i for i in ids if ws[i]<0]
        if len(plus)>=3 or len(minus)>=3:
            return "three_same_tilts", (plus if len(plus)>=3 else minus)[:3]
        if len(plus)+len(minus)>=4:
            return "four_tilts",(plus+minus)[:4]
        for i in plus:
            for j in minus:
                if not gram[i][j]:
                    return "opposite_right", [i,j]
        if local_graph(ids,ws,gram) is None:
            small=list(ids)
            for i in ids:
                cut=[j for j in small if i!=j]
                if cut and local_graph(cut,ws,gram) is None:
                    small=cut
            return "spherical_lower_bound",small
        return None
    # Cache all 9 retained walls' abstract signed tests across solver samples.
    @lru_cache(None)
    def obstruction(ids,sg):
        ws=[0]*len(gram)
        for i,a in zip(ids,sg):ws[i]=a
        return violation(ids,ws)
    samples=0
    rejected_cells=0
    while samples<limit and monotonic()<deadline:
        smt.set(timeout=max(1,int(1000*(deadline-monotonic()))))
        status=smt.check()
        if status!=z3.sat:
            return dict(status=str(status),samples=samples,rules=dict(rules),excluded_angle_cells=rejected_cells)
        samples+=1
        model=smt.model()
        vals=[model.eval(z,model_completion=True) for z in c]
        cc=[Fraction(z.numerator_as_long(),z.denominator_as_long()) for z in vals]
        den=lcm(*(v.denominator for v in cc))
        ints=[int(den*v) for v in cc]
        evalrow=lambda row:sum(a*row[j] for j,a in zip(s,ints))
        hv=list(map(evalrow,vw));tv=list(map(evalrow,gram))
        hs=list(map(ident,hv));ws=list(map(ident,tv))
        assert all(hs[i] for i in ideal) and max(hs)==1 and min(hs)==-1
        frames=[]
        bad=0
        for a,b,ids in edge:
            if hs[a]*hs[b]>=0:continue
            fail=obstruction(ids,tuple(ws[i] for i in ids))
            if fail:
                name,walls=fail
                evidence=[sign_condition(headings[a],hs[a]),sign_condition(headings[b],hs[b])]
                forbidden(name,evidence+[sign_condition(tilts[i],ws[i]) for i in walls])
                bad+=1
                if bad>=12:break
            else:
                frames.append(ids)
        if bad:continue
        for a,height in enumerate(hs):
            if height:continue
            owners=opposite[a]
            plus=[(i,v) for i,v in owners if hs[v]>0]
            minus=[(i,v) for i,v in owners if hs[v]<0]
            assert plus and minus and a not in ideal
            if min(len(plus),len(minus))>1:
                forbidden("inherited_nonsimple",[headings[a]==0]+[headings[v]>0 for i,v in plus[:2]]
                          +[headings[v]<0 for i,v in minus[:2]])
                bad+=1
            else:
                singleton,sg=(plus,1) if len(plus)==1 else (minus,-1)
                removed,nb=singleton[0]
                ids=tuple(i for i in active[a] if i!=removed)
                assert len(ids)==9
                fail=obstruction(ids,tuple(ws[i] for i in ids))
                if fail:
                    name,walls=fail
                    evidence=[headings[a]==0,sg*headings[nb]>0]
                    evidence.extend(sg*headings[v]<=0 for i,v in owners if i!=removed)
                    forbidden("inherited_"+name,evidence+[sign_condition(tilts[i],ws[i]) for i in walls])
                    bad+=1
                else:
                    frames.append(ids)
            if bad>=12:break
        if bad:continue
        # The following entire signed cell shares its crossed/inherited vertex
        # tables. On a pair with a mandatory third neighbour only m<=5 is
        # possible when that pair is nonright. All projected angles are acute.
        cell=[sign_condition(z,a) for z,a in zip(headings+tilts,hs+ws)]
        bounded=set()
        incid=set()
        for ids in set(frames):
            bounded.update(local_graph(ids,ws,gram))
            incid.update(combinations(ids,2))
        L=-z3.Sum([c[t]*tilts[j] for t,j in enumerate(s)])
        quad=z3.SolverFor("QF_NRA")
        quad.add(*base,*cell,L>0)
        for i in set(j for pair in incid for j in pair):
            quad.add(2*L-tilts[i]**2>0)
        def polys(i,j):
            v=L*gram[i][j]+tilts[i]*tilts[j]
            d=(2*L-tilts[i]**2)*(2*L-tilts[j]**2)
            return v,d
        for i,j in incid:
            v,_=polys(i,j)
            quad.add(v>=0)
        for i,j in bounded:
            v,d=polys(i,j)
            z=4*v*v
            quad.add(z3.Or(z==0,z==d,z==2*d,z*z-3*z*d+d*d==0))
        quad.set(timeout=max(1,min(4000,int(1000*(deadline-monotonic())))))
        answer=quad.check()
        if answer==z3.unsat:
            forbidden("entire_angle_cell",cell)
            rejected_cells+=1
            continue
        # The exact rational sample may still realize every Coxeter angle.
        # On rational projected Gram data the only possible cos^2 are 0,1/4,1/2,3/4.
        LL=-sum(a*tv[j] for j,a in zip(s,ints))
        good=True
        for i,j in incid:
            v=LL*gram[i][j]+tv[i]*tv[j]
            d=(2*LL-tv[i]**2)*(2*LL-tv[j]**2)
            if min(2*LL-tv[i]**2,2*LL-tv[j]**2)<=0 or v<0 or Fraction(4*v*v,d) not in (0,1,2,3):
                good=False
                break
        return dict(status="COXETER_SECTION_RATIONAL_SAMPLE" if good else "unresolved_angle_cell",
                    signed_sample=ints,local_nra_status=str(answer),samples=samples,rules=dict(rules),
                    excluded_angle_cells=rejected_cells)
    return dict(status="budget",samples=samples,rules=dict(rules),excluded_angle_cells=rejected_cells)


def main():
    inherited_lock()
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--min-support",type=int,default=2);ap.add_argument("--max-support",type=int,default=3)
    ap.add_argument("--start",type=int,default=0);ap.add_argument("--cases",type=int,default=10000)
    ap.add_argument("--seconds-per-case",type=float,default=3);ap.add_argument("--seconds",type=int,default=150)
    ap.add_argument("--out",type=Path,required=True)
    args=ap.parse_args()
    out=(ROOT/args.out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results") or not (
            2<=args.min_support<=args.max_support<=10 and 0<=args.start and 0<args.cases and
            0<args.seconds_per_case<=30 and 0<args.seconds<=650):
        raise ValueError("Fresh result and bounded face selection required")
    data=json.loads(SOURCE.read_bytes())
    gram,vv,vw,ideal,edges=incidence_metric(data)
    active=[tuple(i for i,a in enumerate(row) if a==0) for row in vw]
    finite=[i for i in range(len(vw)) if i not in ideal]
    assert all(len(active[i])==10 for i in finite)
    opp={i:[] for i in finite}
    for a,b,ids in edges:
        for v,other in [(a,b),(b,a)]:
            if v in opp:
                omitted=set(active[v])-set(ids)
                assert len(omitted)==1
                opp[v].append((omitted.pop(),other))
    assert all(len(t)==len({j for j,w in t})==10 for t in opp.values())
    actions=wall_actions(data["rank11_22_reconstruction"]["simple_roots"])
    sizes=range(args.min_support,args.max_support+1)
    supports={ss for i in finite for size in sizes for ss in combinations(active[i],size)}
    expected={ (ss,k) for ss in supports for k in ss}
    seen=set()
    cases=[]
    for group in sorted(expected,key=lambda e:(len(e[0]),e)):
        if group in seen:continue
        ss,k=group
        orbit={(tuple(sorted(p[i] for i in ss)),p[k]) for p in actions}
        assert group in orbit and orbit<=expected and not orbit&seen
        seen.update(orbit)
        cases.append((ss,k,len(orbit)))
    assert seen==expected
    geo=gram,vw,ideal,active,edges,opp
    start=monotonic()
    rows=[]
    for s,k,orb in cases[args.start:args.start+args.cases]:
        remaining=args.seconds-(monotonic()-start)
        if remaining<=0:break
        entry=solve_case(s,k,geo,min(args.seconds_per_case,remaining),120)
        rows.append(dict(support=s,singleton=k,orbit=orb,**entry))
    sources=(Path(__file__).resolve(),SOURCE,Path(__file__).with_name("check_compact_nine_k3_section_pencils.py").resolve(),
             Path(__file__).with_name("check_compact_nine_k3_transverse_flats.py").resolve(),
             Path(__file__).with_name("search_compact_nine_k3_nef_transverse_sections.py").resolve())
    statuses=dict(Counter(row["status"] for row in rows))
    result=dict(min_support=args.min_support,max_support=args.max_support,oriented_supports=len(expected),
                support_orbits=len(cases),start=args.start,stop=args.start+len(rows),statuses=statuses,records=rows,
                source_sha256={p.relative_to(ROOT).as_posix():sha256(p.read_bytes()).hexdigest() for p in sources})
    out.write_text(json.dumps(result,indent=2)+"\n")
    print("Inherited support orbits",len(cases),"start",args.start,"actual",len(rows),statuses,flush=True)


if __name__=="__main__":
    main()
