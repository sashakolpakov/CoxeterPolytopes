"""Uniform compact eleven-dimensional LP, after the rank lemma in compact_eleven.md."""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from math import comb

from . import compact_distances as distances, conic, data
from .compact_distances import Model, Row, code, Z, O
from .compact_wall_model import scale_certificate

DESCRIPTION="research/global_formulation/compact_eleven.md"
N=11
LABELS=(3,4,5,7,8,9)


def ranks():
    for k in range(1,5):
        yield from (r for r in combinations_with_replacement(range(1,N+1),k) if sum(r)==N)


def events():
    # First apply the restriction on component ranks and then the
    # low dihedral lemma. No restriction on nonincident walls is made.
    out={}
    for t in "ABD":
        out[t+"11"]=((t,11),)
        out[t+"10:1"]=((t,10),("A",1))
        for k in LABELS:
            out[t+"9:"+str(k)]=((t,9),("A" if k==3 else "B" if k==4 else "I",2))
    return out


def event_tag(key):
    return key.replace(":","_")


def local_checks():
    all_types=set(d for d in data.finite_types() if d[1]<=N)
    complete={("A",r) for r in range(1,N+1)}|{("B",r) for r in range(2,N+1)}
    complete|={("D",r) for r in range(4,N+1)}|{("E",r) for r in (6,7,8)}
    complete|={("F",4),("H",3),("H",4),("I",2)}
    assert all_types==complete
    assert min(data.feature_minimum_ranks().values())>N
    count=0
    for D in sorted(complete):
        assert all(distances.source().finite_same_weight(D,i,j)==O
                   for i,j in combinations(range(D[1]),2))
        conic.psd_pivots(distances.majorant(D))
        for F in sorted(complete):
            if D[1]+F[1]<=N:
                count+=1
                u=distances.cross(D,F)
                assert 0<=u==distances.cross(F,D)<=D[1]*F[1]
    expected=set(ranks())
    retained={tuple(sorted(r for a,r in ds)) for ds in events().values()}
    assert retained=={(11,),(1,10),(2,9)}<expected
    assert len(events())==24 and all(set(ds)<=complete for ds in events().values())
    atoms=data.atoms()
    for ds in events().values():
        h=sum(comb(d[1],2) for d in ds)
        u=sum(distances.cross(a,b) for a,b in combinations(ds,2))
        assert h+u<=55
        for k in range(26):
            assert ((55-h-u)*atoms[0][k]+h*atoms[1][k]+u*atoms[3][k]
                    == {0:55,1:h,3:u}.get(k,Z))
    return dict(ambient_dimension=N,finite_component_schemas=sorted(complete),
                all_rank_partitions_at_most_four=sorted(expected),
                after_rank_lemma=sorted(retained),ordered_cross_checks=count,
                all_unbounded_labels_before_rank_reduction=True,
                feature_marginal_checks=26*len(events()))


def build(covered=()):
    proof=set(covered)
    cases=events()
    assert proof<=cases.keys()
    p=Model(N)
    types=sorted(set(d for ds in cases.values() for d in ds))
    m={d:p.var("N_"+code(d)) for d in types}
    e={d:p.var("E_"+code(d)) for d in types}
    count={d:Row() for d in types}
    cost={d:Row() for d in types}
    phi=[Row() for k in range(26)]
    phi[0]=Row(conic.form(comb(N,2)))
    total=Row()
    test={}
    for k,components in cases.items():
        tag=event_tag(k)
        u=p.var("state_"+tag)
        p.ge("mass_"+tag,u)
        total+=u
        s=Row()
        for j,d in enumerate(components):
            v=p.var(f"slot_{tag}_{j}")
            s+=v
            count[d]+=u
            cost[d]+=v
            phi[1]+=u*comb(d[1],2)
            p.ge(f"nonnegative_{tag}_{j}",v)
            floor={1:0,2:900,9:7321,10:7000,11:7000}[d[1]]
            p.ge(f"floor_{tag}_{j}",v-Q(floor,10000)*u)
        for a,b in combinations(components,2):
            phi[3]+=u*distances.cross(a,b)
        p.ge("budget_"+tag,u-s)
        test[k]=s-u
    p.zero("mass_total",total-O)
    for d in types:
        p.zero("count_"+code(d),m[d]-count[d])
        p.zero("energy_"+code(d),e[d]-cost[d])
    margin=1-sum(e.values())
    p.ge("energy_budget",margin)
    atoms=data.atoms()
    C=[p.var("corner_"+str(i),"incident_corners") for i in range(26)]
    for i in range(26):
        p.ge(f"corner_mass_{i}",C[i])
        p.zero(f"feature_marginal_phi{i}_potential0",phi[i]-sum(atoms[a][i]*C[a] for a in range(26)))
    for d in types:
        distances.distances(p,d,m[d],e[d],False)
    for key in sorted(proof):
        p.ge("wall_price_"+event_tag(key),test[key])
    P=p.export(1+bool(proof))
    P["metadata"].update(actual_polytope_lift=DESCRIPTION,
                         scope="Unrestricted compact H11, one farthest vertex",
                         complete_rank_schemas=sorted(ranks()), wall_certificates=sorted(proof))
    assert len({b["name"] for b in P["blocks"]})==len(P["blocks"])
    return P,margin


def one_chain(P,energy):
    """An outer LP point used for exact checking. No geometric claim."""
    x=dict.fromkeys(P["variables"],Z)
    x.update(state_A11=O,slot_A11_0=energy,N_A11=O,E_A11=energy,corner_1=Q(55))
    for i in range(11):
        for tag,t in [("X",Q(58,100)),("W",Q(58,100)),("T",Q(4,5)),
                      ("Y",Q(1,5)),("Z",Q(13,20))]:
            x[f"{tag}_A11_{i}"]=t
        for j in range(i+1,11):
            x[f"distinct_A11_{i}_{j}"]=Q(3,4)
    assert set(x)==set(P["variables"])
    conic.check_point(P,x)
    return x


def certify(P):
    assert set(P["metadata"]["wall_certificates"])==events().keys()
    tests=[("wall_price_"+event_tag(key),O,None) for key in events()]
    eq={"mass_total":O,**{"energy_"+k[2:]:O for k in P["variables"] if k.startswith("E_")}}
    cert=dict(bound=O,cone_terms=tests,equality_multipliers=eq)
    by_name={b["name"]:b["entries"] for b in P["blocks"]}
    labels=dict(zip(P["metadata"]["equality_labels"],P["equations"],strict=True))
    value=sum((Row(by_name[k][0][0])*w for k,w,_ in tests),Row())
    value+=sum((Row(labels[k])*w for k,w in eq.items()),Row())
    assert value=={"":-O,**{k:O for k in P["variables"] if k.startswith("E_")}}
    scaled=scale_certificate(P,cert)
    assert scaled["scaled_sum"]=={"":-O} and scaled["strict_feasibility_excluded"]
    return cert,scaled
