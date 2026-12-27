"""Price all shared-wall prism vertices and the twelve outgoing D6 edge floors per label."""
from argparse import ArgumentParser
from fractions import Fraction as Q
import json
from pathlib import Path
import sys

from flint import arb, ctx, fmpq
from solve_compact_distance_lp import ROOT,inherited_lock

sys.path.insert(0,str(ROOT))
from research.global_formulation import compact_distances,conic,solver_gate as gate
from research.global_formulation.compact_shared_wall_residuals import A4,A5
from research.global_formulation.compact_shared_wall_cut import MASS


MODEL=ROOT/"results/compact_distance_20261223/n9/sharedWall1sdp"
N=9


def ball(v):
    v=Q(v)
    return arb(fmpq(v.numerator,v.denominator))


def outside(v,upper=False):
    scale=10**12
    n=round(float(v)*scale)
    while not (ball(Q(n,scale))>=v if upper else ball(Q(n,scale))<=v):
        n+=1 if upper else -1
    return Q(n,scale)


def dot(a,b):
    return sum((x*y for x,y in zip(a,b,strict=True)),arb(0))


def ray_floor(C,k):
    """Every non-prism wall has a heavy contact on the retained D6."""
    n=len(C)
    heavy=(arb(1)/2).sqrt()
    beta5=(1+arb(5).sqrt())/4
    choices=[]
    for j in range(n):
        b=[arb(0)]*n
        b[j]=beta5 if C[j][j]==2 else heavy
        choices.append(b)
        for l in range(n):
            if j!=l:
                u=[arb(0)]*n
                u[j],u[l]=heavy,arb(1)/2
                choices.append(u)
    assert len(choices)==36
    limits=[]
    for b in choices:
        v=[dot([ball(x) for x in row],b) for row in C]
        K=dot(v,b)
        assert K>1 and v[k]>0
        limits.append((K-1)*ball(C[k][k])/(v[k]*v[k]))
    # Every Schur complement is entrywise nonnegative, by inverse positivity
    # for the principal subdiagram obtained by deleting k.
    assert all(C[i][j]*C[k][k]>=C[i][k]*C[j][k] for i in range(n) for j in range(n))
    target=min([Q(999999,1000000)]+[outside(v.sqrt()) for v in limits])
    step=Q(target*10**6//1,10**6)
    assert 0<step<1 and all(ball(step*step)<=v for v in limits)
    return step


def d6_direction(k):
    if k<4:
        return [arb(1)/arb(k+1).sqrt() if j<=k else arb(0) for j in range(6)]
    return [arb(-1 if j==5 and k==4 else 1)/arb(6).sqrt() for j in range(6)]


def shape(label,steps):
    root2=arb(2).sqrt()
    g=1/root2 if label==4 else (1+arb(5).sqrt())/4
    D=4*g*g+4*g+arb(1)/2
    h=D.sqrt()
    t=(2*g+1)/(2*D).sqrt()
    b1,b3=root2*(g+arb(1)/2),1/root2
    u=h/(2*b1)
    v=h/(2*b1+b3)
    w=(h-b1*t)/(b1+b3)
    zero=arb(0)
    vertices={"p":(zero,zero,zero),"first":(t,zero,zero),"second":(u,u,zero),
              "first_second":(t,h/b1-t,zero),"third":(v,v,v),"first_third":(t,w,w)}
    points={}
    for key,xyz in vertices.items():
        c=1/(1-dot(xyz,xyz)).sqrt()
        U=[c*z for z in xyz]
        points[key]=(c,U+[zero]*6)
        if key not in ("third","first_third"):
            continue
        for k,step in enumerate(steps):
            V=d6_direction(k)
            # Only n3 has a component along D6. All five prism walls are
            # checked by their incidence or by this explicit inequality.
            cap=outside(U[2]/V[0])
            a=min(step,Q(cap*10**6//1,10**6))
            assert a>0 and ball(a)*V[0]<=U[2]
            s=1/(1-ball(a*a)).sqrt()
            points[key+f"_D6_{k+1}"]=(c*s,[x*s for x in U]+[ball(a)*s*x for x in V])
    return points,t,h,g


def upper_form(C0,U):
    # h_{j+1}=h_j-sqrt(2)f_j along the stem including the first fork leaf.
    # h_1=(C f)_0/sqrt(2).  The last f-coordinate enters h_1 through C.
    root2=arb(2).sqrt()
    return [max(Q(0),outside(ball(C0[k])*sum(U)/root2-root2*sum(U[k+1:]),True))
            for k in range(len(U))]


def main():
    inherited_lock()
    sys.set_int_max_str_digits(200000)
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--point",type=Path,default=MODEL/"neighbourRepair1/original_point.exact.json")
    a=parser.parse_args()
    path=(ROOT/a.out).resolve()
    if not __debug__ or path.exists() or not path.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh project results path")
    ctx.prec=256
    pin=(ROOT/a.point).resolve()
    src=json.loads(pin.read_bytes())
    digest=conic.digest_bytes(conic.canonical(src))
    assert digest==json.loads((pin.parent/"result.json").read_bytes())["point_sha256"]
    C=compact_distances.inverse(("D",9))
    D6=compact_distances.inverse(("D",6))
    assert C==compact_distances.inverse(("D",9),True) and D6==compact_distances.inverse(("D",6),True)
    assert [D6[i][i] for i in range(6)]==[2,4,6,8,3,3]
    steps=[ray_floor(D6,k) for k in range(6)]
    heights=[f"flow_D9_wall_6_0_height_{k}" for k in range(N)]
    keys=[MASS,A4,A5,*heights]
    x={k:Q(src[k]) for k in keys}
    assert x[MASS]==x[A4]+x[A5] and min(x.values())>=0
    bounds={}
    shapes={}
    rows={}
    def include(name,row):
        row={k:v for k,v in row.items() if v}
        rows[name]=dict(row=row,slack=conic.value(row,x))
    for m,occup in ((4,A4),(5,A5)):
        points,t,h,g=shape(m,steps)
        slopes=[[ball(C[1][j])*g+ball(C[2][j])/2 for j in range(N)]]
        bounds[m]=(outside(t,True),outside(h,True),[outside(v) for v in slopes[0]])
        shapes[m]={}
        for n,(c,U) in points.items():
            upper=upper_form(C[0],U)
            lower=max(Q(0),outside(c-1))
            assert lower>=0 and min(upper)>=0
            shapes[m][n]=(upper,lower)
            include(f"label{m}_{n}",{**dict(zip(heights,upper)), occup:-lower})
    for n in shapes[4]:
        ca,la=shapes[4][n]
        cb,lb=shapes[5][n]
        include("both_"+n,{**dict(zip(heights,map(max,ca,cb))), A4:-la,A5:-lb})
    include("pure_first_containment",{**{k:-c for k,c in zip(heights,C[0])},
            A4:outside(arb(2).sqrt()*ball(bounds[4][0]),True),
            A5:outside(arb(2).sqrt()*ball(bounds[5][0]),True)})
    include("shared_wall_containment",{**{k:-min(c,d) for k,c,d in zip(heights,bounds[4][2],bounds[5][2])},
            A4:bounds[4][1],A5:bounds[5][1]})
    negatives=sorted((v["slack"],k) for k,v in rows.items() if v["slack"]<0)
    active=sorted((v["slack"],k) for k,v in rows.items() if v["row"] and (k.startswith("label4") or k.startswith("both")))
    report=dict(status="EXACT_D9_SHARED_PRISM_NORMAL_EDGE_PRICING",model_sha256=gate.file_digest(MODEL/"model.json"),
                point_sha256=digest,sources={str(p.relative_to(ROOT)):gate.file_digest(p) for p in
                (pin, Path(__file__).resolve(), ROOT/"research/global_formulation/compact_d9_shared_opening_atoms.md",
                 ROOT/"research/global_formulation/compact_second_edge_floors.md")},
                shared_mass=x[MASS],label4_mass=x[A4],label5_mass=x[A5],d6_edge_tangent_floors=steps,
                vertices_per_label=6,outgoing_edges_per_label=12,rows=rows,negative_rows=negatives,
                minimum_active_nonzero=active[0],accepted_bounds_changed=False)
    conic.write_json(path,report)
    print("labels",x[A4],x[A5],"tested",len(rows),"negative",[(n,float(v)) for v,n in negatives],flush=True)


if __name__=="__main__":
    main()
