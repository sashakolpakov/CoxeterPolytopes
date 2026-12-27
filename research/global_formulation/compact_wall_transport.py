"""Second moments of the same height vector, conditional on the opposite wall."""
from fractions import Fraction as Q
from . import compact_wall_flow as flow
from .compact_distances import Model, Row, Z, O, root
from .compact_wall_flow import out,dot

DESCRIPTION="research/global_formulation/compact_wall_transport.md"


def thresholds(C,i,j):
    k=max(Z,out(C[i][j][0]/root(C[i][i][1]*C[j][j][1],True),False))
    assert 0<=k<1
    return out((1+k)*root(k/(1+root(1-k*k,True))),False)


def retain(P,n):
    p=Model(n)
    for v in P["variables"]:
        p.var(v)
    p.B=list(P["blocks"])
    p.eq=list(P["equations"])
    p.measure={k:list(v) for k,v in P["metadata"]["moment_coordinates"].items()}
    p.labels=list(P["metadata"]["equality_labels"])
    return p


def condition(p,code,old,recent,psd,example=None,tests=None):
    """All terms are in the parent variables, with one common height vector."""
    n=p.n
    I=range(n)
    old_b,old_C,domains,old_edges,initial,original_count=flow.read_table(old,n)
    b,C,table,edges,actual,mutual=flow.read_table(recent,n)
    assert b==old_b and C==old_C
    if example is not None:
        assert initial==actual
    tag="flow_"+code.replace(":","_")+"_"
    def get(k):
        return p.V[tag+k]
    def ge(k,v):
        if v:
            p.ge(tag+"conditional_"+k,v)
    def eq(k,v):
        p.zero(tag+"conditional_"+k,v)
    m=get("mass")
    f=[get(f"height_{i}") for i in I]
    A=[[get(f"square_{min(i,j)}_{max(i,j)}") for j in I] for i in I]
    lower=[[out(x/root(C[i][i][1],True),False) for x,_ in C[i]] for i in I]
    upper=[[out(y/root(C[i][i][0]),True) for _,y in C[i]] for i in I]
    limits=[[Z if i==j else thresholds(C,i,j) for j in I] for i in I]
    # Rounding at the end of the product keeps coefficients on a common grid.
    def ux(i,k,hi):
        return dot(upper[i] if hi else lower[i],A[k])
    def u2(i,hi):
        u=upper[i] if hi else lower[i]
        return sum((out(u[j]*u[k],hi)*A[j][k] for j in I for k in I if u[j] and u[k]),Row())
    # The frame itself is the unit for the perspective equations.
    def square(label,u,c):
        row=dot(u,[dot(u,r) for r in A])
        for (w,z),x in c:
            row+=x*x*w-2*x*dot(u,z)
        ge(label,row)
    active={}
    cells={}
    for g in sorted(domains):
        mask,dotted=g
        title=f"wall_{mask}_{dotted}_"
        w=get(title+"mass")
        z=[get(title+f"height_{i}") for i in I]
        cells[g]=(w,z)
        if g not in table:
            eq(title+"absent",w)
            continue
        bounds=[(max(a,c),min(b,d)) for (a,b),(c,d) in zip(domains[g],table[g],strict=True)]
        if any(a>b for a,b in bounds):
            eq(title+"disjoint",w)
            continue
        active[g]=bounds
        for i in I:
            for k in (0,n):
                L,H=bounds[k+i]
                prior=domains[g][k+i]
                if L>prior[0]:
                    ge(title+f"left_{k+i}",(dot(upper[i],z) if k else z[i])-L*w)
                if H<prior[1]:
                    ge(title+f"right_{k+i}",H*w-(dot(lower[i],z) if k else z[i]))
        for i in flow.members(mask,n):
            for j in I:
                if mask&(1<<j) or not limits[i][j]:
                    continue
                ge(title+f"distinct_{i}_{j}",dot(upper[i],z)+dot(upper[j],z)-limits[i][j]*w)
    direct=0
    if tests:
        for label,t in [("base",tests["centre"]),*tests["partitions"].items()]:
            if "u" not in t:
                continue
            def read_group(k):
                if k=="all":
                    return m,f
                _,mask,dotted=k.split("_")
                return cells[int(mask),int(dotted)]
            square("cut_"+label,list(map(Q,t["u"])),[(read_group(k),Q(c)) for k,c in t["c"].items()])
            direct+=1
    # Every partition has the same squares of all linear observables.
    X2lo=[u2(i,False) for i in I]
    X2hi=[u2(i,True) for i in I]
    for j in I:
        part=[g for g in active if g[0]&(1<<j)]
        if not part:
            eq(f"uncovered_{j}",m)
            continue
        for g in active:
            if g in part:
                continue
            Bs=[a for a in part if a in edges[g] and a in old_edges[g]]
            if len(Bs)==len(part):
                continue
            w,z=cells[g]
            if not Bs:
                eq(f"missing_{j}_{g[0]}_{g[1]}",w)
                continue
            ge(f"mass_{j}_{g[0]}_{g[1]}",sum((cells[a][0] for a in Bs),Row())-w)
            # The same pointwise domination can be weighted by a height.
            ge(f"load_{j}_{g[0]}_{g[1]}",sum((cells[a][1][j] for a in Bs),Row())-z[j])
        tangent=get(f"time_{j}")
        ge(f"lower_time_{j}",tangent-sum((active[g][2*n+j][0]*cells[g][0] for g in part),Row()))
        ge(f"upper_time_{j}",sum((active[g][2*n+j][1]*cells[g][0] for g in part),Row())-tangent)
        if psd:
            size=n+len(part)
            matrix=[[Row() for _ in range(size)] for _ in range(size)]
            for i in I:
                for k in I:
                    matrix[i][k]=A[i][k]
            for dim,g in enumerate(part,n):
                w,z=cells[g]
                for i in I:
                    matrix[i][dim]=matrix[dim][i]=z[i]
                matrix[dim][dim]=w
            p.psd(tag+f"partition_{j}",matrix)
        for i in I:
            for off in (0,n):
                low=Row()
                high=Row()
                for g in part:
                    L,H=active[g][i+off]
                    w,z=cells[g]
                    a=dot(lower[i],z) if off else z[i]
                    b=dot(upper[i],z) if off else z[i]
                    low+=(L+H)*a-out((L+H)**2/4,True)*w
                    high+=(L+H)*b-out(L*H,False)*w
                prefix=f"{j}_{i+off}"
                ge("mean_"+prefix,(X2hi[i] if off else A[i][i])-low)
                ge("chord_"+prefix,high-(X2lo[i] if off else A[i][i]))
                for k in I:
                    if j not in (i,k) and i!=k:
                        continue
                    left=sum((active[g][i+off][0]*cells[g][1][k] for g in part),Row())
                    right=sum((active[g][i+off][1]*cells[g][1][k] for g in part),Row())
                    ge(f"product_left_{prefix}_{k}",(ux(i,k,True) if off else A[i][k])-left)
                    ge(f"product_right_{prefix}_{k}",right-(ux(i,k,False) if off else A[i][k]))
    return dict(classes=len(domains),active=len(active),new_frames=len(table),
                direct_separators=direct,old_pairs=original_count,pairs=mutual)


def frame(p,code,record,psd,example=None):
    """Positive lift regression for the new rows together with their inherited rows."""
    old,recent=record
    core=flow.frame(p,code,old,psd,example)
    stats=condition(p,code,old,recent,psd,example)
    core["stats"]=stats
    return core


def build(parent,n,psd,records,tests):
    p=retain(parent,n)
    tags={}
    for name,(prior,new) in sorted(records.items()):
        tags[name]=condition(p,name,prior,new,psd,tests=tests.get(name))
    P=p.export(parent["metadata"]["uniform_strengthening_level"]+1)
    P["metadata"]["actual_polytope_lift"]=DESCRIPTION
    assert P["variables"]==parent["variables"]
    return P,dict(frames=tags,classes=sum(t["classes"] for t in tags.values()),
                  retained=sum(t["active"] for t in tags.values()),
                  direct_separators=sum(t["direct_separators"] for t in tags.values()),
                  new_rows=len(p.B)-len(parent["blocks"]),
                  new_equalities=len(p.eq)-len(parent["equations"]))
