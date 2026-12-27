"""Small moment and intrinsic tangent-space Grams for both diameter endpoints."""

from copy import deepcopy
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from types import SimpleNamespace

from . import compact_diameter_pair as full, conic

DESCRIPTION="research/global_formulation/compact_diameter_pair_marginals.md"


def small_blocks(tag,M,A,B):
    n=len(A)
    f=list(range(2,2+n))
    g=list(range(2+n,2+2*n))
    z=[[2+2*n+n*i+j for j in range(n)] for i in range(n)]
    def principal(name,idx):
        return dict(name=tag+"_"+name,entries=[[M[i][j] for j in idx] for i in idx])
    out=[principal("endpoint_heights",[0,1,*f,*g])]
    for i,j in product(range(n),repeat=2):
        out.append(principal(f"wall_pair_{i}_{j}",[0,1,f[i],g[j],z[i][j]]))
    for side,old,other,F,G,Z in (("left",A,B,f,g,z),("right",B,A,g,f,list(map(list,zip(*z))))):
        # Gram at the second endpoint, with its fixed normal basis first,
        # then the projected first normals and projected diameter vector.
        K=[[{} for _ in range(2*n+1)] for _ in range(2*n+1)]
        def put(i,j,form):
            K[i][j]=K[j][i]=form
        for i in range(n):
            put(i,2*n,M[0][G[i]])
            put(n+i,2*n,conic.times(-1,M[0][F[i]]))
            for j in range(n):
                put(j,n+i,conic.times(-1,M[0][Z[i][j]]))
            for j in range(i+1):
                put(i,j,conic.times(other[i][j],M[0][0]))
                put(n+i,n+j,conic.plus(conic.times(old[i][j],M[1][1]),M[F[i]][F[j]]))
        put(2*n,2*n,conic.plus(M[0][0],conic.times(-1,M[1][1])))
        out.append(dict(name=tag+"_"+side+"_tangent_projection",entries=K))
    return out


def build(parent):
    complete,_=full.build(parent)
    nb,ne=len(parent["blocks"]),len(parent["equations"])
    scalar=[b for b in complete["blocks"][nb:] if len(b["entries"])==1]
    psd={b["name"]:b["entries"] for b in complete["blocks"][nb:] if len(b["entries"])>1}
    extras=[]
    for l,r in combinations_with_replacement(full.TYPES,2):
        tag="diameter_"+l.replace(":","_")+"_"+r.replace(":","_")
        extras.extend(small_blocks(tag,psd[tag+"_moment"],full.metric(l),full.metric(r)))
    labels=complete["metadata"]["equality_labels"]
    retained={name:row for name,row in zip(labels[ne:],complete["equations"][ne:],strict=True)
              if name.startswith("diameter_marginal_") or name.endswith(("_left_energy","_right_energy"))}
    used={k for block in [*scalar,*extras] for row in block["entries"] for form in row for k in form if k}
    used.update(k for row in retained.values() for k in row if k)
    added=[k for k in complete["variables"][len(parent["variables"]):] if k in used]
    assert len(added)==1269
    meta=deepcopy(parent["metadata"])
    meta["equality_labels"].extend(retained)
    meta["moment_coordinates"]["marked_vertex"].extend([[[k],k] for k in added])
    meta["actual_polytope_lift"]=DESCRIPTION
    meta["uniform_strengthening_level"]+=1
    result=conic.model([*parent["variables"],*added],[*parent["blocks"],*scalar,*extras],
                       [*parent["equations"],*retained.values()],meta)
    return result,dict(added_variables=len(added),added_scalar_rows=len(scalar),
                       added_equations=len(retained),height_moment_blocks=3,height_moment_order=20,
                       wall_pair_moment_blocks=3*81,wall_pair_moment_order=5,
                       projected_tangent_blocks=6,projected_tangent_order=19,
                       ordered_pair_types=[list(p) for p in product(full.TYPES,repeat=2)])


def controls(fixture):
    case=fixture.example()
    report=full.controls(SimpleNamespace(example=lambda:case,inverse=fixture.inverse))
    F,_,dot,walls,gram,V,rays,norms,_=case
    p,q=32,33
    k=F(1)/(2*norms[p])
    r=-norms[p]/dot(rays[p],rays[q])
    def mul(x,y):
        return x[0]*y[0]+k*x[1]*y[1],x[0]*y[1]+x[1]*y[0]
    checked=[]
    for p,q in ((32,33),(33,32)):
        S,T=V[p],V[q]
        A=[[gram[i][j].a/2 for j in S] for i in S]
        B=[[gram[i][j].a/2 for j in T] for i in T]
        Ai,Bi=fixture.inverse(A,Q),fixture.inverse(B,Q)
        c=full.cell("control",A,Ai,B,Bi)
        basis=[(F(1),F(0)),(r,F(0))]
        for v,idx in ((q,S),(p,T)):
            basis.extend((F(0),-r*dot(rays[v],walls[i])) for i in idx)
        basis.extend((-r*gram[i][j]/2,F(0)) for i in S for j in T)
        values={c["coord"](i,j):mul(x,y) for i,x in enumerate(basis) for j,y in enumerate(basis[:i+1])}
        def val(form):
            return tuple(sum((values[name][j]*a for name,a in form.items()),F(0)) for j in (0,1))
        blocks=small_blocks("control",c["blocks"][0]["entries"],A,B)
        for block,inv in zip(blocks[-2:],(Bi,Ai),strict=True):
            K=[[val(e) for e in row] for row in block["entries"]]
            n=len(A)
            for i,j in product(range(n,2*n+1),repeat=2):
                prods=[(mul(K[i][a],K[b][j]),inv[a][b])
                       for a,b in product(range(n),repeat=2) if inv[a][b]]
                rhs=tuple(sum((ab[t]*coef for ab,coef in prods),F(0)) for t in (0,1))
                assert K[i][j]==rhs
        # The other matrices were generated by entrywise principal
        # restriction of the rank-one control checked above.
        checked.append(dict(ordered_indices=[p,q],projected_gram_identities=2*(len(A)+1)**2,
                            rank_one_principal_blocks=len(blocks)-2))
    report["intrinsic_projection_controls"]=checked
    return report
