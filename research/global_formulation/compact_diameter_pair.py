"""A common bounded cross Gram for both vertices of a compact diameter."""

from collections import defaultdict
from copy import deepcopy
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product

from . import conic
from .compact_nine_strict import prefix
from .compact_nine_traces import trace_forms

DESCRIPTION = "research/global_formulation/compact_diameter_pair.md"
TYPES = ("D9", "E8:1")


def metric(frame):
    r = 9 if frame == "D9" else 8
    bonds = {(i-1,i) for i in range(1,r-1)}
    bonds.add((r-(3 if r == 9 else 4),r-1))
    return [[Q(int(i==j))-Q(int(tuple(sorted((i,j))) in bonds),2) for j in range(9)] for i in range(9)]


def height_gap_rows(axes,opposite_type):
    if opposite_type=="D9":
        for i,v in enumerate(axes):
            yield f"d9_wall_gap_{i}",[(1,v,v),(Q(-7,20),v,1)]
        return
    assert opposite_type=="E8:1"
    for mask in range(1,1<<len(axes)):
        if mask.bit_count()<2:
            continue
        terms=[(Q(1,16),1,1)]
        for i,v in enumerate(axes):
            if mask & (1<<i):
                terms.extend(((1,v,v),(Q(-1,2),v,1)))
        yield f"e8_wall_gap_{mask}",terms


def cell(tag, A, Ai, B, Bi, symmetric=False, endpoint_types=None):
    """Emit the full moment block and linear rows on the named pair."""
    n=len(A)
    f=list(range(2,2+n))
    g=list(range(2+n,2+2*n))
    z=[[2+2*n+n*i+j for j in range(n)] for i in range(n)]
    size=2+2*n+n*n
    rev=[0,1,*g,*f,*[z[j][i] for i in range(n) for j in range(n)]]
    assert all(rev[rev[i]]==i for i in range(size))
    coords={}
    def coord(i,j):
        key=tuple(sorted((i,j)))
        if symmetric:
            key=min(key,tuple(sorted((rev[i],rev[j]))))
        if key not in coords:
            coords[key]=tag+f"_{key[0]}_{key[1]}"
        return coords[key]
    def form(*terms):
        result=defaultdict(Q)
        for weight,i,j in terms:
            if weight:
                result[coord(i,j)]+=weight
        return {k:v for k,v in result.items() if v}
    M=[[{coord(i,j):Q(1)} for j in range(size)] for i in range(size)]
    blocks=[dict(name=tag+"_moment",entries=M)]
    equations={}
    def pos(name,*terms):
        row=form(*terms)
        if row:
            blocks.append(dict(name=tag+"_"+name,entries=[[row]]))
    def zero(name,terms):
        row=form(*terms)
        if row:
            equations[tag+"_"+name]=row
    pos("inv_distance", (1,0,1))
    # Every target diameter has cosh D >= 11. The H8 control satisfies this
    # numerical prior independently at its measured diameter.
    pos("diameter_prior",(Q(1,11),0,1),(-1,1,1))
    for i in range(n):
        pos(f"left_inside_{i}",(1,0,f[i]))
        pos(f"right_inside_{i}",(1,0,g[i]))
        for j in range(n):
            a=z[i][j]
            pos(f"cross_min_{i}_{j}",(1,0,a),(1,0,1))
            pos(f"cross_max_{i}_{j}",(1,0,0),(-1,0,a))
            pos(f"cross_chord_{i}_{j}",(1,0,a),(-1,a,a),(1,0,1),(-1,1,a))
            # z is -r (same wall), 0, or >= r/2. A shared wall has both
            # endpoint heights identically zero.
            pos(f"cross_gap_{i}_{j}",(1,a,a),(Q(-1,2),1,a))
            pos(f"left_contact_{i}_{j}",(1,f[i],a))
            pos(f"right_contact_{i}_{j}",(1,g[j],a))
    for reverse in (False,True):
        U,V,H,Hi,other=(z,f,A,Ai,Bi) if not reverse else (list(map(list,zip(*z))),g,B,Bi,Ai)
        W=g if not reverse else f
        side="left" if not reverse else "right"
        if endpoint_types is not None:
            other_type=endpoint_types[0 if reverse else 1]
            if other_type=="D9":
                diagonal=sorted(other[j][j] for j in range(n))
                assert diagonal==list(map(Q,(2,4)))+[Q(9,2),Q(9,2)]+list(map(Q,(6,8,10,12,14)))
                assert Q(7,20)**2<=Q(1,8)
            else:
                assert other_type=="E8:1" and other[-1][-1]==1
                assert all(other[-1][j]==0 and other[j][-1]==0 for j in range(n-1))
                assert all(other[j][j].denominator==1 and other[j][j]%2==0 and other[j][j]>=4
                           for j in range(n-1))
            for label,terms in height_gap_rows(V,other_type):
                pos(side+"_"+label,*terms)
        zero(side+"_energy",[(1,1,1),(-1,0,0)]+[(Hi[i][j],V[i],V[j]) for i,j in product(range(n),repeat=2)])
        for i in range(n):
            zero(side+f"_transport_{i}",[(-1,0,V[i])]+
                 [(other[j][k],U[i][j],W[k]) for j,k in product(range(n),repeat=2)])
            for k in range(i+1):
                zero(side+f"_gram_{i}_{k}",[(-H[i][k],1,1),(-1,V[i],V[k])]+
                     [(other[a][b],U[i][a],U[k][b]) for a,b in product(range(n),repeat=2)])
    return dict(blocks=blocks,equations=equations,coordinates=list(coords.values()),
                coord=coord, f=f,g=g,z=z, size=size)


def build(parent):
    meta=deepcopy(parent["metadata"])
    assert meta["threshold"]==meta["upper_dimension"]==9
    assert "strict_surviving_frame_mass" in meta["equality_labels"]
    _,_,inverses=trace_forms()
    first={k:metric(k) for k in TYPES}
    for k in TYPES:
        assert all(sum(first[k][i][a]*inverses[k][a][j] for a in range(9))==int(i==j)
                   for i,j in product(range(9),repeat=2))
    old_vars=set(parent["variables"])
    extras=[]
    blocks=[]
    equations={}
    marginals=defaultdict(lambda:defaultdict(Q))
    for l,r in combinations_with_replacement(TYPES,2):
        tag="diameter_"+l.replace(":","_")+"_"+r.replace(":","_")
        c=cell(tag,first[l],inverses[l],first[r],inverses[r],l==r,(l,r))
        extras.extend(c["coordinates"])
        blocks.extend(c["blocks"])
        equations.update(c["equations"])
        entry=c["coord"]
        for frame,hs in ((l,c["f"]),(r,c["g"])):
            s=prefix(frame)
            def add(key,i,j):
                marginals[s+key][entry(i,j)]+=Q(1,2)
            add("mass",0,0)
            for i in range(9):
                add(f"height_{i}",0,hs[i])
                for j in range(i+1):
                    add(f"square_{j}_{i}",hs[i],hs[j])
            # E = 1-r^2 on either endpoint of each diameter pair.
            add("energy",0,0)
            marginals[s+"energy"][entry(1,1)]-=Q(1,2)
    assert set(marginals)<=old_vars and len(set(extras))==len(extras) and old_vars.isdisjoint(extras)
    for name,row in marginals.items():
        equations["diameter_marginal_"+name]={**row,name:Q(-1)}
    assert len(blocks)==len({b["name"] for b in blocks})
    assert not set(meta["equality_labels"]) & equations.keys()
    assert not {b["name"] for b in parent["blocks"]} & {b["name"] for b in blocks}
    meta["equality_labels"].extend(equations)
    meta["moment_coordinates"]["marked_vertex"].extend([[[k],k] for k in extras])
    meta["actual_polytope_lift"]=DESCRIPTION
    meta["uniform_strengthening_level"]+=1
    model=conic.model([*parent["variables"],*extras],[*parent["blocks"],*blocks],
                      [*parent["equations"],*equations.values()],meta)
    return model,dict(added_variables=len(extras),added_equations=len(equations),
                      added_scalar_rows=len(blocks)-3,joint_moment_orders=[101]*3,
                      unordered_pair_types=[list(p) for p in combinations_with_replacement(TYPES,2)],
                      ordered_pair_types=[list(p) for p in product(TYPES,repeat=2)])


def controls(fixture):
    F,_,dot,walls,gram,vertices,rays,norms,_=fixture.example()
    a,b=32,33
    assert norms[a]==norms[b] and norms[a].sign()>0
    s=-dot(rays[a],rays[b])/norms[a]
    assert (s-11).sign()>0
    r=F(1)/s
    for i in range(len(rays)):
        for j in range(i):
            cosine=-dot(rays[i],rays[j])
            assert (s*s*norms[i]*norms[j]-cosine*cosine).sign()>=0
    # Denote the positive square root of k by h. All stored values here
    # belong to Q(sqrt(5)) + h Q(sqrt(5)); no square-root rounding occurs.
    k=F(1)/(2*norms[a])
    def multiply(x,y):
        return x[0]*y[0]+k*x[1]*y[1], x[0]*y[1]+x[1]*y[0]
    def sign(x):
        u,v=x
        if not u.sign(): return v.sign()
        if not v.sign() or u.sign()==v.sign(): return u.sign()
        return u.sign()*(u*u-k*v*v).sign()
    def local(p,q):
        S,T=vertices[p],vertices[q]
        def old(S):
            assert all(gram[i][j].b==0 for i in S for j in S)
            A=[[gram[i][j].a/2 for j in S] for i in S]
            return A,fixture.inverse(A,Q)
        A,Ai=old(S)
        B,Bi=old(T)
        c=cell("h8_pair",A,Ai,B,Bi)
        N=c["size"]
        values=[(F(1),F(0)),(r,F(0))]
        for v,indices in ((q,S),(p,T)):
            values.extend((F(0),-r*dot(rays[v],walls[i])) for i in indices)
        values.extend((-r*gram[i][j]/2,F(0)) for i in S for j in T)
        assert len(values)==N
        evaluated={c["coord"](i,j):multiply(values[i],values[j]) for i in range(N) for j in range(i+1)}
        def evaluate(row):
            return tuple(sum((evaluated[s][j]*v for s,v in row.items()),F(0)) for j in (0,1))
        assert all(not sign(evaluate(row)) for row in c["equations"].values())
        positive=0
        for block in c["blocks"][1:]:
            score=sign(evaluate(block["entries"][0][0]))
            assert score>=0,block["name"]
            positive+=score>0
        for i,j in product(range(N),repeat=2):
            assert evaluate(c["blocks"][0]["entries"][i][j])==multiply(values[i],values[j])
        # Seven shared walls, distinct orthogonal walls and a disjoint
        # pair exercise all three alternatives of the signed cross Gram.
        cross=[values[t][0] for row in c["z"] for t in row]
        assert sum(z==-r for z in cross)==7 and any(z==0 for z in cross) and any((z-r).sign()>0 for z in cross)
        # Each H8 endpoint has one nonzero remote height. Its measured
        # height satisfies both proposed numerical comparisons, so the
        # actual example tests both row templates without assuming a D9
        # or an E8+A1 incidence type in this eight-dimensional chamber.
        gap_count=0
        for hs in (c["f"],c["g"]):
            assert sum(sign(values[i])>0 for i in hs)==1
            for t in TYPES:
                for _,terms in height_gap_rows(hs,t):
                    w=tuple(sum((multiply(values[i],values[j])[a]*co for co,i,j in terms),F(0)) for a in (0,1))
                    assert sign(w)>=0
                    gap_count+=1
        return dict(identities=len(c["equations"]), scalar_rows=len(c["blocks"])-1,strict_scalar_rows=positive,
                    moment_order=N, rank_one_entries_checked=N*N,
                    shared_cross_entries=sum(z==-r for z in cross), endpoint_indices=[p,q],
                    measured_discrete_height_gap_rows=gap_count)
    return dict(ordered_actual_pairs=[local(a,b),local(b,a)],diameter_cosine=s.encoded(),
                all_vertex_pairs=len(rays)*(len(rays)-1)//2)
