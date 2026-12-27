"""Coxeter sign conditions and the actual opposite of each singleton wall of a diameter frame."""

from collections import defaultdict
from copy import deepcopy
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product

from . import compact_diameter_pair as pair,conic
from .compact_nine_traces import trace_forms

DESCRIPTION="research/global_formulation/compact_diameter_secondary.md"


def external_height_gaps(tag,heights,scale,coord):
    """All subset sums, allowing at most one exceptional singleton mate."""
    out=[]
    a=Q(5,4)
    for mask in range(1,1<<len(heights)):
        if mask.bit_count()<2:
            continue
        terms=[{coord(scale,scale):a*a/4}]
        for i,h in enumerate(heights):
            if mask&(1<<i):
                terms.extend(({coord(h,h):Q(1)},{coord(h,scale):-a}))
        out.append(dict(name=tag+"_"+str(mask),entries=[[conic.plus(*terms)]]))
    return out


def primary_contacts(tag,A,B,c):
    n=len(A)
    def at(i,j):
        return {c["coord"](i,j):Q(1)}
    rows=[]
    for left,H,Z in (("l",A,c["z"]),("r",B,list(map(list,zip(*c["z"]))))):
        for i in range(n):
            for k in range(i):
                for j in range(n):
                    form=conic.plus(at(Z[i][j],Z[k][j]),conic.times(-H[i][k],at(1,1)))
                    rows.append(dict(name=tag+f"_sign_{left}_{i}_{k}_{j}",entries=[[form]]))
    return rows


def secondary(tag,A,c):
    n=len(A)
    o=lambda i:"o"+str(i)
    one,r=o(0),o(1)
    f=[o(i) for i in c["f"]]
    g=o(c["g"][-1])
    z=[[o(j) for j in row] for row in c["z"]]
    t,h,w,V,K,J="t","h","w","v","k","hg"
    P=["p"+str(i) for i in range(n)]
    F=["f"+str(i) for i in range(n)]
    ZH=["hz"+str(i) for i in range(n)]
    FH=["hf"+str(i) for i in range(n)]
    names={}
    def coord(a,b):
        if a.startswith("o") and b.startswith("o"):
            return c["coord"](int(a[1:]),int(b[1:]))
        ab=tuple(sorted((a,b)))
        if ab not in names:names[ab]=tag+"_m_"+"_".join(ab)
        return names[ab]
    def form(*terms):
        values=defaultdict(Q)
        for s,a,b in terms:values[coord(a,b)]+=s
        return {name:v for name,v in values.items() if v}
    eq,blocks,principals={},[],{}
    def equal(label,*terms):
        eq[tag+"_"+label]=form(*terms)
    def positive(label,*terms):
        row=form(*terms)
        if row:blocks.append(dict(name=tag+"_"+label,entries=[[row]]))
    def psd(label,symbols):
        name=tag+"_"+label
        principals[name]=symbols
        blocks.append(dict(name=name,entries=[[form((1,a,b)) for b in symbols] for a in symbols]))
    # T,H,W are actual edge functions; V=rH, K=H cosh d(p,q')/s, J=Hg.
    equal("edge_circle",(1,t,t),(1,h,h),(-1,one,one))
    equal("half_angle",(1,one,t),(-1,one,w),(-1,w,h))
    equal("scaled_inverse",(1,one,V),(-1,r,h))
    equal("scaled_distance",(1,one,K),(-1,one,one),(1,t,g))
    equal("scaled_old_height",(1,one,J),(-1,h,g))
    equal("secondary_norm",(1,K,K),(-1,t,t),(2,t,g),(-1,g,g),(-1,h,h),(1,J,J))
    for key in (t,h,w,V,K,J):
        positive(key+"_lo",(1,one,key))
        positive(key+"_hi",(1,one,one),(-1,one,key))
        positive(key+"_chord",(1,one,key),(-1,key,key))
    positive("remote_inside",(1,one,t),(-1,one,g))
    positive("diameter",(1,one,h),(-1,one,K))
    positive("unit_distance",(1,one,K),(-1,one,V))
    psd("all_secondary_normals",[one,V,*P])
    products=[]
    for i in range(n):
        a,b,p,U,zh,fh=f[i],z[i][-1],P[i],F[i],ZH[i],FH[i]
        eqs=[
            ("new_normal",[(1,one,p),(-1,t,a),(1,one,b)]),
            ("new_height",[(1,one,U),(-1,one,a),(1,t,b)]),
            ("old_normal_scaled",[(1,one,zh),(-1,h,b)]),
            ("old_height_scaled",[(1,one,fh),(-1,h,a)]),
            ("lorentz_norm",[(1,p,p),(-1,U,U),(-1,zh,zh),(1,fh,fh)])]
        for name,terms in eqs:equal(f"{name}_{i}",*terms)
        psd("transport_"+str(i),[one,r,a,g,b,t,h,w,V,K,J,p,U,zh,fh])
        positive(f"normal_min_{i}",(1,one,p),(1,one,V))
        positive(f"normal_max_{i}",(1,one,h),(-1,one,p))
        positive(f"normal_chord_{i}",(1,p,h),(-1,p,p),(1,V,h),(-1,V,p))
        positive(f"angle_gap_{i}",(1,p,p),(Q(-1,2),V,p))
        positive(f"inside_min_{i}",(1,one,U))
        positive(f"inside_max_{i}",(1,one,K),(-1,one,U))
        positive(f"nonshared_left_{i}",(1,U,p))
        positive(f"nonshared_right_{i}",(1,t,p),(-1,g,p))
        positive(f"opposed_contact_{i}",(1,b,p),(1,r,r))
        products.append((1,b,p))
        for axis in range(n-1):
            d=z[i][axis]
            psd(f"remote_orthogonal_gram_{i}_{axis}",[one,p,d])
            positive(f"remote_orthogonal_{i}_{axis}",(1,p,d))
        for k in range(i):
            positive(f"old_pair_{i}_{k}",(1,p,P[k]),(-A[i][k],V,V))
    # Only the two distinct facet normals e and e' can have a negative
    # product Z_is * P_i; at either of those rows it is exactly -r^2.
    for mask in range(1,1<<n):
        if mask.bit_count()>2:
            positive(f"two_exceptions_{mask}",(2,r,r),*[p for i,p in enumerate(products) if mask&(1<<i)])
    marginals={"T_A1_0":form((1,one,t)), "W_A1_0":form((1,one,w)),
               "Y_A1_0":form((Q(1,2),one,one),(Q(-1,2),one,h)),
               "time_product_A1_0_0":form((1,t,t)),
               "angle_third_A1_0":form((Q(1,4),one,t),(Q(-1,4),t,h))}
    return dict(variables=list(names.values()),symbol_products=names,principal_symbols=principals,blocks=blocks,equations=eq,coord=coord,
                marginals=marginals,raw=(one,r,f,g,z,t,h,w,V,K,J,P,F,ZH,FH))


def build(parent):
    meta=deepcopy(parent["metadata"])
    assert meta["threshold"]==meta["upper_dimension"]==9 and "diameter_mean_squared_cosh" in meta["equality_labels"]
    old_blocks={b["name"] for b in parent["blocks"]}
    _,_,inv=trace_forms()
    vars_,blocks,eq=[],[],{}
    totals=defaultdict(dict)
    for l,r in combinations_with_replacement(pair.TYPES,2):
        base="diameter_"+l.replace(":","_")+"_"+r.replace(":","_")
        assert base+"_moment" in old_blocks
        A,B=pair.metric(l),pair.metric(r)
        c=pair.cell(base,A,inv[l],B,inv[r],l==r,(l,r))
        tag="secondary_"+l.replace(":","_")+"_"+r.replace(":","_")
        blocks.extend(primary_contacts(tag,A,B,c))
        if r=="E8:1":
            s=secondary(tag,A,c)
            # Both q and its singleton mate q' have the same whole E8
            # normal basis. The two scales are r and V=rH respectively.
            blocks.extend(external_height_gaps(tag+"_e8_floor_at_vertex",c["f"],1,c["coord"]))
            extra=external_height_gaps(tag+"_e8_floor_at_neighbor",s["raw"][12],s["raw"][8],s["coord"])
            present=set(s["variables"])
            assert all(k in present for bl in extra for k in bl["entries"][0][0])
            blocks.extend(extra)
            vars_.extend(s["variables"])
            blocks.extend(s["blocks"])
            eq.update(s["equations"])
            # Equal types use the exchange-invariant observation; either
            # endpoint has this law. An E8 endpoint of a mixed pair is
            # selected with probability 1/2 by the parent orientation.
            weight=Q(1) if l==r else Q(1,2)
            for k,v in s["marginals"].items():totals[k]=conic.plus(totals[k],conic.times(weight,v))
    for k,row in totals.items():eq["secondary_singleton_marginal_"+k]=conic.plus(row,{k:Q(-1)})
    assert len(set(vars_))==len(vars_) and not set(vars_) & set(parent["variables"])
    meta["actual_polytope_lift"]=DESCRIPTION
    meta["uniform_strengthening_level"]+=1
    meta["equality_labels"].extend(eq)
    meta["moment_coordinates"]["marked_vertex"].extend([[[k],k] for k in vars_])
    return conic.model([*parent["variables"],*vars_],[*parent["blocks"],*blocks],
                       [*parent["equations"],*eq.values()],meta),dict(added_variables=len(vars_),
                       added_equations=len(eq),added_cones=len(blocks),
                       new_psd_blocks=sum(len(b["entries"])>1 for b in blocks))


def controls(fixture):
    field,_,dot,walls,gram,vertices,rays,norms,_=fixture.example()
    out=[]
    for p in (32,33):
        # Vertices 11,12 differ only by mutually disjoint walls 9,10;
        # both walls are perpendicular to all seven retained normals.
        a,b=11,12
        def score(i):
            v=dot(rays[p],rays[i])
            return v*v/norms[i]
        cmp=(score(a)-score(b)).sign()
        assert cmp!=0
        q,neighbor=(a,b) if cmp>0 else (b,a)
        S=vertices[p]
        shared=sorted(set(vertices[q])&set(vertices[neighbor]))
        e,=set(vertices[q])-set(shared)
        opposite,=set(vertices[neighbor])-set(shared)
        assert len(shared)==7 and {e,opposite}=={9,10}
        assert all(gram[e][j]==gram[opposite][j]==0 for j in shared)
        Bidx=[*shared,e]
        gamma=-gram[e][opposite]/2
        H=field(1)/gamma
        qmix=-dot(rays[q],rays[neighbor])
        assert qmix*qmix==gamma*gamma*norms[q]*norms[neighbor]
        A=[[gram[i][j].a/2 for j in S] for i in S]
        assert all(gram[i][j].b==0 for i in S for j in S)
        n=len(S)
        c=dict(f=list(range(2,2+n)),g=list(range(2+n,2+2*n)),
               z=[[2+2*n+i*n+j for j in range(n)] for i in range(n)],
               coord=lambda i,j:f"old_{min(i,j)}_{max(i,j)}")
        data=secondary("control",A,c)
        one,r,fa,g,z,t,h,w,V,K,J,P,F,ZH,FH=data["raw"]
        scales=[norms[p]/2,norms[q]/2]
        # Exact arithmetic in Q(sqrt(5))[sqrt(norm_p/2),sqrt(norm_q/2)].
        def number(v=0,mask=0):
            return tuple(v if j==mask else field(0) for j in range(4))
        def add(x,y):return tuple(a+b for a,b in zip(x,y))
        def scale(x,v):return tuple(a*v for a in x)
        def sub(x,y):return add(x,scale(y,-1))
        def mult(x,y):
            ans=[field(0)]*4
            for i,a in enumerate(x):
                if not a.sign():continue
                for j,b in enumerate(y):
                    if b.sign():
                        u=a*b
                        for bit,s in enumerate(scales):
                            if i&j&(1<<bit):u=u*s
                        ans[i^j]=ans[i^j]+u
            return tuple(ans)
        def sign(x,depth=2):
            if not depth:return x[0].sign()
            half=1<<(depth-1)
            a,b=x[:half],x[half:]
            sa,sb=sign(a,depth-1),sign(b,depth-1)
            if not sa:return sb
            if not sb or sa==sb:return sa
            def square(v):
                pad=tuple(v)+(field(0),)*(4-len(v))
                return mult(pad,pad)[:half]
            return sa*sign(sub(square(a),scale(square(b),scales[depth-1])),depth-1)
        weight=-dot(rays[p],rays[q])
        axes={one:number(field(1)),r:number(field(2)/weight,3),h:number(H)}
        for i,v in enumerate(S):
            axes[fa[i]]=number(-dot(rays[q],walls[v])/weight,1)
        for j,v in enumerate(Bidx):
            axes["o"+str(c["g"][j])]=number(-dot(rays[p],walls[v])/weight,2)
            for i,k0 in enumerate(S):
                axes[z[i][j]]=scale(axes[r],-gram[k0][v]/2)
        axes[t]=number(-H*dot(rays[q],walls[opposite])/norms[q],2)
        axes[w]=scale(axes[t],field(1)/(1+H))
        axes[V]=scale(axes[r],H)
        axes[K]=sub(axes[one],mult(axes[t],axes[g]))
        axes[J]=scale(axes[g],H)
        nextweight=-dot(rays[p],rays[neighbor])
        assert sign(sub(mult(axes[K],axes[K]),scale(mult(axes[V],axes[V]),
                    nextweight*nextweight/(norms[p]*norms[neighbor]))))==0
        for i,k0 in enumerate(S):
            axes[P[i]]=scale(axes[V],-gram[k0][opposite]/2)
            axes[F[i]]=sub(axes[fa[i]],mult(axes[t],axes[z[i][-1]]))
            axes[ZH[i]]=scale(axes[z[i][-1]],H)
            axes[FH[i]]=scale(axes[fa[i]],H)
            v=dot(rays[neighbor],walls[k0])
            assert sign(sub(mult(axes[F[i]],axes[F[i]]),scale(mult(axes[V],axes[V]),v*v/(2*norms[neighbor]))))==0
        vals={name:mult(axes[x],axes[y]) for (x,y),name in data["symbol_products"].items()}
        old=[k for k in axes if k.startswith("o")]
        for x in old:
            for y in old:
                vals[c["coord"](int(x[1:]),int(y[1:]))]=mult(axes[x],axes[y])
        def val(form):
            ans=number(field(0))
            for key,v in form.items():ans=add(ans,scale(vals[key],v))
            return ans
        for key,row in data["equations"].items():assert sign(val(row))==0,key
        counts=[0,0]
        for block in data["blocks"]:
            mat=block["entries"]
            if len(mat)==1:
                assert sign(val(mat[0][0]))>=0,block["name"]
                counts[0]+=1
            else:
                # Every entry in each generated principal matrix is
                # the prescribed product of its two represented symbols.
                symbols=data["principal_symbols"][block["name"]]
                for i,row in enumerate(mat):
                    for j,form in enumerate(row):
                        assert sign(sub(val(form),mult(axes[symbols[i]],axes[symbols[j]])))==0
                counts[1]+=1
        primary=0
        for idx,Z in ((S,z),(Bidx,list(map(list,zip(*z))))):
            for i in range(n):
                for k0 in range(i):
                    for j in range(n):
                        v=mult(axes[Z[i][j]],axes[Z[k0][j]])
                        assert sign(sub(v,scale(mult(axes[r],axes[r]),gram[idx[i]][idx[k0]]/2)))>=0
                        primary+=1
        # Only the anchor p is E8 in this control: S has the simply laced
        # tree with arms 1,2,4. No E8 assumption is made at vertex 11 or 12.
        bonds={i:[j for j in S if i!=j and gram[i][j]!=0] for i in S}
        hub,=[i for i in S if len(bonds[i])==3]
        lengths=[]
        for first in bonds[hub]:
            u,v=hub,first
            length=1
            while len(bonds[v])==2:
                h0,=[j for j in bonds[v] if j!=u]
                u,v=v,h0
                length+=1
            lengths.append(length)
        assert sorted(lengths)==[1,2,4] and all(gram[i][j]==-1 for i in S for j in bonds[i])
        oldremote=["o"+str(i) for i in c["g"]]
        nonzero=sum(sign(axes[j])>0 for j in oldremote)
        assert 0<nonzero<len(oldremote)
        for j in oldremote:
            assert sign(sub(mult(axes[j],axes[j]),scale(mult(axes[r],axes[j]),Q(5,4))))>=0
        remote=sub(axes[t],axes[g])
        assert sign(sub(mult(remote,remote),scale(mult(axes[V],remote),Q(5,4))))>=0
        gap_rows=external_height_gaps("h8_measured_e8",oldremote,r,
            lambda i,j:c["coord"](int(i[1:]),int(j[1:])))
        assert all(sign(val(bl["entries"][0][0]))>=0 for bl in gap_rows)
        out.append(dict(old_endpoint=p,singleton_vertex=q,secondary_vertex=neighbor,
                        singleton_wall=e,actual_opposite=opposite,edge_cosh=gamma.encoded(),
                        actual_anchor_distance_decreases=True,scalar_rows=counts[0],
                        rank_one_blocks=counts[1],equalities=len(data["equations"]),primary_sign_comparisons=primary,
                        full_e8_anchor=sorted(lengths),measured_positive_remote_heights=nonzero,
                        external_e8_gap_rows=len(gap_rows),actual_secondary_wall_height_verified=True))
    return out
