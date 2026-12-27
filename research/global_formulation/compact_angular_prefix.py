"""Price all compatible lists by discarding only segments with a proved lower price."""
from . import compact_angular_half as base
from .compact_angular_half import (Q,HALF,GRID,O,Z,order,build,edges,compatible,tests,transformations,
                                  DOT,am,sh,Counter,defaultdict,lru_cache)
from itertools import combinations
DESCRIPTION="research/global_formulation/compact_angular_prefix.md"
NAMES=("turn","speed","half")
END=GRID//2


def floor(x):
    return x*GRID//1


@lru_cache(None)
def charge(x):
    return base.charge(Q(x,GRID))


def ranking(A):
    return min(END,min(floor(t) for v in A.parts for t,_ in v.forced))


def construct(n,pieces):
    items,_=build(n,pieces)
    can,block,bond,hist=edges(n,pieces)
    # A larger index has a smaller guaranteed price and will be visited first.
    priority=sorted(range(len(items)),key=lambda i:(ranking(items[i]),i),reverse=True)
    rank={j:i for i,j in enumerate(priority)}
    upper=[]
    forbid=[]
    need=[]
    for i,a in enumerate(priority):
        def reindex(mask,maximum):
            return sum(1<<j for j,c in enumerate(priority[:maximum+1]) if mask[max(a,c)]>>min(a,c)&1)
        upper.append(reindex(can,i))
        forbid.append(reindex(block,i))
        need.append(reindex(bond,i))
    return tuple(items[j] for j in priority),upper,forbid,need,rank,hist


def oracle(n,pieces,depth,measures):
    items,can,block,bond,mapping,hist=construct(n,pieces)
    cuts=[ranking(a) for a in items]
    assert cuts==sorted(cuts,reverse=True)
    roots=[floor(1/(1+4*a.G)) for a in items]
    def split(A):
        lo=[floor(u) for a in A.parts for u,c in a.forced if c]
        flex=[floor(u) for a in A.parts for u,c in a.forced if not c]
        alt=[0]*len(flex)+[floor(m) for m in A.touched]+[floor(A.outside)]*(n-A.r)
        assert len(alt)+len(lo)==n
        return lo,flex,alt
    segments=[split(a) for a in items]
    def envelope(S):
        mandatory=[]
        options=[]
        extra=[0]*n
        for u,i in enumerate(S):
            v=0
            for j,h in enumerate(S):
                if j!=u and bond[max(i,h)]>>min(i,h)&1:
                    v=max(v,roots[h])
            L,A,F=segments[i]
            forced=[max(v,x) for x in L]
            mandatory.extend(forced)
            options.extend(max(v,x) for x in A)
            for j,m in enumerate(sorted(F+forced)):
                if extra[j]<m:
                    extra[j]=m
        assert len(mandatory)<=n
        def ordered(t):
            row=sorted(mandatory+sorted(options+[t]*n)[:n-len(mandatory)])
            return tuple(max(u,w) for u,w in zip(extra,row,strict=True))
        return ordered
    def fee(E):
        return tuple(map(sum,zip(*(charge(x) for x in E),strict=True)))
    visits=Counter()
    stops=Counter()
    cost=[10**20]*len(NAMES)
    proof=[None]*len(NAMES)
    def save(S,t,E):
        for j,v in enumerate(fee(E)):
            if v<cost[j]:
                cost[j]=v
                proof[j]=dict(price=Q(v,GRID),records=tuple(orig[i] for i in S),rest=Q(t,GRID),
                              ordered=[Q(x,GRID) for x in E])
    orig={i:j for j,i in mapping.items()}
    controls=Counter()
    paths=[(tuple(sorted((mapping[i] for i in S),reverse=True)),U) for S,U in measures]
    def track(selected,S,E):
        for A,V in selected:
            assert A[:len(S)]==S
            assert all((v-Q(t,GRID)).sign()>=0 for t,v in zip(E,V,strict=True))
            controls["comparisons"]+=1
    def walk(S,room,mask,selected):
        visits[len(S)]+=1
        f=envelope(S)
        ready=f(END)
        save(S,END,ready)
        if selected:
            done=[a for a in selected if len(a[0])==len(S)]
            controls["checked"]+=len(done)
            track(done,S,ready)
            selected=[a for a in selected if len(a[0])>len(S)]
            assert all((mask>>A[len(S)])&1 for A,V in selected)
        if not mask or room==0:
            assert not selected
            return
        t=cuts[mask.bit_length()-1]
        E=f(t)
        if selected:
            track(selected,S,E)
        if depth<=len(S) or all(a>=b for a,b in zip(fee(E),cost,strict=True)):
            if depth<=len(S):
                save(S,t,E)
            stops[len(S)]+=1
            controls["checked"]+=len(selected)
            return
        while mask:
            i=mask.bit_length()-1
            if items[i].marks<=room:
                W=mask&can[i]
                for j in S:
                    if block[j]>>i&1:
                        W&=~(block[j]&block[i])
                walk(S+(i,),room-items[i].marks,W,[a for a in selected if a[0][len(S)]==i] if selected else ())
            mask-=1<<i
    walk((),n,2**len(items)-1,paths)
    assert controls["checked"]==len(paths)
    for S,V in measures:
        for j,w in enumerate(NAMES):
            assert proof[j]["price"]<=n
    print("Prefix check",n,"tallies",dict(visits),"stopped",dict(stops),"bounds",[x/GRID for x in cost],flush=True)
    return dict(n=n,records=len(items),pieces=pieces,depth=depth,visits=dict(visits),pair_codes=hist,
             stops=dict(stops),prices=dict(zip(NAMES,proof,strict=True)),measures=dict(controls))


def control(fixture,pieces):
    """Compare all measured short groups, their pair products and sorted lists."""
    from functools import cmp_to_key
    F,_,dot,walls,G,V,P,d,actual=fixture.example()
    def label(t):
        if t==1:
            return 3
        if t*t==2:
            return 4
        if (t-2).sign()>0:
            return 0
        assert t*t==1+t and (t-1).sign()>0
        return 5
    items=build(8,pieces)[0]
    can,block,bond,hist=edges(8,pieces)
    def fits(part,obs):
        T,base=part.label
        if T!=obs[0]:
            return False
        nodes,inside=obs[1:]
        if len(nodes)!=len(base):
            return False
        for s in transformations(T):
            if not all(s[i] in nodes and nodes[s[i]][0]==m for i,m in base):
                continue
            if len(base)==1 and base[0][1]==DOT:
                u=nodes[s[base[0][0]]][1]
                if (u-part.lo).sign()<0 or (part.hi-u).sign()<0:
                    continue
            ok=True
            j=0
            for i in range(T[1]):
                if part.possible>>i&1:
                    v,f=part.forced[j]
                    j+=1
                    if s[i] in inside:
                        if (inside[s[i]]-v).sign()<0:
                            ok=False
                    elif f:
                        ok=False
                elif s[i] in inside:
                    ok=False
            if ok:
                return True
        return False
    def valid(parts,target):
        if not parts:
            return not target
        return any(fits(parts[0],x) and valid(parts[1:],target[:j]+target[j+1:])
                   for j,x in enumerate(target))
    summary=Counter()
    visits=Counter()
    samples=[]
    for p,I in enumerate(V):
        groups=defaultdict(dict)
        U={}
        for i in I:
            J=set(I)-{i}
            q,=(r for r,K in enumerate(V) if J<set(K) and r!=p)
            h,=set(V[q])-J
            a=dot(P[p],P[q])
            U[i]=1-d[p]*d[q]/(a*a)
            groups[h][i]=U[i]
        codes={}
        for h,marks in groups.items():
            if all((x-HALF).sign()>=0 for x in marks.values()):
                continue
            target=[]
            for T,L in am.match_components(I,G,sh.ex.components(8)):
                nodes={j:(label(-G[h][i]),-G[h][i]/2) for j,i in enumerate(L) if G[h][i].sign()}
                inside={j:marks[i] for j,i in enumerate(L) if i in marks}
                if nodes:
                    target.append((T,nodes,inside))
                else:
                    assert not inside
            g=dot(P[p],walls[h])*dot(P[p],walls[h])/(2*d[p])
            choices=[j for j,A in enumerate(items) if len(A.parts)==len(target)
                     and (g-A.g).sign()>=0 and (g-A.G).sign()<=0 and valid(A.parts,target)]
            assert choices,(p,h,target)
            codes[h]=min(choices)
            summary["groups"]+=1
            summary["marks"]+=len(marks)
        for h,k in combinations(codes,2):
            A,B=(items[codes[t]] for t in (h,k))
            bits=compatible(8,A,B,tests(A),tests(B))
            m=2 if G[h][k]==0 else label(-G[h][k])
            assert m and bits>>m&1
            summary["links"]+=1
        S=tuple(sorted(codes.values(),reverse=True))
        for j,i in enumerate(S):
            assert all(can[k]>>i&1 for k in S[:j])
            assert not any((block[b]>>a&1) and (block[b]>>i&1) and (block[a]>>i&1)
                           for b,a in combinations(S[:j],2))
        visits[S]+=1
        E=order.envelope(8,HALF,items,bond,S)
        values=sorted(U.values(),key=cmp_to_key(lambda a,b:(a-b).sign()))
        assert all((a-b).sign()>=0 for a,b in zip(values,E,strict=True))
        summary["directions"]+=len(E)
        samples.append((S,values))
    assert summary["directions"]==328
    print("Measured short groups",dict(summary),flush=True)
    return dict(summary=dict(summary),patterns=sorted(visits.items())),samples
