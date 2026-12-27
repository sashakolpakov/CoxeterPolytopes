"""Pointwise comparisons in increasing order of full squared edge speeds."""
from itertools import combinations
from functools import lru_cache
from fractions import Fraction as Q
from collections import Counter,defaultdict
from . import compact_angular_separation as sep,conic
from .compact_angular_low import O,Z,LOW,HIGH,GRID,lower,am,sh,perms

DESCRIPTION="research/global_formulation/compact_angular_order.md"


def sign(f,x,k):
    """Sign of k/GRID - f(x) by squaring with checked signs."""
    assert 0<=k<=GRID and 0<=x<=1
    if f=="turn":
        return k*k-GRID*GRID*x
    if f=="speed":
        return k-GRID*x
    assert f=="half"
    return (GRID+k)**2*(1-x)-(GRID-k)**2


def check_clips():
    audit={}
    for f in ("turn","speed","half"):
        for x in (LOW,HIGH,Q(9,20),Q(1,2),O):
            k=lower(f,x)
            assert sign(f,x,k)<=0 and sign(f,x,min(GRID,k+1))>=0
            audit[f+"_"+str(x)]=min(GRID,k+1)
    return audit


def lists(n,items,can,bond):
    """Admissible multisets of short groups, including all repetitions."""
    def extend(S,budget):
        yield S
        for j in range(S[-1]+1 if S else len(items)):
            if items[j].marks>budget:
                continue
            if any(not (can[i]>>j&1) for i in S):
                continue
            neighbors=[i for i in S if bond[i]>>j&1]
            if any(bond[i]>>k&1 for i,k in combinations(neighbors,2)):
                continue
            yield from extend(S+(j,),budget-items[j].marks)
    return extend((),n)


def envelope(n,t,items,bond,S):
    """Each sorted list is compared to the same n sorted values."""
    mandatory=[]
    optional=[t]*n
    estimates=[]
    for u,i in enumerate(S):
        A=items[i]
        r=Z
        for v,j in enumerate(S):
            if u!=v and bond[max(i,j)]>>min(i,j)&1:
                # sqrt(g_i g_j) >= 1/2. Every marked drop is at most 1+g_i.
                r=max(r,1/(1+4*items[j].G))
        part=list(A.touched)+[A.outside]*(n-A.r)
        for slot in A.parts:
            for b,forced in slot.forced:
                a=max(r,b)
                if forced:
                    mandatory.append(a)
                    part.append(a)
                else:
                    optional.append(a)
                    part.append(Z)
        assert len(part)==n
        estimates.append(sorted(part))
    assert len(mandatory)<=n
    estimates.append(sorted(mandatory+sorted(optional)[:n-len(mandatory)]))
    return tuple(max(x) for x in zip(*estimates,strict=True))


def prices(n,t,items,can,bond):
    values={}
    for f in ("turn","speed","half"):
        for x in (t,Q(4,9),Q(1,2),Q(9,16),Q(2,3),Q(3,4),O):
            values[f,x]=(10**20,None)
    counts=Counter()
    costs=Counter()
    intervals=Counter()
    rows={}
    @lru_cache(None)
    def cost(f,x):
        v=lower(f,x)
        assert sign(f,x,v)<=0
        return v
    for S in lists(n,items,can,bond):
        E=envelope(n,t,items,bond,S)
        counts[len(S)]+=1
        i=sum(x<t for x in E)
        costs[i]+=1
        for key in values:
            f,x=key
            y=sum(cost(f,min(x,b)) for b in E)
            if y<values[key][0]:
                values[key]=(y,S)
                rows[key]=E
        for y in (Q(1,4),LOW,HIGH):
            intervals[str(y)]=max(intervals[str(y)],sum(x<y for x in E))
    bound=[dict(f=f,clip=x,lower=Q(z,GRID),example=S,vector=rows[f,x])
           for (f,x),(z,S) in values.items()]
    print("Sorted speeds",n,t,dict(counts),dict(intervals),flush=True)
    for f in ("turn","speed","half"):
        print(f,*(str(p['clip'])+"="+str(round(float(p['lower']),7)) for p in bound if p["f"]==f),
              "at",values[f,O][1],flush=True)
    return dict(n=n,threshold=t,profiles=len(items),sizes=dict(counts),deficits=dict(costs),maximum=dict(intervals),
                prices=bound)


def verify(rep):
    n=rep["n"]
    t=Q(rep["threshold"])
    assert n in (9,10) and t in (LOW,HIGH)
    items,k=sep.build(n,t,rep["pieces"])
    assert k==rep["stops"]
    can,bond,summary=sep.graph(n,items,t)
    assert conic.plain(summary)==rep["graph"]
    stored=rep["records"]
    assert len(items)==len(stored)
    for i,A in enumerate(items):
        assert conic.plain(A)==stored[i]["group"]
        assert can[i]==stored[i]["neighbors"] and bond[i]==stored[i]["required"]
    result=prices(n,t,items,can,bond)
    assert max(result["sizes"])==rep["tests"][0]["max_cost"]
    return result


def control(fixture):
    from functools import cmp_to_key
    F,_,dot,walls,G,V,P,d,actual=fixture.example()
    def label(x):
        if x==0:
            return 2
        if x==1:
            return 3
        if x*x==2:
            return 4
        if (x-2).sign()>0:
            return 0
        assert x*x==1+x and (x-1).sign()>0
        return 5
    def fits(part,obs):
        T,i,m=part.label
        if T!=obs[0] or m!=obs[2]:
            return False
        h=obs[1]
        contact=obs[3]
        for s in perms(T):
            if s[i]!=h:
                continue
            if m==0 and ((contact-part.lo).sign()<0 or (contact-part.hi).sign()>0):
                continue
            marks=obs[4]
            w=sum(1<<j for j,a in enumerate(s) if a in marks)
            if part.mask & ~w or w & ~part.possible:
                continue
            ids=(j for j in range(T[1]) if part.possible>>j&1)
            for j,(b,fixed) in zip(ids,part.forced,strict=True):
                if s[j] in marks:
                    assert (marks[s[j]]-b).sign()>=0
                else:
                    assert not fixed
            return True
        return False
    def match(A,observations):
        if not A:
            return not observations
        return any(fits(A[0],obs) and match(A[1:],observations[:i]+observations[i+1:])
                   for i,obs in enumerate(observations))
    checked=[]
    for t in (LOW,HIGH):
        items,_=sep.build(8,t,4)
        can,bond,_=sep.graph(8,items,t)
        stored=set(lists(8,items,can,bond))
        totals=prices(8,t,items,can,bond)
        count=Counter()
        grouped=Counter()
        for p,I in enumerate(V):
            pieces=am.match_components(I,G,sh.ex.components(8))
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
                if all((u-t).sign()>=0 for u in marks.values()):
                    continue
                connections=[]
                for T,L in pieces:
                    nodes=[(j,label(-G[h][i])) for j,i in enumerate(L) if G[h][i].sign()]
                    inside={j:marks[i] for j,i in enumerate(L) if i in marks}
                    if not nodes:
                        assert not inside
                        continue
                    # The stored chamber has no two-contact component at these thresholds.
                    (j,m),=nodes
                    connections.append((T,j,m,-G[h][L[j]]/2,inside))
                g=dot(P[p],walls[h])*dot(P[p],walls[h])/(2*d[p])
                options=[j for j,A in enumerate(items)
                         if len(A.parts)==len(connections) and (g-A.g).sign()>=0 and (g-A.G).sign()<=0
                         and match(A.parts,connections)]
                assert options,(p,h,connections)
                codes[h]=min(options)
                count["groups"]+=1
                count["marks"]+=len(marks)
            for h,k in combinations(codes,2):
                bits=sep.compatibility(8,items[codes[h]],items[codes[k]],t)
                assert G[h][k]==0 and (bits&1) or G[h][k]==-1 and (bits&2)
                count["pairs"]+=1
            S=tuple(sorted(codes.values(),reverse=True))
            grouped[S]+=1
            assert S in stored
            E=envelope(8,t,items,bond,S)
            X=sorted(U.values(),key=cmp_to_key(lambda a,b:(a-b).sign()))
            assert all((a-b).sign()>=0 for a,b in zip(X,E,strict=True))
            for row in totals["prices"]:
                val=sum((lower(row["f"],min(b,row["clip"])) for b in E),0)
                assert val>=GRID*row["lower"]
                count["sums"]+=1
            count["speeds"]+=len(E)
            count["vertices"]+=1
        assert count["vertices"]==41 and count["speeds"]==328 and count["groups"]==36 and count["pairs"]==2
        checked.append(dict(threshold=t,control=dict(count),assignments=sorted(grouped.items()),prices=totals))
    return checked
