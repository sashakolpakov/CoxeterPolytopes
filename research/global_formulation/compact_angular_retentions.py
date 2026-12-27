"""Every retained connected occurrence tests the same edge prices at both ends."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from . import compact_angular_curvature as curv,compact_angular_perspective as side
from . import compact_angular_bounds as bound,compact_angular_prefix as order
from .compact_angular_model import join,up,down
from .compact_distances import Row,Z,O,HALF
from .compact_angular_bounds import am,summ

DESCRIPTION="research/global_formulation/compact_angular_retentions.md"
RATE=Q(3,2)
CAP=Q(6,35)
GRID=order.GRID
SIZE=2
DEPTH=3


def pay(y):
    s=RATE
    return y*s/((1+s)*(1+s*(1-y)))


@lru_cache(None)
def bill(k):
    # The actual price is clipped before y reaches one, so division is safe.
    assert 0<=k<=GRID
    q=min(GRID//2,k)
    assert pay(HALF)==CAP
    return (6*q*GRID)//(25*GRID-15*q)


def observe(T):
    return am.BIG if T in order.base.AUX else T


def records(n):
    """Ordered lower estimates for every initial part of the sorted edge list."""
    items,can,block,bond,indices,hist=order.construct(n,SIZE)
    sections=[]
    for g in items:
        forced=[]
        optional=[]
        for a in g.parts:
            for v,must in a.forced:
                (forced if must else optional).append(order.floor(v))
        extra=[order.floor(g.outside)]*(n-g.r)+[order.floor(t) for t in g.touched]+[0]*len(optional)
        assert len(forced)+len(extra)==n
        sections.append((forced,optional,extra))
    cut=[order.ranking(g) for g in items]
    assert cut==sorted(cut,reverse=True)
    roots=[order.floor(1/(1+4*g.G)) for g in items]
    def lower(S,t):
        lo=[]
        maybe=[t]*n
        rows=[]
        for a,i in enumerate(S):
            mark=max((roots[j] for b,j in enumerate(S) if a!=b and bond[max(i,j)]>>min(i,j)&1),default=0)
            A,B,C=sections[i]
            x=[max(q,mark) for q in A]
            lo.extend(x)
            maybe.extend(max(q,mark) for q in B)
            rows.append(sorted(x+C))
        assert len(lo)<=n
        rows.append(sorted(lo+sorted(maybe)[:n-len(lo)]))
        return tuple(map(max,zip(*rows,strict=True)))
    def walk(S,room,mask):
        # With no continuation t=1/2 pays for every unlisted mark.
        # At the last level the best possible extension also covers stopping.
        t=cut[mask.bit_length()-1] if len(S)>=DEPTH and mask and room else GRID//2
        yield S,lower(S,t)
        if len(S)>=DEPTH or not room:
            return
        while mask:
            i=mask.bit_length()-1
            count=items[i].marks
            if room>=count:
                W=mask&can[i]
                for h in S:
                    if block[h]>>i&1:
                        W&=~(block[h]&block[i])
                yield from walk(S+(i,),room-count,W)
            mask-=1<<i
    return items,indices,walk((),n,(1<<len(items))-1)


def limits(n,samples=()):
    """Minimize prefix sums keeping the number of components and up to two reserved occurrences."""
    items,indices,iterator=records(n)
    types=am.scope(n,False)
    patterns={}
    measured=defaultdict(list)
    for U,observations in samples:
        J=tuple(sorted((indices[x] for x in U),reverse=True)[:DEPTH])
        measured[J].append(observations)
    count=Counter()
    checked=0
    for S,E in iterator:
        count[len(S)]+=1
        for V in measured.pop(S,[]):
            assert all((v-Q(e,GRID)).sign()>=0 for v,e in zip(V,E,strict=True))
            checked+=1
        if S:
            known=Counter()
            for j in S:
                known|=Counter(observe(a.label[0]) for a in items[j].parts)
            ranks=sum(T[1]*v for T,v in known.items())
            d=sum(known.values())
            if ranks>n:
                continue
        else:
            known=Counter()
            ranks=d=0
        # Discard dominated estimates only within the same compulsory multiplicities.
        key=tuple(sorted(known.elements()))
        H=patterns.setdefault(key,[])
        if any(all(a<=b for a,b in zip(row,E,strict=True)) for row in H):
            continue
        H[:]=[row for row in H if not all(a<=b for a,b in zip(E,row,strict=True))]
        H.append(E)
    assert checked==len(samples) and not measured
    minima={}
    @lru_cache(None)
    def allowed(c,known):
        room=n-sum(x[1] for x in known)
        left=c-len(known)
        if not (room>=left>=1 or room==left==0):
            return
        # Apply the intrinsic forced-group restriction only in the specified types.
        # For the other directions allow all coordinates to be small.
        restriction=[0]*n
        for t in bound.LEVELS:
            k=room+sum(bound.capacity(T,t) for T in known)
            for j in range(k,n):
                restriction[j]=order.floor(t)
        return tuple(restriction)
    @lru_cache(None)
    def sums(E):
        out=[0]
        for a in E:
            out.append(out[-1]+bill(a))
        return tuple(out)
    from itertools import combinations_with_replacement
    family={c:[(None,),*((T,) for T in V),*((T,D) for T,D in combinations_with_replacement(sorted(V),2)
                       if am.types_together(n,c,T,D))] for c,V in types.items()}
    for known,H in patterns.items():
        for c,V in family.items():
            if allowed(c,known) is None:
                continue
            for pair in V:
                if pair==(None,):
                    F=allowed(c,known)
                else:
                    add=tuple(t for i,t in enumerate(pair) if known.count(t)<=pair[:i].count(t))
                    F=allowed(c,tuple(sorted(known+add)))
                if F is None:
                    continue
                result=minima.setdefault((c,*pair),[n*GRID]*(n+1))
                for E in H:
                    R=sums(tuple(map(max,zip(E,F,strict=True))))
                    for k,y in enumerate(R):
                        if y<result[k]:
                            result[k]=y
    assert all((c,*key) in minima for c,V in family.items() for key in V)
    for key,v in minima.items():
        c=key[0]
        for reference in (None,*key[1:]):
            assert all(x>=y for x,y in zip(v,minima[c,reference],strict=True))
    report=dict(visited=dict(count),n=n,types=len(minima),segments=len(patterns),envelopes=sum(map(len,patterns.values())),
                checked=checked,all=[min(v[k] for v in minima.values()) for k in range(n+1)])
    return {key:tuple(Q(t,GRID) for t in row) for key,row in minima.items()},report


@lru_cache(None)
def prices(n):
    return limits(n)[0]


@lru_cache(None)
def pieces(T,i):
    D=curv.weights(T)
    return Counter(curv.split(D,[j for j in D if j!=i]))


@lru_cache(None)
def constants(T):
    return side.spectral(T,tuple(range(T[1])))


def mix(x,y):
    return (x*RATE+y)/(1+RATE)


def add(p,tab=None):
    """Use every ordered pair of distinct component occurrences in the old census."""
    n=p.n
    if tab is None:
        tab=prices(n)
    def price(c,T,D):
        return tab[c,*sorted((T,D))]
    @lru_cache(None)
    def reserve(c,T,k):
        # At a given price level only types reaching it can claim a share.
        J=[D for D in p.classes[c] if (c,T,D) in p.mark]
        unit={D:Z for D in J}
        h=tab[c,T][k]
        for q in sorted({price(c,T,D)[k] for D in J}):
            rich=[D for D in J if price(c,T,D)[k]>=q]
            rank=min(D[1] for D in rich)
            limit=c-1
            if rank>1:
                limit=min(limit,(n-T[1]-c+1)//(rank-1))
            assert 1<=limit and h<=q
            for D in rich:
                unit[D]+=(q-h)/limit
            h=q
        return unit
    begin=len(p.B),len(p.eq),len(p.V)
    p.registry="retained_components"
    diff=defaultdict(list)
    new={}
    for c,T,D in p.mark:
        t=join(c,T,D)
        a=p.pos("retained_forward",t)
        b=p.pos("retained_reverse",t)
        new[c,T,D]=(a,b)
        diff[D].append(a-b)
        m=p.pair[c,T,D]
        l,h=constants(T)
        e=p.mark[c,T,D]
        p.ge(join("retained_lower",t),a-l*e)
        p.ge(join("retained_upper",t),h*e-a)
        bound=price(c,T,D)[T[1]]
        p.ge(join("retained_one",t),mix(a,b)-bound*m)
    for c,T,D in p.mark:
        if T>D:
            continue
        k=T[1]+D[1]
        toll=price(c,T,D)[k]
        p.ge(join("retained_both",c,T,D),mix(*new[c,T,D])+mix(*new[c,D,T])-toll*p.pair[c,T,D])
    for c,types in p.classes.items():
        full=[]
        for T in types:
            r=T[1]
            m,e=p.pop[c,T]
            J=[U for U in types if (c,T,U) in new]
            A=[]
            B=[]
            for i in range(r):
                a=p.V[join("axis",c,T,i)]
                b=p.V[join("reversed",c,T,i)]
                A.append(a)
                B.append(b)
                for D,v in pieces(T,i).items():
                    diff[D].append(v*(a-b))
            for k,marginal in enumerate((summ(A),summ(B))):
                p.identity(join("retained_count",k,c,T),summ(new[c,T,U][k] for U in J),(c-1)*marginal)
                p.identity(join("retained_rank",k,c,T),summ(U[1]*new[c,T,U][k] for U in J),(n-r)*marginal)
            fees=[mix(a,b) for a,b in zip(A,B,strict=True)]
            cost=tab[c,T]
            @lru_cache(None)
            def required(k):
                # Mix the improvements with the other energies, and T's own energy.
                split=reserve(c,T,k)
                return cost[k]*m+summ((price(c,T,D)[k]-cost[k])*p.mark[c,D,T]+split[D]*p.mark[c,T,D]
                                       for D in J if price(c,T,D)[k]>cost[k])
            full.append(summ(fees))
            other=summ(mix(*new[c,U,T]) for U in J)
            if c>1:
                p.ge(join("retained_outside",c,T),other-required(n-r))
            # All subsets in the occurrence, either alone or with the entire complement.
            # Use epigraphs for high ranks to keep the number of rows quadratic.
            for k in range(1,r+1):
                prefix=join("retained_choice",c,T,k)
                if k==r:
                    amount=summ(fees)
                elif r<=5 or k in (1,r-1):
                    for j,W in enumerate(combinations(range(r),k)):
                        amount=summ(fees[i] for i in W)
                        p.ge(join(prefix,j,"in"),amount-required(k))
                        if c>1:
                            p.ge(join(prefix,j,"out"),other+amount-required(n-r+k))
                    continue
                else:
                    t=p.pos("retained_cut",c,T,k)
                    penalties=[]
                    for i,f in enumerate(fees):
                        d=p.pos("retained_fee",c,T,k,i)
                        p.ge(join(prefix,i,"top"),f+d-t)
                        p.ge(join(prefix,i,"cap"),t-d)
                        penalties.append(d)
                    amount=k*t-summ(penalties)
                    # One can use the k-th smallest integrated fee as t.
                    p.ge(join(prefix,"budget"),summ(fees)-(r-k+1)*t)
                p.ge(join(prefix,"in"),amount-required(k))
                if c>1:
                    p.ge(join(prefix,"out"),other+amount-required(n-r+k))
        ordinary=summ(tab[c,T][n]*(p.pop[c,T][0]-p.pop[c,T][1]-
                summ(p.mark[c,D,T] for D in types if (c,D,T) in p.mark)) for T in types)/c
        if c==1:
            energy=summ(tab[c,T][n]*p.pop[c,T][1] for T in types)
        else:
            energy=summ(tab[c,T][n]*p.pop[c,T][1] for T in types)+summ(
                  reserve(c,T,n)[D]*x for (r,T,D),x in p.mark.items() if r==c)
        p.ge(join("retained_total",c),summ(full)-ordinary-energy)
    for T,row in sorted(diff.items()):
        p.identity(join("retained_matches",T),summ(row),Row())
    return dict(blocks=len(p.B)-begin[0],equations=len(p.eq)-begin[1],variables=len(p.V)-begin[2],
                directional_pairs=len(new),matched_types=len(diff))


def measure(fixture,p,F,d):
    """The same centre and the same individual axes as the inherited measurement."""
    from functools import cmp_to_key
    f0,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    assert f0 is F
    z=next(iter(actual.values()))[1]
    f=[-dot(z,y) for y in walls]
    H=[dot(z,y)*dot(z,y)/s for y,s in zip(rays,norms,strict=True)]
    all_types=sorted(set(t for v in p.classes.values() for t in v))
    events=checks=0
    for p0,I in enumerate(V):
        chosen=am.match_components(I,G,all_types)
        c=len(chosen)
        for idx,(T,L) in enumerate(chosen):
            C=fixture.inverse([[G[i][j]/2 for j in L] for i in L],F)
            A=B=F(0)
            for i,s in enumerate(L):
                q=sum((C[i][j]*f[b] for j,b in enumerate(L)),F(0))
                x=q*q/(2*C[i][i])
                w,=[w for w,M in enumerate(V) if M!=I and set(I)-{s}<=set(M)]
                y=x+H[w]-H[p0]
                A+=x
                B+=y
                a=dot(rays[p0],rays[w])
                speed=1-norms[p0]*norms[w]/(a*a)
                assert (mix(x,y)-H[p0]*pay(speed)).sign()>=0
                checks+=1
            for h,(D,_) in enumerate(chosen):
                if h!=idx:
                    d[join("retained_forward",c,T,D)]+=A
                    d[join("retained_reverse",c,T,D)]+=B
                    events+=1
    cuts=0
    for c,T in p.pop:
        if T[1]<=5:
            continue
        fees=[mix(d[join("axis",c,T,i)],d[join("reversed",c,T,i)]) for i in range(T[1])]
        ordered=sorted(fees,key=cmp_to_key(lambda a,b:(a-b).sign()))
        for k in range(2,T[1]-1):
            t=ordered[k-1]
            d[join("retained_cut",c,T,k)]=t
            for i,a in enumerate(fees):
                d[join("retained_fee",c,T,k,i)]=t-a if (t-a).sign()>0 else F(0)
            cuts+=1
    return dict(events=events,cuts=cuts,checked_axes=checks)


def control(fixture):
    from . import compact_angular_turn as turn
    sample=fixture.example()
    class Replay:
        @staticmethod
        def example():
            return sample
        inverse=staticmethod(fixture.inverse)
    p,F,d,total,stats=side.measurements(Replay)
    turn.add(p)
    turn.measure(Replay,p,F,d)
    clip,measured=order.control(Replay,SIZE)
    reports={}
    for n in (8,9,10):
        tab,info=limits(n,measured if n==8 else ())
        from . import conic
        info["all_prices_sha256"]=conic.digest_bytes(conic.canonical(tab))
        info["prices"]=dict((str(k),v) for k,v in tab.items())
        assert all(0<bill(i)<=CAP*GRID for i in (100,GRID//2,GRID))
        print("Subsets of the speeds",n,info["visited"],info["envelopes"],info["all"],flush=True)
        reports[n]=info
        if n==8:
            stats["retained"]=add(p,tab)
            stats["retained_actual"]=measure(Replay,p,F,d)
            print("Both orientations",stats["retained"],stats["retained_actual"],flush=True)
            stats["measured8"]=side.default_check(p,F,d,total)
    return dict(checks=stats,measured_lists=clip,dimensions=reports)
