"""Test the full finite divisor-cap library on ideal directions and compatible covers."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from math import gcd, lcm
from pathlib import Path
from time import monotonic

import networkx as nx
import numpy as np
from scipy.optimize import minimize
import sympy as sy

from check_arithmetic_dn_opposed_fork_models_20261019 import bilinear, inverse
from check_compact_finite_pool_cycle import boundary_kernel
from check_compact_nine_divisor_cap_cover import Q, dot, label, orders, primitive, scalar
from check_compact_nine_divisor_vertex_cycle import spherical
from solve_compact_distance_lp import ROOT, inherited_lock


def summed(rays, subset):
    return primitive(tuple(sum(rays[j][i] for j in subset) for i in range(len(rays[0]))))


def pair_polynomials():
    # If m is a finite order, c=cos(pi/m)^2 has degree phi(m)/2 (m>=3).
    # The pairing square belongs to a field of degree 1, 2 or 4 over Q.
    # phi(m)<=8 implies primes dividing m are among 2,3,5,7 and bounds the exponents.
    ms = sorted({2**a*3**b*5**c*7**d for a,b,c,d in product(range(5),range(3),range(2),range(2))
                 if sy.totient(2**a*3**b*5**c*7**d) in (2,4,8)} | {2})
    x = sy.Symbol("x")
    out = []
    for m in ms:
        if m in orders:
            continue
        f = sy.Poly(sy.minimal_polynomial(sy.cos(sy.pi/m)**2, x), x)
        lo, hi = f.intervals(eps=sy.Rational(1,100000))[-1][0]
        out.append((m, tuple(int(a) for a in f.all_coeffs()), Q(Fraction(lo)), Q(Fraction(hi))))
    return out


def tag_pair(a, b, k, extra):
    p,h,A,S = a
    pp,hh,AA,SS = b
    X = k(p,pp)*k(p,pp)*A*AA
    Y = dot(h,hh)**2*S*SS
    if (X-Y).sign() < 0:
        return None
    z, d = X+Y, 4*X*Y
    def compare(c):
        gap = z-c
        return -1 if gap.sign() < 0 else (gap*gap-d).sign()
    if compare(Q(1)) > 0:
        return "separated"
    for m, c in orders.items():
        if compare(c) == 0:
            return m
    for m, coeffs, lo, hi in extra:
        if compare(lo) < 0 or compare(hi) > 0:
            continue
        # Horner remainder at c=z-sqrt(d), using c^2=2zc-(z^2-d).
        r, s = Q(), Q()
        for coeff in coeffs:
            r,s = coeff-s*(z*z-d), r+2*z*s
        if (s.sign()==0 and r.sign()==0) or (s.sign()!=0 and compare(-r/s)==0):
            return m
    return None


def int_coeffs(t):
    den = lcm(t.a.denominator, t.b.denominator)
    return int(t.a*den), int(t.b*den), den


def quadratic_sign(a,b):
    if not a or not b or (a>0) == (b>0):
        return (a+b>0)-(a+b<0)
    return ((a>0)-(a<0))*((a*a>2*b*b)-(a*a<2*b*b))


def broad_spherical(graph, frame):
    parts=graph.subgraph(frame)
    for comp in nx.connected_components(parts):
        g=parts.subgraph(comp)
        fives=[(i,j) for i,j,m in g.edges(data="order") if m==5]
        if fives and len(comp)>2:
            if len(comp) not in (3,4) or len(fives)!=1 or len(g.edges)!=len(comp)-1:
                return False
            i,j=fives[0]
            if max(dict(g.degree()).values())>2 or min(g.degree(i),g.degree(j))!=1:
                return False
            if any(m not in (3,5) for _,_,m in g.edges(data="order")):
                return False
        elif not spherical(graph,comp):
            return False
    return True


def main():
    inherited_lock()
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--pool", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--search-seconds", type=int, default=120)
    args=ap.parse_args()
    inp,out=(ROOT/args.pool).resolve(),(ROOT/args.out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results") or not 1<=args.search_seconds<=300:
        raise ValueError("Fresh bounded result required")
    data=json.loads(inp.read_bytes())
    parent=Path(__file__).with_name("check_compact_nine_divisor_cap_cover.py").resolve()
    assert sha256(parent.read_bytes()).hexdigest()==data["source_sha256"]
    half,diag=Q(Fraction(-1,2)),Q(0,Fraction(-1,2))
    K=[[-v for v in row] for row in inverse([[Q(1),half,half],[half,Q(1),diag],[half,diag,Q(1)]],Q)]
    @lru_cache(None)
    def k(p,q):
        return bilinear(p,K,q)
    rays=list(map(tuple,data["D7_rays"]))
    axes=list(map(tuple,data["base_rays"]))
    hs=sorted(set(rays)|{primitive(tuple(x+y for x,y in zip(a,b))) for a,b in combinations_with_replacement(rays,2)})
    ps=sorted({primitive(p) for p in product(range(3),repeat=3) if any(p)})
    slopes=[Q(*map(Fraction,ab)) for ab in data["trial_scales"]]
    caps=[]
    best={}
    for p,h in product(ps,hs):
        norm=dot(h,h)
        gs=set([a-b for a,b in zip(h,h[1:])]+[h[-2]+h[-1]])
        amps=[s/(v*v) for v in set(p)-{0} for s in slopes]
        amps += [(2*norm*s/(v*v)-1)/k(p,p) for v in gs-{0} for s in slopes]
        valid={}
        for A in amps:
            if A.sign()<=0 or (A.a,A.b) in valid:
                continue
            S=(1+A*k(p,p))/norm
            if all(label(A*v*v) is not None for v in p) and all(label(S*v*v/2) is not None for v in gs):
                valid[A.a,A.b]=(p,h,A,S)
        for cap in sorted(valid.values(),key=lambda c:(c[2].a,c[2].b)):
            j=len(caps)
            caps.append(cap)
            if (p,h) not in best or (cap[2]-caps[best[p,h]][2]).sign()<0:
                best[p,h]=j
    assert len(caps)==data["angle_compatible_with_frame"]==6424
    ration=[A/S for p,h,A,S in caps]
    for j,(p,h,A,S) in enumerate(caps):
        assert (ration[j]-ration[best[p,h]]).sign()>=0
    keys={tuple(p)+tuple(h)+(A.a,A.b):j for j,(p,h,A,S) in enumerate(caps)}
    old=[keys[tuple(c["triangle"])+tuple(c["transverse"])+tuple(map(Fraction,c["A"]))] for c in data["compatible_caps"]]
    small=sorted(best.values())
    def encoded(cap):
        p,h,A,S=cap
        return dict(triangle=p,transverse=h,A=A.encoded(),S=S.encoded())
    deps=[Path(__file__).resolve(),inp,parent,Path(__file__).with_name("check_compact_nine_divisor_vertex_cycle.py").resolve(),
          Path(__file__).with_name("check_compact_finite_pool_cycle.py").resolve(),
          Path(__file__).with_name("check_arithmetic_dn_opposed_fork_models_20261019.py").resolve()]
    rec=dict(caps=len(caps),minimal_scales=len(small),baseline=old,
             source_sha256={f.relative_to(ROOT).as_posix():sha256(f.read_bytes()).hexdigest() for f in deps})
    @lru_cache(None)
    def threshold(q,j):
        return int_coeffs(ration[j]*k(caps[j][0],q)*k(caps[j][0],q)/k(q,q))
    def cuts(q,u,j):
        a,b,den=threshold(q,j)
        r=dot(u,u)
        return quadratic_sign(den*dot(caps[j][1],u)**2-r*a,-r*b)>0
    def finish(status):
        rec["status"]=status
        out.write_text(json.dumps(rec,indent=2)+"\n")
        print(status, "caps",len(caps), "probe results",rec.get("probe_statistics"),flush=True)
    center=((1,1,1),(7,6,5,4,3,2,0))
    queue=[center]
    def common(q,u):
        if any(cuts(q,u,j) for j in small):
            return False
        assert not any(cuts(q,u,j) for j in range(len(caps)))
        rec["common_null"]={"q":q,"u":u,"verified_against":len(caps)}
        finish("ALL_LIBRARY_CAPS_KEEP_A_COMMON_NULL_RAY")
        return True
    if common(*center):
        return
    qsub={s:summed(axes,s) for r in range(1,4) for s in combinations(range(3),r)}
    usub={s:summed(rays,s) for r in range(1,8) for s in combinations(range(7),r)}
    regular=list(product(qsub.values(),usub.values()))
    rng=np.random.default_rng(27)
    float_h=np.array([caps[j][1] for j in small],dtype=float)
    float_p=np.array([caps[j][0] for j in small],dtype=float)
    float_K=np.array([[scalar(v) for v in row] for row in K])
    float_t=np.array([scalar(ration[j]) for j in small])
    def approx(q,u):
        q=np.asarray(q);u=np.asarray(u)
        return np.square(float_h@u)/(u@u)-float_t*np.square(float_p@float_K@q)/(q@float_K@q)
    def point(w):
        return w[:3], w[3:]@np.asarray(rays)
    def objective(w):
        q,u=point(w)
        return 1000 if min(q@q,u@u)<1.e-12 else float(np.max(approx(q,u)))
    candidates=list(regular)
    starts=[]
    for j in range(1300):
        weights=rng.integers(0,20,size=10)
        if not any(weights[:3]) or not any(weights[3:]):
            continue
        q,u=point(weights)
        q,u=primitive(tuple(map(int,q))),primitive(tuple(map(int,u)))
        candidates.append((q,u))
        starts.append((float(max(approx(q,u))),tuple(weights)))
    for _,w in sorted(starts)[:4]:
        opt=minimize(objective,w,bounds=[(0,25)]*10,method="Powell",
                     options={"maxiter":14,"maxfev":1700,"xtol":1.e-5})
        ww=np.maximum(0,np.rint(10000*opt.x)).astype(np.int64)
        if any(ww[:3]) and any(ww[3:]):
            q,u=point(ww)
            candidates.append((primitive(tuple(map(int,q))),primitive(tuple(map(int,u)))))
    scored=[]
    for q,u in candidates:
        v=approx(q,u)
        scored.append((float(v.max()),int(np.count_nonzero(v>0)),q,u))
    for _,_,q,u in sorted(scored)[:15]:
        if common(q,u):
            return
    # Distinct scarce cutter families first, plus all original corners. Nomination
    # uses floating point. Every coverage domain below is rebuilt on all 6,424 caps.
    seen=set()
    for _,_,q,u in sorted(scored,key=lambda t:(t[1],t[0])):
        js=tuple(np.flatnonzero(approx(q,u)>0))
        if js not in seen:
            seen.add(js)
            queue.append((q,u))
        if len(queue)>=25:
            break
    queue+=list(product(axes,rays))
    queue=list(dict.fromkeys(queue))
    domains=[{j for j in range(len(caps)) if cuts(q,u,j)} for q,u in queue]
    rec["probe_statistics"]={"nominated":len(queue),"domain_sizes":list(map(len,domains)),
                             "old_selection_covers":sum(bool(d.intersection(old)) for d in domains)}
    rec["probes"]=[dict(q=q,u=u,cutters=sorted(d)) for (q,u),d in zip(queue,domains)]
    for i,d in enumerate(domains):
        if not d:
            assert common(*queue[i])
            return
    extra=pair_polynomials()
    @lru_cache(None)
    def pair(i,j):
        return tag_pair(caps[i],caps[j],k,extra)
    def compatible(i,j):
        return pair(min(i,j),max(i,j)) is not None
    includes={j:sum((1<<i) for i,d in enumerate(domains) if j in d) for j in set.union(*domains)}
    deadline=monotonic()+args.search_seconds
    nodes=[]
    def solve_cover(remaining,allowed):
        if not remaining:
            return []
        if len(nodes)>=25000 or monotonic()>=deadline:
            raise TimeoutError
        rows=[(len(d & allowed),i,d & allowed) for i,d in enumerate(domains) if remaining>>i&1]
        _,i,candidates=min(rows,key=lambda item:(item[0],item[1]))
        node=len(nodes)
        nodes.append([i,[]])
        for j in sorted(candidates,key=lambda x:(-(includes[x]&remaining).bit_count(),x not in old,x)):
            rem=remaining&~includes[j]
            live=set().union(*(domains[t] for t in range(len(domains)) if rem>>t&1))
            nxt={a for a in live & allowed if compatible(j,a)}
            child=len(nodes)
            sol=solve_cover(rem,nxt)
            if sol is not None:
                return [j]+sol
            nodes[node][1].append((j,child))
        return None
    all_rem=(1<<len(domains))-1
    all_allowed=set(includes)
    try:
        sol=solve_cover(all_rem,all_allowed)
    except TimeoutError:
        rec["nodes"]=len(nodes)
        finish("COMPATIBLE_COVER_SEARCH_BOUNDED_UNKNOWN")
        return
    if sol is None:
        def replay(node, rem, allowed):
            i,children=nodes[node]
            assert rem>>i&1 and {j for j,c in children}==domains[i]&allowed
            for j,c in children:
                rest=rem&~includes[j]
                assert rest
                keep=set().union(*(domains[t] for t in range(len(domains)) if rest>>t&1))
                replay(c,rest,{a for a in keep&allowed if compatible(a,j)})
        replay(0,all_rem,all_allowed)
        rec["proof_nodes"]=nodes
        rec["pair_decisions"]=pair.cache_info().currsize
        finish("NO_COMPATIBLE_LIBRARY_SELECTION_CUTS_ALL_REQUIRED_RAYS")
        return
    assert all(compatible(i,j) for i,j in combinations(sol,2)) and all(d.intersection(sol) for d in domains)
    # Add compatible baseline caps and then other effective cutters. The selection
    # remains pairwise compatible and can only gain excluded directions.
    def masked(j):
        return sum(1<<i for i,(q,u) in enumerate(regular) if cuts(q,u,j))
    pool=set(old)|set(sol)|set.union(*domains)
    masks={j:masked(j) for j in pool}
    selected=list(sol)
    covered=0
    for j in sol: covered|=masks[j]
    remaining=pool-set(sol)
    while remaining and len(selected)<30:
        j=max(remaining,key=lambda a:((masks[a]&~covered).bit_count(),a in old,-a))
        remaining.remove(j)
        if not masks[j]&~covered: break
        if all(compatible(j,i) for i in selected):
            selected.append(j)
            covered|=masks[j]
    triples=[tuple(qsub[tuple(sorted(perm[:t]))] for t in range(1,4)) for perm in permutations(range(3))]
    sevens=[tuple(usub[tuple(sorted(perm[:t]))] for t in range(1,8)) for perm in permutations(range(7))]
    def cell_count(chosen):
        contacts={(q,u):sum(1<<s for s,j in enumerate(chosen) if cuts(q,u,j)) for q,u in regular}
        count=0
        for tri in triples:
            commonmask={u:contacts[tri[0],u]&contacts[tri[1],u]&contacts[tri[2],u] for u in usub.values()}
            for chain in sevens:
                m=(1<<len(chosen))-1
                for u in chain:
                    m&=commonmask[u]
                count+=bool(m)
        return count
    rec["chosen"]=[dict(index=j,**encoded(caps[j])) for j in selected]
    rec["single_cap_certified_product_cells"]={"of":len(triples)*len(sevens),"baseline":cell_count(old),
                                               "chosen":cell_count(selected)}
    rec["grid_covered"]={"of":len(regular),"baseline":sum(any(cuts(q,u,j) for j in old) for q,u in regular),
                         "chosen":covered.bit_count()}
    dim=10+len(selected)
    P={(i,j):2 for i,j in combinations(range(10),2)}
    P.update({(0,1):3,(0,2):3,(1,2):4})
    for i,j in [(0,1),(1,2),(2,3),(3,4),(4,5),(4,6)]:
        P[i+3,j+3]=3
    for s,j in enumerate(selected,10):
        p,h,A,S=caps[j]
        for t,v in enumerate(p):P[t,s]=label(A*v*v)
        for t,v in enumerate([a-b for a,b in zip(h,h[1:])]+[h[-2]+h[-1]]):
            P[t+3,s]=label(S*v*v/2)
        for t,i in enumerate(selected[:s-10],10):P[t,s]=pair(min(i,j),max(i,j))
    assert len(P)==dim*(dim-1)//2 and None not in P.values()
    graph=nx.Graph();graph.add_nodes_from(range(dim))
    contact=nx.Graph();contact.add_nodes_from(range(dim))
    for (i,j),m in P.items():
        if m!="separated":
            contact.add_edge(i,j)
            if m!=2:graph.add_edge(i,j,order=m)
    finite=sorted({t for c in nx.find_cliques(contact) for t in combinations(sorted(c),9) if broad_spherical(graph,t)})
    rank,cycles=boundary_kernel(finite)
    rec["vertex_cycle"]=dict(walls=dim,finite=finite,rank=rank,cycles=cycles)
    finish("COMPACT_COXETER_NINE_CYCLE" if cycles else "COMPATIBLE_COVER_ZERO_FINITE_VERTEX_CYCLE")


if __name__=="__main__":
    main()
