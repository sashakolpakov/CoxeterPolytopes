"""Decide compactness of the selected divisor mirrors by their full finite vertex cycle."""
import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import networkx as nx

from check_compact_finite_pool_cycle import boundary_kernel
from check_compact_nine_divisor_cap_cover import Q, dot, label, orders, primitive
from check_arithmetic_dn_opposed_fork_models_20261019 import bilinear, inverse
from solve_compact_distance_lp import ROOT, inherited_lock


def cap_label(a,b,k):
    p,h,A,S=a
    pp,hh,AA,SS=b
    t=k(p,pp)
    X,Y=t*t*A*AA,dot(h,hh)**2*S*SS
    assert (X-Y).sign()>=0
    def compare(c):
        d=X+Y-c
        return -1 if d.sign()<0 else (d*d-4*X*Y).sign()
    if compare(Q(1))>0:
        return "separated"
    return next(m for m,c in orders.items() if compare(c)==0)


def spherical(graph,frame):
    diag=graph.subgraph(frame)
    for comp in nx.connected_components(diag):
        g=diag.subgraph(comp)
        m=len(comp)
        if m<=2:
            continue
        if len(g.edges)!=m-1:
            return False
        hubs=[i for i in g if g.degree(i)>=3]
        bonds=[(i,j,w) for i,j,w in g.edges(data="order") if w>3]
        if bonds:
            if len(bonds)>1 or hubs:
                return False
            i,j,w=bonds[0]
            if w!=4 or (min(g.degree(i),g.degree(j))>1 and m!=4):
                return False
        elif hubs:
            if len(hubs)>1 or g.degree(hubs[0])!=3:
                return False
            d=nx.single_source_shortest_path_length(g,hubs[0])
            if sum(Fraction(1,d[i]+1) for i in g if g.degree(i)==1)<=1:
                return False
    return True


def main():
    inherited_lock()
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input",required=True,type=Path)
    ap.add_argument("--out",required=True,type=Path)
    args=ap.parse_args()
    inp=(ROOT/args.input).resolve()
    out=(ROOT/args.out).resolve()
    if out.exists() or not __debug__ or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use fresh results and enabled assertions")
    data=json.loads(inp.read_bytes())
    parent=Path(__file__).with_name("check_compact_nine_divisor_cap_cover.py")
    assert sha256(parent.read_bytes()).hexdigest()==data["source_sha256"]
    K=[[-x for x in row] for row in inverse([[Q(1),Q(-Fraction(1,2)),Q(-Fraction(1,2))],
          [Q(-Fraction(1,2)),Q(1),Q(0,-Fraction(1,2))],[Q(-Fraction(1,2)),Q(0,-Fraction(1,2)),Q(1)]],Q)]
    @lru_cache(None)
    def k(a,b):
        return bilinear(a,K,b)
    caps=[(tuple(c["triangle"]),tuple(c["transverse"]),Q(*map(Fraction,c["A"])),Q(*map(Fraction,c["S"]))) for c in data["compatible_caps"]]
    n=10+len(caps)
    pairs={(i,j):2 for i,j in combinations(range(10),2)}
    pairs.update({(0,1):3,(0,2):3,(1,2):4})
    for i,j in [(0,1),(1,2),(2,3),(3,4),(4,5),(4,6)]:
        pairs[i+3,j+3]=3
    for j,cap in enumerate(caps):
        p,h,A,S=cap
        for i,v in enumerate(p):
            pairs[i,10+j]=label(A*v*v)
        gaps=[a-b for a,b in zip(h,h[1:])]+[h[-2]+h[-1]]
        for i,v in enumerate(gaps):
            pairs[3+i,10+j]=label(S*v*v/2)
        for i in range(j):
            pairs[10+i,10+j]=cap_label(caps[i],cap,k)
    assert len(pairs)==n*(n-1)//2 and None not in pairs.values()
    possible=nx.Graph(); possible.add_nodes_from(range(n))
    dynkin=nx.Graph(); dynkin.add_nodes_from(range(n))
    for (i,j),w in pairs.items():
        if w!="separated":
            possible.add_edge(i,j)
            if w!=2:
                dynkin.add_edge(i,j,order=w)
    finite=sorted({f for clique in nx.find_cliques(possible) for f in combinations(sorted(clique),9) if spherical(dynkin,f)})
    rank,basis=boundary_kernel(finite)
    edges=Counter(e for v in finite for e in combinations(v,8))
    assert all(t in (1,2) for t in edges.values())
    # Check null rays over more than just the 21 corners of the product.
    rays=[tuple(x) for x in data["D7_rays"]]
    axes=[(1,0,0),(0,1,0),(0,0,1)]
    weights=[(1,)*7]+[b for b in product(range(2),repeat=7) if any(b)]
    witness=None
    for q in [(1,1,1),*axes,(1,1,0),(0,1,1),(1,0,1)]:
        for b in weights:
            u=primitive(tuple(sum(a*v[i] for a,v in zip(b,rays)) for i in range(7)))
            slacks=[A*k(p,q)*k(p,q)*dot(u,u)-S*dot(h,u)**2*k(q,q) for p,h,A,S in caps]
            if all(x.sign()>0 for x in slacks):
                witness=dict(q=q,u=u,transverse_weights=b,cap_margins=[x.encoded() for x in slacks])
                break
        if witness:
            break
    assert not (basis and witness)
    result=dict(status="COMPACT_COXETER_NINE_POLYTOPE" if basis else "NO_COMPACT_SUBCHAMBER_IN_SELECTED_POOL",
                walls=n,pair_orders=dict(Counter(str(w) for w in pairs.values())),finite_vertices=len(finite),
                finite_contacts=[[i,j,w] for (i,j),w in sorted(pairs.items()) if w!="separated"],
                frames=finite,boundary_rank=rank,cycles=basis,edges_with_one_finite_end=sum(t==1 for t in edges.values()),
                edges_with_two_finite_ends=sum(t==2 for t in edges.values()),null_witness=witness,
                source_sha256={p.relative_to(ROOT).as_posix():sha256(p.read_bytes()).hexdigest() for p in (inp,parent,Path(__file__).resolve())})
    out.write_text(json.dumps(result,indent=2)+"\n")
    print(result["status"],n,"divisor mirrors",len(finite),"finite vertices",rank,"boundary rank",
          "ideal ray",None if not witness else (witness["q"],witness["u"]),flush=True)


if __name__=="__main__":
    main()
