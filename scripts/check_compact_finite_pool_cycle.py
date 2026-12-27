"""Decide compact Coxeter subchamber existence for the specified finite mirror pools."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import networkx as nx

from check_arithmetic_dn_opposed_fork_models_20261019 import bilinear,field
from solve_compact_distance_lp import ROOT,inherited_lock


H8=ROOT/"data/known_examples/bugaenko_compact_h8.json"
H9=ROOT/"results/conway_nine_a14_a2_20261225.json"
Q=field(5)


def positive(g,ids):
    a=[[g[i][j] for j in ids] for i in ids]
    for i in range(len(ids)):
        if a[i][i].sign()<=0:return False
        for j in range(i+1,len(ids)):
            t=a[j][i]/a[i][i]
            for k in range(j,len(ids)):
                a[j][k]=a[k][j]=a[j][k]-t*a[i][k]
    return True


def compatible(g,i,j):
    x=g[i][j]
    if x.sign()>0:return False
    # The squared cosines lie in Q(sqrt(5)); these are all possible
    # finite labels. The doubled field degree gives phi(m)<=4, and
    # orders 8 and 12 have the wrong quadratic field.
    t=4*x*x/(g[i][i]*g[j][j])
    return (t-4).sign()>=0 or any(t==v for v in
        [Q(0),Q(1),Q(2),Q(Fraction(3,2),Fraction(1,2)),Q(3),Q(Fraction(5,2),Fraction(1,2))])


def boundary_kernel(simplexes):
    pivots={}
    indices={}
    basis=[]
    for k,s in enumerate(simplexes):
        boundary=0
        for face in combinations(s,len(s)-1):
            i=indices.setdefault(face,len(indices))
            boundary^=1<<i
        signature=1<<k
        while boundary:
            row=boundary.bit_length()-1
            if row not in pivots:
                pivots[row]=(boundary,signature)
                break
            saved,previous=pivots[row]
            boundary^=saved
            signature^=previous
        else:
            basis.append([simplexes[i] for i in range(len(simplexes)) if signature>>i&1])
    for cycle in basis:
        parity=set()
        for s in cycle:
            parity.symmetric_difference_update(combinations(s,len(s)-1))
        assert cycle and not parity
    return len(pivots),basis


def decide(g,d):
    n=len(g)
    graph=nx.Graph()
    graph.add_nodes_from(range(n))
    graph.add_edges_from((i,j) for i,j in combinations(range(n),2) if compatible(g,i,j))
    records=[]
    for clique in nx.find_cliques(graph):
        cl=sorted(clique)
        finite=[s for s in combinations(cl,d) if positive(g,s)]
        rank,cycles=boundary_kernel(finite)
        assert rank+len(cycles)==len(finite)
        records.append(dict(selected=cl,finite_frames=finite,boundary_rank=rank,cycles=cycles))
    return dict(incompatible_pairs=[(i,j) for i,j in combinations(range(n),2) if not graph.has_edge(i,j)],
                cliques=records,feasible=any(c["cycles"] for c in records))


def main():
    inherited_lock()
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--out",required=True,type=Path)
    out=(ROOT/parser.parse_args().out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use fresh results path with assertions enabled")
    data=json.loads(H8.read_bytes())
    def val(x):
        a,b=Fraction(x["a"]),Fraction(x["b"])
        return Q(a+b/2,b/2)
    metric=[[val(x) for x in row] for row in data["lattice_gram"]]
    old=[[val(x) for x in row] for row in data["simple_roots"]]
    p=[val(x) for x in data["geometry"]["interior_point"]]
    dot=lambda u,v:bilinear(u,metric,v)
    assert dot(p,p).sign()<0 and all(dot(p,v).sign()<0 for v in old)
    g=[[dot(v,w) for w in old] for v in old]
    assert g==[[val(x) for x in row] for row in data["wall_gram"]]
    p8=decide(g,8)
    vertices={tuple(v) for v in data["geometry"]["vertices"]}
    assert len(p8["cliques"])==1 and len(p8["cliques"][0]["cycles"])==1
    assert set(p8["cliques"][0]["cycles"][0])==vertices
    # This twelfth wall is an actual spacelike vector with the same strict
    # interior point, and is incompatible with two of the genuine facets.
    distractor=[u+v for u,v in zip(old[0],old[2])]
    extra=old+[distractor]
    assert dot(distractor,distractor).sign()>0 and dot(p,distractor).sign()<0
    choice=decide([[dot(v,w) for w in extra] for v in extra],8)
    assert (0,11) in choice["incompatible_pairs"] and (2,11) in choice["incompatible_pairs"]
    assert choice["feasible"] and any(set(cycle)==vertices for c in choice["cliques"] for cycle in c["cycles"])
    h9=json.loads(H9.read_bytes())["face_records"][0]
    g=[[Q(x) for x in row] for row in h9["projected_gram"]]
    basis=h9["basis_wall_indices"]
    interior=[sum(ray["primitive_basis_coordinates"][k] for ray in h9["extreme_rays"] if ray["kind"]=="finite") for k in range(10)]
    assert bilinear(interior,[[g[i][j] for j in basis] for i in basis],interior).sign()<0
    assert all(sum((row[i]*k for i,k in zip(basis,interior)),Q(0)).sign()<0 for row in g)
    p9=decide(g,9)
    finite={tuple(r["active_walls"]) for r in h9["extreme_rays"] if r["kind"]=="finite"}
    assert len(p9["cliques"])==1 and not p9["feasible"] and set(p9["cliques"][0]["finite_frames"])==finite
    sources=[H8,H9,Path(__file__),Path(__file__).with_name("check_arithmetic_dn_opposed_fork_models_20261019.py")]
    out.write_text(json.dumps(dict(compact_H8=p8,compact_H8_plus_incompatible_wall=choice,
         one_cusped_H9=p9,sources={str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in sources}),indent=2)+"\n")
    print("H8",len(vertices),"vertex cycle; incompatible distractor discarded; H9",
          len(finite),"finite frames, boundary rank",p9["cliques"][0]["boundary_rank"],flush=True)


if __name__=="__main__":
    main()
