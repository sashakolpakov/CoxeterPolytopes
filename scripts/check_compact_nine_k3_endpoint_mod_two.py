"""Verify the integral Gram rank obstruction to the two marked section endpoint types."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

from solve_compact_distance_lp import ROOT, inherited_lock


def binary_rank(matrix):
    pivots={}
    for row in matrix:
        bits=sum((int(v)%2)<<i for i,v in enumerate(row))
        while bits:
            j=bits.bit_length()-1
            if j not in pivots:
                pivots[j]=bits
                break
            bits^=pivots[j]
    return len(pivots)


def branching_gram(arms):
    n=sum(arms)+1
    m=[[-2*int(i==j) for j in range(n)] for i in range(n)]
    i=1
    for arm in arms:
        prev=0
        for _ in range(arm):
            m[prev][i]=m[i][prev]=1
            prev,i=i,i+1
    return m


def reconstruct(roots,form):
    assert all(type(x) is int for row in form+roots for x in row)
    forms=[[sum(v[k]*form[k][j] for k in range(len(form))) for j in range(len(form))] for v in roots]
    gram=[[sum(a*b for a,b in zip(row,r)) for r in roots] for row in forms]
    assert all(gram[i][i]==-2 for i in range(len(roots)))
    assert all(gram[i][j]>=0 for i in range(len(roots)) for j in range(i))
    return gram


def main():
    inherited_lock()
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--out",required=True,type=Path)
    out=(ROOT/ap.parse_args().out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Fresh result and enabled assertions required")
    p90=ROOT/"data/enumerations/roulleau_r11_ud4a1x5_90_denominator.json"
    inventory=ROOT/"data/enumerations/k3_rank11_14_literal_vinberg_volume.json"
    data=json.loads(p90.read_bytes())
    stocks=json.loads(inventory.read_bytes())
    l90=data["lattice"]["basis_gram_A1_through_A11"]
    r90=data["walls"]["coordinate_rows_in_A1_through_A11"]
    l22=[[0]*11 for _ in range(11)]
    l22[0][1]=l22[1][0]=1
    for i in range(2,11):
        l22[i][i]=-2
    for i,j in ((2,3),(3,4),(3,5),(6,7),(7,8),(7,9)):
        l22[i][j]=l22[j][i]=1
    r22=stocks["rank11_22_reconstruction"]["simple_roots"]
    parents=[]
    for name,rows,L,expected in [("R11_UD4A1x5",r90,l90,4),("R11_UD4D4A1",r22,l22,6)]:
        gram=reconstruct(rows,L)
        case=next(c for c in stocks["cases"] if c["key"]==name)
        digest=sha256(json.dumps(gram,separators=(",",":")).encode()).hexdigest()
        assert case["curve_gram_sha256"]==digest and case["facet_count"]==len(rows)
        assert binary_rank(L)==binary_rank(gram)==expected
        if name=="R11_UD4A1x5":assert gram==data["walls"]["gram"]
        parents.append(dict(name=name,walls=len(rows),lattice_binary_rank=binary_rank(L),
                            wall_gram_binary_rank=binary_rank(gram),curve_gram_sha256=digest))
    target={n:binary_rank(branching_gram(arms)) for n,arms in [("D9",(1,1,6)),("E8",(1,2,4))]}
    assert target=={"D9":8,"E8":8}
    rec=dict(parents=parents,simply_laced_component_binary_ranks=target,
             conclusion="neither codimension-one section can have a D9 or E8+A1 finite vertex",
             source_sha256={p.relative_to(ROOT).as_posix():sha256(p.read_bytes()).hexdigest() for p in
                            (Path(__file__).resolve(),p90,inventory)})
    out.write_text(json.dumps(rec,indent=2)+"\n")
    print("Ambient ranks",[(r["walls"],r["lattice_binary_rank"]) for r in parents],"required",target)


if __name__=="__main__":
    main()
