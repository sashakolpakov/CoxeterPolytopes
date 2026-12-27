"""Exact polynomial coefficient maps for every subset of a D9 endpoint frame."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement,product

from flint import fmpq,fmpq_mat
from .compact_diameter_pair import metric
from .compact_transverse_neighbour_cut import moments

N=9
MASKS=tuple(range(1,1<<N))
QUARTICS=tuple(combinations_with_replacement(range(N),4))
QINDEX={a:i for i,a in enumerate(QUARTICS)}
CELLS=(("D9","D9"),("D9","E8:1"))
NOTE="research/global_formulation/compact_d9_face_quartics.md"


def tensor_maps():
    G=metric("D9")
    forms={}
    for mask in MASKS:
        nodes=[i for i in range(N) if mask&(1<<i)]
        inv=fmpq_mat([[fmpq(str(G[i][j])) for j in nodes] for i in nodes]).inv()
        forms[mask]={(i,j):inv[k,l]*(1 if i==j else 2) for k,i in enumerate(nodes)
                     for l,j in enumerate(nodes) if i<=j and inv[k,l]}
    def times(P,Q):
        out={}
        for a,v in P.items():
            for b,w in Q.items():
                k=QINDEX[tuple(sorted((*a,*b)))]
                out[k]=out.get(k,0)+v*w
        return out
    square=[times(forms[k],forms[k]) for k in MASKS]
    shell=[times(forms[MASKS[-1]],forms[k]) for k in MASKS]
    table=fmpq_mat(len(QUARTICS),2*len(MASKS))
    for j,col in enumerate([*square,*shell]):
        for i,v in col.items():table[i,j]=v
    return table


def reduction(table):
    R,rank=table.rref()
    pivot=[]
    for i in range(rank):
        k=next(j for j in range((pivot[-1]+1 if pivot else 0),table.ncols()) if R[i,j])
        pivot.append(k)
    basis=fmpq_mat([[table[i,j] for j in pivot] for i in range(table.nrows())])
    coeffs=fmpq_mat([[R[i,j] for j in range(table.ncols())] for i in range(rank)])
    assert basis*coeffs==table
    assert all(R[i,j]==int(i==k) for i in range(rank) for k,j in enumerate(pivot))
    rank_square=sum(j<len(MASKS) for j in pivot)
    return pivot,coeffs,rank_square


def observations(types):
    m=moments(types)
    tags=[f"z0_{k}" for k in MASKS]
    return [{m(z,z):1} for z in tags]+[{m(0,z):1,m("u",z):-1} for z in tags]


def identities(pivot,reduced,available):
    """Generate the complete rational set of independent scientific affine equality witnesses."""
    out={}
    pivots=set(pivot)
    for types in CELLS:
        observed=observations(types)
        tag="d9_face_quartics_"+"_".join(types).replace(":","_")+"_"
        for j,f in enumerate(observed):
            if j in pivots:continue
            row=dict(f)
            for i,k in enumerate(pivot):
                coeff=reduced[i,j]
                if coeff:
                    c=Q(int(coeff.numerator),int(coeff.denominator))
                    for old,t in observed[k].items():
                        row[old]=row.get(old,0)-t*c
            row={k:v for k,v in row.items() if v}
            if row:
                assert row.keys()<=available
                out[tag+("square_" if j<len(MASKS) else "shell_")+str(MASKS[j%len(MASKS)])]=row
    return out


def star_relation(point):
    """The complement of the hub is the orthogonal sum A6+A1+A1."""
    obs=observations(CELLS[0])
    def sq(mask):
        k,=obs[mask-1]
        return point[k]
    return sq(447)-sq(191)-sq(319)-sq(384)+sq(63)+sq(128)+sq(256)
