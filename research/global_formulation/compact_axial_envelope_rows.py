"""Diameter opening intervals and the fourth moments of all D9 wall and edge directions."""
from collections import defaultdict
from fractions import Fraction as Q

from .compact_all_label_radius import FAMILIES
from .compact_nine_traces import trace_forms
from .compact_transverse_neighbour_cut import moments


def polynomial(upper, endpoint, pivot):
    # The coefficient of x^3 vanishes, so only degrees 0,1,2,4 are needed.
    coefficients = [1]
    for a,b in ((-endpoint,1),(-pivot,1),(-pivot,1),(endpoint+2*pivot,1)):
        new = [Q(0)]*(len(coefficients)+1)
        for j,c in enumerate(coefficients):
            new[j] += a*c
            new[j+1] += b*c
        coefficients = new
    assert coefficients[3] == 0
    return [(-v if upper else v) for v in coefficients]


def build(available, receipt):
    C = trace_forms()[2]["D9"]
    out = []
    for types in FAMILIES:
        if types[0] != "D9":
            continue
        m = moments(types)
        tag = "_".join(types).replace(":", "_")
        for i in range(9):
            for kind,mask in (("height",1<<i),("axial",511-(1<<i))):
                name = kind + str(i)
                rc = receipt["records"][name]
                z = "z0_"+str(mask)
                diag = C[i][i]
                if kind == "height":
                    direction = [Q(j==i) for j in range(9)]
                    fourth = {m(z,z):1}
                else:
                    direction = C[i]
                    fourth = {m(0,0):diag**2, m("u","u"):diag**2, m(z,z):diag**2,
                              m(0,"u"):-2*diag**2, m(0,z):-2*diag**2, m("u",z):2*diag**2}
                for side in ("lower","upper"):
                    limit = Q(rc[side])
                    pivot = Q(round(Q(rc[side+"_pivot"])*10**6),10**6)
                    assert limit>=0 and pivot>=0
                    constant,linear,square,_,quartic = polynomial(side=="upper",limit,pivot)
                    e = defaultdict(Q,{m(0,0):constant})
                    for j,c in enumerate(direction):
                        e[m(0,2+j)] += linear*c
                        for k,d in enumerate(direction):
                            e[m(2+j,2+k)] += square*c*d
                    for key,v in fourth.items():
                        e[key] += quartic*v
                    e = {key:v for key,v in e.items() if v}
                    assert set(e) <= available
                    out.append(dict(name=f"d9_axial_fourth_{tag}_{name}_{side}",entries=[[e]]))
    assert len(out)==72
    return out
