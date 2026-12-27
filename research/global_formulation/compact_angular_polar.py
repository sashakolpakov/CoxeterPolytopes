"""Incidence and polar inequalities on every subset of a group simplex."""
from functools import lru_cache
from fractions import Fraction as Q
from itertools import combinations
from . import compact_angular_perspective as side,compact_angular_incidence as mark
from . import compact_angular_groups as gr,compact_angular_model as am,compact_endpoint_reach as core
from .compact_angular_model import join,up,down
from .compact_distances import O,Z,HALF,Row,root
DESCRIPTION="research/global_formulation/compact_angular_polar.md"


@lru_cache(None)
def inverse(A):
    """A has its marked sides first. Caller passes the normalized Schur Gram."""
    I=range(len(A))
    L=[[O if i==j else -A[i][j] for j in I]+[Q(i==j) for j in I] for i in I]
    for i in I:
        x=L[i][i]
        assert (x>0 if i<len(A)-1 else x<0),(x,A)
        L[i]=[y/x for y in L[i]]
        for j in I:
            if j!=i and L[j][i]:
                L[j]=[y-L[j][i]*w for y,w in zip(L[j],L[i],strict=True)]
    M=tuple(tuple(-x for x in row[len(A):]) for row in L)
    assert all(M[i][j]==M[j][i] and M[i][j]>0 for i in I for j in I)
    return M


@lru_cache(None)
def dual(A,J):
    # Use a standard labelling even when the retained side indices are interleaved.
    I=tuple(range(len(J)))
    D=core.sub(A,J+tuple(i for i in range(len(A)) if i not in J))
    k=tuple(map(tuple,gr.cosine_table(D,I)))
    return k,inverse(k)


def inequalities(p):
    """Every nonsingleton subset is a simplex after projecting off the other sides."""
    out={}
    for g,(a,A) in enumerate(gr.catalog()):
        S=tuple(range(a+1))
        if len(A)==2:
            assert a==1 and A[0][1]==core.DOT
            continue
        W={frozenset(B):p.V[gr.weight_key(g,B)] for B in gr.walks.subsets(S) if len(B)<=a}
        @lru_cache(None)
        def z(J):
            return gr.sumrow(r for B,r in W.items() if B.isdisjoint(J))
        for J in gr.walks.subsets(S):
            if len(J)<3:
                continue
            J=tuple(J)
            k,M=dual(A,J)
            name=join("polar",g,"".join(map(str,J)))
            I=tuple(range(len(J)))
            m=z(J)
            b=[z(tuple(j for j in J if j!=i))-m for i in J]
            weights=[(O,)*len(J),tuple(O/up(root(M[i][i],True)) for i in I)]
            for c,t in enumerate(weights):
                u=[up(sum((M[i][j]*t[j] for j in I),Z)/t[i]) for i in I]
                out[join(name,"height",c)]=gr.sumrow(x*b[i] for i,x in enumerate(u))-m
            plus=[up(M[i][i])*b[i] for i in I]
            for i,j in combinations(I,2):
                w=k[i][j]
                if not w:
                    plus.append(up(M[i][j])*(b[i]+b[j]))
                else:
                    cij=z(tuple(v for v in J if v not in (J[i],J[j])))-m-b[i]-b[j]
                    plus.append(up(M[i][j]*(1-w*w)/w)*cij-down(M[i][j]*w)*(b[i]+b[j]))
                    out[join(name,"contact",i,j)]=cij-down(w*w/(1-w*w))*(b[i]+b[j])
            out[join(name,"pairs")]=gr.sumrow(plus)-m
    return out


from . import compact_angular_turn as turn


def add(p):
    p.registry="group_duals"
    mark.add(p)
    for k,r in inequalities(p).items():
        p.ge(k,r)
    turn.add(p)


def make(n,mode):
    assert n in (9,10)
    p=side.make(n,mode)
    add(p)
    return p


def finish(p):
    P,obj=side.finish(p)
    P["metadata"].update(actual_polytope_lift=DESCRIPTION,uniform_strengthening_level=p.level+4)
    P["variables"]=sorted(P["variables"],key=lambda t:0 if t.startswith("reversed_") else 1)
    return P,obj


def measured_control(fixture):
    class Replay:
        @staticmethod
        def example():
            return sample
        inverse=staticmethod(fixture.inverse)
    sample=fixture.example()
    p,F,d,total,stats=side.measurements(Replay)
    add(p)
    turn.measure(Replay,p,F,d)
    stats.update(measured8=side.default_check(p,F,d,total))
    stats["polar_rows"]=len(inequalities(p))
    return stats
