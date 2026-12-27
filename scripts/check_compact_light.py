"""Low rank-three and rank-four components, including separated ties.

A component below sqrt(2)-1 has a common opposite for at least two axes.
Check the tilt of any additional contact, and print the full catalogue
of walls that can close two or more axes in this range.
"""
from fractions import Fraction as Q
from itertools import combinations
from check_compact_projection import lo, hi, T
from check_compact_component import Component, S, floor, ceil, diagrams, native
from check_compact_common_walls import F
from check_compact_three_small import H

price = Q('.414214')  # outward cap for sqrt(2)-1
one = Q(1)
half = Q(1,2)
zero = Q(0)


def tilt(k2,l,a,b):
    # Concavity in h of this lower bound on m.
    def M(h):
        return (lo(k2*(1+h-l*l))+l*lo(1-k2))**2
    L,U = Q(3,2),Q(9,2)
    cap = H(price)
    assert M(L)>Q(7,8)*L and 7>cap
    assert U+k2/(1-k2)>cap
    assert M(L)>a*L+b and M(U)>a*U+b
    assert (a+b+2*lo(b))/(1-a)>cap


def triple():
    tilt(Q(1,3),Q(1,3),Q(5,12),Q('.716'))
    tilt(Q(3,8),Q(1,4),Q(7,16),Q('.660'))
    # Dotted pair and nonright pair, including the two outside axes.
    assert F(Q(5,6))>price
    k = lo(Q(1,3))
    assert 2*(k+Q(1,4))/((1-k)*Q(3,4))>H(price)
    # The minimum of y/(1-y)+1/(2y-1) on (1/2,1) is 2+2 sqrt(2).
    assert 2+2*hi(2)<H(price) and hi(2)-1<price
    # H(sqrt(2)-1)=2+2sqrt(2) exactly.


def shells(r,kind,edges,cap=price):
    d = Component(r,kind,edges,cap,10,all_ties=True)
    for w in native(edges,r):
        d.wall(w)
    return d


def ties(d):
    # Collect every set of disjoint tied axes whose local bounds
    # are below the chosen budget. Identical supports cannot recur.
    def build(i,used,axes,chosen):
        b = {e:max([d.edgeval[e]]+[w[-1].get(e,0) for w in chosen])
             for e in d.a if all(not set(e)<=set(w[0]) for w in chosen)}
        value = d.bound(axes,b)
        if chosen and value<ceil(d.budget):
            yield chosen,value
        for j in range(i,len(d.candidates)):
            wall = d.candidates[j]
            if not used.isdisjoint(wall[0]):
                continue
            if any(not d.coexist(wall,old) for old in chosen):
                continue
            new = tuple(map(max,axes,wall[1]))
            yield from build(j+1,used.union(wall[0]),new,chosen+(wall,))
    yield from build(0,set(),(0,)*d.r,())


def main():
    triple()
    for r in (3,4):
        for kind,edges in diagrams(r):
            d = shells(r,kind,edges)
            if kind=='D':
                assert r==4  # no tie gives K^2=1/2 exactly on every bond
            elif kind!='A':
                assert d.bound((0,)*r,d.edgeval)>=ceil(price)
            print(kind+str(r),len(d.candidates),flush=True)
            for walls,lower in ties(d):
                print(lower,tuple((w[0],w[2],floor(w[3][0]),floor(w[4])) for w in walls),flush=True)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
