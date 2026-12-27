"""Two very short orthogonal singleton edges cannot occur at the marked D6 fork."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement,product

from . import compact_diameter_pair as pair
from . import compact_transverse_neighbour_cut as fork

NOTE="research/global_formulation/compact_transverse_singleton_neighbours.md"
ETA=Q(1,100)


def build(registered):
    blocks=[]
    allowed=set(registered["variables"])
    for types in combinations_with_replacement(pair.TYPES,2):
        m=fork.moments(types)
        penalty=defaultdict(Q,{m(0,0):-1})
        def square(k,v,weight):
            penalty[m(k,k)]+=weight
            penalty[m(0,k)]-=2*v*weight
            penalty[m(0,0)]+=v*v*weight
        for k,v in (("a",fork.A0),("b",fork.A0),(1,fork.R0)):
            square(k,v,1/ETA**2)
        for i,j in combinations(range(9),2):
            square(f"c{i}_{j}",Q(int((i,j) in fork.BONDS),2),100)
        for i,j in combinations((6,7,8),2):
            row=penalty.copy()
            for k in (i,j):
                for end in ("x","y"):
                    row[m(0,end+str(k))]+=25
            e={k:v for k,v in row.items() if v}
            assert set(e)<=allowed
            tag="_".join(types).replace(":","_")
            blocks.append(dict(name=f"transverse_singleton_neighbours_{tag}_{i}_{j}",entries=[[e]]))
    return blocks


def control():
    from flint import fmpq_mat
    A=fmpq_mat([[str(Q(int(i==j))-Q(int(tuple(sorted((i,j))) in fork.BONDS),2))
                  for j in range(6)] for i in range(6)])
    C=A.inv()
    diag=[Q(str(C[i,i])) for i in range(6)]
    assert diag==[2,4,6,8,3,3] and min(Q(str(C[i,j])) for i,j in combinations(range(6),2))==1
    assert min(diag)/2+Q(1,2)>Q(101,100)
    assert (1-Q(22,49)**2/2)**2>Q(4,5)
    # Lower and upper bounds for squared contacts. None denotes an unbounded upper limit.
    bands={"0":(0,0),"3":(Q(1,4),Q(1,4)),"4":(Q(1,2),Q(1,2)),
           "5":(Q(13,20),Q(2,3)),"6":(Q(3,4),Q(3,4)),"large":(Q(4,5),1),"dotted":(1,None)}
    assert Q(11,5)**2<5<Q(7,3)**2   # gives 13/20 < (3+sqrt(5))/8 < 2/3
    retained=0
    checked=0
    for d,label in [(0,"0")]+[(k,key) for k in sorted(set(diag)) for key in bands if key!="0"]:
        for a,b,c in product(bands,repeat=3):
            terms=[(d,label),(1,a),(1,b),(1,c)]
            lower=sum(v*bands[key][0] for v,key in terms)
            if all(bands[key][1] is not None for v,key in terms):
                upper=sum(v*bands[key][1] for v,key in terms)
            else:
                upper=None
            checked+=1
            if (upper is not None and upper<=1) or lower>=Q(101,100):
                continue
            assert d==0 and sorted((a,b,c))==["0","0","dotted"]
            retained+=1
    assert retained==3
    amax,amin=fork.A0+ETA,fork.A0-ETA
    rmax=fork.R0+ETA
    height=Q(1,25)
    num=2*amax*height
    den=2*amin*amin-2*rmax*(amax*amax+height*height)
    assert den>0 and (num/den)**2<Q(1,101)
    return dict(endpoint_sinh_threshold=Q(1,10),two_D6_support_floor=Q(3,2),
                classified_intervals=checked,surviving_sites=retained,cap_square_upper=(num/den)**2,
                necessary_squared_tanh=Q(1,101),verified_inverse_diagonal=diag)
