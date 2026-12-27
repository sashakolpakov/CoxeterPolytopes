"""Integer rank packing after marking one native component occurrence.

Remove one occurrence of U from a forest of rank R. Its partners form a
partition of C=R-r_U. If rank h has price w[h] and D(C) is the maximum
price of any partition of C, then D(C) M_U >= sum_V w[r_V] P_UV.
Integrate each occurrence with weight 1/f2 at finite vertices and V_v/f2
at cusps. Mark repeated factors separately. All native types are allowed.
The argument is uniform in R; the current tables specialize to n=57.
"""
from fractions import Fraction as F
from functools import cache
from math import gcd

from . import component_partner_psd as moments, conic, marked_wall_partners as partners

BANK = "conditional_partner_packing"
SOURCES = (*moments.SOURCES, "research/global_formulation/conditional_partner_packing.py")


def _support(prices):
    values = [0]
    for total in range(1,len(prices)+1):
        values.append(max(values[total-h]+prices[h-1] for h in range(1,total+1)))
    return values[-1]


@cache
def _arcs(capacity):
    from scipy.sparse import coo_matrix
    rows,cols,coeff = [],[],[]
    index = 0
    for end in range(1,capacity+1):
        for size in range(1,end+1):
            rows.extend((index,index))
            cols.extend((size-1,capacity+end-1))
            coeff.extend((1,-1))
            if end>size:
                rows.append(index)
                cols.append(capacity+end-size-1)
                coeff.append(1)
            index += 1
    return coo_matrix((coeff,(rows,cols)),shape=(index,2*capacity)).tocsr()


def _propose(mass,counts):
    import numpy as np
    import scipy.optimize as opt
    from warnings import catch_warnings, filterwarnings
    capacity = len(counts)
    matrix = _arcs(capacity)
    cost = [-float(q/mass) for q in counts]+[0]*(capacity-1)+[1]
    with catch_warnings():
        filterwarnings("ignore",message="Unrecognized options detected.*",category=opt.OptimizeWarning)
        result = opt.linprog(cost,A_ub=matrix,b_ub=np.zeros(matrix.shape[0]),
                             bounds=[(-1,1)]*capacity+[(None,None)]*capacity,method="highs-ds",
                             options={"threads":1})
    if not result.success:
        raise RuntimeError("Conditional partition price LP: "+result.message)
    if result.fun>=-1e-9:
        return []
    proposals = set()
    for scale in (8,64,512,65536):
        values = tuple(int(round(scale*w)) for w in result.x[:capacity])
        divisor = gcd(*values)
        if divisor:
            proposals.add(tuple(w//divisor for w in values))
    return sorted(proposals,key=lambda p:(max(map(abs,p)),p))


def _conditional(forms,types,index,prices):
    row = conic.times(_support(prices),forms[0,index])
    for j,t in enumerate(types,1):
        if t[1]>len(prices) or not prices[t[1]-1]:
            continue
        price = prices[t[1]-1]
        partners._axpy(row,-price,forms[min(index,j),max(index,j)])
        if j==index:
            partners._axpy(row,price,forms[0,index])
    return row


def price(parent,point):
    rows,diagnostics = [],{}
    for side,pop,unit,rank in moments._sides(parent):
        forms,matrix,types = moments._side(parent,side,pop,unit,rank,point)
        examined,found = 0,0
        for i,t in enumerate(types,1):
            capacity = rank-t[1]
            mass = matrix[0][i]
            if mass<=0 or capacity<2:
                continue
            counts = [F(0)]*capacity
            for j,v in enumerate(types,1):
                if v[1]<=capacity:
                    counts[v[1]-1] += matrix[i][j]-(mass if i==j else 0)
            if sum((h*q for h,q in enumerate(counts,1)),F(0))!=capacity*mass:
                raise ValueError("Conditional rank identity failed")
            examined += 1
            for prices in _propose(mass,counts):
                bound = _support(prices)
                slack = bound*mass-sum((a*b for a,b in zip(prices,counts,strict=True)),F(0))
                if slack>=0:
                    continue
                row = _conditional(forms,types,i,prices)
                if conic.value(row,point)!=slack:
                    raise ValueError("Partner price differs in original coordinates")
                rows.append((f"{BANK}_{side}_{t[0]}{t[1]}",row,
                             dict(side=side,type=list(t),prices=prices,bound=bound,source_slack=slack)))
                found += 1
                break
        diagnostics[side] = dict(positive_mass_types_tested=examined,exact_separations=found)
    return rows,diagnostics


def verify(parent,point,rows):
    for side,pop,unit,rank in moments._sides(parent):
        forms,_,types = moments._side(parent,side,pop,unit,rank,point)
        for label,row,proof in rows:
            if proof["side"]!=side:
                continue
            t = tuple(proof["type"])
            prices = proof["prices"]
            if (label!=f"{BANK}_{side}_{t[0]}{t[1]}" or len(prices)!=rank-t[1]
                    or any(type(w) is not int for w in prices) or _support(prices)!=proof["bound"]):
                raise ValueError("Invalid conditional partition parameters")
            if _conditional(forms,types,types.index(t)+1,prices)!=row:
                raise ValueError("Invalid conditional partition row")
            slack = conic.value(row,point)
            if slack>=0 or slack!=F(proof["source_slack"]):
                raise ValueError("Invalid separating slack")
    if any(p["side"] not in ("finite","ideal") for _,_,p in rows):
        raise ValueError("Unknown population in partner test")


def local_checks():
    prices=(0,1,0,0,0)
    if _support(prices)!=2 or _support(prices)-F(5,2)!=F(-1,2):
        raise ValueError("Fractional partner histogram passed integer packing")
    from itertools import combinations_with_replacement
    types=[("A",1),("D",4)]
    counts=[2,1]
    forms={(0,1):{"":F(2)},(0,2):{"":F(1)}}
    for i,j in combinations_with_replacement((1,2),2):
        forms[i,j]={"":F(counts[i-1]*counts[j-1])}
    for i,(_,r) in enumerate(types,1):
        for signs in ((1,0,-1,2,0),(-1,2,1,-2,0)):
            w=signs[:6-r]
            literal=counts[i-1]*(_support(w)-sum((m-int(j==i))*w[s-1] for j,((_,s),m)
                    in enumerate(zip(types,counts,strict=True),1) if s<=6-r))
            if literal<0 or _conditional(forms,types,i,w).get("",0)!=literal:
                raise ValueError("Repeated conditional component was counted incorrectly")
    return dict(full_partition_bound=True,fractional_counterexample="-1/2",repeated_mark_checked=True)
