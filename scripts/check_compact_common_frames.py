"""Exact interval test on the two physical D9 frames of a diameter.

Each box covers a continuum of contact magnitudes. All bounds use
outward integer arithmetic. Unresolved boxes are not realized pairs.
"""
from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import isqrt
import os
from pathlib import Path
import sys

from check_compact_axis_residual_budget import ROOT, inherited_lock

U = 10**6
V = U*U
HEAVY = isqrt(V//2)
N = tuple(range(1, 10))


def adjacent(i, j):
    i,j=sorted((i,j))
    return i+1==j<=7 or (i==7 and j>7)


def gram(i,j):
    """Twice the inverse unit Gram."""
    if i<=7 and j<=7:
        return 4*min(i,j)
    if min(i,j)<=7:
        return 2*min(i,j)
    return 9 if i==j else 7


C = [[gram(i,j) for j in range(10)] for i in range(10)]


def cross(a,b):
    return sum(v*w*C[i][j] for i,v in a for j,w in b)


def increase(room, linear, quadratic):
    """Ceiling of the nonnegative root in the grid units."""
    z=(isqrt(linear*linear+quadratic*room)-linear)//quadratic
    return z+int(z*(quadratic*z+2*linear)<room)


def maps(I,J):
    """All isometries of the shared original normals, in one orientation."""
    S = [i for i in N if i not in I]
    T = [i for i in N if i not in J]
    def signature(i, nodes):
        return sum(adjacent(i,k) for k in nodes)
    candidates = {i:[j for j in T if signature(i,S)==signature(j,T)] for i in S}
    S.sort(key=lambda i:len(candidates[i]))
    def visit(f):
        if len(f)==len(S):
            yield dict(f)
            return
        i=S[len(f)]
        for j in candidates[i]:
            if j not in f.values() and all(adjacent(i,k)==adjacent(j,l) for k,l in f.items()):
                f[i]=j
                yield from visit(f)
                del f[i]
    yield from visit({})


def intervals():
    # Enclosures of orders four through six, followed by a continuous tail.
    a = (U+isqrt(5*V))//4
    b = isqrt(3*V//4)
    return [(0,0),(U//2,U//2),(HEAVY,HEAVY+1),(a,a+1),(b,b+1),
            (900000,1000000),(1000000,4200000)]


BANDS=intervals()


def trim(x,y):
    if x>y:
        return None
    l=next((max(x,a) for a,b in BANDS if b>=x),None)
    u=next((min(y,b) for a,b in reversed(BANDS) if a<=y),None)
    return (l,u) if l is not None and u is not None and l<=u else None


def split(x,y):
    pieces=[(max(x,a),min(y,b)) for a,b in BANDS
            if a<=y and x<=b and not (b==U==x or a==U==y)]
    if len(pieces)>1:
        # Zero vs positive, then simple vs heavy, finite vs dotted.
        p = 1 if x<HEAVY else (len(pieces)-1 if y>U else len(pieces)//2)
        return [(x,pieces[p-1][1]),(pieces[p][0],y)]
    assert x<y
    m=(x+y)//2
    # Endpoints are real. When y=x+1 return the indivisible interval intact.
    assert m>x
    return [(x,m),(m,y)]


@lru_cache(maxsize=40000)
def lower(a):
    z = isqrt(max(0,(cross(a,a)-2*V)//2))
    if any(i!=1 and v for i,v in a):
        # T cannot be the pure first closer. Z1 <= sqrt(79/128)*h.
        s=sum(v*(2 if i<=7 else 1) for i,v in a)
        z=max(z,isqrt(64*s*s//79))
    return z


class Frames:
    def __init__(self,I,J,f,cap):
        self.I,self.J,self.f=I,J,f
        self.cap=cap # upper bound on twice d^2, d=cosh Delta
        self.edges=[(i,j) for i in I for j in J]
        self.sides=[]
        for A,B,F,swap in ((I,J,f,False),(J,I,{v:k for k,v in f.items()},True)):
            shared={i:tuple((l,U//2) for k,l in F.items() if adjacent(i,k)) for i in A}
            incident={i:[((j,i) if swap else (i,j),j) for j in B] for i in A}
            self.sides.append((A,shared,incident))
        self.stats=Counter()
        self.open=[]

    def bound(self,box):
        cap=self.cap
        hi2=cap*V
        lo2=2*121*V
        Qmax=hi2-2*V
        L,Upp=[],[]
        for A,shared,incident in self.sides:
            aa={i:shared[i]+tuple((j,box[e][0]) for e,j in incident[i] if box[e][0]) for i in A}
            bb={i:shared[i]+tuple((j,box[e][1]) for e,j in incident[i] if box[e][1]) for i in A}
            h={i:max(1720000 if shared[i] else U,lower(aa[i])) for i in A}
            v=tuple(h.items())
            q=cross(v,v)
            if q>Qmax:
                return 'energy'
            lo2=max(lo2,q+2*V)
            k={}
            for i in A:
                mx=h[i]+increase(Qmax-q,sum(C[i][j]*x for j,x in v),C[i][i])
                mx=min(mx,isqrt(max(0,(cross(bb[i],bb[i])-2*V)//2))+1,isqrt(cap*V*441//5000)+1)
                if mx<h[i]:
                    return 'wall_height'
                k[i]=mx
                # An acute finite heavy pair through one end obeys the seven-face radius bound.
                room=2*(V+mx*mx)-cross(aa[i],aa[i])
                if room<0:
                    return 'incidence'
                for e,j in incident[i]:
                    x,y=box[e]
                    if x>=HEAVY and y<=U and 10*h[i]*h[i]>cap*(V-x*x):
                        return 'ridge'
                    if x==y:
                        continue
                    total=sum(C[j][l]*t for l,t in aa[i])
                    reduced=trim(x,min(y,x+increase(room,total,C[j][j])))
                    if reduced is None:
                        return 'contact'
                    box[e]=reduced
            hi2=min(hi2,cross(tuple(k.items()),tuple(k.items()))+2*V)
            if lo2>hi2:
                return 'diameter'
            for i,j in combinations(A,2):
                # Twice h_i h_j equals beta_i (2C) beta_j plus the adjacency indicator.
                a=V if adjacent(i,j) else 0
                if (2*k[i]*k[j]<cross(aa[i],aa[j])+a or
                    2*h[i]*h[j]>cross(bb[i],bb[j])+a):
                    return 'pair'
            L.append((aa,h))
            Upp.append((bb,k))
        for t in (0,1):
            A,shared,incident=self.sides[t]
            aa,h=L[t]
            bb,k=Upp[t]
            v,w=tuple(L[1-t][1].items()),tuple(Upp[1-t][1].items())
            for i in A:
                if (cross(aa[i],v)**2>2*hi2*k[i]**2 or cross(bb[i],w)**2<2*lo2*h[i]**2):
                    return 'opposite_frame'
            # X_j=(Ch)_j/(sqrt(C_jj) d).
            def small(j,m):
                return (1000*sum(C[j][i]*k[i] for i in A))**2 <= m*m*C[j][j]*lo2
            def large(j,m):
                return (1000*sum(C[j][i]*h[i] for i in A))**2 >= m*m*C[j][j]*hi2
            if small(2,716) or large(1,786) or large(2,917) or (small(7,790) and small(8,740) and small(9,740)):
                return 'direction'
        return None

    def visit(self,box,limit,tolerance):
        if self.stats['nodes']>=limit or self.open:
            return
        self.stats['nodes']+=1
        for _ in range(3):
            before=dict(box)
            status=self.bound(box)
            if status:
                self.stats[status]+=1
                return
            if before==box:
                break
        need=None
        for A,shared,incident in self.sides:
            for i in A:
                edges=[e for e,j in incident[i]]
                if any(box[e][0]>=HEAVY for e in edges):
                    continue
                choices=[e for e in edges if box[e][1]>=HEAVY]
                if not choices:
                    self.stats['no_heavy']+=1
                    return
                if need is None or len(choices)<len(need):
                    need=choices
        if need is not None:
            current=dict(box)
            for e in need:
                x,y=current[e]
                child=dict(current)
                child[e]=(HEAVY,y)
                self.visit(child,limit,tolerance)
                if x>U//2:
                    break
                current[e]=(x,U//2)
            return
        e=max(self.edges,key=lambda e:box[e][1]-box[e][0])
        x,y=box[e]
        if y-x<=tolerance:
            self.open.append({str(i)+str(j):v for (i,j),v in box.items()})
            return
        for piece in split(x,y):
            child=dict(box)
            child[e]=piece
            self.visit(child,limit,tolerance)

    def run(self,limit,tolerance):
        box={e:(0,4200000) for e in self.edges}
        self.visit(box,limit,tolerance)
        return not self.open and self.stats['nodes']<limit


def scan(n,args):
    # Leaf exchange is independent at either end. The two ends can be swapped.
    domain=[I for I in combinations(N,n) if min(I)<=3 and max(I)>=5 and not (9 in I and 8 not in I)]
    remaining=[]
    counts=Counter()
    branches=Counter()
    for idx,I in enumerate(domain):
        for J in domain[idx:]:
            for f in maps(I,J):
                counts['identifications']+=1
                frame=Frames(I,J,f,args.cap)
                resolved=frame.run(args.nodes,args.width)
                branches.update(frame.stats)
                if not resolved:
                    remaining.append(dict(I=I,J=J,shared_map={str(k):v for k,v in f.items()},
                                          unresolved=frame.open,nodes=frame.stats['nodes']))
                else:
                    counts['excluded']+=1
    print(n,dict(counts),dict(branches),'unresolved',len(remaining),flush=True)
    return dict(sizes=n,counts=dict(counts),branches=dict(branches),remaining=remaining)


def main():
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,solver_gate as gate
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--missing',default='2,3,4')
    parser.add_argument('--cap',type=int,default=375)
    parser.add_argument('--nodes',type=int,default=3000)
    parser.add_argument('--width',type=int,default=100)
    args=parser.parse_args()
    sizes=list(map(int,args.missing.split(',')))
    assert sizes and set(sizes)<={2,3,4} and 242<args.cap<=375 and 1<=args.width<10000 and args.nodes>0
    out=args.out.resolve()
    assert not out.exists() and out.parent==ROOT/"results"
    paths=[Path(__file__).resolve()]+[ROOT/"research/global_formulation"/n for n in (
        "compact_d9_overlap.md","compact_d9_opening_rows.md","compact_hub_circuit.md",
        "compact_jung_contact_gap.md","compact_high_second_hub.md","compact_second_pair.md",
        "compact_d9_second_bond_gap.md","compact_tip_circuits.md","compact_surviving_openings.md",
        "compact_mixed_overlap.md","compact_diameter_pair.md","compact_common_frames.md")]
    pins={str(p.relative_to(ROOT)):gate.file_digest(p) for p in paths}
    result=[scan(n,args) for n in sizes]
    assert all(gate.file_digest(ROOT/k)==v for k,v in pins.items())
    complete=all(not v['remaining'] for v in result)
    conic.write_json(out,dict(status="ALL_REQUESTED_IDENTIFICATIONS_EXCLUDED" if complete else "UNRESOLVED_IDENTIFICATIONS",
        source_sha256=pins,unit=U,twice_cosh_squared_upper=args.cap,requested_missing=sizes,
        width=args.width,nodes_per_identification=args.nodes,comparisons=result,
        scientific_model_changed=False,accepted_bounds_changed=False))


if __name__=="__main__":
    main()
