"""Distribution-free coupling between every actual half-edge time and the common axial direction."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import comb

from . import compact_half_edge_support as half, compact_wall_flow as flow
from .compact_nine_traces import trace_forms

NOTE="research/global_formulation/compact_edge_axial_rows.md"
CENTER=Q(3,4)
CUT=Q(4,5)
TANGENT=Q(1,20)


def add(*terms):
    out=defaultdict(Q)
    for c,z in terms:
        for k,v in z.items():
            out[k]+=c*v
    return {k:v for k,v in out.items() if v}


def axis_data(frame,C,i,kind,j):
    def variable(name):return {name:1}
    root=f"{kind}_{j}"
    n,w,t,y,tt,third=[variable(k) for k in ("N_"+kind,"W_"+root,"T_"+root,"Y_"+root,
        f"time_product_{root}_{j}","angle_third_"+root)]
    s2=add((Q(1,4),tt))
    s=[add((1,n),(-1,y),(-1,s2)),add((Q(1,2),t),(-1,third)),s2,third,
       add((1,y),(-1,s2)),add((1,w),(-Q(1,2),t),(-1,third))]
    tag="flow_"+frame.replace(":","_")+"_square_"
    square=add(*[(C[i][k]*C[i][l]/C[i][i],variable(tag+f"{min(k,l)}_{max(k,l)}")) for k,l in product(range(9),repeat=2)])
    return n,w,variable("X_"+root),square,s


def packets(lo,hi,s):
    dt=hi-lo
    D=[Q(1),Q(0),Q(2),Q(0),Q(1)]
    coeff=[sum(D[k]*comb(k,j)*lo**(k-j)*dt**j for k in range(j,5)) for j in range(5)]
    out=[]
    for k in range(5):
        d=sum(coeff[j]*Q(comb(k,j),comb(4,j)) for j in range(k+1))
        assert d>0
        poly=[Q(0)]*5
        for a in range(k+1):
            for b in range(5-k):
                poly[a+b]+=comb(4,k)*comb(k,a)*comb(4-k,b)*(-lo)**(k-a)*hi**(4-k-b)*(-1)**b/dt**4
        out.append(add(*[(d*p,s[n+1]) for n,p in enumerate(poly)],*[(-CUT*d*p,s[n]) for n,p in enumerate(poly)]))
    return out


def build(available):
    rows=[]
    bounds=half.support()
    for frame,C in trace_forms()[2].items():
        for kind,axes in flow.components(frame):
            for i,j in axes:
                mass,w,x,square,s=axis_data(frame,C,i,kind,j)
                lo,hi=bounds[kind,j]
                tag=f"edge_axial_{kind}_{j}_"
                # Every degree-three square under dw/(1+w²)^2 is nonnegative.
                # Replacing its last Hankel diagonal by a proved upper bound preserves PSD.
                upper=add((1,square),(-2*lo,x),(2*lo,w),(-1,s[2]),(-2,s[4]))
                values=[*s,upper]
                rows.append(dict(name=tag+"shifted_hankel",entries=[[values[a+b] for b in range(4)] for a in range(4)]))
                polynomial=[int(k==2)+2*int(k==4)-comb(6,k)*(-CENTER)**(6-k) for k in range(6)]
                certificate=add((1,square),*[(-c,s[k]) for k,c in enumerate(polynomial)])
                rows.append(dict(name=tag+"cubic_square",entries=[[certificate]]))
                p=packets(lo,hi,s)
                for start in range(5):
                    # Cauchy majorant for E[(x-CUT)_+] and Bernstein minorant for E[(w-CUT)_+].
                    d=TANGENT
                    row=add((1,square),(2*d-2*CUT,x),((CUT-d)**2,mass),*[(-4*d,t) for t in p[start:]])
                    rows.append(dict(name=tag+"positive_part_"+str(start),entries=[[row]]))
    assert len(rows)==126 and len({r["name"] for r in rows})==126
    keys = set(available)
    assert all(f.keys()<=keys for row in rows for line in row["entries"] for f in line)
    return rows
