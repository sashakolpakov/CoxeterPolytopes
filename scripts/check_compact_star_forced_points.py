"""Test the polyhedron forced by nonnegative combinations of the eighteen retained normals."""

from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
import sys

from flint import arb, arb_mat, ctx, fmpq_mat
import numpy as np
from scipy.optimize import minimize

from build_compact_radial_reflected_corners import digest, scalar
from solve_compact_distance_lp import ROOT, inherited_lock


def points(family, shape, metric):
    G = fmpq_mat([[str(x) for x in row] for row in metric(family)])
    C = G.inv()
    lengths = [arb(C[i,i]).sqrt() for i in range(9)]
    t = [None if x is None else scalar(Fraction(x)) for x in shape["rational_tanh_lengths"]]
    if family == "D9":
        t[1] = arb(C[0,1])/(lengths[0]*lengths[1]*t[0])
    h = [(1-a*a).sqrt() for a in t]
    W = [[arb(0)] + [arb(int(i==j)) for j in range(9)] for i in range(9)]
    W.extend([[t[i]/h[i]]+[-arb(C[j,i])/(lengths[i]*h[i]) for j in range(9)] for i in range(9)])
    W = arb_mat(W)
    gram = arb_mat(18,18)
    for i in range(9):
        for j in range(9):
            gram[i,j] = arb(G[i,j])
            gram[i,9+j] = gram[9+j,i] = -1/(lengths[i]*h[i]) if i==j else 0
            if i==j:
                gram[9+i,9+j] = 1
            elif family=="D9" and {i,j}=={0,1}:
                gram[9+i,9+j] = 0
            else:
                gram[9+i,9+j] = (arb(C[i,j])/(lengths[i]*lengths[j])-t[i]*t[j])/(h[i]*h[j])
                assert gram[9+i,9+j] < -1
        assert gram[i,9+i] < -1
    caps = [(),*((i+9,) for i in range(9))]
    if family=="D9":
        caps.append((9,10))
    marks,values = [],[]
    central = 0
    # S is a set of old simplicial normals and mutually orthogonal pure caps.
    # Keep just positive projection coefficients so inactive summands occur once.
    for mask in range(1<<9):
        old = [i for i in range(9) if mask&(1<<i)]
        inv = arb_mat(fmpq_mat([[G[i,j] for j in old] for i in old]).inv()) if old else None
        for j in range(18):
            if j in old:
                continue
            if old:
                col = inv * arb_mat([[-gram[i,j]] for i in old])
                weights = [col[i,0] for i in range(len(old))]
                if any(a==0 for a in weights):
                    continue
                assert all(a>0 for a in weights)
            else:
                weights = []
            for group in caps:
                if j in group or any(k-9 in old or gram[k,j]==0 for k in group):
                    continue
                if j<9 and j+9 not in group or j>=9 and j-9 not in old and not group:
                    continue
                retained = [*old,*group]
                coeff = [*weights,*(-gram[k,j] for k in group)]
                norm = -1-sum(a*gram[k,j] for k,a in zip(retained,coeff,strict=True))
                assert norm>0
                raw = arb_mat([[W[j,c]+sum(a*W[k,c] for k,a in zip(retained,coeff,strict=True))
                                for c in range(10)]])
                # Equal to v iff the numerator has no spatial component. The
                # old normals are independent and a cap has the unique expansion
                # -C[:,i]/(sqrt(Cii)*h_i) in their spatial basis.
                if all(raw[0,c].contains(0) for c in range(1,10)):
                    # Equality is symbolic for points in a complete spherical
                    # component: projections onto its full old span leave time.
                    component = {i for i in range(9) if C[i,j-9]!=0} if j>=9 else set()
                    if j>=9 and not group and set(old)==component:
                        central += 1
                        continue
                    raise AssertionError(("unclassified coincident point", j, retained))
                normal = norm.sqrt()
                values.append([raw[0,c]/normal for c in range(10)])
                assert values[-1][0]>1
                marks.append([j,retained])
    return marks,values,arb_mat(G),central


def vector_test(H, times, G, scales, marks):
    # The minimum-norm point of the convex hull supplies either a strict
    # obstruction or a separating centre. Floats select weights only.
    rows = arb_mat([[H[i,j]/scales[i] for j in range(9)] for i in range(len(marks))])
    values = np.array([[float(rows[i,j].mid()) for j in range(9)] for i in range(len(marks))])
    metric = np.array([[float(G[i,j]) for j in range(9)] for i in range(9)])
    A = values @ np.linalg.cholesky(metric)
    active = [int(np.argmin((A*A).sum(axis=1)))]
    weights = np.ones(1)
    for _ in range(150):
        M = A[active] @ A[active].T
        fit = minimize(lambda x:(x@M@x/2,M@x),weights,jac=True,method="SLSQP",
                       bounds=[(0,1)]*len(active),
                       constraints=[dict(type="eq",fun=lambda x:np.sum(x)-1,jac=lambda x:np.ones(len(x)))],
                       options=dict(maxiter=120,ftol=1.e-13))
        weights = np.maximum(0,fit.x)
        weights /= weights.sum()
        z = weights @ A[active]
        idx = int(np.argmin(A @ z))
        if z@z < 1-1.e-8 or (A[idx]@z) > np.linalg.norm(z)+1.e-8 or idx in active:
            break
        active.append(idx)
        weights = np.append(weights,0)
    terms = [(idx,int(round(w*10**10))) for idx,w in zip(active,weights,strict=True) if w>1.e-10]
    total = sum(w for idx,w in terms)
    z = arb_mat([[sum(w*rows[idx,j] for idx,w in terms)/total for j in range(9)]])
    dual = G*z.transpose()
    norm2 = (z*dual)[0,0]
    if norm2<1:
        return dict(status="excluded",one_minus_squared_norm=str(1-norm2),terms=[[marks[i],w] for i,w in terms])
    dots = rows*dual
    gap = min(dots[i,0] for i in range(len(marks)))-norm2.sqrt()
    if gap>0:
        return dict(status="strict_common_vector",least_dot_minus_norm=str(gap),
                    terms=[[marks[i],w] for i,w in terms])
    return dict(status="undecided")


def conflict_triangle(H, times, G, marks):
    B = np.array([[float(H[i,j].mid()) for j in range(9)] for i in range(len(times))])
    t = np.array([float(x.mid()) for x in times])
    g = np.array([[float(G[i,j]) for j in range(9)] for i in range(9)])
    z = np.sqrt(t-1)
    adj = B@g@B.T < np.outer(t-1,t-1)-2*np.outer(z,z)-1.e-7
    for i in range(len(t)):
        for j in np.flatnonzero(adj[i,:i]):
            for k in np.flatnonzero(adj[i,:j]&adj[j,:j]):
                ids = [i,int(j),int(k)]
                gaps = []
                for a,b in combinations(ids,2):
                    prod = sum(H[a,p]*sum(G[p,q]*H[b,q] for q in range(9)) for p in range(9))
                    x,y = times[a]-1,times[b]-1
                    gaps.append(x*y-2*(x*y).sqrt()-prod)
                if min(gaps)>0:
                    return dict(vertices=[marks[p] for p in ids],margins=list(map(str,gaps)))
    return None


def main():
    inherited_lock()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation.compact_diameter_pair import metric
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    out = (ROOT/parser.parse_args().out).resolve()
    if not __debug__ or out.parent!=ROOT/"results" or out.exists():
        raise ValueError("Use enabled assertions and a fresh output in results.")
    ctx.prec = 240
    src = ROOT/"results/compact_nine_diameter_cap_stars_20261226.json"
    donor = json.loads(src.read_bytes())
    assert donor["metric_source_sha256"]==digest(ROOT/"research/global_formulation/compact_diameter_pair.py")
    result = {}
    for family,data in donor["endpoint_types"].items():
        marks, coords, G, central = points(family,data["pure_closer_shape"],metric)
        H = arb_mat([x[1:] for x in coords])
        times = [x[0] for x in coords]
        folded = []
        for x in times:
            if x < 2:
                folded.append(x-1)
            elif x>2:
                folded.append((x*x/2-1).sqrt())
            else:
                excess = ((x-2)+abs(x-2))/2
                folded.append(x-1-excess*excess/(2*(x-1+(x*x/2-1).sqrt())))
        ordinary = vector_test(H,times,G,[x-1 for x in times],marks)
        joint = vector_test(H,times,G,folded,marks)
        triangle = conflict_triangle(H,times,G,marks)
        result[family] = dict(noncentral_generator_records=len(coords),central_records=central,
                              ordinary_centre=ordinary,folded_centre=joint,conflict_triangle=triangle)
        print(family,len(coords),ordinary["status"],joint["status"],"conflict triangle",bool(triangle),flush=True)
    with out.open("x") as stream:
        json.dump(dict(cases=result,source_sha256=digest(src),checker_sha256=digest(Path(__file__))),stream,indent=2)
        stream.write("\n")


if __name__=="__main__":
    main()
