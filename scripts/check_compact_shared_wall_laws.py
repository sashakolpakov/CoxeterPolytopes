"""Test one common D9 shared-wall occupation on the three measured edge lengths."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

from flint import arb, ctx, fmpq
import numpy as np

from solve_compact_distance_lp import ROOT, inherited_lock

sys.path.insert(0, str(ROOT))
from research.global_formulation import conic


BASE = ROOT / "results/compact_distance_20261223/n9/radialSphere1sdp"
MASS = "flow_D9_wall_6_0_mass"


def ball(x):
    return arb(fmpq(x.numerator, x.denominator))


def atom(label):
    g = (arb(1) / 2).sqrt() if label == 4 else (1 + arb(5).sqrt()) / 4
    h2 = 4*g*g + 4*g + arb(1)/2
    t1 = ((2*g+1)**2 / (2*h2)).sqrt()
    t2 = 1 / (arb(2).sqrt()*t1)
    t3 = (6*h2).sqrt() / (4*g+3)
    t = [t1, t2, t3]
    r = [(1-v*v).sqrt() for v in t]
    w = [v/(1+h) for v,h in zip(t,r,strict=True)]
    point = {"N_D9": arb(1)}
    for i,x in enumerate(w):
        den = 1+x*x
        point.update({f"W_D9_{i}":x, f"T_D9_{i}":t[i], f"Y_D9_{i}":x*x/den,
                      f"angle_third_D9_{i}":x**3/den**2})
        for j in range(3):
            point[f"time_product_D9_{min(i,j)}_{max(i,j)}"] = t[i]*t[j]
            for k in range(3):
                point[f"neighbour_D9_{i}_{j}_{k}"] = t[j]*x**k/den**2
    one = arb(1)
    for i,j,state in ((0,2,"right"), (1,3,"left"), (2,4,"left")):
        left = [one,t[i],r[i],t[i]**2,t[i]*r[i]]
        right = [one,t[j],r[j],t[j]**2,t[j]*r[j]] if j<3 else [one]
        for k,v in enumerate(left):
            for l,u in enumerate(right):
                point[f"law_D9_{i}_{j}_{state}_{k}_{l}"] = v*u
    return point


def selectors():
    out = {"law_D9_0_2_right_square":list(range(9)),
           "law_D9_1_3_left_square":[0,3,6], "law_D9_2_4_left_square":[0,3,6]}
    for i in range(3):
        for side in ("low","high"):
            out[f"half_support_D9_{i}_{side}"] = list(range(3))
            for j in range(3):
                if i==j:
                    continue
                prefix = f"half_support_D9_{i}_with_{j}_{side}"
                out[prefix] = list(range(3))
                out[prefix+"_interval"] = [0,1]
    return out


def evaluate(matrix, point, interval=False):
    def entry(row):
        return sum(((ball(v) if interval else v)*point[k] for k,v in row.items()),
                   arb(0) if interval else Q(0))
    return [[entry(row) for row in line] for line in matrix]


def positive(matrix):
    a = [r.copy() for r in matrix]
    for i in range(len(a)):
        if a[i][i] == 0 and all(a[i][j] == 0 for j in range(i+1,len(a))):
            continue
        if not a[i][i] > 0:
            return False
        for j in range(i+1,len(a)):
            for k in range(j,len(a)):
                a[j][k] -= a[i][j]*a[i][k]/a[i][i]
    return True


def quadratic(a,q,zero):
    return sum((q[i]*v*q[j] for i,row in enumerate(a) for j,v in enumerate(row)),zero)


def rational_floor(x):
    # The float proposes a short rational. Arb certifies the direction.
    scale = 10**12
    n = int(float(x)*scale)-2
    if x == 0:
        return Q(0)
    while not x >= ball(Q(n,scale)):
        n -= 1
    return Q(n,scale)


def certificate(block, q, literal, matrices, mass):
    weights = [Q(round(float(x)*10**8),10**8) for x in q]
    row = {}
    for i,line in enumerate(literal):
        for j,form in enumerate(line):
            for k,v in form.items():
                row[k] = row.get(k,0)+weights[i]*weights[j]*v
    row = {k:v for k,v in row.items() if v}
    g,a,b = matrices
    w = [ball(x) for x in weights]
    floors = [rational_floor(quadratic(mat,w,arb(0))) for mat in (a,b)]
    budget = quadratic(g,weights,Q(0))-floors[1]*mass
    slope = floors[0]-floors[1]
    row[MASS] = row.get(MASS,0)-floors[1]
    return dict(block=block,vector=weights,atom_floors=floors,row=row,slope=slope,budget=budget)


def pin(path):
    with path.open("rb") as f:
        h = sha256()
        for chunk in iter(lambda:f.read(1<<20),b""):
            h.update(chunk)
        return h.hexdigest()


def main():
    inherited_lock()
    p = ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    out = (ROOT/p.parse_args().out).resolve()
    if not __debug__ or out.parent!=ROOT/"results" or out.exists():
        raise ValueError("Use assertions and a new results path.")
    ctx.prec = 256
    receipt_path = BASE/"sphereSupported1/result.json"
    receipt = json.loads(receipt_path.read_bytes())
    point_path = receipt_path.with_name("original_point.exact.json")
    point = {k:Q(v) for k,v in json.loads(point_path.read_bytes()).items()}
    model_path = BASE/"model.json"
    assert pin(model_path)==receipt["model_sha256"]
    assert conic.digest_bytes(conic.canonical(point))==receipt["point_sha256"]
    assert point["N_E8"]==point["flow_E8_1_mass"]==0
    assert point["N_E8"]-2*point["Y_E8_3"]==0
    mass = point[MASS]
    assert 0<mass<=point["N_D9"]
    selected = selectors()
    literal = {}
    for block in json.loads(model_path.read_bytes())["blocks"]:
        name = block["name"]
        if name in selected:
            indices = selected[name]
            literal[name] = [[{k:Q(v) for k,v in block["entries"][i][j].items()}
                              for j in indices] for i in indices]
    assert selected.keys()==literal.keys()
    atoms = [atom(m) for m in (4,5)]
    matrices = {name:[evaluate(a,point),*[evaluate(a,v,True) for v in atoms]] for name,a in literal.items()}
    lower,upper = Q(0),mass
    lc,uc = None,None
    status = "INCONCLUSIVE"
    split = None
    direct = None
    rounds = 0
    for rounds in range(1,65):
        alpha = (lower+upper)/2
        a4,a5 = ball(alpha),ball(mass-alpha)
        changed,all_pass = False,True
        for name,(g,a,b) in matrices.items():
            residual = [[ball(val)-a4*a[i][j]-a5*b[i][j] for j,val in enumerate(line)]
                        for i,line in enumerate(g)]
            if positive(residual):
                continue
            all_pass = False
            vals,vecs = np.linalg.eigh([[float(x) for x in row] for row in residual])
            for vec in vecs[:,vals<0].T:
                c = certificate(name,vec,literal[name],(g,a,b),mass)
                assert conic.value(c["row"],point)==c["budget"]
                z,s = c["budget"],c["slope"]
                if not s and z<0:
                    direct = c
                    break
                if s>0 and z/s<upper:
                    upper,uc,changed = z/s,c,True
                if s<0 and z/s>lower:
                    lower,lc,changed = z/s,c,True
            if direct or lower>upper:
                break
        if direct or lower>upper:
            status = "SHARED_WALL_SPLIT_EXCLUDED_AT_THIS_POINT"
            break
        if all_pass:
            status,split = "ALL_RESIDUAL_MATRICES_CERTIFIED_AT_ONE_SPLIT", alpha
            break
        if not changed:
            break
    dependencies = [Path(__file__),ROOT/"research/global_formulation/compact_shared_wall_laws.md",
                    ROOT/"research/global_formulation/compact_d9_shared_opening_atoms.md",
                    ROOT/"research/global_formulation/compact_d9_mask_angle_gluing.md",
                    ROOT/"results/compact_conway_strip_edge_20261226.json",
                    receipt_path, point_path, model_path]
    report = dict(status=status,source_sha256={str(f.resolve().relative_to(ROOT)):pin(f) for f in dependencies},
                  original_model_sha256=receipt["model_sha256"],canonical_point_sha256=receipt["point_sha256"],
                  shared_mass=mass,order_four_mass=split,order_five_mass=None if split is None else mass-split,
                  tested_blocks=sorted(literal),lower=lower,upper=upper,lower_certificate=lc,upper_certificate=uc,
                  direct_certificate=direct,iterations=rounds,E8_marker_extends_by_zero=True,
                  accepted_bounds_changed=False)
    conic.write_json(out,report)
    print(status,len(literal),"blocks",rounds,"round(s)",flush=True)


if __name__=="__main__":
    main()
