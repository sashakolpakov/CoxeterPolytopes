"""Price exact finite-angle contacts on an original, exactly feasible nine-dimensional SDP point."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import os
import sys

from register_compact_edge_dominance import ROOT, inherited_lock, read

NINE = ROOT/"results/compact_distance_20261223/n9"
DEFAULT = NINE/"sharedWallProjection1sdp/angleRepair1"
OUTPUT = ROOT/"results/compact_pure_angle_exact_20261226.json"
NOTE = ROOT/"research/global_formulation/compact_pure_angle_exact.md"


def row_key(row):
    if not row:
        return ()
    scale = Q(row[min(row)])
    return tuple(sorted((k,Q(v)/scale) for k,v in row.items()))


def main():
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.path.insert(0, str(ROOT))
    sys.set_int_max_str_digits(300000)
    from research.global_formulation import conic, compact_pure_angle_exact as pure, feasibility, solver_gate as gate

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--point-dir", type=Path, default=DEFAULT)
    parser.add_argument("--out", type=Path, default=OUTPUT)
    args = parser.parse_args()
    pointdir = args.point_dir.resolve()
    model = pointdir.parent
    assert model.parent == NINE and not args.out.exists()
    ready = model/"ready1"
    gatefile = ready/"solver_ready.json"
    modelpath = model/"model.json"
    pointpath = pointdir/"original_point.exact.json"
    pointmeta = pointdir/"result.json"
    subpath = ready/"equilibrated_substitutions.exact.json"
    checked = read(pointmeta)
    preflight = gate.verify_native(ready/"input.dat-s",gatefile)
    assert checked["status"] == "EXACT_ORIGINAL_SDP_FEASIBLE" and checked["verified_preflight"] == preflight
    assert checked["original_point_sha256"] == gate.file_digest(pointpath)
    assert preflight["frozen_input_sha256"] == gate.file_digest(modelpath) == read(model/"result.json")["model_sha256"]
    gate.check_registered_input(preflight["frozen_input_sha256"],model/"registration/result.json")
    bound = read(gatefile)["bound_artifacts"]
    assert bound[str(subpath.relative_to(ROOT))] == gate.file_digest(subpath)
    point = {k:Q(v) for k,v in read(pointpath).items()}
    available = {k for k in point if k.startswith("law_")}
    assert len(available) == 2400
    original = read(modelpath)
    assert set(original["variables"]) == set(point)
    assert len(original["equations"]) == checked["original_equations"] and len(original["blocks"]) == checked["original_cones"]
    equation_keys = {row_key(f) for f in original["equations"] if f and all(k in available for k in f)}
    del original
    subs = {k:{v:Q(c) for v,c in f.items()} for k,f in read(subpath).items() if k in available}
    assert set(subs) == available

    local = pure.controls()
    counts = Counter()
    prices = {}
    for prefix,q,label in pure.tables():
        norm,ratio = pure.affine_identity(prefix,q,label)
        c,h,g = pure.cosine(label)
        row = dict(q=q,label=label,mass=point[prefix+"_0_0"],tests={})
        if norm is not None:
            reduced = feasibility.substitute(norm,subs)
            price = conic.value(norm,point)
            assert reduced or not price
            counts["norm_rows"] += 1
            counts["nonzero_norm_rows"] += int(bool(price))
            counts["norm_rows_zero_after_reduction"] += int(not reduced)
            row["affine_norm"] = dict(original_row=norm,signed_price=price,
                proportional_original_equation=row_key(norm) in equation_keys,
                identically_zero_in_ready_coordinates=not reduced)
        for a,b in pure.PAIRS:
            forms = pure.weighted_forms(prefix,a,b)
            m,x,z = forms
            vm,vx,vz = values = tuple(conic.value(f,point) for f in forms)
            sg = pure.two_sign(vx-c*vz,-vm,q,-h*vz,g)
            test = dict(residual_sign=sg)
            if sg:
                test["separating_original_row"] = pure.rational_separator(q,label,forms,values,sg)
                sep = test["separating_original_row"]
                assert conic.value(sep["row"],point) == sep["slack"] < 0
            counts["weighted_tests"] += 1
            counts["nonzero_weighted_residuals"] += int(bool(sg))
            if norm is not None:
                if ratio is None:
                    u,v = conic.plus(x,conic.times(-c,z)),m
                else:
                    u,v = x,conic.plus(m,conic.times(ratio,z))
                vu,vv = conic.value(u,point),conic.value(v,point)
                det = q*vv**2-vu**2
                p1,p2 = pure.pencils(q,u,v)
                ok = []
                for p,expected in ((p1,det),(p2,-q*det)):
                    d,e,f = [conic.value(p[i][j],point) for i,j in ((0,0),(0,1),(1,1))]
                    assert d*f-e*e == expected
                    ok.append(min(d,f,expected) >= 0)
                assert all(ok) == (not sg and vv>=0)
                test["original_coordinate_pencils"] = dict(U=vu,V=vv,det1=det,det2=-q*det,psd=ok)
                counts["pencil_blocks"] += 2
                counts["violated_pencil_blocks"] += ok.count(False)
            row["tests"][f"{a}_{b}"] = test
        prices[prefix] = row
    assert len(prices) == 60 and counts["weighted_tests"] == 540
    assert counts["norm_rows"] == 29 and counts["pencil_blocks"] == 522
    sources = [Path(__file__).resolve(), Path(pure.__file__), NOTE, modelpath, model/"result.json",
               model/"registration/result.json",pointmeta,pointpath,gatefile,subpath]
    sources += [ROOT/"research/global_formulation"/f for f in
                ("compact_joint_angles.md","compact_joint_angles.py","compact_distances.py","compact_label_moments.py",
                 "conic.py","feasibility.py","solver_gate.py")]
    receipt = dict(status="EXACT_FINITE_CONTACT_ORIGINAL_POINT_PRICING", original_model_sha256=preflight["frozen_input_sha256"],
                   original_point_sha256=checked["original_point_sha256"], verified_preflight=preflight,
                   source_sha256={str(p.relative_to(ROOT)):gate.file_digest(p) for p in sources},
                   counts=dict(counts), controls=local, tables=prices, accepted_bounds_changed=False)
    conic.write_json(args.out,receipt)
    print(receipt["status"],dict(counts),flush=True)


if __name__ == "__main__":
    main()
