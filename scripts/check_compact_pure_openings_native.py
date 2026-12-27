"""Check the pure-opening SDPA checkpoint in the original H9 model.

Use the scientific watchdog with --parent-lock. Defaults are --ready ready1
--run native1 --output literal1 under pureOpenings1sdp. The comparison uses
the literal native1 checkpoint of remainingOpenings1sdp.
"""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
import json
import os
from pathlib import Path
import sys

from solve_compact_distance_lp import ROOT, inherited_lock
import repair_compact_native_active_faces as repair
from research.global_formulation import conic, solver_gate as gate


NINE = ROOT / "results/compact_distance_20261223/n9"
PARENT = NINE / "remainingOpenings1sdp"
CHILD = NINE / "pureOpenings1sdp"
OLD_EQUATIONS = 12383
OLD_CONES = 133039


def checkpoint(folder, ready, run):
    """Lift the verified decimal xVec by its exact affine substitution."""
    names, raw, substitutions, files, digest, origin = repair.checked_seed(folder, ready, run)
    assert origin["backend"] == "SDPA"
    free = dict(zip(names, raw, strict=True))
    point = {k: conic.value(row, free) for k, row in substitutions.items()}
    return point, files, digest, origin


def appended_rows(model, oldpoint):
    """Identify the extension by its exact prefix, including the equality labels."""
    old = conic.read_model(PARENT / "model.json")
    assert set(old["variables"]) == oldpoint.keys() == set(model["variables"])
    assert len(old["equations"]) == OLD_EQUATIONS < len(model["equations"])
    assert len(old["blocks"]) == OLD_CONES < len(model["blocks"])
    assert old["equations"] == model["equations"][:OLD_EQUATIONS]
    assert old["blocks"] == model["blocks"][:OLD_CONES]
    prior_labels = old["metadata"]["equality_labels"]
    labels = model["metadata"]["equality_labels"]
    assert labels[:len(prior_labels)] == prior_labels
    added = []
    for label, row in zip(labels[len(prior_labels):], model["equations"][OLD_EQUATIONS:], strict=True):
        added.append((label, "equation", row))
    matrices = {}
    for index, block in enumerate(model["blocks"][OLD_CONES:], OLD_CONES):
        entries = block["entries"]
        if len(entries) == 1:
            added.append((block["name"], "scalar", entries[0][0]))
        else:
            assert block["name"] not in matrices
            matrices[block["name"]] = (index, entries)
    assert len({name for name, _, _ in added}) == len(added)
    return added, matrices


def determinant(matrix):
    """Exact determinant with row pivoting, including indefinite and singular cases."""
    if len(matrix) == 2:
        (a, b), (c, d) = matrix
        return a*d - b*c
    work = [list(row) for row in matrix]
    result = Q(1)
    for i in range(len(work)):
        j = next((j for j in range(i, len(work)) if work[j][i]), None)
        if j is None:
            return Q(0)
        if j != i:
            work[i], work[j] = work[j], work[i]
            result = -result
        pivot = work[i][i]
        result *= pivot
        for j in range(i+1, len(work)):
            if work[j][i]:
                scale = work[j][i]/pivot
                for k in range(i+1, len(work)):
                    work[j][k] -= scale*work[i][k]
    return result


def matrix_price(entries, point):
    matrix = [[conic.value(form, point) for form in row] for row in entries]
    det = determinant(matrix)
    price = dict(matrix=matrix, determinant=det, determinant_approx=repair.approximate(det))
    try:
        pivots = conic.psd_pivots(matrix)
    except ValueError as error:
        return dict(price, status="EXACT_PSD_REJECTED", satisfied=False, error=str(error))
    product = Q(1)
    for pivot in pivots:
        product *= pivot
    assert product == det
    return dict(price, status="EXACT_POSITIVE_SEMIDEFINITE", satisfied=True, pivots=pivots)


def compare(rows, parent, child):
    prices = {}
    for name, kind, row in rows:
        old = conic.value(row, parent)
        new = conic.value(row, child)
        prices[name] = dict(kind=kind, parent=old, child=new,
                            parent_approx=repair.approximate(old),
                            child_approx=repair.approximate(new),
                            parent_satisfied=old == 0 if kind == "equation" else old >= 0,
                            child_satisfied=new == 0 if kind == "equation" else new >= 0)
    return prices


def census(model, point):
    """Evaluate every original block even if earlier equations or cones fail."""
    residuals = {}
    for index, row in enumerate(model["equations"]):
        value = conic.value(row, point)
        if value:
            residuals[str(index)] = value
    print("Original equations", len(model["equations"]), "failed", len(residuals), flush=True)
    counts = Counter()
    negatives = {}
    rejected = []
    worst = None
    for index, block in enumerate(model["blocks"]):
        rows = block["entries"]
        name = block["name"]
        if len(rows) == 1:
            row = rows[0][0]
            slack = conic.value(row, point)
            if slack >= 0:
                counts["nonnegative_scalar"] += 1
                continue
            counts["negative_scalar"] += 1
            negatives[str(index)] = dict(name=name, slack=slack)
            if worst is None or slack < worst["slack"]:
                scale = sum(abs(c * (point[k] if k else 1)) for k, c in row.items())
                worst = dict(index=index, name=name, slack=slack,
                             approx=repair.approximate(slack), absolute_term_sum=scale,
                             relative=slack/scale)
        else:
            matrix = [[conic.value(row, point) for row in line] for line in rows]
            try:
                conic.psd_pivots(matrix)
            except ValueError as error:
                rejected.append(dict(index=index, name=name, order=len(matrix), error=str(error)))
                counts["negative_matrix"] += 1
            else:
                counts["positive_semidefinite"] += 1
    assert sum(counts.values()) == len(model["blocks"])
    assert counts["negative_scalar"] == len(negatives)
    assert counts["negative_matrix"] == len(rejected)
    return dict(checked_equations=len(model["equations"]), failed_equations=residuals,
                cone_counts=dict(counts), worst_scalar=worst, failed_scalars=negatives,
                failed_psd=rejected)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial research watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.set_int_max_str_digits(300000)
    parser = ArgumentParser(description=__doc__)
    for name, default in (("ready", "ready1"), ("run", "native1"), ("output", "literal1")):
        parser.add_argument("--" + name, type=Path, default=Path(default))
    args = parser.parse_args()

    def directory(path):
        result = ((CHILD if len(path.parts) == 1 else ROOT) / path).resolve()
        assert result.parent == CHILD
        return result

    ready, run, out = map(directory, (args.ready, args.run, args.output))
    assert not out.exists()
    point, files, sha, origin = checkpoint(CHILD, ready, run)
    oldpoint, oldfiles, oldsha, oldorigin = checkpoint(PARENT, PARENT/"ready1", PARENT/"native1")
    registration = json.loads((CHILD / "registration/result.json").read_bytes())
    assert registration["parent_input_sha256"] == oldsha
    assert registration["new_input_sha256"] == sha
    files.extend(oldfiles)
    files.extend((Path(__file__).resolve(), CHILD/"local_lifts.json",
                  ROOT/"scripts/solve_compact_distance_lp.py"))
    pins = {str(p.resolve().relative_to(ROOT)): gate.file_digest(p) for p in files}
    model = conic.read_model(CHILD / "model.json")
    contract = gate.scientific_contract(model)
    assert contract["threshold"] == contract["upper_dimension"] == 9
    assert set(model["variables"]) == point.keys()
    rows, matrices = appended_rows(model, oldpoint)
    prices = compare(rows, oldpoint, point)
    matrix_prices = {
        name: dict(index=index, order=len(entries), parent=matrix_price(entries, oldpoint),
                   child=matrix_price(entries, point))
        for name, (index, entries) in matrices.items()
    }
    print("Appended rows", len(rows), "failed by parent",
          sum(not p["parent_satisfied"] for p in prices.values()),
          "appended matrices", len(matrix_prices), "failed by parent",
          sum(not p["parent"]["satisfied"] for p in matrix_prices.values()), flush=True)
    checks = census(model, point)
    assert {p["index"] for p in matrix_prices.values() if not p["child"]["satisfied"]} == {
        failure["index"] for failure in checks["failed_psd"] if failure["index"] >= OLD_CONES
    }
    failed = any(checks[key] for key in ("failed_equations", "failed_scalars", "failed_psd"))
    status = "LITERAL_SDPA_POINT_REJECTED" if failed else "EXACT_FEASIBLE_ORIGINAL_POINT"
    assert all(gate.file_digest(ROOT/k) == v for k, v in pins.items())
    out.mkdir()
    if not failed:
        dest = out / "original_point.exact.json"
        conic.write_json(dest, point)
        saved = {k: Q(v) for k, v in json.loads(dest.read_bytes()).items()}
        assert saved == point
        conic.check_point(model, saved)
        pins[str(dest.relative_to(ROOT))] = gate.file_digest(dest)
    masses = ("N_D9", "N_E8")
    conic.write_json(out/"result.json", dict(
        status=status, source_sha256=pins, original_model_sha256=sha,
        parent_model_sha256=oldsha, origin=origin, parent_origin=oldorigin,
        added_equations=len(model["equations"])-OLD_EQUATIONS,
        added_cones=len(model["blocks"])-OLD_CONES, added_rows=prices, added_matrices=matrix_prices,
        frame_masses={k: point[k] for k in masses},
        parent_frame_masses={k: oldpoint[k] for k in masses},
        diameter=repair.endpoint_diagnostics(point, None),
        parent_diameter=repair.endpoint_diagnostics(oldpoint, None),
        accepted_bounds_changed=False, **checks))
    worst = checks["worst_scalar"]
    print(status, checks["cone_counts"], worst and worst["approx"], flush=True)


if __name__ == "__main__":
    main()
