"""Recover a rational strict H9 point from an original-mode sparse solver candidate."""

from argparse import ArgumentParser
from fractions import Fraction as Q
import json
import os
from pathlib import Path
import sys

from solve_compact_distance_lp import ROOT, inherited_lock

FOLDER = ROOT / "results/compact_distance_20261223/n9/strict1sdp"


def read(path):
    return json.loads(path.read_bytes())


def band_equalities(problem, point, conic, feasibility, substitutions):
    """Propose equal low/high localizing matrices for failed narrow angle bands."""
    blocks = {b["name"]: b["entries"] for b in problem["blocks"] if
              b["name"].startswith("law_D9_") and b["name"].endswith(("_low", "_high"))}
    equations = []
    bands = []
    for label, high in blocks.items():
        if not label.endswith("_high"):
            continue
        low = blocks[label[:-5]+"_low"]
        try:
            for matrix in (low, high):
                conic.psd_pivots([[conic.value(entry, point) for entry in row] for row in matrix])
        except ValueError:
            bands.append(label[:-5])
            for i,row in enumerate(high):
                for j in range(i+1):
                    diff = conic.plus(row[j], conic.times(-1, low[i][j]))
                    value = feasibility.substitute(diff, substitutions)
                    if value:
                        equations.append(value)
    return equations, bands


def propose_correction(data, layout, x, trust):
    """Move inside the scalar halfspaces and the current PSD eigenvector tests.

    The bounded LP only proposes a nearby vector. Every rounded proposal is
    independently tested on the unreduced rational model.
    """
    import numpy as np
    from scipy import sparse
    from scipy.optimize import linprog

    A = data["A"].tocsr()
    slack = data["b"] - A @ x
    step = trust * np.maximum(1., np.abs(x))
    position = layout["scalar_cones"]
    rows = [A[:position]]
    rhs = [slack[:position]]
    for size in layout["PSD_sizes"]:
        i, j = np.triu_indices(size)
        end = position + len(i)
        entries = slack[position:end].copy()
        entries[i != j] /= np.sqrt(2.)
        matrix = np.empty((size, size))
        matrix[i, j] = matrix[j, i] = entries
        eigen, basis = np.linalg.eigh(matrix)
        # Include the entire orthonormal eigenbasis at the current point.
        # A subsequent round recomputes the directions after the move.
        weights = (basis[i] * basis[j]).T.copy()
        weights[:, i != j] *= np.sqrt(2.)
        rows.append(sparse.csr_matrix(weights) @ A[position:end])
        rhs.append(eigen)
        position = end
    assert position == A.shape[0]
    scaled = sparse.vstack(rows, format="csr").multiply(step).tocsr()
    bounds = np.concatenate(rhs)
    row_scale = np.asarray(abs(scaled).sum(axis=1)).ravel()
    active = row_scale > 0
    if not active.any():
        return None, dict(status="NO_VARIABLE_HALFSPACES")
    scaled = scaled[active].multiply((1 / row_scale[active])[:, None]).tocsr()
    bounds = bounds[active] / row_scale[active]
    inequalities = sparse.hstack((scaled, np.ones((len(bounds), 1))), format="csr")
    answer = linprog(np.r_[np.zeros(len(x)), -1.], A_ub=inequalities, b_ub=bounds,
                     bounds=[(-1., 1.)] * len(x) + [(None, 1.)], method="highs",
                     options=dict(threads=1, time_limit=25., primal_feasibility_tolerance=1e-9,
                                  dual_feasibility_tolerance=1e-9))
    info = dict(solver_status=answer.status, halfspaces=len(bounds), trust=trust)
    if answer.x is None or not np.isfinite(answer.x).all():
        return None, info
    info["proposed_relative_margin"] = float(answer.x[-1])
    return x + step*answer.x[:-1], info


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--ready", type=Path, required=True)
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--rounds", type=int, default=4)
    args = parser.parse_args()
    ready, run, out = ((ROOT / k).resolve() for k in (args.ready, args.run, args.output))
    if any(folder.parent != FOLDER for folder in (ready, run, out)) or out.exists() or not 0 <= args.rounds <= 8:
        raise ValueError("Use retained strict H9 directories and a fresh bounded recovery directory")
    sys.path.insert(0, str(ROOT))
    import numpy as np
    from compare_conic_solvers_20261126 import checked_encoding
    from research.global_formulation import conic, conic_backend, feasibility, solver_gate

    original_path = FOLDER / "model.json"
    sources = [original_path, FOLDER/"registration/result.json", ready/"result.json", ready/"solver_ready.json",
               ready/"equilibrated.exact.json", ready/"equilibrated_substitutions.exact.json",
               run/"result.json", Path(__file__), Path(conic.__file__), Path(conic_backend.__file__),
               Path(feasibility.__file__), ROOT/"scripts/compare_conic_solvers_20261126.py"]
    native = read(run/"result.json")
    gate = solver_gate.verify_native(ready/"input.dat-s", ready/"solver_ready.json")
    assert native["verified_preflight"] == gate
    assert gate["frozen_input_sha256"] == solver_gate.file_digest(original_path)
    solver_gate.check_registered_input(gate["frozen_input_sha256"], FOLDER/"registration/result.json")
    jobs = [native]
    if (run/"solution.npz").exists():
        assert native["mode"] == "original" and native["status"] == "ALTERNATIVE_SOLVER_RETURNED_REQUIRES_ORIGINAL_CHECK"
        encoding = (ROOT / native["source_encoding"]).resolve()
        assert encoding.parent == FOLDER
        sources.extend(encoding/name for name in ("A.npz", "vectors.npz", "layout.json", "result.json"))
        sources.extend(run/name for name in ("problem.json", "solution.npz"))
        jobs.append(read(encoding/"result.json"))
        assert jobs[-1]["verified_preflight"] == gate
        assert solver_gate.file_digest(run/"solution.npz") == native["solution_sha256"]
        encoded, native_layout = checked_encoding(encoding, gate)
        data, layout = conic_backend.original_feasibility(encoded, native_layout)
        spec = read(run/"problem.json")
        assert spec["layout"] == layout and spec["shape"] == list(data["A"].shape) and spec["mode"] == "original"
        with np.load(run/"solution.npz", allow_pickle=False) as saved:
            vector = saved["x"]
            assert saved["s"].shape == saved["y"].shape == data["b"].shape
        assert vector.shape == (data["A"].shape[1],) and np.isfinite(vector).all()
        raw = [Q(float(v)) for v in vector]
        phase = native["native"]["native_status"]
    else:
        paths = [run/"native.result", run/"native_metadata.json", ready/"input.dat-s"]
        sources.extend(paths)
        assert native["checkpoint"]["file_sha256"] == solver_gate.file_digest(paths[0])
        metadata = read(paths[1])
        assert metadata["preflight_check"] == gate and metadata["input_sha256"] == gate["native_input_sha256"]
        encoded, native_layout = conic_backend.read_native(paths[2])
        data, layout = conic_backend.original_feasibility(encoded, native_layout)
        raw, phase = conic.native_vector(paths[0])
        assert len(raw) == data["A"].shape[1] + 1
        raw = raw[:-1]
        vector = np.array(raw, dtype=float)
        assert np.isfinite(vector).all()
    for job in jobs:
        for name, record in job["source_bindings"].items():
            path = (ROOT/name).resolve()
            assert solver_gate.file_digest(path) == record["sha256"]
    def bind():
        return {str(p.relative_to(ROOT)): solver_gate.file_digest(p) for p in sources}
    pins = bind()
    prepared = conic.read_model(ready/"equilibrated.exact.json")
    subs = {k: {s: Q(a) for s,a in q.items()} for k,q in read(ready/"equilibrated_substitutions.exact.json").items()}
    receipt = read(ready/"result.json")
    assert conic.digest_bytes(conic.canonical(prepared)) == receipt["prepared_matrix_sha256"]
    assert conic.digest_bytes(conic.canonical(subs)) == receipt["prepared_substitutions_sha256"]
    original = conic.read_model(original_path)
    names = prepared["variables"]
    assert len(names) == len(vector) and set(subs) == set(original["variables"])
    report = dict(source_bindings=pins, status="NO_EXACT_FEASIBILITY_DECISION", attempts=[],
                  native_status=phase, accepted_bounds_changed=False)
    out.mkdir()
    conic.write_json(out/"source_bindings.json", pins)

    def recover(tag, raw, model=prepared, substitutions=subs):
        try:
            point, audit = conic.reconstruct(original, model, substitutions, raw)
        except ValueError as exc:
            report["attempts"].append(dict(proposal=tag, failure=str(exc)))
            return False
        conic.write_json(out/"original_feasible_point.exact.json", point)
        saved = {k: Q(v) for k,v in read(out/"original_feasible_point.exact.json").items()}
        check = conic.check_point(original, saved)
        assert check["candidate_sha256"] == audit["check"]["candidate_sha256"]
        conic.write_json(out/"exact_original_check.json", check)
        report.update(status="EXACT_ORIGINAL_SDP_FEASIBLE", successful_proposal=tag,
                      point_sha256=check["candidate_sha256"], original_cones=len(check["blocks"]),
                      original_equations=check["equalities_checked"],
                      energy=sum(v for k,v in saved.items() if k.startswith("E_")),
                      radius=saved["strict_cosh_squared_radius"],
                      frame_masses={k:saved[k] for k in ("flow_D9_mass","flow_E8_1_mass")})
        return True

    x = vector
    solved = recover("direct", raw)
    if not solved:
        values = dict(zip(names, raw, strict=True))
        point = {k: conic.value(q, values) for k,q in subs.items()}
        conic.write_json(out/"original_numerical_candidate.json", point)
        report["original_numerical_residuals"] = feasibility.numerical_residuals(original, point)
        negative = [block["entries"][0][0] for block in prepared["blocks"]
                    if len(block["entries"]) == 1 and conic.value(block["entries"][0][0], values) < 0]
        report["negative_conditioned_scalar_count"] = len(negative)
        balanced, bands = band_equalities(original, point, conic, feasibility, subs)
        report["candidate_bands"] = bands
        for tag, selected in (("balanced_failed_bands", balanced),
                              ("negative_coordinates", [q for q in negative if len(q) == 1 and "" not in q]),
                              ("negative_scalar_face", negative), ("balanced_and_negative", balanced + negative)):
            if not selected or len(selected) > 512:
                continue
            try:
                reduced, updates = conic.eliminate(prepared, selected)
                maps = {v: feasibility.substitute(q, updates) for v,q in subs.items()}
            except ValueError as exc:
                report["attempts"].append(dict(proposal=tag, failure=str(exc)))
                continue
            solved = recover(tag, [values[v] for v in reduced["variables"]], reduced, maps)
            if solved:
                break
    for attempt in range(args.rounds):
        if solved:
            break
        trust = (1e-6, 1e-5, 1e-4, 1e-3)[min(attempt, 3)]
        proposal, info = propose_correction(data, layout, x, trust)
        report.setdefault("numerical_corrections", []).append(info)
        if proposal is not None:
            x = proposal
            solved = recover("corrected_" + str(attempt+1), [Q(float(v)) for v in x])
    assert bind() == pins
    conic.write_json(out/"result.json", report)
    print(report["status"], "attempts", len(report["attempts"]), flush=True)


if __name__ == "__main__":
    main()
