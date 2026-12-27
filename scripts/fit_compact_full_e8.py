"""Try to recover a rational point of the full contactJung1sdp at pure E8+A1.

Use the scientific watchdog with --parent-lock. The exact section and the
numerical projection are for candidate generation only. A successful point
must survive two checks of the complete original equations and cones.
"""

from argparse import ArgumentParser
from fractions import Fraction as Q
from functools import lru_cache
import gc
import json
import os
from pathlib import Path
import sys
from time import monotonic

from register_compact_edge_dominance import ROOT, inherited_lock, read


FULL = ROOT / "results/compact_distance_20261223/n9/contactJung1sdp"
PAIR = "diameter_E8_1_E8_1_"
MARK = "tubemark_E8_1_E8_1_m_"
RADIUS = "strict_cosh_squared_radius"
U = Q(1, 11)
ETA = Q(10000, 1212201)
SPECIAL = (PAIR + "cosh", PAIR + "cosh_squared", MARK + "0_reciprocal_W")
DEFER = {RADIUS, PAIR + "reciprocal", PAIR + "reciprocal_interval",
         "tubemark_E8_1_E8_1_positive_radius"}


def restrict(matrix, names, maps, target, conic, cr, log):
    """Restrict the conditioned forms exactly, including original mass equations."""
    fixed = {k: Q(0) for k in maps if "D9" in k or "B9" in k or
             k.startswith(("law_", "endpoint_prism_width_label_"))}
    fixed.update(dict.fromkeys(("N_E8", "N_A1", "flow_E8_1_mass",
                                "flow_E8_1_wall_256_1_mass", PAIR + "0_0"), Q(1)))
    if target is not None:
        fixed[PAIR + "1_1"] = target
    equations = [conic.plus(maps[k], {"": -v}) for k, v in fixed.items()]
    first = [MARK + "a_a", MARK + "0_z0_511"]
    assert set(first) <= set(names)
    order = first + [k for k in names if k not in first]
    sub, history = cr.linear_elimination(order, [q for q in equations if q])
    free = [k for k in names if sub[k] == {k: 1}]
    assert all(k in free and maps[k] == {k: 1} for k in SPECIAL)
    log("section", coordinates=len(fixed), rank=len(history), remaining=len(free))
    del history, equations
    direct = set(free) | {""}
    number = lru_cache(maxsize=100000)(Q)

    def image(row):
        q = {k: number(v) for k, v in row.items() if not k or sub[k]}
        return q if q.keys() <= direct else cr.substitute(q, sub)

    mu, d, w = (image(maps[k]) for k in (PAIR + "0_1", PAIR + "1_1", MARK + "0_W"))
    assert d == image(conic.plus({"": Q(1)}, *(conic.times(-1, f)
                                              for k, f in maps.items() if k.startswith("E_"))))
    assert image(maps[RADIUS]) == {SPECIAL[1]: 1}
    raw = read(matrix)
    assert raw["variables"] == names and not raw["equations"]
    blocks, deferred = [], {}
    for b, block in enumerate(raw["blocks"]):
        old, name = block["entries"], block["name"]
        mat = [[None] * len(old) for _ in old]
        for i, row in enumerate(old):
            for j in range(i, len(old)):
                assert row[j] == old[j][i]
                mat[i][j] = mat[j][i] = image(row[j])
        raw["blocks"][b] = None
        if name in DEFER:
            assert name not in deferred
            deferred[name] = mat
        elif any(any(q) for row in mat for q in row):
            blocks.append(dict(name=name, entries=mat))
        else:
            conic.psd_pivots([[q.get("", Q(0)) for q in row] for row in mat])
    assert set(deferred) == DEFER
    del raw
    number.cache_clear()
    # Project the reciprocal coordinates during the fit. For strict second
    # moment and interval gaps, complete() supplies rational Schur complements.
    # conic.model checks absence of the three deferred coordinates elsewhere.
    blocks.extend([
        dict(name="proposal_moments", entries=[[{"": Q(1)}, mu], [mu, d]]),
        dict(name="proposal_interval", entries=[[conic.plus(conic.times(U, mu), conic.times(-1, d))]]),
        dict(name="proposal_width", entries=[[w]])])
    proposal = conic.model([k for k in free if k not in SPECIAL], blocks)
    log("projected", blocks=len(blocks))
    reduced, proof = cr.pass_once(proposal, progress=lambda **kw: log("face", **kw))
    log("compressed", blocks=len(reduced["blocks"]), variables=len(reduced["variables"]),
        **proof["counts"])
    return reduced, sub, proof["substitutions"], (mu, d, w), deferred


def pack(problem, fit):
    """Isometric upper triangles in the order used by ProductCone."""
    import numpy as np
    from scipy.sparse import csr_matrix

    idx = {k: j for j, k in enumerate(problem["variables"])}
    vals, cols, ptr, b, sizes = [], [], [0], [], []
    unit = []
    scalars = 0
    for block in sorted(problem["blocks"], key=lambda x: len(x["entries"])):
        mat = block["entries"]
        if len(mat) == 1:
            scalars += 1
        else:
            sizes.append(len(mat))
        for i, row in enumerate(mat):
            for j in range(i, len(row)):
                scale = 1. if i == j else 2. ** .5
                unit.append(float(i == j))
                b.append(scale * float(row[j].get("", 0)))
                for k, v in row[j].items():
                    if k:
                        cols.append(idx[k])
                        vals.append(-scale * float(v))
                ptr.append(len(cols))
    A = csr_matrix((vals, cols, ptr), shape=(len(b), len(idx)))
    A.sort_indices()
    assert np.isfinite(A.data).all() and np.all(A.data != 0) and np.isfinite(b).all()
    cone = fit.ProductCone(dict(scalar_cones=scalars, PSD_sizes=sizes), len(b))
    return A, np.asarray(b), np.asarray(unit), cone


def project(packed, seed, args, fit, log):
    """Douglas-Rachford iteration on the affine slack image and the product cone."""
    import numpy as np
    import scipy.sparse as sp
    from scipy.sparse.linalg import splu

    raw, rhs, unit, cone = packed
    A, rows, columns = fit.scaling(raw, rhs, cone)
    b = rhs * rows
    x = seed / columns
    n = len(x)
    transpose = A.T
    # The small ridge stabilizes the numerical projection step only. Neither
    # the tested cone entries nor the rational reconstruction uses it.
    G = (transpose @ A).tocsc() + 1.e-12 * sp.eye(n, format="csc")
    log("normal_matrix", variables=n, packed_rows=len(b), nnz=A.nnz, normal_nnz=G.nnz)
    if G.nnz > 3000000 and n <= 12500:
        from scipy.linalg import cho_factor, cho_solve
        chol = cho_factor(G.toarray(order="F"), overwrite_a=True)

        def solve(v):
            return cho_solve(chol, v, check_finite=False)
    else:
        factor = splu(G, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.,
                      options={"SymmetricMode": True})
        solve = factor.solve
    del G
    start = next_log = monotonic()
    s = b - A @ x
    _, initial = cone.residual(s, True)
    best, info = x.copy(), initial
    z = s.copy()
    eps = None
    step = 0
    while step < args.iterations and info["distance_squared"] > 0:
        now = monotonic()
        progress = max((now - start) / args.seconds, step / args.iterations)
        if progress >= 1:
            break
        shift = args.shift * (1. if progress < .6 else 1.e-3 if progress < .9 else 0.)
        if eps != shift:
            eps = shift
            x = best.copy()
            s = b - A @ x
            z = s.copy()
        # Project z onto eps*I + K, reflect, project onto b - A R^n.
        residual, _ = cone.residual(z - eps * unit)
        x += solve(transpose @ (s - z + 2 * residual))
        s = b - A @ x
        z += 1.5 * (s - z + residual)
        step += 1
        if step % 12 == 0 or now >= next_log or step == args.iterations:
            _, current = cone.residual(s, True)
            if current["distance_squared"] < info["distance_squared"]:
                best, info = x.copy(), current
            if now >= next_log:
                log("fit", iteration=step, shift=eps, best=info, loss=current["distance_squared"])
                next_log = now + 15
    _, current = cone.residual(s, True)
    if current["distance_squared"] < info["distance_squared"]:
        best, info = x.copy(), current
    result = best * columns
    assert np.isfinite(result).all()
    _, end = cone.residual(rhs - raw @ result, True)
    log("proposal", iterations=step, best=info, unscaled=end)
    return result, dict(iterations=step, seconds=monotonic() - start, initial_scaled=initial,
                        best_scaled=info, final_unscaled=end)


def complete(free, moments, deferred, conic):
    mu, d, w = (conic.value(q, free) for q in moments)
    variance, gap = d - mu * mu, U * mu - d
    if variance > 0 and gap > 0:
        B = (1 + (U - mu) ** 2 / gap) / U + 1
        V = (d * B * B - 2 * B * mu + 1) / variance + 1
    elif variance == 0 and 0 < mu <= U:
        B, V = 1 / mu, 1 / d
    else:
        # Preserve a full diagnostic candidate even outside the projection.
        B, V = Q(64), Q(16384)
    free.update(zip(SPECIAL, (B, V, 1 / w + 1 if w > 0 else Q(1)), strict=True))
    failures = {}
    for name, mat in deferred.items():
        try:
            conic.psd_pivots([[conic.value(q, free) for q in row] for row in mat])
        except ValueError as error:
            failures[name] = str(error)
    return dict(mean=mu, deficit=d, width=w, variance=variance, interval_gap=gap,
                failed_deferred_blocks=failures)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with assertions enabled")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.path.insert(0, str(ROOT))
    sys.set_int_max_str_digits(300000)
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", default="pureE8Full1")
    parser.add_argument("--target", type=Q, help="Optional fixed diameter deficit, e.g. 1/400")
    parser.add_argument("--resume", help="Previous output directory within contactJung1sdp")
    parser.add_argument("--seconds", type=int, default=280)
    parser.add_argument("--iterations", type=int, default=18000)
    parser.add_argument("--shift", type=float, default=1.e-5)
    args = parser.parse_args()
    assert args.target is None or 0 < args.target <= ETA
    assert 1 <= args.iterations <= 100000 and 1 <= args.seconds <= 600 and 0 <= args.shift <= 1.
    out = (FULL / args.output).resolve()
    assert out.parent == FULL and not out.exists()
    started = monotonic()
    out.mkdir()

    def log(stage, **kw):
        record = dict(stage=stage, elapsed=monotonic() - started, **kw)
        with (out / "progress.jsonl").open("a") as stream:
            stream.write(json.dumps(record) + "\n")
        print(record, flush=True)

    import numpy as np
    import fit_compact_cone_distance as fit
    import repair_compact_native_active_faces as repair
    from research.global_formulation import conic, solver_gate as gate, cone_reduction as cr

    ready = FULL / "ready1"
    pre, data, layout, paths = fit.inputs(FULL, ready, FULL / "encoding1")
    matrix = ready / "equilibrated.exact.json"
    mapfile = ready / "equilibrated_substitutions.exact.json"
    names = repair.variable_order(matrix)
    assert data["A"].shape[1] == len(names) == 32858
    assert layout["scalar_cones"] + len(layout["PSD_sizes"]) == 79846
    del data, layout
    digest = pre["frozen_input_sha256"]
    assert digest == read(FULL / "result.json")["model_sha256"]
    bound = read(ready / "solver_ready.json")["bound_artifacts"]
    for path in (matrix, mapfile, FULL / "registration/result.json", FULL / "model.json"):
        assert bound[str(path.relative_to(ROOT))] == gate.file_digest(path)
    source = FULL / "fixedPureE8Fibre1"
    seedfile = source / "linear_point_1_cuts128.exact.json"
    manifest = source / "source.json"
    receipt = source / "original_check_1_128.json"
    check = read(receipt)
    assert read(manifest)["preflights"][FULL.name] == pre
    assert check["source_manifest_sha256"] == gate.file_digest(manifest)
    assert check["status"] == "EXACT_FIXED_SCALAR_FIBRE_LINEAR_FEASIBLE"
    assert check["full_sdp_feasibility_verified"] is False
    assert check["rounds"][-1]["point_sha256"] == gate.file_digest(seedfile)
    paths.extend([Path(__file__), Path(cr.__file__), Path(cr.feasibility.__file__),
                  Path(repair.exact.__file__), ROOT / "scripts/register_compact_edge_dominance.py",
                  FULL / "result.json", ready / "input.dat-s", seedfile, manifest, receipt])
    if args.resume:
        resume = (FULL / args.resume).resolve()
        assert resume.parent == FULL
        paths.extend([resume / "candidate.json", resume / "active_candidate.npz"])
    pins = fit.pin(paths)
    log("verified", digest=digest)
    maps = {k: {n: Q(v) for n, v in f.items()} for k, f in read(mapfile).items()}
    reduced, sub, updates, moments, deferred = restrict(matrix, names, maps, args.target, conic, cr, log)
    active = reduced["variables"]
    identity = dict(verified_preflight=pre, target=str(args.target) if args.target else None,
                    active_order_sha256=conic.digest_bytes(conic.canonical(active)))
    if args.resume:
        meta = read(resume / "candidate.json")
        assert all(meta[k] == v for k, v in identity.items())
        assert meta["candidate_sha256"] == gate.file_digest(resume / "active_candidate.npz")
        with np.load(resume / "active_candidate.npz", allow_pickle=False) as archive:
            seed = archive["x"]
    else:
        raw = read(seedfile)
        assert raw.keys() == maps.keys()
        assert all(k in maps[k] and maps[k].keys() <= {"", k} for k in active)
        seed = np.array([float((Q(raw[k]) - maps[k].get("", 0)) / maps[k][k]) for k in active])
        del raw
    assert seed.shape == (len(active),) and np.isfinite(seed).all()
    packed = pack(reduced, fit)
    del reduced
    gc.collect()
    result, fit_info = project(packed, seed, args, fit, log)
    del packed
    gc.collect()
    saved = out / "active_candidate.npz"
    np.savez_compressed(saved, x=result)
    candidate = dict(**identity, candidate_sha256=gate.file_digest(saved), numerical_fit=fit_info,
                     source_sha256=pins, fit_seconds=args.seconds, iteration_limit=args.iterations,
                     initial_shift=args.shift, scientific_model_changed=False)
    conic.write_json(out / "candidate.json", candidate)
    exact = {k: Q.from_float(float(v)) for k, v in zip(active, result, strict=True)}
    free = {k: conic.value(q, exact) for k, q in updates.items()}
    completion = complete(free, moments, deferred, conic)
    prepared = {k: conic.value(q, free) for k, q in sub.items()}
    point = {k: conic.value(q, prepared) for k, q in maps.items()}
    assert point["N_D9"] == point["N_B9"] == 0 and point["N_E8"] == point["N_A1"] == 1
    deficit = 1 - sum(v for k, v in point.items() if k.startswith("E_"))
    assert deficit == point[PAIR + "1_1"] == completion["deficit"]
    assert args.target is None or deficit == args.target
    log("original", deficit=float(deficit), failed_deferred=list(completion["failed_deferred_blocks"]))
    model = conic.read_model(FULL / "model.json")
    blocks = sorted(model["blocks"], key=lambda b: len(b["entries"]))
    assert len(blocks) == 237293 and len(model["equations"]) == 17249
    assert set(point) == set(model["variables"]) and len(point) == 54369
    assert all(conic.value(row, point) == 0 for row in model["equations"])
    failed, counts, witnesses, scalars = repair.inspect(model, blocks, point, 16, census=True)
    report = dict(**candidate, status="NO_EXACT_PURE_E8_FEASIBILITY_DECISION", completion=completion,
                  original_model_sha256=digest, original_cones=len(blocks), original_equations=len(model["equations"]),
                  scalar_check=scalars, checks=counts, witnesses=witnesses, accepted_bounds_changed=False)
    if not failed:
        assert not completion["failed_deferred_blocks"] and 0 < deficit <= ETA
        assert point[RADIUS] * deficit >= 1
        saved = out / "original_point.exact.json"
        conic.write_json(saved, point)
        again = {k: Q(v) for k, v in read(saved).items()}
        assert again == point and all(conic.value(row, again) == 0 for row in model["equations"])
        failed, recount, _, _ = repair.inspect(model, blocks, again, 1)
        assert not failed and recount == counts and sum(counts.values()) == len(blocks)
        report.update(status="EXACT_ORIGINAL_SDP_FEASIBLE", original_point_sha256=gate.file_digest(saved),
                      reloaded_original_checked=True, deficit=deficit, radius=point[RADIUS])
    assert fit.pin(paths) == pins
    conic.write_json(out / "result.json", report)
    log("done", status=report["status"], negative_scalars=scalars["negative"])


if __name__ == "__main__":
    main()
