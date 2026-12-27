"""Audit complete compact energy covers, with one H8 control per source version."""
from __future__ import annotations

from argparse import ArgumentParser
import json
import os
from fractions import Fraction as Q
from pathlib import Path
import re

import check_compact_wall_scope as wall
from check_compact_wall_scope import ROOT, DRIVER, digest, parse_region, join_regions

EXAMPLE = "scripts/check_compact_wall_example.py"
OPTIONS = set("""
phase goal labels slices cycles b7 b8 cuts ladder strong strips depth rigid adjacent
tight hi_first interim symmetry angular thin budget local5 local6 local7 b5 b6 chart bands move trees level
parts late period axial corners energy trans seconds early hull cones reach fast memo
half radial links complements cap_rounds spend focused triples single boost visible rescue
recap propagate polish split force_first relay normals retry every exchange joint blocks
warm extend join angle_steps around chord high timing feet polygon paths path_stage guided
hot_stage look_trace common common_limit common_count look_cap corners_all corners_limit
corners_rows corners_price corners_stage points points_cap points_keep favorites early_vertices
early_corner corners_mode slack window window_low tiny mutual partners planes vectors fan grid near prior curves pieces opposite_side bundles bundle_rays frames fork_steps hidden_returns changed_axes projected_steps moved_energy me_period scale_rows ratios fibre_rows fibre_period ray_clip ray_terms ray_shift ray_period face_frames ff_period moving_faces mf_period moved_strips strip_price cross_strip exit_ranges return_caps tie_level tie_space multiply mp_stage mp_period filled_edges finite_links cell_dimension secants share strip_limit
region first height cap face simple root probe pure minor rounds open pair detail report
passes distinct look look_at look_slots look_early deep common_trace favorite_trace
points_trace points_stage points_work corners_trace marks pg_early pg_limit pg_trace
footinfo shiftinfo
edges edges_stage edges_limit edges_slots edges_trace outside tilts tilt_size tilt_start sparse_shift require_same jumps gap_depth gap_stage gap_limit gap_price pivots recent follow follow_limit follow_count follow_axes tubes section section_start section_limit simultaneous simultaneous_price simultaneous_size simultaneous_start rotation steps step_rounds step_width step_margin
""".split())


def ambient_floor(n, near):
    assert n in (9, 10) and near in (0, 1)
    parent = 9000 if n == 9 else 9500
    if not near:
        return parent
    # Pair the extreme points of a minimum enclosing ball with its
    # positive barycentric weights. Use a strict rational underestimate
    # so that an interior centre can be used for every local lift.
    cosh_d = ((n+1)/(1-Q(parent, 10000))-1)/n
    threshold = 9917 if n == 9 else 9979
    assert cosh_d == (11 if n == 9 else Q(219, 10))
    assert Q(parent, 10000) < Q(threshold, 10000) < 1-1/cosh_d**2
    return threshold


def relative(path):
    path = Path(path).resolve()
    assert path.is_relative_to(ROOT/"results")
    return str(path.relative_to(ROOT))


def control(path, inputs):
    record = json.loads(path.read_bytes())
    assert record["status"] == "PASS_BOUNDED_RESEARCH_CHECK"
    assert record["command"] == [EXAMPLE] and record["checker_sha256"] == digest(ROOT/EXAMPLE)
    lines = record["stdout"].splitlines()
    meta, = (json.loads(s) for s in lines if s.startswith('{"input_sha256"'))
    assert meta["input_sha256"] == inputs
    example, = (s.split() for s in lines if s.startswith("inputs "))
    assert example[1:] == [digest(ROOT/k) for k in (
        "data/known_examples/bugaenko_compact_h8.json",
        "scripts/check_arithmetic_dn_opposed_fork_models_20261019.py", EXAMPLE)]
    assert any(s.startswith("H8 midpoint optimal,") for s in lines)
    assert any(s.startswith("strictly dominated vertices 38 ") for s in lines)
    count = sum(s.startswith("POSITIVE_LIFT ") for s in lines)
    assert count >= 2 and lines[-1] == f"distinct actual farthest vertices {count}"
    return count


# Through a maximum only. The right factor of a direct product is
# unchanged. All entries represent complete incident types.
INCIDENT = {
    "B9":    {7: "B7",    6: "B6",    5: "B5"},
    "B8:1":  {7: "B6+A1", 6: "B5+A1", 5: "B4+A1"},
    "D10":   {6: "B6"},
    "D9:1":  {6: "B5+A1"},
    "D9":    {5: "B5"},
    "D8:1":  {5: "B4+A1"},
    "E8:1":  {5: "F4+A1"},
    "E7:3":  {5: "B3+I3"},
    "E7:7":  {5: "B3+I7"},
}


def projected_mask(parent, n, k, coordinates=False):
    """Check the incident type by exact elimination on the main factor."""
    from fractions import Fraction as Q
    code, _, side = parent.partition(":")
    family, r = code[0], int(code[1:])
    projected = INCIDENT[parent][k]
    suffix = {None: "", "": "", "1": "+A1", "3": "+I3", "7": "+I7"}[side]
    outer = (0 if not side else 1 if side == "1" else 2)
    assert r + outer == n and projected.partition("+")[0]+suffix == projected
    s = n-k
    assert family in "BDE" and (s in (2, 3, 4) if family == "B" else s == 4)
    gram = [[Q(2 if i == j else 0) for j in range(r)] for i in range(r)]
    if family == "B":
        gram[-1][-1] = Q(1)
    for i in range(1, r):
        j = (r-(3 if family == "D" else 4)
             if family in "DE" and i == r-1 else i-1)
        gram[i][j] = gram[j][i] = Q(-1)
    drop = (list(range(r-s, r)) if family != "E" else [r-5, r-4, r-3, r-1])
    keep = [i for i in range(r) if i not in drop]
    if code == "E7":
        keep.reverse()
    if coordinates:
        return gram, keep, drop
    for j in drop:
        assert gram[j][j] > 0
        gram = [[gram[a][b]-gram[a][j]*gram[j][b]/gram[j][j]
                 for b in range(r)] for a in range(r)]
    name = projected.partition("+")[0]
    assert int(name[1:]) == len(keep) and name[0] in "BF" and k == len(keep)+outer
    multiple = len(keep)-1 if name[0] == "B" else 2
    for j, b in enumerate(keep):
        assert gram[b][b] > 0
        for i, a in enumerate(keep[:j]):
            g = gram[b][a]
            target = Q(0) if i+1 < j else Q(1, 2 if j == multiple else 4)
            assert g <= 0 and g*g == target*gram[a][a]*gram[b][b]
    return sum(1 << j for j in drop)


def lift_rule(parent, k):
    """Return removal code, larger dimension and attachment mask."""
    main, _, tail = parent.partition(":")
    size = int(main[1:]) + (0 if not tail else 1 if tail == "1" else 2)
    if parent == "E7:7" and k == 7:
        return 7, size, 0
    key = INCIDENT[parent][k]
    r = int(key.split("+")[0][1:])
    removed = 1 if main[0] in "DE" else size-k
    attached = 3 if main == "E7" else 12 if main == "E8" else 1 << (r-1)
    return removed, size, attached


def extension_check():
    """Use the inverse on the removed nodes for all contact classes."""
    from fractions import Fraction as Q
    for typ in (1, 2, 3, 4):
        if typ == 1:
            # D4 leaves first.
            m = [[Q(2 if i == j else 1) for j in range(3)]+[Q(2)] for i in range(3)]
            m.append([Q(2), Q(2), Q(2), Q(4)])
            scale2 = [Q(1)]*4
        else:
            # In B_j use a final normal of squared length two.
            # Its inverse row for the unit Gram is thus multiplied by sqrt(2).
            m = [[Q(2*min(i+1, j+1)) for j in range(typ)] for i in range(typ)]
            for j in range(typ):
                m[-1][j] /= 2
                m[j][-1] /= 2
            scale2 = [Q(1)]*(typ-1)+[Q(2)]
        r = len(m)
        gram = [[Q(scale2[i] if i == j else 0) for j in range(r)] for i in range(r)]
        for i in range(r-1):
            j = 3 if typ == 1 else i+1
            gram[i][j] = gram[j][i] = -Q(1, 1 if typ != 1 and j == r-1 else 2)
        assert all(sum(m[i][l]*gram[l][j] for l in range(r)) == int(i == j)
                   for i in range(r) for j in range(r))
        diag = [m[i][i]*s for i, s in enumerate(scale2)]
        sites = [i for i, value in enumerate(diag) if value < 4]
        assert len(sites) == {1: 3, 2: 2, 3: 2, 4: 1}[typ] and min(diag) >= 2
        for i in sites:
            residual = 1-diag[i]/4
            assert residual == (Q(1, 4) if typ == 3 and i == 2 else Q(1, 2))
            for j in range(len(diag)):
                square = m[i][j]**2 * scale2[i]*scale2[j]
                # Square the ratio C_ij/(2 sqrt(residual*C_jj)).
                assert square >= residual*diag[j]
                if j != i and j in sites:
                    assert square == (1 if typ == 1 else 2)


def projection_region(code, cut, parent, fold, k):
    """Map unchanged data back to the numbered axes before restriction."""
    steps = parse_region(code, k, cut)
    if not steps:
        return ""
    expected, ambient, _ = lift_rule(parent, k)
    assert fold == expected
    if fold == 7:
        # All the surviving axes are perpendicular to both removed
        # normals. Contact with either costs strictly more than one.
        assert parent == "E7:7" and k == 7
        assert all(re.fullmatch(r"[1-7]([FP]|[LYT][0-9]+)", key) for key, _ in steps)
        return code
    full, keep, drop = projected_mask(parent, ambient, k, coordinates=True)
    r = len(full)
    order = keep + list(range(r, ambient))
    assert len(order) == k
    out = []
    for name, branch in steps:
        m = re.fullmatch(r"([1-9])([FP]|[LYTC][0-9]+)", name)
        assert m
        i = int(m[1])-1
        token = m[2]
        axis = order[i]
        if token[0] == "C":
            # Orthogonality to a retained old wall is unchanged by
            # projecting the opposite, provided the old wall is
            # perpendicular to every deleted normal. Its numbered
            # axis need not be the axis on which the step was taken.
            target = order[int(token[1:])-1]
            assert target >= r or not any(full[target][j] for j in drop)
            token = "C"+str(target+1)
        elif token[0] == "T":
            # The span of these unit duals is the same on either side.
            assert sorted(order[:i+1]) == list(range(i+1))
            axis = i
        elif axis >= r:
            assert parent.endswith(":1") and token[0] == "Y" and axis == ambient-1
        else:
            assert not any(full[axis][j] for j in drop)
            for j in drop:
                # Inverse diagonal on deleting axis (unit normal scale).
                test = full
                for l in range(r):
                    if l in (axis, j):
                        continue
                    assert test[l][l] > 0
                    test = [[test[a][b]-test[a][l]*test[l][b]/test[l][l]
                             for b in range(r)] for a in range(r)]
                assert test[j][j] > 0 and full[j][j] >= 4*test[j][j], (parent, i, axis, j)
        out.append(str(axis+1)+token+str(int(branch)))
    return ",".join(out)


def included(outer, inner):
    """The upper-dimensional event inner must imply every literal of outer."""
    if not outer:
        return True
    if not inner:
        return False
    present = set(inner.split(","))
    for term in outer.split(","):
        if term in present:
            continue
        match = re.fullmatch(r"([1-9][0-9]?[YL])([0-9]+)[01]", term)
        if not match:
            return False
        prefix, value = match.groups()
        limits = [int(x[len(prefix):-1]) for x in present
                  if x.startswith(prefix) and x[-1] == term[-1]]
        bound = int(value)
        if not limits or (min(limits) > bound if term[-1] == "1" else max(limits) < bound):
            return False
    return True


def small_face_check():
    """Inverse, contact gap and scalar comparisons for the D5 section."""
    sources = {
        "scripts/check_compact_common_walls.py":
            "8cf4abd914dcbbb0a4bcf74b665ea720fbf308c02a06ea436656c3f83cd065fc",
        "scripts/check_compact_projection.py":
            "cafa1a4fc46a118ba0b615a7bc6c4cafc1db504057d926cb743e036024769e5b",
        "results/compact_common_walls_20261222.json":
            "7a05288bfc30fc1f7d2ce01427ccf97f06e4ba48e889453c8aebeb3973644801"}
    for name, tag in sources.items():
        assert digest(ROOT/name) == tag
    record = json.loads((ROOT/"results/compact_common_walls_20261222.json").read_bytes())
    assert record["status"] == "PASS_BOUNDED_RESEARCH_CHECK"
    assert record["command"] == ["scripts/check_compact_common_walls.py"]
    assert record["checker_sha256"] == sources[record["command"][0]]
    values = dict((a, int(b)) for a,b in re.findall(
        r"^([3-5]+|D4) \d+ native profiles, common wall energy >= (\d+) /1000$",record["stdout"],re.M))
    for name in ("33", "43", "53", "333", "433", "343", "533", "D4"):
        assert values[name] >= (295 if name in ("33","43","53") else 309)
    r = range(5)
    gram = [[Q(int(i==j)) for j in r] for i in r]
    for i,j in ((0,1),(1,2),(2,3),(2,4)):
        gram[i][j] = gram[j][i] = -Q(1,2)
    m = [[Q(2,1),2,2,1,1],[2,4,4,2,2],[2,4,6,3,3],
         [1,2,3,Q(5,2),Q(3,2)],[1,2,3,Q(3,2),Q(5,2)]]
    assert all(sum(m[i][l]*gram[l][j] for l in r) == int(i==j) for i in r for j in r)
    assert all(m[i][i]>=2 for i in r)
    sites = [i for i in r if m[i][i]<4]
    assert sites == [0,3,4]
    for i in sites:
        for j in sites:
            assert 4*m[i][j]**2 >= (4-m[i][i])*(4-m[j][j])
    p, g = Q(2679,10000), Q(3178,10000)
    def T(x):
        return 4*x/(1+x)**2
    assert 2*T(g/2)*T(g)<1 and 3*p/2>g
    for value, d, D in ((p,4,13),(g,3,9)):
        assert d*(2*value)**2 < (1+value**2)**2
        assert D*value**2 < (1-value**2/4)**2
    return sources


def companion_proofs(record, incident, ambient):
    """Prior covers of the same chamber on domains containing this event."""
    opts = dict(x.split("=", 1) for x in record["command"][2:])
    names = record["command"][1].split(",")
    n = int(record["stdout"].split("\ndimension ")[1].split()[0])
    result, expected = {}, []
    for name in names:
        for k in (5, 6):
            b = int(opts.get(f"companion{k}", 0))
            if not b:
                continue
            fold, target = int(opts["fold"]), int(opts["energy"])
            assert ambient == 9 and 4480 <= b < 10000
            if fold == 7:
                assert name == "E7" and n == 7 and k == 5
                parent = "E7:7"
                mask = projected_mask(parent, ambient, 5)
                assert mask == 92
                lower, upper = b-2000, 10000-b
            else:
                assert fold in (2, 3) and n+fold == 9 and k<n and b<target
                parent, = [p for p in ("B9", "B8:1") if INCIDENT[p][n] == name]
                mask = projected_mask(parent, ambient, k) & ~projected_mask(parent, ambient, n)
                assert mask.bit_count() == n-k
                lower, upper = b, target-b
            expected.append(f"COMPANION FACE {k} mask {mask} cost {b} floor {lower} cap {upper}/10000")
            key = INCIDENT[parent][k]
            term = f"{key}@{lift_rule(parent, k)[0]}"
            event = projection_region(opts.get("region", ""), int(opts.get("labels", 9)), parent, fold, n)
            bound = next((entry for key0, entry in incident.items()
                          if key0.partition("#")[0] in (term, key)
                          and entry["dimension"] == k and entry["energy_per_10000"] >= b
                          and included(entry.get("region", ""),event)
                          and entry.get("original_type",parent) == parent), None)
            assert bound is not None, (term,b)
            result.setdefault(parent, []).append(dict(visible=k, cost=b, source=bound["source"]))
    assert [l for l in record["stdout"].splitlines() if l.startswith("COMPANION FACE ")] == expected
    return result


class FaceAnnouncements:
    """Read-only view for the older per-dimension parser.

    The launcher for version 39 prints an allowance immediately *before*
    each dimension line. Validate the exact preambles separately, so a
    preamble is never mistaken for the preceding case's completion line.
    No scope, root, terminal or command lines are changed.
    """

    def __init__(self, path, record, allowance):
        self.path = path
        assert json.loads(path.read_bytes()) == record
        lines = record["stdout"].splitlines(keepends=True)
        starts = [i for i, line in enumerate(lines) if line.startswith("dimension ")]
        assert starts and starts[0] == 2
        tags = [i for i, line in enumerate(lines) if line.startswith("FACE ALLOWANCE ")]
        assert tags == [i-1 for i in starts]
        assert all(lines[i] == allowance+"\n" for i in tags)
        self.body = dict(record, stdout="".join(line for i, line in enumerate(lines) if i not in tags))

    def relative_to(self, root):
        return self.path.relative_to(root)

    def read_bytes(self):
        return json.dumps(self.body, ensure_ascii=True).encode("ascii")


def incident_proofs(path, inputs, record, ambient):
    """Only an earlier test on this same face may raise its radius floor."""
    import check_compact_radius_upper as upper
    command = record["command"]
    names = command[1].split(",")
    options = dict(x.split("=", 1) for x in command[2:])
    assert options.keys() <= OPTIONS | {'small_faces', 'companion5', 'companion6', 'fold', 'hidden', 'unfold', 'u_period', 'u_limit', 'u_move', 'u_join', 'u_pack', 'vertical', 'arms', 'triangle_ends', 'second_lifts', 'hidden_lengths', 'hidden_limit', 'hidden_period'}
    assert not (options.keys() & {"local5", "local6", "local7", "b5"})
    previous = int(options.get("prior", 0))
    assert int(options.get("blocks", 0)) == 0
    target = int(options["energy"])
    n = int(record["stdout"].split("\ndimension ")[1].split()[0])
    assert 5 <= n <= 7 and 4480 <= target <= 10000
    assert 0 <= previous < target
    if previous:
        assert int(options.get("fold", 0))
        assert record["stdout"].count(f"INHERITED ENERGY {previous}/10000") == len(names)
    expected = {v[n]: dict(pure=0, outside=n-int(v[n].split("+")[0][1:]))
                for v in INCIDENT.values() if n in v}
    if n == 7:
        expected["E7"] = dict(pure=0, outside=0)
    assert set(names) <= set(expected)
    fold = int(options.get("fold", 0))
    code = options.get("region", "")
    if "vertical" in options:
        level = int(options["vertical"])
        assert fold == 7 and names == ["E7"] and 1 <= level <= 3
        assert n == 7 and ambient == 9 and target > 8000
        assert record["stdout"].splitlines().count(f"VERTICAL UNITS H9 E7 {level}") == 1
    assert not code or fold
    if any(k in options for k in ('unfold', 'u_period', 'u_limit', 'u_move', 'u_join', 'u_pack')):
        assert 1 <= int(options['unfold']) <= 4
        assert 1 <= int(options.get('u_move', 1)) <= 4
        assert 1 <= int(options.get('u_join', 1)) <= 200000
        assert 1 <= int(options.get('u_pack', 1)) <= 2
        assert fold == 7 or int(options['hidden']) >= 1
        assert 1 <= int(options.get('u_period', 3)) <= 120
        assert 1 <= int(options.get('u_limit', 36)) <= 500
    if 'hidden' in options:
        assert 1 <= int(options['hidden']) <= 4 and 1 <= fold <= 4
    origins = {}
    supported = []
    if fold:
        assert fold in (1, 2, 3, 4, 7)
        assert options["symmetry"] == options["half"] == "0"
        for key in names:
            if key == "E7":
                assert fold == 7
                parents = ["E7:7"]
            else:
                parents = [p for p, table in INCIDENT.items() if table.get(n) == key
                           and lift_rule(p, n)[:2] == (fold, ambient)]
            assert len(parents) == 1
            lift, top, attached = lift_rule(parents[0], n)
            assert lift == fold and top == ambient
            origins[key] = parents[0]
            if code:
                projection_region(code, int(options.get("labels", 9)), parents[0], fold, n)
            supported.append(f"FACE EXTENSION {fold} ambient {top} marked {attached}")
    assert [s for s in record["stdout"].splitlines() if s.startswith("FACE EXTENSION ")] == supported
    assert [s for s in record["stdout"].splitlines() if s.startswith("incident")] == [
        upper.bonds(key, n) for key in names]
    view = path
    if options.get("small_faces") == "1":
        price = (3178 if n == 6 else 3090) if fold == 1 else {2:7150,3:4480,4:3090}[fold]
        ridge = {7:4480,6:3090,5:2679}[n]
        view = FaceAnnouncements(path, record, f"FACE ALLOWANCE {price} {ridge} /10000")
    for key, proof in wall.audit(view, inputs, expected, n, target, 750):
        if proof:
            if fold:
                proof.update(extension=fold, ambient_dimension=ambient, original_type=origins[key])
                mapped = projection_region(code, int(options.get("labels", 9)), origins[key], fold, n)
                if mapped != code:
                    proof.update(projection_region=code, region=mapped)
                key += f"@{fold}"+("#"+mapped if mapped else "")
            yield key, dict(**proof, dimension=n, energy_per_10000=target)


def audit(path, inputs, expected, n, target, floor7, floor8, floor6, height, floor5, obligations):
    record = json.loads(path.read_bytes())
    assert record["status"] == "PASS_BOUNDED_RESEARCH_CHECK"
    assert record["checker_sha256"] == inputs[DRIVER]
    assert record["command"][0] == DRIVER
    lines = record["stdout"].splitlines()
    meta = json.loads(lines[0])
    assert meta["input_sha256"] == inputs, ("stale sources", path)
    assert meta["arguments"] == record["command"][1:]
    names = meta["arguments"][0].split(",")
    assert len(set(names)) == len(names) and set(names) <= set(expected)
    opts = {}
    for option in meta["arguments"][1:]:
        k, value = option.split("=", 1)
        assert k not in opts and value, option
        if k == "region":
            opts[k] = value
        else:
            assert re.fullmatch("[0-9]+", value), option
            opts[k] = int(value)
    assert opts["phase"] == 4 and opts["goal"] == opts.get("probe", 0) == 0
    assert opts.keys() <= OPTIONS, opts.keys() - OPTIONS
    assert all(opts.get(k, 1) in (0, 1) for k in ("cap", "face", "simple"))
    assert 0 <= opts.get("first", 0) <= n
    assert 1 <= opts.get("slices", 4) <= 65536 and opts.get("symmetry", 0) in (0, 1)
    assert opts.get("high", 4096) <= 2**24 and opts.get("hi_first", 0) <= 2**24
    assert opts.get("prior", 0) <= ambient_floor(n, opts.get("near", 0))
    test = opts.get("energy", 10000)
    assert opts.get("root", 0) == 0 and target <= test <= 10000
    assert wall.domains(n, test) == expected
    assert opts.get("height", 550) >= height and opts.get("minor", 1) == 1
    assert opts.get("b5", 448) <= floor5
    assert opts.get("pure", 1) == 1 and opts.get("b6", 448) <= floor6
    assert opts.get("b7", 607) <= floor7 and opts.get("b8", 6975) <= floor8
    assert 6 <= opts.get("labels", 9) <= 200
    code = opts.get("region", "")
    cutoff = opts.get("labels", 9)
    parts = parse_region(code, n, cutoff)
    orient = opts.get("half", 0)
    assert orient in (0, 1)
    assert all(int(k.split("T")[1]) < test for k, bit in parts if "T" in k)
    assert lines[-1] == "Completed geometric checks. Inspect each scope for open boxes."
    starts = [i for i, s in enumerate(lines) if s.startswith("dimension ")]
    assert len(starts) == len(names)
    starts.append(len(lines)-1)
    for idx, name in enumerate(names):
        a, b = starts[idx:idx+2]
        chunk = lines[a:b]
        domain = expected[name]
        prefix = f"dimension {n} energy < {test}/10000 pure side {domain['pure']} "
        assert chunk[0] == prefix+" ".join(f"{k} {opts.get(k, 1)}" for k in ("cap", "face", "simple"))
        if opts.get("prior", 0):
            assert f"INHERITED ENERGY {opts['prior']}/10000" in chunk
        if opts.get("height", 550) < 550:
            assert f"TRIAL HEIGHT ONLY {opts['height']}/1000" in chunk
        if opts.get("b5",448) != 448:
            assert f"TRIAL FIVE COST {opts['b5']}/1000" in chunk
        certified = []
        for k in (5, 6, 7):
            cost = opts.get(f"local{k}", 0)
            if cost:
                mask = projected_mask(name, n, k)
                key = INCIDENT[name][k]+"@"+str(lift_rule(name, k)[0])
                key += "#"+code if code else ""
                obligations[key] = max(cost, obligations.get(key, 0))
                certified.append(f"INCIDENT FACE {k} mask {mask} floor {cost}/10000")
        assert [s for s in chunk if s.startswith("INCIDENT FACE ")] == certified
        costs = [opts.get(k, v) for k, v in (("b6", 448), ("b7", 607), ("b8", 6975))]
        if costs != [448, 607, 6975]:
            assert f"TRIAL FACE COSTS {costs[0]}/1000 {costs[1]}/1000 {costs[2]}/10000" in chunk
        assert sum(s.startswith(f"{name} side {domain['outside']} axis profiles ")
                   for s in chunk) == 1
        assert sum(s.startswith("conditional scope ") for s in chunk) == 1
        assert [s for s in chunk if s.startswith("geometric subdomain ")] == (
            ["geometric subdomain " + code] if code else [])
        line = chunk[-2]
        info = re.fullmatch(
            r"conditional scope (\d+) axis (\d+) restriction (\d+) roots (\d+) "
            r"nodes (\d+) complete (\d+) boxes (\d+) open (\d+) checks (\d+) exact (\d+) .*",
            line)
        assert info, line
        scope, axis, limit, roots, nodes, full, boxes, open_, checks, certified = map(int, info.groups())
        assert scope == (1 << n)-1 and 0 < axis <= n and limit == 0
        assert len([s for s in chunk if s.startswith("root ")]) == roots
        assert certified <= checks and full <= nodes
        if chunk[-1] == ("REGION_COVERED" if parts else "COVERED"):
            assert open_ == 0 and not any(s.startswith("OPEN ") for s in chunk)
            initial, = [s for s in chunk if s.startswith("individual profiles ")]
            counts = initial.split(" sizes ", 1)[1].split(" checks ", 1)[0].split()
            assert len(counts) == n and roots == int(counts[axis-1].split("/")[0])
            assert nodes >= roots
            assert [int(s.split()[1]) for s in chunk if s.startswith("root ")] == list(range(1, roots+1))
            note = dict(source=str(path.relative_to(ROOT)), boxes=boxes, nodes=nodes,
                        checked_prices=certified)
            if test != target:
                note.update(energy_per_10000=test)
            if code:
                note.update(region=code, cutoff=cutoff, half=orient)
            yield name, note
        else:
            assert chunk[-1] in ("STOPPED", "INCOMPLETE")
            yield name, None


def project(n, target, floor7, floor8, bundles, freeze=False, floor6=597, height=550, floor5=448):
    """A bundle consists of a source archive, its control and one or more ledgers.

    A binary proof uses a single version and orientation unless its cuts
    are on an invariant first axis under identical parameter conventions.
    """
    assert n in (9, 10) and 9000 < target <= 10000
    assert 354 <= height <= 550
    assert height == 550 or (floor7 >= 800 and floor8 >= 8500)
    assert 448 <= floor5 <= 940
    assert 597 <= floor6 <= 940
    assert 750 <= floor7 <= 940 and 7900 <= floor8 <= 9400
    selected_centre = False
    expected = wall.domains(n, target)
    covered, conditional, bindings = {}, {}, {}
    attempted = set()
    versions, signatures = [], []
    face_inputs = None
    extension_check()
    # Simultaneously test a step with an unchanged first contact
    # and the nontrivial renumbering of a transverse singleton.
    assert projection_region("6Y143360,1C61,2C11", 10, "D9:1", 1, 6) == (
        "10Y143360,1C101,2C11")
    assert projection_region("2C10", 10, "D9", 1, 5) == "2C10"
    incident, obligations = {}, {}
    local_cases = set().union(*(set(x.values()) for x in INCIDENT.values())) | {'E7'}
    for name, all_types in INCIDENT.items():
        dim = int(name.split(":")[0][1:]) + (0 if ":" not in name else 1 if name.endswith(":1") else 2)
        for k in all_types:
            assert projected_mask(name, dim, k).bit_count() == dim-k
    for index, (archive, example, *paths) in enumerate(bundles):
        assert paths
        save = freeze and index+1 == len(bundles)
        inputs = wall.hashes() if save else wall.archived_hashes(archive)
        assert inputs[DRIVER] == digest(ROOT/DRIVER)
        files = [f"research/global_formulation/compact_walls/{stem}.hpp"
                 for stem in ("stratum", "metric", "symmetry", "interval")]
        signatures.append(tuple(inputs[p] for p in files) if set(files) <= inputs.keys() else None)
        count = control(example, inputs)
        for path in paths:
            path = path.resolve()
            name = relative(path)
            assert name not in bindings
            bindings[name] = digest(path)
            record = json.loads(path.read_bytes())
            opts = dict(x.split("=", 1) for x in record["command"][2:])
            near = int(opts.get("near", 0))
            amount = ambient_floor(n, near)
            names = record["command"][1].split(",")
            if near:
                assert target == 10000
                assert names[0] not in local_cases or int(opts.get("fold", 0))
                selected_centre = True
            assert [s for s in record["stdout"].splitlines() if s.startswith("NEAR DIAMETER ")] == (
                [f"NEAR DIAMETER {n} energy > {amount}/10000"] * (len(names) if near else 0))
            if (int(opts.get("rotation", 0)) >= 4 or int(opts.get("planes", 0)) >= 3
                    or any(f"local{k}" in opts for k in (5, 6, 7))):
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                for label in ("GRID_CONTROL", "DISJUNCTION_LIFT", "EDGE_SUM_CONTROL"):
                    assert sum(s.startswith(label+" ") for s in checks) >= count
            if int(opts.get("grid", 0)) or (int(opts.get("fold", 0)) == 7 and
                                              int(opts.get("exchange", 0)) >= 2):
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(s.startswith("DOTTED_PRICE_CONTROL ") and s.endswith("separate caps")
                           for s in checks) == count
                if int(opts.get("grid", 0)):
                    assert 2 <= int(opts["grid"]) <= 16
                    for label in ("CONTACT_GRID_CONTROL", "CONTACT_PRICE_CONTROL"):
                        assert sum(s.startswith(label+" ") for s in checks) == count
            if int(opts.get("cell_dimension",0)):
                assert 2 <= int(opts["cell_dimension"]) <= 4
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"CLOSED_FACES [1-9]\d* through dimension four",s))
                           for s in checks) == count
            if int(opts.get("finite_links",0)):
                assert int(opts["finite_links"]) == 1 and int(opts["steps"]) > 0 and int(opts["labels"]) >= 7
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"FINITE_LEVELS [1-9]\d* checks [1-9]\d* forbidden",s))
                           for s in checks) == count
            if int(opts.get("filled_edges",0)):
                assert 1 <= int(opts["filled_edges"]) <= 3 and int(opts["steps"]) > 0
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"OCCUPIED_EDGES [1-9]\d* tests [0-9]+ at q [0-9]+ at p [0-9]+ trims",s))
                           for s in checks) == count
            if int(opts.get("multiply",0)):
                assert 1 <= int(opts["multiply"]) <= 4 and int(opts["secants"]) >= 3 and int(opts["prior"])>0
                assert 0<=int(opts.get("mp_stage",4))<=12 and 1<=int(opts.get("mp_period",1))<=1000
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"PRODUCT_LIFT 3 trials 7 sums [1-9]\d* terms with empty simplex",s))
                           for s in checks) == count
            if int(opts.get("frames",0)):
                assert 1 <= int(opts["frames"]) <= 4 and int(opts["secants"]) >= 3
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"FRAME_LIFT 12 upper rows [0-9]+ tightened", s))
                           for s in checks) == count
            if int(opts.get("bundles",0)) or int(opts.get("bundle_rays",0)):
                assert 2 <= int(opts["bundles"]) <= 5 and int(opts["move"])
                assert int(opts.get("bundle_rays",0)) in (0,2,3,4,5)
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"EXCHANGES_CHECKED [1-9]\d* corners [1-9]\d* stars [1-9]\d* rows", s))
                           for s in checks) == count
            if int(opts.get("opposite_side",0)):
                assert 1 <= int(opts["opposite_side"]) <= 4
                assert int(opts["steps"]) and int(opts["pivots"])
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"RETURN_SIDE_CONTROL 392 steps [1-9]\d* sides [0-9]+ further "
                                             r"[0-9]+ hidden [0-9]+ spectrum [1-9]\d* prices", s))
                           for s in checks) == count
            if int(opts.get("opposite_side",0)) >= 4:
                assert sum(bool(re.fullmatch(r"REVERSE_ANGLE 392 directed checks [1-9]\d* bounds",s))
                           for s in checks) == count
            if int(opts.get("pieces",0)):
                assert 1 <= int(opts["pieces"]) <= 4
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert checks.count("REMOVED_NORM_CONTROL 3 inequalities") == count
                assert checks.count("ORTHOGONAL_PRICE_CONTROL 7 supports 2 programs 2 face prices") == count
            if any(k.endswith("/face_frames.hpp") for k in inputs):
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert checks.count("INTERVAL_CAP_CONTROL 2 empty 1 endpoint") == count
            if int(opts.get("ray_terms",0)) or int(opts.get("ray_shift",0)):
                assert int(opts.get("ray_terms",0)) in (0,2,3,4)
                assert int(opts.get("ray_shift",0)) in (0,2,3,4)
                assert int(opts.get("ray_period",1)) in range(1,1001)
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"RAY_LIFT [1-9]\d* splits [1-9]\d* original [1-9]\d* shifted",s))
                           for s in checks)==count
            if int(opts.get("face_frames",0)):
                assert 1 <= int(opts["face_frames"]) <= 4 and int(opts.get("ff_period",1)) in range(1,1001)
                assert int(opts["secants"])>=3 and int(opts["prior"])>0
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"PARTIAL_FRAME_CONTROL [1-9]\d* chords, orders and products",s))
                           for s in checks) == count
            if int(opts.get("moving_faces",0)):
                assert 1 <= int(opts["moving_faces"]) <= 3
                assert 1 <= int(opts.get("mf_period",1)) <= 500
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"MOVED_FACE_LIFT 41 vertices [1-9]\d* chords [1-9]\d* inherited [1-9]\d* universal [1-9]\d* partial \d+ permuted",s))
                           for s in checks) == count
            if int(opts.get("moved_strips",0)):
                assert int(opts["moved_strips"]) in (1,2)
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"MOVED_STRIP_CONTROL [1-9]\d* vertices [0-9]+ supports 48 corners",s))
                           for s in checks) == count
            if int(opts.get("fibre_rows",0)):
                assert int(opts["fold"]) in (1,2,3,4) and int(opts["hidden"])>=3
                assert int(opts["trees"]) and 1<=int(opts["fibre_rows"])<=48
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"FIBRE_LIFT 45 inverse entries [1-9]\d* steps [1-9]\d* rows",s))
                           for s in checks)==count
            if int(opts.get("changed_axes",0)):
                assert 2 <= int(opts["changed_axes"]) <= 4
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"AXIS_CHANGE [1-9]\d* tests [1-9]\d* proposals [1-9]\d* vertices",s))
                           for s in checks)==count
            if int(opts.get("projected_steps",0)):
                assert int(opts["projected_steps"]) in (1,2)
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"PIVOT_LIFT [1-9]\d* steps [1-9]\d* openings [1-9]\d* shadows [1-9]\d* gains",s))
                           for s in checks)==count
            if int(opts.get("moved_energy",0)) or "me_period" in opts:
                assert int(opts["moved_energy"]) in (1,2)
                assert int(opts["prior"])>0 and int(opts["exit_ranges"])>0
                assert 1 <= int(opts.get("me_period",1)) <= 100
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"ENERGY_LIFT [1-9]\d* vertices [1-9]\d* normalized [1-9]\d* tangents",s))
                           for s in checks)==count
            if int(opts.get("scale_rows",0)):
                assert int(opts["scale_rows"])==1
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"JOINT_HEIGHT [1-9]\d* gains",s)) for s in checks)==count
                assert sum(bool(re.fullmatch(r"SCALE_LIFT [1-9]\d* signs [1-9]\d* old contacts",s))
                           for s in checks)==count
            if int(opts.get("ratios",0)):
                assert int(opts["ratios"]) in (1,2)
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"RATIO_LIFT [1-9]\d* vertices [1-9]\d* coefficients [1-9]\d* exterior walls",s))
                           for s in checks)==count
            if int(opts.get("hidden_returns",0)):
                assert int(opts["hidden_returns"]) in (1,2,3) and int(opts["hidden_lengths"])>0
                assert int(opts.get("return_caps",0))>=4
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert checks.count("HIDDEN_DELTA 128 returns")==count
            if int(opts.get("ray_clip",0)):
                assert int(opts["ray_clip"])==1
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"RAY_CUTS 1 rectangle [1-9]\d* directions [1-9]\d* gains",s))
                           for s in checks)==count
            if int(opts.get("cross_strip",0)):
                assert 1<=int(opts["cross_strip"])<=4 and int(opts.get("polygon",0))>=1
                checks=json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"CROSS_STRIP_CONTROL 165 chords 1 hexagon \d+ pairs \d+ rows",s))
                           for s in checks)==count
                if int(opts["cross_strip"]) >= 3:
                    assert sum(bool(re.fullmatch(r"ADVANCE_CONTROL 2100 chords 112 edge frames",s))
                               for s in checks)==count
            if int(opts.get("strip_price",0)):
                assert int(opts["strip_price"]) in (1,2)
                if int(opts["strip_price"])==2:
                    assert int(opts.get("corners",0))>=2
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert checks.count("STRIP_CONTROL 5 6 sides 4 supports") == count
            if "small_faces" in opts:
                assert opts["small_faces"] == "1"
                if face_inputs is None:
                    face_inputs = small_face_check()
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"SMALL_FACE_CONTROL 4 normals 6 pairs [1-9]\d* rows",s))
                           for s in checks) == count
                fold = int(opts["fold"])
                visible = n-(4 if fold == 1 else fold)
                assert (fold,visible) in {(1,5),(1,6),(2,7),(3,6),(4,5)}
                price = (3178 if visible == 6 else 3090) if fold == 1 else {2:7150,3:4480,4:3090}[fold]
                ridge = {7:4480,6:3090,5:2679}[visible]
                assert floor5 >= 448 and floor6 >= 715
                assert [s for s in record["stdout"].splitlines() if s.startswith("FACE ALLOWANCE ")] == [
                    f"FACE ALLOWANCE {price} {ridge} /10000"]*len(names)
            if int(opts.get("exit_ranges",0)):
                assert 1 <= int(opts["exit_ranges"]) <= 2 and int(opts.get("return_caps",0))>=1
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"EXIT_RANGES 1176 directed [1-9]\d* pairs [1-9]\d* projections \d+ components",s))
                           for s in checks)==count
            if int(opts.get("return_caps",0)):
                assert 1 <= int(opts["return_caps"]) <= 5
                if int(opts["return_caps"]) >= 4:
                    checks = json.loads(example.read_bytes())["stdout"].splitlines()
                    assert sum(bool(re.fullmatch(r"COMMON_DELTA [1-9]\d* prices \d+ gains",s))
                               for s in checks)==count
                    assert sum(bool(re.fullmatch(r"DELTA_CONTROL 784 edges [1-9]\d* alternatives "
                                                 r"[1-9]\d* gains",s)) for s in checks)==count
                assert int(opts.get("height",550)) == 550 and int(opts.get("opposite_side",0))>=3
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"RETURN_LIFT 32 edges [0-9]+ attached",s)) for s in checks)==count
                assert sum(bool(re.fullmatch(r"EXIT_HEIGHT 1176 comparisons [1-9]\d* heights "
                                             r"[1-9]\d* bands",s)) for s in checks)==count
            if int(opts.get("tie_level",0)):
                assert 1<=int(opts["tie_level"])<=2 and 1<=int(opts.get("tie_space",1))<=1000
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"TIE_LIFT [1-9]\d* common openings [1-9]\d* rows "
                                             r"[1-9]\d* levels",s)) for s in checks)==count
            if int(opts.get("fork_steps",0)):
                assert 1<=int(opts["fork_steps"])<=2
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"TRIVALENT_LIFT [1-9]\d* forks [1-9]\d* rows 3 shared tests",s))
                           for s in checks) == count
            if int(opts.get("hidden_lengths",0)):
                assert 1<=int(opts["hidden_lengths"])<=3 and 1<=int(opts["fold"])<=4
                assert int(opts["hidden"])>=3 and int(opts["steps"])>0
                assert 1<=int(opts.get("hidden_limit",220))<=1200
                assert 1<=int(opts.get("hidden_period",1))<=2000
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"ORIGINAL_STEPS 96 directions [1-9]\d* separated "
                                             r"[1-9]\d* returned [1-9]\d* dotted levels", s))
                           for s in checks) == count
            if int(opts.get("second_lifts",0)):
                assert 1<=int(opts["second_lifts"])<=6 and int(opts["fold"]) in (1,2,3,4,7)
                assert int(opts["filled_edges"]) >= 3 and int(opts["steps"])>0
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"SECOND_SPECTRUM [1-9]\d* alternatives "
                                             r"[1-9]\d* separated [1-9]\d* triangles", s))
                           for s in checks) == count
            if int(opts.get("triangle_ends",0)):
                assert 1<=int(opts["triangle_ends"])<=6 and int(opts["fold"])==7 and int(opts["vertical"])>=1
                assert int(opts["labels"])>=7
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"TRIANGLE_ENDS [1-9]\d* steps [1-9]\d* disjoint "
                                             r"[1-9]\d* returning [1-9]\d* rows",s))
                           for s in checks) == count
                if int(opts["triangle_ends"]) >= 4:
                    assert sum(bool(re.fullmatch(r"TRIANGLE_STRIP [1-9]\d* common axes 1 return 1 switch",s))
                               for s in checks) == count
                if int(opts["triangle_ends"]) >= 5:
                    assert checks.count("TRIANGLE_BASE 2 ends 2 choices 8 feet")==count
                    assert sum(bool(re.fullmatch(r"TRIANGLE_JOINT [1-9]\d* rows 2 returns",s))
                               for s in checks) == count
                if int(opts["triangle_ends"]) >= 6:
                    assert sum(bool(re.fullmatch(r"GAP_CONTROL 16 perpendicular 16 separated "
                                                 r"[1-9]\d* mixed [1-9]\d* supports",s))
                               for s in checks) == count
            if int(opts.get("arms",0)):
                assert int(opts["arms"]) in (1,2,3) and int(opts["fold"])==7 and int(opts["vertical"])>=1
                if int(opts["arms"])>=3:
                    checks = json.loads(example.read_bytes())["stdout"].splitlines()
                    assert checks.count("ARM_DELTA 1 old triangle 1 double bond")==count
                assert int(opts["labels"])>=7
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"HIDDEN_PAIR 20 shapes [1-9]\d* tests [1-9]\d* discarded [1-9]\d* cap checks",s))
                           for s in checks) == count
            if "vertical" in opts:
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"TRIANGLE_PRICE_CONTROL [1-9]\d* rows and one excluded contact", s))
                           for s in checks) == count
            if int(opts.get("curves", 0)):
                assert 1 <= int(opts["curves"]) <= 3
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(bool(re.fullmatch(r"CIRCLE_CONTROL [1-9]\d* lower [1-9]\d* upper "
                                             r"[1-9]\d* length [1-9]\d* height", s))
                           for s in checks) == count
            if int(opts.get("paths",0))>=6:
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert checks.count("ENDPOINT_DUAL_CONTROL 2 unknowns 3 rules 1 price")==count
                assert sum(s.startswith("REVERSE_CONTROL ") and s.endswith(" pivots")
                           for s in checks)==count
                if int(opts.get("paths",0))>=8:
                    assert sum(bool(re.fullmatch(r"RECOVERED_ENDPOINT_CONTROL [1-9]\d* rows", s))
                               for s in checks)==count
                if int(opts.get("paths",0))>=7:
                    assert sum(bool(re.fullmatch(r"JOINT_CONTACT_CONTROL [1-9]\d* rows", s))
                               for s in checks)==count
            if int(opts.get("unfold", 0)):
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(s.startswith("BLOCK_HEIGHT_CONTROL 4 axes ") and
                           s.endswith("rows 2 exclusions") for s in checks) == count
                if int(opts.get("u_join",0)):
                    assert sum(bool(re.fullmatch(r"DOMAIN_UNION_CONTROL \d+ actual disjoint ranges "
                                                 r"[1-9]\d* test contacts", s))
                               for s in checks) == count
                if int(opts.get("u_move",0)):
                    assert sum(s.startswith("TRANSPORTED_BLOCKS 8 vertices ") and
                               s.endswith(" paired shadows") for s in checks) == count
                if int(opts.get("fold",0)) == 7:
                    assert sum(s.startswith("TRIANGLE_BLOCK_CONTROL 10 steps ") for s in checks) == count
            if int(opts.get("hidden", 0)):
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(s.startswith("HIDDEN_AXIS_CONTROL ") for s in checks) == count
                if int(opts["hidden"]) >= 3:
                    assert sum(s.startswith("RESTORED_LIFT ") for s in checks) == count
                    assert sum(s.startswith("RESTORED_PAIR_CONTROL ") for s in checks) == count
                    assert sum(s.startswith("LIFT_WINDOW_CONTROL ") for s in checks) == count
            if int(opts.get("fold", 0)) == 7:
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(s.startswith("LIFT_WINDOW_CONTROL ") for s in checks) == count
            if int(opts.get("memo", 0)) >= 5:
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                assert sum(s.startswith("COMMON_TABLE_CONTROL ") for s in checks) == count
            if int(opts.get("exchange", 0)) >= 2 or int(opts.get("fold", 0)):
                checks = json.loads(example.read_bytes())["stdout"].splitlines()
                for label in ("DOTTED_PRICE_CONTROL", "DIHEDRAL_STEP_CONTROL"):
                    assert sum(s.startswith(label+" ") for s in checks) == count
            if record["command"][1].split(",")[0] in local_cases:
                if int(opts.get("fold", 0)):
                    checks = json.loads(example.read_bytes())["stdout"].splitlines()
                    assert sum(s.startswith("FACE_EXTENSION_CONTROL ") for s in checks) == count
                    assert floor7 >= 800 and floor8 >= 8500 and floor6 >= 715 and floor5 >= 448
                links = companion_proofs(record, incident, n)
                if links:
                    checks = json.loads(example.read_bytes())["stdout"].splitlines()
                    assert sum(bool(re.fullmatch(r"COMPANION_LIFT [1-9]\d* caps and secants", s))
                               for s in checks) == count
                for key, proof in incident_proofs(path, inputs, record, n):
                    if links:
                        proof["other_projections"] = links[proof["original_type"]]
                    previous = int(opts.get("prior", 0))
                    if previous:
                        identity, _, code = key.partition("#")
                        sources = [a for tag, a in incident.items() if
                                   tag.partition("#")[0] in (identity, identity.partition("@")[0])
                                   and included(tag.partition("#")[2], code)
                                   and a["dimension"] == proof["dimension"]
                                   and a["energy_per_10000"] >= previous]
                        proof["inherited_face_floor"] = previous
                        if sources:
                            proof["inherited_face_proof"] = sources[0]
                        else:
                            universal = {5: 10*floor5, 6: 10*floor6, 7: 10*floor7}
                            assert "extension" in proof and previous <= universal[proof["dimension"]], (key, previous)
                            proof["inherited_dimension_floor"] = universal[proof["dimension"]]
                    if "extension" in proof and (
                            proof["energy_per_10000"] == 10000 or
                            proof["extension"] == 7 and proof["energy_per_10000"] >= 9100):
                        parent = proof["original_type"]
                        assert parent in expected
                        attempted.add(parent)
                        note = dict(**proof, coxeter_face=key.partition("@")[0])
                        if proof["extension"] == 7:
                            note["orthogonal_rank_two_cost"] = 900
                        if "region" in note:
                            cut = note["cutoff"]
                            route = parse_region(note["region"], n, cut)
                            group = (parent, cut, 0, index, ("face", proof["extension"], proof["energy_per_10000"]))
                            conditional.setdefault(group, {})[route] = note
                        else:
                            covered[parent] = note
                    if (key not in incident or
                            proof["energy_per_10000"] > incident[key]["energy_per_10000"]):
                        incident[key] = proof
                assert digest(path) == bindings[name]
                continue
            for key, proof in audit(path, inputs, expected, n, target, floor7, floor8,
                                    floor6, height, floor5, obligations):
                attempted.add(key)
                if proof is None:
                    continue
                if "region" not in proof:
                    covered[key] = proof
                    continue
                cut = proof["cutoff"]
                route = parse_region(proof["region"], n, cut)
                group = (key, cut, proof["half"], index, proof.get("energy_per_10000", target))
                conditional.setdefault(group, {})[route] = proof
            assert digest(path) == bindings[name]
        if save:
            assert wall.hashes() == inputs
            wall.snapshot(archive, inputs)
        assert wall.archived_hashes(archive) == inputs
        versions.append(dict(archive=relative(archive), archive_sha256=digest(archive),
                             control=relative(example), control_sha256=digest(example),
                             positive_lifts=count, logs=list(map(relative, paths))))
    for (key, cut, half, version, checked), leaves in conditional.items():
        group = join_regions(leaves)
        if group and key not in covered:
            covered[key] = dict(regions=group, cutoff=cut, half=half, version=version,
                                **{k: sum(p[k] for p in group)
                                   for k in ("boxes", "nodes", "checked_prices")})
    # A separate binary cover may switch proofs at a fixed geometric cut.
    # Use only stem directions and singletons fixed by all the checked
    # orientations. Projected entries have passed
    # projection_region() before reaching this step. The split implementation
    # and the normalization of its parameters must match byte for byte.
    # In D_r the final two leaves may be exchanged. In the E_7 case
    # the auxiliary dihedral may be reversed. The generator of the
    # B and F projected cases fixes all the primary chain directions.
    fixed_axes = {
        "D10": set(range(1, 9)), "D9": set(range(1, 8)),
        "D9:1": set(range(1, 8)) | {10}, "D8:1": set(range(1, 7)) | {9},
        "E8:1": set(range(1, 10)), "E7:7": set(range(1, 8)),
        "B9": set(range(1, 10)), "B8:1": set(range(1, 10)),
    }
    mixed = {}
    for (key, cut, half, version, checked), leaves in conditional.items():
        if key in covered or key not in fixed_axes:
            continue
        coordinate = signatures[version]
        if coordinate is None:
            continue
        for route, proof in leaves.items():
            if not all((m := re.fullmatch(r"([1-9]|10)([FP]|[LY][0-9]+|C([1-9]|10))", k)) and
                       int(m[1]) in fixed_axes[key] and
                       (m[3] is None or int(m[3]) in fixed_axes[key])
                       for k, v in route):
                continue
            scope = (key, cut, coordinate)
            mixed.setdefault(scope, {})[route] = dict(proof, bundle=version)
    for (key, cut, hashes), leaves in mixed.items():
        group = join_regions(leaves)
        if group and key not in covered:
            axes = sorted({int(re.match(r"[0-9]+", k)[0]) for p in group
                           for k, _ in parse_region(p["region"], n, cut)})
            covered[key] = dict(regions=group, cutoff=cut,
                                **({"split_axis": axes[0]} if len(axes)==1 else
                                   {"split_axes": axes}),
                                split_sources=list(hashes),
                                **{k: sum(p[k] for p in group)
                                   for k in ("boxes", "nodes", "checked_prices")})
    for key, needed in obligations.items():
        identity, _, code = key.partition("#")
        options = [proof for label, proof in incident.items()
                   if label.partition("#")[0] in (identity, identity.partition("@")[0])
                   and included(label.partition("#")[2], code)]
        assert options and max(p["energy_per_10000"] for p in options) >= needed, (key, needed)
    by_pair = [incident[s] for s in ("E7", "E7@7") if s in incident and
               incident[s]["energy_per_10000"] >= 9100]
    if n == 9 and by_pair:
        assert target <= 10000 and "E7:7" in expected
        attempted.add("E7:7")
        covered.setdefault("E7:7", dict(**by_pair[0], coxeter_face="E7",
                                        orthogonal_rank_two_cost=900))
    return dict(status=("FULL_FAMILY_COVERAGE" if covered.keys()==expected.keys()
                        else "PARTIAL_COVERAGE"), dimension=n, energy_per_10000=target,
                **(dict(centre="near_diameter", ambient_floor_per_10000=ambient_floor(n, 1))
                   if selected_centre else {}),
                **({"height_per_1000": height} if height < 550 else {}),
                **({"smaller_faces": face_inputs} if face_inputs else {}),
                **({"floor5_per_1000": floor5} if floor5 != 448 else {}),
                **({"floor6_per_1000": floor6} if floor6 != 597 else {}),
                floor7_per_1000=floor7, floor8_per_10000=floor8, cases=len(expected),
                **(dict(incident=incident, incident_required=obligations) if incident else {}),
                covered=covered, uncovered=sorted(expected.keys()-covered.keys()),
                unattempted=sorted(expected.keys()-attempted), versions=versions, ledgers=bindings,
                scope_checker_sha256=digest(Path(wall.__file__)),
                source_review="pending", accepted_bounds_changed=False)


def replay(report):
    bundles = [[ROOT/d["archive"], ROOT/d["control"], *(ROOT/x for x in d["logs"])]
               for d in report["versions"]]
    actual = project(report["dimension"], report["energy_per_10000"],
                     report["floor7_per_1000"], report["floor8_per_10000"], bundles,
                     floor6=report.get("floor6_per_1000", 597), height=report.get("height_per_1000", 550),
                     floor5=report.get("floor5_per_1000", 448))
    assert actual == report
    return actual


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("run under the serial scientific watchdog with assertions")
    p = ArgumentParser(description=__doc__)
    p.add_argument("--dimension", type=int, choices=(9, 10), required=True)
    p.add_argument("--energy", type=int, required=True)
    p.add_argument("--height", type=int, default=550)
    p.add_argument("--b5", type=int, default=448)
    p.add_argument("--b6", type=int, default=597)
    p.add_argument("--b7", type=int, required=True)
    p.add_argument("--b8", type=int, required=True)
    p.add_argument("--bundle", nargs="+", action="append", type=Path, required=True,
                   help="source archive, example control and ledgers for one version")
    p.add_argument("--freeze-last", action="store_true",
                   help="create the last archive from the present C++ sources")
    args = p.parse_args()
    report = project(args.dimension, args.energy, args.b7, args.b8, args.bundle, args.freeze_last, args.b6, args.height, args.b5)
    print(json.dumps(replay(report), sort_keys=True))


if __name__ == "__main__":
    main()
