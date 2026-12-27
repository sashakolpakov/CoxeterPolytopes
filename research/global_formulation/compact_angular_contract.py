"""Search for exact zero implications using a weighted maximum argument.

The float search only nominates rows.  verify() reads those rows again
over Q, including the signs on every coordinate dropped from a bound.
This is an auxiliary certificate search, never a reduction or preflight.
"""
from array import array
from collections import deque
from fractions import Fraction
from itertools import chain
from math import isfinite, ldexp
from time import monotonic


DESCRIPTION = "research/global_formulation/compact_angular_contract.md"
SCHEMA = "compact-angular-positive-contraction-v1"


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _shape(names, rows, ng, cap):
    _require(type(ng) is int and 0 <= ng <= len(rows), "Invalid inequality count")
    _require(cap is None or type(cap) is int and 0 <= cap < ng, "Invalid cap index")
    _require(len(names) == len(set(names)), "Duplicate coordinate")


def _record(records, fields):
    _require(isinstance(records, list), "Expected a list of witnesses")
    for entry in records:
        _require(isinstance(entry, list) and len(entry) == fields and
                 all(type(x) is int for x in entry), "Invalid integer witness")
        yield entry


def _policy_row(rows, ng, cap, key):
    i = abs(key)-1
    _require(0 <= i < len(rows) and i != cap and (key > 0 or i >= ng),
             "Invalid oriented row")
    row, constant = rows[i]
    _require(not constant and row and
             all(type(v) is int or isinstance(v, Fraction) for v in row.values()),
             "Nonhomogeneous or inexact row")
    return row if key > 0 else {j: -v for j, v in row.items()}


def verify(names, rows, ng, cap, certificate):
    """Check the JSON witness solely against the supplied exact input.

    Coordinates are zero based. All rows are one based, and only equations
    may have negative row numbers. Source digest checks belong to the caller.
    """
    _shape(names, rows, ng, cap)
    _require(set(certificate) == {"schema", "bounds", "units"} and
             certificate["schema"] == SCHEMA, "Unknown contraction schema")
    n = len(names)
    units = set()
    for j, key in _record(certificate["units"], 2):
        _require(0 <= j < n and j not in units and 1 <= key <= ng, "Invalid unit index")
        row = _policy_row(rows, ng, cap, key)
        _require(len(row) == 1 and row.get(j, 0) > 0, "Missing nonnegative coordinate")
        units.add(j)
    weights, groups = {}, {}
    for j, weight, key in _record(certificate["bounds"], 3):
        _require(j in units and j not in weights and weight > 0, "Invalid target or weight")
        weights[j] = weight
        groups.setdefault(key, []).append(j)
    used = set()
    for key, targets in groups.items():
        row = _policy_row(rows, ng, cap, key)
        _require(row.keys() <= units, "Unsigned coordinate in supporting row")
        used.update(row)
        rhs = 0
        for j, a in row.items():
            if a > 0:
                _require(j in weights, "Dependency outside the contraction")
                rhs += a*weights[j]
        for j in targets:
            _require(-row.get(j, 0)*weights[j] > rhs, "Not a strict contraction")
    _require(used == units, "Unused sign witness")
    return dict(forced_indices=sorted(weights), forced_count=len(weights),
                supporting_rows=len(groups), sign_rows=len(units),
                status="EXACT_ZERO_IMPLICATIONS_VERIFIED" if weights else "EMPTY_WITNESS")


def _number(v):
    try:
        a = float(v)
    except OverflowError:
        return 0.
    return a if isfinite(a) else 0.


class _Bounds:
    """Oriented rows with distinct packed lists for positive and negative terms."""
    def __init__(self):
        self.keys = array("q")
        self.ps, self.ns = array("I", [0]), array("I", [0])
        self.pc, self.nc = array("I"), array("I")
        self.pv, self.nv = array("d"), array("d")

    def append(self, key, pos, neg):
        self.keys.append(key)
        for j, v in pos:
            self.pc.append(j)
            self.pv.append(v)
        for j, v in neg:
            self.nc.append(j)
            self.nv.append(v)
        self.ps.append(len(self.pc))
        self.ns.append(len(self.nc))

    def relax(self, b):
        # Taking the midpoint avoids ping-pong on a two-cycle.
        ps, pc, pv = self.ps, self.pc, self.pv
        ns, nc, nv = self.ns, self.nc, self.nv
        trial = b.copy()
        for i in range(len(self.keys)):
            value = 0.
            for h in range(ps[i], ps[i+1]):
                value += pv[h]*b[pc[h]]
            for h in range(ns[i], ns[i+1]):
                j = nc[h]
                if value < trial[j]*nv[h]:
                    trial[j] = value/nv[h]
        return [(x+y)*.5 for x, y in zip(b, trial, strict=True)]

    def candidates(self, b):
        # Each row is an alternative proof for every eligible negative term.
        ps, pc, pv = self.ps, self.pc, self.pv
        ns, nc, nv = self.ns, self.nc, self.nv
        keep = bytearray(len(nc))
        count = [0]*len(b)
        reverse = [None]*len(b)
        for i in range(len(self.keys)):
            value = 0.
            for h in range(ps[i], ps[i+1]):
                value += pv[h]*b[pc[h]]
            used = False
            for h in range(ns[i], ns[i+1]):
                j = nc[h]
                if value < (1-1e-12)*b[j]*nv[h]:
                    count[j] += 1
                    keep[h] = 1
                    used = True
            if used:
                for h in range(ps[i], ps[i+1]):
                    j = pc[h]
                    if reverse[j] is None:
                        reverse[j] = array("I")
                    reverse[j].append(i)
        # An unsupported positive term invalidates every use of the row.
        todo = deque(j for j, c in enumerate(count) if not c)
        dead = bytearray(len(self.keys))
        while todo:
            j = todo.popleft()
            for i in reverse[j] or ():
                if dead[i]:
                    continue
                dead[i] = 1
                for h in range(ns[i], ns[i+1]):
                    if keep[h]:
                        k = nc[h]
                        count[k] -= 1
                        if not count[k]:
                            todo.append(k)
        chosen = {}
        for i, key in enumerate(self.keys):
            if not dead[i]:
                for h in range(ns[i], ns[i+1]):
                    if keep[h]:
                        chosen.setdefault(nc[h], key)
        return chosen


def _exact(rows, ng, cap, units, chosen, weights):
    # Rounding may nominate an invalid witness. Reject it and all dependents
    # before building the independent, replayable certificate.
    group = {}
    for j, key in chosen.items():
        group.setdefault(key, []).append(j)
    bad, reverse = set(), {}
    for key, targets in group.items():
        row = _policy_row(rows, ng, cap, key)
        rhs = 0
        for j, v in row.items():
            if v > 0:
                rhs += v*weights[j]
                reverse.setdefault(j, []).append(key)
                if j not in chosen:
                    bad.update(targets)
        bad.update(j for j in targets if -row[j]*weights[j] <= rhs)
    todo = deque(bad)
    while todo:
        for key in reverse.pop(todo.popleft(), ()):
            for j in group.pop(key, ()):
                if j not in bad:
                    bad.add(j)
                    todo.append(j)
    bounds = [[j, weights[j], chosen[j]] for j in sorted(chosen.keys()-bad)]
    used = set()
    for key in {k for _, _, k in bounds}:
        used.update(rows[abs(key)-1][0])
    return dict(schema=SCHEMA, bounds=bounds, units=[[j, units[j]] for j in sorted(used)])


def find(names, rows, ng, cap, *, rounds=48, seconds=150, progress=None,
         width=32, max_terms=4_000_000):
    """Return a JSON-safe (certificate, stats) for an independently checked subset.

    The soft search budget excludes replay. A stop cannot certify completeness.
    Progress, if supplied, is called as progress(stage, **fields).
    """
    _shape(names, rows, ng, cap)
    _require(1 <= rounds <= 256 and 1 <= width <= 65536 and
             1 <= max_terms <= 16_000_000 and seconds > 0, "Invalid search budget")
    start = monotonic()
    n = len(names)
    packed = all(hasattr(rows, a) for a in ("starts", "columns", "values", "numbers", "constant"))
    units = {}
    for i in range(ng):
        if i == cap or packed and rows.starts[i+1]-rows.starts[i] != 1:
            continue
        a, b = rows[i]
        if not b and len(a) == 1:
            j, v = next(iter(a.items()))
            if v > 0:
                units.setdefault(j, i+1)
    if packed:
        floats = array("d", map(_number, rows.numbers))
    data = _Bounds()
    scanned = skipped_width = skipped_unsigned = unusable_numeric = 0
    deadline = start+seconds
    # Give the marginal equations first claim on a limited term budget.
    for i in chain(range(ng, len(rows)), range(ng)):
        if scanned % 4096 == 0 and monotonic() >= deadline:
            break
        scanned += 1
        if i == cap:
            continue
        if packed:
            if rows.constant[i]:
                continue
            first, last = rows.starts[i], rows.starts[i+1]
            size = last-first
            items = ((rows.columns[h], floats[rows.values[h]]) for h in range(first, last))
        else:
            a, c = rows[i]
            if c:
                continue
            size = len(a)
            items = ((j, _number(v)) for j, v in a.items())
        if size > width:
            skipped_width += 1
            continue
        pos, neg = [], []
        for j, v in items:
            if j not in units:
                skipped_unsigned += 1
                break
            if not v:
                unusable_numeric += 1
                break
            (pos if v > 0 else neg).append((j, abs(v)))
        else:
            orientations = int(bool(neg))+int(i >= ng and bool(pos))
            if len(data.pc)+len(data.nc)+size*orientations > max_terms:
                break
            if neg:
                data.append(i+1, pos, neg)
            if i >= ng and pos:
                data.append(-i-1, neg, pos)
    stats = dict(scanned=scanned, source_rows=len(rows), signed_coordinates=len(units),
                 columns=n, skipped_width=skipped_width, skipped_unsigned=skipped_unsigned,
                 unusable_numeric=unusable_numeric, oriented_rows=len(data.keys),
                 terms=len(data.pc)+len(data.nc), width=width, max_terms=max_terms)
    if progress:
        progress("contraction_candidates", **stats)
    b = [1.]*n
    done = 0
    while done < rounds and monotonic() < deadline:
        next_b = data.relax(b)
        done += 1
        if next_b == b:
            break
        b = next_b
        if progress and done % 8 == 0:
            progress("contraction_iteration", iteration=done, elapsed=monotonic()-start)
    chosen = data.candidates(b)
    del data
    # b starts at one and decreases at most twofold per round. This
    # common power of two captures its binary64 values as integers.
    weights = [max(1, int(ldexp(v, done+54))) for v in b]
    certificate = _exact(rows, ng, cap, units, chosen, weights)
    result = verify(names, rows, ng, cap, certificate)
    stats.update(rounds=done, requested_rounds=rounds, proposed=len(chosen),
                 verified=result["forced_count"], elapsed_seconds=monotonic()-start,
                 exhaustive_claimed=False, solver_ready=False)
    return certificate, stats
