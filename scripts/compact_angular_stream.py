"""Read a frozen scalar angular LP without a second in-memory JSON tree."""
from array import array
from fractions import Fraction as Q
import hashlib
import json


def encoded(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


class Reader:
    """Consume the canonical blocks and equations arrays one object at a time."""
    def __init__(self, stream):
        self.stream = stream
        self.decoder = json.JSONDecoder()
        self.buffer = ""
        self.at = 0
        self.digest = hashlib.sha256()

    def fill(self):
        more = self.stream.read(1 << 20)
        if not more:
            raise ValueError("Truncated canonical scalar LP")
        self.buffer = self.buffer[self.at:] + more
        self.at = 0

    def accept(self, text):
        while len(self.buffer)-self.at < len(text):
            self.fill()
        if not self.buffer.startswith(text, self.at):
            return False
        self.at += len(text)
        self.digest.update(text.encode("ascii"))
        return True

    def array_items(self):
        if self.accept("]"):
            return
        while True:
            while True:
                try:
                    obj, end = self.decoder.raw_decode(self.buffer, self.at)
                    break
                except json.JSONDecodeError:
                    self.fill()
            assert isinstance(obj, dict) and self.accept(encoded(obj)) and self.at == end
            yield obj
            if self.accept("]"):
                return
            assert self.accept(",")

    def tail(self):
        # Canonical JSON fixes the top-level key order. Verify the round trip
        # before interpreting indices in any saved support.
        text = self.buffer[self.at:] + self.stream.read()
        obj = json.loads("{"+text)
        assert set(obj) == {"metadata", "schema", "variables"}
        assert encoded(obj)[1:] == text
        self.digest.update(text.encode("ascii"))
        return obj


class Packed:
    """Compact integer indices with one exact rational per distinct coefficient."""
    def __init__(self):
        self.starts = array("I", [0])
        self.columns = array("I")
        self.values = array("I")
        self.constant = array("I")
        self.numbers = [Q()]
        self.lookup = {"0": 0}
        self.symbols = {}

    def number(self, s):
        assert isinstance(s, str)
        if s not in self.lookup:
            self.lookup[s] = len(self.numbers)
            self.numbers.append(Q(s))
        return self.lookup[s]

    def append(self, row):
        self.constant.append(self.number(row.get("", "0")))
        for name, s in row.items():
            if not name:
                continue
            i = self.symbols.setdefault(name, len(self.symbols))
            j = self.number(s)
            if self.numbers[j]:
                self.columns.append(i)
                self.values.append(j)
        self.starts.append(len(self.columns))

    def finish(self, names):
        assert all(isinstance(k, str) and k for k in names) and len(set(names)) == len(names)
        assert self.symbols.keys() == set(names)
        perm = array("I", [0])*len(names)
        for i, name in enumerate(names):
            perm[self.symbols[name]] = i
        self.columns = array("I", (perm[i] for i in self.columns))
        del self.lookup, self.symbols

    def __len__(self):
        return len(self.constant)

    def __getitem__(self, i):
        return ({self.columns[k]: self.numbers[self.values[k]]
                 for k in range(self.starts[i], self.starts[i+1])},
                self.numbers[self.constant[i]])


class View:
    def __init__(self, rows, start, stop):
        self.rows, self.span = rows, range(start, stop)

    def __len__(self):
        return len(self.span)

    def __iter__(self):
        return (self.rows[i] for i in self.span)


def load(path, digest):
    rows = Packed()
    with path.open(encoding="ascii", newline="") as source:
        reader = Reader(source)
        assert reader.accept('{"blocks":[')
        for block in reader.array_items():
            (line,) = block["entries"]
            (a,) = line
            rows.append(a)
        ng = len(rows)
        assert reader.accept(',"equations":[')
        for a in reader.array_items():
            rows.append(a)
        assert reader.accept(",")
        rest = reader.tail()
        assert reader.digest.hexdigest() == digest
    assert rest["schema"] == "coxeter-global-affine-sdp-v1"
    names, meta = rest["variables"], rest["metadata"]
    rows.finish(names)
    assert len(meta["equality_labels"]) == len(rows)-ng
    print("Original LP", len(names), ng, len(rows)-ng, "terms", len(rows.columns),
          "distinct coefficients", len(rows.numbers), flush=True)
    return names, rows, ng, meta


def replay(path, digest, objective, report, solver):
    """Independent replay after reloading the frozen input, including the cap."""
    names, rows, ng, _ = load(path, digest)
    assert report["schema"] == "projected-scalar-lp-exact-optimization-v1"
    assert report["maximize"] is True and report["model_sha256"] == digest
    assert report["objective_sha256"] == solver._digest(objective)
    assert objective == {"slack": Q(1)}
    q = {names.index("slack"): Q(1)}
    p = report["primal"]
    assert set(p["values"]) == set(names)
    x = [Q(p["values"][v]) for v in names]
    a = solver._primal(View(rows, 0, ng), View(rows, ng, len(rows)), q, Q(), x)
    assert a["objective"] == Q(p["objective"])
    result = dict(exact_primal_verified=True, lower_bound=str(a["objective"]),
                  exact_dual_verified=False, exact_optimum_verified=False,
                  parent_SDP_feasibility_claimed=False)
    if "dual" in report:
        dual = report["dual"]
        g = list(map(Q, dual["scalar_multipliers"]))
        e = list(map(Q, dual["equality_multipliers"]))
        assert len(g) == ng and len(e) == len(rows)-ng and min(g) >= 0
        residual = dict(q)
        constant = Q()
        for k, price in enumerate(g+e):
            if price:
                row, b = rows[k]
                constant += b*price
                for j, c in row.items():
                    residual[j] = residual.get(j, Q())+price*c
        assert not any(residual.values())
        assert constant == Q(dual["upper_bound"]) == Q(report["objective_value"]) == a["objective"] == 0
        result.update(exact_dual_verified=True, upper_bound="0", exact_optimum_verified=True)
    return result
