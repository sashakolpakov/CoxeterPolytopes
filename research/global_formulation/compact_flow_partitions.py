"""Joint height moments on complete partitions of an edge's opposite wall."""
from copy import deepcopy
from fractions import Fraction as Q
from . import conic
from .compact_nine_strict import SURVIVORS, prefix

DESCRIPTION = "research/global_formulation/compact_flow_partitions.md"


def forms_for_frame(problem, frame, n):
    tag = prefix(frame)
    blocks = {b["name"]: b["entries"][0][0] for b in problem["blocks"]
              if b["name"].startswith(tag + "wall_") and len(b["entries"]) == 1}
    groups = {}
    for name in problem["variables"]:
        if not (name.startswith(tag + "wall_") and name.endswith("_mass")):
            continue
        base = name.removesuffix("mass")
        mask, dotted = map(int, base.removeprefix(tag + "wall_").rstrip("_").split("_"))
        assert 0 < mask < (1 << n) and dotted in (0, 1)
        coords, bounds = [], []
        for i in range(n):
            height = base + "height_" + str(i)
            low, high = (blocks[base + side + str(i)] for side in ("left_", "right_"))
            l, u = -low.get(name, 0), high.get(name, 0)
            assert 0 <= l <= u <= 1
            assert low == conic.form(**{height: 1, name: -l}) and high == conic.form(**{height:-1, name:u})
            coords.append(height)
            bounds.append((l, u))
        groups[name] = (mask, coords, bounds)
    sq = [[conic.form(**{tag + f"square_{min(i,k)}_{max(i,k)}": 1}) for k in range(n)] for i in range(n)]
    eqs = dict(zip(problem["metadata"]["equality_labels"], problem["equations"], strict=True))
    output = []
    for axis in range(n):
        parts = sorted(name for name,(mask,_,_) in groups.items() if mask & (1 << axis))
        assert parts and eqs[tag+f"total_{axis}"] == conic.form(**{tag+"mass":1, **dict.fromkeys(parts,-1)})
        label = tag + f"partition_{axis}_"
        # Gram matrix of (the n heights, one indicator for each cell).
        order = n + len(parts)
        matrix = [[{} for _ in range(order)] for _ in range(order)]
        for i in range(n):
            matrix[i][:n] = sq[i]
        for a, name in enumerate(parts, n):
            matrix[a][a] = conic.form(**{name:1})
            for i, coord in enumerate(groups[name][1]):
                matrix[i][a] = matrix[a][i] = conic.form(**{coord:1})
        output.append(dict(name=label+"gram", entries=matrix))
        for i in range(n):
            for k in range(i+1):
                for a,b in ((0,0),(1,1),(0,1),(1,0)):
                    if i==k and a>b:
                        continue
                    # The two differences from endpoints have the same sign
                    # at corresponding endpoints, and opposite signs otherwise.
                    terms = [sq[i][k]]
                    for name in parts:
                        _,z,box = groups[name]
                        v,w = box[i][a],box[k][b]
                        terms += [conic.form(**{z[i]:-w}),conic.form(**{z[k]:-v}),conic.form(**{name:v*w})]
                    form = conic.times(1 if a==b else -1, conic.plus(*terms))
                    output.append(dict(name=label+f"product_{i}_{k}_{a}_{b}",entries=[[form]]))
    return output


def build(parent):
    cuts = [b for f in sorted(SURVIVORS) for b in forms_for_frame(parent,f,9)]
    names = {b["name"] for b in parent["blocks"]}
    assert len(names.union(b["name"] for b in cuts)) == len(parent["blocks"]) + len(cuts)
    meta = deepcopy(parent["metadata"])
    meta.update(actual_polytope_lift=DESCRIPTION,
                uniform_strengthening_level=meta["uniform_strengthening_level"]+1)
    return conic.model(parent["variables"],[*parent["blocks"],*cuts],parent["equations"],meta), cuts
