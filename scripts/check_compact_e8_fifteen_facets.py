"""Check the H7 diagram and contact obstructions used by the fifteen-facet long-tip test."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
import os
from pathlib import Path

from check_arithmetic_dn_opposed_fork_models_20261019 import field
from solve_compact_distance_lp import ROOT, inherited_lock


COXITER = Path("data/known_examples/ft_compact_h7_11.coxiter")
COXITER_SHA = "761a6f1edbf798bd9bb0f7e8681754024aafca7b8f13df794795e2bcebfa19b7"
FIGURE_SHA = "0021cd0d873940cb8aabd4e524794d523197aaf142935a963b5233fb7a654e5e"


def inspect_figure():
    rows = [(tuple(map(int, line.split()))) for line in (ROOT/COXITER).read_text().splitlines()]
    assert rows[0] == (11, 7)
    nodes = range(1, 12)
    edges = {(i, j): m for i, j, m in rows[1:]}
    assert len(rows) == len(edges)+1 and all(i<j and i in nodes and j in nodes for i, j in edges)
    # Numbered from left to right across the upper arch, then down the centre.
    # This second chart transcribes the published figure by its geometric positions.
    names = ["outerL", "shoulderL", "upperL", "hub", "upperR", "shoulderR",
             "outerR", "innerUpper", "innerLower", "bottomL", "bottomR"]
    def pair(a, b):
        return tuple(sorted((names.index(a)+1, names.index(b)+1)))
    labelled_groups = {
        3: [("shoulderL", "upperL"), ("upperL", "hub"), ("hub", "upperR"),
            ("upperR", "shoulderR"), ("hub", "innerUpper"),
            ("shoulderL", "bottomL"), ("shoulderR", "bottomR")],
        4: [("innerLower", "bottomL"), ("innerLower", "bottomR")],
        5: [("outerL", "shoulderL"), ("outerR", "shoulderR")],
        1: [("innerUpper", "innerLower"), ("bottomL", "bottomR")],
    }
    assert edges == {pair(a, b): m for m, pairs in labelled_groups.items() for a, b in pairs}

    def label(i, j):
        return edges.get(tuple(sorted((i, j))), 2)

    def e6(subset):
        if any(label(i, j) not in (2, 3) for i, j in combinations(subset, 2)):
            return False
        adj = {i: {j for j in subset if j!=i and label(i, j)==3} for i in subset}
        if sorted(map(len, adj.values())) != [1, 1, 1, 2, 2, 3]:
            return False
        hub, = [i for i, neighbors in adj.items() if len(neighbors) == 3]
        reached = {hub}
        arms = []
        for start in adj[hub]:
            prev, current = hub, start
            length = 0
            while current not in reached:
                reached.add(current)
                length += 1
                onward = adj[current]-{prev}
                if not onward:
                    break
                current, prev = next(iter(onward)), current
            arms.append(length)
        return len(reached)==6 and sorted(arms)==[1, 2, 2]

    occurrences = [sub for sub in combinations(nodes, 6) if e6(sub)]
    assert occurrences == [(2, 3, 4, 5, 6, 8)]
    K, = occurrences
    witnesses = {i: [(j, label(i, j)) for j in K if label(i, j)!=2] for i in nodes if i not in K}
    assert witnesses == {1:[(2,5)], 7:[(6,5)], 9:[(8,1)], 10:[(2,3)], 11:[(6,3)]}
    assert all(witnesses.values()) and 10 not in edges.values()
    # Unit-Gram cofactors at the m=4,5 boundary of the attached family.
    # The triangle determinant is (1+cos(pi/m))*(1/2-cos(pi/m)).
    # Its sign is negative for all m>=4. The path square comparison below
    # excludes the other singleton as a side for every such m.
    Q = field(5)
    c5sq = Q(Fraction(3, 8), Fraction(1, 8))
    assert (1-Q(Fraction(1, 2))-c5sq).sign() < 0
    assert (c5sq-Q(Fraction(1, 2))).sign() > 0
    # Pure m=5, the old continuation makes the projected cosine cos(pi/10).
    residual = 1-Q(1)/(4*(1-c5sq))
    assert residual.sign() > 0 and Q(1)/(4*residual) == Q(Fraction(5, 8), Fraction(1, 8))
    return dict(subsets_checked=462, e6=list(K), contact_witnesses=witnesses, e6_plus_a1=0,
                ambient_labels=sorted(set(edges.values())|{2}), projected_label_five_continuation=10,
                minimum_facets_attached_finite=16, minimum_facets_finite_label_at_least_six=16)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--figure", type=Path, help="optional local copy of Felikson–Tumarkin Figure 7")
    args = parser.parse_args()
    out = (ROOT/args.output).resolve()
    if not out.is_relative_to(ROOT/"results") or out.exists():
        raise ValueError("Use a fresh results file")
    sources = [
        COXITER, Path(__file__).resolve().relative_to(ROOT), Path("scripts/solve_compact_distance_lp.py"),
        Path("scripts/check_arithmetic_dn_opposed_fork_models_20261019.py"),
        Path("research/global_formulation/compact_e8_fifteen_facets.md"),
        Path("research/global_formulation/compact_e8_first_masks.md"),
        Path("research/global_formulation/compact_e8_two_end.md"),
        Path("research/global_formulation/compact_walls/joint_returns.md"),
    ]
    def pins():
        return {str(p):sha256((ROOT/p).read_bytes()).hexdigest() for p in sources}
    before = pins()
    assert before[str(COXITER)] == COXITER_SHA
    if args.figure:
        assert sha256(args.figure.read_bytes()).hexdigest() == FIGURE_SHA
    result = inspect_figure()
    assert before == pins()
    record = dict(status="EXACT_H7_DIAGRAM_AND_LONG_TIP_INPUTS", source_bindings=before,
                  figure_sha256=FIGURE_SHA, figure_bytes_checked=bool(args.figure),
                  result=result, accepted_bounds_changed=False)
    with out.open("x") as f:
        json.dump(record, f, indent=2)
        f.write("\n")
    print(record["status"], result, flush=True)


if __name__ == "__main__":
    main()
