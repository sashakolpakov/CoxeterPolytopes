"""Test the vertex masks of the compact P8 tube for a Coxeter relabeling."""

from argparse import ArgumentParser
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from time import monotonic

from flint import fmpz_mat
from solve_compact_distance_lp import ROOT, inherited_lock


def minimal_nonface_witness(face, vertices):
    support = set(face)
    assert not any(support <= v for v in vertices)
    return {str(i): sorted(next(v for v in vertices if support - {i} <= v)) for i in face}


@lru_cache(maxsize=10000)
def spherical(bonds):
    """Sylvester's criterion for 2I minus the adjacency matrix."""
    nodes = sorted({i for bond in bonds for i in bond})
    if len(nodes) < 3:
        return True
    edges = set(bonds)
    for size in range(3, len(nodes)+1):
        sub = nodes[:size]
        gram = fmpz_mat([[2 if i == j else -int(tuple(sorted((i,j))) in edges)
                          for j in sub] for i in sub])
        if gram.det() <= 0:
            return False
    return True


def square_test(vertices, missing, seconds, node_limit):
    pairs = {e for v in vertices for e in combinations(sorted(v),2)}
    absent = [tuple(m) for m in missing if len(m) == 2]
    d9 = {(i,i+1) for i in range(7)} | {(6,8)}
    fixed = frozenset((i+k,j+k) for i,j in d9 for k in (0,9))
    fixed_right = {e for k in (0,9) for e in combinations(range(k, k+9),2)} - fixed
    assert fixed | fixed_right <= pairs
    squares = []
    for a,b in combinations(absent,2):
        if set(a) & set(b):
            continue
        cross = {tuple(sorted((x,y))) for x in a for y in b}
        if cross <= pairs and not cross & fixed:
            squares.append((a,b,frozenset(cross-fixed_right)))
    assert all(spherical(tuple(sorted(e for e in fixed if set(e) <= v))) for v in vertices)
    containing = {e: [j for j,v in enumerate(vertices) if set(e) <= v]
                  for e in {e for _,_,row in squares for e in row}}
    deadline = monotonic()+seconds
    visited = 0
    proof = []
    class Budget(Exception):
        pass
    def visit(chosen):
        nonlocal visited
        visited += 1
        if visited > node_limit or monotonic() > deadline:
            raise Budget
        pending = [row for row in squares if not chosen & row[2]]
        if not pending:
            return chosen, None
        a,b,options = min(pending, key=lambda row: len(row[2]))
        children = []
        for edge in sorted(options):
            enlarged = chosen | {edge}
            violation = next((j for j in containing[edge]
                              if not spherical(tuple(sorted(e for e in enlarged if set(e) <= vertices[j])))), None)
            if violation is not None:
                children.append(dict(edge=edge,nonpositive_vertex=sorted(vertices[violation])))
                continue
            winner, node = visit(enlarged)
            if winner is not None:
                return winner, None
            children.append(dict(edge=edge,child=node))
        proof.append(dict(disjoint_pairs=[a,b],children=children))
        return None,len(proof)-1
    try:
        winner, root = visit(fixed)
    except Budget:
        return dict(status="BOUNDED_BOND_TEST_UNRESOLVED",visited=visited)
    if winner is not None:
        assert not (winner & fixed_right) and fixed <= winner
        assert all(winner & row for _,_,row in squares)
        assert all(spherical(tuple(sorted(e for e in winner if set(e) <= v))) for v in vertices)
        return dict(status="SPHERICAL_AND_SQUARE_RELAXATION_FEASIBLE",bonds=sorted(winner),
                    independently_tested_vertex_masks=len(vertices),visited=visited)
    def replay(node,chosen):
        rec = proof[node]
        a,b = rec["disjoint_pairs"]
        cross = {tuple(sorted((x,y))) for x in a for y in b}
        assert a in absent and b in absent and not set(a) & set(b) and cross <= pairs
        assert not cross & chosen
        assert {c["edge"] for c in rec["children"]} == cross-fixed_right
        for c in rec["children"]:
            more = chosen | {c["edge"]}
            if "child" in c:
                assert c["child"] < node
                replay(c["child"],more)
            else:
                v = frozenset(c["nonpositive_vertex"])
                assert v in vertices and not spherical(tuple(sorted(e for e in more if set(e) <= v)))
    replay(root,fixed)
    return dict(status="EXCLUDED_BY_D9_SPHERES_AND_SQUARES",proof_nodes=proof,
                proof_root=root,visited=visited)


def main():
    inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--input",required=True,type=Path)
    parser.add_argument("--out",required=True,type=Path)
    args = parser.parse_args()
    source,out = ((ROOT / p).resolve() for p in (args.input,args.out))
    assert __debug__ and out.is_relative_to(ROOT/"results") and not out.exists()
    raw = json.loads(source.read_bytes())
    vertices = [frozenset(v) for v in raw["incident_facets"]]
    assert vertices and all(len(v) == 9 for v in vertices) and len(raw["facet_labels"]) == 29
    missing = sorted(tuple(sorted(m)) for m in raw["minimal_nonfaces"])
    large = [m for m in missing if len(m) > 5]
    if large:
        face = min(large,key=lambda m: (len(m),m))
        result = dict(status="EXCLUDED_BY_MINIMAL_NONFACE_ABOVE_LANNER_RANK_FIVE",
                      facets=face,vertex_after_deletion=minimal_nonface_witness(face,vertices))
    else:
        result = square_test(vertices,missing,60,100000)
    result.update(input=source.relative_to(ROOT).as_posix(),input_sha256=sha256(source.read_bytes()).hexdigest(),
                  worker_sha256=sha256(Path(__file__).read_bytes()).hexdigest())
    out.write_text(json.dumps(result,indent=2)+"\n")
    print(result["status"],result.get("facets"),flush=True)


if __name__ == "__main__":
    main()
