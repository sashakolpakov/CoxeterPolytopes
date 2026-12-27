"""Check the nerve of violated wall caps on a finite sphere."""

from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
import json
from pathlib import Path

from flint import fmpq_mat

from build_compact_radial_reflected_corners import digest
from solve_compact_distance_lp import ROOT, inherited_lock


def topology(simplices, dimension):
    counts = Counter(map(len,simplices))
    assert max(counts) == dimension
    faces = {face:i for i,face in enumerate(sorted(f for f in simplices if len(f)==dimension-1))}
    pivots = {}
    for top in sorted(f for f in simplices if len(f)==dimension):
        column = sum(1 << faces[face] for face in combinations(top,dimension-1))
        while column:
            pivot = column.bit_length()-1
            if pivot not in pivots:
                pivots[pivot] = column
                break
            column ^= pivots[pivot]
    return dict(simplices_by_order=[counts[i] for i in range(1,dimension+1)],
                euler_characteristic=sum((-1)**(i-1)*n for i,n in counts.items()),
                top_boundary_rank_mod_two=len(pivots),
                top_betti_mod_two=counts[dimension]-len(pivots))


def one_cusp(path):
    assert digest(path) == "73ed9157e211b3e1d21d52fb8a09a6c6eb72fd895041ad2b9fd13970b8261219"
    rec = json.loads(path.read_bytes())["face_records"][0]
    gram, basis = rec["projected_gram"], rec["basis_wall_indices"]
    rays = [row["primitive_basis_coordinates"] for row in rec["extreme_rays"]]
    center = list(map(sum,zip(*rays,strict=True)))
    raw = [-sum(a*g[j] for a,j in zip(center,basis,strict=True)) for g in gram]
    norm = sum(a*raw[j] for a,j in zip(center,basis,strict=True))
    assert min(raw)>0 and norm>0
    simplices, previous = set(), {()}
    for size in range(1,11):
        layer = set()
        for S in combinations(range(len(gram)),size):
            if any(face not in previous for face in combinations(S,size-1)):
                continue
            block = fmpq_mat([[gram[i][j] for j in S] for i in S])
            if block.det()<=0:
                continue
            h = fmpq_mat([[raw[i]] for i in S])
            if (h.transpose()*block.inv()*h)[0,0] < 24*norm:
                layer.add(S)
        simplices.update(layer)
        previous = layer
    return topology(simplices,9)


def compact(path):
    assert digest(path) == "c17ac49e443918e61e541c9de35c7f29da9120e22bd9883678cc8091a2f4fc5c"
    vertices = json.loads(path.read_bytes())["geometry"]["vertices"]
    # For this compact fixture every elliptic set is contained in a finite
    # vertex. The dedicated midpoint certificate puts all vertices strictly
    # inside the test sphere. Hence all elliptic sets occur on the sphere.
    simplices = {tuple(sorted(S)) for v in vertices for k in range(1,9) for S in combinations(v,k)}
    return topology(simplices,8)


def main():
    inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    out = (ROOT/parser.parse_args().out).resolve()
    if not __debug__ or out.parent != ROOT/"results" or out.exists():
        raise ValueError("Enable assertions and use a fresh output in results.")
    conway_path = ROOT/"results/conway_nine_a14_a2_20261225.json"
    h8_path = ROOT/"data/known_examples/bugaenko_compact_h8.json"
    radius_path = ROOT/"results/compact_diameter_sphere_cover_20261226.json"
    reference = json.loads(radius_path.read_bytes())["controls"]["one_cusped_conway_h9"]
    assert reference["finite_diameter_squared_cosh"] == "25"
    cases = dict(conway_h9=one_cusp(conway_path),bugaenko_h8=compact(h8_path))
    assert cases["conway_h9"]["top_betti_mod_two"] == 0
    assert cases["bugaenko_h8"]["top_betti_mod_two"] == 1
    with out.open("x") as stream:
        json.dump(dict(controls=cases,source_hashes={p.name:digest(p) for p in
                  [conway_path,h8_path,radius_path,Path(__file__)]}),stream,indent=2)
        stream.write("\n")
    print(cases,flush=True)


if __name__ == "__main__":
    main()
