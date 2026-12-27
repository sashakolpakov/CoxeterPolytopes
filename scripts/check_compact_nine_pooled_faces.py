"""Test cycle closure on competing realized mirror choices above the Bugaenko facet."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from flint import arb, arb_mat, ctx
import networkx as nx

from check_conway_nine_intersecting_caps import frame, normalized, stack
from solve_compact_distance_lp import ROOT, inherited_lock


def main():
    inherited_lock()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out",type=Path,required=True)
    out = (ROOT / ap.parse_args().out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT / "results"):
        raise ValueError("Use a fresh result path with assertions enabled")
    ctx.prec = 192
    base = ROOT/"results/compact_nine_tetrahedron_caps_20261226.json"
    patch = ROOT/"results/conway_nine_two_face_patch_20261226.json"
    data, tile = [json.loads(p.read_bytes()) for p in (base, patch)]
    for name, digest in (data["source_sha256"] | tile["source_sha256"]).items():
        assert sha256((ROOT/name).read_bytes()).hexdigest()==digest
    g, _, points, a, walls, parent_centers, s0 = frame()
    assert len(walls)==60
    dot = lambda v,w:(v*g*w.transpose())[0,0]
    duplicates = 0
    for rec in data["choice_data"]:
        i = rec["center"]
        if rec["scale"]:
            s = arb(rec["scale"])
            if rec["scale"]==s0 and [[i,1]] in parent_centers:
                duplicates+=1
                continue
        else:
            j,m = rec["contact_wall"],rec["contact_order"]
            s = -2*(arb.pi()/m).cos()/dot(points[i],walls[j])
        walls.append(s*points[i]-(s*s+2).sqrt()*a)
    q = normalized(points[0]+points[1]+points[2],g)
    u = points[0]+dot(points[0],q)*q
    u = u/dot(u,u).sqrt()
    v = points[1]+dot(points[1],q)*q-dot(points[1],u)*u
    v = v/dot(v,v).sqrt()
    s = arb(tile["scale"])
    h = 1/(s*s)
    ct,st = (1+h).sqrt(),h.sqrt()
    ch = (1+3*h)/ct
    sh = (ch*ch-1).sqrt()
    for p in (ct*q+st*u,ct*q-st*u,ch*q+sh*v,ch*q-sh*v):
        walls.append(s*p-(s*s+2).sqrt()*a)
    gram = stack(walls)*g*stack(walls).transpose()
    assert all(gram[i,i].contains(2) for i in range(len(walls)))
    finite = nx.Graph()
    finite.add_nodes_from(range(len(walls)))
    thresholds = [arb(0)]+[-2*(arb.pi()/m).cos() for m in range(3,129)]
    for i,j in combinations(range(len(walls)),2):
        value = gram[i,j]
        if value>0 or value < -2:
            continue
        # Enclose every possible order, including all m>128. An uncertain
        # finite contact is retained, so a negative certificate stays valid.
        if not value>thresholds[-1] or any(value.overlaps(x) for x in thresholds):
            finite.add_edge(i,j)
    frames = set()
    for clique in nx.find_cliques(finite):
        for f in combinations(sorted(clique),9):
            frames.add(f)
    possible = set()
    for f in frames:
        matrix = arb_mat([[gram[i,j] for j in f] for i in f])
        if not matrix.det()<0:
            possible.add(f)
    initial = len(possible)
    layers = []
    while possible:
        count = Counter(r for f in possible for r in combinations(f,8))
        remove = {f for f in possible if any(count[r]==1 for r in combinations(f,8))}
        if not remove:
            break
        layers.append(len(remove))
        possible-=remove
    result = dict(pool_size=len(walls),duplicate_parameter_choices=duplicates,
                  finite_pair_overestimate=finite.number_of_edges(),nine_cliques=len(frames),
                  possible_frames_before_peeling=initial,
                  forced_zero_frames_by_round=layers,unresolved_frames=sorted(possible),
                  status="NO_COMPACT_SELECTION" if not possible else "RESIDUAL_PARITY_TEST_REQUIRED",
                  source_sha256={p.relative_to(ROOT).as_posix():sha256(p.read_bytes()).hexdigest() for p in
                                 [Path(__file__).resolve(),base,patch]})
    out.write_text(json.dumps(result,indent=2)+"\n")
    print(result["status"],len(walls),"mirrors;",initial,"possible vertex frames;",layers,"peeling;",len(possible),"left")


if __name__=="__main__":
    main()
