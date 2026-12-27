"""Recover the complete finite vertex and edge counts of the simultaneous divisor chamber."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import networkx as nx

from check_compact_finite_pool_cycle import boundary_kernel
from check_compact_nine_divisor_vertex_cycle import spherical
from solve_compact_distance_lp import ROOT,inherited_lock


def main():
    inherited_lock()
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--out",required=True,type=Path)
    out=(ROOT/ap.parse_args().out).resolve()
    if out.exists() or not __debug__ or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh result path with assertions enabled")
    base=ROOT/"results/compact_nine_divisor_vertex_cycle_20261226.json"
    source=ROOT/"results/compact_nine_divisor_exposed_edges_20261226.json"
    old,extension=[json.loads(f.read_bytes()) for f in (base,source)]
    assert extension["source_sha256"][base.relative_to(ROOT).as_posix()]==sha256(base.read_bytes()).hexdigest()
    n=old["walls"]
    vertices={tuple(v) for v in old["frames"]}
    diag=nx.Graph()
    diag.add_nodes_from(range(n))
    diag.add_weighted_edges_from([(i,j,m) for i,j,m in old["finite_contacts"] if m>2],weight="order")
    contacts={(i,j) for i,j,m in old["finite_contacts"]}
    selected=extension["simultaneous_with_original"]
    completed=set()
    for i in selected:
        rec=extension["mirror_records"][i-n]
        assert list(range(n)) in rec["common_parent_retained"]
        diag.add_node(i)
        for j,m in rec["off_shared_orders"]:
            if m>2:
                diag.add_edge(j,i,order=m)
        # All other original walls are ultraparallel to this option.
        # Every pair of simultaneously added options is also ultraparallel.
        for t in combinations(rec["joint_rows"],8):
            v=tuple(sorted((*t,i)))
            if all(pair in contacts for pair in combinations(t,2)) and spherical(diag,v):
                vertices.add(v)
        for t in rec["edges"]:
            assert tuple(sorted((*t,i))) in vertices
            completed.add(tuple(t))
    old_counts=Counter(e for v in old["frames"] for e in combinations(v,8))
    counts=Counter(e for v in vertices for e in combinations(v,8))
    assert set(counts.values())=={1,2} and all(old_counts[e]==1 and counts[e]==2 for e in completed)
    rank,basis=boundary_kernel(sorted(vertices))
    assert not basis
    result=dict(status="SIMULTANEOUS_DIVISOR_CHAMBER_WITH_OPEN_EDGES",walls=n+len(selected),finite_vertices=len(vertices),
                previously_open_edges_completed=len(completed),all_previously_open_edges_now_closed=sum(old_counts[e]==1 and counts[e]==2 for e in old_counts),
                finite_edges=sum(c==2 for c in counts.values()),edges_with_one_finite_endpoint=sum(c==1 for c in counts.values()),
                boundary_rank=rank,selected_normals=selected,vertices=sorted(vertices),
                source_sha256={p.relative_to(ROOT).as_posix():sha256(p.read_bytes()).hexdigest() for p in (base,source,Path(__file__).resolve())})
    out.write_text(json.dumps(result,indent=2)+"\n")
    print(result["walls"],"walls",len(vertices),"finite vertices",result["finite_edges"],"finite edges",
          result["edges_with_one_finite_endpoint"],"open edges")


if __name__=="__main__":
    main()
