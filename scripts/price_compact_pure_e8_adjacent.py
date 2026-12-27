"""Replay all adjacent lateral-edge comparisons on the pure conditional-box assignment."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import os
import sys

from register_compact_edge_dominance import ROOT,inherited_lock,read
import price_compact_e8_adjacent_edge_transport as transport


BASE=ROOT/"results/compact_distance_20261223/n9/conditionalBox1sdp"
SOURCE=BASE/"pureE8Section1"
OUT=ROOT/"results/compact_pure_e8_adjacent_20261226.json"


def point_input(conic,gate):
    reg=read(BASE/"result.json")
    job=read(SOURCE/"result.json")
    assert job["status"]=="EXACT_ORIGINAL_SDP_FEASIBLE" and job["winning_candidate"] in job["exact_tests"]
    assert job["original_equations"]==reg["equations"] and sum(job["checks"].values())==job["original_cones"]==reg["cones"]
    assert job["original_model_sha256"]==reg["model_sha256"]==gate.file_digest(BASE/"model.json")
    gate.check_registered_input(reg["model_sha256"],BASE/"registration/result.json")
    path=SOURCE/"original_point.exact.json"
    assert gate.file_digest(path)==job["original_point_sha256"]
    point={k:Q(v) for k,v in read(path).items()}
    assert point["N_E8"]==point["N_A1"]==1 and point["N_D9"]==0
    assert all(v==0 for k,v in point.items() if k.startswith("law_"))
    assert job["exact_tests"][job["winning_candidate"]]["box_zero_matrices"]==392
    return point,job,reg


def main():
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT));sys.set_int_max_str_digits(300000)
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=OUT)
    out=(ROOT/parser.parse_args().out).resolve()
    assert out.parent==ROOT/"results" and not out.exists()
    from research.global_formulation import conic,solver_gate as gate
    from research.global_formulation.compact_distances import inverse
    from research.global_formulation.compact_nine_traces import trace_forms
    from research.global_formulation.compact_e8_opening_rows import data
    point,job,reg=point_input(conic,gate)
    metric=inverse(("E",8))
    graph=data.graph("E",8)
    gram=[[Q(1) if i==j else -Q(1,2) if j in graph[i] else Q(0) for j in range(8)] for i in range(8)]
    assert all(sum(gram[i][k]*metric[k][j] for k in range(8))==int(i==j) for i,j in product(range(8),repeat=2))
    flow=trace_forms()[2]["E8:1"]
    order=(4,3,2,1,0,5,6,7)
    assert all(flow[i][j]==metric[order[i]][order[j]] for i,j in product(range(8),repeat=2))
    checked=transport.price(point,conic,metric)
    assert len(checked["records"])==64 and checked["mass"]==1 and checked["other_type_mass"]==0
    controls=transport.gram_controls()
    t,s,w,x=(point[k] for k in ("T_A1_0","time_product_A1_0_0","W_A1_0","X_A1_0"))
    d=checked["typed_deficit"]
    r_mean=checked["positive_radius_mean_lower"]
    # Both marked diameter ends now have the same type. Expectation uses either orientation.
    # sqrt(r)>=r/sqrt(C); E[r]>=r_mean. One half of the two-end means is the stored value.
    rootcap=transport.roots(transport.CAP)[1]
    # w_p w_q>=r/8, hence 2 W>=E[sqrt(r/2)]>=E[r]/sqrt(2C).
    # t_p t_q>=r/2 implies by AM-GM 2 E[t]>=sqrt(2) E[sqrt(r)].
    scalar=dict(
        singleton_speed_product=s-r_mean/2,
        singleton_half_product=2*w-r_mean/transport.roots(2*transport.CAP)[1],
        singleton_speed_first=2*t-transport.roots(Q(2))[0]*r_mean/rootcap,
        singleton_six_tenths_gap=2*(w+Q(3,5)*(x-w))-Q(331,100)*r_mean,
        half_sum=2*w-Q(234,100)*r_mean)
    assert d>0
    files=[Path(__file__).resolve(),Path(transport.__file__).resolve(),BASE/"registration/result.json",BASE/"result.json",
           SOURCE/"result.json",SOURCE/"original_point.exact.json"]
    old=read(ROOT/"results/compact_e8_adjacent_edge_transport_20261226.json")
    old_name="scripts/price_compact_e8_adjacent_edge_transport.py"
    assert gate.file_digest(ROOT/old_name)==old["source_sha256"][old_name]
    for name in ("compact_e8_adjacent_edge_transport.md","compact_e8_singleton_pair.md",
                 "compact_two_endpoint_pairs_review.md","compact_half_edge_support.md","compact_e8_two_singleton_times.md"):
        files.append(ROOT/"research/global_formulation"/name)
    conic.write_json(out,dict(status="EXACT_PURE_E8_ADJACENT_AND_PAIRED_SINGLETON_PRICES",
        point_sha256=job["original_point_sha256"],original_model_sha256=reg["model_sha256"],adjacent=checked,
        pure_paired_singleton_slacks=scalar,paired_singleton_violations=[k for k,v in scalar.items() if v<0],
        geometry_controls=controls,source_sha256={str(p.relative_to(ROOT)):gate.file_digest(p) for p in files},
        scientific_model_changed=False,accepted_bounds_changed=False))
    print("64 adjacent comparisons, failing",checked["violating_pairs"],"singleton slacks",scalar,flush=True)


if __name__=="__main__":
    main()
