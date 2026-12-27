"""Check the E8 long-tip transverse budget and replay the full-spectrum D9 tilted-edge row."""
from fractions import Fraction as Q
from pathlib import Path
import os
import sys

from register_compact_edge_dominance import ROOT,inherited_lock,read


FOLDER=ROOT/"results/compact_distance_20261223/n9"
BASE=FOLDER/"conditionalBox1sdp"
PURE=BASE/"pureE8Section1"
MIXED=FOLDER/"sharedWallProjection1sdp/angleRepair1"
D9=ROOT/"results/compact_d9_tilted_second_support_20261226.json"
OUT=ROOT/"results/compact_two_type_opening_rows_20261226.json"
NOTE=ROOT/"research/global_formulation/compact_e8_long_tip_transverse_budget.md"
S="time_product_A1_0_0"
V="normal_product_E8_4_4"
H="transverse_E8_4_3"
M3="flow_E8_1_wall_3_0_mass"
MD="flow_E8_1_wall_1_1_mass"
DROW="d9_tilted_second_complete_spectrum"
STATUS="EXACT_TWO_TYPE_OPENING_ROW_PRICES"


def e8_rows():
    return dict(
        e8_long_tip_elementary={S:Q(1),V:Q(-1),"N_E8":Q(9,100)},
        e8_long_tip_alternate_e8={S:Q(110,91),V:Q(-1)},
        e8_long_tip_mask_refinement={S:Q(1),V:Q(-1),M3:Q(57,110)*Q(25,841),MD:Q(57,110*49)},
        e8_long_tip_transverse_refinement={S:Q(1),V:Q(-1),H:Q(21,200)},
        e8_middle_tip_alternate_frame={S:Q(3),"normal_product_E8_6_6":Q(-1)},
        e8_short_tip_alternate_frame={S:Q(11,4),"normal_product_E8_7_7":Q(-1)})


def geometry():
    from research.global_formulation.compact_distances import inverse
    from research.global_formulation.compact_nine_traces import trace_forms
    from research.global_formulation import data
    from research.global_formulation.compact_e8_opening_rows import shape,parts
    C=inverse(("E",8))
    F=trace_forms()[2]["E8:1"]
    assert (C[4][4],C[4][3],C[3][3])==(4,6,12)
    assert (F[0][0],F[0][1],F[1][1])==(4,6,12)
    assert [F[i][i]-F[i][0]**2/4 for i in range(1,8)]==[3,8,15,24,12,4,7]
    # All nonzero contacts in the positive-definite E7 extension except
    # its first simple bond would already have squared norm at least one.
    assert Q(3,4)+Q(1,4)==1 and 0<Q(3,4)<1
    for edges,z in (([(0,2),(1,2),(2,3),(3,4),(4,5),(5,6),(5,7)],[1,1,2,2,2,2,1,1]),
                    ([(0,1),(0,2),(1,2)],[1,1,1])):
        assert all(2*x==sum(z[k] for j,k in edges if i==j)+sum(z[j] for j,k in edges if i==k)
                   for i,x in enumerate(z))
    g=Q(7,10)
    assert g*g<Q(1,2)
    amin=(2*g+Q(3,2))**2
    A2=Q(42,5)
    B=Q(13,20)
    assert amin>A2>Q(1,4) and Q(11,5)**2<5 and (3+Q(11,5))/8==B>Q(1,4)
    assert (3/(4*B))*(1+(B-Q(1,4))/A2)==Q(110,91)
    assert 3/(4*g+3)**2==Q(75,841)<Q(9,100)
    assert 3-Q(3*91,110)==Q(57,110)
    assert (Q(57,110)*Q(10,29))**2<3*Q(21,200)**2
    # Finite connected rank-eight diagrams after adjoining the actual wall.
    # A surviving double bond may not lie in either simply laced deletion.
    delete={}
    for support in ("A","D"):
        target=data.graph(support,7)
        wanted=shape(target,set(range(7)))
        branches={}
        for family in ("A","B","D","E"):
            graph=data.graph(family,8)
            found=set()
            for k in range(8):
                segments=parts(graph,k)
                if len(segments)!=1 or shape(graph,segments[0])!=wanted:
                    continue
                if family=="B" and k not in (6,7):
                    continue
                if family=="B":
                    assert k==7
                    diagonal=Q(8)
                else:
                    diagonal=inverse((family,8))[k][k]
                found.add(1-1/diagonal)
            if found:
                branches[family]=sorted(found)
        delete[support]=branches
    assert delete=={"A":{"A":[Q(7,16)],"B":[Q(7,8)],"D":[Q(3,4)],"E":[Q(15,16)]},
                    "D":{"D":[Q(1,2)],"E":[Q(7,8)]}}
    # B8 double-end extension by an additional simple bond: the five-node
    # subchain [3,3,4,3] is affine, with all preceding leading minors positive.
    chain=[1,Q(1)]
    for c2 in (Q(1,4),Q(1,4),Q(1,2),Q(1,4)):
        chain.append(chain[-1]-c2*chain[-2])
    assert min(chain[:-1])>0 and chain[-1]==0
    # The D8 terminal Schur pivot and the affine E6 three arms of length two.
    assert 1-4*Q(1,4)==0 and 2*3==3*2 and 2*2==3+1
    assert Q(1,2) <= 1-Q(1,2)
    assert 1+4*Q(7,16)==Q(11,4)
    assert Q(15,8)*(1+Q(7,25))==Q(12,5)<Q(11,4)
    assert Q(7,4)*(1+Q(3,8)/(Q(5,2)-Q(7,8)))<Q(9,4)<3
    # Attached finite, dotted and limiting singleton contacts exercise the
    # formulas as exact identities in the squared measurements.
    tests=0
    for gamma in (Q(7,10),Q(4,5),Q(1),Q(3,2),Q(3)):
        A=2*gamma+Q(3,2)
        h2=1/(4*A*A)
        t2=1-h2
        assert A*A-Q(1,4)==4*gamma*gamma+6*gamma+2
        for b2 in (B,Q(1),Q(3)):
            s2=b2/(A*A-Q(1,4)+b2)
            assert 4*h2*(1-s2)*b2==s2*t2
            assert 3*h2/s2==3/(4*b2)*(1+(b2-Q(1,4))/(A*A))<=Q(110,91)
            assert 3*h2-s2<=Q(57,110)*h2
            assert Q(57,110)**2*h2<=Q(21,200)**2*Q(3,4)
            tests+=1
    return dict(component_axes=[4,3],frame_axes=[0,1],retained_inverse_diagonal=3,
                forbidden_finite_orders=[2,3],alternate_projection_square_floor=B,
                slope_squared_floor=A2,attached_squared_controls=tests,
                middle_and_short_connected_replacement_squares=delete,affine_chain_leading_minors=chain)


def d9_row(point,prior):
    import check_compact_d9_tilted_second_support as tilted
    from flint import arb,ctx
    from check_compact_shared_wall_laws import ball
    from research.global_formulation.compact_half_edge_support import support
    assert prior["status"]=="EXACT_TILTED_SECOND_SUPPORT_SEPARATION"
    evidence=[ROOT/"results"/f"compact_d9_{key}_20261226.json"
              for key in ("second_order_cutoff","joint_opening_angles","second_disjoint_gap")]
    orders=tilted.finite_orders(list(map(read,evidence)))
    assert orders==prior["unshared_finite_orders"]
    c=prior["certificate"]
    prec=ctx.prec
    try:
        ctx.prec=384
        maximum=min(support()["D9",1][1],Q(249,250))
        outer={}
        columns=[]
        for kind,indices in orders.items():
            floor=tilted.edge_w(kind,ball(Q(1)+Q(1,26112)),arb)
            outer[kind]=(tilted.enclosure(floor,ball)[0],maximum)
            assert list(map(str,outer[kind]))==prior["dotted_support_outer"][kind]
            for m in indices:
                w=tilted.edge_w(kind,(arb.pi()/m).cos(),arb)
                columns.append(("finite",f"{kind}/{m}",[arb(1),arb(0),*tilted.observation(w)]))
        shared=[tilted.edge_w("long",(arb.pi()/m).cos(),arb) for m in (4,5)]
        cert=tilted.negative_proof(list(map(Q,c["initial_direction"])),columns,outer,shared,
                                   point,ball,c["bernstein_subdivisions_per_interval"])
        from research.global_formulation import conic
        assert conic.plain(cert)==c and cert["slack"]<0
        return cert["necessary_original_row"]
    finally:
        ctx.prec=prec


def main():
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT));sys.set_int_max_str_digits(300000)
    from research.global_formulation import conic,solver_gate as gate
    prior=read(D9)
    paths=[Path(__file__).resolve(),D9,NOTE]
    for name,sha in prior["source_sha256"].items():
        assert gate.file_digest(ROOT/name)==sha
        paths.append(ROOT/name)
    points={}
    for kind,folder in (("pure_E8",PURE),("mixed",MIXED)):
        reg=read(folder.parent/"result.json")
        sha=gate.file_digest(folder.parent/"model.json")
        gate.check_registered_input(sha,folder.parent/"registration/result.json")
        cert=read(folder/"result.json")
        assert cert["status"]=="EXACT_ORIGINAL_SDP_FEASIBLE" and cert["verified_preflight"]["frozen_input_sha256"]==reg["model_sha256"]==sha
        assert cert["original_equations"]==reg["equations"] and cert["original_cones"]==reg["cones"]==sum(cert["checks"].values())
        file=folder/"original_point.exact.json"
        assert gate.file_digest(file)==cert["original_point_sha256"]
        if kind=="mixed":
            assert sha==prior["original_model_sha256"] and cert["original_point_sha256"]==prior["point_sha256"]
        points[kind]={k:Q(v) for k,v in read(file).items()}
        paths.extend([file,folder/"result.json",folder.parent/"result.json",folder.parent/"model.json",folder.parent/"registration/result.json"])
    controls=geometry()
    rows=e8_rows()
    rows[DROW]=d9_row(points["mixed"],prior)
    assert all("" not in v for v in rows.values())
    prices={tag:{name:conic.value(row,pt) for name,row in rows.items()} for tag,pt in points.items()}
    assert points["pure_E8"]["N_E8"]==points["pure_E8"]["N_A1"]==1 and points["pure_E8"]["N_D9"]==0
    assert all(prices["pure_E8"][k]<0 for k in e8_rows() if k!="e8_middle_tip_alternate_frame")
    assert prices["pure_E8"][DROW]==0
    assert prices["mixed"][DROW]==Q(prior["certificate"]["slack"])<0
    for name in ("compact_e8_first_masks.py","compact_e8_first_masks.md","compact_e8_opening_rows.py","compact_e8_opening_rows.md",
                 "compact_e8_tip_residual_ratio.md","data.py",
                 "compact_e8_two_end.md","compact_walls/joint_returns.md","compact_nine_traces.py","compact_distances.py",
                 "compact_d9_tilted_second_support.md"):
        paths.append(ROOT/"research/global_formulation"/name)
    conic.write_json(OUT,dict(status=STATUS,source_sha256={str(p.relative_to(ROOT)):gate.file_digest(p) for p in set(paths)},
        parent_model_sha256=gate.file_digest(BASE/"model.json"),controls=controls,rows=rows,prices=prices,
        pure_observations={k:points["pure_E8"][k] for k in (S,V,H,M3,MD,"normal_product_E8_6_6","normal_product_E8_7_7")},accepted_bounds_changed=False))
    print(STATUS,{k:str(v) for k,v in prices["pure_E8"].items()},flush=True)


if __name__=="__main__":
    main()
