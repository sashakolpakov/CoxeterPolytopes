"""Certify the full D9 third-edge cap by three compulsory triangles and the D4 link."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import sys
from solve_compact_distance_lp import ROOT,inherited_lock


def main():
    inherited_lock()
    sys.path.insert(0,str(ROOT))
    from flint import arb,ctx,fmpq_mat
    from research.global_formulation import conic,solver_gate as gate
    from research.global_formulation.compact_nine_traces import trace_forms
    from check_compact_shared_wall_laws import ball,rational_floor
    ar=ArgumentParser(description=__doc__)
    ar.add_argument("--out",type=Path,required=True)
    out=(ROOT/ar.parse_args().out).resolve()
    assert __debug__ and out.parent==ROOT/"results" and not out.exists()
    ctx.prec=128
    C=trace_forms()[2]["D9"]
    G=fmpq_mat([[str(k) for k in row] for row in C]).inv()
    eta=Q(1,64)
    def unit_square(i,j):
        return C[i][j]**2/(C[i][i]*C[j][j])
    margins=[]
    for i,j in [(5,6),(6,7),(6,8)]:
        k=ball(unit_square(i,j)).sqrt()
        h=k/(1+(1-k*k).sqrt())
        diff=h-ball(unit_square(2,j)).sqrt()-ball(eta)
        assert diff>0
        margins.append(rational_floor(diff))
    D=[5,6,7,8];links={i:{j for j in D if G[i,j]<0} for i in D}
    assert links[6]=={5,7,8} and all(links[k]=={6} for k in (5,7,8))
    # Every two attachments complete a cycle on the two attachments and at most
    # one other D4 node, before adding W.
    assert all((j in links[i] or links[i]&links[j]) for i,j in combinations(D,2))
    d4=fmpq_mat([[G[i,j] for j in D] for i in D]).inv()
    assert [d4[k,k] for k in range(4)]==[2,4,2,2]
    for deleted in (7,8):
        keep=[i for i in range(9) if i!=deleted]
        A=fmpq_mat([[G[i,j] for j in keep] for i in keep]).inv()
        assert min(Q(str(A[j,j])) for j in range(8))==Q(16,9)
        assert Q(str(A[keep.index(6),keep.index(6)]))==Q(28,9)
    assert arb(16)/9*(3+arb(5).sqrt())/8>1 and Q(28,9)/2>1
    assert 2/(eta*eta)==8192
    paths=[Path(__file__),ROOT/"research/global_formulation/compact_d9_third_edge_cap.md",
           ROOT/"research/global_formulation/compact_angular_diameter_edges.md",
           ROOT/"research/global_formulation/compact_nine_traces.py"]
    conic.write_json(out,dict(status="D9_THIRD_AXIS_UNIFORM_SEPARATION_AND_EDGE_LENGTH_CAP",distance_lower=eta,
                               sinh_edge_length_upper=8192,forced_triangle_half_angle_margins=margins,
                               accepted_bounds_changed=False,
                               source_sha256={str(p.resolve().relative_to(ROOT)):gate.file_digest(p) for p in paths}))
    print("D9 all branches: third edge sinh length <8192, with separation >1/64.")


if __name__=="__main__":
    main()
