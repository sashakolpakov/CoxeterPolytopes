"""Test a closed directional neighborhood against every first-wall profile at D9."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import subprocess
import sys
import tempfile

from prepare_compact_wall_flow import ACTIVE, CPP, SOURCE, ROOT, bindings, fixture
from solve_compact_distance_lp import inherited_lock


def main():
    inherited_lock()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic, solver_gate as gate
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--axes",nargs="+",type=int,default=[3])
    parser.add_argument("--denominator",type=int,default=128)
    parser.add_argument("--slices",type=int,default=24)
    parser.add_argument("--out",required=True,type=Path)
    args=parser.parse_args()
    out=(ROOT/args.out).resolve()
    assert __debug__ and out.parent==ROOT/"results" and not out.exists()
    assert all(0<=i<9 for i in args.axes) and 1<=args.denominator<=100000 and 1<=args.slices<=256
    driver=SOURCE/"compact_diameter_axis_neighborhood.cpp"
    pins=bindings()
    for p in (Path(__file__).resolve(),driver,SOURCE/"compact_diameter_axis_neighborhood.md"):
        pins[str(p.relative_to(ROOT))]=gate.file_digest(p)
    with tempfile.TemporaryDirectory() as tmp:
        work=Path(tmp)
        parts=CPP.read_text().split("int main(int argc,char** argv)")
        assert len(parts)==2
        (work/"wall_events.hpp").write_text(parts[0])
        flags=["-O2","-fno-fast-math","-ffp-contract=off"]
        obj,exe=work/"active.o",work/"check"
        subprocess.run(["/usr/bin/clang",*flags,"-c",ACTIVE,"-o",obj],check=True)
        subprocess.run(["/usr/bin/clang++","-std=c++20",*flags,"-I",str(work),"-I",str(SOURCE),
                        driver,obj,"-o",exe],check=True)
        def one(name,axis,payload=None):
            result=subprocess.run([exe,name,str(axis),str(args.denominator),str(args.slices)],
                                  input=payload,text=True,stdout=subprocess.PIPE,check=True)
            cols=result.stdout.strip().split()
            initial,local,active,covered=map(int,cols[:4])
            assert 0<=active<=local<=initial and covered in (0,1)
            return dict(profiles_after_initial_price=initial,profiles_in_neighborhood=local,
                        profiles_after_propagation=active,complete_compatible_cover=bool(covered),
                        first_surviving_cover=cols[4:])
        chamber=fixture.radius(fixture.example())
        controls={str(i):one("X8",0,fixture.encode(chamber,i)) for i in chamber[-1]}
        assert len(controls)==2 and all(v["complete_compatible_cover"] for v in controls.values())
        cells={str(i):one("D9",i) for i in args.axes}
    assert all(gate.file_digest(ROOT/p)==h for p,h in pins.items())
    delta=Q(1,args.denominator)
    conic.write_json(out,dict(status="EXACT_D9_DIAMETER_DIRECTION_NEIGHBORHOOD_TEST",
                              radius=delta,edge_sinh_upper_if_excluded=4/delta**2,
                              dotted_parameter_slices=args.slices,axes=cells,
                              actual_eight_dimensional_controls=controls,source_sha256=pins,
                              accepted_bounds_changed=False))
    print(cells,flush=True)


if __name__=="__main__":
    main()
