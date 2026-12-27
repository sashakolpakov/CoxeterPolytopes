"""Find certified four-wall packing ranges for the whole D9 link and its diameter opening."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import os
import sys

import check_compact_d9_external_quartet as quartet
from check_compact_common_face_covariance import inherited_lock, ROOT


def main():
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.path.insert(0, str(ROOT))
    from research.global_formulation import conic, solver_gate as gate
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    out = (ROOT / parser.parse_args().out).resolve()
    assert not out.exists() and out.parent == ROOT / "results"
    trials = []
    for whole in (True, False):
        for upper, spread in [(Q(247,100), Q(1,1000)), (Q(5,2), Q(1,25)),
                              (Q(13,5), Q(1,8)), (Q(11,4), Q(1,4)),
                              (Q(3), Q(1,3)), (Q(3), Q(3))]:
            witness = quartet.pack(32, 0, upper, False, spread, whole)
            trials.append(witness)
            print("whole D9" if whole else "retained D8", upper, spread,
                  witness["boxes"], witness["possible_quartets"], flush=True)
            if witness["possible_quartets"]:
                break
    files = [Path(__file__).resolve(), Path(quartet.__file__).resolve()]
    conic.write_json(out, dict(status="EXACT_D9_QUARTET_INTERVAL_GRAPH_TESTS",
        tests=trials, source_sha256={str(f.relative_to(ROOT)):gate.file_digest(f) for f in files}))


if __name__ == "__main__":
    main()
