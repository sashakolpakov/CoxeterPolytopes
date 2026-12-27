"""Run one connected finite reduction using the scientific watchdog with --parent-lock."""
import argparse
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from repro.lp_dimension_bounds.connected_reductions import main, STAGES


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('work', type=Path, help='Private directory containing partIII/')
    parser.add_argument('--stage', choices=STAGES, required=True)
    args = parser.parse_args()
    main(args.work.resolve(), args.stage)
