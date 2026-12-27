"""Transfer a full feasible parent point to the registered child after checking every new row."""

from argparse import ArgumentParser
from fractions import Fraction
import json
from pathlib import Path
import sys

from solve_compact_distance_lp import ROOT, inherited_lock


def main():
    inherited_lock()
    parser = ArgumentParser(description=__doc__)
    for key in ('model', 'point', 'out'):
        parser.add_argument('--' + key, type=Path, required=True)
    args = parser.parse_args()
    child, point, out = [(ROOT / p).resolve() for p in (args.model, args.point, args.out)]
    if not __debug__ or out.exists() or out.parent != child or not child.is_relative_to(ROOT/'results') or not point.is_relative_to(ROOT/'results'):
        raise ValueError('Use a registered research child and a fresh output in its directory')
    sys.path.insert(0, str(ROOT))
    from research.global_formulation import conic, solver_gate as gate

    def read(p):
        return json.loads(p.read_bytes())

    parent = point.parent.parent
    parent_sha = gate.file_digest(parent/'model.json')
    child_sha = gate.file_digest(child/'model.json')
    gate.check_registered_input(parent_sha, parent/'registration/result.json')
    gate.check_registered_input(child_sha, child/'registration/result.json')
    reg = read(child/'registration/result.json')
    assert reg['parent_input_sha256'] == parent_sha and reg['all_parent_constraints_retained']
    count = reg['exact_retention']['all_original_cones_retained']
    assert not reg['exact_retention']['exact_principal_submatrix_retention']
    parent_check = read(point.parent/'result.json')
    assert parent_check['model_sha256'] == parent_sha and parent_check['status'] == 'EXACT_PARENT_AND_SIX_TANGENT_ROWS_FEASIBLE'
    data = read(point)
    digest = conic.digest_bytes(conic.canonical(data))
    assert digest == parent_check['point_sha256']
    exact = {key:Fraction(v) for key,v in data.items()}
    model = conic.read_model(child/'model.json')
    assert len(model['blocks']) == count + 6 and set(exact) == set(model['variables'])
    values = {}
    for row in model['blocks'][count:]:
        [[form]] = row['entries']
        value = conic.value(form, exact)
        assert value >= 0, row['name']
        values[row['name']] = value
    out.mkdir()
    conic.write_json(out/'original_point.exact.json', data)
    conic.write_json(out/'result.json', dict(status='EXACT_PARENT_WITNESS_AND_ALL_REGISTERED_D9_SPHERE_ROWS_VERIFIED',
        model_sha256=child_sha, point_sha256=digest, parent_witness=str(point.relative_to(ROOT)),
        source_parent_check_sha256=gate.file_digest(point.parent/'result.json'), new_row_values=values,
        variables=len(exact), equations=len(model['equations']), cones=len(model['blocks']), accepted_bounds_changed=False))
    print('Every registered spherical row passed at the repaired point')


if __name__ == '__main__':
    main()
