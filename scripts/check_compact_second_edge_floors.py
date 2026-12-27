"""Compare acuteness floors on the second edges with the original marked tube."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys

from flint import arb, ctx, fmpq, fmpq_mat

from build_compact_radial_reflected_corners import scalar
from solve_compact_distance_lp import ROOT, inherited_lock


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check_family(typ, data, metric):
    gram = fmpq_mat([[fmpq(a.numerator, a.denominator) for a in row] for row in metric(typ)])
    inv = gram.inv()
    lengths = [arb(inv[i, i]).sqrt() for i in range(9)]
    k = [[arb(inv[i,j])/(lengths[i]*lengths[j]) for j in range(9)] for i in range(9)]
    t = [None if a is None else scalar(Fraction(a)) for a in data['rational_tanh_lengths']]
    if typ=='D9':
        assert t[1] is None and data['second_tanh_rule']=='K_12/t_1'
        t[1] = k[0][1]/t[0]
    r = [(1-a*a).sqrt() for a in t]
    weights = [scalar(Fraction(a)) for a in data['rational_edge_direction_weights_before_normalization']]
    p = [sum(x*w for x,w in zip(row,weights,strict=True)) for row in k]
    norm = sum(x*w for x,w in zip(p,weights,strict=True)).sqrt()
    p = [a/norm for a in p]
    coth = arb(10000)/(arb(10000)**2-1).sqrt()
    excluded = []
    complete = []
    for i in range(9):
        alpha = (1-coth*t[i]*p[i])/r[i]
        assert 0<alpha<1
        for j in range(9):
            if i==j or typ=='D9' and {i,j}=={0,1}:
                continue
            delta = (1-k[i][j]**2).sqrt()
            beta = coth*(p[j]-k[i][j]*p[i])/delta
            floor = [(k[i][j]*r[i]/(delta*t[i]), 'old wall '+str(i+1))]
            for s in range(9):
                if s==i:
                    continue
                den = t[s]-t[i]*k[i][s]
                assert den>0
                bound = r[i]*(k[j][s]-k[i][j]*k[i][s])/(delta*den)
                floor.append((bound,'first cap '+str(s+1)))
            low, wall = max(floor,key=lambda pair:float(pair[0].mid()))
            assert 0<low<1
            half = (beta+(1+beta*beta-alpha*alpha).sqrt())/(1+alpha)
            # A positive root at or above one gives no finite length upper bound.
            if half>=1:
                upper = arb(1)
            else:
                assert 0<half<1
                upper = 2*half/(1+half*half)
            scale = (alpha-beta*low)/(1-low*low).sqrt()
            alpha_limit = (1-t[i]*p[i])/r[i]
            beta_limit = (p[j]-k[i][j]*p[i])/delta
            limit_scale = (alpha_limit-beta_limit*low)/(1-low*low).sqrt()
            # In checking strict gaps, no decision by floating-point equality.
            if low > upper:
                assert scale>1 and limit_scale>1
                excluded.append([i+1,j+1])
            else:
                assert low<upper
            complete.append(dict(first=i+1,second=j+1,witness_wall=wall,
                                 tanh_length_floor=str(low),tanh_length_ceiling=str(upper),
                                 radial_ratio_at_floor=str(scale),large_radius_ratio=str(limit_scale)))
    return dict(unfinished_edges=len(complete),excluded_second_endpoints_at_or_inside_tube=excluded,
                edges=complete)


def main():
    inherited_lock()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation.compact_diameter_pair import metric
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True)
    out = (ROOT/parser.parse_args().out).resolve()
    if not __debug__ or out.parent != ROOT/'results' or out.exists():
        raise ValueError('Enable assertions and use a fresh result name.')
    ctx.prec = 230
    source = ROOT/'results/compact_nine_diameter_cap_stars_20261226.json'
    old = ROOT/'results/compact_orthogonal_stars_20261226.json'
    orig = json.loads(source.read_bytes())
    assert orig['metric_source_sha256'] == digest(ROOT/'research/global_formulation/compact_diameter_pair.py')
    assert json.loads(old.read_bytes())['source_sha256'] == digest(source)
    cases = {typ:check_family(typ,row['pure_closer_shape'],metric) for typ,row in orig['endpoint_types'].items()}
    for typ,data in cases.items():
        print(typ,data['unfinished_edges'],'tested;',data['excluded_second_endpoints_at_or_inside_tube'],flush=True)
    with out.open('x') as stream:
        json.dump(dict(cases=cases,source_sha256=digest(source),star_sha256=digest(old),
                       checker_sha256=digest(Path(__file__))),stream,indent=2)
        stream.write('\n')


if __name__=='__main__':
    main()
