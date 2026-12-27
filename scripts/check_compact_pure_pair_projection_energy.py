"""Check the pure-pair energy threshold and its orientation-free central-frame obstruction."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

from solve_compact_distance_lp import ROOT, inherited_lock


def main():
    inherited_lock()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic
    from research.global_formulation.compact_mixed_singleton_owners import A,R,BONDS,moments
    from flint import arb
    p=ArgumentParser(description=__doc__)
    p.add_argument('--out',required=True,type=Path)
    out=(ROOT/p.parse_args().out).resolve()
    assert __debug__ and out.parent==ROOT/'results' and not out.exists()
    two=arb(2).sqrt()
    b=two-1
    assert b<arb(3)/7 and (1+1/two)/2>2*b
    # Exact identities are reduced modulo z^2-2 in Q[z].
    from flint import fmpq_poly
    z=fmpq_poly([0,1])
    for identity in [2*(z-1)-z*(2-z),4*(z-1)-2*(z-1)*z**2,
                     2-2*(z-1)*(1+z)]:
        assert not identity%(z**2-2)
    base=ROOT/'results/compact_distance_20261223/n9'
    dirs=[base/'unifiedEndpointTimes1sdp/centralO3Interior1',base/'crossComponentCollar1sdp/centralReoriented1']
    m=moments(('D9','D9'))
    sources=[Path(__file__).resolve(),ROOT/'research/global_formulation/compact_pure_pair_projection_energy.md',
             ROOT/'research/global_formulation/compact_stencil_actual_line.md',
             ROOT/'research/global_formulation/compact_pure_axes_boxes.md']
    records=[]
    for path in dirs:
        rp=path/'original_point.exact.json'
        rr=path/'result.json'
        raw=json.loads(rp.read_bytes())
        info=json.loads(rr.read_bytes())
        assert info['point_sha256']==conic.digest_bytes(conic.canonical(raw))
        at=lambda u,v:Q(raw[m(u,v)])
        assert at(0,0)==1
        def constant(form):
            mean=sum(w*at(0,u) for u,w in form)
            second=sum(w*y*at(u,v) for u,w in form for v,y in form)
            assert second==mean*mean
            return mean
        assert constant([('a',1)])==constant([('b',1)])==A and constant([(1,1)])==R
        for i,j in combinations(range(9),2):
            assert constant([(f'c{i}_{j}',1)])==Q(int((i,j) in BONDS),2)
        S=[constant([(f'x{i}',1),(f'y{i}',1)]) for i in range(6)]
        core=sum(x*x for x in S)-sum(S[i]*S[j] for i,j in BONDS)
        cap=1+(R*(1+R)-core)/(2*A)**2
        assert 0<cap<Q(406,1000) and (1+Q(406,1000))**2<2
        records.append(dict(point=str(path.relative_to(ROOT)),core_sum=list(map(str,S)),
                            core_norm_squared=str(core),projected_energy_upper=str(cap)))
        sources.extend([rp,rr])
    assert records[0]['core_sum']==records[1]['core_sum']
    result=dict(status='PURE_TRIPLE_EXCLUDED_FOR_EVERY_SINGLETON_ORIENTATION_AT_THE_FIXED_CENTRAL_D6_DATA',
                records=records,accepted_bounds_changed=False,
                source_sha256={str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in sources})
    out.write_text(json.dumps(result,indent=2)+'\n')
    print(result['status'],records[0]['projected_energy_upper'],flush=True)


if __name__=='__main__':
    main()
