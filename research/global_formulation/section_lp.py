"""The LP of supporting squares, as an exact extension of the rank flow LP."""
from fractions import Fraction as Q
from copy import deepcopy
from . import conic

DOC = 'research/global_formulation/section_lp.md'
KINDS = ('connected','disconnected','ideal')


def coefficients(squares,n):
    cases = {}
    for k in KINDS:
        for i,row in enumerate(squares[k]):
            if row['n'] not in (0,n):
                continue
            assert row['kind']==('ideal' if k=='ideal' else 'finite')
            a,q,B = (Q(row[t]) for t in ('a','q','B'))
            cases[f'mass_{k}_{i}'] = (k,a,q,B,row['label'])
    assert {r[0] for r in cases.values()} == set(KINDS)
    return dict(sorted(cases.items()))


def build(parent,cases):
    p = deepcopy(parent)
    meta = p['metadata']
    meta.update(actual_polytope_lift=DOC,
                scope='terminal dimension, manuscript geometric reduction to simultaneous comparisons',
                conditional_on_source_geometry_and_branch_routing=True)
    roots = meta['root_arcs']
    def add(name):
        p['variables'].append(name)
        meta['moment_coordinates'].setdefault('sections',[]).append([[name],name])
    meta['measure_mass_scales']['sections']=1
    def ge(label,row):
        p['blocks'].append(dict(name=label,entries=[[conic.plus(row)]]))
    cap = {'gap_joint':-1}
    for k in KINDS:
        y,t = 'pairing_'+k,'energy_'+k
        add(y)
        add(t)
        balance={roots[k]:1}
        tangent={t:1,y:-2}
        bound={y:1}
        cap[t]=-1
        if k=='ideal':
            cap[y]=2
        for z,(sector,a,q,B,label) in cases.items():
            if sector!=k:
                continue
            add(z)
            ge('mass_nonnegative_'+z,{z:1})
            balance[z]=-1
            tangent[z]=q
            if k=='ideal':
                assert B==0
                cap[z]=-2*a
            else:
                bound[z]=-a
                cap[z]=B
        p['equations'].append(conic.plus(balance))
        meta['equality_labels'].append('sections_'+k)
        ge('square_'+k,tangent)
        if k!='ideal':
            ge('projection_'+k,bound)
    ge('joint_cap',cap)
    return conic.model(p['variables'],p['blocks'],p['equations'],meta)


def substitute(point,cases,z):
    # At unit mass the supporting square is tight formally at t=2y-q.
    # The aggregate projection is allowed to forget the other components of x.
    kind,a,q,B,label = cases[z]
    x=dict(point)
    for k in KINDS:
        x['pairing_'+k] = a if k==kind else Q(0)
        x['energy_'+k] = 2*a-q if k==kind else Q(0)
    x.update(dict.fromkeys(cases,Q(0)))
    x[z]=Q(1)
    x['gap_joint']=B-2*a+q
    return x


def optimum(p,cases,parents,kind=None):
    roots=p['metadata']['root_arcs']
    penalty={k:Q(-100 if kind and k!=kind else 0) for k in KINDS}
    objective={'gap_joint':1, **{roots[k]:v for k,v in penalty.items() if v}}
    scores={z:B-2*a+q+penalty[k] for z,(k,a,q,B,label) in cases.items()}
    best=max(scores,key=scores.get)
    value=scores[best]
    sector=cases[best][0]
    assert kind is None or kind==sector
    x=substitute(parents[sector],cases,best)
    assert set(x)==set(p['variables']) and conic.value(objective,x)==value
    charges={'joint_cap':1}
    potentials={'flow_start':value}
    for k in KINDS:
        charges['square_'+k]=1
        if k!='ideal':
            charges['projection_'+k]=2
        potentials['sections_'+k]=value-penalty[k]
    charges.update({'mass_nonnegative_'+z:value-v for z,v in scores.items()})
    dual=dict(upper_bound=str(value),
       scalar_multipliers=[str(charges.get(b['name'],0)) for b in p['blocks']],
       equality_multipliers=[str(potentials.get(e,0)) for e in p['metadata']['equality_labels']])
    return dict(schema='projected-scalar-lp-exact-optimization-v1',maximize=True,
        status='EXACT_LP_OPTIMUM_VERIFIED', model_sha256=conic.digest_bytes(conic.canonical(p)),
        objective_sha256=conic.digest_bytes(conic.canonical(objective)), objective=objective,
        objective_value=str(value),primal=dict(values=conic.plain(x),objective=str(value)),dual=dual,
        mass=best,active_section=cases[best][-1],sector=sector,conditional_geometric_inputs=True,
        accepted_bound_changed=False)
