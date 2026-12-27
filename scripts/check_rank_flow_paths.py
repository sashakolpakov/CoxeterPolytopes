"""Additional exact primal tests on the original frozen rank-flow matrices."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from math import comb
import os
from pathlib import Path
import sys

from run_rank_flow import ROOT, DIMS, conic, counts, digest, frozen, load, rf, write


def check_paths(n, p, graph, roots):
    # An untouched row is exactly zero, admissible for both row types.
    index = defaultdict(list)
    eq = len(p['equations'])
    forms = list(p['equations'])
    for b in p['blocks']:
        assert len(b['entries']) == len(b['entries'][0]) == 1
        forms.append(b['entries'][0][0])
    for i, f in enumerate(forms):
        for v, coeff in f.items():
            index[v].append((i, coeff))
    assert set(index) == set(p['variables']) | {''}

    def evaluate(point):
        values = defaultdict(int)
        for v, x in point.items():
            for i, coeff in index[v]:
                values[i] += coeff*x
        return values

    baseline = {k:evaluate({'':1, **counts(n, k=='ideal')}) for k in roots}
    arcs = {a:(u,v,rows) for a,u,v,rows in graph.arcs}

    @cache
    def prefix(u):
        if u=='start':
            return ()
        a = graph.incoming[u][0]
        return prefix(arcs[a][0])+(a,)

    @cache
    def suffix(v):
        if v=='end':
            return ()
        a = graph.out[v][0]
        return (a,)+suffix(arcs[a][1])

    kind = {a:k for k,a in roots.items()}
    checked = dict.fromkeys(roots, 0)
    for a, (u,v,rows) in arcs.items():
        path = prefix(u)+(a,)+suffix(v)
        k = kind[path[0]]
        assert len(set(path))==len(path) and a in path
        assert all(arcs[i][1]==arcs[j][0] for i,j in zip(path,path[1:]))
        x = dict.fromkeys(path, 1)
        for i, name in enumerate(rf.MODES):
            x['gap_'+name] = sum(arcs[z][2][i][0] for z in path)
        values = baseline[k].copy()
        for i, val in evaluate(x).items():
            values[i] += val
        assert all(y==0 if i<eq else y>=0 for i,y in values.items()), (n,a)
        checked[k] += 1
    assert sum(checked.values())==len(graph.arcs)
    return checked


def common(n, p, directory):
    # An upper bound for one objective at unit sector mass bounds any
    # common value. Substituting it in every slot gives a matching point.
    results = []
    for kind in rf.KINDS:
        mode = 'combined' if kind=='disconnected' else 'joint'
        path = directory/'exact'/(kind+'_'+mode+'.json')
        c = load(path)
        x = {k:Q(v) for k,v in c['primal']['values'].items()}
        upper = Q(c['dual']['upper_bound'])
        assert upper > 0 and upper == Q(c['objective_value'])
        for i in rf.MODES:
            assert x['gap_'+i] >= upper
            x['gap_'+i] = upper
        report = conic.check_point(p,x)
        results.append(dict(sector=kind,common_value=upper,certificate_sha256=digest(path),
                            candidate_sha256=report['candidate_sha256']))
    return results


def cube(n, p, g, roots, rates, literal, kind):
    # Formal n-cube flag counts and literal D corner marginals.
    V = 2**n
    C = comb(n,2)
    ideal = int(kind=='ideal')
    dis = int(kind=='disconnected')
    finite = V-ideal
    m = counts(n, ideal, vertices=finite)
    assert [m[t] for t in ('edges','faces','cells')] == [comb(n,k)*2**(n-k) for k in (1,2,3)]
    f = literal.same_component_sum(('D',n))
    h = literal.same_component_sum(('D',n-1))
    assert not literal.ordinary_cross_sum(('A',1),('D',n-1))
    assert not literal.context_sum((('A',1),('D',n-1)))
    a = literal.affine_sum('D',n)
    b = (finite-dis)*f+dis*h
    m.update(finite_0=finite*C-b, finite_1=b, ideal_0=ideal*(C-a), ideal_2=ideal*a,
             quadrilateral_0=V*C-b-ideal*a, quadrilateral_1=b, quadrilateral_2=ideal*a)
    assert min(m.values()) >= 0
    x = dict.fromkeys(p['variables'],Q(0))
    x.update(m)
    x[roots[kind]] = 1

    def choose(u,v,label=None):
        matches = [(z,row) for z,s,t,row in g.arcs if s==u and t==v and
                   (label is None or row[1][1]==label)]
        assert len(matches)==1
        z,row = matches[0]
        x[z] = 1
        return [a[0] for a in row]

    if kind=='connected':
        mark = 'D'+str(n)
        available = choose('connected','end',mark)
        actual = available
    elif kind=='disconnected':
        name = 'D'+str(n-1)
        mark = 'exceptional A1 + '+name
        suffix = 'F'+str(n-1)+'_3_0'
        entry = choose('disconnected','finite')
        start = choose('finite',suffix)
        last = [(z,row) for z,u,v,row in g.arcs if u==suffix and v=='end']
        assert len(last)==3 and not any(start)
        z, row = last[0]  # default transition before the two discounts
        x[z] = 1
        available = [t+k[0] for t,k in zip(entry,row,strict=True)]
        d0,_,d2 = rf.directional(name)
        cost = Q(rates[name][1],rf.M)
        actual = [1-i for i in (d0,d2,max(d0,cost),max(d2,cost))]
    else:
        mark = 'affine D'+str(n-1)
        suffix = 'I'+str(n-1)+'_1'
        entry = choose('ideal',suffix)
        last = choose(suffix,'end')
        available = [s+t for s,t in zip(entry,last,strict=True)]
        variance = Q(n+1,8)
        raw = rf.CAP-variance
        actual = [raw,raw-(rf.CAP-3)/2]*2
    gap = Q(1,16)
    assert all(u>=v>=gap for u,v in zip(available,actual,strict=True))
    x.update({'gap_'+mode:gap for mode in rf.MODES})
    check = conic.check_point(p,x)
    return dict(mark=mark,sector=kind,common_slack=gap,uncompressed_allowances=actual,
                candidate_sha256=check['candidate_sha256'],nonzero={k:v for k,v in x.items() if v})


def main(out, dest):
    audit = load(out/'original_audit.json')
    assert audit['status']=='FROZEN_ROW_OPTIMALITY_VERIFIED'
    assert digest(out/'optima.json') == audit['report_sha256']
    rates = load(out/'component_bounds.json')
    literal = rf.data.literal_module()
    rows = []
    for n in DIMS:
        g, roots, p = frozen(out,n)
        d = out/str(n)
        paths = check_paths(n,p,g,roots)
        matching = common(n,p,d)
        for row in matching:
            assert any(r['dimension']==n and r['sha256']==row['certificate_sha256']
                       and Q(r['optimum'])==row['common_value'] for r in audit['results'])
        tests = [cube(n,p,g,roots,rates,literal,k) for k in rf.KINDS]
        rows.append(dict(n=n,original_input=digest(d/'model.json'),arcs=paths,
                         common_slack=matching,formal_examples=tests))
        print(n, sum(paths.values()), [str(r['common_value']) for r in matching],
              [str(min(r['uncompressed_allowances'])) for r in tests],flush=True)
    write(dest,dict(status='ALL_ARCS_AND_COMMON_SLACK_WITNESSES_VERIFIED', results=rows,
        original_audit_sha256=digest(out/'original_audit.json'),source_sha256=digest(Path(__file__)),
        literal_sha256=rf.data.LITERAL_SHA256,formal_examples_only=True,accepted_bound_changed=False))


if __name__=='__main__':
    if not __debug__ or not os.getenv('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use the shared research watchdog with assertions')
    out, dest = [Path(k).resolve() for k in sys.argv[1:]]
    assert out.is_relative_to(ROOT/'results') and dest.is_relative_to(ROOT/'results')
    main(out,dest)
