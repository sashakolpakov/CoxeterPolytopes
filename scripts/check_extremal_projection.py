"""Check the analytic projections against the serial Part III replay."""
from collections import Counter
import csv
from fractions import Fraction as Q
import hashlib
import json
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from research.global_formulation import extremal_prices as lp
from replay_extremal_inputs import verify_sources, digest, REVISION

M = lp.M
DIMS = range(22, 26)
COUNTS = (169454, 101338, 48899, 23202)


def read_rows(file):
    with file.open(encoding='utf-8-sig', newline='') as f:
        yield from csv.DictReader(f, delimiter='\t')


def table(file):
    seen = set()
    for row in read_rows(file):
        name = row['branch'] + ':' + row['forest']
        assert name not in seen
        seen.add(name)
        types = row['forest'].split('+')
        prices = list(map(int, row['prices_1e9'].split(',')))
        assert len(types) == len(prices) and min(prices) >= 0 and sum(prices) < M
        yield name, types, prices


def starting_prices(data):
    # Appendix G inputs in units of 1e-9, checked against labelled-vector digests.
    rates = {key: tuple(row[:2]) for key,row in json.loads((data/'tower.json').read_bytes()).items()}
    rates.update(A1=(0,71796000), I2=(70000000,100000000), H3=(140000000,)*2,
                 H4=(225000000,)*2, D4=(171570000,)*2, A2=(71796000,95000000),
                 A3=(rates['A3'][0],128600000), B2=(rates['B2'][0],100000000))
    floors = dict(B3=17157, B5=22876, A5=23185, B6=28790, D6=28986, E6=26712,
                  B7=37057, D7=36257, B8=42705, B9=47121, B10=55172, B11=58788,
                  B12=58788, B13=58788, B14=66427, B15=68916, B16=70600)
    for t, floor in floors.items():
        x,y = rates[t]
        rates[t] = (max(x,floor*10000) if x == y else x, max(y, floor*10000))
    assert len(rates) == 118
    return rates


LOW = dict(A5=24158,A2=13469,A3=15152,B2=11835,A4=18327,B5=28790,D5=32668,
           B6=37157,E6=35726,B7=42705,E7=33333,X8=33333,B9=52015,D9=44771,
           D10=52015,A11=45639,D11=56151,D12=58788,B13=61911,D13=60711,
           D14=59034,D15=62068,D17=67462,D19=71591,D21=75159)


def initial_vector(types, tag, rates, total):
    exc = [t for t in types if t.islower()]
    assert len(exc) <= 1
    special = types.count('E8')
    assert not special or exc == ['a1']
    base = [(172721240 if special == 1 else 281250000) if t == 'E8'
            else rates[t.upper()][t.isupper()] for t in types]
    assert sum(base) == total < M
    floors = {}
    if exc != ['a2']:
        floors['X8'] = 333330000
    if exc:
        floors.update(A3=151520000, D12=524330000)
    if tag == 'ordinary':
        assert exc in (['a9'], ['d9'])
        floors[exc[0]] = 306580000
    elif tag == 'low':
        assert special or exc in (['a9'], ['d9'])
        for t,p in LOW.items():
            floors[t] = max(floors.get(t,0), p*10000)
    else:
        assert tag == 'all'
    return [max(p, floors.get(t,0)) for t,p in zip(types,base)]


def finite(n, second, rates):
    labelled = {}
    retained = {}
    totals = Counter()
    cut = set()
    for row in read_rows(second/'initial'/f'pass{n}.tsv'):
        tag, name = row['case'], row['forest']
        if tag == '-':
            assert row['stop'] == 'type'
            continue
        key = tag+':'+name
        types = name.split('+')
        assert sum(int(t[1:]) for t in types) == n and key not in labelled
        prices = initial_vector(types, tag, rates, int(row['initial']))
        assert sum(prices) < M
        labelled[key] = ','.join(map(str,prices))
        discrete, bound = lp.estimates(types, prices)
        assert bound >= sum(prices)
        totals['count_only'] += len(types) > 11
        totals['four_state_or_count'] += len(types) > 11 or discrete >= M
        totals['improved_by_shared_allowance'] += bound > discrete
        if len(types) > 11 or bound >= M:
            cut.add(key)
        if row['stop'] == 'retain':
            retained[key] = int(row['sum'])
        else:
            assert int(row['sum']) >= M
    sign = hashlib.sha256()
    for k in sorted(labelled):
        sign.update((k+'\t'+labelled[k]+'\n').encode('ascii'))
    assert len(labelled) == COUNTS[n-22] and sign.hexdigest() in (second/'initials.py').read_text()
    totals.update(labelled=len(labelled), price_cut=len(cut), after_source_initial=len(retained))
    src = ('first' if n <= 23 else 'start')+str(n)
    for key, types, prices in table(second/'initial'/(src+'.tsv')):
        assert sum(prices) == retained.pop(key)
        assert all(p >= int(q) for p,q in zip(prices,labelled[key].split(','),strict=True))
        discrete, bound = lp.estimates(types, prices)
        stronger = len(types) > 11 or bound >= M
        totals['allowance_only_among_survivors'] += len(types) <= 11 and discrete < M <= bound
        assert key not in cut or stronger
        totals['cut_among_source_survivors'] += stronger
        totals['already_cut_at_start'] += key in cut
    assert not retained
    return dict(totals)


def ideal(n, seeds):
    totals = Counter()
    for record in seeds:
        if record['n'] != n:
            continue
        types = record['row'].split('+')
        assert sum(int(t[1:]) for t in types) == n-1
        v, p = Q(record['v']), Q(record['p'])
        assert v < lp.variance_cap(p,0)
        e = types.count('E8')
        totals['seed'] += 1
        if v >= lp.variance_cap(p,e):
            totals['single' if e == 1 else 'pair'] += 1
        elif e >= 3:
            totals['triple'] += 1
        else:
            totals['remaining'] += 1
    assert totals['seed'] == (1424,1056,747,548)[n-22]
    assert totals['pair'] + totals['triple'] == (31,67,117,205)[n-22]
    return dict(totals)


def cone25(data):
    """Read the wall table in the manuscript and test its final tangent cut."""
    def dot(x, y):
        return sum(a*b for a,b in zip(x,y,strict=True))

    def plane(time,*parts):
        # In the fork coordinates T24 has final entry -1. A negative
        # index here means a coefficient of 1/2 on the corresponding T.
        def entry(k,j):
            v = -1 if abs(k) == 24 and j == 25 else int(j <= abs(k))
            return Q(v, 2 if k < 0 else 1)
        return Q(time), [sum(entry(k,j) for k in parts) for j in range(1,26)]

    walls = {i:(Q(0), [Q(int(j == i+1)-int(j == i)) for j in range(1,26)])
             for i in range(1,25)}
    walls[25] = Q(0), [Q(-int(j >= 24)) for j in range(1,26)]
    extra = [(1,3),(3,11),(4,1,15),(4,18),('5/2',1,-25),
             (6,6,20),('9/2',8,-24),('11/2',13,-24),(6,7,17),
             ('15/2',5,16,-24),(8,2,12,20),(7,10,21),(7,1,9,19)]
    walls.update({i:plane(*parts) for i,parts in enumerate(extra,26)})
    for i,(t,d) in walls.items():
        for j,(u,e) in walls.items():
            assert dot(d,e)-t*u in ((2,) if i == j else (-1,0))
    points = []
    for drop,add in json.loads((data/'cone25.json').read_bytes())[9]:
        face = (set(range(1,26))-set(drop)) | set(add)
        assert len(face) == 25
        mat = [walls[i][1]+[walls[i][0]] for i in sorted(face)]
        for j in range(25):
            k = next(k for k in range(j,25) if mat[k][j])
            mat[k], mat[j] = mat[j], mat[k]
            mat[j] = [x/mat[j][j] for x in mat[j]]
            for i in range(25):
                if i != j and (c := mat[i][j]):
                    mat[i] = [x-c*y for x,y in zip(mat[i],mat[j])]
        w = [row[-1] for row in mat]
        assert all(dot(w,d) <= t for t,d in walls.values())
        assert all(dot(w,walls[i][1]) == walls[i][0] for i in face)
        points.append(w)
    rho = [Q(i,70) for i in reversed(range(25))]
    gram = [[dot(w,u) for u in points] for w in points]
    rhs = [dot(rho,w) for w in points]
    assert all(1-b > 0 and (1-b)**2 == 1-gram[i][i] for i,b in enumerate(rhs))
    rows = list(read_rows(data/'cone25.tsv'))
    assert [int(row['index']) for row in rows] == list(range(1,26))
    weights = [Q(row['coefficient']) for row in rows]
    assert len(points) == 25 and min(weights) > 0 and dot(rho,rho) == 1
    assert [dot(weights,col) for col in zip(*points)] == rho
    tau = sum(weights)
    margin = lp.tangent_cut(weights,[2*tau*b-1 for b in rhs],
                            [[tau*tau*g for g in row] for row in gram])
    assert margin == 0
    return dict(known_walls=len(walls), positive_weights=len(weights), margin=str(margin))


def connected(n, second):
    # Recheck signs in all recorded linear cuts and identify the hand-off
    # to the exact norm-one D25 certificate. The upstream workers check
    # the original inequalities from which these margins are computed.
    chain = json.loads((second/'chain_ref.json').read_bytes())[str(n)]
    assert len(chain[-1]) == 1 and chain[-1][0][0] is None
    assert all(w is not None for layer in chain[:-1] for w,_,_ in layer)
    floors = [floor for layer in chain for _,floor,_ in layer]
    assert min(floors) >= 10**12
    stats = dict(A_minimum_1e12=min(floors), A_cuts=len(floors))
    for letter in 'BD':
        name = letter+str(n)
        gaps, pending = [], []
        with (second/'connected'/(name+'.tsv')).open() as f:
            for row in csv.reader(f, delimiter='\t'):
                if row[0] == 'proof':
                    assert row[1] == name
                    gaps.append(int(row[5]))
                if row[0] == 'transfer' and row[2] == 'opposite25' and row[-1] != 'drop':
                    pending.append(frozenset(row[3].split('+')))
        assert min(gaps) >= 0
        if name == 'D25':
            assert len(pending) == 2
            assert set(pending) == {frozenset(('3','11','18','1.15',leaf)) for leaf in ('1.24','1.25')}
            stats['cone'] = cone25(second.parent/'partIII')
            assert '25 positive weights' in (second/'logs/cone_ref.log').read_text()
        else:
            assert not pending
        stats[letter] = dict(linear_cuts=len(gaps), minimum_gap_1e12=min(gaps),
                             passed_to_cone=len(pending))
    return stats


def flow(n, second):
    # Each typed initial record exits exactly once. Bind every boundary
    # to its source table, including the change of key on the final two.
    ledger = [r for r in read_rows(second/'ledger.tsv') if int(r['dimension']) == n]
    start = {r['case']+':'+r['forest'] for r in read_rows(second/'initial'/f'pass{n}.tsv')
             if r['case'] != '-'}
    stops = {}
    for r in read_rows(second/f'exits{n}.tsv'):
        k = r['original_case_and_forest']
        assert k not in stops
        stops[k] = r['last_stage']
    assert start == stops.keys() and len(start) == COUNTS[n-22]
    src, live = 'jobs30', start
    residual = Counter()
    for row in ledger:
        dst = row['to']
        assert row['from'] == src and len(live) == int(row['before'])
        after = set()
        for key, types, prices in table(second.parent/'partIII'/(dst+'.tsv')):
            if dst.startswith('rim'):
                assert key.startswith('short:')
                key = 'all:'+key.split(':')[1]
            assert key in live and key not in after
            after.add(key)
            if len(types) <= 11 and lp.energy(types,prices) < M:
                residual[dst] += 1
        assert len(after) == int(row['after']) and len(live-after) == int(row['removed'])
        assert all(stops[k] == dst for k in live-after)
        src, live = dst, after
    if n < 24:
        assert not live
    else:
        assert live == {f'all:{t}{n-1}+a1' for t in 'BD'}
        assert all(stops[k] == 'rim→shortend'+str(n) for k in live)
        short = Counter(json.loads(line)['kind'] for line in (second/'tail'/f'shortend{n}.jsonl').read_text().splitlines())
        assert short == {'completion':8, 'linear':23 if n == 24 else 19}
        if n == 25:
            spin = Counter(json.loads(line)['kind'] for line in (second/'tail/spinend25.jsonl').read_text().splitlines())
            assert spin == {'term':36, 'frame':2}
    # Dual of the transition subproblem: one unit on each successive
    # conservation equality cancels every internal flow coefficient.
    assert len(ledger) > 0
    balance = Counter()
    for row in ledger:
        balance[row['from']] += 1
        balance[row['to']] -= 1
    assert {k:v for k,v in balance.items() if v} == {'jobs30':1,src:-1}
    return dict(transitions=len(ledger), exits=dict(Counter(stops.values())),
                surviving_prices_at_boundaries=dict(residual), short_handoffs=len(live))


def component_trees(n, second):
    """Use the other components' spend to check the actual threshold at each update."""
    data = second.parent/'partIII'
    tag = ('refine' if n < 24 else 'start')+str(n)
    previous = data/f'first{n}.tsv' if n < 24 else second/'initial'/(tag+'.tsv')
    expected = second/'forest'/(tag+'_pre_root.tsv') if n < 24 else data/(tag+'.tsv')
    updates = json.loads((data/(tag+'.json')).read_bytes())
    checks = Counter()
    for row in read_rows(second/'forest'/(tag+'_trees.tsv')):
        assert int(row['minimum']) >= int(row['target'])
        checks[row['branch_key'],int(row['target'])] += 1
    survivors = {key:p for key,_,p in table(expected)}
    stats = Counter()
    for key, types, prices in table(previous):
        steps = updates.pop(key)
        if n >= 24:
            if steps is not None:
                index,_ = steps
                steps = [(index,1,M-sum(prices)+prices[index],None)]
            else:
                steps = []
        for index, option, target, _ in steps:
            mode = 'option' if option else 'refine'
            label = f'{key}@{index}_{mode}'
            checks[label,target] -= 1
            assert checks[label,target] >= 0
            assert prices[index] <= target <= M-sum(prices)+prices[index]
            if n < 24:
                prices = [target if t == types[index] else p for t,p in zip(types,prices)]
            else:
                prices[index] = target
            stats['updates'] += 1
        if sum(prices) >= M:
            stats['exclusions'] += 1
            stats['exact_budget'] += sum(prices) == M
        else:
            assert prices == survivors.pop(key)
    assert not survivors and not updates and not any(checks.values())
    return dict(stats)


def check_replay(second, receipts):
    # The upstream summary rehashes all input/output paths. Also link every
    # job to successful watchdog executions; never accept preexisting logs alone.
    jobs = {}
    adapter = digest(ROOT/'scripts/replay_extremal_inputs.py')
    for path in receipts:
        receipt = json.loads(path.read_bytes())
        assert receipt['status'] == 'PASS_BOUNDED_RESEARCH_CHECK'
        assert receipt['checker_sha256'] == adapter
        assert receipt['lock_owner'] == 'wrapper' and receipt['threads'] == 1
        text = receipt['stdout']
        for line in text.splitlines():
            fields = line.split()
            if len(fields) == 3 and fields[1] == '0' and (second/'logs'/(fields[0]+'.json')).exists():
                key = fields[0]
                meta, log = [second/'logs'/(key+ext) for ext in ('.json','.log')]
                assert f'{key} {digest(meta)} {digest(log)}' in text
                assert key not in jobs
                jobs[key] = digest(meta)
    assert set(jobs) == {f.stem for f in (second/'logs').glob('*.json')}
    assert {'ledger','adversarial','paths','forest_summary','ideal_audit','chain_ref',
            'connected_audit','recursion_audit','cone_ref','late_forest_end','tail_spin'} <= jobs.keys()
    summary = json.loads((second/'SUMMARY.json').read_bytes())
    assert 'finish' in receipt['command'] and (second/'SUMMARY.json').read_text().strip() in text
    assert len(jobs) == summary['processes'] and summary['transitions'] == 76
    for key in jobs:
        record = json.loads((second/'logs'/(key+'.json')).read_bytes())
        for name, sha in (record['inputs'] | record['outputs']).items():
            assert digest(second.parent/name) == sha
    return summary


def tight23(second):
    """Rejoin the ten leaves to the common budget of the other components."""
    key = 'A10+D8+D4+A1'
    prices = next(p for name,_,p in table(second.parent/'partIII/iris23.tsv')
                  if name == 'all:'+key)
    leaves = set()
    open_nodes = {''}
    with (second/'late/top23.tsv').open() as f:
        for row in csv.reader(f,delimiter='\t'):
            if row == ['drop','all',key]:
                break
            kind,name,path,code = row[:4]
            assert name == str((key,0))
            if kind == 'node' and code == '3':
                open_nodes.remove(path)
                open_nodes.update((path+'0',path+'1'))
            elif kind == 'node':
                assert code == '0' and path in open_nodes
                open_nodes.remove(path)
                leaves.add(path)
            else:
                assert kind == 'weight' and int(code) == M-sum(prices[1:]) == 442627420
                leaves.remove(path)
        else:
            raise AssertionError('missing exit for '+key)
    assert not leaves and not open_nodes
    return [442627420,*prices[1:]]


def margins(second):
    """Check signs before collapsing distinct branch certificates to a common row."""
    ideal = Counter()
    fork_margins = [lp.fork_cut(r) for line in (second/'ideal/fork.jsonl').read_text().splitlines()
                    if 'terms' in (r := json.loads(line))]
    assert len(fork_margins) == 35
    for path in (second/'ideal').glob('*.jsonl'):
        if path.name == 'auxiliary.jsonl':
            continue
        with path.open() as f:
            for line in f:
                proof = json.loads(line).get('proof')
                if not proof:
                    continue
                weights = proof['w']
                assert weights and all(type(w) is int and w > 0 for i,j,w in weights)
                assert Q(proof['margin']) >= 0
                ideal['weights'] += 1
                ideal['equal'] += Q(proof['margin']) == 0
    assert ideal['weights'] == sum(z.get('exact_weighted',0) for z in
                                  json.loads((second/'ideal/totals.json').read_bytes()).values())
    late = Counter()
    for path in (second/'late').glob('*.tsv'):
        with path.open() as f:
            for row in csv.reader(f, delimiter='\t'):
                if row[0] in ('weight','joint'):
                    assert Q(row[-1]) >= 0, (path, row)
                    late['weights'] += 1
                    late['equal'] += Q(row[-1]) == 0
    assert late['weights'] == 40754
    return dict(ideal=dict(ideal), late=dict(late), tight23_prices=tight23(second),
                fork_cuts=len(fork_margins),
                least_fork_margin=str(min(fork_margins)))


def main():
    if not __debug__ or not os.getenv('COXETER_CHECK_OWNER'):
        raise RuntimeError('Run under the scientific watchdog with assertions enabled')
    root, output, *receipts = map(Path,sys.argv[1:])
    assert not output.exists() and receipts
    verify_sources(root)
    second = root/'second'
    sources = [Path(__file__), Path(lp.__file__), ROOT/'scripts/replay_extremal_inputs.py',
               *[Path(lp.__file__).with_name('extremal_'+s+'.md') for s in ('finite','ideal','vertex_transfer')],
               *receipts]
    report = dict(revision=REVISION, source_bindings={str(p.resolve().relative_to(ROOT)):digest(p) for p in sources},
                  status='CONDITIONAL_ARITHMETIC_CHECKS_PASSED', geometric_review_pending=True,
                  changed_solver_model=False, accepted_bound_changed=False,
                  path_regressions=lp.regression(), replay=check_replay(second,receipts),
                  margin_checks=margins(second))
    rates = starting_prices(root/'partIII')
    seeds = [json.loads(line) for line in (second/'ideal/seeds.jsonl').read_text().splitlines()]
    report['dimensions'] = {}
    for n in DIMS:
        block = dict(ideal=ideal(n,seeds), connected=connected(n,second),
                     disconnected=finite(n,second,rates), component_trees=component_trees(n,second),
                     routing=flow(n,second))
        report['dimensions'][n] = block
        print(n, block['ideal'], block['disconnected'], block['component_trees'], flush=True)
    assert sum(b['routing']['transitions'] for b in report['dimensions'].values()) == 76
    with output.open('x') as f:
        json.dump(report,f,indent=2,sort_keys=True)
        f.write('\n')
    print('verified report', digest(output))


if __name__ == '__main__':
    main()
