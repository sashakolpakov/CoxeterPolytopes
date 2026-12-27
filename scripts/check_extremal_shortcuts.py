"""Project the exception choice and measure how many refinement trees it saves."""
from collections import Counter
import hashlib
import json
import os
from pathlib import Path
import sys

from check_extremal_projection import (
    DIMS, M, ROOT, digest, initial_vector, lp, read_rows, starting_prices, table,
)


def lower(types, prices):
    """Minimum over no exception, one nonsingleton and one singleton."""
    if any(t.islower() for t in types):
        return lp.energy(types, prices)
    assert 'E8' not in types  # the special wall forces an identified a1
    singles = types.count('A1')
    alpha_sum = gamma_sum = saving = nonsingle = 0
    hidden = {}
    for i,(t,p) in enumerate(zip(types, prices, strict=True)):
        j,a,g = (max(q,p) for q in lp.directions(t))
        alpha_sum += a
        gamma_sum += g
        if singles > int(t == 'A1'):
            saving = max(saving, a-j)
        if t != 'A1':
            nonsingle = max(nonsingle, g-p)
        else:
            hidden[p] = i
    # Exact one-slot dual. Multiplying the capacity by the greatest
    # saving dominates every choice, and that choice attains it.
    answer = alpha_sum-saving
    if singles < len(types):
        answer = min(answer, gamma_sum-nonsingle)
    for i in hidden.values():
        # Equal-priced singletons are interchangeable for this test.
        case = list(types)
        case[i] = 'a1'
        answer = min(answer, lp.energy(case, prices))
    return answer


def blocked(types, prices):
    return len(types) > 11 or lower(types, prices) >= M


def observe(n, second, rates, original):
    stats = Counter()
    sign = hashlib.sha256()
    labels = {}
    for row in read_rows(second/'initial'/f'pass{n}.tsv'):
        tag = row['case']
        if tag == '-':
            continue
        types = row['forest'].split('+')
        prices = initial_vector(types, tag, rates, int(row['initial']))
        key = tag+':'+row['forest']
        assert key not in labels
        labels[key] = ','.join(map(str,prices))
        before, after = lp.energy(types,prices), lower(types,prices)
        assert after >= before >= sum(prices)
        stats['previous'] += len(types) > 11 or before >= M
        stats['cut'] += len(types) > 11 or after >= M
        stats['strictly_raised'] += after > before
    for key in sorted(labels):
        sign.update((key+'\t'+labels[key]+'\n').encode('ascii'))
    assert sign.hexdigest() in (second/'initials.py').read_text()
    assert stats['previous'] == original['disconnected']['price_cut']
    stats['labelled'] = len(labels)
    assert len(labels) == original['disconnected']['labelled']
    tag = ('first' if n < 24 else 'start')+str(n)
    after = {}
    for key,types,prices in table(second.parent/'partIII'/(tag+'.tsv')):
        assert key in labels and key not in after
        after[key] = blocked(types,prices)
        stats['first_source'] += 1
        stats['first_removed'] += after[key]
        stats['first_previous'] += len(types) > 11 or lp.energy(types,prices) >= M
    assert stats['first_source'] == len(labels)-original['routing']['exits'][tag]
    assert stats['first_source']-stats['first_previous'] == original['routing']['surviving_prices_at_boundaries'][tag]
    stage = ('refine' if n < 24 else 'start')+str(n)
    # At 24 and 25, startN.tsv in second/initial is the input to
    # the refinement, whereas partIII/startN.tsv is its output.
    if n >= 24:
        before_trees = {k:blocked(t,p) for k,t,p in table(second/'initial'/(stage+'.tsv'))}
        assert all(before_trees[k] == v for k,v in after.items())
    else:
        before_trees = after
    for row in read_rows(second/'forest'/(stage+'_trees.tsv')):
        key = row['branch_key'].split('@')[0]
        count = int(row['splits'])+int(row['leaves'])
        assert count == 2*int(row['leaves'])-1
        stats['trees'] += 1
        stats['nodes'] += count
        if before_trees[key]:
            stats['trees_skipped'] += 1
            stats['nodes_skipped'] += count
    assert stats['trees'] == original['component_trees']['updates']
    last = ('elm' if n == 22 else 'iris' if n == 23 else 'rim')+str(n)
    for _,types,prices in table(second.parent/'partIII'/(last+'.tsv')):
        stats['last'] += 1
        stats['last_removed'] += blocked(types,prices)
    return stats


def main():
    if not __debug__ or not os.getenv('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use the scientific watchdog with assertions')
    root, report, ledger, output = map(Path,sys.argv[1:])
    assert not output.exists()
    prior = json.loads(report.read_bytes())
    run = json.loads(ledger.read_bytes())
    assert run['status'] == 'PASS_BOUNDED_RESEARCH_CHECK'
    assert run['checker_sha256'] == digest(ROOT/'scripts/check_extremal_projection.py')
    assert 'verified report '+digest(report) in run['stdout']
    sources = prior['source_bindings']
    assert all(digest(ROOT/k) == h for k,h in sources.items())
    second = root/'second'
    # Use only files covered by the completed replay, including derived tables.
    receipts = [json.loads((ROOT/k).read_bytes()) for k in sources if k.startswith('results/')]
    manifest = {}
    for meta in (second/'logs').glob('*.json'):
        assert any(meta.stem+' '+digest(meta)+' ' in rec['stdout'] for rec in receipts)
        rec = json.loads(meta.read_bytes())
        manifest.update(rec['inputs'] | rec['outputs'])
    for path in [root/'partIII/tower.json',second/'initials.py', *second.glob('initial/*.tsv'),
                 *second.glob('forest/*_trees.tsv'), *root.glob('partIII/*.tsv')]:
        assert manifest[str(path.relative_to(root))] == digest(path)
    rates = starting_prices(root/'partIII')
    totals = Counter()
    dims = {}
    for n in DIMS:
        stats = observe(n,second,rates,prior['dimensions'][str(n)])
        totals.update(stats)
        dims[n] = stats
        print(n,dict(stats),flush=True)
    print('total',dict(totals))
    result = dict(projection_sha256=digest(report), receipt_sha256=digest(ledger),
                  dimensions=dims, totals=totals, geometric_review_pending=True,
                  accepted_bound_changed=False, changed_solver_model=False)
    with output.open('x') as f:
        json.dump(result,f,indent=2,sort_keys=True)
        f.write('\n')
    print('verified shortcuts',digest(output))


if __name__ == '__main__':
    main()
