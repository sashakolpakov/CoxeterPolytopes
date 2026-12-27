"""Match the active principal submatrices to all the frozen LPs."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import gzip
import json
import os
import sys
from check_section_certificate import check

ROOT = Path(__file__).resolve().parents[1]
DIMS = range(22, 26)


def digest(path):
    with path.open('rb') as f:
        h = sha256()
        while data := f.read(1 << 20):
            h.update(data)
    return h.hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def extract(tables, out):
    source = read(out/'sources.json')
    audit = read(tables/'audit.json')
    optima = read(out/'optima.json')
    replay = read(out/'replay.json')
    assert replay['status'] == 'ALL_TERMINAL_SECTION_LPS_VERIFIED'
    assert replay['optima_sha256'] == digest(out/'optima.json')
    assert digest(tables/'audit.json') == source[str((tables/'audit.json').relative_to(ROOT))]
    inputs = {}
    cases = {}
    for n in DIMS:
        d = out/str(n)
        p = d/'sections.json'
        inputs[str(n)] = digest(p)
        assert inputs[str(n)] == read(d/'local.json')['source_bindings'][str(p.relative_to(ROOT))]
        cases[n] = read(p)
    dest = out/'support.jsonl.gz'
    with dest.open('xb') as f, gzip.GzipFile(filename='', mode='wb', fileobj=f, mtime=0) as target:
        for family in ('connected', 'finite', 'ideal'):
            k = 'disconnected' if family == 'finite' else family
            raw = tables/(family+'.jsonl.gz')
            report = tables/(family+'.json')
            rec = audit['results'][family]
            assert digest(raw) == rec['charts_sha256'] == source[str(raw.relative_to(ROOT))]
            assert digest(report) == rec['squares_sha256'] == source[str(report.relative_to(ROOT))]
            with gzip.open(raw, 'rb') as stream:
                for index, (line, row) in enumerate(zip(stream, read(report)['rows'], strict=True)):
                    assert sha256(line.rstrip(b'\n')).hexdigest() == row['chart_sha256']
                    r = json.loads(line)
                    n, label, B = r['n'], r['name'], r['budget']
                    assert (n, label) == (row['n'], row['label'])
                    I, w = zip(*row['weights'])
                    b = [r['b'][i] for i in I]
                    G = [[r['G'][i][j] for j in I] for i in I]
                    a = sum(Q(t)*Q(x) for t, x in zip(w, b))
                    q = sum(Q(w[i])*Q(w[j])*Q(G[i][j]) for i in range(len(I)) for j in range(len(I)))
                    for dim in ([n] if n else DIMS):
                        sector, a0, q0, B0, name = cases[dim].pop(f'mass_{k}_{index}')
                        assert (sector, Q(a0), Q(q0), Q(B0), name) == (k, a, q, Q(B), label)
                    data = [k, n, label, I, B, w, b, G]
                    target.write((json.dumps(data, separators=(',', ':'))+'\n').encode())
            print('matched', family, flush=True)
    assert all(not x for x in cases.values())
    receipt = check(dest)
    assert len(optima) == 16
    assert receipt['bounds'] == {str(t['dimension'])+'/'+t['sector']: t['value'] for t in optima}
    receipt.update(exporter_sha256=digest(Path(__file__)), sections_sha256=inputs,
                   optima_sha256=digest(out/'optima.json'), audit_sha256=digest(tables/'audit.json'))
    with (out/'support.json').open('x') as f:
        json.dump(receipt, f, indent=2)
        f.write('\n')
    print(receipt['status'], receipt['support_histogram'], receipt['equal'])


if __name__ == '__main__':
    if not __debug__ or not os.getenv('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use the shared scientific watchdog with assertions')
    tables, out = [Path(p).resolve() for p in sys.argv[1:]]
    assert out.is_relative_to(ROOT/'results')
    extract(tables, out)
