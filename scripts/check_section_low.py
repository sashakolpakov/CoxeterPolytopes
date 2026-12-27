"""Verify rank, metric, scalar and coverage checks for the two fixed comparisons."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import gzip
import json
import os
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from section_local_squares import check_work
from research.global_formulation.section_ideal import _helpers, _records
from check_section_geometry import DIGEST


def check_product(g, n, row):
    factors=row.split('+')
    t=g.factor(factors[0])
    V=g.vs(factors[1:])
    r=t.rank
    assert t.name[0] in 'BD' and 7<=r<=23 and len(factors)>=2
    assert not any(a.startswith('E') for a in factors)
    assert n>=24 or 'F4' not in factors
    assert sum(g.factor(a).rank for a in factors)==n-1
    assert all(g.factor(a).rank<=r for a in factors)
    assert t.v>=1 and t.v+V>=Q('2.84') and V>=Q(1,4)
    for k in t.w:
        assert k in (0,1,r-1,r)
        a,b,y=(2,3,r) if k in (0,1) else (r-2,r-3,0)
        assert y in t.w and t.m[a]==t.m[b]==4
        assert 2*t.d[k][y]==r and t.d[a][b]==Q(1,2)
        for j,h in [(2,a),(3,b)]:
            assert 2*t.d[k][h]==j and 2*t.d[y][h]==r-j
        assert min(t.m[i]*t.d[k][i] for i in t.ix if i!=k)>=2
        assert all(t.d[k][i]>=2 for i in t.ix if i!=k and t.m[i]<4)
        if k==r and t.name[0]=='B':
            assert t.d[0][1]==2 and 2*t.d[b][1]==r-3
        else:
            sib=1-k if k<=1 else 2*r-1-k
            assert t.d[k][sib]==2 and 2*t.d[sib][y]==r
    K=Q(r-2,4)
    if r==19 and factors[1:]==['G2']:
        assert V==Q(1,3)
    else:
        assert V>=Q(22-r,8)
        if r>=10:
            assert K>=2 and 2*V+K>=5
        else:
            assert K>=Q('1.25') and 2*V+K>=Q('5.25')
    k=Q('.24')*r-Q('.51')
    growth=max(Q(0),Q('2.06')-k)**2/(Q('1.1')+k)
    assert Q('4.70')+growth<2*V+k
    if 'A1' in factors:
        assert 2*(V+Q(1,4))+Q(r,4)>=6
        assert 2*(V+Q(1,4))+Q(r-3,4)+Q(1,4)>=Q('5.5')


def constants(g):
    a,b,c=map(Q,('.557','.436','1.145'))
    for x in (Q(1),Q(3,2)):
        u=Q('1.2')*((x-1)/a+(Q('1.5')-x)/b+a+b)
        u+=Q('1.6')*(x/c+c)-Q('.3')-Q('.8')*x
        assert u<Q('4.70')
    assert g.f2(Q('.84'))<Q('2.84') and g.f2(Q('.5'))<Q('2.329')
    assert g.f2(Q('1.5'))<Q('3.4') and g.factor('G2').d[0][2]==Q(4,3)
    assert g.f2(Q('1.04'))<Q('3.04') and Q('5.369')<Q(65,12)
    assert Q(2,3)*Q(9,8)+Q(17,4)==5
    assert Q(2,3)+Q(17,4)*Q('1.04')>5+2*Q('.04')
    assert Q('1.527')<6-2*g.roof(5)<=6-2*g.root(5)<Q('1.528')
    assert 2*(1-1/Q('1.528'))<Q('.692')
    a,b,c=map(Q,('.727','.168','1.237'))
    assert a*a>Q('.528') and b*b>Q('.028') and c*c>Q('1.528')
    P=Q('.6')*(a+b)+Q('.8')*c
    assert 4*P-Q('1.554')<Q('4.553') and 2*P-Q('1.554')<Q('1.50')


def run(work, out):
    check_work(work)
    path=work/'second'/'ideal'
    g=_helpers(path).geometry
    constants(g)
    rows={}
    counts=Counter()
    for _,v in _records(path,'seeds'):
        if v['tag']=='other':
            row,n=v['row'],v['n']
            assert row not in rows
            check_product(g,n,row)
            rows[row]=n
            counts[n]+=1
    assert [counts[d] for d in range(22,26)]==[48,23,11,8]
    low,high={},set()
    for label,v in _records(path,'corner'):
        if not v.get('proof'):
            continue
        if v.get('case')=='B19+G2':
            low[label]='G2'
            continue
        assert v['row'] in rows
        if v['stop']=='variance':
            l,u=map(Q,v['s'])
            if l==u==Q(3,2):
                assert 'A1' in v['row'].split('+')
                low[label]='extra interval'
            else:
                assert Q('.84')<=l<=u<=Q('1.49')
                low[label]='low'
        else:
            assert v['stop'] in ('first','second','joint')
            a,b=map(Q,v['H'])
            l,u=map(Q,v['radius2'])
            if l<=2<=u and a<=1<=b:
                high.add(label)
            else:
                assert v['stop']=='first'
                low[label]='centered'
    assert len(low)+len(high)==2768
    archive=ROOT/'results/section_geometry_20261222/geometry.jsonl.gz'
    assert sha256(archive.read_bytes()).hexdigest()==DIGEST
    with gzip.open(archive,'rt') as f:
        data=list(map(json.loads,f))
    names={t[2] for t in data if t[2].startswith('ideal/corner/')}
    assert names==high.union(low)
    keep=Counter(t[1] for t in data if t[2] not in low)
    sources=[Path(__file__),ROOT/'research/global_formulation/section_low.md',
             ROOT/'research/global_formulation/section_ideal.py',archive]
    result=dict(status='PRODUCT_COMPARISON_ARITHMETIC_VERIFIED',products=counts,
        replaced=Counter(low.values()),retained_corner=len(high),
        retained_distinct=sum(keep.values()),retained_by_dimension=keep,
        conditional_on_product_lemma_and_upstream_geometry=True,
        references={str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in sources},
        pinned_replay={n:sha256((path/n).read_bytes()).hexdigest() for n in ('seeds.jsonl','corner.jsonl')})
    assert out.is_relative_to(ROOT/'results')
    with out.open('x') as f:
        json.dump(result,f,indent=2)
        f.write('\n')
    print(result['status'],result['replaced'],result['retained_corner'],sum(keep.values()),keep)


if __name__=='__main__':
    if not __debug__ or not os.getenv('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use the serial scientific watchdog with assertions')
    run(*(Path(p).resolve() for p in sys.argv[1:]))
