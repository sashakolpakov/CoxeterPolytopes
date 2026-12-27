"""Check the scalar estimates of the separate 38/25 argument.

Only affine component ranks enter the recurrence. There are no vertex lists.
"""
from collections import defaultdict
from fractions import Fraction as Q
import sys
import os
from pathlib import Path

from run_rank_flow import ROOT, digest, write, rf

C = Q(38,25)
upper = Q('2.829')
center = Q('2.30')
other = Q('2.473')


def constants():
    def f(t):
        return 2*C*t-t*t

    assert C*C==Q('2.3104') and C*C-Q(1,2)<2
    assert 8<upper**2 and 8*C*C<(center+2)**2
    assert 20<(other+2)**2 and f(Q(5,4))<Q(9,4)
    assert f(1)==Q('2.04') and (C*C+f(1))/2<Q(9,4)
    assert (upper+f(1))/2<Q(5,2)
    assert upper/4+C*C/3<Q(3,2)
    assert upper/4+3*C*C/8<Q(19,12)
    assert Q('2.48')/4+3*C*C/8<Q(3,2)
    assert 2*(upper-Q(3,2))==Q('2.658')<3*C*C
    assert Q(4,9)*Q('2.658')<Q(3,2)**2
    for outside,d,limit in [(Q(9,4),upper,2),(Q(2),f(1),1)]:
        a,b = center-outside,d-outside
        assert min(a,b)>=0 and limit-a-b>0 and (limit-a-b)**2>4*a*b
    assert upper-(upper-center)/4 < Q('2.70')
    assert other+Q(3,8)*(upper+center-2*other)<Q('2.542')
    assert Q('2.311')+Q(3,8)*(upper+center-2*Q('2.311'))<Q(121,48)
    assert center+Q(3,8)*(upper-center)<Q(121,48)
    assert Q(5,2)+Q(1,3)>upper and Q(5,2)+Q(1,4)>Q('2.542')
    # Tree metric and the one-factor chord.
    marks = (6,3,4,2,5,4,3,2,1)
    parent = (None,0,0,2,0,4,5,6,7)
    def path(i):
        ans=set()
        while i:
            ans.add(i)
            i=parent[i]
        return ans
    def D(i,j):
        return sum(Q(2,marks[k]*marks[parent[k]]) for k in path(i)^path(j))
    for i,j,t in [(0,8,'5/3'),(6,8,'4/3'),(0,3,'1/3'),(0,6,'1/3'),
                  (3,6,'2/3'),(3,7,'1'),(7,8,'1'),(3,8,'2'),(0,7,'2/3')]:
        assert D(i,j)==Q(t)
    for j,t in [(0,Q(1,3)),(6,Q(3,8))]:
        assert Q(3,16)/(Q(1,4)+Q(3,16)*D(j,8))==t
    for node in (1,6,7):
        assert Q(4,marks[node]**2)-D(0,node)<=Q(1,3)
    rf.price.check_eight()


def ranks():
    # With no E8, rank >=27 alone costs at least 81/28 > 2.829.
    # Each single type has V >= 3r/28 algebraically, including unbounded series.
    assert 27*Q(3,28)>upper
    table = [dict() for _ in range(27)]
    # State only tracks the tests in the proof. Values are minimum variance.
    table[0][(0,0,False,False)]=Q(0)
    for r in range(1,27):
        for s in range(1,r+1):
            for t,v,p in rf.affine(s):
                assert v>=3*Q(s,28)
                for (e,b,seven,extra),cost in table[r-s].items():
                    state = (min(4,e+int(t=='E7')),min(2,b+int(t.startswith('B'))),
                             seven or t=='B7',extra or t!='E7')
                    table[r][state]=min(table[r].get(state,100),cost+v)
    bounds = defaultdict(list)
    for r,states in enumerate(table):
        for (e,b,seven,extra),v in states.items():
            def test(label,condition,floor):
                if condition:
                    assert v>=floor, (r,label,v)
                    bounds[label].append(v)
            test('rank5',r>=5,Q(3,4))
            test('rank13',r>=13,Q(3,2))
            test('rank13_except_two_E7',r>=13 and (extra or e!=2),Q(19,12))
            test('rank17',r>=17,Q(2))
            test('rank19',r>=19,Q(9,4))
            test('rank21_except_three_E7',r>=21 and (extra or e!=3),Q(5,2))
            test('two_B',r>=21 and b>=2,Q('2.70'))
            test('one_B',r>=21 and b==1,Q(121,48))
            test('one_B_except_B7_two_E7',r>=21 and b==1 and
                 not (r==21 and e==2 and seven),Q('2.542'))
    assert len(bounds)==9
    return {name:min(vals) for name,vals in bounds.items()}


if __name__=='__main__':
    if not __debug__ or not os.getenv('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use the shared research watchdog with assertions')
    result = Path(sys.argv[1]).resolve()
    assert result.is_relative_to(ROOT/'results')
    constants()
    prices=ranks()
    files = [ROOT/'research/global_formulation'/name for name in
             ('rank_flow_ideal.md','rank_flow.py','extremal_ideal.md','extremal_prices.py')]
    files += [Path(__file__),ROOT/'scripts/run_rank_flow.py']
    write(result,dict(status='ALTERNATIVE_HEIGHT_SCALAR_ESTIMATES_CHECKED',denominator=C,
        rank_minima=prices,geometric_proof_verified=False,original_model_changed=False,
        inputs={str(p.relative_to(ROOT)):digest(p) for p in files}))
    print(prices)
