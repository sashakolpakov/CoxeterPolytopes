"""Path, tilt, and two-axis inequalities on the joint model's own moments."""
from fractions import Fraction as Q
from .compact_distances import Model,Row,code,types,correlations,inverse,root
from . import conic

DESCRIPTION = 'research/global_formulation/compact_distance_replay.md'
GAPS = ((Q(1),Q(15,13)),(Q(7,6),Q(11,9)))


def scale_gap(m,h,l,h2,r2,a,b):
    return (m,h+l,(1+2/(a+b))*(h2+r2)+(1+2*a*b/(a+b))*h2)


def transverse(p,n,i):
    C = inverse(('A',n))
    def term(k,upper):
        if i==k:
            return Row()
        return p.V[f'transverse_A{n}_{i}_{k}']*root(C[k][k],upper)
    total = Row()
    for j in range(n):
        if j==i:
            continue
        d = C[j][j]-C[i][j]**2/C[i][i]
        b = term(j,True)-sum((term(k,False)/2 for k in range(n) if abs(j-k)==1),Row())
        total += b*root(d,True)
    return total


def rows(p,n,sdp,paths):
    stats = dict(paths=0,rectangles=0,scales=0,positions=0)
    for D in types(n):
        d,r = code(D),D[1]
        m = p.V['N_'+d]
        def pair(name,i,j):
            return p.V[f'{name}_{d}_{min(i,j)}_{max(i,j)}']
        def diagonal(i):
            return pair('normal_product',i,i)
        def square(i,t):
            return pair('time_product',i,i)-2*t*p.V[f'T_{d}_{i}']+t*t*m
        if r>=7:
            L,_ = correlations(D)
            for path in paths(D,6):
                score = sum((diagonal(i) for i in path),Row())
                for i,j in zip(path,path[1:]):
                    score += pair('time_product',i,j)-L[i][j]*m+2*(m-pair('distinct',i,j))
                p.ge('path6_'+d+'_'+'_'.join(map(str,path)),score-m/500)
                stats['paths'] += 1
        if r==n:
            assert D[0] in ('A','B','D')
            for i,j in ([(0,1),(r-1,r-2)] if D[0]=='A' else [(0,1)]):
                p.ge(f'joint_end_{d}_{i}',square(i,Q('.853'))+square(j,Q('.921'))-m/250000)
                stats['rectangles'] += 1
        for i in range(r):
            tag = f'{d}_{i}'
            h = m-2*p.V['Y_'+tag]
            h2 = m-pair('time_product',i,i)
            l = p.V['wall_scale_'+tag]
            r2 = diagonal(i)
            for k,(a,b) in enumerate(GAPS):
                c,y,f = scale_gap(m,h,l,h2,r2,a,b)
                key = f'axial_gap_{tag}_{k}'
                for j in range(1,9):
                    u = Q(j,4)
                    p.ge(key+'_'+str(j),f-2*u*y+u*u*c)
                if sdp:
                    p.psd(key,[[c,y],[y,f]])
                stats['scales'] += 1
            if D!=('A',n):
                continue
            stats['positions'] += 1
            A = transverse(p,n,i)
            p.ge('retained_scale_'+tag,A-l+h)
            for j in range(1,11):
                s = Q(j,10)
                p.ge(f'retained_square_{tag}_{j}',4*s*A+4*(h2+r2-2*s*l+s*s*m)-3*r2)
            if i in (0,n-1):
                p.ge('end_band_'+tag,square(i,Q(4,5))-r2/(10**8*(n-1)))
            if abs(n-1-2*i)<=1:
                p.ge('middle_scale_'+tag,A-Q(3,2)*(l-h))
                p.ge('middle_distance_'+tag,p.V['T_'+tag]-p.V['Z_'+tag]+2000*square(i,Q('.927'))-r2/4)
                for j in range(1,11):
                    s = Q(j,10)
                    a = Q(69,20)
                    p.ge(f'middle_variance_{tag}_{j}',a*s*(l-h)+25*a*a*(h2-2*s*h+s*s*m)-Q(99,100)*r2)
        if D==('A',n):
            k = 4 if n==9 else 3
            I = [*range(k),*range(n-k,n)]
            h0 = Q(1,11) if n==9 else Q(5,27)
            p.ge('light_end_square_'+d,sum((diagonal(i) for i in I),Row())-h0*h0*m/3)
            p.ge('light_end_scale_'+d,sum((p.V[f'wall_scale_{d}_{i}']-m+
                       2*p.V[f'Y_{d}_{i}'] for i in I),Row())-Q(3,20)*h0*m)
    return stats


def build(parent,n,sdp,paths):
    p = Model(n)
    for k in parent['variables']:
        p.var(k)
    p.measure = {k:list(v) for k,v in parent['metadata']['moment_coordinates'].items()}
    p.B,p.eq = list(parent['blocks']),list(parent['equations'])
    p.labels = list(parent['metadata']['equality_labels'])
    stats = rows(p,n,sdp,paths)
    P = p.export(16 if sdp else 15)
    P['metadata']['actual_polytope_lift'] = DESCRIPTION
    return P,stats


def local(n):
    # Rational Dirac laws in each part of the scale spectrum. The last
    # ratio is deliberately unbounded in the geometric proof.
    count = 0
    for ratio in (Q(1),Q(2),Q(1000)):
        for h in (Q(1),Q(2,5),Q(1,1000)):
            l = ratio*h
            r2 = l*l-h*h
            for a,b in GAPS:
                c,y,f = scale_gap(Q(1),h,l,h*h,r2,a,b)
                assert c*f-y*y==2*(l-a*h)*(l-b*h)/(a+b)
                conic.psd_pivots([[c,y],[y,f]])
                count += 1
    C = inverse(('A',n))
    for i in range(n):
        for j in range(n):
            if i==j:
                continue
            d = C[j][j]-C[i][j]**2/C[i][i]
            v = [C[j][k]-C[i][j]*C[i][k]/C[i][i] for k in range(n)]
            assert v[i]==0 and min(v)>=0
            for k in range(n):
                if i!=k:
                    assert v[k]-sum(v[m]/2 for m in range(n) if abs(k-m)==1)==int(j==k)
            assert d==v[j]>=1
            count += 1
    return count
