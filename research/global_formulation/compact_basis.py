"""Columns of the transverse Gram must describe vectors in the old basis."""
from fractions import Fraction as Q
from .compact_distances import Z,O,Row,code,types,root,up,down,correlations,inverse
from . import data
from .compact_face_model import heavy,weight
from .compact_conditional_moments import atom,scopes
from .compact_wall_scales import modified


def rows(p,D):
    d,r = code(D),D[1]
    L,U = correlations(D)
    old = data.graph(*D)
    if D[0]!='I':
        a,b = inverse(D),inverse(D,True)
        diag = [(down(root(a[i][i])),up(root(b[i][i],True))) for i in range(r)]
        bond = heavy(D)
    for i in range(r):
        h = f'{d}_{i}'
        def coord(k):
            return p.V[f'transverse_{h}_{k}'] if k!=i else Row()
        def contact(k):
            return p.V[f'normal_product_{d}_{min(i,k)}_{max(i,k)}']
        for j in range(r):
            if j==i:
                continue
            p.ge(f'residual_contact_{h}_{j}',contact(j)+coord(j))
            if D[0]!='I':
                t = diag[j][1]*coord(j)
                for k in old[j]:
                    c = weight(bond[-1] if bond and {j,k}==set(bond[:2]) else 3)[0]
                    t -= c*diag[k][0]*coord(k)
                p.ge(f'residual_basis_{h}_{j}',t)
        if r==p.n:
            M = 1/min(L[i])
            # Only connected chambers use this entire basis.
            cap = sum((diag[k][1]*coord(k) for k in range(r)),Row())
            p.ge('residual_centre_'+h,Q(11,20)*cap-p.V['centre_transverse_'+h])
            p.ge('residual_size_'+h,M*cap-contact(i))
            T = p.V['T_'+h]
            Z0 = p.V['Z_'+h]
            p.ge('residual_scale_'+h,3*(M+1)*(T-Z0)-contact(i))
            for j in range(r):
                if j!=i:
                    p.ge(f'residual_pair_{h}_{j}',cap/min(L[j])-contact(j)-coord(j))


def independent(problem,n):
    # Deterministic edge times, extra diagonal mass in the transverse Gram.
    trial = modified(problem,n)
    D = 'D',n
    d = code(D)
    w = [trial[f'W_{d}_{i}'] for i in range(n)]
    # Increase the first orthonormal component by .005,
    # sufficient for the deterministic first spin in D9.
    numbers = list(map(Q,('.575','.399','.318','.262','.235','.215','.202','.190','.184')))
    assert sum(t*t for t in numbers[:n-1])<Q('.9')
    for i in range(n):
        size = min(i+1,n-1)
        trial[f'X_{d}_{i}'] = down(sum(numbers[:size])/root(n if i>=n-2 else size))
    part = atom(scopes(n,D),D,w)
    trial.update({k:t for k,t in part.items() if k in trial})
    for i in range(n):
        h = f'{d}_{i}'
        trial['Z_'+h] = trial['T_'+h]
        trial['wall_scale_'+h] = O-2*trial['Y_'+h]
        trial[f'normal_product_{h}_{i}'] = Q(1,100)
    return trial
