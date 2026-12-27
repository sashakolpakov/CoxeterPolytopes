"""An asymmetric angle comparison at the two released directions."""
from functools import lru_cache
from math import isqrt
from compact_wall import S


def low_root(a,b):
    return isqrt((S**2*a)//b)


@lru_cache(None)
def sector(K,L,sides,tip=0,extra=0,light_num=0,light_den=1,budget=S,N=64):
    """Integer lower bound on X_i+X_j. The two p-angles need not agree.

    K,L enclose the cosine at p. The smaller split angle has tangent
    u times the tangent of the half-angle at p, with u in [0,1].
    """
    assert 0<=K<=L<S and 0<=tip<S and sides>=4 and N>=2
    zlo = low_root(S-L,S+L)
    zhi = low_root(S-K,S+K)+1
    last = low_root(S+tip,S-tip)
    additional = [last]*2+[S]*(2*(sides-4))
    if extra:
        additional.append(extra)
    best = 2*S
    for j in range(1,N+1):
        lo1 = zlo*j//N
        hi1 = (zhi*j+N-1)//N
        lo2 = zlo*(S*N+(N-j)*L)//(S*j+(N-j)*L)
        hi2 = -((-zhi*(S*N+(N-j)*K))//(S*j+(N-j)*K))
        factors = [S**2//hi1]*2+[lo1]+[S**2//hi2]*2+[lo2]+additional
        def too_large(z):
            # Each factor contributes an angle in [0,pi/2). Seeing
            # a negative imaginary part and then a positive one proves
            # that the total strictly exceeds 2*pi.
            real,imag = 1,0
            crossed = False
            for a in factors:
                real,imag = real*S*S-z*a*imag,imag*S*S+z*a*real
                if imag<0:
                    crossed = True
                elif crossed and imag>0:
                    return True
            return False
        a,b = 0,S
        if too_large(b):
            while b-a>1024:
                z = (a+b)//2
                if too_large(z):
                    b = z
                else:
                    a = z
        # In the light half, P - (j/N) X_j^2 is at most half
        # the component cap. The smaller angle has the larger cosine.
        u = j-1
        P = S*S-b*b
        if P>=budget*S:
            continue
        if light_num:
            t = (S*N)**2+(u*zlo)**2
            c = light_den*t-light_num*(S*N)**2
            if 2*P*c>=S*budget*light_den*t:
                continue
        # The sum of cosines increases on [0,1] and with K.
        num = (S*S-b*b)*((S+K)*N+(S-K)*u)**2*(S+K)
        den = S*S*((S+K)*N*N+(S-K)*u*u)
        best = min(best,isqrt(num//den))
    return best
