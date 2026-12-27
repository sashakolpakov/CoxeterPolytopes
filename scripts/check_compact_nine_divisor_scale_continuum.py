"""Allow all positive real scales and every Coxeter order on the archived divisor rays."""
from argparse import ArgumentParser
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import combinations_with_replacement, product
import json
from pathlib import Path

from flint import arb, ctx
import numpy as np
from scipy.optimize import minimize

from check_compact_nine_divisor_cap_cover import Q, bilinear, inverse, dot, orders, primitive, scalar
from solve_compact_distance_lp import ROOT, inherited_lock


def angular_intervals(mmax):
    # Rational enclosures of the squared cosines; the last interval extends
    # to infinity and includes every higher finite order and every dotted value.
    ranges = []
    den = 2**42
    for m in range(3, mmax+1):
        if m in orders:
            ranges.append((orders[m], orders[m]))
        else:
            cosine = (arb.pi()/m).cos()
            y = cosine*cosine*den
            approx = int(float(y))
            assert arb(approx-2) < y and y < arb(approx+2)
            ranges.append((Q(Fraction(approx-2, den)), Q(Fraction(approx+2, den))))
    assert all((b-c).sign()<0 for (_,b),(c,_) in zip(ranges,ranges[1:]))
    ranges[-1] = ranges[-1][0], None
    return ranges


def lower_scale(contact, ranges):
    # Invert the lower edge of each forbidden gap. A strictly positive
    # update discards an interval containing no compatible scale.
    A = Q(0)
    index = [0]*len(contact)
    steps = 0
    while True:
        old = A
        for i,(offset,slope) in enumerate(contact):
            v = offset+slope*A
            j = index[i]
            while ranges[j][1] is not None and (v-ranges[j][1]).sign()>0:
                j += 1
            index[i] = j
            lo = ranges[j][0]
            if (v-lo).sign()<0:
                A = (lo-offset)/slope
                steps += 1
        if A == old:
            return A, steps
        assert steps <= len(contact)*(len(ranges)+1)


def optimized(K, ps, hs, ratios, rays, saved):
    p = np.array(ps,dtype=float)
    h = np.array(hs,dtype=float)
    v = np.array(rays,dtype=float)
    k = np.array([[scalar(x) for x in row] for row in K])
    s = np.array([scalar(r) for r in ratios])
    norm = (h*h).sum(axis=1)
    pk = p@k
    vt = h@v.T

    def values(w):
        q,u = w[:3], w[3:10]@v
        qk = k@q
        U,Q0 = u@u, q@qk
        if min(U,Q0)<1.e-14:
            return np.full(len(s),-10.), np.zeros((len(s),11))
        H,D = h@u, pk@q
        left = H*H/U
        right = s*D*D/Q0
        grad_q = (2*s*D/Q0)[:,None]*pk-(2*right/Q0)[:,None]*qk
        grad_u = (2*H/U)[:,None]*vt-(2*left/U)[:,None]*(v@u)
        return (right-left)/norm-w[10], np.column_stack((grad_q/norm[:,None],-grad_u/norm[:,None],-np.ones(len(s))))

    q,u=map(np.array,saved)
    co=np.maximum(0,np.linalg.solve(v.T,u))
    x0=np.r_[q/q.sum(),co/co.sum()]
    rng=np.random.default_rng(7582)
    starts=[x0,np.r_[np.ones(3)/3,np.ones(7)/7]]
    starts.extend(np.r_[rng.dirichlet(np.ones(3)),rng.dirichlet(np.ones(7))] for _ in range(10))
    eq=np.array([[1.]*3+[0.]*8,[0.]*3+[1.]*7+[0.]])
    objgrad=np.r_[np.zeros(10),-1.]
    for start in starts:
        z=np.r_[start,0.]
        opt=minimize(lambda w:-w[10],z,jac=lambda w:objgrad,bounds=[(0.,1.)]*10+[(-10.,10.)],
                     constraints=[dict(type="eq",fun=lambda w:eq@w-1,jac=lambda w:eq),
                                  dict(type="ineq",fun=lambda w:values(w)[0],jac=lambda w:values(w)[1])],
                     method="SLSQP",options={"maxiter":110,"ftol":1.e-10})
        weights=np.maximum(0,np.rint(1.e6*opt.x[:10])).astype(np.int64)
        if sum(weights[:3]) and sum(weights[3:]):
            q=primitive(tuple(map(int,weights[:3])))
            u=primitive(tuple(map(int,weights[3:]@np.array(rays))))
            yield q,u


def main():
    inherited_lock()
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--out",required=True,type=Path)
    out=(ROOT/parser.parse_args().out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Require a fresh results path")
    ctx.prec=160
    pool=ROOT/"results/compact_nine_divisor_cap_cover_20261226.json"
    archive=ROOT/"results/compact_nine_divisor_library_20261226.json"
    data,old=[json.loads(f.read_bytes()) for f in (pool,archive)]
    assert sha256(pool.read_bytes()).hexdigest()==old["source_sha256"][str(pool.relative_to(ROOT))]
    saved=tuple(map(tuple,(old["common_null"]["q"],old["common_null"]["u"])))
    half,diag=Q(Fraction(-1,2)),Q(0,Fraction(-1,2))
    K=[[-x for x in r] for r in inverse([[Q(1),half,half],[half,Q(1),diag],[half,diag,Q(1)]],Q)]
    @lru_cache(None)
    def k(p,q):
        return bilinear(p,K,q)
    rays=list(map(tuple,data["D7_rays"]))
    hs=sorted(set(rays)|{primitive(tuple(x+y for x,y in zip(a,b))) for a,b in combinations_with_replacement(rays,2)})
    ps=sorted({primitive(p) for p in product(range(3),repeat=3) if any(p)})
    pairs=list(product(ps,hs))
    assert len(pairs)==old["minimal_scales"]==532
    def slopes(p,h):
        values=[(Q(0),Q(i*i)) for i in sorted(set(p)-{0})]
        gaps=set(h[i]-h[i+1] for i in range(6))|{h[-2]+h[-1]}
        for d in sorted(gaps-{0}):
            b=Q(Fraction(d*d,2*dot(h,h)))
            values.append((b,k(p,p)*b))
        assert all(a.sign()>=0 and s.sign()>0 for a,s in values)
        return values
    contacts=[slopes(p,h) for p,h in pairs]
    rec=dict(status="NO_CERTIFIED_COMMON_RAY_IN_BOUNDED_SEARCH",direction_pairs=len(pairs),passes=[])
    for max_label in (3,16,64):
        ranges=angular_intervals(max_label)
        results=[lower_scale(c,ranges) for c in contacts]
        ratios=[A*dot(h,h)/(1+A*k(p,p)) for ((p,h),(A,_)) in zip(pairs,results)]
        counts=0
        def certify(q,u):
            nonlocal counts
            assert min(q)>=0 and all(x>=y for x,y in zip(u,u[1:])) and u[-2]>=abs(u[-1])
            assert k(q,q).sign()>0 and dot(u,u)>0
            margins=[]
            for (p,h),r in zip(pairs,ratios):
                assert k(p,q).sign()>0 and dot(h,u)>=0
                margins.append((r*k(p,q)*k(p,q)/k(q,q)-Q(Fraction(dot(h,u)**2,dot(u,u))))/dot(h,h))
            counts+=1
            idx=0
            for j in range(1,len(margins)):
                if (margins[j]-margins[idx]).sign()<0:
                    idx=j
            return idx,margins[idx]
        idx,marg=certify(*saved)
        trial=dict(order_partition_end=max_label,stored_witness_minimum=marg.encoded(),max_updates=max(s for a,s in results))
        rec["passes"].append(trial)
        witness=saved
        if marg.sign()<0 and max_label!=3:
            for witness in optimized(K,[p for p,h in pairs],[h for p,h in pairs],ratios,rays,saved):
                idx,marg=certify(*witness)
                if marg.sign()>=0:
                    break
        trial["exact_witness_tests"]=counts
        if marg.sign()>=0:
            rec.update(status="ALL_REAL_SCALES_AND_ALL_ORDERS_KEEP_COMMON_NULL_RAY",q=witness[0],u=witness[1],
                       minimum_normalized_squared_margin=marg.encoded(),tightest_direction=pairs[idx],
                       directions=[dict(p=p,h=h,necessary_A_lower=A.encoded()) for (p,h),(A,_) in zip(pairs,results)])
            break
    files=[pool,archive,Path(__file__).resolve(),Path(__file__).with_name("check_compact_nine_divisor_cap_cover.py").resolve(),
           Path(__file__).with_name("check_arithmetic_dn_opposed_fork_models_20261019.py").resolve()]
    rec["source_sha256"]={f.relative_to(ROOT).as_posix():sha256(f.read_bytes()).hexdigest() for f in files}
    out.write_text(json.dumps(rec,indent=2)+"\n")
    print(rec["status"],rec.get("q"),rec.get("u"),rec["passes"],flush=True)


if __name__=="__main__":
    main()
