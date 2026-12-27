"""Search reoriented E8+A1 corners for simultaneous second edges and verify actual witnesses."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path
import sys

from flint import ctx
import numpy as np
from scipy.optimize import minimize

from build_compact_radial_reflected_corners import digest
from check_compact_orthogonal_stars import check_family
from construct_compact_second_edge_caps import candidates
from solve_compact_distance_lp import ROOT, inherited_lock


def main():
    inherited_lock()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation.compact_diameter_pair import metric
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    out=(ROOT/parser.parse_args().out).resolve()
    if not __debug__ or out.parent!=ROOT/"results" or out.exists():
        raise ValueError("Use a fresh result name")
    ctx.prec=256
    source=ROOT/"results/compact_nine_diameter_cap_stars_20261226.json"
    old=json.loads(source.read_bytes())["endpoint_types"]["E8:1"]["pure_closer_shape"]
    G=np.array(metric("E8:1"),dtype=float)
    inv=np.linalg.inv(G)
    ds=np.sqrt(inv.diagonal())
    K=inv/np.outer(ds,ds)
    U=np.linalg.cholesky(K)
    N=-np.linalg.inv(U).T/ds[:,None]
    I,J=np.array([(i,j) for i in range(9) for j in range(9) if i!=j]).T
    Y=(U[J]-K[I,J,None]*U[I])/np.sqrt(1-K[I,J]**2)[:,None]
    oldpairs=np.triu_indices(9,1)
    keep_old=np.ones((72,18),dtype=bool)
    for row,(i,j) in enumerate(zip(I,J,strict=True)):
        keep_old[row,:9]=False
        keep_old[row,i]=keep_old[row,j]=True
        keep_old[row,9+i]=False
    pairs=np.triu_indices(72,1)
    oldt=np.array([float(Q(x)) for x in old["rational_tanh_lengths"]])
    oldc=np.array([float(Q(x)) for x in old["rational_edge_direction_weights_before_normalization"]])
    initial=np.r_[np.arccos(oldt),oldc]
    bounds=[(.035,1.53)]*9+[(.006,.75)]*9
    rng=np.random.default_rng(30961)

    def margins(z):
        t=np.cos(z[:9]); h=np.sin(z[:9])
        axial=z[9:]@U
        axial=axial/np.linalg.norm(axial)
        proj=U@axial
        alpha=(1-t[I]*proj[I])/h[I]
        beta=Y@axial
        disc=np.maximum(1+beta*beta-alpha*alpha,.000001)
        q=np.clip((beta+alpha*np.sqrt(disc))/np.maximum(alpha*alpha-beta*beta,1e-10),.01,1000)*.999
        c=np.sqrt(1+q*q)
        P=t[I,None]*U[I]/h[I,None]
        A=q/h[I]
        B=q[:,None]*P+c[:,None]*Y
        size=np.sqrt(1+A*A)
        vn=np.vstack([N,U/h[:,None]])
        va=np.r_[np.zeros(9),t/h]
        nn=np.sqrt(1+va*va)
        newold=(A[:,None]*va-B@vn.T-1)/(size[:,None]*nn)
        newnew=(np.outer(A,A)-B@B.T-1)/np.outer(size,size)
        oldold=(np.outer(t,t)-K-np.outer(h,h))[oldpairs]
        # Include all strict conditions of the old star, the one-step ball,
        # and the sign of each new cap seen from the reference direction.
        prior=np.r_[oldold,t-proj,1-(1-t*proj)/h,1-h*ds]
        return prior,newold,newnew

    def score(z,worst):
        prior,oldm,newm=margins(z)
        # Use raw angular margins in the visual sphere. All needed signs
        # must be positive. Work more heavily on the worst constraints.
        if worst:
            per=np.maximum(np.max(np.where(keep_old,.0002-oldm,-1e6),axis=1),
                           np.max(np.where(np.eye(72,dtype=bool),-1e6,.0002-newm),axis=1))
            return np.sum(np.maximum(per,0)**2)+100*np.sum(np.maximum(.001-prior,0)**2)
        return (100*np.sum(np.maximum(.001-prior,0)**2)+
                np.sum(np.maximum(.0002-oldm[keep_old],0)**2)+
                np.sum(np.maximum(.0002-newm[pairs],0)**2))

    start=[initial]
    for k in range(2):
        z=initial.copy()
        z[:9]*=rng.uniform(.85,1.08,9)
        z[9:]*=rng.uniform(.6,1.5,9)
        start.append(np.clip(z,[b[0] for b in bounds],[b[1] for b in bounds]))
    fits=[]
    for j,z in enumerate(start):
        for mode in (False,True):
            res=minimize(score,z,args=(mode,),method="L-BFGS-B",bounds=bounds,
                         options=dict(maxiter=260,ftol=1e-12,maxls=36))
            z=res.x
            prior,oldm,newm=margins(z)
            fits.append((z.copy(),j,mode))
            print("proposal",j,mode,float(res.fun),float(prior.min()),flush=True)
    baseline=ROOT/"results/compact_second_edge_caps_20261226.json"
    base=json.loads(baseline.read_bytes())["cases"]["E8:1"]["inside_midpoint_ball"]
    best_count=base["simultaneous"]
    best=None
    trials=[]
    for z,j,mode in fits:
        proposal=old.copy()
        proposal["rational_tanh_lengths"]=[str(Q(round(x*10**11),10**11)) for x in np.cos(z[:9])]
        proposal["rational_edge_direction_weights_before_normalization"]=[str(Q(round(x*10**11),10**11)) for x in z[9:]]
        try:
            first=check_family("E8:1",proposal,metric)
        except AssertionError:
            trials.append(dict(start=j,mode=mode,first_star_verified=False))
            continue
        run=candidates("E8:1",proposal,metric)["inside_midpoint_ball"]
        trials.append(dict(start=j,mode=mode,first_star_verified=True,simultaneous=run["simultaneous"],
                           individual=run["individual_options"]))
        if run["simultaneous"]>best_count:
            best_count=run["simultaneous"]
            best=dict(rational_tanh_lengths=proposal["rational_tanh_lengths"],
                      rational_edge_direction_weights_before_normalization=proposal["rational_edge_direction_weights_before_normalization"],
                      first_star=first,second_caps=run)
    print("best verified",best_count,"trials",trials,flush=True)
    paths=[Path(__file__),source,baseline,ROOT/"scripts/construct_compact_second_edge_caps.py",ROOT/"scripts/check_compact_orthogonal_stars.py"]
    out.write_text(json.dumps(dict(sources={p.name:digest(p) for p in paths},best_verified=best_count,
                                   improved_construction=best,trials=trials),indent=2)+"\n")


if __name__=="__main__":
    main()
