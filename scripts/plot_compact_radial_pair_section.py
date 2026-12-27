"""Plot a genuine geodesic two-plane through the recorded D9 endpoints and a strict ideal direction."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
from random import Random
import sys

from build_compact_radial_pair_chamber import sign_quadratic
from solve_compact_distance_lp import ROOT,inherited_lock


def rational_null(metric,walls,forms,seed):
    """Construct a rational strict ideal ray using a rational parametrization of the unit sphere."""
    A=[row[1:] for row in metric[1:]]
    n=len(A)
    primal=[Q(int(i==0)) for i in range(n)]
    def dot(u,v):
        return sum(x*y for x,y in zip(u,v))
    covectors=[[dot(row,w) for row in metric] for w in walls]
    def strict(z):
        return z[0]>0 and dot(z,[dot(row,z) for row in metric])==0 and all(dot(z,a)<0 for a in covectors)
    if seed is not None and strict(seed):
        return seed
    rng=Random(730291)
    candidates=[[1]*n]+[[1+int(i==k)*4 for i in range(n)] for k in range(n)]
    candidates += [[rng.randint(1,31) for _ in range(n)] for _ in range(150)]
    y0=forms["numerator"][1:]
    structured=[(list(map(Q,y0)),Q(forms["squared_denominator"]))]
    # For a spatial direction y, the ideal point is (1,y/sqrt(y^t A y)).
    # First test the broad middle of the left cone, then its archived witness.
    from check_arithmetic_dn_opposed_fork_models_20261019 import inverse
    C=inverse(A,Q)
    for coeff in candidates:
        y=[-dot(row,coeff) for row in C]
        structured.append((y,-dot(y,coeff)))
    for y,ss in structured[1:]+structured[:1]:
        if not all(sign_quadratic(a[0],dot(a[1:],y),ss)<0 for a in covectors):continue
        for precision in (12,24,48,96,192,384):
            scale=1<<precision
            rat=Q(isqrt((ss.numerator*scale*scale)//ss.denominator),scale)
            w=[a-rat*b for a,b in zip(y,primal)]
            aw=[dot(row,w) for row in A]
            ww=dot(w,aw)
            if not ww:continue
            u=[a-2*aw[0]*b/ww for a,b in zip(primal,w)]
            z=[Q(1)]+u
            if strict(z):return z
    raise ValueError("No strict ideal ray found for this set of mirrors")


def main():
    inherited_lock()
    sys.set_int_max_str_digits(250000)
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--core",type=Path,required=True);ap.add_argument("--extension",type=Path)
    ap.add_argument("--plot",type=Path,required=True);ap.add_argument("--out",type=Path,required=True)
    args=ap.parse_args()
    core,plot,out=[(ROOT/x).resolve() for x in (args.core,args.plot,args.out)]
    if not __debug__ or out.exists() or plot.exists() or plot.suffix!=".png" or not all(
            p.is_relative_to(ROOT/"results") for p in (plot,out)):
        raise ValueError("Use a fresh PNG and receipt in results/")
    src=json.loads(core.read_bytes())
    assert src["status"]=="EXACT_NONCOMPACT_H9_COXETER_CHAMBER_WITH_TWO_D9_VERTICES"
    matrix=lambda z:[list(map(Q,row)) for row in z]
    metric=matrix(src["metric"]);walls=matrix(src["outward_unit_normals"]);p,q=matrix(src["endpoints"])
    sources=[core,Path(__file__).resolve(),Path(__file__).with_name("build_compact_radial_pair_chamber.py").resolve()]
    seed=None
    if args.extension:
        ext=(ROOT/args.extension).resolve();sources.append(ext);record=json.loads(ext.read_bytes())
        if "metric" in record:assert matrix(record["metric"])==metric
        chamber=record["chamber"];more=matrix(chamber["outward_normals"])
        assert len(more)>=len(walls)
        for old,new in zip(walls,more):
            i=next(j for j,v in enumerate(old) if v);scale=new[i]/old[i]
            assert scale>0 and all(b==scale*a for a,b in zip(old,new))
        walls=more
        z=chamber.get("strict_ideal_ray")
        if isinstance(z,list) and len(z)==10:seed=list(map(Q,z))
    n=len(walls)
    def dot(a,b):return sum(x*y for x,y in zip(a,b))
    dual=[[dot(row,w) for row in metric] for w in walls]
    assert all(dot(p,a)<=0 and dot(q,a)<=0 and dot(p,a)+dot(q,a)<0 for a in dual)
    ideal=rational_null(metric,walls,src["strict_ideal_ray"],seed)
    assert all(dot(ideal,a)<0 for a in dual)
    assert dot(ideal,[dot(row,ideal) for row in metric])==0
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    import mpmath as mp
    import numpy as np
    mp.mp.dps=75
    def number(a):return mp.mpf(a.numerator)/a.denominator
    def vector(a):return mp.matrix([number(v) for v in a])
    mg=mp.matrix([[number(v) for v in row] for row in metric])
    mdot=lambda v,w:(v.T*mg*w)[0]
    P,V,Y=map(vector,(p,q,ideal))
    cosh=-mdot(P,V)
    o=(P+V)/mp.sqrt(2*(cosh+1));m=(V-P)/mp.sqrt(2*(cosh-1))
    alpha=-mdot(Y,o);beta=mdot(Y,m)
    tstar=float(mp.atanh(beta/alpha))
    transverse=Y-alpha*o-beta*m
    v=transverse/mp.sqrt(mdot(transverse,transverse))
    assert max(abs(mdot(o,m)),abs(mdot(v,m)),abs(mdot(v,o)),abs(mdot(v,v)-1))<mp.mpf("1e-54")
    L=float(mp.acosh(cosh));tp,tq=-L/2,L/2
    coeff=[]
    for w0 in walls:
        w=vector(w0);co=[mdot(o,w),mdot(m,w),mdot(v,w)]
        scale=max(map(abs,co))
        assert scale>0
        coeff.append([float(x/scale) for x in co])
    # At fixed t, each halfspace is a linear condition on tanh(u).
    scale_u=3.5
    while scale_u<16 and any(a*np.cosh(tstar)+b*np.sinh(tstar)+c*np.tanh(scale_u*.88)>1e-12 for a,b,c in coeff):
        scale_u+=.75
    assert all(a*np.cosh(tstar)+b*np.sinh(tstar)+c*np.tanh(scale_u*.88)<=1e-10 for a,b,c in coeff)
    xmin=min(tp,tstar)-.65;xmax=max(tq,tstar)+.65
    t=np.unique(np.r_[np.linspace(xmin,xmax,4800),tp,tq,tstar])
    lo=np.full(t.shape,-1.0);hi=np.full(t.shape,1.0);lio=np.full(t.shape,-1);hio=np.full(t.shape,-1)
    valid=np.ones(t.shape,dtype=bool)
    for i,(a,b,c) in enumerate(coeff):
        f=a*np.cosh(t)+b*np.sinh(t)
        if abs(c)<1.e-14:
            valid&=f<=1.e-12;continue
        z=-f/c
        if c>0:
            ix=z<hi;hi[ix]=z[ix];hio[ix]=i
        else:
            ix=z>lo;lo[ix]=z[ix];lio[ix]=i
    bound=np.tanh(scale_u)
    valid&=(lo<=hi+1e-12)&(lo<=bound)&(hi>=-bound)
    ul=np.arctanh(np.clip(lo,-bound,bound));uh=np.arctanh(np.clip(hi,-bound,bound))
    fig,ax=plt.subplots(figsize=(10.5,5.2))
    fig.subplots_adjust(left=.09,right=.98,top=.84,bottom=.2)
    fig.patch.set_facecolor("#fbfaf7");ax.set_facecolor("#fbfaf7")
    ax.fill_between(t,ul,uh,where=valid,color="#ceddd5",alpha=.95,zorder=2,lw=0)
    colors=["#276b75","#a24631","#775b93"]
    for j in range(n):
        for height,orig,index in ((ul,lo,lio),(uh,hi,hio)):
            line=np.where(valid&(index==j)&(abs(orig)<bound-1e-9),height,np.nan)
            ax.plot(t,line,color=colors[0 if j<9 else 1 if j<18 else 2],lw=1.55,zorder=4)
    ax.plot([tp,tq],[0,0],color="#35413d",lw=1,ls=(0,(4,4)),zorder=3)
    for loc,letter,color,off in ((tp,"p",colors[0],-8),(tq,"q",colors[1],8)):
        ax.scatter([loc],[0],s=34,c=color,edgecolors="white",linewidths=.8,zorder=5)
        ax.annotate(letter,(loc,0),xytext=(off,-15),textcoords="offset points",fontsize=12,
                    fontstyle="italic",ha="center",color=color)
    ax.annotate("ideal escape",xy=(tstar,scale_u*.965),xytext=(tstar,scale_u*.56),
                arrowprops=dict(arrowstyle="-|>",lw=1.3,color="#1c4f3b"),color="#1c4f3b",
                fontsize=10,ha="center",xycoords="data",zorder=6)
    ax.set(xlim=(xmin,xmax),ylim=(-scale_u,scale_u),xlabel="Distance along the marked geodesic  t",
           ylabel="Signed perpendicular distance  u")
    ax.grid(color="#deded8",linewidth=.65,zorder=0)
    for spine in ax.spines.values():spine.set_color("#95948d")
    ax.tick_params(colors="#414943",labelsize=9)
    fig.text(.09,.94,f"Geodesic slice of the {n}-wall chamber",fontsize=18,weight="bold",color="#22382f")
    fig.text(.09,.88,f"Fermi coordinates in curvature −1     ·     d(p, q) = arcosh({float(cosh):,.0f}) = {L:.3f}",
             fontsize=10,color="#48544c")
    handles=[Line2D([0],[0],color=colors[0],lw=2,label="p-frame walls"),
             Line2D([0],[0],color=colors[1],lw=2,label="q-frame walls")]
    if n>18:handles.append(Line2D([0],[0],color=colors[2],lw=2,label="added walls"))
    ax.legend(handles=handles,loc="upper right",fontsize=8,framealpha=.9)
    fig.text(.09,.045,"Shading shows the intersection with this plane. The display window clips unbounded parts.",
             color="#505952",fontsize=9)
    fig.savefig(plot,dpi=220,facecolor=fig.get_facecolor());plt.close(fig)
    rec=dict(walls=n,core=core.relative_to(ROOT).as_posix(),plot=plot.relative_to(ROOT).as_posix(),
             endpoints_axis_t=[tp,tq],coordinate_window=[[xmin,xmax],[-scale_u,scale_u]],ideal_axis_t=tstar,
             strict_rational_ideal_ray=list(map(str,ideal)),strict_ideal_constraints=n,
             figure_sha256=sha256(plot.read_bytes()).hexdigest(),
             source_sha256={p.relative_to(ROOT).as_posix():sha256(p.read_bytes()).hexdigest() for p in sources})
    out.write_text(json.dumps(rec,indent=2)+"\n")
    print("Exact ideal direction and Fermi section",n,"walls:",plot,flush=True)


if __name__=="__main__":
    main()
