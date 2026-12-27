"""Plot the compact vertex hull and its 36-wall chamber on the same certified geodesic slice."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import gzip
import json
import sys

from flint import fmpq,fmpq_mat
from solve_compact_distance_lp import ROOT,inherited_lock


def matrix(rows):
    return fmpq_mat([[fmpq(v) for v in row] for row in rows])


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def clipped(poly,line):
    """Intersect an oriented polygon with c + a*x + b*y <= 0."""
    c,a,b=line
    vals=[c+a*x+b*y for x,y in poly]
    if max(vals)<=0:return poly
    assert min(vals)<=0
    dest=[]
    for i,end in enumerate(poly):
        start=poly[i-1];s,t=vals[i-1],vals[i]
        if (s<0<t) or (t<0<s):
            u=s/(s-t)
            dest.append((start[0]+u*(end[0]-start[0]),start[1]+u*(end[1]-start[1])))
        if t<=0:dest.append(end)
    assert len(dest)>=3
    return dest


def main():
    inherited_lock()
    sys.set_int_max_str_digits(500000)
    ap=ArgumentParser(description=__doc__)
    for n in ("caps","section","hull","plot","out"):ap.add_argument("--"+n,required=True,type=Path)
    args=ap.parse_args()
    caps,section,hull,plot,out=[(ROOT/getattr(args,k)).resolve() for k in ("caps","section","hull","plot","out")]
    if not __debug__ or plot.exists() or out.exists() or plot.suffix!=".png" or not all(
            p.is_relative_to(ROOT/"results") for p in (out,plot)):
        raise ValueError("Fresh PNG and receipt in results/ required")
    load=lambda p:json.loads(p.read_bytes())
    hrec=load(hull);cap=load(caps);original=load(section)
    caphash=digest(caps)
    assert hrec["status"]=="EXACT_COMPACT_20_VERTEX_KLEIN_HULL" and hrec["caps_sha256"]==caphash
    assert hrec["compact"] and hrec["all_20_vertices_extreme"] and hrec["finite_vertices"]==20
    assert original["walls"]==36 and original["source_sha256"][caps.relative_to(ROOT).as_posix()]==caphash
    assert digest(ROOT/original["plot"])==original["figure_sha256"]
    mesh=(ROOT/hrec["shape_file"]).resolve()
    assert mesh.is_relative_to(ROOT/"results") and digest(mesh)==hrec["shape_sha256"]
    with gzip.open(mesh,"rt") as f:shape=json.load(f)
    G=matrix(shape["metric"])
    assert G==matrix(cap["metric"])
    ch=cap["chamber"];walls=matrix(ch["outward_normals"]);V=matrix(shape["klein_lifts"])
    ends=[next(v["ray"] for v in ch["finite_vertices"] if v["walls"]==list(range(k,k+9))) for k in (0,9)]
    neighbors=ch["marked_edge_new_vertices"]
    assert V==matrix([ends[0],*neighbors[:9],ends[1],*neighbors[9:]])
    assert all(V[i,0]==1 for i in range(20))
    VG=V*G
    assert all(y<=0 for y in (VG*walls.transpose()).entries())
    vertex_gram=VG*V.transpose()
    assert all(vertex_gram[i,i]<0 for i in range(20))
    p,q,Y=[fmpq_mat([z]) for z in (V.tolist()[0],V.tolist()[10],matrix([original["strict_rational_ideal_ray"]]).tolist()[0])]
    Y=Y*(1/Y[0,0]);assert (Y*G*Y.transpose())[0,0]==0 and max((Y*G*walls.transpose()).entries())<0
    D=q-p;T=Y-p
    # Extend the two plane coordinates to affine functions on the full hull.
    # Their ranges on the 20 genuine vertices enclose the entire planar hull.
    i,j=next((i,j) for i,j in combinations(range(1,10),2) if D[0,i]*T[0,j]!=D[0,j]*T[0,i])
    det=D[0,i]*T[0,j]-D[0,j]*T[0,i]
    aa=[];bb=[]
    for k in range(20):
        x,y=V[k,i]-p[0,i],V[k,j]-p[0,j]
        aa.append((x*T[0,j]-y*T[0,i])/det);bb.append((D[0,i]*y-D[0,j]*x)/det)
    lo,hi=min(aa)-1,max(aa)+1;bot,top=min(bb)-1,max(bb)+1
    poly=[(lo,bot),(hi,bot),(hi,top),(lo,top)]
    PG=fmpq_mat(p.tolist()+D.tolist()+T.tolist())*G
    facets=shape["facets"];assert len(facets)==hrec["processed_facets"]==hrec["discovered_facets"]
    lines=[]
    for face in facets:
        n=matrix([face["primitive_outward_minkowski_normal"]]).transpose()
        evaluations=(VG*n).entries()
        assert max(evaluations)==0 and {j for j,y in enumerate(evaluations) if y==0}==set(face["vertices"])
        line=(PG*n).entries()
        lines.append(line);poly=clipped(poly,line)
    # Exact incidence proves these are the closed boundary segments; the
    # artificial bounding rectangle was chosen strictly outside the hull.
    def value(line,z):return line[0]+line[1]*z[0]+line[2]*z[1]
    for i,z in enumerate(poly):
        assert lo<z[0]<hi and bot<z[1]<top and all(value(l,z)<=0 for l in lines)
        assert any((l[1] or l[2]) and value(l,z)==value(l,poly[i-1])==0 for l in lines)
    assert sum((u[0]*v[1]-u[1]*v[0] for u,v in zip(poly,poly[1:]+poly[:1])),fmpq(0))>0
    assert all(value(l,z)<=0 for z in ((0,0),(1,0)) for l in lines)
    assert any(value(l,(0,1))>0 for l in lines)
    pts=[p+x*D+y*T for x,y in poly]
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    import mpmath as mp
    import numpy as np
    mp.mp.dps=80
    def real(z):return mp.mpf(int(z.numerator))/int(z.denominator)
    def vect(M):return mp.matrix([real(x) for x in M.entries()])
    metric=mp.matrix([[real(z) for z in row] for row in G.tolist()])
    dot=lambda x,y:(x.T*metric*y)[0]
    def norm(v):return v/mp.sqrt(-dot(v,v))
    P,Q=norm(vect(p)),norm(vect(q));S=-dot(P,Q)
    o=(P+Q)/mp.sqrt(2*(1+S));m=(Q-P)/mp.sqrt(2*(S-1));u0=vect(Y)
    w=u0+dot(u0,o)*o-dot(u0,m)*m;w/=mp.sqrt(dot(w,w))
    tstar=float(mp.atanh(dot(u0,m)/(-dot(u0,o))))
    assert abs(tstar-original["ideal_axis_t"])<1.e-10
    tp,tq=original["endpoints_axis_t"];(xmin,xmax),(ymin,ymax)=original["coordinate_window"]
    def chart(v):return [float(-dot(o,v)),float(dot(m,v)),float(dot(w,v))]
    # Affine chords in the Klein model are hyperbolic geodesic segments.
    # Their unit-normalized points have chart entries (cosh(u)cosh(t),
    # cosh(u)sinh(t),sinh(u)). Interpolate at constant hyperbolic arclength.
    pv=[norm(vect(k)) for k in pts];ht=[];hu=[]
    for a,b in zip(pv,pv[1:]+pv[:1]):
        le=float(mp.acosh(max(mp.mpf(1),-dot(a,b))))
        if le<1.e-13:continue
        alpha=np.linspace(0,1,max(18,int(le*50)))
        c0=np.sinh((1-alpha)*le)/np.sinh(le);c1=np.sinh(alpha*le)/np.sinh(le)
        abc=np.asarray(chart(a))[:,None]*c0+np.asarray(chart(b))[:,None]*c1
        ht.extend(np.arctanh(abc[1]/abc[0]));hu.extend(np.arcsinh(abc[2]))
    assert len(ht)>=3
    # Use exactly the window chosen for the first section picture unless
    # the compact polygon extends beyond it.
    xmin=min(xmin,min(ht)-.15);xmax=max(xmax,max(ht)+.15)
    ymin=min(ymin,min(hu)-.15);ymax=max(ymax,max(hu)+.15)
    t=np.unique(np.r_[np.linspace(xmin,xmax,4500),tp,tq,tstar])
    lower=np.full(len(t),-1.);upper=np.full(len(t),1.);active=np.ones(len(t),dtype=bool)
    for row in walls.tolist():
        v=vect(fmpq_mat([row]));coef=[dot(o,v),dot(m,v),dot(w,v)]
        a,b,c=[float(z/max(map(abs,coef))) for z in coef]
        z=a*np.cosh(t)+b*np.sinh(t)
        if abs(c)<1.e-14:active&=z<=1.e-12
        elif c>0:upper=np.minimum(upper,-z/c)
        else:lower=np.maximum(lower,-z/c)
    l,u=np.tanh(ymin),np.tanh(ymax)
    active&=(lower<=upper+1.e-12)&(lower<=u)&(upper>=l)
    low=np.arctanh(np.clip(lower,l,u));up=np.arctanh(np.clip(upper,l,u))
    fig,ax=plt.subplots(figsize=(10.8,5.6))
    fig.subplots_adjust(left=.09,right=.98,top=.82,bottom=.17)
    fig.patch.set_facecolor("#faf9f5");ax.set_facecolor("#faf9f5")
    ocean="#336d73";apricot="#e1a45b";brown="#854524"
    ax.fill_between(t,low,up,where=active,color="#c7e0de",lw=0)
    for y,source in ((low,lower),(up,upper)):
        ax.plot(t,np.where(active&(source>l+1.e-9)&(source<u-1.e-9),y,np.nan),color=ocean,lw=1.6)
    ax.fill(ht,hu,color=apricot,alpha=.82,edgecolor=brown,linewidth=1.5,zorder=3)
    ax.plot([tp,tq],[0,0],color="#423d37",lw=.9,ls=(0,(4,4)),zorder=4)
    for x,name,align in ((tp,"p","right"),(tq,"q","left")):
        ax.scatter(x,0,s=32,color="#372e29",edgecolor="white",linewidth=.6,zorder=5)
        ax.annotate(name,(x,0),xytext=(-6 if align=="right" else 6,-12),textcoords="offset points",
                    fontsize=12,ha=align,fontstyle="italic")
    ax.annotate("chamber escapes to infinity",xy=(tstar,ymax*.97),xytext=(tstar,ymax*.58),
                arrowprops=dict(arrowstyle="-|>",color=ocean,lw=1.4),fontsize=10,color="#204d51",ha="center")
    ax.set(xlim=(xmin,xmax),ylim=(ymin,ymax),xlabel="Distance along the marked geodesic  t",
           ylabel="Signed perpendicular distance  u")
    ax.set_axisbelow(True);ax.grid(color="#e0dfd9",lw=.65)
    for spine in ax.spines.values():spine.set_color("#9b9b92")
    ax.legend(handles=[Patch(facecolor="#c7e0de",edgecolor=ocean,label="36-wall Coxeter chamber"),
                       Patch(facecolor=apricot,edgecolor=brown,label="Compact hull of 20 vertices")],
              loc="lower right",fontsize=9,framealpha=.95)
    fig.text(.09,.935,"The chamber and its compact vertex hull",fontsize=19,weight="bold",color="#273b38")
    fig.text(.09,.866,f"One geodesic plane in hyperbolic 9-space     ·     d(p, q) = {float(mp.acosh(S)):.3f}     ·     curvature −1",
             fontsize=10,color="#48534c")
    fig.text(.09,.038,"The orange boundary is the full hull section. The plotting window clips the unbounded chamber.",
             color="#515a52",fontsize=9)
    fig.savefig(plot,dpi=220,facecolor=fig.get_facecolor());plt.close(fig)
    sources=[caps,section,hull,mesh,Path(__file__).resolve()]
    rec=dict(plot=plot.relative_to(ROOT).as_posix(),plot_sha256=digest(plot),chamber_walls=36,
             verified_hull_vertices=20,verified_supporting_facets=len(facets),section_vertices=len(poly),
             exact_section_in_klein_plane=[[str(x),str(y)] for x,y in poly],
             plane_basis="p + x(q-p) + y(Y-p), where p, q and the strict ideal ray Y all have time coordinate one",
             strict_ideal_ray=[str(v) for v in Y.entries()],coordinate_window=[[xmin,xmax],[ymin,ymax]],
             source_sha256={p.relative_to(ROOT).as_posix():digest(p) for p in sources})
    out.write_text(json.dumps(rec,indent=2)+"\n")
    print("Verified 20 hull vertices,",len(facets),"mesh facets,",len(poly),"planar vertices:",plot,flush=True)


if __name__=="__main__":main()
