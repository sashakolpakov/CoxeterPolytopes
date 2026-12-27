"""Close every marked edge of a rational two-D9 chamber and search its cap pencils for exact extra incidences."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from math import isqrt,sqrt
from pathlib import Path
import sys

from flint import fmpq,fmpq_mat
from build_compact_radial_pair_chamber import fm,rational_matrix,sign_quadratic
from solve_compact_distance_lp import ROOT,inherited_lock


def main():
    inherited_lock();sys.path.insert(0,str(ROOT));sys.set_int_max_str_digits(250000)
    from research.global_formulation import conic,compact_diameter_pair as pair,compact_nine_traces as traces
    ap=ArgumentParser(description=__doc__);ap.add_argument("--core",type=Path,required=True);ap.add_argument("--out",type=Path,required=True)
    args=ap.parse_args();src=(ROOT/args.core).resolve();out=(ROOT/args.out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):raise ValueError("Use a fresh result")
    mother=json.loads(src.read_bytes());assert mother["status"]=="EXACT_NONCOMPACT_H9_COXETER_CHAMBER_WITH_TWO_D9_VERTICES"
    metric=fm(mother["metric"]);old=[fm([v]) for v in mother["outward_unit_normals"]]
    ends=[fm([v]) for v in mother["endpoints"]];C=traces.trace_forms()[2]["D9"];AA=fm(pair.metric("D9"))
    def scalar(a,b):return (a*metric*b.transpose())[0,0]
    def qq(x):return Q(int(x.numerator),int(x.denominator))
    def fq(x):return fmpq(x.numerator,x.denominator)
    def outer(rows):return fmpq_mat([v.tolist()[0] for v in rows])
    def serialized(v):return rational_matrix(v)[0]
    frames=[outer(old[:9]),outer(old[9:])];Cq=fm(C)
    assert all(F*metric*F.transpose()==AA for F in frames)
    assert all(v<-1 for v in (frames[0]*metric*frames[1].transpose()).entries())
    tang=[]
    for side in range(2):
        mat=-Cq*frames[side]
        for row in mat.tolist():tang.append(fmpq_mat([row]))
    base=ends[0]+ends[1]
    def cap(a,s):return ends[a//9]*fq(s)+tang[a]
    def allowed(x,y):
        d=scalar(x,y)
        return d==0 or (d<0 and d*d>scalar(x,x)*scalar(y,y))
    def good_single(a,s):
        if s<=0 or s*s>=C[a%9][a%9]:return False
        v=cap(a,s)
        return all(allowed(v,w) for w in old) and all(scalar(v,p)<0 for p in ends)
    def inner_ray(ray,w):
        return sign_quadratic(scalar(ray[0],w),scalar(ray[1],w),ray[2])
    def get_ray(base0,step,n):
        assert scalar(base0,base0)==-1 and scalar(base0,step)==0 and scalar(step,step)==n
        return (base0,step,n)
    v=mother["strict_ideal_ray"]
    rays=[get_ray(fm([v["base"]]),fm([v["numerator"]]),fq(Q(v["squared_denominator"])))]
    assert all(inner_ray(rays[0],w)<0 for w in old)
    # Additional interior null points give a wider choice when a shallower
    # cap removes the first model's original ideal witness.
    for side in range(2):
        for i in range(10):
            for eps in (Q(1,2),Q(1,8),Q(1,64)):
                d=fm([[eps+int(j==i) for j in range(9)]])
                step=-d*Cq*frames[side];n=(d*Cq*d.transpose())[0,0]
                rr=get_ray(ends[side],step,n)
                if all(inner_ray(rr,w)<0 for w in old):rays.append(rr)
    def survives(rows):
        return next((i for i,rr in enumerate(rays) if all(inner_ray(rr,w)<0 for w in rows)),None)
    def near_root(z,k):
        d=1<<k;j=isqrt((z.numerator*d*d)//z.denominator)
        return Q(j-int(j*j*z.denominator==z.numerator*d*d),d)
    initial=None
    for k in (3,5,7,9,12,16,22,32,48,72,100,160):
        values=[near_root(C[i%9][i%9],k) for i in range(18)]
        caps=[cap(i,s) for i,s in enumerate(values)]
        if all(good_single(i,s) for i,s in enumerate(values)) and all(allowed(caps[i],caps[j]) and scalar(caps[i],caps[j])<0 for i,j in combinations(range(18),2)) and all(inner_ray(rays[0],w)<0 for w in caps):
            initial=values;break
    assert initial is not None
    # An asymmetric p-edge cap perpendicular to a named remote facet has a
    # unique rational parameter. Price every such cap in both directions.
    proposals=[];single=[];hist=Counter()
    for a in range(18):
        side=a//9;p=ends[side]
        for j in range(9):
            w=old[9*(1-side)+j];den=scalar(p,w);assert den<0
            s=qq(-scalar(tang[a],w)/den)
            if not (s>0 and s*s<C[a%9][a%9]):hist["outside_spacelike_interval"]+=1;continue
            if not good_single(a,s):hist["other_wall_conflict"]+=1;continue
            assert scalar(cap(a,s),w)==0
            hist["compatible_with_every_original_wall"]+=1
            rr=dict(kind="asymmetric_remote_perpendicular",axis=a,remote_wall=9*(1-side)+j,s=s)
            single.append(rr);proposals.append((0,{a:s},rr))
    # Move two cap mirrors together until they are exactly perpendicular.
    # Their product equation is s_i s_j=C_ij. Re-test every other wall.
    pair_proposals=[]
    for side in range(2):
        for i,j in combinations(range(9),2):
            a,b=9*side+i,9*side+j;z=C[i][j]
            if z*z<=(C[i][i]-1)*(C[j][j]-1):continue
            low=max(sqrt(float(C[i][i]-1)),float(z)/sqrt(float(C[j][j])))
            high=min(sqrt(float(C[i][i])),float(z)/sqrt(float(C[j][j]-1)))
            if high<=low:continue
            for t in (.5,.15,.85,.03,.97):
                s=Q(round(10**7*(low+(high-low)*t)),10**7);v=z/s
                if not good_single(a,s) or not good_single(b,v):continue
                assert scalar(cap(a,s),cap(b,v))==0
                rr=dict(kind="two_perpendicular_caps",axes=[a,b],parameters=[s,v])
                pair_proposals.append(rr);proposals.append((1,{a:s,b:v},rr))
    def choose(order):
        vals=initial[:];locked=set();mods=[]
        for _,swap,rec in order:
            if locked.intersection(swap):continue
            trial=vals[:]
            for i,s in swap.items():trial[i]=s
            caps=[cap(i,s) for i,s in enumerate(trial)]
            if not all(allowed(caps[i],caps[j]) for i,j in combinations(range(18),2) if i in swap or j in swap):continue
            if survives(caps) is None:continue
            vals=trial;locked.update(swap);mods.append(rec)
        caps=[cap(i,s) for i,s in enumerate(vals)]
        remote=sum(scalar(caps[i],old[j])==0 for i in range(18) for j in range(9*(1-i//9),9*(2-i//9)))
        cap_orth=sum(scalar(caps[i],caps[j])==0 for i,j in combinations(range(18),2))
        return (remote,cap_orth),vals,mods
    by_kind=[x for x in proposals if x[0]==0];pairs_only=[x for x in proposals if x[0]==1]
    choices=[choose(o) for o in (proposals,list(reversed(by_kind))+pairs_only,by_kind+list(reversed(pairs_only)),list(reversed(proposals)))]
    score,parameters,mods=max(choices,key=lambda x:x[0])
    def chamber(values):
        caps=[cap(i,s) for i,s in enumerate(values)]
        W=old+caps;G=outer(W)*metric*outer(W).transpose()
        assert all(scalar(base,w)<0 for w in W)
        assert all(G[i,i]>0 for i in range(36))
        assert all(allowed(W[i],W[j]) for i,j in combinations(range(36),2) if j>=18)
        adj=[{j for j in range(36) if i!=j and (G[i,j]==0 or G[i,j]*G[i,j]<G[i,i]*G[j,j])} for i in range(36)]
        finite=[];faces=Counter();edge_inc=Counter();eights=[]
        def see(clique,available):
            if clique:faces[len(clique)]+=1
            if len(clique)==8:eights.append(tuple(clique))
            if len(clique)==9:
                assert not available
                sub=outer([W[i] for i in clique]);A=sub*metric*sub.transpose()
                for k in range(1,10):assert fmpq_mat([[A[i,j] for j in range(k)] for i in range(k)]).det()>0
                projected=base-(base*metric*sub.transpose())*A.inv()*sub
                assert scalar(projected,projected)<0 and projected[0,0]>0
                prod=projected*metric*outer(W).transpose()
                assert {i for i in range(36) if prod[0,i]==0}==set(clique) and max(prod.entries())==0
                finite.append(dict(walls=clique,ray=serialized(projected/projected[0,0])))
                for z in combinations(clique,8):edge_inc[z]+=1
                return
            for z in sorted(available):see([*clique,z],{j for j in available if j>z and j in adj[z]})
        see([],set(range(36)))
        assert set().union(*(set(v["walls"]) for v in finite))==set(range(36))
        marked=[]
        for i,s in enumerate(values):
            axis=i%9;side=i//9;v=ends[side]+tang[i]*fq(s/C[axis][axis])
            assert scalar(v,v)<0 and all(scalar(v,w)<=0 for w in W)
            ids={j for j,w in enumerate(W) if not scalar(v,w)}
            assert ids==({side*9+j for j in range(9) if j!=axis}|{18+i})
            assert any(ids==set(vv["walls"]) for vv in finite)
            marked.append(serialized(v/v[0,0]))
        nr=survives(caps);assert nr is not None
        rr=rays[nr];assert all(inner_ray(rr,w)<0 for w in W)
        side=0 if rr[0]==ends[0] else 1
        assert rr[0]==ends[side]
        basis=old[9*side]
        for prec in (12,24,40,64,96,150,250):
            approx=fq(near_root(qq(rr[2]),prec))
            delta=rr[1]-basis*approx;dd=scalar(delta,delta)
            if not dd:continue
            direction=rr[0]+basis-delta*(2*scalar(basis,delta)/dd)
            assert scalar(direction,direction)==0 and direction[0,0]>0
            if all(scalar(direction,w)<0 for w in W):break
        else:raise AssertionError("No rational strict ideal direction near the verified null ray.")
        ec=Counter(edge_inc[z] for z in eights);assert all(i in (0,1,2) for i in ec)
        return dict(outward_normals=rational_matrix(outer(W)),cap_parameters=values,finite_vertices=finite,marked_edge_new_vertices=marked,
           finite_vertex_count=len(finite),proper_faces_by_codimension=dict(faces),edges_by_finite_endpoint_count=dict(ec),
           marked_vertex_edges_now_finitely_closed=18,parabolic_subdiagrams=0,
           strict_ideal_ray=serialized(direction/direction[0,0]),
           strict_ideal_ray_algebraic=dict(base=serialized(rr[0]),numerator=serialized(rr[1]),squared_denominator=qq(rr[2])),
           has_open_ideal_boundary=True,finite_volume=False)
    result=chamber(parameters)
    assert len(result["outward_normals"])==36
    assert len(initial)==18
    # Delete a minimum vertex cover of potentially meeting pairs across the
    # two sides. The remaining induced dual subcomplex is disconnected.
    all_walls=old+[cap(i,s) for i,s in enumerate(parameters)]
    left=[*range(9),*range(18,27)];right=[*range(9,18),*range(27,36)]
    neighbors={i:{j for j in right if scalar(all_walls[i],all_walls[j])==0} for i in left}
    active=[i for i in left if neighbors[i]];best=None
    for mask in range(1<<len(active)):
        chosen={i for k,i in enumerate(active) if mask & (1<<k)}
        opp=set().union(*(neighbors[i] for i in active if i not in chosen))
        if len(chosen)==len(left) or len(opp)==len(right):continue
        trial=sorted(chosen|opp)
        if best is None or (len(trial),trial)<(len(best),best):best=trial
    assert best is not None and all(i in best or j in best for i,ns in neighbors.items() for j in ns)
    min_facets=max(36,46-len(best))
    conic.write_json(out,dict(status="EXACT_36_WALL_H9_COXETER_CHAMBER_WITH_ALL_MARKED_EDGES_CLOSED",
         metric=mother["metric"],mother_chamber_sha256=sha256(src.read_bytes()).hexdigest(),worker_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
         baseline_dyadic_precision=k,baseline_parameters=initial,baseline_finite_vertices=20,
         asymmetric_pencils_tested=sum(hist.values()),asymmetric_pencil_results=dict(hist),compatible_asymmetric_caps=single,
         feasible_with_original_walls_orthogonal_pair_proposals=len(pair_proposals),chosen_modifications=mods,
         remote_orthogonal_incidences=score[0],cap_pair_orthogonal_incidences=score[1],chamber=result,
         cross_group_intersection_vertex_cover=best,minimum_facets_in_compact_completion_preserving_all_36=min_facets,
         accepted_bounds_changed=False))
    print("36 walls",result["finite_vertex_count"],"finite vertices; bridges and orthogonal cap pairs",score,flush=True)


if __name__=="__main__":main()
