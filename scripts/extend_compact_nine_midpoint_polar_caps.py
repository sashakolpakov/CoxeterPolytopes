"""Close the 82 vertex rays of a certified Bugaenko middle by explicit polar mirrors."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from flint import arb, ctx, fmpq, fmpq_mat
from check_compact_wall_example import example
from construct_compact_nine_midpoint_bridge import bridges, frame, interval, rational
from solve_compact_distance_lp import ROOT, inherited_lock


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def field_interval(z):
    return interval(rational(z.a)) + arb(5).sqrt()*interval(rational(z.b))


def sqrt_upper(x):
    # These expressions are squared Euclidean lengths, including zero.
    u = x.upper()
    assert u >= 0
    return u.sqrt().upper()


def load_bridge(parent):
    assert parent["status"] == "COMPACT_MIDDLE_SECTION_AND_BOTH_D9_EDGES_CLOSED"
    assert parent["wall_count"] == 29
    for name, value in parent["source_sha256"].items():
        assert digest(ROOT/name) == value
    win = parent["winner"]
    r = rational(win["reciprocal_diameter"])
    r0 = rational(parent["reference_r"])
    E0 = 1-r0*r0
    f = list(map(rational, win["source_atom"]))
    A = fmpq_mat(9, 9)
    for i in range(9):
        A[i,i] = 1
    for i,j in [(i,i+1) for i in range(7)]+[(6,8)]:
        A[i,j] = A[j,i] = fmpq(-1,2)
    C = A.inv()
    _, _, cf, D, cross, time, space = next(frame(A, C, [(win["atom"], f)], r, E0))
    assert str(cross) == win["near_far_max_cross_product"]
    same = ["axis","order_three_wall","root_branch","unknown_contact_quadratic"]
    key = win["bridge"]
    cert, delta = next((spec, v) for spec,v in bridges(C,cf,D,r,E0)
                       if all(spec[k] == key[k] for k in same))
    i, j = cert["axis"], cert["order_three_wall"]
    s = [arb(0) for _ in range(9)]
    a,b,c = map(rational,cert["unknown_contact_quadratic"])
    s[i] = ((-interval(b)+cert["root_branch"]*interval(b*b-4*a*c).sqrt())/(2*interval(a))
            if a else interval(-c/b))
    if j is not None:
        s[j] = arb(1)/2
    k = [interval(x)*interval((1+r)/(2*r*E0)).sqrt() for x in f]
    return r, win["belt"]["shared_belt_facet"], delta, time, space, k, s


def geometry(parent):
    r, side, delta, time, space, k, s = load_bridge(parent)
    _, _, dot, walls, gram, vertices, raw, norms, _ = example()
    n = len(vertices)
    active = [set(v) for v in vertices]
    pairs = list(combinations(range(n),2))
    edges = [(i,j) for i,j in pairs if len(active[i] & active[j]) == 7]
    assert len(edges) == 164
    cu = (1+delta*delta).sqrt()
    norm = [field_interval(z).sqrt() for z in norms]
    hx = [i for i in range(n) if side in active[i]]
    assert hx == parent["winner"]["belt"]["center_foot_vertex_indices"]
    x = [sum(raw[i][h] for i in hx) for h in range(9)]
    nx = field_interval(-dot(x,x)).sqrt()
    rt2 = arb(2).sqrt()
    beta = [[-field_interval(dot(v,b))/(rt2*nv) for b in walls] for v,nv in zip(raw,norm)]
    base_min_beta = [min(b.lower() for a,b in enumerate(row) if a not in active[i])
                     for i,row in enumerate(beta)]
    assert min(base_min_beta) > 0
    exact = {}
    cs = [[arb(1) for _ in range(n)] for _ in range(n)]
    for i,j in pairs:
        h = -dot(raw[i],raw[j])
        assert h.sign() > 0
        square = h*h/(norms[i]*norms[j])
        assert (square-1).sign() > 0
        exact[i,j] = square
        cs[i][j] = cs[j][i] = field_interval(square).sqrt()
    cox = [cu*(-field_interval(dot(v,x))/(nv*nx))-delta*row[side]
           for v,nv,row in zip(raw,norm,beta)]
    ds = [delta if z == side else
          cu*(-field_interval(dot(x,b))/(rt2*nx))+delta*field_interval(gram[side][z])/2
          for z,b in enumerate(walls)]
    trans = [(delta*t-ss)/cu for t,ss in zip(time,s)]
    assert all(d>0 for d in ds)
    kappa = {z:[t*ds[z]-v*(1+ds[z]*ds[z]).sqrt() for t,v in zip(time,space)]
             for z in range(11) if z != side}
    assert all(a>1 for row in kappa.values() for a in row)
    end = []
    for i,c0 in enumerate(cox):
        u = (delta*c0-beta[i][side])/cu
        rr = sqrt_upper(c0*c0-1-u*u)
        row = []
        for h,(t,v,kk,U) in enumerate(zip(time,space,k,trans)):
            estimates = [(t*c0-v*sqrt_upper(c0*c0-1)).lower(),
                         (t*c0-u*U-rr*sqrt_upper(v*v-U*U)).lower()]
            # Since y_i lies on b_z, remove the component of n along b_z.
            # Reverse Lorentz Cauchy gives -y_i.n >= sqrt(k^2-1+(b_z.n)^2).
            estimates.extend((kk*kk-1+kappa[z][h]**2).sqrt().lower()
                             for z in active[i] if z != side)
            row.append(max(estimates))
            assert row[-1] > kk
        end.append(row)
    return dict(active=active, pairs=pairs, edges=edges, cs=cs, exact=exact, cox=cox,
                beta=base_min_beta, end=end, k=k, side=side, kappa=kappa,
                speed=interval((1-r)/(1+r)).sqrt(), time=time,space=space,
                beta_side=[v[side] for v in beta],delta=delta,trans=trans)


def inherited_skeleton_witness(geom,receipt):
    data=json.loads(receipt.read_bytes())
    assert data["status"]=="CERTIFIED_ESCAPE_FOR_ALL_VERTEX_AND_EDGE_CENTERS"
    assert data["edge_count"]==164 and data["vertex_count"]==41
    for name,value in data["source_sha256"].items():
        assert digest(ROOT/name)==value
    weights=data["weights"]
    cs=geom["cs"]
    norm=sum(u*v*cs[i][j] for i,u in weights for j,v in weights).sqrt()
    c=sum(u*geom["cox"][i] for i,u in weights)/norm
    beta=sum(u*geom["beta_side"][i] for i,u in weights)/norm
    delta=geom["delta"]
    u=(delta*c-beta)/amplitude(delta)
    rr=sqrt_upper(c*c-1-u*u)
    margins=[]
    for h,(t,v,k,U) in enumerate(zip(geom["time"],geom["space"],geom["k"],geom["trans"])):
        d=max((t*c-v*sqrt_upper(c*c-1)).lower(),
              (t*c-u*U-rr*sqrt_upper(v*v-U*U)).lower(),
              (sum(w*geom["end"][i][h] for i,w in weights)/norm).lower())
        margins.append((d-k).lower())
    return dict(weights_on_unit_vertices=weights,minimum_certified_margin_against_all_18_end_walls=str(min(margins)),
                strict_escape_for_every_one_skeleton_centered_continuation=bool(min(margins)>0))


def amplitude(t):
    return (1+t*t).sqrt()


def required_margins(i,t,geom):
    a = amplitude(t)
    return [t*geom["beta"][i]-1, t*geom["cox"][i]-a*geom["speed"],
            min((t*d-a*k-1).lower() for d,k in zip(geom["end"][i],geom["k"]))]


def pair_gap(t,u,c):
    return t*u*c-amplitude(t)*amplitude(u)-1


def initial_common(geom):
    cs, exact, pairs = geom["cs"], geom["exact"], geom["pairs"]
    minpair = pairs[0]
    for e in pairs[1:]:
        if (exact[e]-exact[minpair]).sign()<0:
            minpair = e
    shortest = {e for e in pairs if exact[e] == exact[minpair]}
    i,j = minpair
    cmin = cs[i][j]
    n = len(cs)
    for order in range(2,17):
        cosine = arb(0) if order == 2 else (arb.pi()/order).cos()
        t = ((1+cosine)/(cmin-1)).sqrt()
        if all(min(required_margins(h,t,geom))>0 for h in range(n)) and all(
                t*t*(cs[v][w]-1)>2 for v,w in pairs if (v,w) not in shortest):
            return t, {e:order for e in shortest}, {
                "kind":"smallest-tested-angle common contact on all shortest pairs",
                "order":order,"pair":minpair,"shortest_squared_cosh":exact[minpair].encoded(),
                "scale":str(t),"number_of_shortest_pairs":len(shortest)}
    def good(t):
        return t*t*(cmin-1)>2 and all(min(required_margins(h,t,geom))>0 for h in range(n))
    lo,hi = Fraction(0),Fraction(1)
    while not good(interval(rational(hi))):
        lo,hi = hi,2*hi
    for _ in range(36):
        mid = (lo+hi)/2
        if good(interval(rational(mid))):
            hi = mid
        else:
            lo = mid
    return interval(rational(hi)), {}, {"kind":"common strictly dotted sufficient scale",
                                       "scale_rational":str(hi),"lower_test_value":str(lo),
                                       "shortest_pair":minpair,"shortest_squared_cosh":exact[minpair].encoded()}


def matched_scales(geom,tcommon):
    cs,edges = geom["cs"], geom["edges"]
    n = len(cs)
    options = []
    for i,j in edges:
        for order in (2,3,4,5,6,8,12,16):
            cosine = arb(0) if order==2 else (arb.pi()/order).cos()
            t = ((1+cosine)/(cs[i][j]-1)).sqrt()
            if not all(min(required_margins(h,t,geom))>0 for h in (i,j)):
                continue
            if not all(t*cs[h][v]>amplitude(t) for h in (i,j) for v in range(n) if v not in (i,j)):
                continue
            options.append((i,j,order,t))
    def pick(ordering):
        ts,chosen = {},{}
        for i,j,order,t in ordering:
            if i in ts or j in ts:
                continue
            if all(pair_gap(t,u,cs[h][v])>0 for h in (i,j) for v,u in ts.items()):
                ts.update({i:t,j:t});chosen[i,j]=order
        return ts,chosen
    orders = [sorted(options,key=lambda a:(a[2],-float(cs[a[0]][a[1]]),a[:2])),
              sorted(options,key=lambda a:(a[2],float(cs[a[0]][a[1]]),a[:2])),
              list(reversed(options)),options]
    ts,chosen = max((pick(o) for o in orders),key=lambda p:len(p[1]))
    v = tcommon
    unmatched = [i for i in range(n) if i not in ts]
    while not (all(pair_gap(v,u,cs[h][i])>0 for h in unmatched for i,u in ts.items())
               and all(v*v*(cs[i][j]-1)>2 for i,j in combinations(unmatched,2))):
        v *= 2
    return [ts.get(i,v) for i in range(n)],chosen,dict(eligible_pair_order_choices=len(options),
                eligible_edges=len({a[:2] for a in options}),remaining_common_scale=str(v))


def check_shape(geom,ts,contacts):
    cs, edges = geom["cs"], geom["edges"]
    n = len(cs)
    margins = [required_margins(i,t,geom) for i,t in enumerate(ts)]
    assert all(v>0 for row in margins for v in row)
    edge_set = set(edges)
    extra = []
    strict = []
    for i,j in geom["pairs"]:
        if (i,j) in contacts:
            m = contacts[i,j]
            target = arb(1) if m==2 else 1+(arb.pi()/m).cos()
            assert (ts[i]-ts[j]).contains(0)
            assert (ts[i]*ts[i]*(cs[i][j]-1)-target).contains(0)
            if (i,j) in edge_set:
                extra.append([i,j,m])
                assert ts[i]*ts[i]*(cs[i][j]-1)<2
        else:
            gap = pair_gap(ts[i],ts[j],cs[i][j])
            assert gap>0
            strict.append(gap.lower())
        assert ts[i]*ts[j]*cs[i][j]+amplitude(ts[i])*amplitude(ts[j])>1
    # For opposite signs over a single base vertex the dot is -1-2T_i^2.
    assert all(t>0 for t in ts)
    pole_gap = min((ts[j]*cs[i][j]*amplitude(ts[i])-ts[i]*amplitude(ts[j])).lower()
                   for i in range(n) for j in range(n) if j!=i)
    assert pole_gap>0
    # A point in the indicated base face lies on a non-bridge belt wall.
    # This gives a strict margin against every end, for both null rays y+-e.
    def escape(ids,weights):
        common = set.intersection(*(geom["active"][i] for i in ids))-{geom["side"]}
        if not common:
            return
        norm = sum(u*v*cs[i][j] for i,u in zip(ids,weights) for j,v in zip(ids,weights)).sqrt()
        margin = min((t*sum(u*cs[i][h] for i,u in zip(ids,weights))/norm-amplitude(t)).lower()
                     for h,t in enumerate(ts))
        if margin>0:
            wall = min(common)
            egap = min(((k*k-1+a*a).sqrt()-k).lower() for k,a in zip(geom["k"],geom["kappa"][wall]))
            assert egap>0
            return dict(base_vertices=list(ids),weights_on_unit_vertices=list(weights),
                        surviving_rays="both y+e and y-e",active_nonbridge_wall=wall,
                        minimum_strict_polar_slack=str(margin),minimum_strict_end_slack=str(egap))
    residual = None
    for i,j in edges:
        for weights in [(1,1),(1,2),(2,1),(1,3),(3,1)]:
            residual = escape((i,j),weights)
            if residual:break
        if residual:break
    if not residual:
        for ids in combinations(range(n),3):
            residual=escape(ids,(1,1,1))
            if residual:break
    return dict(walls=111,pole_vertices=82,matched_or_common_contacts=[[i,j,m] for (i,j),m in contacts.items()],
                fully_covered_base_edges=extra,additional_finite_vertices_on_covered_edges=2*len(extra),
                all_29_parent_walls_retained=True,retained_D9_ends=2,retained_old_bridge_vertices=2,
                minimum_nonincident_belt_dotted_margin=str(min(z[0].lower() for z in margins)),
                minimum_old_pq_slack_after_dividing_by_cosh_half_separation=str(min(z[1].lower() for z in margins)),
                minimum_end_dotted_margin=str(min(z[2].lower() for z in margins)),
                minimum_strict_like_sign_pair_dotted_margin=str(min(strict)),minimum_other_cap_slack_at_poles=str(pole_gap),
                residual=residual)


def main():
    inherited_lock()
    p = ArgumentParser(description=__doc__)
    p.add_argument("--input",default="results/compact_nine_midpoint_bridge_20261226.json",type=Path)
    p.add_argument("--out",required=True,type=Path)
    a=p.parse_args()
    source=(ROOT/a.input).resolve();out=(ROOT/a.out).resolve()
    assert __debug__ and out.is_relative_to(ROOT/"results") and not out.exists()
    ctx.prec=512
    parent=json.loads(source.read_bytes())
    geom=geometry(parent)
    skeleton=ROOT/"results/compact_nine_all_edge_centers_20261226.json"
    skeleton_check=inherited_skeleton_witness(geom,skeleton)
    common,contacts,common_spec=initial_common(geom)
    common_result=check_shape(geom,[common]*len(geom["cs"]),contacts)
    ts,matched,match_spec=matched_scales(geom,common)
    mixed_result=check_shape(geom,ts,matched)
    best="matched" if len(mixed_result["fully_covered_base_edges"])>len(common_result["fully_covered_base_edges"]) else "common"
    result=mixed_result if best=="matched" else common_result
    output=dict(status=("CERTIFIED_111_WALL_CHAMBER_WITH_EXPLICIT_IDEAL_RAYS" if result["residual"]
                       else "CERTIFIED_111_WALL_CHAMBER_COMPACTNESS_UNDECIDED"),
                winner=best,atom=parent["winner"]["atom"],reciprocal_diameter=parent["winner"]["reciprocal_diameter"],
                all_one_skeleton_continuations=skeleton_check,common=dict(prescription=common_spec,**common_result),
                matched=dict(prescription=match_spec,scales=list(map(str,ts)),**mixed_result),
                admitted_compact_nine_polytope=False,source_sha256={p.relative_to(ROOT).as_posix():digest(p)
                    for p in (source,skeleton,Path(__file__).resolve(),Path(__file__).with_name("construct_compact_nine_midpoint_bridge.py").resolve())})
    out.write_text(json.dumps(output,indent=2)+"\n")
    print(output["status"],"winner",best,"covered",len(result["fully_covered_base_edges"]),"of",len(geom["edges"]),
          "extra finite vertices",result["additional_finite_vertices_on_covered_edges"],"residual",result["residual"],flush=True)


if __name__=="__main__":
    main()
