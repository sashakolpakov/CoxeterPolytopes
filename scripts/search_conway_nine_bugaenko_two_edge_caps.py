"""Find mirrors closing both transverse edges at Bugaenko ridge vertices."""
import argparse
from functools import cache
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from random import Random

from flint import arb, arb_mat, ctx
from sympy import Matrix, sympify

from check_conway_nine_double_bugaenko import P7, P8, enclosure
from solve_compact_distance_lp import ROOT, inherited_lock


# Positions of the P7 normals in the certified 17-wall Gram record.
P7_INDEX = (None, 13, 5, 4, 3, 2, 1, 14, 9, 15, 6, 16)
OTHER = (0, 7, 10, 11)
N5, N1 = 12, 8


def spherical_connected(orders, vertices):
    if len(vertices) <= 2:
        return len(vertices) == 1 or orders[vertices[0]][vertices[1]] >= 3
    graph = {i: [j for j in vertices if i != j and orders[i][j] != 2] for i in vertices}
    edges = [(i,j,orders[i][j]) for i in vertices for j in graph[i] if i<j]
    if len(edges) != len(vertices)-1 or any(m < 3 for _,_,m in edges):
        return False
    heavy = [(i,j,m) for i,j,m in edges if m>3]
    degree = [len(graph[i]) for i in vertices]
    if max(degree)>3:
        return False
    if max(degree)<=2:
        if not heavy:
            return True
        if len(heavy)>1:
            return False
        i,j,m = heavy[0]
        terminal = 1 in (len(graph[i]),len(graph[j]))
        return (m==4 and (terminal or len(vertices)==4)) or (m==5 and terminal and len(vertices)<=4)
    if heavy or degree.count(3) != 1:
        return False
    branch = vertices[degree.index(3)]
    lengths = []
    for first in graph[branch]:
        at, prev, n = first, branch, 1
        while len(graph[at])>1:
            nxt = next(j for j in graph[at] if j != prev)
            prev, at, n = at, nxt, n+1
        lengths.append(n)
    a,b,c = sorted(lengths)
    return a==1 and (b==1 or (b==2 and c<=4))


def spherical(orders, vertices):
    remaining = set(vertices)
    while remaining:
        pending = [remaining.pop()]
        component = []
        while pending:
            i = pending.pop()
            component.append(i)
            new = [j for j in remaining if orders[i][j]!=2]
            remaining.difference_update(new)
            pending.extend(new)
        if not spherical_connected(orders,component):
            return False
    return True


@cache
def magnitude(m):
    return 2*(arb.pi()/m).cos() if m!=2 else arb(0)


def coxeter_order(x):
    if x < -2:
        return 1
    if x > 0:
        return None
    if x.contains(arb(-2)):
        return "unresolved"
    for m in range(2,10000):
        degree = magnitude(m)
        if -x < degree:
            return None
        if not -x > degree:
            return "unresolved"
    return "unresolved"


def source_point(rows, metric, support, extra):
    # The unknown support vertex has inner products zero with support and negative with extra.
    frame = Matrix.vstack(*(rows.row(i) for i in (*support,extra)))
    f = enclosure(frame)
    g = enclosure(metric)
    d = (f*g*f.transpose()).inv()
    length = (-d[len(support),len(support)]).sqrt()
    assert length>0
    return ((arb_mat([[d[len(support),i] for i in range(len(support)+1)]])*f) * (-1/length), frame)


def normalized(row, metric):
    q = -(row*metric*row.transpose())[0,0]
    assert q>0
    return row/q.sqrt()


def run(args):
    source = json.loads(args.chamber.read_bytes())
    old = Matrix(source["row_coordinates"]).applyfunc(sympify)
    metric = Matrix(source["metric"]).applyfunc(sympify)
    o, g = enclosure(old), enclosure(metric)
    g17 = g * o.transpose()
    order = [[2]*12 for _ in range(12)]
    for line in P7.read_text().splitlines()[1:]:
        i,j,m = map(int,line.split())
        order[i][j] = order[j][i] = m
    vertices, vertex_points, frames = [], [], []
    for support in combinations(range(1,12),7):
        if spherical(order,support):
            indices = [P7_INDEX[i] for i in support]
            extra = P7_INDEX[next(i for i in range(1,12) if i not in support)]
            vertex, frame = source_point(old,metric,indices,extra)
            prod = vertex*g17
            assert all(prod[0,P7_INDEX[j]]<0 for j in range(1,12) if j not in support)
            vertices.append(support)
            vertex_points.append(vertex)
            frames.append(frame)

    u = arb_mat([[2,arb(3).sqrt()],[arb(3).sqrt(),2]])
    transverse = arb_mat([[o[N5,i] for i in range(10)],[o[N1,i] for i in range(10)]])

    records, rows, uncertain, contact_tests = [], [], [], 0
    for m5 in (() if args.uniform_only else range(2,args.max_order+1)):
        for m1 in range(2,args.max_order+1):
            h = arb_mat([[magnitude(m5),magnitude(m1)]])
            t2 = (h*u*h.transpose())[0,0]-2
            if not t2>0:
                continue
            t = t2.sqrt()
            w = -h*u*transverse
            for i,v in enumerate(vertex_points):
                contact_tests += 1
                wall = w+t*v
                products = wall*g17
                if any(products[0,j] > 0 for j in OTHER):
                    continue
                support = {P7_INDEX[j] for j in vertices[i]}
                opts = []
                unknown = []
                for j in range(17):
                    if j in support:
                        tag = 2
                    elif j==N1:
                        tag=m1
                    elif j==N5:
                        tag=m5
                    else:
                        tag=coxeter_order(products[0,j])
                    if tag is None:
                        break
                    if tag == "unresolved":
                        unknown.append(j)
                    opts.append(tag)
                else:
                    if unknown:
                        uncertain.append((i,m5,m1,unknown))
                    records.append(dict(vertex=i,orders_n5_n1=[m5,m1],gram_orders=opts,ambiguous_contacts=unknown))
                    rows.append(wall)
    print("P7 vertices",len(vertices),"two-edge caps",len(rows),"unresolved",len(uncertain),flush=True)
    probes = []
    strict_base = []
    fixture = json.loads(P8.read_bytes())
    p8verts = []
    for s in fixture["geometry"]["vertices"]:
        j=next(i for i in range(11) if i not in s)
        p,_=source_point(old,metric,s,j)
        p8verts.append(p)

    def add(kind,x,other):
        vals=x*g17
        if all(vals[0,j]<0 for j in other):
            probes.append(x)
            strict_base.append(kind)

    alpha = arb_mat([[o[11,j] for j in range(10)]])/arb(2).sqrt()
    for i,p in enumerate(p8verts):
        add(["P8",i],p-alpha,range(12,17))
    for (i,p),(j,q) in combinations(enumerate(p8verts),2):
        add(["P8_midpoint",i,j],normalized(p+q,g)-alpha,range(12,17))

    e1 = -arb(2).sqrt() * (arb_mat([[o[N5,j] for j in range(10)]])+
                            arb(3).sqrt()/2*arb_mat([[o[N1,j] for j in range(10)]]))
    e5 = -arb(2).sqrt() * (arb_mat([[o[N1,j] for j in range(10)]])+
                            arb(3).sqrt()/2*arb_mat([[o[N5,j] for j in range(10)]]))
    # Search a common fresh face, where an entire family of intermediate
    # ideal directions remains on the permitted side of the four other walls.
    rng=Random(17619)
    centers=[]
    for node in (1,7,9,11,None):
        face=[i for i,V in enumerate(vertices) if node is None or node in V]
        for i,j in combinations(face,2):
            for numerator in (1,3,5,7):
                p=normalized(numerator*vertex_points[i]+(8-numerator)*vertex_points[j],g)
                centers.append((["edge_in_face",node,i,j,numerator],p))
        count=min(900,45*len(face))
        for _ in range(count):
            size=rng.randint(3,min(len(face),9))
            selected=sorted(rng.sample(face,size))
            weights=[rng.randrange(1,13) for j in selected]
            p=sum((w*vertex_points[j] for j,w in zip(selected,weights)),
                  arb_mat(1,10))
            centers.append((["convex_combination",node,selected,weights],normalized(p,g)))
    for k in range(9):
        e = (8-k)*e1+k*e5
        e = e/(e*g*e.transpose())[0,0].sqrt()
        if k==4:
            for label,p in centers:
                add(["P7_sample",label,k],p+e,OTHER)
        for i,v in enumerate(vertex_points):
            add(["P7",i,k],v+e,OTHER)
        for (i,p),(j,q) in combinations(enumerate(vertex_points),2):
            add(["P7_midpoint",i,j,k],normalized(p+q,g)+e,OTHER)
    caps_matrix=arb_mat([[row[0,j] for j in range(10)] for row in rows]) if rows else None
    universal=None
    partial_cuts=[]
    if rows:
        dualrows=g*caps_matrix.transpose()
    for label,x in zip(strict_base,probes):
        vals=x*dualrows if rows else None
        if not rows or all(vals[0,j]<0 for j in range(len(rows))):
            universal=dict(probe=label,coords=[str(x[0,i]) for i in range(10)],
                           max_cap_product=str(max((vals[0,j] for j in range(len(rows))), default=arb(-1))))
            break
        partial_cuts.append([j for j in range(len(rows)) if not vals[0,j]<0])
    # Let x=p_F+e be null, with e in the Euclidean retainer plane. Then
    # -<x,v>/|e| is cosh d(p_F/|e|,v). A new wall centered at v has
    # normalized c=t*v+w, t²=|w|²-2. Nonzero Coxeter contacts force
    # t*(-v.beta)>=1. A genuine retainer pair gives |w|²>=4, and if
    # an order exceeds M (or a contact is dotted), |w|²>=2*b_(M+1)².
    local_slacks=[]
    for i,v in enumerate(vertex_points):
        contact=v*g17
        vals=[-contact[0,P7_INDEX[j]] for j in range(1,12) if j not in vertices[i]]
        assert all(y>0 for y in vals)
        local_slacks.append(min(vals)**2)
    w_min=2*magnitude(args.max_order+1)**2
    if not w_min>2:
        raise ValueError("The angular tail requires max-order >= 3")
    radius_all=[(1+2*min(arb(1)/2,s)).sqrt() for s in local_slacks]
    radius_tail=[(1+2*min(1/(w_min-2),s)).sqrt() for s in local_slacks]
    vduals=g*arb_mat([[v[0,j] for j in range(10)] for v in vertex_points]).transpose()
    plane_duals=g*transverse.transpose()
    whole=None
    tail=None
    best_ratio=0.
    for label,x in zip(strict_base,probes):
        eproducts=x*plane_duals
        e2=(eproducts*u*eproducts.transpose())[0,0]
        if not e2>0:
            continue
        d=x*vduals*(-1/e2.sqrt())
        ratios=[d[0,j]/radius_all[j] for j in range(len(vertices))]
        low=min(ratios)
        if float(low)>best_ratio:
            best_ratio=float(low)
        raw=all(d[0,j]>arb(2).sqrt() for j in range(len(vertices)))
        def entry():
            return dict(probe=label,coordinates=[str(x[0,j]) for j in range(10)],
                        cosh_distances=[str(d[0,j]) for j in range(len(vertices))],
                        covers_raw_sqrt2=raw)
        if all(d[0,j]>radius_all[j] for j in range(len(vertices))):
            whole=entry()
            break
        if tail is None and not args.uniform_only and all(d[0,j]>radius_tail[j] for j in range(len(vertices))):
            finite=x*dualrows if rows else None
            if not rows or all(finite[0,j]<0 for j in range(len(rows))):
                tail=entry()
    all_order_info=dict(unconditional_uniform_and_local_radii_certificate=whole,
                        certificate_combining_finite_enumeration_and_unbounded_tail=tail,
                        strongest_observed_uniform_and_local_lower_ratio=best_ratio,
                        radius_all=[str(x) for x in radius_all],radius_tail=[str(x) for x in radius_tail],
                        nonincident_wall_squared_height_minima=[str(x) for x in local_slacks])
    result=dict(all_order_test=all_order_info,
                vertices=vertices, attempted_positive_time_cases=contact_tests,
                admitted_or_possible=records, unresolved=uncertain, number_of_17_wall_ideal_probes=len(probes),
                cap_order_range=[2,args.max_order], common_escape=universal,
                sources={str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest()
                         for p in (P7,P8,args.chamber,Path(__file__),Path(__file__).with_name("check_conway_nine_double_bugaenko.py"))})
    if args.uniform_only:
        result["common_escape"]=None
        result["admitted_or_possible"]=[]
        result["scope"]="All-order vertex-centered radius test only"
    if universal is None and not args.uniform_only:
        result["probe_cuts"] = [{"probe":label,"possible_caps":c} for label,c in zip(strict_base,partial_cuts)]
    return result


def main():
    inherited_lock()
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chamber",required=True,type=Path)
    parser.add_argument("--out",required=True,type=Path)
    parser.add_argument("--max-order",default=12,type=int)
    parser.add_argument("--uniform-only",action="store_true")
    args=parser.parse_args()
    args.chamber=(ROOT/args.chamber).resolve()
    out=(ROOT/args.out).resolve()
    if not __debug__ or not out.is_relative_to(ROOT/"results") or out.exists() or args.max_order<3:
        raise ValueError("Use a fresh result under results with assertions enabled")
    ctx.prec=192
    result=run(args)
    with out.open("x") as stream:
        json.dump(result,stream,indent=2)
        stream.write("\n")
    print("Common strict escape",result["common_escape"],flush=True)


if __name__=="__main__":
    main()
