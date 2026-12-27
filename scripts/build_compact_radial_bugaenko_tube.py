"""Construct and certify a simple compact tube on the 41-vertex Bugaenko base in the reflected D9 chart."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import gzip
import json
from pathlib import Path
from random import Random
import sys

from flint import fmpq, fmpq_mat
from build_compact_radial_pair_chamber import fm, rational_matrix
from solve_compact_distance_lp import ROOT, inherited_lock


def removed(inc):
    return [inc[:i]+inc[i+1:] for i in range(len(inc))]


def edges(vertices):
    ends = defaultdict(list)
    for index, mask in enumerate(vertices):
        assert len(mask) == 8
        for partial in removed(mask):
            ends[partial].append(index)
    assert all(len(b)==2 for b in ends.values())
    return ends


def coordinate_approx(data):
    phi = fmpq(1618033988749895, 10**15)
    def convert(v):
        return fmpq(v["a"]) + phi*fmpq(v["b"])
    return fmpq_mat([[convert(x) for x in row] for row in data])


def base_realization(fix):
    base = coordinate_approx(fix["simple_roots"])*coordinate_approx(fix["lattice_gram"])
    original = base.tolist()
    wanted = set(tuple(sorted(v)) for v in fix["geometry"]["vertices"])
    points = {}
    for keep in combinations(range(11), 8):
        A = fmpq_mat([original[i][1:] for i in keep])
        if not A.det():
            continue
        spatial = A.inv()*fmpq_mat([[-original[i][0]] for i in keep])
        x = spatial.entries()
        vals = (base * fmpq_mat([[1]]+[[v] for v in x])).entries()
        if max(vals)<=0:
            assert tuple(i for i,v in enumerate(vals) if v==0)==keep
            points[keep] = x
    assert set(points)==wanted and len(points)==41
    assert len(edges(points))==164
    return base, points


def max_cells(side_points):
    cells = []
    all_vertices = {}
    for center in range(9):
        current = dict(side_points)
        for other in range(9):
            if other==center:
                continue
            masks = list(current)
            values = list(current.values())
            delta = [v[other]-v[center] for v in values]
            if any(z==0 for z in delta):
                return None
            keep = {m:v for m,v,d in zip(masks, values, delta) if d<0}
            for face, (i,j) in edges(current).items():
                if (delta[i]<0)==(delta[j]<0):
                    continue
                t = delta[i]/(delta[i]-delta[j])
                vertex = tuple(a+t*(b-a) for a,b in zip(values[i],values[j]))
                newmask = tuple(sorted((*face,11+other)))
                assert newmask not in keep and vertex[other]==vertex[center]
                keep[newmask] = vertex
            assert keep
            current = keep
        edges(current)
        for key, v in current.items():
            I=tuple(i for i,u in enumerate(v) if u==max(v))
            sides=tuple(s for s in key if s<11)
            assert center in I and len(I)+len(sides)==9
            if (I,sides) in all_vertices:
                assert all_vertices[I,sides] == v[:8]
            all_vertices[I,sides] = v[:8]
        cells.append(len(current))
    return all_vertices,cells


def missing_faces(masks, n):
    faces={0}
    for mask in masks:
        F=sum(1<<i for i in mask)
        v=F
        while v:
            faces.add(v)
            v=(v-1)&F
    missing=[]
    for f in faces:
        for j in range(f.bit_length(),n):
            g=f|(1<<j)
            if g in faces:
                continue
            if all((g^(1<<i)) in faces for i in range(j) if (f>>i)&1):
                missing.append(tuple(i for i in range(j+1) if (g>>i)&1))
    return sorted(missing,key=lambda s:(len(s),s))


def main():
    inherited_lock()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--box",type=Path,default=Path("results/compact_radial_simple_box_20261226.json"))
    parser.add_argument("--out",required=True,type=Path)
    args=parser.parse_args()
    out=(ROOT/args.out).resolve()
    mesh=out.with_suffix(".shape.json.gz")
    if not __debug__ or out.exists() or mesh.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh results path")
    bp=(ROOT/args.box).resolve()
    prev=json.loads(bp.read_bytes())
    assert prev["status"]=="EXACT_SIMPLE_COMPACT_H9_POLYTOPE_WITH_TWO_D9_VERTICES"
    oldmesh=ROOT/prev["shape_file"]
    assert sha256(oldmesh.read_bytes()).hexdigest()==prev["shape_sha256"]
    with gzip.open(oldmesh,"rt") as fh:
        old=json.load(fh)
    T,G,ends=fm(old["homogeneous_chart_row_basis_to_lorentz"]),fm(old["metric"]),fm(old["outward_normals"][:18])
    src=ROOT/"data/known_examples/bugaenko_compact_h8.json"
    assert sha256(src.read_bytes()).hexdigest()=="c17ac49e443918e61e541c9de35c7f29da9120e22bd9883678cc8091a2f4fc5c"
    fixture=json.loads(src.read_bytes())
    base,pts=base_realization(fixture)
    gram=T*G*T.transpose()
    left=T*G*ends.transpose()
    h8=[left[i,8]/left[1,8] for i in range(10)]
    assert h8[:2]==[1,1]
    L=[-z for z in h8[2:]]
    a2=gram[1,1]
    rng=Random(20261226)
    for trial in range(6):
        weights=[rng.randrange(100,800) for _ in pts]
        center=fmpq_mat([[sum(w*v[j] for w,v in zip(weights,pts.values()))/sum(weights) for j in range(8)]])
        U=fmpq_mat([[int(i==j) if j>=i else rng.randrange(-2,3) for j in range(8)] for i in range(8)])
        transformed=(fmpq_mat(list(pts.values()))-fmpq_mat([center.entries()]*len(pts)))*U
        cloud={key:tuple(row)+(fmpq(0),) for key,row in zip(pts,transformed.tolist())}
        result=max_cells(cloud)
        if result:break
    assert result
    merged,cell_sizes=result
    raw=base.tolist()
    spatial=fmpq_mat([row[1:] for row in raw])
    offsets=(fmpq_mat([[row[0]] for row in raw])+spatial*center.transpose()).entries()
    assert max(offsets)<0
    slopes=spatial*U.inv().transpose()
    # In z=1, every transverse point of eps * base lies in this coordinate box.
    extent=max(abs(s) for v in cloud.values() for s in v)
    lip=extent*(1+sum(abs(s) for s in L))
    trans=extent**2*sum(abs(gram[i,j]) for i in range(2,10) for j in range(2,10))
    eps=fmpq(1)
    while eps*lip>=fmpq(1,2) or a2*(2*eps*lip+(eps*lip)**2)+eps**2*trans>=1:
        eps/=2
    side_chart=fmpq_mat([[offsets[i]*eps,0,*row] for i,row in enumerate(slopes.tolist())])
    sides=side_chart*T.inv().transpose()*G.inv()
    W=fmpq_mat(ends.tolist()+sides.tolist())
    Wgram=W*G*W.transpose()
    assert min(Wgram[i,i] for i in range(29))>0
    chart_coords=[]
    masks=[]
    for (I,S),v in sorted(merged.items()):
        radius=1-eps*(sum(u*l for u,l in zip(v,L))+max(0,*v))
        assert radius>0
        for end,sgn in enumerate((-1,1)):
            chart_coords.append([1,sgn*radius,*[eps*w for w in v]])
            masks.append(tuple([9*end+s for s in I]+[18+s for s in S]))
    assert len(set(masks))==len(masks)
    chart_vertices=fmpq_mat(chart_coords)
    evaluations=chart_vertices*T*G*W.transpose()
    for i,row in enumerate(evaluations.tolist()):
        assert max(row)==0 and tuple(j for j,v in enumerate(row) if not v)==masks[i]
    assert set(range(29))==set().union(*map(set,masks))
    assert tuple(range(9)) in masks and tuple(range(9,18)) in masks
    max_norm=max(sum(a*b for a,b in zip(v,w)) for v,w in zip(chart_coords,(chart_vertices*gram).tolist()))
    assert max_norm<0
    adjacency=set(p for m in masks for p in combinations(m,2))
    forbidden=missing_faces(masks,29)
    pair_types=Counter()
    for i,j in adjacency:
        d=Wgram[i,j]
        rho=d*d/(Wgram[i,i]*Wgram[j,j])
        assert rho<1
        orders={fmpq(0):"right",fmpq(1,4):"order_3",fmpq(1,2):"order_4",fmpq(3,4):"order_6"}
        pair_types["obtuse" if d>0 else orders.get(rho,"non_Coxeter_acute")]+=1
    facets=old["facet_labels"][:18]+[f"bugaenko_{i}" for i in range(11)]
    shape=dict(metric=old["metric"],homogeneous_chart_row_basis_to_lorentz=rational_matrix(T),outward_normals=rational_matrix(W),
               chart_vertices=rational_matrix(chart_vertices),incident_facets=masks,facet_labels=facets,
               rational_base_halfspaces=rational_matrix(base),base_vertex_masks=list(pts),base_center=rational_matrix(center)[0],base_to_transverse=rational_matrix(U))
    with gzip.open(mesh,"xt") as f:
        json.dump(conic.plain(shape),f,separators=(",",":"))
    count=Counter(len(a) for a in forbidden)
    conic.write_json(out,dict(status="EXACT_SIMPLE_COMPACT_H9_TUBE_WITH_BUGAENKO_BASE_COMBINATORICS",
        hyperbolic_dimension=9,facets=29,finite_vertices=len(masks),ridges=len(adjacency),simple=True,compact=True,
        coxeter=not(pair_types["obtuse"] or pair_types["non_Coxeter_acute"]),ridge_angles=dict(pair_types),
        left_height_atom=prev["left_height_atom"],endpoint_distance_cosh=10000,base_facets=11,base_vertices=41,base_edges=164,
        retained_base_vertex_masks=len(pts),max_cell_vertex_counts=cell_sizes,orientation_trial=trial,epsilon=str(eps),
        maximum_vertex_lorentz_square=str(max_norm),facet_labels=facets,incident_facets=masks,minimal_nonfaces=forbidden,
        minimal_nonfaces_by_order=dict(count),maximal_missing_face_size=max(count),
        original_bugaenko_sha256=sha256(src.read_bytes()).hexdigest(),source_chart_sha256=sha256(bp.read_bytes()).hexdigest(),
        shape_file=mesh.relative_to(ROOT).as_posix(),shape_sha256=sha256(mesh.read_bytes()).hexdigest(),
        worker_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),accepted_bounds_changed=False))
    print("Exact Bugaenko-base compact tube",len(masks),len(adjacency),dict(count),dict(pair_types),flush=True)


if __name__=="__main__":
    main()
