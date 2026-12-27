"""Fit real divisor walls giving a compact prism in the D6 fixed H3."""
import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from flint import arb, arb_mat, ctx
from solve_compact_distance_lp import ROOT, inherited_lock


def frame():
    phi=(1+arb(5).sqrt())/2
    half=arb(1)/2
    h=1/arb(2).sqrt()
    R=arb_mat([[-1/phi,0,phi/2]])
    Y=arb_mat([[1/arb(5).sqrt(),2/arb(5).sqrt(),-half/arb(5).sqrt()]])
    g=arb_mat([[0,0,-1],[0,1,0],[-1,0,0]])
    dot=lambda x,y:(x*g*y.transpose())[0,0]
    z=phi/4
    t=(phi*phi-z*z).sqrt()
    p=arb_mat([[1/t,z/t,phi*phi/(2*t)]])
    h0,h1=-half,-h
    w=4*(h0+h1/2)*R/3+4*(h1+h0/2)*Y/3
    T=w+(dot(w,w)-1).sqrt()*p
    normals=arb_mat([[v[0,i] for i in range(3)] for v in (R,Y,T)])
    gram=normals*g*normals.transpose()
    intrinsic=arb_mat([[1,-half,-half],[-half,1,-h],[-half,-h,1]])
    for i in range(3):
        for j in range(3):
            assert gram[i,j].overlaps(intrinsic[i,j])
    inv=intrinsic.inv()
    dual=inv*normals
    vertices=[-arb_mat([[dual[i,j] for j in range(3)]])/(-inv[i,i]).sqrt() for i in range(3)]
    assert all(v[0,0]>0 for v in vertices)
    center=sum(vertices[1:],vertices[0])
    center=center/(-dot(center,center)).sqrt()
    W=arb_mat([[-h,0,0]])*dual
    beta=(1+h).sqrt()
    assert dot(W,W).overlaps(-h)
    return g,dot,vertices,center,normals,inv,W,beta


def main():
    inherited_lock()
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out",required=True,type=Path)
    out=(ROOT/ap.parse_args().out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh results path with assertions enabled")
    ctx.prec=192
    base=ROOT/"results/compact_nine_elliptic_surface_shells_20261226.json"
    source=json.loads(base.read_bytes())
    assert source["finite_vertex_example"]["vertex"]=="D7+A2"
    g,dot,vertices,center,normals,inv,W,beta=frame()
    ratios=[-dot(v,W)/beta for v in vertices]
    assert all(0<b and b<1 for b in ratios)
    assert (beta/arb(2).sqrt()).overlaps((arb.pi()/8).cos())
    # Cosh distance to a fixed point is geodesically convex, so these
    # three bounds control all ideal directions over the bottom triangle.
    # In the full H9 take the future null vector with base projection
    # center and transverse part proportional to (8,7,6,5,4,3,2).
    escape=dot(center,W)+8*beta/arb(203).sqrt()
    assert escape<0 and all((center*g*normals.transpose())[0,i]<0 for i in range(3))
    record=dict(status="COMPACT_D6_FACE_PRISM",ambient_dimension=9,wall_count=11,
                complete_three_face="triangular prism",finite_vertices_of_prism=6,
                bottom_triangle_orders=[3,3,4],top_to_sides=[4,2,2],top_to_D7_end=8,
                divisor_coordinates_R_Y_T=[[str(normals[i,j]) for j in range(3)] for i in range(3)],
                top_lorentz_projection=[str(W[0,j]) for j in range(3)],
                top_e2=str(beta),max_tanh_normal_length=[str(x) for x in ratios],
                open_ideal_witness_transverse_coefficients=[8,7,6,5,4,3,2],
                witness_top_gram=str(escape),parent_sha256=sha256(base.read_bytes()).hexdigest(),
                source_sha256=sha256(Path(__file__).read_bytes()).hexdigest())
    out.write_text(json.dumps(record,indent=2)+"\n")
    print("Compact D6-fixed H3 prism, six finite vertices; open ambient ideal patch")


if __name__=="__main__":
    main()
