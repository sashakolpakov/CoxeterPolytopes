"""Test nonobtuse angles to pairs of compulsory points from a proposed second endpoint."""

from argparse import ArgumentParser
from fractions import Fraction
import json
from pathlib import Path
import sys

from flint import arb, arb_mat, ctx, fmpq_mat
import numpy as np

from build_compact_radial_reflected_corners import digest, scalar
from check_compact_star_forced_points import points
from solve_compact_distance_lp import ROOT, inherited_lock


def check(family,shape,metric,floors):
    labels,rows,G,_ = points(family,shape,metric)
    times = [v[0] for v in rows]
    H = arb_mat([v[1:] for v in rows])
    gram = fmpq_mat([[str(a) for a in row] for row in metric(family)])
    C = gram.inv()
    norm = [arb(C[i,i]).sqrt() for i in range(9)]
    K = [[arb(C[i,j])/(norm[i]*norm[j]) for j in range(9)] for i in range(9)]
    t = [scalar(Fraction(x)) if x is not None else None for x in shape["rational_tanh_lengths"]]
    if family=="D9":
        t[1] = K[0][1]/t[0]
    T = np.array([float(v.mid()) for v in times])
    B = np.array([[float(x.mid()) for x in row[1:]] for row in rows])
    gf = np.array([[float(G[i,j]) for j in range(9)] for i in range(9)])
    cosines = np.outer(T,T)-B@gf@B.T
    record = []
    for edge in floors["edges"]:
        i,j = edge["first"]-1,edge["second"]-1
        lo = arb(edge["tanh_length_floor"])
        hi = arb(edge["tanh_length_ceiling"])
        # In the basis of old simple normals H.u_i = -H_i/sqrt(C_ii).
        a = [(v[0]+t[i]*v[1+i]/norm[i])/(1-t[i]**2).sqrt() for v in rows]
        b = [(-v[1+j]/norm[j]+K[i][j]*v[1+i]/norm[i])/(1-K[i][j]**2).sqrt() for v in rows]
        af = np.array([float(v.mid()) for v in a])
        bf = np.array([float(v.mid()) for v in b])
        linear = np.outer(af,bf)+np.outer(bf,af)
        quadratic = cosines+np.outer(bf,bf)
        start = lo
        proofs = []
        for _ in range(15):
            where = float(start.mid())
            rest = af-bf*where
            value = np.outer(rest,rest)-(1-where**2)*cosines
            ix,iy = np.where(np.tril(value < -1.e-8,-1))
            if not len(ix):
                break
            c = quadratic[ix,iy]
            slope = 2*where*c-linear[ix,iy]
            roots = where+(-slope+np.sqrt(slope*slope-4*c*value[ix,iy]))/(2*c)
            k = int(np.argmax(roots))
            u,v = int(ix[k]),int(iy[k])
            stop = Fraction(int(np.floor((roots[k]-5.e-11)*10**10)),10**10)
            finish = scalar(stop)
            if finish <= start:
                break
            prod = times[u]*times[v]-(arb_mat([rows[u][1:]])*G*arb_mat([[x] for x in rows[v][1:]]))[0,0]
            def angle(s):
                return (a[u]-s*b[u])*(a[v]-s*b[v])-(1-s*s)*prod
            first,last = angle(start),angle(finish)
            assert prod+b[u]*b[v]>0 and first<0 and last<0
            proofs.append(dict(pair=[labels[u],labels[v]],from_tanh=str(start),to_tanh=str(stop),
                               angle_at_start=str(first),angle_at_end=str(last)))
            start = finish
        record.append(dict(edge=[i+1,j+1],originally_above_ceiling=bool(lo>hi),
                           proven_above_ceiling=bool(start>hi),tanh_floor=str(start),
                           obtuse_at_vertex_of_forced_polyhedron=bool(proofs),chain=proofs))
    return dict(edges=record,angle_improvements=sum(bool(row["chain"]) for row in record),
                additional_marked_exclusions=[row["edge"] for row in record if row["proven_above_ceiling"]
                                              and not row["originally_above_ceiling"]])


def main():
    inherited_lock()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation.compact_diameter_pair import metric
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    out = (ROOT/parser.parse_args().out).resolve()
    if not __debug__ or out.parent!=ROOT/"results" or out.exists():
        raise ValueError("Use enabled assertions and a fresh output in results.")
    ctx.prec = 240
    src = ROOT/"results/compact_nine_diameter_cap_stars_20261226.json"
    floor_path = ROOT/"results/compact_second_edge_floors_20261226.json"
    core = ROOT/"results/compact_star_forced_points_20261226.json"
    donor = json.loads(src.read_bytes())
    floors = json.loads(floor_path.read_bytes())
    hull = json.loads(core.read_bytes())
    assert floors["source_sha256"] == hull["source_sha256"] == digest(src)
    assert hull["checker_sha256"] == digest(Path(__file__).with_name("check_compact_star_forced_points.py"))
    result = {}
    for family,sh in donor["endpoint_types"].items():
        stats = check(family,sh["pure_closer_shape"],metric,floors["cases"][family])
        print(family,"stronger floors",stats["angle_improvements"],"additional exclusions",stats["additional_marked_exclusions"],flush=True)
        result[family] = stats
    with out.open("x") as stream:
        json.dump(dict(cases=result,sources={p.name:digest(p) for p in (Path(__file__),src,floor_path,core)}),
                  stream,indent=2)
        stream.write("\n")


if __name__=="__main__":
    main()
