"""Dihedrally average necessary edge-support inequalities for every 9-associahedron."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from check_compact_nine_associahedron_support import CHORDS, cross, group_actions, triangulations
from solve_compact_distance_lp import ROOT, inherited_lock


def main():
    inherited_lock()
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--subforests",action="store_true")
    args=ap.parse_args()
    out=(ROOT/args.out).resolve()
    if out.exists() or not out.is_relative_to(ROOT/"results") or not __debug__:
        raise ValueError("Use a fresh output path")
    actions=group_actions(1,True)
    pairs=list(combinations(range(len(CHORDS)),2))
    crossing=[e for e in pairs if cross(*e)]
    ids={}
    reps=[]
    for u,v in pairs:
        if (u,v) in ids or cross(u,v):
            continue
        orb={tuple(sorted((p[u],p[v]))) for p in actions}
        ids.update({e:len(reps) for e in orb})
        reps.append((u,v))
    rows={}

    def add(indices,bound,label):
        vec=tuple(sorted(Counter(indices).items()))
        rows.setdefault((vec,bound),label)

    for (i,j),(k,l) in combinations(crossing,2):
        sides=[tuple(sorted((u,v))) for u in (i,j) for v in (k,l)]
        if all(e in ids for e in sides):
            add([ids[e] for e in sides],-1,dict(kind="square",diagonals=[i,j,k,l]))
    sets=sorted({min(tuple(sorted(p[i] for i in v)) for p in actions) for v in triangulations(0,11)})
    for v in sets:
        add([ids[e] for e in combinations(v,2)],8,dict(kind="forest",diagonals=v))
        for u in v:
            add([ids[tuple(sorted((u,w)))] for w in v if w!=u],3,dict(kind="degree",center=u,diagonals=v))
        if args.subforests:
            for n in range(3,9):
                for subset in combinations(v,n):
                    add([ids[e] for e in combinations(subset,2)],n-1,dict(kind="forest",diagonals=subset))
    entries=list(rows)
    # Replace the square RHS 1 by a common variable t and maximize t.
    rr,cc,vv,bb=[],[],[],[]
    for r,(row,bound) in enumerate(entries):
        signed=-1 if bound<0 else 1
        for idx,count in row:
            rr.append(r); cc.append(idx); vv.append(signed*count)
        if bound<0:
            rr.append(r); cc.append(len(reps)); vv.append(1)
        bb.append(max(bound,0))
    matrix=coo_matrix((vv,(rr,cc)),shape=(len(rows),len(reps)+1)).tocsr()
    solved=linprog([0]*len(reps)+[-1],A_ub=matrix,b_ub=bb,bounds=[(0,1)]*len(reps)+[(0,None)],
                   method="highs")
    if not solved.success:
        raise RuntimeError(solved.message)
    # Arbitrarily rounded positive dual weights furnish a rigorous upper
    # bound after spending a unit bound on each leftover negative coefficient.
    weights=[Fraction(float(max(-x,0))).limit_denominator(10**7) for x in solved.ineqlin.marginals]
    residues=[Fraction() for e in reps]
    total=Fraction()
    t=Fraction()
    cert=[]
    for (r,b),w in zip(entries,weights):
        if not w:
            continue
        for idx,count in r:
            residues[idx]+=w*count*(-1 if b<0 else 1)
        if b<0:
            t+=w
        else:
            total+=w*b
        cert.append(dict(geometric_row=rows[(r,b)],weight=str(w)))
    assert t>0
    upper=(total+sum(max(-v,0) for v in residues))/t
    frac=[Fraction(float(x)).limit_denominator(10**7) for x in solved.x[:-1]]
    check=all(0<=x<=1 for x in frac)
    for row,bound in entries:
        val=sum(frac[i]*k for i,k in row)
        check &= (val>=1 if bound<0 else val<=bound)
    report=dict(status=("ARBITRARY_LABEL_SUPPORT_EXCLUDED" if upper<1 else
                        "EXACT_FRACTIONAL_SURVIVOR" if check else "NO_EXACT_DECISION"),
                total_rows=len(rows),variable_count=len(reps),max_square_lower_bound_upper=str(upper),
                numerical_max_square_bound=float(-solved.fun),dual_rows=cert,subforests=args.subforests,
                representatives=reps,feasible_fractional_point=[str(x) for x in frac] if check else None,
                source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                support_source_sha256=sha256(Path(__file__).with_name("check_compact_nine_associahedron_support.py").read_bytes()).hexdigest())
    out.write_text(json.dumps(report,indent=2)+"\n")
    print(report["status"],"exact upper bound",upper,"rows",len(rows),flush=True)


if __name__=="__main__":
    main()
