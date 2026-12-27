"""Detect induced products of four missing faces in compact-first candidates."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from search_compact_nine_type_cone_truncations import indices, mask, missing_faces, subdivide_missing
from solve_compact_distance_lp import ROOT, inherited_lock


def four_products(missing, n):
    supports = sorted(missing, key=lambda m: (-m.bit_count(), m))
    all_walls = (1 << n)-1
    full = (1 << len(supports))-1
    tables = []
    for start in range(0,n,8):
        table = [0]
        for v in range(start,min(n,start+8)):
            hits = sum(1 << j for j,m in enumerate(supports) if m >> v & 1)
            table.extend([x|hits for x in table])
        tables.append(table)
    def induced_count(union):
        omitted = all_walls^union
        outside = 0
        for table in tables:
            outside |= table[omitted&255]
            omitted >>= 8
        return (full^outside).bit_count()
    neighbours = [0]*len(supports)
    for i,a in enumerate(supports):
        for j in range(i+1,len(supports)):
            b = supports[j]
            if a & b == 0 and induced_count(a|b)==2:
                neighbours[i] |= 1<<j
    def options(bits):
        while bits:
            bit = bits&-bits
            yield bit.bit_length()-1
            bits ^= bit
    count,examples=0,[]
    for i,a in enumerate(supports):
        if a.bit_count()==2:
            break
        for j in options(neighbours[i]):
            both = neighbours[i]&neighbours[j]
            ab = a|supports[j]
            for k in options(both):
                abc = ab|supports[k]
                if induced_count(abc)!=3:
                    continue
                for l in options(both&neighbours[k]):
                    union = abc|supports[l]
                    if induced_count(union)!=4:
                        continue
                    count+=1
                    if len(examples)<4:
                        witness=[supports[h] for h in (i,j,k,l)]
                        assert {m for m in missing if m&union==m}==set(witness)
                        examples.append([indices(m) for m in witness])
    return dict(facets=n,missing_faces=len(supports),induced_four_products=count,witnesses=examples)


def main():
    inherited_lock()
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--guided", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    args=ap.parse_args()
    out=(ROOT/args.out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh result path with assertions enabled")
    artificial={mask(a) for a in ([0,1,2],[3,4],[5,6],[7,8])}
    assert four_products(artificial,9)["induced_four_products"]==1
    assert four_products(artificial|{mask([1,4])},9)["induced_four_products"]==0
    control=ROOT/"data/known_examples/bugaenko_compact_h8.json"
    P=json.loads(control.read_bytes())
    n=len(P["simple_roots"])
    H8=four_products(missing_faces({mask(v) for v in P["geometry"]["vertices"]},n),n)
    assert H8["induced_four_products"]==0
    seed=ROOT/"results/compact_nine_mixed_face_truncations_20261226.json"
    data=json.loads(seed.read_bytes())
    n=data["facets"]
    missing={mask(m) for m in data["minimal_nonfaces"]}
    base=four_products(missing,n)
    guided=(ROOT/args.guided).resolve()
    rec=json.loads(guided.read_bytes())
    assert rec["source_sha256"][seed.relative_to(ROOT).as_posix()]==sha256(seed.read_bytes()).hexdigest()
    for cut in rec["chosen_path"]:
        missing=subdivide_missing(missing,mask(cut),1<<n)
        n+=1
    assert rec["chosen_facet_count"]==n
    best=four_products(missing,n) if rec["chosen_path"] else base
    sources=[control,seed,guided,Path(__file__).resolve(),Path(__file__).with_name("search_compact_nine_type_cone_truncations.py").resolve()]
    report=dict(theorem="Alexandrov, Theorem A, arXiv:2203.07248",compact_h8=H8,seed=base,guided=best,
                chosen_path=rec["chosen_path"],source_sha256={p.relative_to(ROOT).as_posix():sha256(p.read_bytes()).hexdigest() for p in sources})
    out.write_text(json.dumps(report,indent=2)+"\n")
    print("Forbidden induced four-block systems, original and guided",base["induced_four_products"],best["induced_four_products"])


if __name__=="__main__":
    main()
