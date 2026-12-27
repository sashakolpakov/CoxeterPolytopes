"""Exact component and frame energies of the surviving compact nine-dimensional occupations."""

from copy import deepcopy
from fractions import Fraction as Q

from . import compact_distances, compact_wall_flow, conic
from .compact_nine_strict import SURVIVORS, prefix

DESCRIPTION = "research/global_formulation/compact_nine_traces.md"


def trace_forms():
    components, frames, metrics = {}, {}, {}
    for frame in sorted(SURVIVORS):
        sigma = prefix(frame)
        matrices = [[Q(0) for _ in range(9)] for _ in range(9)]
        joint = {}
        for kind, pairs in compact_wall_flow.components(frame):
            pairs = list(pairs)
            assert kind in {"D9","E8","A1"} and kind not in components
            D = kind[0],int(kind[1:])
            inverse = compact_distances.inverse(D)
            assert inverse == compact_distances.inverse(D,True)
            trace = {}
            for i,a in pairs:
                for j,b in pairs:
                    matrices[i][j] = inverse[a][b]
                    if j < i or not inverse[a][b]:
                        continue
                    term = f"{sigma}square_{i}_{j}"
                    trace[term] = inverse[a][b] * (1 if i == j else 2)
            components[kind] = trace
            joint = conic.plus(joint,trace)
        frames[frame] = joint
        metrics[frame] = matrices
    return components,frames,metrics


def identities():
    components,frames,_ = trace_forms()
    def difference(variable,form):
        return conic.plus({variable:Q(1)},conic.times(-1,form))
    rows = {"trace_component_"+k:difference("E_"+k,q) for k,q in components.items()}
    rows.update({"trace_frame_"+k.replace(":","_"):difference(prefix(k)+"energy",q) for k,q in frames.items()})
    return rows


def build(parent):
    rows = identities()
    metadata = deepcopy(parent["metadata"])
    names = metadata["equality_labels"]
    assert len(names)==len(parent["equations"]) and "strict_surviving_frame_mass" in names
    assert not set(names).intersection(rows)
    names.extend(rows)
    metadata["uniform_strengthening_level"] += 1
    metadata["actual_polytope_lift"] = DESCRIPTION
    return conic.model(parent["variables"],parent["blocks"],[*parent["equations"],*rows.values()],metadata)


def check_numbering(records, flow):
    _,_,matrices = trace_forms()
    for frame,C in matrices.items():
        table = flow.read_table(records[frame],9)[1]
        for i in range(9):
            for j in range(9):
                assert table[i][j][0]<=C[i][j]<=table[i][j][1]
        # In flow order the branch meets the last node at r-3 (D)
        # or r-4 (E). Old normals have Gram 1 and -1/2 on simple bonds.
        r = 9 if frame=="D9" else 8
        edges = {(j-1,j) for j in range(1,r-1)} | {(r-(3 if frame=="D9" else 4),r-1)}
        G = [[Q(int(i==j))-Q(int(tuple(sorted((i,j))) in edges),2) for j in range(9)] for i in range(9)]
        assert all(sum(G[i][k]*C[k][j] for k in range(9))==int(i==j)
                   for i in range(9) for j in range(9))
    return dict(exact_inverse_gram=matrices,flow_table_enclosures_checked=2*9*9)


def local_check(fixture):
    field,_,dot,walls,G,vertices,rays,norms,actual = fixture.example()
    report = {}
    for index,(_,z,energy,weight) in actual.items():
        V = vertices[index]
        assert dot(z,rays[index]) == weight and all(dot(rays[index],walls[i])==0 for i in V)
        scale = norms[index]/(2*weight*weight)
        heights = [dot(z,walls[i]) for i in V]
        square = [[a*b*scale for b in heights] for a in heights]
        gram = [[G[i][j]/2 for j in V] for i in V]
        inverse = fixture.inverse(gram,field)
        trace = sum(inverse[i][j]*square[i][j] for i in range(len(V)) for j in range(len(V)))
        assert trace==energy
        # Verify the singleton formula with a direct Lorentz-vector projection
        # onto each old unit normal; it applies even inside a larger component.
        for i,v in enumerate(V):
            projection = [x*heights[i]/2 for x in walls[v]]
            contribution = dot(projection,projection)*norms[index]/(weight*weight)
            assert contribution == square[i][i]
        report[index] = dict(exact_whole_energy=trace.encoded(),singleton_projections=len(V))
    assert len(report)>=2
    return report
