"""Complete first-wall alternatives on the E8 long tip and their opposite-edge bounds."""

from fractions import Fraction as Q
from . import compact_angular_model as am, compact_wall_flow as flow
from .compact_distances import Row, root
from .compact_nine_traces import trace_forms

DESCRIPTION = "research/global_formulation/compact_e8_first_masks.md"
PREFIX = "e8_first_masks_"


def forms(parent, openings):
    facts = openings["frames"]["E8:1"]
    assert openings["status"] == "COMPLETED_SUBREGION_LOGIC_REPLAYED" and facts["pure_label5_excluded"]
    variables = set(parent["variables"])
    tag = "flow_E8_1_wall_"
    def v(k):
        assert k in variables, k
        return Row({k: Q(1)})
    eqs, ges, blocks = {}, {}, []
    for key in sorted(variables):
        if not key.startswith(tag) or not key.endswith("_mass"):
            continue
        stem = key.removesuffix("mass")
        mask, dotted = map(int,stem[len(tag):-1].split("_"))
        if not mask & 1 or (mask,dotted) in ((1,0),(3,0),(1,1)):
            continue
        for coordinate in [key, *(stem+f"height_{i}" for i in range(9))]:
            eqs[PREFIX+"excluded_"+coordinate] = dict(v(coordinate))
    m, first, both, disjoint = [v(k) for k in ("flow_E8_1_mass",tag+"1_0_mass", tag+"3_0_mass",tag+"1_1_mass")]
    eqs[PREFIX+"first_partition"] = dict(m-first-both-disjoint)
    # For finite mask 1 only, K <= 4. For every other finite first wall K <= 13.
    # In either case one of the two singleton contacts is at least one half.
    a,b = root(Q(1,13)),Q(1,7)
    def payment(key, x, y):
        ges[PREFIX+key] = dict(v(key)-x*first-y*both)
    payment("T_A1_0",a,b)
    payment("time_product_A1_0_0",Q(1,13),Q(1,49))
    payment("W_A1_0",a/(1+root(Q(12,13),True)),b/(1+root(Q(48,49),True)))
    payment("Y_A1_0",(1-root(Q(12,13),True))/2,(1-root(Q(48,49),True))/2)
    for i in range(8):
        side = m+3*v("time_product_A1_0_0")
        axis = m+3*v(f"time_product_E8_{i}_{i}")
        blocks.append(dict(name=PREFIX+f"two_end_tube_{i}",entries=[[dict(side),dict(2*m)],[dict(2*m),dict(axis)]]))
    return eqs, ges, blocks


def positive(C):
    """Geometric positive-definiteness check over the exact H8 field."""
    C = [list(row) for row in C]
    for k in range(len(C)):
        if C[k][k].sign() <= 0:
            return False
        diag = C[k][k]
        for i in range(k+1,len(C)):
            a = C[i][k]/diag
            for j in range(k+1,len(C)):
                C[i][j] -= a*C[k][j]
    return True


def controls(fixture):
    _,_,matrices = trace_forms()
    C = matrices["E8:1"]
    assert (C[0][0],C[0][1],C[1][1])==(4,6,12)
    diagonals = [C[j][j]-C[j][0]**2/C[0][0] for j in range(1,8)]
    assert diagonals == [3,8,15,24,12,4,7]
    # The two simply-laced affine obstructions have positive null vectors.
    for edges, z in [([(0,2),(1,2),(2,3),(3,4),(4,5),(5,6),(5,7)],[1,1,2,2,2,2,1,1]),
                     ([(0,1),(1,2),(0,2)],[1,1,1])]:
        assert all(2*x==sum(z[k] for j,k in edges if i==j)+sum(z[j] for j,k in edges if i==k)
                   for i,x in enumerate(z))
    assert Q(1,4)+Q(3,4)==1 and 6-8*(1+root(5))/4 < 0
    F,_,dot,walls,G,vertices,rays,norms,actual = fixture.example()
    tested = {}
    for p in actual:
        old = vertices[p]
        (_, order), = am.match_components(old,G,[("E",8)])
        pairs, = [axes for name,axes in flow.components("E8:1") if name=="E8"]
        I = [order[j] for i,j in pairs]
        assert G[I[0]][I[1]] == -1 and all(G[I[0]][k]==0 for k in I[2:])
        retained = set(I[1:])
        q, = [q for q,J in enumerate(vertices) if q!=p and retained<=set(J)]
        w, = set(vertices[q])-retained
        betas = [-G[w][k]/2 for k in I]
        K = sum(C[i][j]*betas[i]*betas[j] for i in range(8) for j in range(8))
        simple = [(i,x) for i,x in enumerate(betas[1:],1) if x != 0]
        assert not simple or simple == [(1,F(Q(1,2)))]
        finite = (betas[0]-1).sign()<0
        mask = 0
        for i in range(8):
            J = (set(I)-{I[i]})|{w}
            gram = [[G[a][b] for b in sorted(J)] for a in sorted(J)]
            sphere = positive(gram)
            assert sphere == (tuple(sorted(J)) in [tuple(sorted(v)) for v in vertices])
            if sphere:
                mask |= 1<<i
        assert (K-(3+F(0,1))/2).sign() >= 0
        pure_five = not simple and betas[0]==(1+F(0,1))/4
        if finite:
            assert (K-(13 if simple else 4)).sign() <= 0
            if not pure_five:
                assert mask in (1,3)
            if not simple:
                assert (mask&3)==3
        else:
            assert mask==1
        tested[p] = dict(actual_first_finite=finite,actual_first_pure_label_five=pure_five,
                         actual_closing_mask=mask,exact_E8_projection=K.encoded())
    assert len(tested)>=2
    return dict(E7_inverse_diagonals=diagonals,actual_h8=tested)
