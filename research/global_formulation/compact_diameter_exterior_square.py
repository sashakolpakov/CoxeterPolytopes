"""Exterior-square contraction for the two endpoint frames of a common diameter."""
from fractions import Fraction as Q
from itertools import combinations


DESCRIPTION = "research/global_formulation/compact_diameter_exterior_square.md"


def block(tag, A, B, coord):
    """coord(i,j) gives the original pair-moment name, including orientation identifications."""
    n = len(A)
    assert len(B) == n and all(len(row) == n for matrix in (A, B) for row in matrix)
    pairs = list(combinations(range(n), 2))
    d = len(pairs)
    entries = [[{} for _ in range(2*d)] for _ in range(2*d)]
    r = coord(0, 1)
    def z(i, j):
        return 2+2*n+n*i+j
    for s, (i, k) in enumerate(pairs):
        for t, (j, l) in enumerate(pairs):
            for offset, gram in ((0, A), (d, B)):
                v = gram[i][j]*gram[k][l]-gram[i][l]*gram[k][j]
                if v:
                    entries[offset+s][offset+t] = {r:v}
            positive = coord(z(i, j), z(k, l))
            negative = coord(z(i, l), z(k, j))
            if positive != negative:
                entries[s][d+t] = entries[d+t][s] = {positive:Q(1), negative:Q(-1)}
    return {"name":tag+"_exterior_square", "entries":entries}
