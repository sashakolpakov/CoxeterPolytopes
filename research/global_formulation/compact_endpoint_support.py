"""Interval support of the unit second-edge projection and common complementary moments."""
from fractions import Fraction as Q

from . import compact_endpoint_bessel as bessel
from .compact_transverse_neighbour_cut import moments


NOTE = "research/global_formulation/compact_endpoint_support.md"
LOWER = Q(1567, 2500)
MASK = 511 - (1 << 1)


def build(available):
    equations, blocks = {}, []
    basis = [(), *((j,) for j in range(5))]
    for cell in bessel.CELLS:
        tag, _, slots = bessel.schema(cell)
        m = moments(cell)
        x, r = bessel.U, bessel.R
        face = f"z0_{MASK}"
        def entry(i, j):
            ij = bessel.product(i, j)
            return bessel.plus([
                (-1, slots[bessel.product(ij, (x, x))]),
                (1 + LOWER, slots[bessel.product(ij, (x,))]),
                (-LOWER, slots[ij])])
        blocks.append(dict(name=tag + "second_axis_interval", entries=[[entry(i,j) for j in basis] for i in basis]))
        def old(i, j):
            return {m(i,j): 1}
        equations[tag + "fourth_face"] = bessel.plus([
            (1,slots[(x,)*4]), (-1,old(0,0)), (2,old(0,"u")), (2,old(0,face)),
            (-1,old("u","u")), (-2,old("u",face)), (-1,old(face,face))])
        equations[tag + "squared_radius_match"] = bessel.plus([(1,slots[(r,)*4]), (-1,old("u","u"))])
        equations[tag + "radius_times_axis_square"] = bessel.plus([
            (1,slots[(r,r,x,x)]), (-1,old(0,"u")), (1,old("u","u")), (1,old("u",face))])
    assert all(expr.keys() <= available for expr in equations.values())
    assert all(expr.keys() <= available for block in blocks for row in block["entries"] for expr in row)
    return equations, blocks
