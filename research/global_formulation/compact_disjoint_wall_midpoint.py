"""Original-coordinate restrictions at all ultraparallel wall pairs in compact H9."""

from fractions import Fraction as Q

NOTE = "research/global_formulation/compact_disjoint_wall_midpoint.md"
K = 51
B = Q(7,192)


def tangent_row_coefficients(m, r, rr, a, ra, aa):
    """Ascending powers of y=t/(1-t) for the unconditioned bond row."""
    return (aa, -2*B*ra, B*(a-ra)+B**2*rr/4,
            -B**2*(r-rr)/2, B**2*(m-2*r+rr)/4)


def polynomial_value(coefficients, y):
    v = 0
    for c in reversed(coefficients):
        v = v*y+c
    return v


def height_price(m, r, rr, aa, ha):
    """Minimize in the tangent center, then decide existence of a negative rational row."""
    if not m:
        assert r == rr == ha == 0 and aa >= 0
        return None
    assert m > 0
    u = aa-ha**2/m
    l = aa-r*ha/(m*K)
    h = (rr-r**2/m)/(4*K**2)
    assert h >= 0
    if u >= 0 and (l >= 0 or l*l <= 4*u*h):
        return None
    if u < 0:
        eta = 1+(abs(l)+h+1)/(-u)
    elif u:
        eta = -l/(2*u)
    else:
        eta = (h+1)/(-l)
    t = r/m+2*eta*K*ha/m
    # This inequality uses |h_event|<=1, and t may be any real number.
    value = (1+eta)*aa-t*ha/K+(rr-2*t*r+t*t*m)/(4*eta*K**2)
    assert eta > 0 and value == l+u*eta+h/eta and value < 0
    return dict(center=t, eta=eta, price=value)
