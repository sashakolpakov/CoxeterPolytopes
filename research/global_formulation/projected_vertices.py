"""Scalar vertex interfaces for a small dimension-57 necessary-data LP.

This module uses the complete vertex domains, not a list of vertex forests.
An actual finite vertex or complete product cusp gives the same pointwise
feature/port values as :mod:`vertices`.  Integration gives the affine forms
returned here.  Domain inequalities and fixed rational PSD support directions
are necessary scalar conditions; they do not retain the parent's full cones.

``add_vertices`` registers Measures but scalarizes them itself.  Its caller
must assemble ``conic.model`` from the Program's existing rows and registries;
calling ``Program.compile`` afterward would prepare these domains again and
add the full SDP instead of this LP.  Register every additional local polynomial
before the final monomial closure, or close again if the interface is enlarged.

The two proposed Rademacher/uniform cusp inequalities are intentionally absent.
Consequently a before/after face-row comparison has the same vertex baseline.
No feasibility, exact projection equality, or bound improvement is asserted.
"""

from fractions import Fraction as F
from itertools import combinations

from . import conic, data, strengthening, vertices
from .polynomial import as_poly, var


def direct_columns(finite_domain):
    """Original adjacent marked-pair counts in the parent's vertex units.

    A finite spherical forest has n-k graph edges, hence t^3(1-k/n)
    after division by n^4.  At a cusp, every affine graph edge in a factor
    of order r+1 occurs in V/(r+1) link edges.  Here V is the product of
    the factor orders, already absorbed in the parent's ideal measure.
    Dividing by V*n^2 gives the ideal expression below.  Affine A1 has
    one unordered graph edge; affine A_r for r>=2 is a cycle.  The other
    complete affine families are trees.
    """
    t = var("t")
    component_fraction = sum((var(name) for name in finite_domain.integer_counts), as_poly(0))
    finite = t**3 * (1-component_fraction)
    ideal = as_poly(0)
    for kind, rank in data.affine_types():
        edges = rank+1 if kind == "A" and rank >= 2 else rank
        ideal += F(edges, rank+1)*var(f"u_{kind}{rank}")
    ideal += var("tail_A_count")
    for kind in ("B", "C", "D"):
        ideal += var(f"tail_{kind}_count")-var(f"tail_{kind}_reciprocal")
    return finite, t*ideal


def _matrix_supports(program, measure, label, matrix):
    """Keep diagonal and e_i +/- e_j necessary supports, all over Q."""
    for i, row in enumerate(matrix):
        program.ge(f"{measure.name}_{label}_diagonal{i}", measure.linear(row[i]))
    for i, j in combinations(range(len(matrix)), 2):
        diagonal = matrix[i][i]+matrix[j][j]
        for sign, suffix in ((1, "plus"), (-1, "minus")):
            program.ge(f"{measure.name}_{label}_{suffix}{i}_{j}",
                       measure.linear(diagonal+2*sign*matrix[i][j]))


def _scalarize(program, measure, feature_columns, ports, direct, *, ideal):
    """Register all local expressions before one complete bound closure."""
    domain = measure.domain
    result = {name: measure.linear(q) for name, q in feature_columns.items()}
    result.update({name: measure.linear(q) for name, q in ports.items()})
    result["direct"] = measure.linear(direct)
    result["mass"] = measure.linear(1)
    program.ge(measure.name+"_mass", result["mass"])
    program.ge(measure.name+"_direct_nonnegative", result["direct"])
    program.ge(measure.name+"_direct_corner_capacity",
               conic.plus(result["phi0"], conic.times(-1, result["direct"])))

    # These are ALL original scalar domain rows, including the contextual
    # feature guards, affine rank/tail conditions and both height variances.
    for label, expression in domain.equations:
        program.eq(measure.name+"_"+label, measure.linear(expression))
    for label, expression in domain.inequalities:
        program.ge(measure.name+"_"+label, measure.linear(expression))
    for name in sorted(domain.variables):
        x = var(name)
        program.ge(measure.name+"_nonnegative_"+name, measure.linear(x))
        if name in domain.bounded:
            program.ge(measure.name+"_upper_"+name,
                       measure.linear(domain.upper_bounds[name]-x))

    for label, matrix in domain.matrices:
        _matrix_supports(program, measure, label, matrix)
    # Every listed basis is local to this same vertex measure.  Reduce fixed
    # dimension and Boolean duplicates before forming these scalar supports.
    for label, basis in domain.bases:
        distinct = {}
        for original in basis:
            q = measure.reduce(original)
            if q:
                distinct.setdefault(conic.canonical(q), q)
        reduced = list(distinct.values())
        _matrix_supports(program, measure, "moment_"+label,
                         [[a*b for b in reduced] for a in reduced])

    if ideal:
        # L((b-a)^2)>=0 connects first and second height moments.  Otherwise
        # a scalar LP could use a large L(b) with an unrelated tiny L(b^2)
        # in the variance bounds.  All a are fixed rational support points;
        # these are supporting rows, not an exact Jensen/PSD replacement.
        b = var("absolute_height")
        for k in range(17):
            anchor = F(k, 32)
            program.ge(f"{measure.name}_height_square_tangent{k}",
                       measure.linear((b-anchor)**2))

    # Closing after the full interface and all support rows also bounds high
    # monomials created by guards, population factorials and Gram diagonals.
    # It introduces divisors until fixed point; first-moment boxes alone
    # would leave those contextual/cross moments incorrectly unconstrained.
    measure.close_positive_monomials()
    return result


def add_vertices(program, n):
    """Return (finite, ideal) feature/port/direct affine-form dictionaries.

    This implementation has the deliberately narrow fixed scope n=57 and
    e=0.  It reuses every complete type and symbolic unbounded-rank tail in
    ``vertices``.  Both before/after variants must call this same function.
    Level-2 population scalar rows and rational supports of its localizers
    are included.  Cusp replacement inequalities and full PSD cones are not.
    """
    if type(n) is not int or n != 57:
        raise ValueError("This projected vertex interface is frozen at dimension 57")
    tables = data.intrinsic_tables()
    finite_domain, finite_features, finite_ports = vertices.finite_domain(n, "odd", tables)
    ideal_domain, ideal_features, ideal_ports = vertices.ideal_domain(n, tables, "odd")
    domains = (finite_domain, ideal_domain)
    for domain in domains:
        # Substitution precedes every registration of a moment or affine row.
        domain.fixed.update(t=F(1, n), e=F(0))
        strengthening.enrich(domain, 2)
    # This original scalar inequality is a pointwise box as well.  Retaining
    # it in the bound registry propagates 0<=b<=1/2 to every height monomial,
    # rather than only to its first moment.
    ideal_domain.upper_bounds["absolute_height"] = F(1, 2)
    direct_finite, direct_ideal = direct_columns(finite_domain)
    finite_measure = program.measure("projected_finite_vertices", finite_domain, n*n)
    ideal_measure = program.measure("projected_ideal_vertices", ideal_domain, n)
    finite = _scalarize(program, finite_measure, finite_features, finite_ports,
                        direct_finite, ideal=False)
    ideal = _scalarize(program, ideal_measure, ideal_features, ideal_ports,
                       direct_ideal, ideal=True)
    return finite, ideal
