"""Staged common direct/inverse response algebra, not an active model level.

P is the symmetric root Gram matrix used by ``data.rational_root_Gram``
(diagonal 2 on long roots and 1 on short B/F roots), not the unit Gram.
For the SAME attachment matrix U, M[k] = U.T P**k U.  In particular M[-1]
is the existing component response after the matching root rescaling.

This module supplies uniform symbolic inverse kernels and small PSD blocks.
It neither registers a constraint family nor exports a solver input.  Every
entry must first be tied to complete common marked-component schemas; free
new matrix entries are not an asserted strengthening.  Scientific replay is
pending the serial lock currently held by the frozen GMP solve.
"""

from dataclasses import dataclass

from .polynomial import Poly, as_poly, var


@dataclass(frozen=True)
class KernelFraction:
    """An exact symbolic fraction on the stated integer parameter domain.

    Keeping the denominator explicit avoids a symbolic inverse and allows a
    future compiler to homogenize in t=1/n before clearing it.  Positivity of
    the denominator is part of the domain proof, not a numerical assertion.
    """

    numerator: Poly
    denominator: Poly
    parameter_domain: str

    def anchored_equation(self, response, amplitude_product=1):
        """Return denominator*response-amplitude_product*numerator."""
        return (self.denominator * as_poly(response)
                - as_poly(amplitude_product) * self.numerator)


def _fraction(numerator, denominator, domain):
    return KernelFraction(as_poly(numerator), as_poly(denominator), domain)


def ordered_chain_kernel(family, power, rank, lower_mark, upper_mark):
    """Return (P**power)[i,j] for ordered chain marks i<=j.

    The caller must retain the order and the full integer mark domain in its
    shared state.  B includes its short terminal node r in this formula;
    D chain marks run only through r-2.  These are formulas at all ranks,
    never a sampled list of diagrams.
    """
    r, i, j = map(as_poly, (rank, lower_mark, upper_mark))
    if family not in ("A", "B", "D") or power not in (-1, -2):
        raise ValueError("Expected A/B/D and inverse power -1 or -2")
    if family == "A":
        h = r + 1
        domain = "integer r>=1, 1<=i<=j<=r; h=r+1>0"
        if power == -1:
            return _fraction(i * (h-j), h, domain)
        return _fraction(i*(h-j)*(h*h-i*i-(h-j)**2+1), 6*h, domain)
    if family == "B":
        domain = "integer r>=2, 1<=i<=j<=r (r is short terminal)"
        if power == -1:
            return _fraction(i, 1, domain)
        return _fraction(i*(3*j*(2*r-j+1)-(i*i-1)), 6, domain)
    domain = "integer r>=4, 1<=i<=j<=r-2 (chain nodes)"
    if power == -1:
        return _fraction(i, 1, domain)
    return _fraction(i*(3*j*(2*r-j-2)-(i*i-1)), 6, domain)


def d_chain_leaf_kernel(power, rank, chain_mark):
    """Either of the two D leaves against a chain node."""
    r, i = map(as_poly, (rank, chain_mark))
    domain = "integer r>=4, 1<=i<=r-2; leaf is either fork leaf"
    if power == -1:
        return _fraction(i, 2, domain)
    if power == -2:
        return _fraction(i*(3*(r-1)**2-i*i+1), 12, domain)
    raise ValueError("Expected inverse power -1 or -2")


def d_leaf_kernel(power, rank, *, same_leaf):
    """D fork leaf pair; the shared state must identify actual leaf identity."""
    if type(same_leaf) is not bool:
        raise TypeError("Leaf equality must be a resolved schema predicate")
    r = as_poly(rank)
    domain = "integer r>=4; same actual fork leaf" if same_leaf else (
        "integer r>=4; distinct actual fork leaves")
    if power == -1:
        return _fraction(r if same_leaf else r-2, 4, domain)
    if power == -2:
        numerator = r*(2*r*r-6*r+7)
        return _fraction(numerator if same_leaf else numerator-6, 24, domain)
    raise ValueError("Expected inverse power -1 or -2")


def _checked_moments(moments):
    if set(moments) != {-2, -1, 0, 1, 2}:
        raise ValueError("All FIVE common operator moments are required")
    order = len(moments[0])
    if order < 1:
        raise ValueError("At least one boundary port is required")
    result = {}
    for power, matrix in moments.items():
        if len(matrix) != order or any(len(row) != order for row in matrix):
            raise ValueError("Operator moments must have one common square order")
        value = [[as_poly(entry) for entry in row] for row in matrix]
        if any(value[i][j] != value[j][i]
               for i in range(order) for j in range(i)):
            raise ValueError("Operator moment matrix is not symbolically symmetric")
        result[power] = value
    return result, order


def _linear_matrix(order, *terms):
    return [[sum((as_poly(scale)*matrix[i][j] for scale, matrix in terms),
                 as_poly(0)) for j in range(order)] for i in range(order)]


def _block_matrix(blocks):
    order = len(blocks[0][0])
    return [[entry for block in block_row for entry in block[i]]
            for block_row in blocks for i in range(order)]


def anchored_resolvent_cones(zeroth, direct, inverse):
    """Small first stage: S=U.T U, A=U.T P U, Q=U.T P^-1 U.

    The two PSD blocks use no inverse-square coordinates.  The first is the
    P-weighted Gram of [U,P^-1 U], and the second uses P<4I.  Together they
    imply 4Q-S>=0 by a constant congruence and addition.  The inputs must be
    anchored to one common marked diagram; this function does not invent a
    realization for arbitrary matrices.
    """
    # Reuse the shape and symmetry checks without requiring new coordinates.
    moments, s = _checked_moments({-2: inverse, -1: inverse, 0: zeroth,
                                   1: direct, 2: direct})
    S, A, Q = moments[0], moments[1], moments[-1]
    return {
        "anchored_resolvent_gram": _block_matrix([[A, S], [S, Q]]),
        "anchored_direct_spectral_budget": _linear_matrix(s, (4, S), (-1, A)),
    }


def extend_marked_component(domain, sides):
    """Stage the minimal response family on an EXISTING component domain.

    All old variables, equations and cones remain in ``domain``.  New Boolean
    predicates resolve mark coincidence/adjacency and the B/D terminal chain
    nodes for every symbolic rank.  Fixed exceptional components retain the
    same complete node-amplitude arrays.  M0 and M1 are substituted signed
    polynomials, never new nonnegative matrix-entry variables.

    The new integer-distance gaps are necessary outer constraints, not an
    assertion that relaxed positions are integral.  Calling this function is
    NOT registration, a complete-model lift replay or solver authorization.
    """
    from . import data

    if sides not in (2, 3, 4):
        raise ValueError("Expected the retained residual, triangle or quadrilateral profile")
    if hasattr(domain, "operator_response_stage"):
        raise ValueError("Operator response extension has already been added")
    required = {"t", "white_rank", "dihedral_parameter"}
    required.update("white_type_"+name for name in
                    ("A", "B", "D", "E6", "E7", "E8", "F4", "H3", "H4", "I2"))
    for i in range(sides):
        required.update(f"{stem}{i}" for stem in ("amplitude", "position", "chain", "leaf1_", "leaf2_"))
        required.update(f"node_amplitude{i}_{p}" for p in range(8))
        required.update(f"component_response_{i}_{j}" for j in range(i, sides))
        required.update(f"minimum{i}_{j}" for j in range(i+1, sides))
    if not required <= domain.variables:
        raise ValueError("Missing common marked-component coordinates: "
                         + str(sorted(required-domain.variables)))
    t, R = var("t"), var("white_rank")
    family = lambda name: var("white_type_" + name)
    b = [var(f"amplitude{i}") for i in range(sides)]
    x = [var(f"position{i}") for i in range(sides)]
    chain = [var(f"chain{i}") for i in range(sides)]
    leaf = [[var(f"leaf{k}_{i}") for i in range(sides)] for k in (1, 2)]
    z = [[var(f"node_amplitude{i}_{p}") for p in range(8)]
         for i in range(sides)]
    same, adjacent = {}, {}
    for i in range(sides):
        same[i, i], adjacent[i, i] = chain[i], as_poly(0)
        for j in range(i + 1, sides):
            tag = f"operator_chain_{i}_{j}"
            eq = domain.variable(tag + "_same", boolean=True)
            adj = domain.variable(tag + "_adjacent", boolean=True)
            both = chain[i] * chain[j]
            distance = x[i] + x[j] - 2*var(f"minimum{i}_{j}")
            domain.ge(tag + "_exclusive_support", both-eq-adj)
            domain.eq(tag + "_coincidence", eq*(x[i]-x[j]))
            domain.eq(tag + "_unit_distance", adj*(distance-t))
            domain.ge(tag + "_integer_gap", both*distance-t*adj-2*t*(both-eq-adj))
            same[i, j] = same[j, i] = eq
            adjacent[i, j] = adjacent[j, i] = adj
    terminals = {}
    for kind, offset in (("B", 1), ("D", 2)):
        terminals[kind] = []
        for i in range(sides):
            tag = f"operator_{kind}_terminal{i}"
            end = domain.variable(tag, boolean=True)
            eligible = family(kind)*chain[i]
            domain.ge(tag + "_support", eligible-end)
            domain.eq(tag + "_position", end*(R-offset*t-x[i]))
            domain.ge(tag + "_other_gap", (eligible-end)*(R-(offset+1)*t-x[i]))
            terminals[kind].append(end)
    # One exact golden parameter where an H component is active; zero otherwise.
    h = family("H3") + family("H4")
    phi_name = "operator_golden_parameter"
    phi = domain.variable(phi_name)
    domain.upper_bounds[phi_name] = 2
    domain.eq("operator_golden_support", phi*(1-h))
    domain.eq("operator_golden_equation", phi*phi-phi-h)
    domain.ge("operator_golden_positive_branch", phi-h)

    fixed = {}
    for name, rank in (("E6", 6), ("E7", 7), ("E8", 8), ("F4", 4)):
        fixed[name] = data.rational_root_Gram(name[0], rank)
    for name, rank in (("H3", 3), ("H4", 4)):
        P = [[as_poly(2*int(p == q)-int(abs(p-q) == 1))
              for q in range(rank)] for p in range(rank)]
        P[0][1] = P[1][0] = -phi
        fixed[name] = P
    c = var("dihedral_parameter")
    fixed["I2"] = [[as_poly(2), -2*c], [-2*c, as_poly(2)]]
    S = [[None]*sides for _ in range(sides)]
    A = [[None]*sides for _ in range(sides)]
    for i in range(sides):
        for j in range(i, sides):
            leaf_same = leaf[0][i]*leaf[0][j] + leaf[1][i]*leaf[1][j]
            s = b[i]*b[j]*(same[i, j] + leaf_same)
            s += sum((z[i][p]*z[j][p] for p in range(8)), as_poly(0))
            terminal_edges = (terminals["B"][i]*leaf[0][j]
                              + leaf[0][i]*terminals["B"][j])
            terminal_edges += (terminals["D"][i]*(leaf[0][j]+leaf[1][j])
                               + (leaf[0][i]+leaf[1][i])*terminals["D"][j])
            a = b[i]*b[j]*(2*same[i, j]+2*leaf_same
                           - family("B")*leaf[0][i]*leaf[0][j]
                           - adjacent[i, j] - terminal_edges)
            for name, P in fixed.items():
                a += family(name)*sum((z[i][p]*as_poly(P[p][q])*z[j][q]
                                       for p in range(len(P)) for q in range(len(P))),
                                      as_poly(0))
            S[i][j] = S[j][i] = s
            A[i][j] = A[j][i] = a
    Q = [[var(f"component_response_{min(i,j)}_{max(i,j)}")
          for j in range(sides)] for i in range(sides)]
    for label, matrix in anchored_resolvent_cones(S, A, Q).items():
        domain.matrix(label, matrix)
    # No Cartesian monomial expansion is requested here.  Matrix entries use
    # the same occupation registry; a later closure audit chooses multipliers.
    domain.operator_response_stage = {
        "matrices": ("anchored_resolvent_gram", "anchored_direct_spectral_budget"),
        "same_component_and_marks": True,
        "inverse_response_is_existing_Q": True,
        "new_signed_entry_variables": False,
        "scientific_replay": "PENDING_SERIAL_LOCK",
        "full_global_independence": "NOT_ESTABLISHED",
    }
    return {0: S, 1: A, -1: Q}


def common_operator_cones(moments, *, inverse_scale=1):
    """Return necessary PSD blocks for an ANCHORED common operator system.

    For classified spherical P, the diagram is bipartite and diag(P)<=2I.
    If J is its bipartition signature, JPJ=2diag(P)-P, so
    4I-P=JPJ+(4I-2diag(P))>0.  Thus 0<P<4I at every rank and label.

    ``inverse_scale`` is an optional common polynomial sigma, e.g. t=1/n:
    the mixed block is the Gram of [U,PU,sigma*P^-1 U].  No boundedness of
    an inverse moment is assumed, and sigma=0 proves no inverse-rank fact.
    The unscaled resolvent budget is retained even at such closure points.
    """
    M, s = _checked_moments(moments)
    sigma = as_poly(inverse_scale)
    linear = lambda *terms: _linear_matrix(s, *terms)
    scaled = lambda coefficient, matrix: linear((coefficient, matrix))
    # One shared Gram factor: [U, P U, sigma P^-1 U].
    mixed = _block_matrix([
        [M[0], M[1], scaled(sigma, M[-1])],
        [M[1], M[2], scaled(sigma, M[0])],
        [scaled(sigma, M[-1]), scaled(sigma, M[0]),
         scaled(sigma*sigma, M[-2])],
    ])
    # F=[U,sigma P^-1 U], with localizers P, 4I-P and P(4I-P).
    positive = _block_matrix([
        [M[1], scaled(sigma, M[0])],
        [scaled(sigma, M[0]), scaled(sigma*sigma, M[-1])],
    ])
    upper = _block_matrix([
        [linear((4, M[0]), (-1, M[1])),
         linear((4*sigma, M[-1]), (-sigma, M[0]))],
        [linear((4*sigma, M[-1]), (-sigma, M[0])),
         linear((4*sigma*sigma, M[-2]), (-sigma*sigma, M[-1]))],
    ])
    interval = _block_matrix([
        [linear((4, M[1]), (-1, M[2])),
         linear((4*sigma, M[0]), (-sigma, M[1]))],
        [linear((4*sigma, M[0]), (-sigma, M[1])),
         linear((4*sigma*sigma, M[-1]), (-sigma*sigma, M[0]))],
    ])
    return {
        "common_direct_inverse_gram": mixed,
        "positive_operator_localizer": positive,
        "upper_spectral_localizer": upper,
        "spectral_interval_localizer": interval,
        "unscaled_resolvent_budget": linear((4, M[-1]), (-1, M[0])),
    }
