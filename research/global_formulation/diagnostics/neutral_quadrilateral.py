"""Exact local face-feature diagnostic, not a global feasibility witness.

The coordinating process owns execution. Supporting-diagram completion,
vertex incidence and actual Coxeter realizability are outside this check.
"""
from fractions import Fraction as F

from .. import conic, data, faces, strengthening
from ..polynomial import as_poly, monomials


def _value(polynomial, point):
    answer = F(0)
    for monomial, coefficient in as_poly(polynomial).items():
        term = coefficient
        for name in monomial:
            term *= point[name]
        answer += term
    return answer


def check_domain(domain, point):
    """Check all exact pointwise domain conditions; raise on any failure.

    Coordinates use mathematical variables before compiler units. Extra
    coordinates are allowed, for reuse of a common state. The returned
    dictionary contains JSON-safe exact values only.
    """
    missing = domain.variables-set(point)
    if missing:
        raise ValueError("Missing domain coordinates: "+repr(sorted(missing)))
    for name in sorted(domain.variables):
        if not isinstance(point[name], (int, F)):
            raise ValueError("Non-rational domain coordinate: "+name)
        value = F(point[name])
        if value < 0:
            raise ValueError("Negative domain coordinate: "+name)
        if name in domain.bounded and value > domain.upper_bounds[name]:
            raise ValueError("Domain upper bound failed: "+name)
        if name in domain.boolean and value not in (F(0), F(1)):
            raise ValueError("Domain Boolean restriction failed: "+name)
        if name in domain.fixed and value != F(domain.fixed[name]):
            raise ValueError("Domain fixed coordinate failed: "+name)
    for name, polynomial in domain.equations:
        if _value(polynomial, point):
            raise ValueError("Domain equality failed: "+name)
    inequalities = []
    for name, polynomial in domain.inequalities:
        value = _value(polynomial, point)
        if value < 0:
            raise ValueError("Domain inequality failed: "+name)
        inequalities.append(dict(name=name, value=str(value)))
    matrices = []
    for name, matrix in domain.matrices:
        evaluated = [[_value(entry, point) for entry in row] for row in matrix]
        matrices.append(dict(name=name, order=len(matrix),
            exact_psd_pivots=[str(v) for v in conic.psd_pivots(evaluated)]))
    return dict(domain=domain.name, variables_checked=len(domain.variables),
        equalities_checked=len(domain.equations),
        inequalities_checked=len(domain.inequalities),
        inequality_values=inequalities, matrices=matrices,
        point={name: str(F(point[name])) for name in sorted(domain.variables)})


def check():
    """Exhibit the rational face and neutral-channel Dirac assignments."""
    domain = faces.face_domain(4, 58)
    strengthening.enrich(domain, 2)
    point = dict(t=F(1, 58), e=F(1), opposite0=F(3, 2), opposite1=F(3, 2))
    for i in range(4):
        point.update({f"c{i}": F(1, 4), f"h{i}": F(1, 2),
            f"inverse_h{i}": F(2), f"finite_gap_inverse{i}": F(4, 3),
            f"eta{i}": F(0), f"right{i}": F(0), f"chi{i}": F(0)})
    face_check = check_domain(domain, point)
    corner = faces.corner_domain(58, 0, angle=True)
    strengthening.enrich(corner, 2)
    neutral = dict(t=F(1, 58), e=F(1), c=F(1, 4), eta=F(0), right=F(0), chi=F(0))
    neutral_check = check_domain(corner, neutral)
    shared_checks = 0
    for i in range(4):
        rename = {name: name+str(i) for name in ("c", "eta", "right", "chi")}
        for polynomial in monomials(("t", "e", "c", "eta", "right", "chi"), 2):
            if _value(polynomial.rename(rename), point) != _value(polynomial, neutral):
                raise ValueError("Shared corner Dirac moment mismatch")
            shared_checks += 1
    atom_group_checks = 0
    for _ in range(4):
        for polynomial in monomials(("t", "e"), 2):
            if _value(polynomial, neutral) != _value(polynomial, point):
                raise ValueError("Neutral atom/group Dirac moment mismatch")
            atom_group_checks += 1
    atom0 = data.atoms()[0]
    if tuple(atom0) != (F(1),)+(F(0),)*25:
        raise ValueError("The intrinsic neutral atom changed")
    return dict(schema="coxeter-neutral-quadrilateral-local-diagnostic-v1",
        status="EXACT_LOCAL_FACE_AND_NEUTRAL_MARGINALS_PASS",
        dimension=58, face_mass="1", neutral_atom_mass_per_corner="1",
        face_domain=face_check, neutral_corner_domain=neutral_check,
        shared_corner_moments_checked=shared_checks,
        neutral_atom_group_moments_checked=atom_group_checks,
        intrinsic_face_feature_total=[str(4*v) for v in atom0],
        face_weight_when_a0_is_zero="0", required_quadrilateral_weight="1",
        implied_quadrilateral_weight_claim_refuted_for_this_local_subsystem=True,
        full_supporting_star_constraints_checked=False,
        full_vertex_incidence_or_global_model_checked=False,
        actual_coxeter_polytope_claimed=False, global_bound_changed=False)
