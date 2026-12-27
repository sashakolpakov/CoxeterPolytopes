"""Prepared exact regressions for the staged operator response extension.

Not executed while GMP owns formal/.proof-batches/exclusive.lock.  Run this
module only through the serial scientific watchdog.  Finite fixtures test the
implementation; the all-rank argument is in operator_response_derivation.md.
"""

from fractions import Fraction as F
from copy import deepcopy
import unittest

from . import conic, data, moments, operator_responses as response, white_profiles
from .polynomial import Poly, as_poly, var


def legacy_close_positive_monomials(self):
    # Frozen PRE-OPT reference: this is the original implementation, not a
    # call through the production scheduler being compared with it.
    # Every local variable is nonnegative. Only bounded factors are
    # removed in upper inequalities; unbounded geometry is never boxed.
    done = set()
    while set(self.moments)-done:
        m = min(set(self.moments)-done, key=lambda a: (len(a), a)); done.add(m)
        if not m:
            continue
        expression = Poly({m: 1})
        self.program.ge(f"{self.name}_monomial_positive_{len(done)}", self.linear(expression))
        for v in sorted(set(m) & self.domain.bounded):
            remaining = list(m); remaining.remove(v)
            self.program.ge(f"{self.name}_monomial_upper_{len(done)}_{v}",
                conic.plus(conic.times(self.domain.upper_bounds[v], self.linear(Poly({tuple(remaining): 1}))),
                    conic.times(-1, self.linear(expression))))


def positive_closure_fixture(case):
    """Tiny full compilers with deliberately non-static monomial registries."""
    program = moments.Program()
    if case == "new_divisors_preempt_pending_high_degree":
        domain = moments.dimension_domain(case, 57)
        domain.fixed.update(t=F(1, 57), e=F(0))
        a, b, c = (domain.variable(name) for name in ("a", "b", "c"))
        domain.upper_bounds.update(a=F(3, 2), b=F(5, 3), c=F(7, 4))
        u, v = (domain.variable(name, bounded=False) for name in ("u", "v"))
        domain.eq("local_source_identity", u-a)
        measure = program.measure("dynamic_divisors", domain, mass_scale=F(7, 3))
        program.eq("source_two_high_products", conic.plus(
            measure.linear(a*b*c*u), conic.times(-F(5, 7), measure.linear(a*b*c*v)),
            conic.times(F(11, 13), measure.linear(a*u))))
    elif case == "boolean_fixed_quotient_and_coupled_measures":
        domain = moments.dimension_domain(case, 57)
        flag = domain.variable("flag", boolean=True)
        x, y = (domain.variable(name) for name in ("x", "y"))
        domain.upper_bounds.update(x=F(4, 3), y=F(5, 4))
        u = domain.variable("u", bounded=False)
        fixed = domain.variable("fixed_value")
        domain.fixed["fixed_value"] = F(2, 3)
        domain.eq("pointwise_flag_identity", flag*(x-y))
        domain.ge("source_mixed_products",
                  fixed**2*flag**3*x*y*u**3 + var("t")**2*var("e")**2*flag*x*y*u**2)
        domain.equation_closure = True
        domain.equation_multiplier_degree = 2
        first = program.measure("zeta_measure", domain, mass_scale=F(13, 7))
        other = moments.dimension_domain("coupled_second", 57)
        other.fixed.update(t=F(1, 57), e=F(0))
        gate = other.variable("gate", boolean=True)
        bounded = other.variable("bounded")
        other.upper_bounds["bounded"] = F(9, 5)
        unbounded = other.variable("unbounded", bounded=False)
        other.eq("pointwise_gate_identity", gate*(bounded-F(1, 3)))
        other.equation_closure = True
        other.equation_multiplier_degree = 2
        second = program.measure("alpha_measure", other, mass_scale=F(11, 5))
        # Register the second measure's source moment first; neither registry
        # insertion nor final measure order may be silently sorted together.
        program.eq("coupled_second_measure_first", conic.plus(
            conic.times(2, second.linear(gate*bounded*unbounded**2)),
            conic.times(-3, first.linear(flag*x*u**2))))
        program.eq("coupled_first_measure_second", conic.plus(
            first.linear(var("t")*var("e")*flag*x*y*u**2),
            conic.times(-F(17, 11), second.linear(bounded*unbounded))))
    elif case == "empty_key_zero_bound_and_repeated_closure":
        domain = moments.dimension_domain(case, 57)
        domain.fixed.update(t=F(1, 57), e=F(0))
        zero, b = (domain.variable(name) for name in ("a_zero", "b"))
        domain.upper_bounds.update(a_zero=F(0), b=F(3, 2))
        fixed = domain.variable("fixed_value")
        domain.fixed["fixed_value"] = F(1, 3)
        domain.eq("fixed_source_identity", fixed-F(1, 3))
        measure = program.measure("initially_no_constant", domain, mass_scale=F(5, 7))
        program.eq("source_before_prepare", conic.plus(
            measure.linear(zero), conic.times(-F(3, 2), measure.linear(b))))
        # At this invocation neither prepare() nor a constant source term has
        # registered (). The zero upper coefficient still calls linear(1),
        # registering () and counting it before the old pending b monomial.
        measure.close_positive_monomials()
        # Program.compile() subsequently invokes closure again, exercising
        # fresh local scheduler bookkeeping on an already expanded registry.
    else:
        raise ValueError("Unknown positive-monomial closure fixture")
    return program.compile(dict(compiler_fixture=case))


def value(polynomial, point=None):
    point = {} if point is None else point
    total = F(0)
    for monomial, coefficient in polynomial.items():
        term = coefficient
        for name in monomial:
            term *= point[name]
        total += term
    return total


def matrix_value(matrix, point=None):
    return [[value(entry, point) for entry in row] for row in matrix]


def product(left, right):
    return [[sum((a*b for a, b in zip(row, column, strict=True)), F(0))
             for column in zip(*right)] for row in left]


def transpose(matrix):
    return list(map(list, zip(*matrix)))


def fraction_value(kernel):
    return value(kernel.numerator) / value(kernel.denominator)


def component_fixture(sides, positions):
    """Rational A3 component, including repeated marks and unused ports."""
    domain = white_profiles.component_domain(sides, 57, None, False)
    old = deepcopy(vars(domain))
    response.extend_marked_component(domain, sides)
    point = {name: F(0) for name in domain.variables}
    t = F(1, 57)
    point.update(t=t, white_rank=3*t, white_type_A=F(1),
                 dihedral_parameter=F(1, 2))
    K = white_profiles.inverse(data.rational_root_Gram("A", 3))
    for i, p in enumerate(positions):
        active = F(p != 0)
        point.update({f"attach{i}": active, f"amplitude{i}": active,
                      f"chain{i}": active, f"position{i}": p*t,
                      f"edge_square{i}": active/2})
    for i, p in enumerate(positions):
        for j in range(i, sides):
            q = positions[j]
            point[f"component_response_{i}_{j}"] = K[p-1][q-1] if p and q else F(0)
            if i != j:
                point[f"minimum{i}_{j}"] = min(p, q)*t
                point[f"order{i}_{j}"] = F(p <= q)
                point[f"operator_chain_{i}_{j}_same"] = F(bool(p and q and p == q))
                point[f"operator_chain_{i}_{j}_adjacent"] = F(bool(p and q and abs(p-q) == 1))
    return domain, point, old


class OperatorResponseChecks(unittest.TestCase):
    def test_dynamic_positive_closure_preserves_full_compiler_bytes(self):
        """A scheduler change must preserve the exact serialized SDP, not counts.

        Newly created divisors are processed immediately in (degree,lex)
        priority. Tracking ge calls also detects a static one-pass substitute
        even where cone deduplication might otherwise hide missing processing.
        All monkeypatches are restored on assertion/compilation exceptions.
        """
        current = moments.Measure.close_positive_monomials

        def compile_with(case, implementation):
            traces = []

            def tracked(measure):
                before = tuple(measure.moments)
                processed, labels = [], []
                original_ge = measure.program.ge
                had_override = "ge" in measure.program.__dict__
                old_override = measure.program.__dict__.get("ge")

                def record_ge(name, expression):
                    if name.startswith(measure.name+"_monomial_positive_"):
                        self.assertEqual(len(expression), 1)
                        coordinate = next(iter(expression))
                        inverse = {v: m for m, v in measure.moments.items()}
                        processed.append(inverse[coordinate])
                        labels.append(name)
                    return original_ge(name, expression)

                measure.program.ge = record_ge
                try:
                    implementation(measure)
                finally:
                    if had_override:
                        measure.program.ge = old_override
                    else:
                        del measure.program.__dict__["ge"]
                new = set(measure.moments)-set(before)
                self.assertTrue(new-{()} <= set(processed),
                                "Newly created nonconstant monomials must also be processed")
                traces.append(dict(measure=measure.name, before=before,
                                   new=tuple(sorted(new, key=lambda m: (len(m), m))),
                                   processed=tuple(processed), labels=tuple(labels),
                                   after=tuple(measure.moments)))

            original = moments.Measure.close_positive_monomials
            moments.Measure.close_positive_monomials = tracked
            try:
                compiled = positive_closure_fixture(case)
            finally:
                moments.Measure.close_positive_monomials = original
            return compiled, traces

        cases = ("new_divisors_preempt_pending_high_degree",
                 "boolean_fixed_quotient_and_coupled_measures",
                 "empty_key_zero_bound_and_repeated_closure")
        for case in cases:
            with self.subTest(case=case):
                expected, reference_trace = compile_with(case, legacy_close_positive_monomials)
                actual, current_trace = compile_with(case, current)
                # Includes variable IDs/order, cone names/entries/order,
                # equality labels/divisors and all moment/closure metadata.
                self.assertEqual(conic.canonical(actual), conic.canonical(expected))
                self.assertEqual(current_trace, reference_trace)
                self.assertTrue(any(trace["new"] for trace in current_trace),
                                "Fixture must create new moments during closure")
                if case == cases[0]:
                    trace = current_trace[0]
                    self.assertNotIn(("b", "u"), trace["before"])
                    self.assertIn(("b", "u"), trace["new"])
                    self.assertIn(("a", "b", "c", "v"), trace["before"])
                    self.assertLess(trace["processed"].index(("b", "u")),
                                    trace["processed"].index(("a", "b", "c", "v")))
                    self.assertTrue(any(len(b) < len(a) for a, b in
                                        zip(trace["processed"], trace["processed"][1:])))
                    self.assertFalse(any(name.endswith("_u") or name.endswith("_v")
                                         for name in (b["name"] for b in actual["blocks"])
                                         if "_monomial_upper_" in name))
                elif case == cases[1]:
                    self.assertEqual([trace["measure"] for trace in current_trace],
                                     ["zeta_measure", "alpha_measure"])
                    first = current_trace[0]
                    self.assertIn(("flag", "u", "u", "u"), first["new"])
                    for monomial in first["after"]:
                        self.assertNotIn("fixed_value", monomial)
                        self.assertLessEqual(monomial.count("flag"), 1)
                        self.assertLessEqual(monomial.count("e"), 1)
                        if "e" in monomial:
                            self.assertNotIn("t", monomial)
                    self.assertEqual(actual["metadata"]["equality_labels"][:2],
                                     ["coupled_second_measure_first", "coupled_first_measure_second"])
                    self.assertEqual(actual["metadata"]["measure_mass_scales"],
                                     {"zeta_measure": F(13, 7), "alpha_measure": F(11, 5)})
                else:
                    self.assertEqual(len(current_trace), 2)
                    precompile = current_trace[0]
                    self.assertNotIn((), precompile["before"])
                    self.assertIn((), precompile["new"])
                    self.assertEqual(precompile["processed"], (("a_zero",), ("b",)))
                    self.assertEqual(precompile["labels"],
                                     ("initially_no_constant_monomial_positive_1",
                                      "initially_no_constant_monomial_positive_3"))
        self.assertIs(moments.Measure.close_positive_monomials, current)

    def test_complete_family_direct_anchor_algebra(self):
        """Check anchoring branches, separately from geometric local lifts.

        Arbitrary marked U in this test need not satisfy edge-label or corner
        budgets.  We compare S/A with the original P; this is an algebra test,
        not an assertion that all chosen stars are geometric configurations.
        H uses one symbolic alpha on both sides of the exact comparison.
        """
        fixtures = (("A", 1, (0, 0, 0, 0)),
                    ("A", 2, (0, 1, 0, 1)),
                    ("A", 4, (0, 1, 3, 0)),
                    ("B", 3, (0, 1, 2, 2)),
                    ("D", 4, (0, 1, 2, 3)),
                    ("D", 6, (0, 3, 4, 5)),
                    ("E6", 6, (0, 1, 5, 0)),
                    ("E7", 7, (0, 1, 6, 0)),
                    ("E8", 8, (0, 1, 7, 0)),
                    ("F4", 4, (0, 1, 2, 3)),
                    ("H3", 3, (0, 1, 2, 0)),
                    ("H4", 4, (0, 1, 3, 0)),
                    ("I2", 2, (0, 1, 0, 1)))
        for family, rank, marks in fixtures:
            domain = white_profiles.component_domain(4, 57, None, False)
            anchored = response.extend_marked_component(domain, 4)
            point = {name: F(0) for name in domain.variables}
            point.update(t=F(1, 57), white_rank=F(rank, 57),
                         dihedral_parameter=F(4, 5))
            point["white_type_"+family] = F(1)
            classical = family in ("A", "B", "D")
            if family.startswith("H"):
                alpha = var("alpha")
                P = [[as_poly(2*int(i == j)-int(abs(i-j) == 1))
                      for j in range(rank)] for i in range(rank)]
                P[0][1] = P[1][0] = -alpha
                point["operator_golden_parameter"] = alpha
            elif family == "I2":
                P = [[F(2), -F(8, 5)], [-F(8, 5), F(2)]]
            else:
                P = data.rational_root_Gram(family[0], rank)
            chain_positions = []
            for i, p in enumerate(marks):
                short = family == "B" and p == rank-1
                first_leaf = family == "D" and p == rank-2
                second_leaf = family == "D" and p == rank-1
                is_chain = classical and not (short or first_leaf or second_leaf)
                chain_position = p+1 if is_chain else 0
                chain_positions.append(chain_position)
                point.update({f"attach{i}": F(1), f"amplitude{i}": F(1),
                              f"chain{i}": F(is_chain),
                              f"position{i}": F(chain_position, 57),
                              f"leaf1_{i}": F(short or first_leaf),
                              f"leaf2_{i}": F(second_leaf)})
                if not classical:
                    point[f"node_amplitude{i}_{p}"] = F(1)
                point[f"operator_B_terminal{i}"] = F(family == "B" and p == rank-2)
                point[f"operator_D_terminal{i}"] = F(family == "D" and p == rank-3)
            for i in range(4):
                for j in range(i+1, 4):
                    p, q = chain_positions[i], chain_positions[j]
                    point[f"minimum{i}_{j}"] = F(min(p, q), 57)
                    point[f"operator_chain_{i}_{j}_same"] = F(bool(p and q and p == q))
                    point[f"operator_chain_{i}_{j}_adjacent"] = F(bool(p and q and abs(p-q) == 1))
            S, A = matrix_value(anchored[0], point), matrix_value(anchored[1], point)
            for i, p in enumerate(marks):
                for j, q in enumerate(marks):
                    with self.subTest(family=family, i=i, j=j):
                        self.assertEqual(as_poly(S[i][j]), as_poly(int(p == q)))
                        self.assertEqual(as_poly(A[i][j]), as_poly(P[p][q]))

    def test_uniform_classical_kernel_implementations(self):
        """Exact inversion fixtures independently check the symbolic formulas."""
        for family, first_rank in (("A", 1), ("B", 2), ("D", 4)):
            for rank in range(first_rank, 10):
                P = data.rational_root_Gram(family, rank)
                K = white_profiles.inverse(P)
                powers = {-1: K, -2: product(K, K)}
                for power, expected in powers.items():
                    chain_end = rank-2 if family == "D" else rank
                    for i in range(1, chain_end+1):
                        for j in range(i, chain_end+1):
                            with self.subTest(family=family, rank=rank, power=power, i=i, j=j):
                                kernel = response.ordered_chain_kernel(family, power, rank, i, j)
                                self.assertEqual(fraction_value(kernel), expected[i-1][j-1])
                    if family == "D":
                        for i in range(1, rank-1):
                            kernel = response.d_chain_leaf_kernel(power, rank, i)
                            self.assertEqual(fraction_value(kernel), expected[i-1][-1])
                            self.assertEqual(fraction_value(kernel), expected[i-1][-2])
                        self.assertEqual(fraction_value(response.d_leaf_kernel(
                            power, rank, same_leaf=True)), expected[-1][-1])
                        self.assertEqual(fraction_value(response.d_leaf_kernel(
                            power, rank, same_leaf=False)), expected[-1][-2])

    def test_cones_on_shared_exact_matrices(self):
        """One U is reused for every power, including singular response blocks."""
        matrices = [data.rational_root_Gram(kind, rank) for kind, rank in
                    (("A", 1), ("A", 5), ("B", 3), ("D", 5),
                     ("E", 6), ("E", 7), ("E", 8), ("F", 4))]
        # Rational outer I2 parameter; spectral and Gram algebra are valid on
        # this SPD tree even though it is not asserted to be a Coxeter label.
        matrices.append([[F(2), -F(8, 5)], [-F(8, 5), F(2)]])
        for P in matrices:
            rank = len(P)
            U = [[F(i == 0), F(i == rank-1), F(0)] for i in range(rank)]
            K = white_profiles.inverse(P)
            identity = [[F(i == j) for j in range(rank)] for i in range(rank)]
            powers = {-2: product(K, K), -1: K, 0: identity, 1: P, 2: product(P, P)}
            moments = {k: product(product(transpose(U), matrix), U)
                       for k, matrix in powers.items()}
            for scale in (F(1), F(1, 57), F(0)):
                for name, matrix in response.common_operator_cones(
                        moments, inverse_scale=scale).items():
                    with self.subTest(rank=rank, scale=scale, cone=name):
                        conic.psd_pivots(matrix_value(matrix))
            for name, matrix in response.anchored_resolvent_cones(
                    moments[0], moments[1], moments[-1]).items():
                with self.subTest(rank=rank, cone=name):
                    conic.psd_pivots(matrix_value(matrix))

    def test_added_component_constraints_preserve_rational_local_lifts(self):
        for positions in ((0, 0), (1, 3), (1, 3, 0), (1, 1, 3, 0)):
            domain, point, old = component_fixture(len(positions), positions)
            for name, before in old.items():
                after = getattr(domain, name)
                if isinstance(before, list):
                    self.assertEqual(after[:len(before)], before, name)
                elif isinstance(before, set):
                    self.assertTrue(before <= after, name)
                elif isinstance(before, dict):
                    self.assertTrue(all(key in after and after[key] == entry
                                        for key, entry in before.items()), name)
                else:
                    self.assertEqual(after, before, name)
            for name, polynomial in domain.equations:
                self.assertEqual(value(polynomial, point), 0, name)
            for name, polynomial in domain.inequalities:
                self.assertGreaterEqual(value(polynomial, point), 0, name)
            for name, matrix in domain.matrices:
                with self.subTest(positions=positions, cone=name):
                    conic.psd_pivots(matrix_value(matrix, point))
            for name in domain.variables:
                self.assertGreaterEqual(point[name], 0, name)
                if name in domain.bounded:
                    self.assertLessEqual(point[name], domain.upper_bounds[name], name)
                if name in domain.boolean:
                    self.assertIn(point[name], (0, 1), name)

    def test_fractional_mark_witness_scope(self):
        """Separation is local; integer gaps alone also reject this fixture."""
        domain = white_profiles.component_domain(2, 57, None, False)
        point = {name: F(0) for name in domain.variables}
        point.update(t=F(1, 57), white_type_A=F(1), white_rank=F(3, 57),
                     dihedral_parameter=F(1, 2), minimum0_1=F(1, 57), order0_1=F(1))
        for i, p in enumerate((F(1), F(3, 2))):
            point.update({f"attach{i}": F(1), f"amplitude{i}": F(1),
                          f"chain{i}": F(1), f"position{i}": p/57,
                          f"edge_square{i}": F(1, 2)})
        Q = [[F(3, 4), F(5, 8)], [F(5, 8), F(15, 16)]]
        for i in range(2):
            for j in range(i, 2):
                point[f"component_response_{i}_{j}"] = Q[i][j]
        for name, polynomial in domain.equations:
            self.assertEqual(value(polynomial, point), 0, name)
        for name, polynomial in domain.inequalities:
            self.assertGreaterEqual(value(polynomial, point), 0, name)
        for _, matrix in domain.matrices:
            conic.psd_pivots(matrix_value(matrix, point))
        S = [[F(1), F(0)], [F(0), F(1)]]
        A = [[F(2), F(0)], [F(0), F(2)]]
        matrix = matrix_value(response.anchored_resolvent_cones(S, A, Q)["anchored_resolvent_gram"])
        vector = [F(-1, 2), F(1, 2), F(1), F(-1)]
        quadratic = sum((vector[i]*matrix[i][j]*vector[j]
                         for i in range(4) for j in range(4)), F(0))
        self.assertEqual(quadratic, -F(9, 16))
        response.extend_marked_component(domain, 2)
        point.update({name: F(0) for name in domain.variables if name not in point})
        gaps = [value(poly, point) for name, poly in domain.inequalities
                if name == "operator_chain_0_1_integer_gap"]
        self.assertEqual(gaps, [-F(3, 114)])


if __name__ == "__main__":
    unittest.main()
