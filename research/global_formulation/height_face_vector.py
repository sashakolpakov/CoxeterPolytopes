"""A common height-section histogram for all positive-dimensional face counts.

Choose a generic affine height on the bounded Klein closure. At every vertex v
cut its tangent cone by a transverse hyperplane to obtain a simple link. Use
the restriction of the same affine height on this section and choose the
transverse hyperplane generically to avoid ties. Its vertices correspond to
edge ends at v. At a link vertex of indegree j (there are r=n-1 neighbors),
select L=j if below the height of v and L=r-j if above it.

Every k-face has a unique maximum and minimum. It has an extremum at v iff
its (k-1)-face in the link lies wholly above or wholly below the section at
height v. Assign a below face to its maximum and an above face to its minimum.
At a link vertex these count respectively binom(j,k-1) and binom(r-j,k-1):
in a simple polytope any subset of incident edges determines exactly one face
of that dimension, and local maximality/minimality on a convex face is global.
Consequently sum binom(L,k-1)=2 f_k for EVERY k from 1 through n. The master
stores f1,...,f4 divided by f2. Normalize the histogram by this same f2.
For higher k the moment still defines 2 f_k/f2. Every positive-dimensional
face of an edge-simple chamber is simple in its transverse directions. Each
(k-1)-face for k>=2 therefore lies in n-k+1 k-faces. Counting these flags and
using at least k+1 facets on every k-face gives (n-k+1) f_(k-1)>=(k+1) f_k.

Khovanskii, Hyperplane sections of polyhedra, toroidal manifolds, and discrete
groups in Lobachevskii space (1986), Theorems 2, 6 and 9, supplies the
simple-link height and h-vector description used in the manuscript's shape
lemma. The face-extrema proof above applies directly in every k. The
symmetrization of L is exactly the symmetric link h-distribution: taking a
complement at some vertices preserves each complementary index pair.
The sum of |2L-r| therefore agrees with the master's cusp absolute height
and the finite simplex height. Each simplex link gives one count at every
symmetrized index. A cusp of factor ranks r_i gives the h-distribution of
the sum of independent uniforms U_[0,r_i], scaled by V=product(r_i+1).

For every threshold a<r/2 and every distinguished factor of rank s, the
probability P(J<=a), J the sum of these uniforms, lies between that for
U_[0,s]+Binomial(r-s,1/2) and that for U_[0,s]+U_[0,r-s]. All three laws
are symmetric with the same center. The residual distribution is symmetric
unimodal, hence has at least the uniform mass of any centered interval.
Replacing each residual block by its binomial adds centered-interval mass
because a binomial is symmetric unimodal on the same support. Adding an
independent symmetric unimodal lattice law preserves this ordering: its
probability in a translated centered interval decreases with the distance
of the translation from the center, by symmetry and monotonicity. Convolution
preserves symmetric unimodality by the same interval argument (or by writing
each law as a mixture of centered uniform intervals). Take the rank-weighted
average s/r over all factors; these weights sum to one on each actual cusp.

The proofs hold for arbitrary finite-volume chambers with the stated links.
The parent rank coordinates used here implement dimension 57.
"""
from fractions import Fraction as F
from functools import cache
from math import comb

from . import conic, cusp_height_support
from .moments import Program


N, R = 57, 56
BANK = "height_face_vector"
FINITE = "projected_finite_vertices"
SOURCES = (*cusp_height_support.SOURCES, "research/global_formulation/projected_vertices.py",
           "research/global_formulation/vertices.py", "research/global_formulation/cusp_rank_packing.py",
           "manuscripts/addenda/dimension_bounds_20261030/main.tex")


@cache
def _tail_pair(s, a):
    """Left-tail bounds after retaining one rank-s uniform factor."""
    rem = R-s
    lower_numer = upper_numer = 0
    for j in range(min(a, rem)+1):
        choices = min(s, a-j)+1
        lower_numer += choices*comb(rem, j)
        upper_numer += choices
    return F(lower_numer, (s+1)*2**rem), F(upper_numer, (s+1)*(rem+1))


def _moment(names, k):
    return {name: F(comb(j, k-1)) for j, name in enumerate(names) if j >= k-1}


def extend(parent):
    meta = parent["metadata"]
    if BANK in meta["moment_coordinates"]:
        raise ValueError("The selected-index histogram is already present")
    factors, _, height, ideal_scale = cusp_height_support._factor_slots(parent)
    finite_slots = {tuple(m): slot for m, slot in meta["moment_coordinates"][FINITE]}
    # Finite vertex columns use n^-4. Ideal columns use (V n^2)^-1,
    # with V absorbed into their measure. Its factor slots store count/n
    # and the height slot stores E|2J-r|/n.
    finite_density = conic.form(**{finite_slots[()]: F(meta["measure_mass_scales"][FINITE])/N**4})
    names = [f"selected_height_index_{j}" for j in range(R+1)]
    p = Program()
    for name in names:
        p.ge(name+"_nonnegative", conic.form(**{name: 1}))
    for k in range(1, 5):
        p.eq(f"height_face_number_{k}", conic.plus(_moment(names, k),
             conic.form(**{f"count_f{k}": -2})))
    for k in range(2, N+1):
        p.ge(f"height_minimum_facets_{k}", conic.plus(conic.times(N-k+1, _moment(names, k-1)),
             conic.times(-k-1, _moment(names, k))))

    absolute = {name: F(abs(2*j-R)) for j, name in enumerate(names) if 2*j != R}
    finite_abs = sum(abs(2*j-R) for j in range(N))
    p.eq("height_same_absolute_first_moment", conic.plus(absolute,
         conic.times(-finite_abs, finite_density), {height: -ideal_scale/N}))

    previous = None
    cumulative = {}
    for a in range(R//2+1):
        shell = conic.plus({names[a]: F(1, 2)}, {names[R-a]: F(1, 2)})
        if previous is not None:
            p.ge(f"height_symmetric_shell_monotone_{a}", conic.plus(shell,conic.times(-1,previous)))
        previous = shell
        if 2*a == R:
            break
        cumulative = conic.plus(cumulative, shell)
        ideal_observed = conic.plus(cumulative, conic.times(-(a+1), finite_density))
        lower, upper = {}, {}
        for entry in factors:
            s, slot = entry["rank"], entry["variable"]
            lo, hi = _tail_pair(s, a)
            weight = ideal_scale*F(s, R*N)
            lower[slot], upper[slot] = weight*lo, weight*hi
        p.ge(f"height_lower_link_tail_{a}", conic.plus(ideal_observed, conic.times(-1, lower)))
        p.ge(f"height_upper_link_tail_{a}", conic.plus(upper, conic.times(-1, ideal_observed)))

    # Consequence in old coordinates, retained explicitly for the freeze
    # receipt to report the separating slack even before a new LP solve.
    p.ge("height_integer_cubic_21", conic.form(count_f4=6, count_f3=-80, count_f2=420))
    details = dict(dimension=N, histogram_degree_indices=[0,R],
                   stored_face_numbers=[1,2,3,4], minimum_facet_dimensions=[2,N],
                   cusp_thresholds=[0,R//2-1], finite_and_ideal_height_units_matched=True,
                   normalization="all extensive quantities divided by number of two-faces",
                   actual_polytope_lift=__doc__)
    metadata = dict(meta, moment_coordinates={**meta["moment_coordinates"], BANK: [[[v],v] for v in names]},
                    measure_mass_scales={**meta["measure_mass_scales"], BANK: 1},
                    equality_labels=[*meta.get("equality_labels", []), *p.labels],
                    equality_positive_divisors=[*meta.get("equality_positive_divisors", []), *p.equality_scales],
                    height_face_vector=details)
    return conic.model([*parent["variables"],*names], [*parent["blocks"],*p.blocks],
                       [*parent["equations"],*p.equations], metadata), details


def local_checks():
    from . import cusp_rank_packing

    stub = cusp_rank_packing._fixture_parent()
    old = stub["metadata"]
    registry = dict(old["moment_coordinates"])
    registry[cusp_height_support.IDEAL] = [*registry[cusp_height_support.IDEAL],
                                            [["absolute_height"], "fixture_height"]]
    registry[FINITE] = [[[], "fixture_finite_mass"]]
    face_names = [f"count_f{k}" for k in range(1,5)]
    stub = conic.model([*stub["variables"], *face_names, "fixture_finite_mass", "fixture_height"],
                       stub["blocks"], stub["equations"], dict(old, moment_coordinates=registry,
                       measure_mass_scales={**old["measure_mass_scales"], FINITE: N*N}))
    child, _ = extend(stub)
    # For an n-simplex ordered by height, at original vertex v (0..n)
    # the other vertices have link indices 0..n-1 in their height order.
    # On an n-cube with a positive generic coordinate height, the link at
    # a vertex with v down edges likewise has sorted negative, positive rays.
    for polytope in ("simplex", "cube"):
        hist = [0]*N
        for v in range(N+1):
            copies = 1 if polytope == "simplex" else comb(N, v)
            for j in range(N):
                hist[j if j<v else R-j] += copies
        for k in range(1,N+1):
            faces = comb(N+1,k+1) if polytope == "simplex" else comb(N,k)*2**(N-k)
            if sum(x*comb(j,k-1) for j,x in enumerate(hist)) != 2*faces:
                raise ValueError("A selected-index moment disagrees with an actual face number")
        # The combinatorial link is a simplex in either accounting mode.
        # Test both normalizations on the compiled rows. Neither fixture
        # asserts hyperbolic Coxeter realizability in dimension 57.
        for accounting in ("finite", "single_affine"):
            point = dict.fromkeys(child["variables"], F(0))
            f2 = comb(N+1,3) if polytope == "simplex" else comb(N,2)*2**(N-2)
            vertices = N+1 if polytope == "simplex" else 2**N
            vertex_mass = F(vertices, f2)
            for k,name in enumerate(face_names,start=1):
                f = comb(N+1,k+1) if polytope == "simplex" else comb(N,k)*2**(N-k)
                point[name] = F(f, f2)
            for j,x in enumerate(hist):
                point[f"selected_height_index_{j}"] = F(x, f2)
            if accounting == "finite":
                point["fixture_finite_mass"] = N**2 * vertex_mass
            else:
                point["fixture_ideal_mass"] = N**2 * vertex_mass
                point["fixture_height"] = vertex_mass * sum(abs(2*j-R) for j in range(N))
                cusp_rank_packing._set_factor(point, "A", R, N**2 * vertex_mass)
            conic.check_point(child,point)
    for parts in ((56,), (28,28), (1,)*56, (2,9,18,27), (7,10,39)):
        h = [1]
        for s in parts:
            coeff = [0]*(len(h)+s)
            for j,value in enumerate(h):
                for u in range(s+1):
                    coeff[j+u] += value
            h = coeff
        for a in range(R//2):
            actual = F(sum(h[:a+1]),sum(h))
            for s in parts:
                lo,hi = _tail_pair(s,a)
                if not lo<=actual<=hi:
                    raise ValueError("An actual product-link h-tail violates its component envelopes")
                if len(parts)<=2 and actual!=hi:
                    raise ValueError("The two-factor upper tail must be exact")
    # Audit the separating polynomial at every index before applying it to
    # the three exact coordinates of the saved parent optimizer.
    for j in range(N):
        if j*(j-21)*(j-22) != 6*comb(j,3)-80*comb(j,2)+420*j or j*(j-21)*(j-22)<0:
            raise ValueError("The projected integer cubic is invalid")
    slack = 6*F(27454030344,419785265)-80*F(2581148152,251871159)+420
    if slack >= 0:
        raise ValueError("The reference parent point must violate the projected row")
    return dict(simplex_and_cube_all_face_numbers_checked=N, cusp_profiles_checked=5,
                thresholds_per_profile=R//2, previous_reference_cubic_slack=slack)
