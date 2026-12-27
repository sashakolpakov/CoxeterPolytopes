"""Test the finite-radius wall-cap condition on three stored kinds of chambers."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction
from io import StringIO
from itertools import combinations
import json
from pathlib import Path

from flint import arb, ctx

from build_compact_radial_reflected_corners import digest, scalar
from check_compact_wall_example import example
from solve_compact_distance_lp import ROOT, inherited_lock


def h9_cap(t):
    if t >= 1:
        return arb(0)
    assert 0 <= t < 1
    return (1-t)**4 * (16+29*t+20*t*t+5*t**3)/32


def compact_control():
    with redirect_stdout(StringIO()):
        _, _, dot, walls, _, _, rays, norms, _ = example()
    p, q = 32, 33
    assert norms[p] == norms[q]
    center = [x+y for x, y in zip(rays[p], rays[q], strict=True)]
    def embed(x):
        return scalar(x.a) + arb(5).sqrt()*scalar(x.b)
    s = embed(-dot(rays[p], rays[q])/norms[p])
    # Check that this s bounds every finite vertex distance.
    diameter_product = dot(rays[p],rays[q])
    for i, j in combinations(range(len(rays)), 2):
        u = dot(rays[i], rays[j])
        assert (u*u * norms[p]*norms[p]
                - diameter_product*diameter_product * norms[i]*norms[j]).sign() <= 0
    rho = (1-1/s**2).sqrt()
    mass = arb(0)
    for w in walls:
        a = embed(-dot(center,w))/(embed(-dot(center,center))*2).sqrt()
        t = a/(rho*(1+a*a).sqrt())
        assert 0 <= t < 1
        sine = (1-t*t).sqrt()
        integral = t.acos()
        for n in (2,4,6):
            integral = ((n-1)*integral-t*sine**(n-1))/n
        mass += 16*integral/(5*arb.pi())
    assert mass > 1
    return dict(facets=len(walls), reference="diameter midpoint 32,33",
                cap_mass=str(mass), finite_diameter_cosh=str(s))


def conway_control(source):
    assert digest(source) == "73ed9157e211b3e1d21d52fb8a09a6c6eb72fd895041ad2b9fd13970b8261219"
    rec = json.loads(source.read_bytes())["face_records"][0]
    assert rec["hole"] == 79 and rec["ray_counts"] == dict(finite=24,ideal=1,outer=0)
    gram, basis = rec["projected_gram"], rec["basis_wall_indices"]
    def dual(x):
        return [sum(row[j]*a for a,j in zip(x,basis,strict=True)) for row in gram]
    def lorentz(x,y):
        return sum(a*y[j] for a,j in zip(x,basis,strict=True))
    rays = [row["primitive_basis_coordinates"] for row in rec["extreme_rays"]]
    cusp, = [x for x in rays if lorentz(x,dual(x)) == 0]
    finite = [x for x in rays if lorentz(x,dual(x)) < 0]
    pairs = [(Fraction(lorentz(x,dual(y))**2,lorentz(x,dual(x))*lorentz(y,dual(y))),i,j)
             for (i,x),(j,y) in combinations(enumerate(finite),2)]
    s2,i,j = max(pairs)
    rho = scalar(1-1/s2).sqrt()
    center = list(map(sum,zip(*rays,strict=True)))
    walls = dual(center)
    assert max(walls) < 0
    norm = arb(-lorentz(center,walls)).sqrt()
    cusp_height = -lorentz(cusp,walls)/norm
    assert cusp_height > 0
    masses, gaps, chord_gaps = [], [], []
    for h, b, row in zip(walls, dual(cusp), range(len(walls)), strict=True):
        root = arb(gram[row][row]).sqrt()
        a = -h/(norm*root)
        spatial = (1+a*a).sqrt()
        t = a/(rho*spatial)
        assert a > 0 and t > 0 and b <= 0
        masses.append(h9_cap(t))
        if t >= 1:
            continue
        z = (a+b/(root*cusp_height))/spatial
        assert -1 < z < t < 1
        gaps.append(t-z)
        # Squared chord distance from the cusp direction to the closed wall cap.
        chord_gaps.append(2*(1-(t*z+((1-t*t)*(1-z*z)).sqrt())))
    assert len(masses) == 12 and min(chord_gaps) > 0
    total = sum(masses,arb(0))
    d2 = min(chord_gaps)
    k = 1
    while not 8*len(masses) < (k+4)*d2:
        k *= 2
    # Under the probability density proportional to ((1+u.omega)/2)^(2k),
    # expected squared chord distance to u equals 8/(k+4).
    ratio = 8*len(masses)/((k+4)*d2)
    assert ratio < 1
    return dict(facets=len(walls), finite_vertices=len(finite), ideal_vertices=1,
                finite_diameter_squared_cosh=str(s2), example_finite_pair=[i,j],
                reference="normalized sum of all primitive extreme rays in the recorded basis",
                scalar_cap_mass=str(total), cusp_squared_chord_clearance=str(d2),
                polynomial_degree=k, normalized_polynomial_cap_sum_upper_bound=str(ratio))


def star_control(source):
    assert digest(source) == "77becfc92b52bc03524ddc27570d8ff74205873fcb8430037311313b331150ac"
    cases = json.loads(source.read_bytes())["cases"]
    assert {c["family"] for c in cases} == {"D9","E8:1"}
    for case in cases:
        assert case["number_of_walls"] == 324
        assert all(s["verified_reciprocal_A_upper_bound"] == "1/50"
                   for s in case["sites"].values())
    # For a>50 and rho<=1, 1-t < 1/(2a^2) < 1/5000 unless the cap is empty.
    bound = Fraction(324*35,16*5000**4)
    return dict(facets=324, families=[c["family"] for c in cases], cap_mass_strict_upper=str(bound))


def main():
    inherited_lock()
    ctx.prec = 256
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    out = (ROOT/parser.parse_args().out).resolve()
    if not __debug__ or out.parent != ROOT/"results" or out.exists():
        raise ValueError("Enable exact assertions and use a fresh output in results.")
    stars = ROOT/"results/compact_orthogonal_stars_20261226.json"
    conway = ROOT/"results/conway_nine_a14_a2_20261225.json"
    controls = dict(bugaenko_h8=compact_control(),orthogonal_stars=star_control(stars),
                    one_cusped_conway_h9=conway_control(conway))
    result = dict(controls=controls, sources={p.name:digest(p) for p in
                  [Path(__file__), stars, conway, ROOT/"scripts/check_compact_wall_example.py"]})
    with out.open("x") as stream:
        json.dump(result,stream,indent=2)
        stream.write("\n")
    print(json.dumps(controls),flush=True)


if __name__ == "__main__":
    main()
