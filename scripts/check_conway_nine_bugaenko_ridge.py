"""Verify the exact 15-wall Conway deformation containing a compact Bugaenko ridge."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from sympy import Matrix, Rational, diag, expand, eye, simplify, sqrt, zeros

from solve_compact_distance_lp import ROOT, inherited_lock


SOURCE = ROOT / "results/conway_nine_a14_a2_20261225.json"
P7 = "https://arxiv.org/pdf/math/0510238#page=26"
CORNER = (10, 2, 3, 4, 5, 6, 8)
OLD_FOR_CORNER = (4, 7, 11, 2, 9, 0, 3)
ADDED = (1, 7, 9, 11)


def entries(matrix):
    return [[str(x) for x in row] for row in matrix.tolist()]


def build(retuned):
    phi = (1 + sqrt(5)) / 2
    h = sqrt(2 * phi)
    cartan = 2 * eye(7)
    bonds = ((10, 2), (2, 3), (3, 4), (4, 5), (5, 6), (4, 8))
    for i, j in bonds:
        k, l = CORNER.index(i), CORNER.index(j)
        cartan[k, l] = cartan[l, k] = -1
    dual = cartan.inv()
    weight = {node: dual.row(k) for k, node in enumerate(CORNER)}
    transverse = Matrix([[2, -sqrt(3)], [-sqrt(3), 2]])
    metric = diag(cartan, transverse, -1)

    def row(spatial, plane, height):
        return spatial.row_join(plane).row_join(Matrix([[height]]))

    old = {wall: eye(10).row(k) for k, wall in enumerate(OLD_FOR_CORNER)}
    old[5], old[1] = eye(10).row(7), eye(10).row(8)
    inv_plane = transverse.inv()
    b = phi if retuned else sqrt(5)
    hb = sqrt(expand(2*b**2-2))
    ha = sqrt(3)/hb
    a = sqrt(simplify(4+2*ha**2))
    ta, tb = sqrt(simplify(2*a**2-2)), sqrt(simplify(2*b**2-Rational(1, 2)))
    old[8] = row(zeros(1, 7), -a * inv_plane.row(0), ta)
    old[10] = row(-weight[10], -b * inv_plane.row(1), tb)
    lambdas = {1: phi * weight[2], 7: phi * weight[6],
               9: sqrt(2) * (phi * weight[8] + weight[10]),
               11: weight[6] + 2 * phi * weight[10]}
    relative_height = {1: phi, 7: 1, 9: phi**3/sqrt(2), 11: phi**2}
    fresh = {node: row(-lambdas[node], zeros(1, 2), h * relative_height[node])
             for node in ADDED}
    original = json.loads(SOURCE.read_bytes())["face_records"][0]
    source = Matrix(original["projected_gram"])
    scale = diag(*(sqrt(2/source[i, i]) for i in range(12)))
    source = scale * source * scale
    source[8, 5] = source[5, 8] = -a
    source[1, 5] = source[5, 1] = -sqrt(3)
    source[1, 10] = source[10, 1] = -b

    old_order = sorted(old)
    old_normals = Matrix.vstack(*(old[i] for i in old_order))
    diff = old_normals * metric * old_normals.T - source.extract(old_order, old_order)
    assert all(simplify(x).equals(0) for x in set(diff))
    assert cartan.det() == 2 and transverse.det() == 1
    # Verify the full published seven-dimensional diagram including both dotted entries.
    p7 = {node: eye(10).row(k) for k, node in enumerate(CORNER)} | fresh
    p7_normals = Matrix.vstack(*(p7[i] for i in range(1, 12)))
    expected = 2 * eye(11)
    for i, j, t in [*((i, j, 1) for i, j in bonds), (1, 2, phi), (6, 7, phi),
                    (6, 11, 1), (8, 9, sqrt(2)*phi), (10, 11, 2*phi),
                    (9, 10, sqrt(2)), (9, 11, sqrt(2))]:
        expected[i-1, j-1] = expected[j-1, i-1] = -t
    assert (p7_normals * metric * p7_normals.T - expected).applyfunc(expand) == zeros(11)

    # All new walls are ultraparallel to each of the two old chain ends.
    assert all(expand(2*phi*relative_height[i]**2 - 3) > 0 for i in ADDED)
    assert dual[0, 0] == Rational(3, 2)
    assert simplify(ta**2 * 3 - 4) > 0
    for i in ADDED:
        spatial = (lambdas[i]*cartan*weight[10].T)[0]
        assert simplify(expand((tb*h*relative_height[i])**2 - (2+spatial)**2)) > 0

    # An ideal direction in the old isolated A1 facet. Its restrictions to
    # the two moving walls are checked explicitly. Each fresh mirror lies
    # strictly to one side of that entire hyperplane since it is ultraparallel.
    zheight = sqrt(simplify(7+2*ha**2+2*hb**2))
    z = row(zeros(1, 7), -Matrix([[ha, hb]])*inv_plane, zheight)
    e8 = Matrix.vstack(*(old[i] for i in (*OLD_FOR_CORNER, 10)))
    e8_gram = (e8 * metric * e8.T).applyfunc(simplify)
    eta = e8_gram.inv().row(CORNER.index(6)) * e8
    ideal = z - eta/2
    assert (z*metric*z.T)[0].simplify() == -1
    assert all(simplify(x).equals(0) for x in set(e8*metric*z.T))
    assert (z*metric*old[8].T)[0].equals(0)
    assert (eta*metric*eta.T)[0].simplify() == 4
    assert (ideal*metric*ideal.T)[0].equals(0)
    assert (ideal*metric*old[1].T)[0].equals(b-hb)
    assert (ideal*metric*old[5].T)[0].equals(-ha)
    assert simplify(hb**2-b**2) > 0
    assert all(((z*metric*fresh[i].T)[0] + zheight*h*relative_height[i]).equals(0)
               for i in ADDED)
    for i in ADDED:
        assert (fresh[i]*metric*old[1].T)[0] == (fresh[i]*metric*old[5].T)[0] == 0
    normals = old_normals.col_join(Matrix.vstack(*(fresh[i] for i in ADDED)))
    return dict(old_order=old_order, additional_bugaenko_nodes=ADDED, coordinate_order=[
        *(f"E7_Bugaenko_{i}" for i in CORNER), "old5", "old1", "future_z_F"],
        row_coordinates=entries(normals), metric=entries(metric),
        gram=entries((normals * metric * normals.T).applyfunc(expand)),
        ridge_diagram_source=P7, compact_ridge="Bugaenko 7-polytope with 11 facets",
        ideal_direction=entries(ideal.applyfunc(simplify))[0],
        ambient_chamber="infinite volume", a=str(a), b=str(b))


def main():
    inherited_lock()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    target = (ROOT / parser.parse_args().out).resolve()
    if not __debug__ or target.exists() or not target.is_relative_to(ROOT / "results"):
        raise ValueError("Use a fresh result path with assertions enabled")
    result = {"original_b": build(False), "golden_b": build(True)}
    result.update(source_sha256=sha256(SOURCE.read_bytes()).hexdigest(),
                  checker_sha256=sha256(Path(__file__).read_bytes()).hexdigest())
    with target.open("x") as out:
        json.dump(result, out, indent=2)
        out.write("\n")
    print("All fifteen mirrors verified, compact Bugaenko ridge and open ideal escape.", flush=True)


if __name__ == "__main__":
    main()
