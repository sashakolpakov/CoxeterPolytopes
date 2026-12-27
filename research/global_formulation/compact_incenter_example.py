"""Exact largest-ball centre for the stored compact H8 fixture."""

from itertools import combinations


def _solve(gram, indices, one):
    """Solve G[I,I] x = 1 by row pivoting, skipping dependent bases."""
    rows = [[gram[i][j] for j in indices] + [one] for i in indices]
    n = len(rows)
    for k in range(n):
        pivot = next((i for i in range(k, n) if rows[i][k] != 0), None)
        if pivot is None:
            return None
        rows[k], rows[pivot] = rows[pivot], rows[k]
        scale = rows[k][k]
        rows[k] = [v / scale for v in rows[k]]
        for i, row in enumerate(rows):
            if i != k and row[k] != 0:
                rows[i] = [v - row[k] * w for v, w in zip(row, rows[k], strict=True)]
    return [row[-1] for row in rows]


def center(sample):
    """Return a future ray z with least root height one, and JSON-safe evidence.

    At a largest ball the active height gradients positively span the
    tangent space and a weighted sum of the active normals is a nonzero
    multiple of the centre. Thus nine of these roots form a basis.
    For each basis solve for z = -sum_i x_i w_i with -<z,w_i> = 1.
    With all root norms squared two, the squared hyperbolic sine of the
    radius is 1/(2 delta), where delta = -<z,z>. Minimize delta exactly.
    """
    Q, _, dot, walls, gram, _, rays, _, _ = sample
    if len(walls) != 11 or any(len(w) != 9 or dot(w, w) != 2 for w in walls):
        raise ValueError("expected the eleven norm-two roots of the H8 fixture")
    tested = independent = feasible = 0
    best = None
    for basis in combinations(range(len(walls)), 9):
        tested += 1
        x = _solve(gram, basis, Q(1))
        if x is None:
            continue
        independent += 1
        z = [-sum(a * walls[i][j] for a, i in zip(x, basis, strict=True))
             for j in range(9)]
        delta = -dot(z, z)
        if delta.sign() <= 0 or dot(z, rays[0]).sign() >= 0:
            continue
        heights = [-dot(z, wall) for wall in walls]
        if any(heights[i] != 1 for i in basis):
            raise ArithmeticError("active root height differs from one")
        if any((h - 1).sign() < 0 for h in heights):
            continue
        feasible += 1
        if best is None or (delta - best[0]).sign() < 0:
            best = delta, z, basis, heights

    if best is None:
        raise ArithmeticError("no feasible incenter basis")
    delta, z, basis, heights = best
    if (delta - 116).sign() > 0:
        raise ArithmeticError("H8 fails the squared sinh inradius floor 1/232")
    return z, {
        "field": "a + b*sqrt(5)",
        "subsets": tested,
        "independent_subsets": independent,
        "feasible_subsets": feasible,
        "basis": list(basis),
        "active": [i for i, h in enumerate(heights) if h == 1],
        "root_heights": [h.encoded() for h in heights],
        "z": [a.encoded() for a in z],
        "delta": delta.encoded(),
        "sinh2_radius": (Q(1) / (2 * delta)).encoded(),
    }
