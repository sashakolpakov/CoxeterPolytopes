"""Recover the projection in each retained system by rational elimination."""


def translated(B, b, G, cusp):
    if not cusp:
        return B, b, G
    # Place center 0 at the origin. All constants are squared-distance bounds.
    base = G[0][0] - 2*b[0]
    h = [b[i] - b[0] - G[i][0] + G[0][0] for i in range(1, len(b))]
    K = [[G[i][j] - G[i][0] - G[0][j] + G[0][0]
          for j in range(1, len(b))] for i in range(1, len(b))]
    return base, h, K


def projection(B, b, G, cusp):
    """Return the residual budget and reconstructed weights, or None."""
    B, b, G = translated(B, b, G, cusp)
    A = [row + [v] for row, v in zip(G, b, strict=True)]
    for i, row in enumerate(A):
        if row[i] <= 0:
            return None
        row[:] = [x / row[i] for x in row]
        for j, other in enumerate(A):
            if i != j and other[i]:
                other[:] = [x - other[i]*y for x, y in zip(other, row, strict=True)]
    w = [r[-1] for r in A]
    if min(w, default=0) < 0 or (cusp and sum(w) > 1):
        return None
    delta = B - sum(x*y for x, y in zip(b, w, strict=True))
    return delta, ([1 - sum(w)] + w if cusp else w)

