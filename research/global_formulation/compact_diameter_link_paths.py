"""Shared-facet implications on every induced simple four-node path of either link."""
from copy import deepcopy
from fractions import Fraction as Q
from itertools import combinations_with_replacement

from . import conic
from .compact_diameter_pair import TYPES, metric

DESCRIPTION = "research/global_formulation/compact_diameter_link_paths.md"


def paths(gram):
    """Enumerate each induced A4 once, up to reversing its path order."""
    n = len(gram)
    neighbours = [[j for j in range(n) if gram[i][j] == Q(-1, 2)] for i in range(n)]
    for j in range(n):
        for k in neighbours[j]:
            if j >= k:
                continue
            for a in neighbours[j]:
                if a == k or gram[a][k] != 0:
                    continue
                for b in neighbours[k]:
                    if b not in (a, j) and gram[j][b] == 0 and gram[a][b] == 0:
                        yield (a, j, k, b)


def terms(path):
    a, j, k, b = path
    return ((2, j, k), (4, a, k), (4, j, b))


def axes(n, facet, side):
    offset = 2 + 2*n
    if side == "right":
        return [offset + n*facet + j for j in range(n)]
    assert side == "left"
    return [offset + j*n + facet for j in range(n)]


def forms(parent):
    matrices = {block['name']: block['entries'] for block in parent['blocks']
                if block['name'].startswith('diameter_') and block['name'].endswith('_moment')}
    rows = {}
    for left, right in combinations_with_replacement(TYPES, 2):
        pair = (left + '_' + right).replace(':', '_')
        matrix = matrices['diameter_' + pair + '_moment']
        assert len(matrix) == 101 and all(len(row) == 101 for row in matrix)
        for side, frame in (('left', left), ('right', right)):
            for path in paths(metric(frame)):
                path_id = '_'.join(str(index) for index in path)
                for i in range(9):
                    z = axes(9, i, side)
                    row = conic.plus(*(conic.times(c, matrix[z[j]][z[k]]) for c, j, k in terms(path)))
                    name = f'diameter_link_path_{pair}_remote_{side}_{path_id}_facet_{i}'
                    assert name not in rows and row
                    rows[name] = row
    return rows


def build(parent):
    rows = forms(parent)
    assert set(rows).isdisjoint(block['name'] for block in parent['blocks'])
    meta = deepcopy(parent['metadata'])
    assert meta['threshold'] == meta['upper_dimension'] == 9
    meta['actual_polytope_lift'] = DESCRIPTION
    meta['uniform_strengthening_level'] += 1
    blocks = [dict(name=name, entries=[[row]]) for name, row in rows.items()]
    model = conic.model(parent['variables'], parent['blocks'] + blocks, parent['equations'], meta)
    assert model['variables'] == parent['variables'] and model['equations'] == parent['equations']
    assert model['blocks'][:-len(blocks)] == parent['blocks']
    assert model['metadata']['moment_coordinates'] == parent['metadata']['moment_coordinates']
    return model, rows


def controls(fixture):
    F, _, dot, walls, gram, vertices, rays, norms, _ = fixture.example()
    tested = cancellations = strict = external = 0
    for vertex in vertices:
        B = [[gram[j][k]/2 for k in vertex] for j in vertex]
        for path in paths(B):
            for i in range(len(walls)):
                z = [-gram[i][j]/2 for j in vertex]
                parts = [z[j]*z[k]*c for c, j, k in terms(path)]
                value = sum(parts, F(0))
                assert value.sign() >= 0
                middle = i in (vertex[path[1]], vertex[path[2]])
                if middle:
                    assert parts[0] == -1 and value == 0
                elif i not in vertex:
                    assert all(x.sign() >= 0 for x in z)
                    external += 1
                assert (parts[0].sign() < 0) == middle
                tested += 1
                cancellations += int(middle)
                strict += int(value.sign() > 0)
    p, q = 32, 33
    assert norms[p] == norms[q]
    cosine = -dot(rays[p], rays[q])/norms[p]
    for k in range(len(rays)):
        for j in range(k):
            product = dot(rays[j], rays[k])
            assert (cosine*cosine*norms[j]*norms[k] - product*product).sign() >= 0
    r = F(1)/cosine
    v, w = vertices[p], vertices[q]
    n = len(v)
    signed = [-r*gram[i][j]/2 for i in v for j in w]
    full = [F(0)]*(2+2*n) + signed
    pair_tests = pair_cancellations = 0
    for side, local, remote in (('right', v, w), ('left', w, v)):
        B = [[gram[j][k]/2 for k in remote] for j in remote]
        for path in paths(B):
            for i, wall in enumerate(local):
                z = axes(n, i, side)
                val = sum((full[z[j]]*full[z[k]]*c for c, j, k in terms(path)), F(0))
                a, j, k, b = [remote[t] for t in path]
                x, y, u, v1 = [gram[wall][t]/2 for t in (a, j, k, b)]
                assert val == r*r*(2*y*u+4*x*u+4*y*v1) and val.sign() >= 0
                if wall in (j,k):
                    assert val == 0 and (y*u).sign() < 0
                    pair_cancellations += 1
                pair_tests += 1
    assert tested and cancellations and external and pair_tests and pair_cancellations
    return dict(actual_H8_vertices=len(vertices), all_chamber_facet_tests=tested,
                middle_shared_cancellations=cancellations, external_facet_tests=external,
                strictly_positive=strict, diameter_vertices=[p,q], diameter_distance_pairs=820,
                two_orientation_moment_rows=pair_tests, two_orientation_cancellations=pair_cancellations)


def evaluate_saved_point(rows, point):
    values = {name: conic.value(row, point) for name, row in rows.items()}
    worst = min(values, key=values.get)
    return dict(cut_label=worst, exact_cut_value=values[worst],
                violated=sorted(name for name, value in values.items() if value < 0),
                all_row_values=values)
