"""Project the original nine-dimensional marked centre onto its certified through-face."""

from fractions import Fraction as Q
from . import conic
from .compact_nine_strict import prefix

DESCRIPTION = "research/global_formulation/compact_nine_sectional.md"
DROP = {"D9": (5, 6, 7, 8), "E8:1": (3, 4, 5, 7)}
D4_INVERSE = ((2, 2, 1, 1), (2, 4, 2, 2), (1, 2, 2, 1), (1, 2, 1, 2))


def incident_floor_table(report, openings, selector):
    """Require the scope returned by replay_first_openings and its ambient deductions."""
    assert report["dimension"] == 9 and report["centre"] == "near_diameter"
    assert report["energy_per_10000"] == 10000 and len(report["covered"]) == 29
    assert set(report["uncovered"]) == set(DROP)
    assert openings["status"] == "COMPLETED_SUBREGION_LOGIC_REPLAYED"
    assert openings["frames"]["D9"]["first_dotted"]
    assert openings["frames"]["E8:1"]["pure_label5_excluded"]
    assert openings["frames"]["E8:1"]["label8_y9_lower_open"] == "15155/16384"
    floors, sources = {}, {}
    for frame, removed in DROP.items():
        face = {"D9": "B5@1", "E8:1": "F4+A1@1"}[frame]
        rules = []
        assert selector.energy.projected_mask(frame, 9, 5) == sum(1 << j for j in removed)
        gram, _, drop = selector.energy.projected_mask(frame, 9, 5, coordinates=True)
        assert tuple(drop) == removed
        assert all(sum(gram[i][h]/2 * D4_INVERSE[k][j] for k, h in enumerate(removed)) == int(i == v)
                   for i in removed for j, v in enumerate(removed))
        for tag, proof in report["incident"].items():
            name, _, code = tag.partition("#")
            if name != face:
                continue
            assert (proof["dimension"], proof["original_type"], proof["ambient_dimension"],
                    proof["extension"]) == (5, frame, 9, 1)
            assert proof["source"] in report["ledgers"] and proof.get("region", "") == code
            if code:
                assert proof["half"] == 0 and proof["cutoff"] == selector.LABEL_CUTOFF
                ledger_code = proof.get("projection_region", code)
                mapped = selector.energy.projection_region(ledger_code, proof["cutoff"], frame, 1, 5)
                assert mapped == code
            route = selector.parse_region(code, 9, selector.LABEL_CUTOFF)
            assert all(k.startswith("1L") or k in ("1F", "1P", "9Y15155") for k, _ in route)
            rules.append((route, proof["energy_per_10000"], proof["source"]))
        table = {}
        for label in [*range(2, selector.LABEL_CUTOFF+2), None]:
            if frame == "D9" and label is not None:
                continue
            # On either side, include endpoints of the closed split at 15155.
            # The complete through-face rules have no further y/label cuts.
            for pure in (False, True):
                if frame == "D9" and not pure:
                    continue
                for y in (0, 15155, 16384):
                    if frame == "E8:1" and ((label == 5 and pure) or (label == 8 and y <= 15155)):
                        continue
                    hits = [(price, source) for route, price, source in rules
                            if selector.matches(route, label, y, {"1P": pure})]
                    assert hits, (frame, label, pure, y)
                    best, source = max(hits)
                    sources[source] = report["ledgers"][source]
                    band = ("dotted" if label is None else "finite_through_5" if label <= 5
                            else "finite_6_7" if label <= 7 else "finite_8" if label == 8
                            else "finite_9_up")
                    table[band] = min(table.get(band, best), best)
        floors[frame] = table
    assert floors == {"D9": {"dotted": 8900}, "E8:1": {
        "finite_through_5": 9500, "finite_6_7": 9200, "finite_8": 9300,
        "finite_9_up": 9500, "dotted": 9100}}
    return dict(floors_per_10000=floors, ledgers=sources, removed_zero_based=DROP)


def sectional_form(frame):
    removed = DROP[frame]
    tag = prefix(frame)
    result = {tag+"energy": Q(1)}
    for a, i in enumerate(removed):
        for b in range(a, len(removed)):
            j = removed[b]
            result[f"{tag}square_{i}_{j}"] = -Q(D4_INVERSE[a][b]) * (1 if i == j else 2)
    return result


def sectional_rows(table):
    """Valid original scalar cones, with the finite and dotted classes linked to flow."""
    result = {}
    costs = table["floors_per_10000"]
    for frame, values in costs.items():
        p = prefix(frame)
        minimum = min(values.values())
        penalty = {p+"mass": Q(minimum, 10000)}
        if frame == "E8:1":
            finite = min(v for k, v in values.items() if k.startswith("finite"))
            # The profile of a dotted first opening closes axis 1 alone.
            # The existing flow partition for this axis sums all masks and the dotted singleton.
            penalty = {p+"mass": Q(finite, 10000), p+"wall_1_1_mass": Q(minimum-finite, 10000)}
        result["opening_sectional_"+frame.replace(":", "_")] = conic.plus(sectional_form(frame),
                                                                           conic.times(-1, penalty))
    return result


def local_check(fixture):
    """Test normalized projection and squared heights at both actual H8 strict maxima."""
    field, _, dot, walls, G, vertices, rays, norms, actual = fixture.example()
    from itertools import combinations
    receipt = {}
    for index, (_, centre, e, weight) in actual.items():
        assert dot(centre, rays[index]) == weight
        checked = 0
        for group in combinations(vertices[index], 4):
            sub = [[G[i][j] for j in group] for i in group]
            inverse = fixture.inverse(sub, field)
            heights = [dot(centre, walls[j]) for j in group]
            coeff = [sum(a*b for a, b in zip(row, heights, strict=True)) for row in inverse]
            normal = [sum(c*walls[j][a] for c, j in zip(coeff, group, strict=True))
                      for a in range(len(centre))]
            z = [a-b for a, b in zip(centre, normal, strict=True)]
            assert all(dot(z, walls[j]) == 0 for j in group)
            assert all(dot(z, w).sign() < 0 for j, w in enumerate(walls) if j not in group)
            assert dot(z, rays[index]) == weight
            # Here G uses roots of square two. Doubling its inverse and halving
            # the height squares gives the same contraction for unit normals.
            cost = sum(a*b for a, b in zip(coeff, heights, strict=True))*norms[index]/(weight*weight)
            assert cost == dot(normal, normal)*norms[index]/(weight*weight)
            sectional = 1+dot(z, z)*norms[index]/(weight*weight)
            assert sectional == e-cost and sectional.sign() >= 0 and (sectional-1).sign() < 0
            checked += 1
        assert checked == 70
        receipt[index] = dict(rank_four_projections=checked)
    assert len(receipt) >= 2
    return receipt
