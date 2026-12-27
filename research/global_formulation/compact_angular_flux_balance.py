"""One lift and one shared example for the proposed face volume comparisons."""
from . import compact_angular_flux_control as control_data
from . import compact_angular_weighted_four as weighted
from . import compact_angular_polygon_flux as polygon
from . import compact_angular_quadratic_flux as quadratic
from . import compact_angular_radial_four as radial
from . import compact_angular_six_flux as six
from . import compact_angular_even_flux as even

DESCRIPTION = "research/global_formulation/compact_angular_flux_balance.md"
FAMILIES = (weighted, polygon, radial, quadratic, six, even)
SUPPLEMENTS = tuple(dict.fromkeys((
    "research/global_formulation/compact_angular_flux_control.py",
    "research/global_formulation/compact_all_vertices.py",
    *(path for family in FAMILIES for path in (
        family.__name__.replace(".", "/")+".py", family.DESCRIPTION, *family.SUPPLEMENTS)))))


def rows(n):
    assert n in (8, 9, 10)
    for family in FAMILIES:
        yield from family.rows(n)


def control(fixture):
    return control_data.evaluate(fixture, FAMILIES)
