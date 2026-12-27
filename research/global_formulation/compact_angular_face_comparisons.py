"""One control for the shared projections, corner sectors and side lengths."""
from . import compact_angular_flux_balance as flux
from . import compact_angular_sector_variance as sectors
from . import compact_angular_corner_lengths as lengths

DESCRIPTION = lengths.DESCRIPTION
FAMILIES = (*flux.FAMILIES, sectors, lengths)
SUPPLEMENTS = tuple(dict.fromkeys(path for family in (flux, sectors, lengths)
    for path in (family.__name__.replace(".", "/")+".py", family.DESCRIPTION, *family.SUPPLEMENTS)))


def rows(n):
    for family in FAMILIES:
        yield from family.rows(n)


def control(fixture):
    distances = sectors.geometry(fixture)
    tests = flux.control_data.evaluate(fixture, FAMILIES)
    return dict(**tests, geometry=distances)
