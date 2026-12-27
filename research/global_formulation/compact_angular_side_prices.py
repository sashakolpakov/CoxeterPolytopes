"""Use one exact chamber projection for both shortened-side comparisons."""
from . import compact_angular_parallelism as angles
from . import compact_angular_shortened as products

DESCRIPTION = angles.DESCRIPTION
FAMILIES = (angles, products)
SUPPLEMENTS = tuple(dict.fromkeys(path for family in FAMILIES
    for path in (family.__name__.replace(".", "/")+".py", family.DESCRIPTION,
                 *family.SUPPLEMENTS)))


def rows(n):
    for family in FAMILIES:
        yield from family.rows(n)


def control(fixture):
    return angles.bulk.evaluate(fixture, FAMILIES)
