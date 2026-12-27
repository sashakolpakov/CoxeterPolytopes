# A common lift for face and enclosing-ball comparisons

Consider a hypothetical compact hyperbolic Coxeter chamber of dimension
nine or ten. In nine start with its [outside-edge lift](compact_angular_outside_prices.md).
In ten use the [contact-moment lift](compact_angular_contact_moments.md).
Each registration covers just its own dimension. The
[higher-dimensional reduction](README.md#why-only-two-unrestricted-dimensions-remain)
is a separate argument. All geometric inputs, including the endpoint
classification below, remain subject to independent review.

## A single observation

Use the original walls and the one incenter vector \(y\) throughout.
Write \(\delta=-y^2\) and \(H_p=-y\cdot p\) for a unit vertex \(p\).
Keep the complete parent incidence sums, with the same common scale
and the same treatment of all dihedral labels. In particular, a face
contributes its ordinary weight once, and its vertex terms once at
each incident vertex. The enclosing centers in the comparisons below
only furnish inequalities between these sums. There are no new
coordinates or choices of a second height at any vertex.

* Project \(y\) onto each face as in the [flux comparison](compact_angular_flux_balance.md).
  On its polygons, [pack sectors](compact_angular_sector_variance.md)
  and [compare the lengths left at the corners](compact_angular_corner_lengths.md).
  Use the same side lengths for the [angle of parallelism](compact_angular_parallelism.md)
  and [shortened sides](compact_angular_shortened.md). All projections
  preserve \(H_p\) at a vertex of the projecting face.
* Apply the [enclosing-ball comparison](compact_angular_contact_balance.md)
  to the chamber and the [section comparison](compact_angular_section_balance.md)
  to every face in its specified Coxeter families. Only these sections
  require inheritance of the Coxeter condition.
* For each retained edge of the [endpoint classes](compact_angular_paired_balance.md),
  take the squared height of the orthogonal projection of \(y\) onto
  its Lorentz plane. This quantity is common to both ends. Charge its
  contribution using the pair estimate, with the unpaired classes
  counted separately. The [diameter lemma](compact_angular_diameter_edges.md)
  supplies lower bounds on the counts of four kinds of faces. These
  last comparisons use the specified restrictions on maxima for
  arbitrary centers and on the endpoints of a diameter only where
  established in the contact argument.

All the comparisons therefore hold simultaneously under the listed
geometric premises. Add their linear forms to the same parent before
any elimination. The 26 feature prices remain free. The lift neither
requires a local observation to extend to a chamber nor assumes
independence between the faces.

## Checks

The [generator](compact_angular_enclosure.py) reauthenticates the
separate dimension-eight example measurements, including the sources
used for each check. In each of the three dimensions it regenerates
every rational row and checks the exact ordered arrays against the
five individual records. The example is a check of measurements and
incidences. The endpoint hypotheses specific to nine and ten do not
apply to it. The extension driver checks label disjointness,
coordinate coverage and the inherited zero reference, then the
registrar checks retention on the original inputs. The
[packed reader](../../scripts/register_compact_angular_packed.py)
validates chunks of scalar blocks and checks the digest after
expanding the rational coefficients and reserializing the complete
model. Registration and reduction do not prove an exclusion.
