# Five-dimensional tests with both first openings fixed

Use the [chosen diameter pair](compact_diameter_pair.md) and its sequence
of interior centres, with the same marked endpoint throughout.
Number the old \(D_9\) normals from one at the long tip. The
[sectional comparison](compact_nine_sectional.md) projects off the
terminal \(D_4\) on \(6,7,8,9\). Its actual five-dimensional Coxeter
face has type \(B_5\) at the marked vertex. The energy of the projected
centre is the sum of the first five squared coordinates of the ambient
Klein vector in the [orthonormal basis](compact_high_second_hub.md).
The prior bound \(89/100\) applies because the first opening is disjoint.

On [the remaining branches](compact_nine_remaining_results.md) the
first closer is pure. The second closer is either pure or has contacts
only at 2 and 3. Consequently the two unit normals are already
perpendicular to the removed span and survive unchanged. Each is
still the closer of the corresponding edge. The unit normals at
1, 2 and 3 also survive unchanged. At 5 the projected normal is
rescaled, but a zero contact there stays zero. Thus the finite labels,
purity, retained contact at 3 and the two disjoint parameters used in
the tests are identical before and after projection. In particular
there is no change to the scale of a positive contact in these tests.

The order-four interval is the [exact bracket](compact_nine_energy_attempt.md)
for the first opening. In the [three pure intervals](compact_d9_pure_slices.md)
the two projected parameters use the same closed outer boxes as in
the ambient test. These boxes allow extra pairs of parameters. They
contain every actual pair on their respective branches. There is no
restriction on the other three face openings beyond the inherited
wall and lift comparisons. The [section checker](../../scripts/check_compact_d9_sections.py)
checks the numbering, transfer of all literals, the inherited record
and the output of the unmodified wall worker. Only a complete test
raises the lower bound for that same face and parameter region.
These deductions depend on the inherited marked-facet and rank
arguments and await independent author review.
