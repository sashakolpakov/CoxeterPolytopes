# Making proved equalities explicit before preparing the compact LP

In the large edge model, substitution into each inequality can cost
more than finding the equality pivots. Several rounds on the same
source may exceed a single bounded batch. To make progress, record
some implied equations in the original coordinates. The population
model, lift, objective, labels and cones are unchanged. The new input
contains every old row literally.

There are two implications. On the affine space given by the
previously proved equalities, if positive multiples of nonnegative
rows sum to zero, then each such row vanishes. A zero diagonal
entry of a positive semidefinite matrix forces its row to vanish.
The [proposal](compact_explicit_faces.py) uses supports, scalar
ratios and unit rows to find candidates. It never removes a
coefficient. The saved proof uses only exact positive combinations
and zero diagonal indices.

The [driver](../../scripts/prepare_compact_explicit_faces.py) reads
back each saved proof and applies the original
[facial implication and elimination checks](cone_reduction.py)
from the unmodified registered parent, in order. Only allowed
equations are appended. The zero reference, lower certificate
and full retention test are checked again. The result makes no
claim that all possible implications have been found.

A registration of this equivalent input has no solver privileges.
It requires the usual preparation, exact fixed-point audit, complete
replay, conditioning, second audit and native preflight under the
[constraint workflow](CONSTRAINT_WORKFLOW.md). For a result on this
representation one must also check the original parent and the
saved implication proof.
