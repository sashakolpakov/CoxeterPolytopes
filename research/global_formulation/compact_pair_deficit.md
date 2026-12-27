# A diameter bound from the two physical \(E_8\) frames

For the [selected diameter endpoints](compact_diameter_pair.md) of
a compact Coxeter nine-polytope, if both have type \(E_8+A_1\), then
\[
             \cosh^2\Delta>375/2,\qquad D<2/375 .
\]
Here \(D=\operatorname{sech}^2\Delta\). The proof uses the common
physical walls of the two frames, with no restriction on the other
facets. It sharpens the [overlap argument](compact_e8_overlap.md).
Use its notation \(C,S,I,J,h_i,N_i,M_i,n,e,r,y\) and equations (1)–(3).

## All but the single deletion at 6

In (1), the constant term contributes one. Write \(b=1+\sqrt2\).
The following lower bounds for the remaining terms come from the
cases in the overlap argument. Each is greater than \(373/2\).

| Case | Lower bound |
|---|---|
| At least six nonexceptional heights | \(4(6\cdot1.27)^2\) |
| Two boundary nodes, ordinary pair | \(32b^2\) |
| Boundary nodes 4 and 6, remote 6 heavy to 4 | \(4(11)+8(9)+8\sqrt{99}\) |
| Boundary nodes 4 and 6, remote 6 heavy to 6 | \(4(8)+8(14)+8\sqrt{112}\) |
| Only boundary 0 or 1 | \(40b^2\) |
| Only boundary 2 or 5, at least three missing | \(24b^2+16b(1.27)\) |
| Only boundary 5, two missing | \(28(4+4/\sqrt2)\) |
| Only boundary 3, two missing | \(12(15.32)+6\) |
| One missing, diagonal at least 16 | \(16(8+6/\sqrt2)\) |
| One missing at 3 | \(12(19)\) |

One missing at 4 already violates the original height cap.

In both rows at 3 the two interchangeable ends of the shared
\(E_6\) have indices 2 and 6. An earlier computation incorrectly
used 5 in place of 6. The [corrected argument](compact_e8_overlap.md#two-or-more-missing-walls)
uses an affine fork and retains the cross term with node 4 even
when it is an opposite singleton.

## The \(D_7\) intersection

When only 6 is missing, \(F_q(N_6)^2=(1-r^2-y^2)/8>1/10\)
where \(F_q(Y)=-rq\cdot Y\), and likewise \(F_p(M_6)^2>1/10\).
The [singleton argument](compact_e8_overlap.md#the-two-singleton-walls-in-the-d_7-case)
gives three heavy contacts
\[
        g=-N_6\cdot M_6,\qquad u=-N_6\cdot e,\qquad v=-n\cdot M_6 .
\]
All three are dotted. A finite heavy contact would give squared
height at most \(1/10\) by the [seven-face bound](compact_d9_second_bond_gap.md#projection-onto-the-physical-ridge).

In fact each of \(g,u,v\) exceeds \(t=\sqrt{10/9}\).
For the first two, put \(T=M_6,e\) respectively and
\(a=-N_6\cdot T\). The point
\[
                       Z=(aN_6+T)/\sqrt{a^2-1}
\]
has square \(-1\) and is future by the sign of its product with an
interior point. It lies on \(N_6\), has negative product with \(T\)
and satisfies every other wall by acuteness. Thus \(F_q(Z)\le1\).
Since \(F_q(T)=0\), we get \(a^2\ge 1/(1-F_q(N_6)^2)>10/9\).
The third contact follows with the ends exchanged.

The neighbor of 6 in the shared graph maps to 5 or 7. Hence (2)
gives \(h_6^2>8t^2+4+10t+t^2-1=13+10t\), while the analogous
calculation on \(n\) gives \((-q\cdot n)^2>8t^2-1\). In particular
\[
              \cosh^2\Delta>8(13+10t)+8t^2>197 .
\]

## A linear test of the saved points

The actual diameter lift averages the two ends with equal weights.
If \(N_{D_9}\) is the mass of \(D_9\) endpoints, a pair having
at least one such endpoint contributes at least \(1/2\) to that
mass. Using the inherited [diameter inequality](compact_angular_contact_balance.md)
\(\eta=10000/1212201\) on these pairs, every mixture therefore satisfies
\[
      D\le \kappa+2(\eta-\kappa)N_{D_9},\qquad \kappa=2/375 .
\]
This holds using only the two-\(E_8\) result. In the original
coordinates \(D=1-\sum_T E_T\). The [checker](../../scripts/check_compact_pair_deficit.py)
also tests the separate original radius variable, which must be
at least \(375/2\) in a pure \(E_8\) lift. The two tests are
independent of the [axis residual test](compact_tip_circuits.md).
No model has been modified or reoptimized. These deductions use the
cited geometric reductions and await independent review.
