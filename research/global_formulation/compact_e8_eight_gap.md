# A pure order-eight wall and all other exterior walls

Use the [pure order-eight setting](compact_e8_eight_middle.md) with
\(\operatorname{sech} K\ge15155/16384\), including the original walls
\(E_8,n,n'\), long-tip closer \(W\), and inverse Gram \(C\).
Put \(d=1+\sqrt2,\ k=1+d\), so \(2\sqrt d\sinh K=1\).
For **every** original wall \(T\) outside these eleven, with contacts
\(\beta_i=-T\cdot n_i\) on the eight old nodes, we obtain
\[
                  J=\beta^{\mathsf T}C\beta>1+4d.
\]
The proof includes walls missing the old edges. The claim awaits
independent review and leaves larger dotted openings unresolved.

Let \(b=-T\cdot n,\ u=-T\cdot n',\ v=-T\cdot W,\ P=-T\cdot p\).
The [two-end identities](compact_e8_two_end.md) give
\[
 J-1=4d(b^2+u^2+2bu\cosh K),\quad P^2=J-1+b^2,\quad
 v=\sqrt d\,P-\sqrt{kR},\qquad R=((C\beta)_4/2)^2 .
\]
Some \(\beta_i\ge1/\sqrt2\) by the
[heavy contact rule](compact_walls/joint_returns.md#displacement-from-a-face-retaining-e_8).
Suppose \(J\le1+4d<10.657\). Then exactly one of \(b,u\) is positive,
since two positive contacts would give a sum exceeding one in
parentheses. The positive contact is \(t=c_l=\cos(\pi/l)\) for integer
\(l\ge3\), since compactness excludes parallelism. In particular
\(J=1+4dt^2\). From \(v\ge0\) we have
\[
 R\le\frac{d+1/4}{k}(J-1)<.781(J-1).
\]

## Contact supports

The diagonal and fourth indexed row of \(C\), numbered from zero, are
\((60,40,24,12,4,28,8,16)\) and \((12,10,8,6,4,8,4,6)\).
All off-diagonal entries avoiding node 4 are at least eight. Thus two
contacts off 4 cost at least \((8+12+16)/4=9\) and the heavy bond adds
at least two. A sole contact at 4 has \(R=J\), impossible.
The unique contact off 4 lies at 3, 6 or 7. Indeed a larger diagonal
costs at least 12 for a heavy contact, and a simple contact there
requires a heavy one at 4 and costs in total at least \(6+2+8/\sqrt2\).

If that contact is simple, \(J\ge2+2+4/\sqrt2>6\) while
\(J-R=(C_{ii}-C_{4i}^2/4)/4\le7/4\), contrary to the ratio bound.
If heavy with a further bond at 4, the cost for \(i=3,7\) is at least
\(1+6+6/\sqrt2\). For \(i=6\) write \(a=\beta_6\), so that
\[
 R\ge(1+2a)^2,\qquad J=R+4a^2,\qquad a<.88 .
\]
But \((4a^2-1)/R\le(2a-1)/(2a+1)<.219/.781\), again impossible.

For a sole contact at 3, \(R=3J/4>.781(J-1)\) in the entire range.
At 7 the only orders allowed by \(J=16\beta_7^2\) are four and five.
The corresponding values of \(t^2=(J-1)/(4d)\) lie strictly between
\(c_5^2,c_6^2\) and between \(c_{22}^2,c_{23}^2\), respectively.

## A sole contact at 6

Here \(J=8a^2,\ R=J/2\). For \(a<1\) the
[finite middle calculation](compact_e8_eight_middle.md#gaps-in-the-angle-spectrum)
already gives gaps for \(t^2\). Its first row uses only the formula
\(t^2=(8a^2-1)/(4d)\) and \(a=c_m,\ m\ge4\).
For \(a>1\) we have \(t^2>7/(4d)>c_5^2\), so \(l\ge6\).
Put \(e=0\) for \(b=0\), and \(e=1/4\) for \(u=0\). Then
\[
 v=2\sqrt{d(d+e)}\,t-\sqrt{k(1+4dt^2)/2}.
\]
This function increases since the derivative of the subtracted
radical is less than \(\sqrt{2kd}<2d\). Endpoint checks yield

| \(e\) | \(l\) | Strict gap for \(v\) |
|---|---|---|
| \(0\) | \(6\)–\(8\) | \((0,c_3)\) |
| \(0\) | \(\ge9\) | \((c_3,c_4)\) |
| \(1/4\) | \(6\)–\(7\) | \((c_3,c_4)\) |
| \(1/4\) | \(\ge8\) | \((c_4,c_5)\) |

The [rational checker](../../scripts/check_compact_e8_eight_gap.py)
includes the limiting upper endpoint \(t=1\) for both infinite rows,
and repeats the finite checks using the same path determinant bounds.
This exhausts the possible supports. For example, a dotted middle
closer with no other old component contact must therefore satisfy
\(a>\sqrt{(1+4d)/8}\).
