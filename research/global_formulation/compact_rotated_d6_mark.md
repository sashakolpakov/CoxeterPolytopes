# An interior rational \(D_6\) frame at the 601 singleton orientation

Start with the fixed-nine parent mark whose normalized direct \(D_6\) heights are \(b=(0,66/601,0,132/601,0,0)\). Keep the singleton amplitudes, their fluctuation law, the incidence data at the two diameter endpoints and their shared-wall moments. Write \(C\) for the inverse \(D_6\) Gram. Set \(h_i=1\) for \(i\ne3\) and \(h_3=-\sum_{i\ne3}(Cb)_i/(Cb)_3\), so \(b^TCh=0\). With \(u=1/1000,\ k=u^2(h^TCh)/(b^TCb)\) use
\[
 b'=\frac{(1-k)b+2u h}{1+k}.
\]
Then \(b'^TCb'=b^TCb\). The direct heights at both endpoints are \(t b'\) and their wall coefficients \(tCb'\), where \(t=(1-r)/2,\ r=1/10000\). The implementation checks all six direct heights exceed \(r/6\). All three singleton direct heights, even after each allowed signed fluctuation, exceed the same threshold. In every occupied atom, every four-wall subset therefore contains a positive-height wall at both diameter endpoints.

The full point constructor recomputes every old joint moment involving these heights and coefficients. It preserves the eight-atom transverse energy and the two-end cross energy. Its verification against all parent and appended cones belongs to the caller's complete replay. A rational marked-moment assignment alone supplies neither the other chamber walls nor a compact realization. [Rational point constructor](compact_rotated_d6_mark.py)
