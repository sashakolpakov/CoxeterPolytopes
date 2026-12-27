"""Necessary first- and second-edge moments at the remaining D9 maximum."""

from fractions import Fraction as Q

from .compact_distances import Row, root


DESCRIPTION = "research/global_formulation/compact_d9_opening_rows.md"
TAG = "d9_opening_"
X2_MAX = Q(249, 250)
T2_MAX = 2 * X2_MAX / (1 + X2_MAX**2)


def circle_rows(mass, t, r, tt, tr, lo, hi):
    """All inputs are integrals with the same nonnegative weight."""
    low_r = root(1-hi*hi)
    high_r = root(1-lo*lo, True)
    low_w = lo/(1+high_r)
    high_w = hi/(1+low_r)
    rows = {"t_low": t-lo*mass, "t_high": hi*mass-t,
            "r_low": r-low_r*mass, "r_high": high_r*mass-r,
            "tt_chord": (lo+hi)*t-lo*hi*mass-tt,
            "rr_chord": (low_r+high_r)*r-low_r*high_r*mass-(mass-tt),
            "tr_ll": tr-lo*r-low_r*t+lo*low_r*mass,
            "tr_hh": tr-hi*r-high_r*t+hi*high_r*mass,
            "tr_lh": lo*r+high_r*t-lo*high_r*mass-tr,
            "tr_hl": hi*r+low_r*t-hi*low_r*mass-tr}
    # Concavity of sqrt(1-t^2). Lower both endpoint ordinates.
    lval = root(1-lo*lo)
    slope = (low_r-lval)/(hi-lo)
    rows["arc_chord"] = r-slope*t-(lval-slope*lo)*mass
    for cut in (lo, (lo+hi)/2, hi):
        rows["tangent_"+str(len(rows))] = mass-cut*t-root(1-cut*cut)*r
    return rows, (low_w, high_w)


def forms(parent):
    variables = set(parent["variables"])
    def v(name):
        assert name in variables, name
        return Row({name: Q(1)})
    m = v("N_D9")
    first = v("flow_D9_mass")
    eqs, ges = {}, {}
    def eq(name, row):
        eqs[TAG+name] = dict(row)
    def ge(name, row):
        ges[TAG+name] = dict(row)

    groups = {}
    for name in sorted(variables):
        if name.startswith("flow_D9_wall_") and name.endswith("_mass"):
            suffix = name.removeprefix("flow_D9_wall_").removesuffix("_mass")
            mask, dotted = map(int, suffix.split("_"))
            groups[mask, dotted] = name
            forbidden_first = mask & 1 and (mask, dotted) != (1, 1)
            forbidden_second = mask & 2 and mask not in (2, 6)
            if forbidden_first or forbidden_second:
                eq("excluded_"+name, v(name))
                for i in range(9):
                    h = name.removesuffix("mass")+f"height_{i}"
                    eq("excluded_"+h, v(h))
    assert (1,1) in groups and (2,1) in groups
    eq("first_event", v(groups[1,1])-first)
    eq("component_mass", first-m)
    for i in range(9):
        name = groups[1,1].removesuffix("mass")+f"height_{i}"
        eq(f"first_height_{i}", v(name)-v(f"flow_D9_height_{i}"))
        eq(f"normal_{i}", v(f"normal_product_D9_0_{i}"))
        if i:
            eq(f"distinct_{i}", v(f"distinct_D9_0_{i}")-m)
            eq(f"transverse_{i}", v(f"transverse_D9_0_{i}"))
    eq("second_tilt", v("transverse_D9_1_0"))
    eq("first_centre_tilt", v("centre_transverse_D9_0"))
    eq("first_distance", v("T_D9_0")-v("Z_D9_0"))
    eq("first_scale", v("wall_scale_D9_0")-m+2*v("Y_D9_0"))

    k_lo, k_hi = root(Q(1,2)), root(Q(1,2),True)
    t1_lo, t1_hi = k_lo/T2_MAX, root(Q(79,128),True)
    t2_lo = k_lo/t1_hi
    ge("second_height", X2_MAX*m-v("X_D9_1"))
    t12 = v("time_product_D9_0_1")
    dotted = v(groups[2,1])
    ge("time_product_min", t12-k_lo*m)
    ge("time_product_finite", k_hi*m+(t1_hi*T2_MAX-k_hi)*dotted-t12)

    for i,(lo,hi) in enumerate(((t1_lo,t1_hi),(t2_lo,T2_MAX))):
        t = v(f"T_D9_{i}")
        r = m-2*v(f"Y_D9_{i}")
        tt = v(f"time_product_D9_{i}_{i}")
        tr = t-4*v(f"angle_third_D9_{i}")
        rows, (w_lo,w_hi) = circle_rows(m,t,r,tt,tr,lo,hi)
        for name, row in rows.items():
            ge(f"axis_{i}_{name}", row)
        w = v(f"W_D9_{i}")
        ge(f"axis_{i}_half_low", w-w_lo*m)
        ge(f"axis_{i}_half_high", w_hi*m-w)
        for j in range(9):
            cross = v(f"time_product_D9_{min(i,j)}_{max(i,j)}")
            tj = v(f"T_D9_{j}")
            ge(f"multiplied_{i}_{j}_low", cross-lo*tj)
            ge(f"multiplied_{i}_{j}_high", hi*tj-cross)

        # The law on (i,i+2) observes the full circle for axis i
        # multiplied by five positive monomials in the other edge.
        for state in ("left","right","2","3","4","5","6","tail"):
            for j in range(5):
                moment = [v(f"law_D9_{i}_{i+2}_{state}_{a}_{j}") for a in range(5)]
                if i == 0 and state == "left":
                    for a, value in enumerate(moment):
                        eq(f"empty_tilt_{a}_{j}", value)
                else:
                    rows, _ = circle_rows(*moment,lo,hi)
                    for name, row in rows.items():
                        ge(f"law_{i}_{state}_{j}_{name}", row)

    # On the finite second event, the two D7 attachments imply .95<y1<.99.
    # Every mass outside this event is bounded by its all-opening interval.
    f1_lo, f1_hi = root(1-Q(99,100)**2/2), root(1-Q(19,20)**2/2,True)
    both = v(groups[6,0]) if (6,0) in groups else Row()
    both_lower = root(1-Q(24,25)**2/2)
    for i,(lo,hi,fl,fh) in enumerate(((t1_lo,t1_hi,f1_lo,f1_hi),
                                       (t2_lo,T2_MAX,k_lo/f1_hi,k_hi/f1_lo))):
        assert lo <= fl <= fh <= hi
        t = v(f"T_D9_{i}")
        extra_low = both_lower-fl if i == 0 else 0
        extra_high = fh-k_hi/both_lower if i == 1 else 0
        ge(f"finite_time_{i}_low", t-fl*m+(fl-lo)*dotted-extra_low*both)
        ge(f"finite_time_{i}_high", fh*m+(hi-fh)*dotted-extra_high*both-t)
    return eqs, ges


def controls():
    # The two roots projected from n1 and n2 have squared lengths 1/2 and
    # 1/4 along U1 and U2 respectively. Use rational squared coordinates.
    k = Q(1,2)
    assert (X2_MAX-Q(21,100))**2 > Q(3,4)*(1-Q(21,50)**2)
    assert T2_MAX == Q(124500,124501)
    assert Q(131071,131072)**2 > 2-1/T2_MAX**2
    cap = Q(79,128)
    assert cap == 1-Q(7,8)**2/2
    max_p2 = 2*(Q(81,100)+Q(1,2))**2
    assert (4*Q(81,100)-1)**2 > 5
    assert 2*(max_p2-Q(1,2))/(2*max_p2-Q(1,2)) < Q(24,25)**2
    # Finite and dotted zero-contact equations as rational identities in
    # P^2 and the attachment cost u. The high-cost example tests a dotted
    # opening. Thresholds of the geometric proof are checked separately.
    for u, p2 in ((Q(1,2),Q(7,2)),(Q(7,8),Q(5,2)),(Q(0),Q(12))):
        y2 = 2*(p2+u-1)/(2*p2+u-1)
        t1_sq = 1-y2/2
        t2_sq = (2*p2+u-1)/(2*p2)
        assert t1_sq*t2_sq == k and Q(7,8)**2 <= y2 < 1
    # Genuine rational points on the unit circle at several positions.
    checked = 0
    for lo,hi in ((root(k)/T2_MAX,root(cap,True)),(root(k)/root(cap,True),T2_MAX)):
        for w in (Q(3,7),Q(9,20),Q(4,9),Q(2,3),Q(3,4),Q(9,10)):
            t,r = 2*w/(1+w*w),(1-w*w)/(1+w*w)
            if lo <= t <= hi:
                rows,(l,h) = circle_rows(Q(1),t,r,t*t,t*r,lo,hi)
                assert all(value >= 0 for value in rows.values()) and l <= w <= h
                checked += 1
    assert checked >= 5
    return dict(circle_atoms=checked, squared_contact_controls=3,
                squared_height_cap_verified=True, dotted_tail_bound_verified=True)
