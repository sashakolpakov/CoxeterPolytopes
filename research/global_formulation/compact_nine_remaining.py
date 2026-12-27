"""Consequences of the regional wall checks on the same diameter pair."""
from fractions import Fraction as Q
from .compact_distances import root


def positive(a,b):
    """Return whether a+b sqrt(2) is strictly positive."""
    if a >= 0 and b >= 0:
        return bool(a or b)
    if a <= 0 and b <= 0:
        return False
    return (a*a > 2*b*b) if a > 0 else (2*b*b > a*a)


def build(variables):
    m = "N_D9"
    u = "flow_D9_wall_2_0_mass"
    five = "shared_wall_D9_6_label5_mass"
    M = "flow_D9_wall_6_0_mass"
    b0,b2 = (f"law_D9_1_3_left_{i}_0" for i in (0,2))
    v = "normal_product_D9_1_1"
    t11,t12,t22 = ("time_product_D9_"+ij for ij in ("0_0","0_1","1_1"))
    upper = root(Q(1,2),True)
    one = Q(1)
    eq = {"remaining_fork_unshared":{u:one}, "remaining_fork_five":{five:one},
          "remaining_fork_tilt":{b0:one,M:-one},
          "remaining_fork_square":{v:one,b2:Q(-2),M:Q(1,2)}}
    rows = {"remaining_time_pair":{m:upper,t12:-one},
            "remaining_second_square":{m:Q(15,16),t22:-one},
            "remaining_first_square":{m:Q(-8,15),t11:one},
            "remaining_long_scale":{"N_E8":Q(-691,1000),"time_product_E8_4_4":one,
                "normal_product_E8_4_4":-one,"transverse_E8_4_3":Q(-32,25)}}
    assert all(r.keys() <= variables for r in [*eq.values(),*rows.values()])
    assert root(Q(1,2))**2 < Q(1,2) < upper**2
    # In order four t2^2=1-h^2=sqrt(2)-1/2. t1^2=1/(2 t2^2).
    controls=[]
    for name,x,y in [("four",Q(-1,2),one),("pure_low",Q(64,79),Q(0)),
                     ("pure_high",Q(15,16),Q(0))]:
        scale = 2*(x*x-2*y*y)
        assert scale and positive(x,y)
        first = (x/scale,-y/scale)
        assert first[0]*x+2*first[1]*y==Q(1,2) and first[0]*y+first[1]*x==0
        a = Q(int(name=="four"))
        point = {key:(Q(0),Q(0)) for key in variables}
        point.update({m:(one,0),M:(a,0),b0:(a,0),b2:(a,-a/2),v:(3*a/2,-a),
                      t12:(0,Q(1,2)),t11:first,t22:(x,y)})
        assert point[v]==(a*(1-x),-a*y)
        def pair(row):
            return tuple(sum(c*point[k][j] for k,c in row.items()) for j in (0,1))
        assert all(pair(row)==(0,0) for row in eq.values())
        for row in rows.values():
            z = pair(row)
            assert z==(0,0) or positive(*z)
        controls.append(name)
    c,h=Q(9,10),Q(1716,10000)
    assert 8*c**3-4*c*c-4*c+1 < 0 and 24*c*c-8*c-4 > 0
    assert (3-h)**2 < 8 and Q(1733,1000)**2 > 3
    exceptional=rows["remaining_long_scale"]
    for H,V,tt in [(Q(0),Q(0),1-1/(4*c*c)),(Q(1733,1000)*h/2,3*h*h,1-h*h)]:
        mass=one
        value=dict(zip(("N_E8","transverse_E8_4_3","normal_product_E8_4_4",
                        "time_product_E8_4_4"), (mass,H,V,tt),strict=True))
        assert sum(coeff*value[key] for key,coeff in exceptional.items())>0
    return eq,[dict(name=k,entries=[[r]]) for k,r in rows.items()],dict(
        fork_regressions=controls,exceptional_envelopes=2,product_upper=upper)
