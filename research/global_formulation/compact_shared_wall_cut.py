"""The D9 shared second/third wall forces mass in the first two edge moments."""
from fractions import Fraction as Q
from math import isqrt

from . import compact_half_edge_support as half
from .compact_conditional_moments import mixed
from .compact_distances import Model, Row

NOTE = "research/global_formulation/compact_shared_wall_cut.md"
BLOCK = "half_support_D9_0_with_1_high_interval"
NAME = "d9_shared_second_third_first_two_edge_moment_floor"
MASS = "flow_D9_wall_6_0_mass"
VECTOR = (Q(42112289,10**8), Q(-90700359,10**8))
FLOOR = Q(3019,200000000000)


def root_bounds(x):
    scale = 1 << 128
    a = isqrt(x.numerator*scale**2//x.denominator)
    return Q(a,scale),Q(a+1,scale)


def atom_floor(m, lo, hi, speed):
    """A rational lower bound for the factored scalar at an actual label."""
    g = root_bounds(Q(1,2)) if m==4 else tuple((1+x)/4 for x in root_bounds(Q(5)))
    ds = [4*x*x+4*x+Q(1,2) for x in g]
    a = root_bounds((2*g[0]+1)**2/(2*ds[1]))[0]
    b = root_bounds((2*g[1]+1)**2/(2*ds[0]))[1]
    x = a/(1+root_bounds(1-a*a)[1])
    y = b/(1+root_bounds(1-b*b)[0])
    upper_time2 = 1/(root_bounds(Q(2))[0]*a)
    left,right = VECTOR
    s0,s1 = left+right*y,left+right*x
    power = 0 if s0<=0<=s1 else min(s0**2,s1**2)
    assert speed>upper_time2 and lo<x<=y<hi
    return (speed-upper_time2)*(x-lo)*(hi-y)*power/(1+y*y)**2


def build(parent):
    m=Model(9)
    def var(k):
        return m.var(k)
    s=half.power_moments(var("N_D9"),var("W_D9_0"),var("T_D9_0"),var("Y_D9_0"),
                         var("time_product_D9_0_0"),var("angle_third_D9_0"))
    var("T_D9_1")
    var("time_product_D9_0_1")
    u=mixed(m,"D9",0,1)
    intervals=half.support()
    lo,hi=intervals["D9",0]
    edge_high=intervals["D9",1][1]
    speed=2*edge_high/(1+edge_high**2)
    z=[speed*v-x for v,x in zip(s[:5],u,strict=True)]
    d=[-z[k+2]+(lo+hi)*z[k+1]-lo*hi*z[k] for k in range(3)]
    literal=next(v["entries"] for v in parent["blocks"] if v["name"]==BLOCK)
    assert literal==[[d[0],d[1]],[d[1],d[2]]]
    q,p=VECTOR
    row=dict(q*q*d[0]+2*p*q*d[1]+p*p*d[2]-FLOOR*var(MASS))
    floors = [atom_floor(k,lo,hi,speed) for k in (4,5)]
    assert min(floors)>=FLOOR
    assert set(row)<=set(parent["variables"])
    return dict(name=NAME,entries=[[row]]),dict(half_interval=[lo,hi],second_speed_upper=speed,
             square_vector=VECTOR,exact_common_floor=FLOOR,independent_dyadic_lower_bounds=floors)
