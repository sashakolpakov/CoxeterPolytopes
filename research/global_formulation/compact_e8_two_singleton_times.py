"""Physical singleton edges at both ends of one diameter."""
from fractions import Fraction as Q
from itertools import combinations,product

from .compact_edge_axial_dominance import add

NOTE="research/global_formulation/compact_e8_two_singleton_times.md"


def speed_rows(variables):
    def unit(v):return {v:Q(1)}
    one=unit("");m=unit("N_A1");n=unit("N_D9")
    t2=unit("time_product_A1_0_0")
    D={"":Q(1),**{k:Q(-1) for k in variables if k.startswith("E_")}}
    de=add((1,m),(-1,unit("E_A1")),(-1,unit("E_E8")))
    dd=add((1,n),(-1,unit("E_D9")))
    s0=Q(41,1000);R=Q(1,11);r0=2*s0*s0/(1-s0*s0)
    k=(Q(1,23)-s0*s0)/(R*R-r0*r0)
    b=s0*s0-k*r0*r0
    assert 0<b<s0*s0 and k>0 and r0/(2+r0)==s0*s0 and b+k*R*R==Q(1,23)
    rows={
        "jung_exact":add((1,one),(-121,D)),
        "jung_E8":add((1,m),(-121,de)),
        "jung_D9":add((1,n),(-121,dd)),
        "both_ends_unconditional":add((23,t2),(2,one),(-2,m),(-121,D)),
        "both_ends_type_deficits":add((23,t2),(-121,de),(121,dd)),
        "both_ends_type_jung":add((23,t2),(-121,de),(1-23*s0*s0,n)),
        "both_ends_supported_type_deficits":add((1,t2),(-b,m),(-k,de),(k,dd)),
        "both_ends_supported_type_jung":add((1,t2),(-b,m),(-k,de),(k*R*R-(s0*s0-b),n)),
    }
    y=unit("Y_A1_0");ys=s0*s0/4
    new_r0=2*s0*s0
    slope=(Q(1,22)-s0*s0)/(R*R-new_r0*new_r0)
    intercept=s0*s0-slope*new_r0**2
    assert 0<intercept<s0*s0 and intercept+slope*R*R==Q(1,22)
    eta=Q(139,100);at_cap=eta*R*R
    assert 0<at_cap<Q(1,2) and 4*at_cap*(1-at_cap)<R/2
    rows.update({
        "two_feet_unconditional":add((22,t2),(2,one),(-2,m),(-121,D)),
        "two_feet_type_deficits":add((2,t2),(-11,de),(11,dd)),
        "two_feet_type_jung":add((22,t2),(-121,de),(1-22*s0*s0,n)),
        "two_feet_supported_type_deficits":add((1,t2),(-intercept,m),(-slope,de),(slope,dd)),
        "two_feet_supported_type_jung":add((1,t2),(-intercept,m),(-slope,de),(slope*R*R-(s0*s0-intercept),n)),
        "two_feet_Y_type_deficits":add((1,y),(-eta,de),(eta,dd)),
        "two_feet_Y_type_jung":add((1,y),(-eta,de),(eta*R*R-ys,n))
    })
    ds=add((2,unit("time_product_D9_0_0")),(-1,n))
    assert Q(1)-Q(7,8)**2==Q(15,64) and 1/(4*Q(15,64))>1
    rows.update({
        "old_D9_physical_foot":add((1,ds),(-1,dd)),
        "all_types_dotted_squares":add((1,ds),(1,t2),(-1,D)),
        "E8_singleton_diameter_floor":add((1,t2),(-1,de)),
        "both_types_stronger_speed":add((2,t2),(-11,de),(9,dd)),
        "both_types_stronger_Y":add((1,y),(-eta,de),(eta-Q(1,4),dd)),
    })
    from .compact_e8_singleton_pair import PAIR_BOUNDS
    for label,(weight,bound) in PAIR_BOUNDS.items():
        a=bound/(2*R)
        rows["mixed_first_diameter_"+label]=add((1-weight,unit("W_A1_0")),(weight,unit("X_A1_0")),
                                               (-a,de),(a-1/(2*R),dd))
    # Every ordered endpoint pair now obeys sigma_p sigma_q >= r/2,
    # including the two repeated-wall pairs resolved by rank-seven incidence.
    rows["all_type_speed_product"]=add((2,t2),(2,ds),(-11,D))
    rows["mixed_distinct_E8"]=add((2,t2),(-11,de),(11-Q(32,15),dd))
    for weight in (Q(1,2),Q(2,3),Q(3,2),Q(2)):
        tag=f"all_type_weight_{weight.numerator}_{weight.denominator}"
        hc=1/(2*R)
        rows[tag+"_D"]=add((weight,ds),(1/weight,t2),(-hc*weight,dd),(-2*hc+hc*weight,de))
        rows[tag+"_E"]=add((weight,ds),(1/weight,t2),(-2*hc+hc/weight,dd),(-hc/weight,de))
    return rows,dict(singleton_speed_floor=s0,radius_cap=R,switch_radius=r0,secant_slope=k,secant_intercept=b,
                     chosen_foot_switch_radius=new_r0,chosen_foot_secant_slope=slope,chosen_foot_secant_intercept=intercept,
                     Y_squared_radius_slope=eta)


def repeated_pair_control():
    def deletions(edges):
        found=[]
        for drop in range(8):
            nodes=set(range(8))-{drop}
            graph={i:{j for j in nodes if tuple(sorted((i,j))) in edges} for i in nodes}
            hub=[i for i in nodes if len(graph[i])==3]
            if len(hub)!=1:continue
            lengths=[]
            for a in graph[hub[0]]:
                prev,here=hub[0],a
                depth=1
                while len(graph[here])==2:
                    next_node,=graph[here]-{prev}
                    prev,here=here,next_node;depth+=1
                lengths.append(depth)
            if sorted(lengths)==[1,1,4]:found.append(drop)
        return found
    diagrams={"D7_A1":{(i,i+1) for i in range(5)}|{(4,6)},
              "D8":{(i,i+1) for i in range(6)}|{(5,7)},
              "E8":{(i,i+1) for i in range(6)}|{(4,7)}}
    checked={name:deletions(e) for name,e in diagrams.items()}
    assert checked=={"D7_A1":[7],"D8":[0],"E8":[6]}
    assert Q(2,7)<Q(54,100)**2 and Q(8,3)**2>7 and (Q(65,100)*(1+Q(8,3)))**2<6
    assert Q(2,9)<Q(48,100)**2 and Q(3,2)**2>2 and (Q(58,100)*(3+Q(3,2)))**2<7
    cap=Q(8,7)
    assert 1+(2*cap*cap-1)/2<11 and Q(79,77**2)<Q(3,25)**2 and (1-2*Q(3,25))**2>Q(1,2)
    # Algebraic identities for both signs are polynomial after clearing denominators.
    for a in map(Q,range(2,8)):
        hs=2*a*a-1;cr=hs/(a*a-1);sig=1-1/(a*a)
        assert sig*(2*cr-1)==3-1/(a*a)
        assert a*cr-(cr-1)==1+hs/(a+1)
        assert sig*(a*cr+(cr-1))==(a+1)*(2*a-1)/a
    return dict(unique_D7_deletions=checked,all_three_terminal_tests_prevent_D7_face=True,
                repeated_ED_and_DD_pairs_excluded=True,same_sign_mixed_estimate="<3/25",
                distinct_E8_dual_product_squared=Q(1,2),same_D9_exact_lower_multiple_of_r=2)


def polygon_control():
    # Regular compact right-angled hexagon, vertex distance coshes 1,2,4,5.
    # Outward side normals have Gram -1+2 cos((i-j) pi/3).
    trig=(Q(1),Q(1,2),Q(-1,2),Q(-1),Q(-1,2),Q(1,2))
    def cross(i,j):return 1-2*trig[(i-j)%6]
    def dist(i,j):return 3-2*trig[(i-j)%6]
    def ends(i,d):
        return ((i-1)%6,(i+1)%6) if d==1 else (i%6,(i-2)%6)
    separate=shared=0
    for (i,p),(j,q) in combinations(product(range(6),(-1,1)),2):
        a,b=ends(i,p);c,d=ends(j,q)
        if {a,b}=={c,d}:continue
        s=4*cross(a,c)+2*cross(a,d)+2*cross(b,c)+cross(b,d)
        assert s==3*dist(i,j)
        overlap={a,b}&{c,d}
        if overlap:
            wall,=overlap
            i0=i if a==wall else (i+p)%6
            j0=j if c==wall else (j+q)%6
            assert Q(3,4)*dist(i0,j0)>=1
            shared+=1
        else:
            assert min(cross(x,y) for x,y in product((a,b),(c,d)))>=0 and s>=Q(1,2)
            x,y=next((x,y) for x,y in product((a,b),(c,d)) if cross(x,y)>0)
            i0=i if x==a else (i+p)%6
            j0=j if y==c else (j+q)%6
            assert Q(3,4)*dist(i0,j0)>=cross(x,y)>=Q(1,2)
            separate+=1
    assert separate>0 and shared>0
    return dict(compact_hexagon_side_cosh=2,diameter_cosh=5,distinct_wall_transports=separate,one_shared_wall_transports=shared)
