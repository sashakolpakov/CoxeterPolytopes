"""A third vertex maximizing distance to the line of a compact diameter."""
from collections import defaultdict
from copy import deepcopy
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement

from flint import fmpq_mat

from . import conic, compact_diameter_pair as pair
from .compact_nine_traces import trace_forms

NOTE = "research/global_formulation/compact_diameter_transverse_mark.md"


def forms(types, old, metrics, inverses):
    n = len(metrics[0])
    tag = "tubemark_" + "_".join(types).replace(":", "_")
    f, g, Z = old["f"], old["g"], old["z"]
    h = [f"h{i}" for i in range(n)]
    k = [f"k{i}" for i in range(n)]
    pairs = list(combinations(range(n), 2))
    c = {(i,j):f"c{i}_{j}" for i,j in pairs}
    rev = {0:0, 1:1, "a":"b", "b":"a"}
    for i in range(n):
        for x,y in ((f[i],g[i]),(h[i],k[i]),(f"l{i}",f"m{i}"),(f"x{i}",f"y{i}")):
            rev[x],rev[y] = y,x
        for j in range(n):
            rev[Z[i][j]] = Z[j][i]
    variables, blocks, equations, face_defs = {}, [], {}, {}
    def order(x):
        return (0,x) if isinstance(x,int) else (1,x)
    def sorted_pair(x,y):
        return tuple(sorted((x,y),key=order))
    def pos(x,y):
        if isinstance(x,int) and isinstance(y,int):
            return old["coord"](x,y)
        a = sorted_pair(x,y)
        if types[0] == types[1]:
            b = sorted_pair(rev.get(x,x),rev.get(y,y))
            a = min((a,b),key=lambda z:tuple(map(order,z)))
        name = tag+"_m_"+str(a[0])+"_"+str(a[1])
        variables[name] = a
        return name
    def form(terms):
        e = defaultdict(Q)
        for coeff,x,y in terms:
            if coeff:
                e[pos(x,y)] += coeff
        return {v:s for v,s in e.items() if s}
    def eq(label, terms):
        equations[tag+"_"+label] = form(terms)
    def ge(label, terms):
        blocks.append(dict(name=tag+"_"+label,entries=[[form(terms)]]))
    def psd(label, coords):
        blocks.append(dict(name=tag+"_"+label,entries=[[{pos(i,j):Q(1)} for j in coords] for i in coords]))
    def quad(H,d,e):
        return [(H[i][j],d[i],e[j]) for i in range(n) for j in range(n)]
    psd("joint",[*range(old["size"]),"a","b",*h,*k,"u","c","W"])
    eq("inverse_square",[(1,0,"u"),(-1,1,1)])
    eq("distances_square",[(1,0,"c"),(-1,"a","a"),(-1,"b","b")])
    eq("radius",[(1,1,"W"),(-2,"a","b"),(1,1,"c"),(1,1,0),(-1,1,"u")])
    ge("vertex_angle",[(1,"a","b"),(-1,0,1)])
    blocks.append(dict(name=tag+"_positive_radius",entries=[
        [{pos(0,"W"):Q(1)},{pos(0,0):Q(1)}],[{pos(0,0):Q(1)},{pos(0,"reciprocal_W"):Q(1)}]]))
    for side,(A,C,heights,third,other,a,b,cross) in enumerate((
            (metrics[0],inverses[0],f,h,k,"a","b",Z),
            (metrics[1],inverses[1],g,k,h,"b","a",list(map(list,zip(*Z)))))):
        ge(f"distance_below_diameter_{side}",[(1,0,0),(-1,0,a)])
        ge(f"distance_above_zero_{side}",[(1,0,a),(-1,0,1)])
        eq(f"energy_{side}",[*quad(C,third,third),(-1,a,a),(1,1,1)])
        eq(f"axial_{side}",[*quad(C,third,heights),(-1,0,a),(1,1,b)])
        for j in range(n):
            qheight = g[j] if side==0 else f[j]
            eq(f"transport_{side}_{j}",[(C[i][l],cross[i][j],third[l]) for i in range(n) for l in range(n)]
               +[(1,1,other[j]),(-1,a,qheight)])
            ge(f"contained_{side}_{j}",[(1,0,third[j])])
            ge(f"height_bound_{side}_{j}",[(1,0,a),(-1,0,third[j])])
        for mask in range(1,1<<n):
            I = [i for i in range(n) if mask&(1<<i)]
            inv = fmpq_mat([[str(A[i][j]) for j in I] for i in I]).inv()
            z = f"z{side}_{mask}"
            rev[z]=f"z{1-side}_{mask}"
            coefficients = [(Q(str(inv[u,v])),heights[i],heights[j]) for u,i in enumerate(I) for v,j in enumerate(I)
                            if inv[u,v]]
            face_defs[z] = form(coefficients)
            eq(f"face_projection_{side}_{mask}",[(1,0,z)]+[(-s,i,j) for s,i,j in coefficients])
            psd(f"projection_moments_{side}_{mask}",[0,"u","W",z])
            ge(f"projection_range_{side}_{mask}",[(1,0,0),(-1,0,"u"),(-1,0,z)])
            ge(f"maximum_{side}_{mask}",[(1,"u","W"),(1,z,"W"),(-1,0,z),(1,z,"u"),(1,z,z)])
    # The nine actual unit normals of the link share the two ambient endpoint projections.
    wall = [[{pos(0,0):Q(1)} if i==j else {pos(0,c[min(i,j),max(i,j)]):Q(-1)} for j in range(n)]
            for i in range(n)]
    ld = [f"l{i}" for i in range(n)]
    md = [f"m{i}" for i in range(n)]
    X = [f"x{i}" for i in range(n)]
    Y = [f"y{i}" for i in range(n)]
    for i in range(n):
        wall[i].extend(({pos(0,ld[i]):Q(1)},{pos(0,md[i]):Q(1)}))
    cross = form([(1,"a","b"),(-1,0,1)])
    wall.extend((
        [{pos(0,v):Q(1)} for v in ld]+[form([(1,"a","a"),(-1,1,1)]),cross],
        [{pos(0,v):Q(1)} for v in md]+[cross,form([(1,"b","b"),(-1,1,1)])]
    ))
    blocks.append(dict(name=tag+"_third_vertex_wall_gram",entries=wall))
    simple,nonright=[],[]
    for i,j in pairs:
        e,s=f"e{i}_{j}",f"s{i}_{j}"
        b=c[i,j]
        simple.append(s);nonright.append(e)
        ge("simple_lower_"+s,[(1,0,s)])
        ge("heavy_lower_"+s,[(1,0,e),(-1,0,s)])
        ge("right_lower_"+s,[(1,0,0),(-1,0,e)])
        ge("angle_lower_"+s,[(1,0,b),(-Q(7,10),0,e),(Q(1,5),0,s)])
        ge("angle_upper_"+s,[(1,0,e),(-Q(1,2),0,s),(-1,0,b)])
    ge("at_least_two_bonds_or_one_simple",[(1,0,v) for v in simple+nonright]+[(-2,0,0)])
    for side,(l,x,a) in enumerate(((ld,X,"a"),(md,Y,"b"))):
        for i in range(n):
            eq(f"normal_expansion_{side}_{i}",[(1,0,l[i]),(-1,0,x[i])]+[
                (1,c[min(i,j),max(i,j)],x[j]) for j in range(n) if i!=j])
            ge(f"normal_coefficient_{side}_{i}",[(1,0,x[i])])
            ge(f"wall_height_{side}_{i}",[(1,0,l[i])])
        eq(f"third_energy_{side}",[(1,u,v) for u,v in zip(l,x)]+[(-1,a,a),(1,1,1)])
        eq(f"third_cross_{side}",[(1,u,v) for u,v in zip(l,Y if side==0 else X)]+[(-1,"a","b"),(1,0,1)])
    psd("third_frame_moments",[0,1,"a","b",*ld,*md,*X,*Y,*c.values()])
    return variables,blocks,equations,face_defs


def cells():
    C=trace_forms()[2]
    for types in combinations_with_replacement(pair.TYPES,2):
        l,r=types
        A,B=pair.metric(l),pair.metric(r)
        tag="diameter_"+(l+"_"+r).replace(":","_")
        d=pair.cell(tag,A,C[l],B,C[r],l==r,types)
        yield types,d,forms(types,d,(A,B),(C[l],C[r]))


def build(parent):
    metadata=deepcopy(parent["metadata"])
    assert metadata["threshold"]==metadata["upper_dimension"]==9
    names=[];blocks=[];eq={}
    for types,d,(coords,rows,identities,_) in cells():
        names.extend(coords);blocks.extend(rows);eq.update(identities)
    metadata["equality_labels"].extend(eq)
    metadata["moment_coordinates"]["marked_vertex"].extend([[[v],v] for v in names])
    metadata["uniform_strengthening_level"]+=1
    metadata["actual_polytope_lift"]=NOTE
    full=conic.model(parent["variables"]+names,parent["blocks"]+blocks,parent["equations"]+list(eq.values()),metadata)
    return full,dict(added_variables=len(names),added_blocks=len(blocks),added_equations=len(eq),
                     face_maximum_comparisons=2*3*511)
