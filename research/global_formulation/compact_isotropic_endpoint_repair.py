"""One transverse spatial vector at both ends of the stored isotropic relative-frame law."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement

from .compact_diameter_pair import metric


def law(point):
    r = point["diameter_D9_D9_0_1"]
    a = point["tubemark_D9_D9_m_0_a"]
    E = 1-r*r
    k = a/(1+r)
    V = a*a-r*r-k*k*E
    assert r>0 and E>0 and V>0 and point["diameter_D9_D9_0_0"]==1
    return dict(r=r, a=a, E=E, k=k, V=V)


def repair(point):
    """Center the residual given both actual endpoint frames. Other entries are unchanged."""
    data = law(point)
    k, E, V = data["k"], data["E"], data["V"]
    A = metric("D9")
    prefix = "tubemark_D9_D9_m_"
    out = dict(point)
    for i, j in combinations_with_replacement(range(9),2):
        FF = point[f"diameter_D9_D9_{i+2}_{j+2}"]
        out[f"{prefix}h{i}_h{j}"] = k*k*FF + V*(A[i][j]-FF/E)/8
    # Both endpoints have the same frame type. The parent takes exchange-orbits.
    for i, j in combinations_with_replacement(range(9),2):
        FG = point[f"diameter_D9_D9_{i+2}_{j+11}"]
        name = f"{prefix}h{i}_k{j}"
        out[name] = k*k*FG
    assert out.keys()==point.keys()
    data["changed_parent_coordinates"] = sum(out[key]!=value for key,value in point.items())
    return out, data


def extend_bessel(point, atom_record):
    """Exact sphere moments conditional on each stored axial projection."""
    from flint import fmpq
    from . import compact_endpoint_bessel as bessel, conic
    from .compact_nine_traces import trace_forms

    def rational(v):
        return Q(int(v.numerator),int(v.denominator))
    data = law(point)
    E,k,V = [fmpq(str(data[key])) for key in ("E","k","V")]
    C = trace_forms()[2]["D9"]
    co = [fmpq(str(c/2)) for c in C[1]]
    m = {(i,j):fmpq(0) for i in range(5) for j in range(5-i)}
    for weight, vector in zip(atom_record["weights"],atom_record["points"],strict=True):
        w = fmpq(str(weight))
        x = sum(c*fmpq(str(z)) for c,z in zip(co,vector,strict=True))
        assert w>0 and 0<=x and x*x<=E
        mu = k*x
        v = V*(1-x*x/E)/8
        # Uniform sphere in eight dimensions has fourth scalar moment (12/5)*variance².
        raw = [1, mu, mu*mu+v, mu**3+3*mu*v, mu**4+6*mu*mu*v+fmpq(12,5)*v*v]
        for i,j in m:
            m[i,j] += w*x**i*raw[j]
    assert m[0,0]==1
    moments = {degrees:rational(z) for degrees,z in m.items()}
    scalars = (data["r"],data["a"],data["a"])
    out = dict(point)
    for types in bessel.CELLS:
        _,_,registry = bessel.schema(types)
        mass = conic.value(registry[()],point)
        assert mass == int(types==("D9","D9"))
        for degrees,form in registry.items():
            v = mass*moments[degrees.count(bessel.U), degrees.count(bessel.V)]
            for i,scalar in enumerate(scalars):
                v *= scalar**degrees.count(i)
            if len(degrees)<=2:
                assert conic.value(form,point)==v,(types,degrees)
            else:
                key,=form
                assert form[key]==1 and key not in out
                out[key]=v
    for types in bessel.CELLS:
        tag,_,registry=bessel.schema(types)
        computed=sum(c*conic.value(registry[tuple(sorted(idx))],out) for c,idx in bessel.det_terms())
        assert computed==bessel.forced_price(point,types)["forced_slack"]>=0
    assert len(out)==len(point)+210
    return out
