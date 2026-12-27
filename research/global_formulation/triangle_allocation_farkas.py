"""Lift a rational fixed-parent Farkas ray to an original-coordinate inequality.

Suppose an allocation coordinate was forced to zero by a row at a fixed
parent. After earlier zero deductions the row has zero constant and all
nonzero coefficients negative, orienting an equality if necessary. Start
with the native ray on the reduced fiber. Restore its representatives in
the original row units. In reverse deduction order a positive residual
on any removed variable can be reduced to zero using its forcing row.
This cannot increase another residual in the same or a later deduction
wave. Negative residuals are then canceled using original standalone
nonnegativity rows. Every forcing row has zero specialized constant, as
do the standalone rows. Thus the strict contradiction is preserved at the
fixed parent. A final independent weighted sum of the original unrestricted
equations and cones must eliminate every allocation variable and produce
the reported parent inequality. Its validity depends only on this last
identity and multiplier signs.
"""
from collections import Counter
from fractions import Fraction as F
import re

from . import conic


def _terms(total,row,weight):
    for name,c in row.items():
        value=total.get(name,F(0))+weight*c
        if value:
            total[name]=value
        else:
            total.pop(name,None)


def parse_ray(path,fiber):
    lines=[s.strip() for s in path.read_text(encoding="ascii").splitlines() if s.strip()]
    if lines[0]!="Dual ray (name, value):" or "All other entries are zero." not in lines:
        raise ValueError("Missing complete native rational dual ray")
    end=lines.index("All other entries are zero.")
    if lines[end+1:] not in ([] ,["No dual (rational) solution available."]):
        raise ValueError("Unrecognized data after native rational ray")
    counts={"e":len(fiber["equations"]),"g":len(fiber["blocks"])}
    ray={}
    for line in lines[1:end]:
        match=re.fullmatch(r"([eg])([0-9]{8})\s+(-?\d+(?:/[1-9]\d*)?)",line)
        if not match:
            raise ValueError("Malformed rational ray entry")
        tag,i,value=match.groups()
        key=tag,int(i)
        if key in ray or key[1]>=counts[tag] or not F(value):
            raise ValueError("Invalid, repeated or out-of-range ray entry")
        ray[key]=F(value)
    if not ray:
        raise ValueError("Empty native ray")
    scale=abs(next(iter(ray.values())))
    return {k:v/scale for k,v in ray.items()}


def _row(model,key):
    tag,i=key
    return model["equations"][i] if tag=="e" else model["blocks"][i]["entries"][0][0]


def _certificate_sum(model,multipliers):
    total={}
    for key,value in multipliers.items():
        if key[0]=="g" and value<0:
            raise ValueError("Negative multiplier on an original scalar cone")
        _terms(total,_row(model,key),value)
    return total


def _condition(row,point):
    constant=row.get("",F(0))
    result={}
    for v,c in row.items():
        if v in point:
            constant+=c*point[v]
        elif v and c:
            result[v]=c
    if constant:
        result[""]=constant
    return result


def _zero_proofs(rows,eliminated):
    reasons={}
    waves=[]
    while len(reasons)<len(eliminated):
        wave={}
        for key,row in rows.items():
            if "" in row:
                continue
            current={v:c for v,c in row.items() if v not in reasons}
            if not current:
                continue
            if all(c<0 for c in current.values()):
                sign=1
            elif key[0]=="e" and all(c>0 for c in current.values()):
                sign=-1
            else:
                continue
            for v in current:
                if v not in eliminated:
                    raise ValueError("Native fiber retained an additional provably zero coordinate")
                wave.setdefault(v,(key,sign))
        if not wave:
            raise ValueError("Missing original justification for an omitted fiber coordinate")
        reasons.update(wave)
        waves.append(wave)
    return waves


def _verify_original(parent,child,multipliers,point):
    row=_certificate_sum(child,multipliers)
    if not row.keys()<=point.keys()|{""}:
        raise ValueError("An allocation coefficient remains in the original-coordinate Farkas identity")
    score=conic.value(row,point)
    if score>=0:
        raise ValueError("The proposed global row does not strictly exclude the parent assignment")
    return row,score


def derive(parent,child,point,fiber,ray):
    names=set(parent["variables"])
    if set(point)!=names or child["variables"][:len(names)]!=parent["variables"]:
        raise ValueError("Wrong fixed-parent coordinate domain")
    if fiber["metadata"].get("parent_point_sha256")!=conic.digest_bytes(conic.canonical(point)):
        raise ValueError("The native reduced fiber belongs to a different fixed parent")
    ne,nb=len(parent["equations"]),len(parent["blocks"])
    if child["equations"][:ne]!=parent["equations"] or child["blocks"][:nb]!=parent["blocks"]:
        raise ValueError("The registered allocation LP changed a parent row")
    aux=set(child["variables"])-names
    free=set(fiber["variables"])
    if not free<=aux:
        raise ValueError("A fiber coordinate is not an allocation variable")
    removed=aux-free
    rows={}
    standalone={}
    for tag,start,end in (("e",ne,len(child["equations"])),("g",nb,len(child["blocks"]))):
        for i in range(start,end):
            key=tag,i
            orig=_row(child,key)
            rows[key]=_condition(orig,point)
            if tag=="g" and len(orig)==1:
                v,b=next(iter(orig.items()))
                if v in aux and b>0:
                    standalone.setdefault(v,(key,b))
    if standalone.keys()!=aux:
        raise ValueError("Missing original unconditioned allocation nonnegativity")
    ray_sum=_certificate_sum(fiber,ray)
    if set(ray_sum)!={""} or ray_sum[""]>=0:
        raise ValueError("The native ray is not an exact Farkas contradiction on the supplied fiber")
    targets={}
    for key in ray:
        ident=key[0],tuple(sorted(_row(fiber,key).items()))
        if ident in targets:
            raise ValueError("Duplicate reduced rows on the native ray support")
        targets[ident]=key
    lam=Counter()
    for k,row in rows.items():
        shrink={v:c for v,c in row.items() if v not in removed}
        if not shrink:
            continue
        scale=max(map(abs,shrink.values()))
        ident=k[0],tuple(sorted((v,c/scale) for v,c in shrink.items()))
        source=targets.pop(ident,None)
        if source is not None:
            lam[k]+=ray[source]/scale
    if targets:
        raise ValueError("Cannot recover original units for a rational ray representative")

    coeff={}
    for k,w in lam.items():
        _terms(coeff,rows[k],w)
    if coeff.get("",0)!=ray_sum[""] or any(v in free for v in coeff):
        raise ValueError("Restored representatives disagree with the reduced contradiction")
    waves=_zero_proofs(rows,removed)
    adjusted=0
    for wave in reversed(waves):
        for v,(k,sign) in wave.items():
            r=coeff.get(v,F(0))
            if r>0:
                c=rows[k][v]
                multiplier=-r/c
                if multiplier*sign<=0:
                    raise ValueError("The identified forcing row has incorrect sign")
                lam[k]+=multiplier
                _terms(coeff,rows[k],multiplier)
                adjusted+=1
    for v,r in list(coeff.items()):
        if not v:
            continue
        if r>0:
            raise ValueError("Positive residual after reverse zero deductions")
        k,b=standalone[v]
        lam[k]-=r/b
    lam={k:w for k,w in lam.items() if w}
    cut,score=_verify_original(parent,child,lam,point)
    if score!=ray_sum[""]:
        raise ValueError("Undoing zero deductions changed the exact contradiction")
    # Scale each cut to -1 at its source for comparable cross evaluations.
    lam={k:w/(-score) for k,w in lam.items()}
    cut=conic.times(-1/score,cut)
    again,unit=_verify_original(parent,child,lam,point)
    if again!=cut or unit!=-1:
        raise ValueError("Normalized exact original-row proof did not replay")
    return dict(row=cut,multipliers=[[t,i,w] for (t,i),w in sorted(lam.items())],
                native_ray_nonzero=len(ray),native_contradiction=ray_sum[""],
                eliminated_auxiliaries=len(removed),zero_waves=[len(s) for s in waves],
                positive_residual_repairs=adjusted,original_rows_used=len(lam),
                native_auxiliary_stationarity=True,original_auxiliary_stationarity=True)


def local_checks():
    """A two-wave zero deduction lifts the pruned contradiction -1 to x-1>=0."""
    from . import triangle_core_allocation as allocation
    def block(name,row):
        return dict(name=name,entries=[[conic.form(**row)]])
    parent=conic.model(["x"],[])
    child=conic.model(["x","a","b","z","t"],[block(v,{v:1}) for v in ("a","b","z","t")]+[
        block("first",{"x":1,"a":-1}),block("second",{"a":1,"b":-1}),
        dict(name="bad",entries=[[conic.form(-2,b=2,z=-2,t=2)]])],
        [conic.form(z=3,t=-3)],{allocation.BANK:{}})
    point={"x":F(0)}
    fiber,_=allocation.fixed_parent_fiber(parent,child,point)
    g=next(i for i,r in enumerate(fiber["blocks"]) if r["name"]=="bad")
    result=derive(parent,child,point,fiber,{("e",0):F(1),("g",g):F(1)})
    if result["row"]!=conic.form(-1,x=1) or result["zero_waves"]!=[1,1]:
        raise ValueError("Unpruning two original zero deductions or undoing exact row scaling failed")
    return dict(two_reverse_deductions_checked=True,nonunit_original_scalings=True)
