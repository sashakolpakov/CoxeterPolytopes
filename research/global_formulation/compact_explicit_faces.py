"""Fast proposals for sparse affine implications and independent replay of each one.

This module only proves additional source equations. No equation or cone is
deleted, and no preparation status is issued. The registered model with those
equations still requires the standard exact reductions and solver gate.
"""
from collections import defaultdict
from fractions import Fraction as Q
from . import conic,cone_reduction as cr

Z=Q(0)
O=Q(1)


def proposal(source,prior):
    changed={v:s for v,s in prior.items() if len(s)!=1 or s.get(v)!=O}
    # A name not in changed is the identity, including the constant.
    def sub(row):
        if not any(v in changed for v in row):
            return row
        out={}
        for v,c in row.items():
            q=changed.get(v)
            if q is None:
                if v in out:
                    out[v]+=c
                    if not out[v]:
                        del out[v]
                else:
                    out[v]=c
            else:
                for w,b in q.items():
                    d=c*b
                    if w not in out:
                        out[w]=d
                    else:
                        out[w]+=d
                        if not out[w]:
                            del out[w]
        return out
    rows=[]
    units={}
    faces=[]
    for a,block in enumerate(source["blocks"]):
        for i,line in enumerate(block["entries"]):
            q=sub(line[i])
            if not q:
                if len(line)>1 and any(sub(b) for b in line):
                    faces.append(dict(kind="PSD_zero_diagonal",block=a,index=i))
                continue
            ref=(a,i)
            if len(q)==1:
                v,c=next(iter(q.items()))
                if v:
                    units[v,c>0]=ref,c
                elif c<0:
                    raise ValueError("Possible contradiction requires original gate")
            rows.append((ref,q))
    # Units and complete combinations with units.
    for (v,sign),(ref,c) in units.items():
        if sign and (v,False) in units:
            other,b=units[v,False]
            faces.append(dict(kind="positive_zero_sum",combination=[(ref,-b),(other,c)]))
    signs=defaultdict(list)
    for ref,q in rows:
        if len(q)==1:
            continue
        if "" not in q:
            combo=[(ref,O)]
            for v,c in q.items():
                u=units.get((v,c<0))
                if not u:
                    break
                other,b=u
                combo.append((other,-c/b))
            else:
                faces.append(dict(kind="positive_zero_sum",combination=combo))
        # Opposite rows must have identical supports and opposite sign patterns.
        # The sorted names select proposals only. Every retained identity is replayed.
        key=tuple(sorted(q))
        sign=q[key[0]]>0
        slot=signs[key]
        if not slot:
            slot.extend(([],[]))
        slot[int(sign)].append((ref,q))
    for names,(neg,pos) in signs.items():
        if not neg or not pos:
            continue
        den=names[0]
        def ratio(q):
            c=q[den]
            return tuple(q[v]/c for v in names[1:])
        first={}
        for ref,q in neg:
            first.setdefault(ratio(q),(ref,q[den]))
        for ref,q in pos:
            other=first.pop(ratio(q),None)
            if other:
                a,c=other
                faces.append(dict(kind="positive_zero_sum",combination=[(ref,-c),(a,q[den])]))
    return faces


def discover(source,max_rounds=12):
    """Only propose rows. Replay is required even after local checks pass."""
    rounds=[]
    equations=list(source["equations"])
    sub,history=cr.linear_elimination(source["variables"],equations)
    for i in range(max_rounds):
        faces=proposal(source,sub)
        allowed=cr.verify_source_faces(source,faces,sub)
        added=[r for r in allowed.values() if cr.substitute(r,sub)]
        if not added:
            break
        rank=len(history)
        rounds.append(dict(faces=faces,inferred_equations=added))
        equations.extend(added)
        sub,history=cr.linear_elimination(source["variables"],equations)
        assert len(history)>rank
        print("Implied source rows",i+1,len(faces),len(added),"rank",len(history),flush=True)
    return rounds


def replay(source,rounds):
    """Use the unchanged scalar-circuit, PSD and exact row-space verifiers."""
    extra=[]
    for item in rounds:
        if set(item)!={"faces","inferred_equations"}:
            raise ValueError("Unrecognized proof fields")
        sub,_=cr.linear_elimination(source["variables"],source["equations"]+extra)
        valid=cr.verify_source_faces(source,item["faces"],sub)
        for q in item["inferred_equations"]:
            if conic.canonical(q) not in valid or not cr.substitute(q,sub):
                raise ValueError("Unproved or empty source equation")
            extra.append(q)
    return extra


def decode(obj):
    def form(row):
        return {s:Q(v) for s,v in row.items()}
    for item in obj:
        item["inferred_equations"]=[form(row) for row in item["inferred_equations"]]
        for proof in item["faces"]:
            if proof["kind"]=="positive_zero_sum":
                proof["combination"]=[(ref,Q(c)) for ref,c in proof["combination"]]
    return obj
