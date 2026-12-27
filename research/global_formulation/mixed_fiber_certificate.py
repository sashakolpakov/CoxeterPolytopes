"""Find exact Farkas cuts for omitted nonnegative scalar-LP occupations.

After fixing the retained coordinates, an oriented original row reads
b_i+B_i u >= 0. Minimize sum y_i b_i over y>=0 with sum y_i<=1 and
sum y_i B_i<=0. Equations can be oriented either way. The solver only
proposes multipliers. Each candidate is rationalized, repaired and summed
on the original rows. A bounded neighborhood or unsuccessful recovery
gives no decision on fiber feasibility.
"""
from dataclasses import dataclass
from fractions import Fraction as F
import time
from warnings import catch_warnings, filterwarnings

from . import conic

ZERO,ONE=F(0),F(1)


@dataclass(frozen=True,slots=True)
class Orientation:
    kind: str
    index: int
    sign: int
    scale: F
    cost: F
    width: int


def _original(model,kind,index):
    return model["equations"][index] if kind=="e" else model["blocks"][index]["entries"][0][0]


def _bump(weights,key,amount):
    value=weights.get(key,ZERO)+amount
    if value:
        weights[key]=value
    else:
        weights.pop(key,None)


def _sum(model,weights):
    result={}
    for (kind,index),a in weights.items():
        if kind not in ("e","g") or type(index) is not int:
            raise ValueError("Unrecognized original row")
        count=len(model["equations"] if kind=="e" else model["blocks"])
        if not 0<=index<count or (kind=="g" and a<0):
            raise ValueError("Invalid original row multiplier")
        for v,c in _original(model,kind,index).items():
            _bump(result,v,a*c)
    return result


def _point(model,raw):
    if any(isinstance(v,float) for v in raw.values()) or not raw.keys()<=set(model["variables"]):
        raise ValueError("Supply exact values for registered coordinates only")
    return {k:F(v) for k,v in raw.items()}


def verify(model,partial_point,proof):
    """Return the exactly reconstructed retained row and its signed slack."""
    weights={}
    for kind,index,a in proof:
        key=kind,index
        if key in weights or isinstance(a,float) or not F(a):
            raise ValueError("Duplicate, zero or inexact original multiplier")
        weights[key]=F(a)
    point=_point(model,partial_point)
    row=_sum(model,weights)
    if set(row)-{""}-point.keys():
        raise ValueError("The original combination retains an omitted coordinate")
    return row,conic.value(row,point)


def _inventory(model,point,missing):
    atoms,upper,rows={},{},[]
    for kind,bank in (("g",model["blocks"]),("e",model["equations"])):
        for i,item in enumerate(bank):
            if kind=="g" and (len(item["entries"])!=1 or len(item["entries"][0])!=1):
                raise ValueError("Fiber pricing requires a registered scalar LP")
            row=item if kind=="e" else item["entries"][0][0]
            unknown=[(v,c) for v,c in row.items() if v in missing and c]
            if not unknown:
                continue
            if kind=="g" and len(row)==1 and unknown[0][1]>0:
                v,c=unknown[0]
                atoms.setdefault(v,(i,c))
                continue
            b=row.get("",ZERO)+sum((c*point[v] for v,c in row.items()
                                    if v and v in point and point[v]),ZERO)
            scale=max(abs(c) for _,c in unknown)
            for sign in ((1,-1) if kind=="e" else (1,)):
                rows.append(Orientation(kind,i,sign,scale,sign*b/scale,len(unknown)))
                if len(unknown)==1 and sign*unknown[0][1]<0:
                    v,c=unknown[0]
                    value=b/(-c)
                    if v not in upper or value<upper[v][0]:
                        upper[v]=(value,kind,i,-ONE/c)
    if missing!=atoms.keys():
        raise ValueError("Every omitted column requires a registered positive singleton")
    return atoms,upper,rows


def _repair(model,weights,atoms,upper,point):
    repaired=dict(weights)
    for v,c in _sum(model,repaired).items():
        if v not in atoms:
            continue
        if c<0:
            index,u=atoms[v]
            _bump(repaired,("g",index),-c/u)
        elif v in upper:
            _,kind,i,s=upper[v]
            _bump(repaired,(kind,i),c*s)
        else:
            return None
    proof=[(k,j,a) for (k,j),a in sorted(repaired.items())]
    row,slack=verify(model,point,proof)
    if slack<0:
        return dict(row=row,source_slack=slack,proof=proof)
    return None


def _select(model,rows,missing,unpriced,max_rows,max_nonzeros):
    """Trace positive demands to native rows containing negative supply."""
    selected,used,wanted=[],set(),set()
    count=0
    def add(j):
        nonlocal count
        item=rows[j]
        if j in used or len(selected)>=max_rows or count+item.width+1>max_nonzeros:
            return
        used.add(j)
        selected.append(j)
        count+=item.width+1
        wanted.update(v for v,c in _original(model,item.kind,item.index).items()
                      if v in missing and v not in unpriced and item.sign*c>0)
    if len(rows)<=max_rows and sum(r.width+1 for r in rows)<=max_nonzeros:
        return list(range(len(rows)))
    seeds=sorted((j for j,r in enumerate(rows) if r.cost<0),key=lambda j:(rows[j].cost,rows[j].width,j))
    for j in seeds:
        if len(selected)>=max(1,max_rows//4) or count>=max_nonzeros//3:
            break
        add(j)
    reached=set()
    for _ in range(8):
        active=wanted-reached
        if not active or len(selected)>=max_rows or count>=max_nonzeros:
            break
        reached.update(active)
        neighbors=[]
        for j,r in enumerate(rows):
            if j not in used and any(v in active and r.sign*c<0 for v,c in _original(model,r.kind,r.index).items()):
                neighbors.append(j)
        neighbors.sort(key=lambda j:(rows[j].cost>0,rows[j].width,rows[j].cost,j))
        for j in neighbors:
            add(j)
            if len(selected)>=max_rows or count>=max_nonzeros:
                break
    for j in seeds:
        if len(selected)>=max_rows or count>=max_nonzeros:
            break
        add(j)
    return selected


def _solve(model,rows,selected,missing,unpriced,seconds):
    from array import array
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import csc_matrix
    indices,ptr,values=array("i"),array("i",[0]),array("d")
    cols={}
    # Constraint zero normalizes weights. An occupation with a proved zero
    # upper at this point can be removed from the numerical constraints:
    # residuals of either sign have zero-cost original-row corrections.
    objective=[]
    for j in selected:
        r=rows[j]
        indices.append(0)
        values.append(1)
        for v,c in _original(model,r.kind,r.index).items():
            if v in missing and v not in unpriced and c:
                indices.append(cols.setdefault(v,len(cols)+1))
                values.append(float(r.sign*c/r.scale))
        ptr.append(len(indices))
        objective.append(float(r.cost))
    size=len(cols)+1
    matrix=csc_matrix((np.asarray(values),np.asarray(indices),np.asarray(ptr)),shape=(size,len(selected)))
    rhs=np.zeros(size)
    rhs[0]=1
    negative=max((-c for c in objective if c<0),default=0.)
    factor=min(1.e12,1/negative) if 0<negative<1 else 1.
    if not np.isfinite(objective).all() or not np.isfinite(matrix.data).all():
        return None,dict(error="nonfinite floating proposal data")
    with catch_warnings():
        filterwarnings("ignore",message="Unrecognized options detected.*",category=Warning)
        solution=linprog(np.array(objective)*factor,A_ub=matrix,b_ub=rhs,
                         bounds=(0,None),method="highs-ds",options={"threads":1,"time_limit":seconds})
    info=dict(numerical_status=int(solution.status),numerical_message=solution.message,
              priced_columns=len(cols),matrix_nonzeros=matrix.nnz,objective_scale=factor)
    if solution.x is None:
        return None,info
    info["proposed_objective"]=float(np.dot(solution.x,objective))
    return solution.x,info


def separate(model,partial_point,*,seconds=45,max_rows=30000,max_nonzeros=750000):
    """Return one violated original-coordinate cut, or an inconclusive status.

    Missing keys in partial_point designate omitted occupations. Supply an
    explicit zero for every known zero coordinate. The seconds parameter
    bounds the single-threaded numerical proposal.
    """
    if seconds<=0 or seconds>600 or max_rows<1 or max_nonzeros<2:
        raise ValueError("Invalid sparse fiber pricing limits")
    started=time.monotonic()
    point=_point(model,partial_point)
    missing=set(model["variables"])-point.keys()
    if not missing:
        raise ValueError("No omitted fiber coordinates")
    atoms,upper,rows=_inventory(model,point,missing)
    diag=dict(omitted_columns=len(atoms),original_orientations=len(rows),
              single_omitted_upper_bounds=len(upper),max_rows=max_rows,max_nonzeros=max_nonzeros)
    def report(candidate):
        diag["elapsed_seconds"]=time.monotonic()-started
        if candidate is None:
            return dict(status="NO_VERIFIED_FIBER_SEPARATION",row=None,proof=None,diagnostics=diag)
        return dict(status="EXACT_ORIGINAL_ROW_FIBER_SEPARATION",**candidate,diagnostics=diag)
    for v,(value,kind,i,scale) in upper.items():
        if value<0:
            cut=_repair(model,{(kind,i):scale},atoms,upper,point)
            if cut is None:
                raise ValueError("A negative native upper missed its singleton separation")
            diag["method"]="negative_original_occupation_upper"
            return report(cut)
    unpriced={v for v,bound in upper.items() if not bound[0]}
    diag["exact_zero_at_source"]=len(unpriced)
    if not any(r.cost<0 for r in rows):
        diag["method"]="no_negative_oriented_row_at_zero"
        return report(None)
    selected=_select(model,rows,missing,unpriced,max_rows,max_nonzeros)
    diag.update(selected_orientations=len(selected),all_touching_rows_selected=len(selected)==len(rows))
    if not selected:
        return report(None)
    proposed,info=_solve(model,rows,selected,missing,unpriced,seconds)
    diag.update(info)
    if proposed is None or not any(x>0 for x in proposed):
        return report(None)
    peak=max(proposed)
    support=[(rows[j],float(w)/peak) for j,w in zip(selected,proposed,strict=True) if w>0]
    diag["proposed_support"]=len(support)
    for denominator in (64,4096,10**6,10**9):
        weights={}
        for r,w in support:
            alpha=F(w).limit_denominator(denominator)*r.sign/r.scale
            if alpha:
                _bump(weights,(r.kind,r.index),alpha)
        cut=_repair(model,weights,atoms,upper,point)
        if cut is not None:
            diag.update(method="rationalized_normalized_fiber_dual",denominator_limit=denominator)
            return report(cut)
    return report(None)


def local_checks():
    # Every nonsingleton contains at least two omitted occupations. Each
    # signed equation admits completions by itself, but together they give
    # 3x-1=0. No one-coordinate upper-bound pricing rule proves this row.
    rows=[dict(name="nonnegative_"+v,entries=[[{v:F(j+2)}]]) for j,v in enumerate(("u","v","w"))]
    eq=[conic.form(-1,x=1,u=1,v=-1),conic.form(x=1,v=1,w=-1),conic.form(x=1,w=1,u=-1)]
    model=conic.model(["x","u","v","w"],rows,eq)
    rejected=separate(model,{"x":ZERO},seconds=3)
    if rejected["status"]!="EXACT_ORIGINAL_ROW_FIBER_SEPARATION":
        raise ValueError("Coupled equality fixture did not separate")
    flat,slack=verify(model,{"x":ZERO},rejected["proof"])
    if (slack>=0 or flat.get("x")!=-3*slack
            or rejected["diagnostics"]["single_omitted_upper_bounds"]):
        raise ValueError("Coupled certificate differs from original equality sum")
    if separate(model,{"x":F(1,3)},seconds=3)["status"]!="NO_VERIFIED_FIBER_SEPARATION":
        raise ValueError("Feasible endpoint fiber was incorrectly separated")
    # A positive u residual uses a signed equality. A negative v residual
    # uses the original nonunit singleton 3v >= 0.
    extended=conic.model(model["variables"],[*rows,dict(name="repair",entries=[
        [conic.form(-1,x=1,u=2,v=-3)]])], [*eq,conic.form(x=-1,u=5)])
    p={"x":ZERO}
    atoms,upper,_=_inventory(extended,p,{"u","v","w"})
    cut=_repair(extended,{("g",3):ONE},atoms,upper,p)
    if cut is None or ("e",3,-F(2,5)) not in cut["proof"] or ("g",1,ONE) not in cut["proof"]:
        raise ValueError("Single-omitted rational repair fixture failed")
    return dict(coupled_equalities=3,original_inequality_replayed=True,feasible_control=True,
                positive_and_negative_residual_repairs=True)
