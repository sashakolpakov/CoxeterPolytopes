"""Intersect conditional projections on every frame. Optionally lift the edge measure."""
from . import compact_edge_measure as edge
from . import compact_wall_pair_heights as pairs
from . import compact_wall_transport as previous
from .compact_wall_flow import components
from .compact_distances import Model, Row, O, Z
from .compact_wall_transport import retain
from fractions import Fraction as Q

DESCRIPTION="research/global_formulation/compact_wall_consensus.md"


def build(parent,n,psd,records,reference,mode=None):
    p=retain(parent,n)
    before=(len(p.B),len(p.eq),len(p.V))
    oldblocks={c["name"]:c["entries"] for c in p.B}
    oldeq=dict(zip(p.labels,p.eq,strict=True))
    stats={}
    for name,(old,new) in sorted(records.items()):
        x,y=len(p.B),len(p.eq)
        stats[name]=previous.condition(p,name,old,new,psd)
        blocks=p.B[x:]
        labels=p.labels[y:]
        equations=p.eq[y:]
        del p.B[x:],p.labels[y:],p.eq[y:]
        for block in blocks:
            if block["entries"]!=oldblocks.get(block["name"]):
                p.psd("consensus_"+block["name"],block["entries"])
        for tag,v in zip(labels,equations,strict=True):
            if v!=oldeq.get(tag):
                p.zero("consensus_"+tag,v)
    changes=dict(before=before,frames=stats,mode=mode,
                 changed_rows=len(p.B)-before[0],changed_equalities=len(p.eq)-before[1])
    changes['wall_pairs']=pairs.add(p,records,reference)
    point=dict(reference)
    if mode is not None:
        first={k:a for k,(a,b) in records.items()}
        second={k:b for k,(a,b) in records.items()}
        groups,counts,control=edge.compile_events(second,n,mode)
        assert not control
        assert sum(counts.values())==sum(b["observations"]["count"] for b in second.values())
        extra,prices=edge.attach(p,first,groups,psd,reference)
        assert len(extra)+len(reference)==len(p.V)
        point.update(extra)
        changes.update(endpoint_reach=prices,observations=sum(counts.values()),packets=len(groups))
    P=p.export(parent["metadata"]["uniform_strengthening_level"]+1)
    P["metadata"]["actual_polytope_lift"]=DESCRIPTION
    changes.update(after=(len(p.B),len(p.eq),len(p.V)))
    return P,point,changes
