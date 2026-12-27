"""Fourth-moment identities for orthogonal wall components in either endpoint frame."""
from itertools import combinations, combinations_with_replacement

from .compact_diameter_pair import TYPES,metric


def components(mask, adjacency):
    parts=[]
    unseen=mask
    while unseen:
        pending=unseen & -unseen
        part=0
        while pending:
            vertex=pending & -pending
            pending-=vertex
            if not unseen & vertex: continue
            unseen-=vertex
            part+=vertex
            pending|=adjacency[vertex.bit_length()-1]&unseen
        parts.append(part)
    assert sum(parts)==mask
    return parts


def relations(gram):
    n=len(gram)
    adj=[sum(1<<j for j in range(n) if i!=j and gram[i][j]!=0) for i in range(n)]
    for mask in range(1,1<<n):
        parts=components(mask,adj)
        if len(parts)<3: continue
        yield mask, {mask:1,**{i:len(parts)-2 for i in parts},
                     **{i|j:-1 for i,j in combinations(parts,2)}}


def build(available):
    equations={}
    counts={}
    for types in combinations_with_replacement(TYPES,2):
        tag="_".join(types).replace(":","_")
        for side,typ in enumerate(types):
            if side==1 and types[0]==types[1]: continue
            family="face_component_squares_"+tag+f"_s{side}_"
            count=0
            for mask,weights in relations(metric(typ)):
                row={}
                for index,c in weights.items():
                    z=f"z{side}_{index}"
                    row[f"tubemark_{tag}_m_{z}_{z}"]=c
                assert row.keys()<=available
                equations[family+str(mask)]=row
                count+=1
            assert count>0
            counts[family]=count
    assert len(counts)==4 and sum(counts.values())==len(equations)
    return equations,counts
