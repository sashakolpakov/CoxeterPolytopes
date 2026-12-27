"""Check connected price inequalities with two new walls on a Coxeter face."""
from hashlib import sha256
from pathlib import Path
from fractions import Fraction as Q
from itertools import combinations
import os
import gc

from check_compact_face_exit import (files as base, common, write_trace, domain,
    accelerator, light, Prefix, ContractedFaces, Strip, clear, SplitFace, Exit, Nested)
from compact_active_set import active, regression as active_regression
from compact_prefix_energy import restrict
from compact_joint_faces import JointHeavy, JointSimple, regression


from compact_wall_pairs import mask_range


def spin_order(state,i,j):
    # First compare the sets of touched nodes relative to the marked arm.
    # The remaining indices do not move under the spin exchange.
    return tuple(sorted(-2 if a==i else -1 if a==j else a for a,m in state.sig))


class Ordered(ContractedFaces):
    def __init__(self,D,split,steps,pools=None):
        super().__init__(D,split,steps,pools)
        if D.kind[0]!='D':
            return
        order = getattr(D,'order',list(range(D.r)))
        i,j = sorted((order.index(1),order.index(2)))
        if j>=D.r:
            return
        assert len(D.tree[i])==len(D.tree[j])==1 and D.tree[i]==D.tree[j]
        for k,u in enumerate(self.states[i]):
            a = spin_order(u,i,j)
            for l in mask_range(self.links[i][j][k]):
                v = self.states[j][l]
                b = spin_order(v,j,i)
                if a>b or (a==b and u.s*v.z>v.t*u.Z):
                    self.links[i][j][k] ^= 1<<l
                    self.links[j][i][l] ^= 1<<k
        # Equal support and equal height is retained in both orientations.

    def proof(self,A,budget=50000,refiner=None):
        if A is None:
            return True
        D = self.D
        key = D.window
        if key:
            i = D.r-1 if D.kind[0]=='D' else 0
            assert not hasattr(D,'order') and D.r==D.n and D.kind[0] in 'BD'
            l,h = key
            # t_i^2=s^2/D_i. The endpoints include all limits.
            B = list(A)
            B[i] = sum(1<<k for k in mask_range(A[i])
                         if self.states[i][k].wall.h.u>=l*D.d[i].l
                         and self.states[i][k].wall.h.l<=h*D.d[i].u)
            A = self.prune(tuple(B))
            D.emit('window',i,str(l),str(h),self.progress(A),force=True)
        return True if A is None else super().proof(A,budget,refiner)


def files():
    names = (Path(__file__).name,'compact_joint_faces.py','compact_prefix_energy.py','compact_active_set.py','compact_active_set.c')
    proof = 'research/global_formulation/compact_marked_wall.md'
    return {**base(),proof:sha256(Path(proof).read_bytes()).hexdigest(),
            **{k:sha256(Path(__file__).with_name(k).read_bytes()).hexdigest() for k in names}}


def run(D,args,emit):
    D.angle = D.shrink = D.chords = D.branch_contract = True
    D.emit = emit
    D.limit_pairs,D.linkpasses,D.bisections = args.limit_pairs,args.links,args.bisect
    D.strips,D.maxextra,D.degree = args.strips,args.maxextra,args.simple_sets
    D.interactions += tuple(t for t in combinations(D.old,2) if t not in D.bonds)
    D.estimate = active(D) if args.active else accelerator(D)
    if D.kind[0]=='A':
        D = light(D,True)
    if isinstance(D,SplitFace):
        D.estimate = D.additional(D.estimate)
    if args.project:
        D.estimate = restrict(D,D.estimate)
    D.contact = Strip(D)
    p = args.prefix
    assert not p or 2<=p<=D.r
    small = Prefix(D,p) if p and p<D.r else D
    D.window = args.window
    if args.window:
        l,h = args.window
        assert args.ordered and not args.prefix and 0<=l<h<=1
    cls = Ordered if args.ordered else ContractedFaces
    F = cls(small,args.split,args.steps)
    D.line_axes,D.axis_errors = small.line_axes,small.axis_errors
    emit('prices',F.progress(F.full),force=True)
    cls = JointSimple if D.degree else JointHeavy
    R = cls(D,max(80,args.steps),args.depth,args.limit_label,args.extras)
    b,A = F.passes(args.pairs,args.deep,args.show)
    emit('links',F.progress(A),float(b),force=True)
    ok = F.proof(A,args.cover,R)
    if args.project:
        print('prefix comparisons',D.kind,D.pre_hits,flush=True)
    print('two new walls',D.kind,R.heavy_rows,flush=True)
    emit('summary',ok,R.heavy_rows,D.contact.stats,force=True)
    clear(D)
    Exit.subsets.cache_clear()
    Nested.groups_for.cache_clear()
    for K in (D,R,F,D.contact):
        for key in dir(type(K)):
            f = getattr(type(K),key)
            if hasattr(f,'cache_clear'):
                f.cache_clear()
    return ok


def main():
    if not __debug__ or not os.environ.get('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use the watchdog and assertions')
    p = common()
    p.add_argument('--prefix',type=int,default=0)
    p.add_argument('--k',type=int)
    p.add_argument('--slope',type=Q)
    p.add_argument('--portion',type=Q)
    p.add_argument('--part',choices=('whole','left','right'),default='whole')
    p.add_argument('--slabs',type=int,default=6)
    p.add_argument('--strips',type=int,default=2)
    p.add_argument('--project',action='store_true')
    p.add_argument('--active',action='store_true')
    p.add_argument('--marked',action='store_true')
    p.add_argument('--simple-sets',type=int,choices=(0,2,3,4),default=0)
    p.add_argument('--maxextra',type=int,choices=(1,2),default=2)
    p.add_argument('--deep-floor',type=Q,default=Q('.85'))
    p.add_argument('--ordered',action='store_true')
    p.add_argument('--window',type=Q,nargs=2)
    args = p.parse_args()
    args.dimension,args.slabs_only = None,False
    assert args.deep_floor in (Q('.85'),Q('.9'))
    assert args.deep_floor==Q('.85') or all(int(t[1:])>=11 for t in args.types)
    before = files()
    print('bindings',before,flush=True)
    regression()
    if args.active:
        active_regression()
    emit = write_trace(args.trace)
    for name in args.types:
        D = domain(name,args.part,args)
        assert D.r==D.n and 9<=D.n<=14
        emit('start',name,D.n,args.part,str(D.E),args.prefix,force=True)
        ok = run(D,args,emit)
        print('joint face',name,D.n,D.E,args.part,args.prefix,ok,flush=True)
        if not ok:
            raise ArithmeticError('Unresolved joint projection',name)
        del D
        gc.collect()
    assert files()==before


if __name__=='__main__':
    main()
