"""Exact extension sums, branching, and labelled Gram checks on Paley common neighbourhoods."""
from itertools import combinations
from math import comb,isqrt,factorial
from functools import lru_cache
from collections import defaultdict,Counter
from fractions import Fraction
from sympy import Matrix
import sys

def geometry(p):
    assert p%4==1 and all(p%d for d in range(2,isqrt(p)+1))
    squares={j*j%p for j in range(1,p)}
    nbs=[sum(1<<((i+j)%p) for j in squares) for i in range(p)]
    def vertices(V):
        while V:
            a=V&-V
            V^=a
            yield a.bit_length()-1
    def common(T):
        V=(1<<p)-1
        for i in T:V&=nbs[i]
        return V
    def reps(s):
        def visit(T,V):
            if len(T)==s:
                yield T
            else:
                while V.bit_count()>=s-len(T):
                    j=V&-V
                    V^=j
                    v=j.bit_length()-1
                    yield from visit(T+(v,),V&nbs[v])
        assert s>=2
        def canonical(T):
            return min(tuple(sorted((x-a)*pow(b-a,-1,p)%p for x in T)) for a in T for b in T if a!=b)
        for T in visit((0,1),nbs[0]&nbs[1]):
            if canonical(T)==T: yield T
    @lru_cache(None)
    def jet(V):
        if not V:return (1,)
        h=[1]
        for i in vertices(V):
            v=V & nbs[i] & ~((1<<(i+1))-1)
            t=jet(v)
            if len(h)<=len(t):h.extend([0]*(len(t)+1-len(h)))
            for j,b in enumerate(t):h[j+1]+=b
        return tuple(h)
    def observe(U):
        V=common(U)
        h=jet(V)
        rows=[jet(V&nbs[i]) for i in vertices(V)]
        for t in range(1,len(h)):
            assert sum(row[t-1] for row in rows if len(row)>=t)==t*h[t]
        split=tuple(sorted((V&nbs[i]).bit_count() for i in vertices(V)))
        return h,split
    return reps,observe,jet,common,vertices,nbs

def run(p):
    reps,observe,jet,common,vertices,nbs=geometry(p)
    print('p',p,flush=True)
    omega=len(jet(common((0,1))))+1
    print('maximum clique',omega)
    for k in range(2,omega+1):
        records=defaultdict(list)
        for U in reps(k):
            h,split=observe(U)
            records[h].append((U,split))
        cols=omega-k+1
        M=Matrix([x+(0,)*(cols-len(x)) for x in records])
        rank=M.to_DM().rank()
        assert max(map(len,records))==cols
        print('size',k,'orbits',sum(map(len,records.values())),'jets',len(records),'rank',rank,'/',cols)
        best=None
        for h,L in records.items():
            for (X,a),(Y,b) in combinations(L,2):
                u=sum(i*i for i in a);v=sum(i*i for i in b)
                if u!=v and (best is None or abs(u-v)>best[0]):best=(abs(u-v),h,X,a,u,Y,b,v)
        if best:
            _,h,X,a,u,Y,b,v=best
            print('  shared',h,'different second moments',X,a,u,Y,b,v)
    if p<=61:
        for k in range(1,omega):
            U=[s for s in combinations(range(p),k) if all((nbs[i]>>j)&1 for i,j in combinations(s,2))]
            A=Matrix([[int(common(u)>>x&1) for x in range(p)] for u in U])
            G=A.T*A
            assert G.to_DM().rank()==p
            assert all(G[i,j]==G[0,0] if i==j else G[i,j]==G[0,1 if (nbs[i]>>j)&1 else next(l for l in range(1,p) if not (nbs[0]>>l)&1)] for i in range(p) for j in range(p))
            print('  labelled',k,'rows',len(U),'columns',p,'full rank')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    for p in map(int,sys.argv[1:] or [13,29,37,101,181,233,241]):run(p)
