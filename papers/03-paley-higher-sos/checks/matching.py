"""Compute the mod-two Aomoto differential in the actual graph subalgebra.
No assumption about deletion of zero-weight edges in a cohomology group.
Set an arbitrary point first in the order if it is pinned.
"""
import networkx as nx
from itertools import combinations
from collections import Counter
from functools import lru_cache
from random import Random

def add(piv,v):
    while v:
        i=v.bit_length()
        if i not in piv:
            piv[i]=v
            return
        v^=piv[i]

def run():
    stats=Counter()
    rng=Random(271203)
    atlas=nx.graph_atlas_g()
    def family(n,c):
        E=list(combinations(range(n),2))
        if not c and n<=7:
            for G in atlas:
                if len(G)==n:yield sorted(tuple(sorted(t)) for t in G.edges())
        elif n==8 and not c:
            yield E
            for l in [4,5,6]:
                yield [(i,j) for i,j in E if (j-i)%l]
            for t in range(24):
                yield [(i,j) for i,j in E if i//2==j//2 or rng.random()<.35+.4*(t%3)/2]
        else:
            for t in range(90):
                yield [(i,j) for i,j in E if j>=c and rng.random() < .19+.1*(t%7)]
    def sweep(n,c):
        # Number free = n-c. All pins are ordered first.
        @lru_cache(None)
        def red(T):
            if len(set(T))!=len(T):return 0
            for a,b in combinations(T,2):
                if a[1]==b[1]:
                    if b[0]<c:return 0
                    e=a[0],b[0]
                    return red(tuple(sorted([e]+[i for i in T if i!=a])))^red(tuple(sorted([e]+[i for i in T if i!=b])))
            q=idx.setdefault(len(T),{})
            return 1<<q.setdefault(T,len(q))
        idx={}
        for E in family(n,c):
            stats['pinned graphs' if c else 'atlas' if n<=7 else 'eight vertices']+=1
            def nu(t):
                g=nx.Graph()
                g.add_edges_from((a,b) for a,b in E if a>=c or a==t)
                return len(nx.max_weight_matching(g,maxcardinality=True))
            m=max(nu(t) for t in range(max(1,c)))
            prev=0
            for j in range(m):
                src={};image={}
                for T in combinations(E,j):
                    w=red(T)
                    if not w:continue
                    add(src,w)
                    z=0
                    for e in E:z^=red(tuple(sorted(T+(e,))))
                    add(image,z)
                assert prev+len(image)==len(src),(n,c,E,m,j,len(src),len(image),prev)
                stats['complete degree tests']+=1
                stats['tested dimensions']+=len(src)
                prev=len(image)
        red.cache_clear()
    for n in range(1,9):sweep(n,0)
    for n in range(4,8):
        for c in (1,2,3):sweep(n,c)
    print(dict(stats))
    # A negative control. Full 4-point algebra with C4 weights has a degree-one class.
    E=list(combinations(range(4),2))
    W={(0,1),(1,2),(2,3),(0,3)}
    def dim_one(edges):
        idx={};piv={}
        def term(a,b):return 1<<idx.setdefault(tuple(sorted([a,b])),len(idx))
        for a in edges:
            x=0
            for b in W:
                if a==b:continue
                if a[1]==b[1]:
                    r=tuple(sorted((a[0],b[0])))
                    x^=term(r,a)^term(r,b)
                else:x^=term(a,b)
            add(piv,x)
        return len(edges)-len(piv)-1
    print('cycle C4 H1, actual vs enlarged',dim_one(W),dim_one(E))
    assert [dim_one(W),dim_one(E)]==[0,1]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    run()
    print('PASS')
