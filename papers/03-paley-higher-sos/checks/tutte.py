"""Integer bookkeeping in units of quarter powers on the full graph atlas.
Every subset used as a cutting set is tested, not just a preferred barrier.
"""
from itertools import combinations
from functools import lru_cache
from collections import Counter
import networkx as nx
from attachments import bits,masks,components,union

def subsets(V):
    i=V
    while i:
        yield i
        i=(i-1)&V

def check(G,stats):
    n=len(G);V=(1<<n)-1
    @lru_cache(None)
    def matching(W):
        if not W:return 0
        x=next(bits(W));U=W^(1<<x)
        return max([matching(U)]+[1+matching(U^(1<<i)) for i in bits(U&G[x])])
    @lru_cache(None)
    def odd(W):
        return sum(C.bit_count()%2 for C in components(G,W))
    @lru_cache(None)
    def bonus(W,F):
        return sum(C.bit_count()+((1 if C&F else -1) if C.bit_count()%2 else 0) for C in components(G,W))
    def verify(W):
        if 2*matching(W)==W.bit_count():return None
        A=max([0]+list(subsets(W)),key=lambda S:odd(W^S)-S.bit_count())
        assert odd(W^A)>=A.bit_count()+2
        return A
    for F in range(1<<n):
        cost=bonus(V,F)
        stats['graphs and masks']+=1
        for X in subsets(V):
            t=X.bit_count()
            residual=bonus(V^X,(F|union(G,X))&(V^X))
            assert residual+2*t>=cost
            stats['partial matching side checks']+=1
    if len(list(components(G,V)))!=1:return
    if n%2==0:
        B=verify(V)
        if B is None:stats['even perfect']+=1
        else:
            assert B and n-B.bit_count()+odd(V^B)>=n
            stats['even cuts']+=1
    else:
        for i in range(n):
            u=1<<i
            assert n-1+odd(V^u)>=n-1
            B=verify(V^u)
            if B is None:stats['odd pinned perfect']+=1
            else:
                S=B|u
                assert n-S.bit_count()+odd(V^S)>=n+1
                stats['odd pinned cuts']+=1
    # Removing all original positions involved in a collision.
    for X in subsets(V):
        assert matching(V^X)>=matching(V)-X.bit_count()
        stats['collision checks']+=1
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    stats=Counter()
    for g in nx.graph_atlas_g():
        if len(g):check(masks(len(g),g.edges()),stats)
    print(dict(stats))
    print('PASS')
