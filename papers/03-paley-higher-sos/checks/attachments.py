"""Cancellation with several internal components and one terminal boundary.
Check the alternation directly with separating cuts. No poset is used here.
"""
from itertools import combinations
from random import Random
from collections import Counter
def bits(Q):
    while Q:
        a=Q&-Q
        yield a.bit_length()-1
        Q^=a

def masks(n,edges):
    G=[0]*n
    for i,j in edges:
        G[i]|=1<<j; G[j]|=1<<i
    return tuple(G)

def components(G,V):
    while V:
        Q=V&-V; C=0
        while Q:
            C|=Q
            Q=union(G,Q)&V&~C
        yield C;V^=C

def union(G,U):
    N=0
    for i in bits(U):N|=G[i]
    return N


def neighbours(n,E):
    G=[0]*n
    for i,j in E:G[i]|=1<<j;G[j]|=1<<i
    return G
def test(group,r,labels,fixed,toggles,stats):
    n=len(labels)
    V=(1<<n)-1
    A=(1<<r)-1;B=A<<r
    cuts=[sum(1<<i for i in C) for C in combinations(range(n),r-1)]
    G=neighbours(n,fixed)
    def reach(I,V):
        while True:
            J=I|union(G,I)&V
            if J==I:return J
            I=J
    def admissible():
        if reach(A|B,V)!=V:return 0
        for C in cuts:
            if not reach(A&~C,V^C)&B:return 0
        return 1
    stats['groups']+=1
    total=0;previous=0
    for t in range(1<<len(toggles)):
        gray=t^(t>>1)
        if t:
            k=(previous^gray).bit_length()-1
            i,j=toggles[k];G[i]^=1<<j;G[j]^=1<<i
        previous=gray
        total+=(-1)**gray.bit_count()*admissible()
    if not total:return
    stats['nonzero']+=1
    G=neighbours(n,fixed)
    unique=sum(1<<i for i in range(n) if labels.count(labels[i])==1)
    U=unique&~(A|B)
    def parity(Q):
        T=set()
        for i in bits(Q):T.symmetric_difference_update({labels[i]})
        return T
    clusters=list(components(G,U|(B&unique)))
    pieces=[C for C in clusters if not C&B and all(not parity(G[i]&~C) for i in bits(C))]
    if any(C.bit_count()>=2 for C in pieces):stats['cluster']+=1
    Blab={labels[i] for i in bits(B)}
    labels0=sorted(set(labels)-Blab)
    for d in range(1<<len(labels0)):
        exc={labels0[i] for i in bits(d)}
        terminals=[C for C in clusters if C&B and all(
            not (parity(G[i]&~C)-(Blab|exc if 1<<i&B else set())) for i in bits(C))]
        stats['terminal with internal']+=sum(bool(C&U) for C in terminals)
        stats['several terminals in same set']+=sum((C&B).bit_count()>1 for C in terminals)
        left=len(pieces)+len(terminals);right=n-len(set(labels))+len(exc)
        assert left<=right,(group,r,labels,fixed,toggles,pieces,terminals,exc,total)
        stats['exception tests']+=1
        stats['mixed tests']+=int(bool(pieces) and bool(terminals))
def run():
    rng=Random(77259)
    stats=Counter()
    for group,(r,labels) in enumerate([
        (1,[0,1,2,2,3,4]),(2,[0,1,2,3,4,4]),(2,[0,1,2,3,3,4]),
        (2,[0,1,0,3,4,4,5]),(2,[0,1,2,3,1,3,4,4,5]),
        (2,[0,1,2,3,4,4,5,5,6,7]),(3,[0,1,2,3,4,5,6,6,4]),
        (3,[0,1,2,3,4,5,6,6,7,7,8])]):
        n=len(labels)
        pairs=[(a,b) for a,b in combinations(range(n),2) if not (b<r or r<=a<b<2*r)]
        toggles=[e for e in pairs if labels[e[0]]==labels[e[1]]]
        edges=[e for e in pairs if e not in toggles]
        if group<3:trials=([e for i,e in enumerate(edges) if s>>i&1] for s in range(1<<len(edges)))
        else:trials=([e for e in edges if rng.random()<.32] for t in range(4000))
        for fixed in trials:test(group,r,labels,fixed,toggles,stats)
    # Two pairs with a shared internal bottleneck. At least one pair edge
    # is needed for two disjoint paths. A pendant chain makes a whole set.
    for l in range(1,8):
        labels=[0,1,2,3,4,4,5,5]+list(range(6,6+l))
        fixed=[(0,4),(1,6),(5,2),(7,3)]+[(v,8) for v in range(4,8)]+[(i,i+1) for i in range(8,7+l)]
        test(9,2,labels,fixed,[(4,5),(6,7)],stats)
    assert stats['cluster']>=6 and stats['mixed tests']
    assert stats['terminal with internal'] and stats['several terminals in same set']
    print(dict(stats))
    # All five singleton slots of the cluster below attach through a matching pair.
    rr=(0,1,2,2,3,4,5,6,7)
    fixed=[(0,2),(1,3),(2,4),(3,4)]+list(combinations(range(4,9),2))
    rec=Counter();test(10,1,rr,fixed,[(2,3)],rec)
    assert rec['nonzero']==0
    print('PASS')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    run()
