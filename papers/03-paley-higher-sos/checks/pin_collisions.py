"""Check equality partitions involving pins. The unrestricted domain includes all
field values. Check partial matching loss on every surviving equality pattern.
"""
from itertools import combinations,product,permutations
from functools import lru_cache
from math import prod
from random import Random
from collections import Counter
import networkx as nx

def solve(p,pins,cap):
    c=len(pins)
    chi=[0]+[1 if pow(i,p//2,p)==1 else -1 for i in range(1,p)]
    rng=Random(661049+p)
    new=[i for i in range(p) if i not in pins]
    info=Counter()
    def value(x,E):return prod(chi[x[a]-x[b]] for a,b in E)
    def nu(E):
        def with_pin(t):
            G=nx.Graph()
            G.add_edges_from((i,j) for i,j in E if i>=c or i==t)
            return len(nx.max_weight_matching(G,maxcardinality=True))
        return max(map(with_pin,range(c)))
    def patterns(n):
        def recurse(P,h):
            if len(P)==n:yield pins_index+P,h
            else:
                for a in range(h+c+1):yield from recurse(P+(a,),h+(a==c+h))
        pins_index=tuple(range(c))
        yield from recurse((),0)
    @lru_cache(None)
    def injective(n,E):
        m=nu(E)
        answer=sum(value(pins+X,E) for X in product(range(p),repeat=n))
        for P,h in patterns(n):
            if h==n:continue
            if any(P[a]==P[b] for a,b in E):continue
            links=set()
            for a,b in E:links.symmetric_difference_update({tuple(sorted((P[a],P[b])))})
            const=tuple(sorted((i,j) for i,j in links if j<c))
            F=tuple(sorted((i,j) for i,j in links if j>=c))
            b=nu(F)
            assert b>=m-2*(n-h),(E,P,F,m,b)
            info['quotients']+=1
            if min(P[c:])<c:
                info['to pins']+=1
                info['tight losses to pins']+=int(m-b==2*(n-h))
            answer-=value(pins,const)*injective(h,F)
        truth=sum(value(pins+X,E) for X in permutations(new,n))
        assert truth==answer,(E,answer,truth)
        info['exact sums']+=1
        return answer
    # Moving the middle free point to pin 0 erases two matched edges.
    injective(3,((0,c),(c,c+1),(c+1,c+2)))
    for n in range(1,cap+1):
        choices=[(a,b) for a,b in combinations(range(n+c),2) if b>=c]
        for _ in range(27):
            injective(n,tuple(e for e in choices if rng.getrandbits(1)))
    assert info['tight losses to pins']>0
    print('field',p,'pins',pins,dict(info))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    solve(5,(1,),5)
    solve(13,(2,4),4)
    print('PASS')
