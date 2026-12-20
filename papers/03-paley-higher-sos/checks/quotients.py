"""Brute-force finite checks of the two different collision identities."""
from itertools import combinations,permutations,product
from functools import lru_cache
from random import Random
from math import prod
from collections import Counter

def partitions(n):
    def generate(t,h):
        if len(t)==n:
            yield tuple(t)
        else:
            for j in range(h+1):yield from generate(t+[j],max(h,j+1))
    yield from generate([],0)

def check(p,c,K,samples):
    chi=[0]+[1 if pow(i,p//2,p)==1 else -1 for i in range(1,p)]
    C=tuple(range(c))
    S=range(c,p)
    rng=Random(22919+p)
    def value(Y,E):
        return prod(chi[Y[i]-Y[j]] for i,j in E)
    data=Counter()
    @lru_cache(None)
    def quotient(k,E):
        total=sum(value(C+T,E) for T in product(S,repeat=k))
        for A in partitions(k):
            h=max(A)+1
            if h==k:continue
            labels=C+tuple(c+i for i in A)
            if any(labels[u]==labels[v] for u,v in E):continue
            H=set()
            for u,v in E:
                H.symmetric_difference_update([tuple(sorted((labels[u],labels[v])))])
            if len(H)<len(E):data['parity losses']+=1
            data['quotient steps']+=1
            total-=quotient(h,tuple(sorted(H)))
        truth=sum(value(C+T,E) for T in permutations(S,k))
        assert truth==total,(k,E,total,truth)
        data['distinct sums']+=1
        return total
    for k in range(2,K+1):
        edges=[e for e in combinations(range(c+k),2) if e[1]>=c]
        for i in range(samples):
            E=tuple(e for e in edges if rng.getrandbits(1))
            quotient(k,E)
    for n,m in [(2,2),(3,2),(3,3)]:
        for _ in range(7):
            def sample(k):
                E=[e for e in combinations(range(c+k),2) if e[1]>=c and rng.getrandbits(1)]
                return [(T,value(C+T,E)) for T in permutations(S,k)]
            U=sample(n);V=sample(m)
            truth=sum(a*b for x,a in U for y,b in V if not set(x)&set(y))
            expansion=0
            for t in range(min(n,m)+1):
                for I in combinations(range(n),t):
                    left=Counter()
                    for x,a in U:left[tuple(x[i] for i in I)]+=a
                    for J in permutations(range(m),t):
                        expansion+=(-1)**t*sum(b*left[tuple(y[j] for j in J)] for y,b in V)
            assert expansion==truth
            data['partial matching formulas']+=1
    print('p',p,'pins',c,dict(data))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    check(5,0,5,22)
    check(13,2,4,14)
    print('PASS')
