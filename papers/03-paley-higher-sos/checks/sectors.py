"""Compute the complete cyclic fourth trace in vertex sectors, using conditional
averages over signs (no Fourier monomial/diagram enumeration). Small exact checks.
Scale the two-term sum by 7^2 at z=1/7.
"""
import numpy as np
from math import comb, factorial
from itertools import permutations,combinations,product
from functools import lru_cache
from fractions import Fraction as Q
from flow import family,solve,pal

def restrict(n,E,X):
    label={v:i for i,v in enumerate(X)}
    return tuple(sorted(tuple(sorted((label[a],label[b]))) for a,b in E if a in label and b in label))
@lru_cache(None)
def local(c,n,edges):
    # n extra vertices. Formula uses both active endpoints and c pins.
    f=family(c+2+n,edges); L=f[c+1]
    A=frozenset(range(c+1));B=frozenset(range(c))|{c+1}
    if A not in L or B not in L:return 0,0
    D=solve(f,2)[1][c+1];i=L.index(A);j=L.index(B)
    return D[1][i,j],D[2][i,j]
def truth(c,m):
    pairs=tuple((i,j) for i,j in combinations(range(c+m),2) if j>=c)
    N=1<<len(pairs)
    out={}
    for labels in list(permutations(range(m),2))+list(permutations(range(m),3)):
        u,v=labels[:2]
        if u>v:continue
        X=tuple(range(c))+tuple(c+i for i in labels)
        n=len(labels)-2
        vals=np.zeros((2,N),object)
        for b in range(N):
            E=[pair for j,pair in enumerate(pairs) if b>>j&1]
            l=local(c,n,restrict(c+m,E,X))
            if n:
                y=local(c,0,restrict(c+m,E,X[:-1]))
                l=(l[0]-y[0],l[1]-y[1])
                assert l[0]==0
            vals[:,b]=l
        out[labels]=out[(v,u)+labels[2:]]=vals
    return pairs,out

def classes(L,maxm):
    # Restricted-growth words enumerate all possible cross-factor coincidences.
    def go(A,n):
        if len(A)==L:
            yield tuple(A),n;return
        for j in range(min(n+1,maxm)):
            yield from go(A+[j],max(n,j+1))
    yield from go([],0)

def conditional_masks(c,m,pairs):
    bs=np.arange(1<<len(pairs))
    for b in range(1<<m):
        keep=sum(1<<i for i,(v,w) in enumerate(pairs)
                 if (v<c or b>>(v-c)&1) and (w<c or b>>(w-c)&1))
        yield b.bit_count(),bs&keep,1<<(len(pairs)-keep.bit_count())

def run(c):
    p=5;r=c+1;f=pal(p);m0=p-c
    D=solve(f,2)[1][r]
    P=frozenset(range(c))
    ix=[i for i,A in enumerate(f[r]) if P<=A]
    B=(7*D[1]+D[2])[np.ix_(ix,ix)]
    np.fill_diagonal(B,0)
    goal=np.trace((B@B)@(B@B))
    worlds={};count=0
    for n in product(range(2),repeat=4):
        for a,m in classes(4+sum(n),m0):
            k=4;slots=[]
            for j in range(4):
                s=(a[j],a[(j+1)%4])+a[k:k+n[j]];k+=n[j]
                if len(set(s))<len(s):break
                slots.append(s)
            if len(slots)<4:continue
            if m not in worlds:
                pairs,T=truth(c,m)
                worlds[m]=(pairs,T,np.zeros((9,1<<len(pairs)),dtype=object))
            pairs,T,S=worlds[m];F=np.ones((1,S.shape[1]),object)
            for x in slots:
                M=np.zeros((len(F)+2,S.shape[1]),object)
                M[1:-1]+=T[x][0]*F;M[2:]+=T[x][1]*F;F=M
            S+=F;count+=1
    ans=Q(0);absum=Q(0);checks=0
    for m,(pairs,T,S) in sorted(worlds.items()):
        N=S.shape[1]
        sampled=[]
        for tup in permutations(range(c,p),m):
            A=tuple(range(c))+tup
            cell=sum(1<<i for i,(a,b) in enumerate(pairs) if pow(A[a]-A[b],(p-1)//2,p)==1)
            sampled.append(cell)
        sectors=[Q(0) for _ in range(m+1)]
        for s,g,div in conditional_masks(c,m,pairs):
            # Condition on all sign coordinates internal to the kept set plus pins.
            sums=np.zeros_like(S)
            for U,row in enumerate(S):
                np.add.at(sums[U],g,row)
                if U<m or s<U-4*(U-m):
                    assert not sums[U].any()
                    checks+=1
            # T_u=z^u coefficient of four factors. Contract before absolute values.
            v=Q(sum(int(sums[U,g[sampled]].sum())*7**(8-U) for U in range(9)),div)
            for k in range(s,m+1):sectors[k]+=(-1)**(k-s)*comb(m-s,k-s)*v
        raw=sum(int(S[U,sampled].sum())*7**(8-U) for U in range(9))
        assert sum(sectors)==raw
        ans+=raw;absum+=sum(map(abs,sectors))
        print('r',r,'free labels',m,'sector contributions',*[str(x) for x in sectors])
    assert ans==goal
    print('r',r,'collision patterns',count,'vanishing checks',checks,'trace of scaled polynomial',goal,
          'sum of absolute sector values',absum,flush=True)

if __name__=='__main__':
    run(0);run(1)
