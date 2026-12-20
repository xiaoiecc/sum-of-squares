"""Finite exact checks of simultaneous conditioning in the Paley clique construction.
Uses integer series, Fraction for evaluation, and exact positivity certificates.
This is not a computation of the unspecified constant in the theorem.
"""
from fractions import Fraction as F
from math import comb,lcm
from itertools import combinations
from functools import lru_cache
from links import geometry

def sub(T):
    for k in range(len(T)+1):
        yield from combinations(T,k)

def g(k):
    return 1 << comb(k,2)

def div(num,den,H):
    assert den[0]==1
    a=[]
    for j in range(H+1):
        t=num[j] if j<len(num) else 0
        a.append(t-sum(den[i]*a[j-i] for i in range(1,min(j+1,len(den)))))
    return tuple(a)

def mul(a,b,H):
    return tuple(sum(a[i]*b[j-i] for i in range(j+1)) for j in range(H+1))

def evaluate(a,z):
    v=0
    for x in reversed(a):
        v=x+v*z
    return v

def positive(M,rows):
    if len(rows)<=100:
        # Bareiss elimination checks the signs of the leading minors exactly.
        den=lcm(*(a.denominator for r in M for a in r))
        X=[[int(a*den) for a in r] for r in M]
        n=len(X)
        old=1
        for t in range(n):
            pivot=X[t][t]
            assert pivot>0,(t,pivot)
            for i in range(t+1,n):
                for j in range(i,n):
                    b,r=divmod(pivot*X[i][j]-X[t][i]*X[t][j],old)
                    assert r==0
                    X[i][j]=X[j][i]=b
            old=pivot
        return
    # Strict diagonal dominance of diag(q) M diag(q), checked over Q.
    # This is a convenient check only at the chosen small activity.
    q=[8**len(T) for T in rows]
    assert all(x>=0 for r in M for x in r)
    for i,r in enumerate(M):
        assert 2*r[i]*q[i]>sum(x*y for x,y in zip(r,q)), (i,rows[i])

def run(p,H=3,d=2):
    reps,observe,jet,common,vs,nbs=geometry(p)
    z=F(1,1000)
    def clique(T):
        return all(nbs[i]>>j&1 for i,j in combinations(T,2))
    def union(*args):
        return tuple(sorted(set().union(*args)))
    def weight(a,s):
        return tuple(x*g(i)*(1<<(i*s)) for i,x in enumerate(a))

    # Recover all clique counts by rooting at an edge. The affine group is
    # transitive on ordered edges and each j-clique contains binom(j,2) edges.
    counts=[1,p]
    for j,c in enumerate(jet(common((0,1))),2):
        v,r=divmod((p*(p-1)//4)*c,comb(j,2))
        assert r==0
        counts.append(v)
    if p<=37:assert list(jet(common(())))==counts
    Z=weight(counts,0)
    @lru_cache(None)
    def f(T):
        if not T:return (1,)+(0,)*(H+1)
        return div(weight(jet(common(T)),len(T)),Z,H+(sum(T)%2))
    @lru_cache(None)
    def y(T):
        if not clique(T):return F(0)
        return g(len(T))*z**len(T)*evaluate(f(T),z)
    @lru_cache(None)
    def mass(U,B):
        return sum((-1)**len(J)*y(union(U,J)) for J in sub(B))

    cases=[]
    if p==181:
        for Q in reps(5):
            cases.append((Q,()))
            if common(Q):cases.append((Q,(next(vs(common(Q))),)))
    else:
        cases=[((),(0,1)),((0,),()),((0,),(1,)),((0,1),()),((0,1),(2,3))]
    checked=paths=largest=0
    for Q,B in cases:
        s=len(Q)
        V=common(Q)&~sum(1<<i for i in B)
        L=tuple(vs(V))
        assert clique(Q) and mass(Q,B)>0
        # Check both orders of all decisions against direct inclusion-exclusion.
        events=[(i,True) for i in Q]+[(i,False) for i in B]
        for order in (events,list(reversed(events))):
            A=C=()
            val=F(1)
            for i,inc in order:
                t=mass(union(A,(i,)),C)/mass(A,C)
                assert 0<=t<=1
                if inc:
                    val*=t
                    A=union(A,(i,))
                else:
                    val*=1-t
                    C=union(C,(i,))
            assert val==mass(Q,B)
            paths+=1

        localZ=weight(jet(V),s)
        a0=div(localZ,Z,H)
        rows=[]
        table={}
        for v in range(min(len(L),2*d)+1):
            for T in combinations(L,v):
                if not clique(T): continue
                if v<=d:rows.append(T)
                LHS=[0]*(H+1)
                for J in sub(B):
                    U=union(Q,T,J)
                    if not clique(U):continue
                    j=len(J)
                    mult=(-1)**j*g(j)*(1<<((s+v)*j))
                    for i,coef in enumerate(f(U)):
                        if i+j<=H:LHS[i+j]+=mult*coef
                fresh=div(weight(jet(V&common(T)),s+v),localZ,H)
                assert tuple(LHS)==mul(a0,fresh,H)
                val=mass(union(Q,T),B)/mass(Q,B)
                assert val>0
                table[T]=val
                checked+=1
        largest=max(largest,len(rows))
        M=[[table.get(union(A,C),F(0)) for C in rows] for A in rows]
        positive(M,rows)
    print('p',p,'events',len(cases),'branches',paths,'product identities',checked,
          'positive definite matrices',len(cases),'max order',largest)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    for p in (13,29,37,181):run(p)
    print('PASS, d=2, H=3 and heterogeneous cutoffs 3 or 4, z=1/1000')
