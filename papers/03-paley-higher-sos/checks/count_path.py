"""Independent identities for the total count. All comparisons are exact."""
from itertools import combinations
from math import comb,factorial
from fractions import Fraction as F
from condition import g,mul,evaluate,div
from path import model,compose,reversion
from links import geometry

def check(p,d,h):
    _,q,c,_,good=model(p,d,h)
    _,_,jet,common,_,_=geometry(p)
    Z=[g(i)*j for i,j in enumerate(jet(common(())))]
    z=F(1,7)
    fc=[0]*(2*d+1)
    for j in range(2*d+1):
        for U in combinations(range(p),j):
            if good(U):
                fc[j]+=g(j)*z**j*evaluate(c(U)[0],z)
        # r^j on the RHS of Z(z*(u+r))/Z(zu), before r=exp(t/sqrt(m))-1
        a=[comb(i,j)*Z[i] for i in range(j,len(Z))]
        assert fc[j]==z**j*evaluate(div(a,Z,h),z)
    # The variance uses one more power than the residual edge polynomial.
    r=h+1
    f=div(tuple((j+1)*Z[j+1]//p for j in range(len(Z)-1)),Z,r)
    assert f[:-1]==q
    inv=reversion(f,r)
    V=compose(tuple([0]+[(i+1)*v for i,v in enumerate(f)]),inv,r+1)[1:]
    edge=c((0,1))[1]
    assert V==(1,)+tuple((p-1)*e-int(i==0)*p for i,e in enumerate(edge))
    # Coefficient identity for the action of the count on higher rows.
    for a in range(d+1):
        for A in combinations(range(p),a):
            if not good(A):continue
            b=c(A)[1]
            adj=[c(tuple(sorted(A+(i,))))[1] for i in range(p)
                 if i not in A and good(A+(i,))]
            left=tuple(a*b[j]+(2**a*sum(t[j-1] for t in adj)-p*b[j-1] if j else 0)
                       for j in range(h+1))
            right=mul(V,[(a+j)*u for j,u in enumerate(b)],h)
            assert left==right
    return len(Z)-1

def sharp():
    # A formal leading series with arbitrary higher coefficients.
    # Verify the binomial cancellation and all Hermite tests up to degree D.
    for d in range(1,9):
        n=8*d
        s=3
        phi=[1,0,0,0,s]+[(j*j+5*j)%13-6 for j in range(5,n+1)]
        power=[[1]+[0]*n]
        for _ in range(2*d):power.append(mul(power[-1],phi,n))
        assert sum((-1)**(a+b)*comb(d,a)*comb(d,b)*power[a+b][n]
                   for a in range(d+1) for b in range(d+1))==s**(2*d)
        # N(s,1) moments, omitting powers of s for which 4*k>H.
        m=[]
        for r in range(2*d+1):
            m.append(sum(comb(r,j)*s**(r-j)*factorial(j)//(2**(j//2)*factorial(j//2))
                         for j in range(0,r+1,2) if 4*(r-j)<n))
        hs=[[1],[-s,1]]
        for i in range(1,d):
            hs.append([v-s*u-i*w for v,u,w in zip([0]+hs[i],hs[i]+[0],hs[i-1]+[0,0])])
        for i,A in enumerate(hs):
            for j,B in enumerate(hs):
                val=sum(x*y*m[a+b] for a,x in enumerate(A) for b,y in enumerate(B))
                assert val==int(i==j)*factorial(i)-int(i==j==d)*s**(2*d)
    print('critical finite differences and all Hermite products D=1..8')

if __name__=='__main__':
    for p,d in [(5,2),(13,3),(17,3)]:
        h=8*d-1
        print('field',p,'D',d,'cutoff',h,'clique number',check(p,d,h))
    sharp()
    print('PASS')

