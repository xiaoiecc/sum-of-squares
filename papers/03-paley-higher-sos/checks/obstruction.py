"""The fourth Taylor coefficient of a singleton, computed from exact clique counts.
A separate sum over five labels tests the asymptotic leading term at small primes.
"""
from itertools import combinations,permutations
from fractions import Fraction
from math import comb,isqrt,prod
from links import geometry
def exact(p):
    _,_,jet,common,vertices,adj=geometry(p)
    U=common((0,1))
    x=list(vertices(U))
    pairs=sum((U&adj[i]).bit_count() for i in x)//2
    triples=sum((U&adj[i]&adj[j]).bit_count() for i in x for j in vertices(U&adj[i]))//6
    n=[1,p]
    for i,m in enumerate([1,len(x),pairs,triples],2):
        s=p*(p-1)*m
        assert s%(2*i*(i-1))==0
        n.append(s//(2*i*(i-1)))
    if p<=73:
        a=jet((1<<p)-1)
        assert n==list(a[:6])+[0]*max(0,6-len(a))
    g=[n[i]<<comb(i,2) for i in range(6)]
    f=[]
    for h in range(5):
        assert ((h+1)*g[h+1])%p==0
        f.append((h+1)*g[h+1]//p-sum(f[h-i]*g[i] for i in range(1,h+1)))
    y=next(b for b in range(0,isqrt(p)+1,2) if isqrt(p-b*b)**2==p-b*b)
    assert 64*24*n[4]==p*(p-1)*((p-9)**2-4*y*y)
    main=Fraction((p-1)*(p-4)*(2*p-4*y*y),24)
    if p<=17:
        chi=[0]+[1 if pow(i,p//2,p)==1 else -1 for i in range(1,p)]
        d=sum(prod(chi[x-y] for x,y in combinations((0,)+t,2)) for t in permutations(range(1,p),4))
        assert d==main*24
    return y,f,main
def run():
    count=0
    print('p even_y f1 f2 f3 f4    f4/p^3    main/p^3   error/p^2.5')
    for p in list(range(5,301,4))+[401,577,769,997,1009,1201,1453,1601,1873,2017]:
        if not all(p%q for q in range(2,isqrt(p)+1)):continue
        y,f,main=exact(p)
        if p==577:
            assert f==[1,-1,-863,-269377,-15205919]
            a=sum(Fraction(v,80**(i+1)) for i,v in enumerate(f[:4]))
            b=a+Fraction(f[-1],80**5)
            assert a==Fraction(167183,40960000) and b==Fraction(-1831279,3276800000)
            print("p=577, z=1/80, singleton H=3 and H=4",a,b)
        count+=1
        print(p,y,*f[1:],'%.7f %.7f %.7f'%(f[4]/p**3,main/p**3,(f[4]-main)/p**2.5),flush=True)
    print('prime computations',count)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    run()
    print('PASS')
