"""Check the local support lemma by finite differences on all sign assignments.
This program computes the small pivot using incidence operators, without using
the abstract Schur graph identity. The final Walsh transform tests support."""
from itertools import combinations, permutations
from functools import lru_cache
from collections import Counter
from flow import family, solve, invert

H=5
@lru_cache(maxsize=None)
def pivot(N,edges):
    f=family(N,edges);ranks=[{x:i for i,x in enumerate(L)} for L in f]
    V,D,C,B=solve(f,H)
    return ranks,D,invert(f,H)
def transformed(vals):
    v=vals[:]
    b=1
    while b<len(v):
        for i in range(0,len(v),b+b):
            for j in range(i,i+b):
                l=v[j];r=v[j+b];v[j]=l+r;v[j+b]=r-l
        b*=2
    return v
def test(r,l,n,scalar=False,keep=None):
    c=r-l;z=c+2*l;N=z+n
    X=set(range(c,c+l)); Y=set(range(c+l,z))
    A=frozenset(range(r));B=frozenset(range(c))|Y
    T=set(range(z,N))
    fixed=set(combinations(sorted(A),2))|set(combinations(sorted(B),2))
    pairs=[e for e in combinations(range(N),2) if e not in fixed]
    vals=[[] for h in range(H+1)]
    for b in range(1<<len(pairs)):
        graph=fixed|{e for j,e in enumerate(pairs) if b>>j&1}
        a=[0]*(H+1)
        for g in range(1<<n):
            sel=list(range(z))+[z+i for i in range(n) if g>>i&1]
            lab={v:i for i,v in enumerate(sel)}
            G=tuple(sorted((lab[i],lab[j]) for i,j in graph if i in lab and j in lab))
            ranks,D,F=pivot(len(sel),G)
            s=(-1)**(N-len(sel))
            for j in range(H+1):
                if scalar:a[j]+=s*F[A][j]
                else:a[j]+=s*D[r][j][ranks[r][A],ranks[r][B]]
        for j in range(H+1):vals[j].append(a[j])
    def paths(E,need):
        if need<=0:return True
        adj={i:set() for i in range(c,N)}
        for x,y in E:
            if x>=c:adj[x].add(y);adj[y].add(x)
        def walk(x,used):
            for y in adj[x]-used:
                if y in Y:yield used|{y}
                elif y in T:yield from walk(y,used|{y})
        options=[P for x in X for P in walk(x,{x})]
        return any(len(set.union(*sub))==sum(map(len,sub)) for sub in combinations(options,need))
    allc=active=0
    for u in range(1,H+1):
        d=u-l-n
        for b,val in enumerate(transformed(vals[u])):
            allc+=1
            if not val:continue
            active+=1
            E=[e for j,e in enumerate(pairs) if b>>j&1]
            used={x for e in E for x in e}&T
            if keep is not None:keep.append((u,E))
            assert d>=0 and len(used)>=n-(1 if scalar else 2)*d+int(not scalar and d>0),(r,l,n,u,b,val)
            if not scalar:
                assert paths(E,l-2*d),(r,l,n,u,E)
                for start,end in [(X,Y),(Y,X)]:
                    live={x for edge in E for x in edge}
                    # For every set of exceptional labels outside the observed boundary.
                    outside=sorted(set(range(N))-end-set(range(c)))
                    for mask in range(1<<len(outside)):
                        exceptional={v for i,v in enumerate(outside) if (mask>>i)&1}
                        silent={v for v in end if not any(v in e and not set(e)&exceptional for e in E)}
                        assert len(T-used)+len(silent)<=2*d+len(exceptional),(r,l,n,u,E,silent,exceptional)

    return allc,active

if __name__=='__main__':
    for scalar in [False,True]:
        s=C=non=0
        for N in range(1,6):
            for r in range(1,N+1):
                for l in range(1 if scalar else min(r,N-r)+1):
                    n=N-r-l
                    a,b=test(r,l,n,scalar)
                    s+=1;C+=a;non+=b
        print('scalar' if scalar else 'pivot','sizes',s,'frequency-order pairs',C,
              'nonzero',non,'order cap',H,'max local graph size',5,flush=True)
    print('number of labeled graphs solved',pivot.cache_info().misses)
