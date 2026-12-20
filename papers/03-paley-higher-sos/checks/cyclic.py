"""Test the whole-component inequality without Schur diagrams.
Compute local spectra from the flow, add endpoint indicator bits and glue
longer cycles with exact label coincidences. Random checks are seeded.
"""
from collections import Counter
from itertools import combinations
from random import Random
from support import test
from attachments import masks,components,union
def run():
    stats=Counter()
    seed=Random(61286)
    for r,l,nmax in [(1,0,3),(1,1,2),(2,1,1),(2,2,1),(2,0,2)]:
        c=r-l
        spect={}
        for n in range(nmax+1):
            H=[]
            test(r,l,n,keep=H)
            spect[n]=H
            assert H
        maskbits=(set(combinations(range(r),2))|set(combinations(list(range(c))+list(range(r,r+l)),2)))-set(combinations(range(c),2))
        for length in [4,6,8,12,24]:
            for rep in range(800):
                T=[];N=0;U=0
                for i in range(length):
                    n=seed.randrange(nmax+1)
                    u,E=seed.choice(spect[n])
                    if rep%3==0:u,E=next(x for x in spect[n] if x[0]==spect[n][0][0])
                    F=E+[e for e in sorted(maskbits) if seed.randrange(2)]
                    T.append((list(range(i*l,(i+1)*l))+list(range(((i+1)%length)*l,((i+1)%length+1)*l))+list(range(length*l+N,length*l+N+n)),F))
                    N+=n;U+=u
                N+=length*l
                clash=[set() for _ in range(N)]
                for S,F in T:
                    for a in S:clash[a].update(S)
                z=[];m=0
                for a in range(N):
                    prior=set(z[b] for b in clash[a] if b<a)
                    safe=[b for b in range(c,m+c) if b not in prior]
                    if safe and seed.random()<(rep%5)*.24:
                        z.append(seed.choice(safe))
                    else:z.append(m+c);m+=1
                E=set()
                for S,F in T:
                    L=list(range(c))+[z[t] for t in S]
                    for x,y in F:E.symmetric_difference_update({tuple(sorted((L[x],L[y])))})
                G=masks(m+c,E)
                comps=list(components(G,((1<<m)-1)<<c))
                cnt=sum(not union(G,C)&((1<<c)-1) for C in comps)
                bd=2*(U-N)+3*(N-m)+l
                assert cnt<=bd,(r,l,N,U,z,E,cnt,bd)
                stats[length]+=1
                stats['repeated labels']+=int(N>m)
                stats['nonzero excess over 3(missing labels)']+=int(cnt>3*(U-m))
                stats['no spare capacity']+=int(bd==cnt)
    print(dict(stats))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    run()
    print('PASS')
