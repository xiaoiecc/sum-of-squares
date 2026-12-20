"""Moment matrices of three translation frequencies, using all translation orbits.
The real comparison uses equal singleton means. No extrapolation in the field size.
"""
from itertools import combinations
from math import comb
from functools import lru_cache
from fractions import Fraction as F
from collections import Counter
import numpy as np
from links import geometry
from condition import g,div,mul,evaluate

def compose(a,b,H):
    y=(0,)*(H+1)
    for c in reversed(a[:H+1]):
        y=mul(y,b,H)
        y=(y[0]+c,)+y[1:]
    return y

def reversion(q,H):
    t=[0]*(H+2)
    t[1]=1
    for i in range(2,H+2):
        t[i]=-compose((0,)+q,tuple(t),H+1)[i]
    assert compose((0,)+q,tuple(t),H+1)==(0,1)+(0,)*H
    return tuple(t)

def model(p,D,H):
    reps,observe,jet,common,vs,nbs=geometry(p)
    def weight(T):
        return tuple(x*g(j)*(1<<(len(T)*j)) for j,x in enumerate(jet(common(T))))
    Z=weight(())
    q=div(weight((0,)),Z,H)
    inv=reversion(q,H)
    @lru_cache(None)
    def coeffs(T):
        a=len(T)
        x=div(weight(T),Z,H)
        y=compose(x,inv,H)
        for _ in T:y=mul(y,inv[1:],H)
        assert (a!=1 or y==(1,)+(0,)*H)
        return (x,y)
    def iscl(T):
        return all(nbs[i]>>j&1 for i,j in combinations(T,2))
    def tr(A,k):
        return tuple(sorted((a+k)%p for a in A))
    def orbit(T):
        return min(tr(T,-i) for i in T)
    # For fixed D<p there is exactly one representative containing zero per orbit after minimization.
    nb=tuple(vs(nbs[0]))
    rows=[(0,)]
    for i in range(2,D+1):
        rows.extend(sorted({orbit((0,)+S) for S in combinations(nb,i-1) if iscl(S)}))
    M=len(rows)
    union_map={}
    keys=[]
    index=np.zeros((M,M,p),dtype=np.int32)
    shift=[[tr(a,k) for k in range(p)] for a in rows]
    for i,A in enumerate(rows):
        for j,B in enumerate(rows[:i+1]):
            for s in range(p):
                T=tuple(sorted(set(A).union(shift[j][s])))
                if not iscl(T):continue
                U=orbit(T)
                if U not in union_map:
                    union_map[U]=len(keys)+1
                    keys.append(U)
                index[i,j,s]=index[j,i,(-s)%p]=union_map[U]
    coeff=np.array([coeffs(t) for t in keys],dtype=np.float64)
    degree=np.array(list(map(len,keys)))
    wt=np.array([g(len(t)) for t in keys])
    dual=[0,1,next(i for i in range(1,p) if not nbs[0]>>i&1)]
    basis=np.exp((2j*np.pi/p)*np.outer(range(p),dual))
    reps_idx=np.array([union_map[t]-1 for t in rows])
    def blocks(z,mode,H0=None):
        K=H+1 if H0 is None else H0+1
        vals=(wt*z**degree)*(coeff[:,mode,:K]@z**np.arange(K))
        a=vals[reps_idx]
        if np.min(vals)<=0:return (False,float(np.min(vals)),None,None)
        w=a[0]
        B=(np.r_[0.,vals][index]@basis).transpose(2,0,1)
        assert np.max(abs(B-B.conj().transpose(0,2,1)))<1e-7*max(1.,np.max(abs(B)))
        B[0]-=p*np.outer(a,a)
        B=B/np.sqrt(np.outer(a,a))
        ev=np.linalg.eigvalsh(B)
        return True,w,float(B[0,0,0].real),ev[:,0]
    return blocks,q,coeffs,rows,iscl

def exact_small(p,D,H,z):
    blocks,q,coeffs,rows,iscl=model(p,D,H)
    w=z*evaluate(q,z)
    def table(T,kind):
        if not iscl(T):return F(0)
        x=(z,w)[kind]
        return g(len(T))*x**len(T)*evaluate(coeffs(T)[kind],x)
    allrows=[()]+[tuple(sorted((v+i)%p for v in A)) for A in rows for i in range(p)]
    def check(mode):
        m=[[table(tuple(sorted(set(A).union(B))),mode) for B in allrows] for A in allrows]
        assert m[0][1]==w
        assert all(x>=0 for r in m for x in r)
        den=1
        from math import lcm
        for r in m:
            for a in r:den=lcm(den,a.denominator)
        x=[[int(t*den) for t in r] for r in m]
        # Sign of first non-positive leading minor. For positivity test them all.
        d=1
        for k in range(len(x)):
            b=x[k][k]
            if b<0:return ('negative',k+1)
            if b==0:return ('singular minor',k+1)
            for j in range(k+1,len(x)):
                for i in range(k+1,j+1):
                    c,r=divmod(b*x[i][j]-x[i][k]*x[k][j],d)
                    assert r==0
                    x[j][i]=x[i][j]=c
            d=b
        return ('positive',len(x))
    return w,[check(i) for i in (0,1)]

def exact_tests():
    for p,h,k,expected in [(13,3,9,[('negative',26),('positive',53)]),
                           (17,7,11,[('positive',86),('negative',66)])]:
        z=F(1,k)
        w,signs=exact_small(p,2,h,z)
        assert signs==expected
        print("exact",p,"cutoff",h,"z",z,"w",w,signs)
        blocks,q,c,_,_=model(p,2,h)
        for mode,y in enumerate([z,w]):
            edge=2*y**2*evaluate(c((0,1))[mode],y)
            V=1+(p-1)*edge/(2*w)-p*w
            ok,mean,stat,small=blocks(float(y),mode)
            assert ok and V>0 and abs(stat-float(V))<1e-9
            assert (min(small)>0)==(signs[mode][0]=='positive')
            print("mode",mode,"normalized variance",round(float(V),7),"frequency minima",small.round(6).tolist())

def grid():
    # Floating-point diagnostics at D=3, on a specified common activity grid.
    hs=(2,3,4,6,7,8,23)
    totals={h:Counter() for h in hs}
    for p in [13,17,29,37,41,53,61]:
        blocks,q,*_=model(p,3,max(hs))
        for h in hs:
            for den in range(5,2*p+1):
                z=1/den
                w=float(F(1,den)*evaluate(q[:h+1],F(1,den)))
                if not 0<w<1:
                    totals[h]['skip']+=1
                    continue
                a,b=blocks(z,0,h),blocks(w,1,h)
                if not a[0] or not b[0]:
                    totals[h]['skip']+=1
                    continue
                assert abs(a[1]-w)<1e-9 and abs(b[1]-w)<1e-9
                vals=(min(a[3]),min(b[3]))
                if min(map(abs,vals))<1e-8:
                    totals[h]['border']+=1
                else:
                    totals[h][tuple(int(v>0) for v in vals)]+=1
    print('D=3 | H both old-only mean-only neither border skipped')
    for h,C in totals.items():
        assert sum(C.values())==sum(2*p-4 for p in [13,17,29,37,41,53,61])
        print(h,*(C[i] for i in [(1,1),(1,0),(0,1),(0,0),'border','skip']))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    import sys
    if '--grid' not in sys.argv:exact_tests()
    grid()
    print('PASS')
