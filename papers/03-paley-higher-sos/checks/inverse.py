"""Fix the singleton by series reversion, then truncate the edge at degree 5.
All coefficients and the finite counterexample are rational.
"""
from fractions import Fraction as F

from density import sign
from math import comb,acos,pi
from pathlib import Path

def mul(A,B):
    return [sum(A[i]*B[k-i] for i in range(k+1)) for k in range(6)]
def sub(A,B):
    v=[0]*6
    for c in reversed(A):
        v=mul(v,B)
        v[0]+=c
    return v
def test(p,f):
    T=[0]+f
    Q=[0]*6
    for i in range(1,6):
        Q[i]=int(i==1)-sub(T,Q)[i]
    assert sub(T,Q)==[0,1,0,0,0,0]
    s=sub([i*t for i,t in enumerate(T)],Q)[1:]
    a,b,c,d=f[1:]
    assert s==[1,a,2*b-2*a*a,5*a**3-8*a*b+3*c,-14*a**4+30*a*a*b-14*a*c-6*b*b+4*d]
    if p==577:
        w=F(1,100)
        scaled=sum(w**i*t for i,t in enumerate(s))
        e=2*(p*w**2+w*(scaled-1))/(p-1)
        assert e==F(708553,5000000000)
        assert scaled==F(-269037,390625)
        assert (p*w+p*(p-1)*e/2-(p*w)**2)/(p*w)==scaled
        print('p=577 w=1/100, edge moment',e,'normalized variance',scaled)
    return s
def run():
    a=F(3,2);count=neg=upper=both=0
    for L in Path(__file__).with_name('edge_counts.txt').read_text().splitlines():
        p,n,m,t=map(int,L.split())
        z=[1,p]+[(1<<comb(i,2))*p*(p-1)*v//(2*i*(i-1)) for i,v in enumerate((1,n,m,t),2)]
        f=[]
        for h in range(5):
            f.append((h+1)*z[h+1]//p-sum(z[i]*f[h-i] for i in range(1,h+1)))
        s=test(p,f)
        count+=1
        if sign(s,p,a):
            neg+=1
            upper+=int(p>4096)
            both+=int(sign(f,p,a))
    print('checked',count,'lambda',a,'negative normalized variances',neg,'upper range',upper,
          'also negative for original singleton at same numeric argument',both)
    print('limiting relative density',round(acos(3/a**4)/pi,6))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    run()
    print('PASS')

