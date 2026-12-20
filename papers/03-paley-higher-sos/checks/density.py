"""Exact signs of a single Taylor polynomial. The interval endpoints are rational.
Angle predictions use integers. Only the displayed percentages use floats.
"""
from math import comb,isqrt,acos,pi
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
from obstruction import exact

def sign(f,p,a):
    scale=1<<80
    y=isqrt(isqrt((a.numerator*scale)**4//(p**3*a.denominator**4)))
    l=F(y,scale);h=F(y+1,scale)
    assert l**4<=a**4/p**3<h**4
    lo=sum(min(v*l**i,v*h**i) for i,v in enumerate(f))
    hi=sum(max(v*l**i,v*h**i) for i,v in enumerate(f))
    assert hi<0 or lo>0
    return hi<0

def run():
    data=[tuple(map(int,L.split())) for L in Path(__file__).with_name('edge_counts.txt').read_text().splitlines()]
    assert [a[0] for a in data]==[p for p in range(5,8193,4) if all(p%i for i in range(2,isqrt(p)+1))]
    S=Counter()
    for p,n,m,t in data:
        z=[1,p]+[(1<<comb(i,2))*p*(p-1)*v//(2*i*(i-1)) for i,v in enumerate((1,n,m,t),2)]
        assert n==(p-5)//4
        y=next(b for b in range(0,isqrt(p)+1,2) if isqrt(p-b*b)**2==p-b*b)
        assert z[3]==p*(p-1)*(p-5)//6
        assert z[4]*24==p*(p-1)*((p-9)**2-4*y*y)
        f=[]
        for h in range(5):
            assert (h+1)*z[h+1]%p==0
            f.append((h+1)*z[h+1]//p-sum(z[i]*f[h-i] for i in range(1,h+1)))
        assert f[:4]==[1,-1,(5-3*p)//2,-(p*p+4*(p-1)*y*y-76*p+81)//6]
        if p<=181 or p in [577,997,1453,2017]:
            assert f==exact(p)[1]
        for a in [F(3,2),F(2),F(5,2),F(3)]:
            neg=sign(f,p,a)
            pred=12*p+a**4*(p-2*y*y)<0
            corrected=sign(f[:4]+[F((p-1)*(p-4)*(2*p-4*y*y),24)],p,a)
            for band in ['all' ,'low' if p<4096 else 'high']:
                S[a,band,'n']+=1
                S[a,band,'negative']+=int(neg)
                S[a,band,'predicted']+=int(pred)
                S[a,band,'agree']+=int(pred==neg)
                S[a,band,'corrected']+=int(corrected==neg)
                S[a,band,'corrneg']+=int(corrected)
    print("p bands low <=4096, high 4096..8192. H=4 only.")
    print("lambda band n negative angle_prediction correct_signs corrected_prediction corrected_signs asymptotic_density")
    for a in [F(3,2),F(2),F(5,2),F(3)]:
        limit=acos(min(1,12/a**4))/pi
        for band in ['low','high','all']:
            print(a,band,*(S[a,band,key] for key in ['n','negative','predicted','agree','corrneg','corrected']),round(limit,6))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    run()
    print('PASS')

