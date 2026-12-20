"""Exact graded matrix flow. All arrays have dtype object (Python integers).
In the computational basis upward edges have weight 1 and downward ones 2^a.
No sign diagram is generated. dense reference code for small graphs only.
"""
from itertools import combinations
from math import comb
from random import Random
import numpy as np

def family(n,edges):
    ed=set(edges)
    return [[frozenset(A) for A in combinations(range(n),j)
              if all(pair in ed for pair in combinations(A,2))] for j in range(n+1)]
def pal(p):
    return family(p,[(i,j) for i,j in combinations(range(p),2)
                     if pow(j-i,(p-1)//2,p)==1])
def g(n):return 1<<comb(n,2)
def zero(n,m):return np.zeros((n,m),dtype=object)
def ident(n):return np.eye(n,dtype=object)
def div(X,n):
    assert (X%n==0).all()
    return X//n
def conv(A,B,j):
    return sum(A[i]@B[j-i] for i in range(j+1))

def solve(f,H):
    f=[a for a in f if a]
    m=list(map(len,f));h=len(m)-1
    R=[np.array([[int(B<A) for B in f[r]] for A in f[r+1]],dtype=object) for r in range(h)]
    L=[a.T*(1<<r) for r,a in enumerate(R)]
    C=[[] for n in m]
    B=[[a] for a in R]
    D=[[ident(n)] for n in m]
    for j in range(H):
        vacuum=(L[0]@B[0][j])[0,0]
        for r,n in enumerate(m):
            Q=-vacuum*ident(n)
            if r<h:Q+=L[r]@B[r][j]
            if r:Q-=B[r-1][j]@L[r-1]
            C[r].append(div(Q,j+1))
            D[r].append(div(conv(C[r],D[r],j),j+1))
            assert np.array_equal(D[r][-1].T,D[r][-1])
        for r in range(h):
            dB=conv(C[r+1],B[r],j)-conv(B[r],C[r],j)
            B[r].append(div(dB,j+1))
    V={}
    for a in range(h+1):
        V[a,a]=[ident(m[a])]+[zero(m[a],m[a]) for _ in range(H)]
        for r in reversed(range(a)):
            V[a,r]=[div(conv(V[a,r+1],B[r],j),a-r+j) for j in range(H+1)]
    return V,D,C,B

def invert(f,H):
    # Independent reference, coefficient-by-coefficient division of the two clique polynomials.
    flat=sum(f,[])
    Z=[g(j)*len(f[j]) if j<len(f) else 0 for j in range(H+1)]
    out={}
    for A in flat:
        j=len(A);b=[]
        for i in range(H+1):
            a=sum(A<=Y for Y in f[j+i]) if j+i<len(f) else 0
            b.append(a*g(i+j)//g(j)-sum(Z[k]*b[i-k] for k in range(1,i+1)))
        out[A]=b
    return out

def compare(f,H):
    f=[a for a in f if a]
    V,D,C,B=solve(f,H);ref=invert(f,H)
    cnt=0;first=0
    for a,row in enumerate(f):
        for l,A in enumerate(row):
            assert [X[l,0] for X in V[a,0]]==ref[A]
            first+=H+1
        for b,col in enumerate(f[:a+1]):
            # In this basis K = V D (diag g)^{-1} V^T (diag g).
            # Factor y^(a-b) from block (a,b).
            out=[zero(len(row),len(col)) for j in range(H+1)]
            for r in range(b+1):
                M=[conv(V[a,r],D[r],j) for j in range(H+1)]
                N=[X.T for X in V[b,r]]
                for j in range(H+1-(b-r)):
                    out[b-r+j]+=conv(M,N,j)*(g(b)//g(r))
            for l,A in enumerate(row):
                for k,Y in enumerate(col):
                    X=A|Y;d=len(X)-a
                    for j in range(H+1):
                        expected=g(len(X))//g(a)*ref[X][j-d] if X in ref and j>=d else 0
                        assert out[j][l,k]==expected,(a,b,X,j,out[j][l,k],expected)
                        cnt+=1
    return cnt,first
if __name__=='__main__':
    rng=Random(9472);cases=[pal(5),pal(13),family(6,combinations(range(6),2)),family(7,[])]
    for z in range(30):
        n=6+(z%2)
        cases.append(family(n,[e for e in combinations(range(n),2) if rng.random()<(2+z%7)/10]))
    cnt=first=0
    for i,f in enumerate(cases):
        a,b=compare(f,9)
        cnt+=a;first+=b
        if i<4:print('case',i,'sizes',list(map(len,filter(bool,f))),'matrix coefficients',a,'first column',b)
    print('graphs',len(cases),'H',9,'all reconstructed lower block coefficients',cnt,'first column coefficients',first)
