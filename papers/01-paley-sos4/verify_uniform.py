"""Rational, solver-free checks for the analytic uniform sqrt(p)/5 bound."""
from fractions import Fraction as F
from math import comb


def minors3(g):
    a, b, c = g[0]
    _, d, e = g[1]
    f = g[2][2]
    return (a, a*d-b*b, (a*d-b*b)*f - a*e*e + 2*b*c*e - d*c*c)


def verify():
    a, b, c, d = F(47, 23), F(42, 5), F(70), F(104)
    delta, S, q = F(1, 5), F(1, 150), F(13, 360)
    v = d * delta**3 / 16
    if not (c-d*(2*delta+S)>27):
        raise ArithmeticError("Rational certificate failed: c-d*(2*delta+S)>27")
    if not (a*c/32-b*b/16>F(1,20)):
        raise ArithmeticError("Rational certificate failed: a*c/32-b*b/16>F(1,20)")

    def edge(s, sign):
        tau=b-c*s/2+7*d*s*s/8
        r=tau*delta
        w=(c-d*s)*delta**2/16
        A=a-tau*s-c*s*s/4-d*(3*delta**2-7*s*s)*s/16
        ell=2*v-w+8*v*v/q
        B=A-14*v-w*w/(2*v)-w*w/(2*q)-q/2-ell
        H=r-2*w-w*w/(2*v)-4*w*v/q
        return B+sign*H

    endpoint_rows=[]
    for s in (F(0),S):
        w=(c-d*s)*delta**2/16
        if not (8*v*v/q-2*w>0 and 2*v-w+8*v*v/q-3*w>0):
            raise ArithmeticError("Rational certificate failed: 8*v*v/q-2*w>0 and 2*v-w+8*v*v/q-3*w>0")
        C=[[1,1,a],[1,a/2+s*a/(2*delta),b/4+s*b/(2*delta)],
            [a,b/4+s*b/(2*delta),c/16-d*s/8+s*c/(4*delta)]]
        t=-delta
        g11=1+a*(t-s)/2
        g12=a+b*(t-2*s)/4
        g22=b/2+c*t/16-5*c*s/32
        G=[[g11,g12,b/4],[g12,g22,c/16],[b/4,c/16,d/16]]
        endpoint_rows.append((minors3(C),minors3(G)))
    print("C and G endpoint minors",endpoint_rows)
    for i,floors in enumerate(((F(1,2),F(1,50),F(1,10000)),(F(3,4),F(9,1000),F(1,1000)))):
        if not (all(min(row[i][j] for row in endpoint_rows)>floor for j,floor in enumerate(floors))):
            raise ArithmeticError("Rational certificate failed: all(min(row[i][j] for row in endpoint_rows)>floor for j,floor in enumerate(floors))")

    for sign in (-1,1):
        # Degree-three Bernstein coefficients from four exact values.
        f0,f1,f2,f3=(edge(S*j/3,sign) for j in range(4))
        A=27*f1-8*f0-f3
        B=27*f2-f0-8*f3
        coeffs=(f0,(2*A-B)/18,(2*B-A)/18,f3)
        print("Bernstein coefficients",sign,coeffs)
        if not (min(coeffs)>F(1,1000)):
            raise ArithmeticError("Rational certificate failed: min(coeffs)>F(1,1000)")
    for j in range(3,7):
        if not (comb(2*j-2,j-1)<=25*(j-1)**2):
            raise ArithmeticError("Rational certificate failed: comb(2*j-2,j-1)<=25*(j-1)**2")
    print("Analytic /5 certificate passed.")


if __name__=="__main__":
    verify()
