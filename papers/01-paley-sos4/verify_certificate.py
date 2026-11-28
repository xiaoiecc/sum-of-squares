"""Exact arithmetic checks for the finite and limiting Gram certificates."""

from fractions import Fraction as F


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def leading_minors(matrix):
    a, b = matrix[0][:2]
    d = matrix[1][1]
    det2 = a * d - b**2
    if len(matrix) == 2:
        return a, det2
    c, e, f = matrix[0][2], matrix[1][2], matrix[2][2]
    det3 = f * det2 + 2 * b * c * e - a * e**2 - d * c**2
    return a, det2, det3


def verify_finite():
    a, b, c, d = F(81, 40), F(206, 25), F(68), F(100)
    delta, s_max = F(1, 5), F(1, 250)
    t = -delta
    const = [[1, 1, a], [1, a / 2, b / 4], [a, b / 4, c / 16 - d * s_max / 8]]
    require(leading_minors(const) == (1, F(1, 80), F(11, 640000)), "constant Gram")
    require(c - d * (2 * delta + s_max) > 27, "entrywise nonnegativity")
    require(a * c / 32 - b**2 / 16 == F(2381, 40000), "spectral monotonicity")
    expected_vertex = [
        (F(319, 400), F(757, 125000), F(257, 4000000)),
        (F(15869, 20000), F(59918823, 5000000000), F(1643283, 800000000)),
    ]
    for i, s in enumerate((F(0), s_max)):
        g11 = 1 + a * (t - s) / 2
        g12 = a + b * (t - 2 * s) / 4
        g22 = b / 2 + c * t / 16 - 5 * c * s / 32
        gram = [[g11, g12, b / 4], [g12, g22, c / 16], [b / 4, c / 16, d / 16]]
        require(leading_minors(gram) == expected_vertex[i], "vertex endpoint")

    v, q = d * delta**3 / 16, F(1, 30)
    w_min, w_max = (c - d * s_max) * delta**2 / 16, c * delta**2 / 16
    require((v, w_min, w_max) == (F(1, 20), F(169, 1000), F(17, 100)), "edge coefficients")
    require(2 * w_max - 8 * v**2 / q < 0, "sign for eliminating k")
    require(F(7, 10) >= 4 * w_max, "recovered incidence coefficient")
    # Substitution gives A0 = a - 9s + s(1/100 + 17s - 175s^2/4).
    require(17 - F(175, 4) * s_max > 0 and a - 9 * s_max == F(1989, 1000), "scalar diagonal")
    # 8w + 10w^2 - r = 1/1000 + 79s/20 - 135s^2/8 on the full interval.
    require(F(79, 20) - F(135, 8) * s_max > 0, "cross term sign")
    require(F(1, 1000) + F(79, 20) * s_max <= F(17, 1000), "cross term size")
    margin = F(1989, 1000) - F(7, 5) + w_min - 25 * w_max**2 - F(1, 60) - F(17, 1000)
    require(margin == F(11, 6000), "finite margin")
    print("Fixed /5 certificate: rational endpoint determinants and both squares passed.")


def verify_refined_uniform():
    delta, s_max = F(3, 14), F(3, 700)
    a, b, c, d = F(203, 100), F(83, 10), F(69), F(102)
    q, gamma = F(6, 125), F(29, 10)
    v = d * delta**3 / 16
    w_min, w_max = (c - d*s_max)*delta**2/16, c*delta**2/16
    require(c-d*(2*delta+s_max) > 24, "refined entrywise margin")
    require(2*w_max < 8*v**2/q, "refined k coefficient")
    require(delta*(b-c*s_max/2) > 2*w_max + w_max**2/(2*v) + 4*w_max*v/q,
            "refined h coefficient")
    require(8*v**2/q + 2*v - w_max > gamma*w_max, "refined incidence budget")
    linear = c/4 - 7*d*delta/8
    require(linear < 0 and 2-b+c*delta/2-3*d*delta**2/16+linear*s_max-7*d*s_max**2/16 > 0,
            "refined diagonal minus r")
    require(w_max < 4*v, "refined w interval")
    margin = a-b*delta-2*s_max-(12+4*s_max/delta)*v+3*w_min-(4*v-w_min)**2/(2*q)-q/2
    require(margin > F(1, 50), "refined finite margin")
    const = [[1, 1, a], [1, a/2, b/4], [a, b/4, c/16 - d*s_max/8]]
    require(leading_minors(const) == (1, F(3, 200), F(411, 14000000)), "refined scalar Gram")
    require(a*c/32-b**2/16 == F(229, 3200), "refined spectral monotonicity")
    t = -delta
    for s in (F(0), s_max):
        x = 1 + a*(t-s)/2
        y = a + b*(t-2*s)/4
        z = b/2 + c*t/16 - c*s/4 + gamma*c*s/32
        minors = leading_minors([[x, y, b/4], [y, z, c/16], [b/4, c/16, d/16]])
        require(all(x > floor for x, floor in zip(minors, (F(3, 4), F(1, 100), F(1, 20000)))),
                "refined vertex endpoint")
    print("Fixed 3/14 certificate: refined norm and exact rational inequalities passed.")


def polynomial(x, coefficients):
    value = F(0)
    for coefficient in coefficients:
        value = value * x + coefficient
    return value


def verify_asymptotic():
    a, b, c, d = map(F, (3, 28, 672, 16000))
    t = F(-1, 4)
    gram = [[1 + a*t/2, a + b*t/4, b/4],
            [a + b*t/4, b/2 + c*t/16, c/16],
            [b/4, c/16, d/16]]
    const = [[1, 1, a], [1, a/2, b/4], [a, b/4, c/16]]
    require(leading_minors(gram) == (F(5, 8), F(5, 8), 86), "interior vertex tuple")
    require(leading_minors(const) == (1, F(1, 2), F(1, 2)), "interior scalar tuple")
    require(a*c/32 - b**2/16 == 14, "interior spectral monotonicity")
    p0 = (623, -612, -54, -36, 15)
    p1 = (431, -420, -54, -36, 15)
    for p, left in ((p0, 2151069116), (p1, 2296183235)):
        require(polynomial(F(left, 10**10), p) > 0, "lower rational root bracket")
        require(polynomial(F(left + 1, 10**10), p) < 0, "upper rational root bracket")
        require(p[0] + 3*p[1] < 0, "quartic derivative sign up to 1/4")
    # Multiplication by 12(1-delta)^2 gives a polynomial of degree at most four
    # after q=(8/3)v^2/w. Five distinct rational values certify its coefficients.
    for i in range(21, 26):
        x = F(i, 100)
        r, w, v = 8*x, 4*x*x, 4*x**3/(1-x)
        beta = r - 2*w - w*w/(2*v)
        q = 4*w*v/beta
        require(beta == 6*x*(1-x) and q == F(8, 3)*v*v/w, "elimination parameters")
        margin = 2 + w - 16*v - w*w/(2*v) - (w*w + q*q)/(2*q) - 8*v*v/q
        require(12*(1-x)**2 * margin == polynomial(x, p0), "baseline quartic")
        require(12*(1-x)**2 * (margin + 4*v) == polynomial(x, p1), "refined quartic")
    print("Limiting certificates: both quartics, root brackets and interior Gram tuple passed.")


def verify():
    verify_finite()
    verify_refined_uniform()
    verify_asymptotic()


if __name__ == "__main__":
    verify()
