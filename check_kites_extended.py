"""Exact cubic and radius examples for cyclic kites, Python 3.9+.

For the general proof of the radius construction see Section 2.4 of
Finite orbits and the arithmetic of angles. The cubic example uses a=t/2
for the real root t of t^3+t=1. All tests use exact arithmetic.
"""
from collections import Counter
from fractions import Fraction as Q


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def cubic_test():
    # Each triple denotes a+b*t+c*t^2, where t^3=1-t.
    def neg(x):
        return tuple(-v for v in x)
    def add(x, y):
        return tuple(a+b for a,b in zip(x, y))
    def mul(x, y):
        a,b,c = x
        d,e,f = y
        return (a*d+b*f+c*e, a*e+b*d-b*f-c*e+c*f, a*f+b*e+c*d-c*f)
    one, t, tt = (1,0,0), (0,1,0), (0,0,1)
    h, j = add(t,neg(one)), add(tt,neg(t))
    seeds = [(one,one,h), (t,t,j), (t,t,j), (tt,one,neg(t)),
             (h,tt,neg(t)), (j,neg(h),neg(tt))]
    rows = []
    for s,x,y in seeds:
        require(add(x,y) == mul(t,s), (s,x,y))
        for u,d in [(x,y),(y,x)]:
            rows.extend([(s,neg(s),u,d), (neg(s),s,neg(u),neg(d))])
    r,l,u,d = zip(*rows)
    require(len(rows)==24 and all(Counter(v)==Counter(r) for v in [l,u,d]), 'orbit')
    require(all(y == neg(x) for x, y in zip(r, l)), 'antipodes')
    norm = cross = (0,0,0)
    for a,b,c,d in rows:
        norm = add(norm, mul(a,a))
        cross = add(cross,mul(add(a,neg(b)), add(c,neg(d))))
    require(norm==(0,8,8) and cross==(0,0,0), (norm,cross))
    print('PASS radius-one kite in 24 coordinates with 2a=t, t^3+t=1')


def radius_test(m):
    a = Q(1, 3)
    original = list(zip((3, -3, 1, 1, -1, -1), (-3, 3, 1, 1, -1, -1),
                        (1, -1, 3, -1, -3, 1), (1, -1, -1, 3, 1, -3)))
    modified = [tuple(Q(x-1, 2) for x in row) for row in original]
    require(modified[2][2:] == (1, -1), "selected outputs")
    modified[2] = modified[2][:2] + (0, 0)
    t = [Q(0), Q(1)]
    for j in range(1, m+1):
        t.append(2*a*t[j] - t[j-1])

    # Multiply all weights by eight, including those for swapped or negated rows.
    rows = []

    def add(row, multiplicity):
        r, l, u, d = row
        require(u+d == (1+a)*r+(1-a)*l, "affine equation")
        rows.extend([(r, l, u, d), (r, l, d, u),
                     (-r, -l, -u, -d), (-r, -l, -d, -u)] * multiplicity)

    for j in range(1, m+1):
        add((t[j], -t[j], t[j-1], t[j+1]), 2)
    for row in modified:
        add(tuple(t[-1]*x for x in row), 1)
    for x in (t[1], t[m]):
        add((Q(0), Q(0), x, -x), 1)
    r, l, u, d = zip(*rows)
    require(len(r) == 8*m + 32, "cleared multiplicities")
    require(Counter(r) == Counter(l) == Counter(u) == Counter(d), "marginals")
    require(sum(r) == 0, "centering")
    require(sum((x-y)*(z-w) for x, y, z, w in rows) == 0, "orthogonality")
    h2 = sum((x-y)**2 for x, y in zip(r, l))/4
    c2 = sum((x+y)**2 for x, y in zip(r, l))/4
    k2 = sum((x-y)**2 for x, y in zip(u, d))/4
    r2 = sum(x*x for x in r)
    require(h2 > 0 and k2 == (1-a*a)*h2 and r2 == h2+c2, "normalization")
    require(r2 > h2, "no equality for 1/3")
    if m == 512:
        require(r2/h2 < Q(101, 100), "near-unit radius")
        # Constant rows +/-s add 2s^2 to r^2, leaving all distances unchanged.
        target = Q(3, 2)
        s2 = (target**2*h2-r2)/2
        require(s2 > 0 and (r2+2*s2)/h2 == target**2, "exact radius adjustment")
    return len(r)


if __name__ == "__main__":
    cubic_test()
    for m in (1, 8, 32, 128, 512):
        print(f"PASS radius construction M={m}, {radius_test(m)} rows")
    print("PASS at M=512, squared radius below 101/100 and adjustment to radius 3/2")
