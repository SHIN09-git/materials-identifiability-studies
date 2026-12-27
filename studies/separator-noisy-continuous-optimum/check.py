"""Rational upper and lower certificates over the entire allowed thickness interval."""
from fractions import Fraction as F
from math import comb, prod, lcm

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

A = F(1, 4)
# Interior thickness settings, finite interior pore tilts, lower endpoint in 1e-14 units.
CASES = {
    3: ("0.6204968055040621653583",
        "0.2009646121485092015065 0.5308200486385875840341 1.385814790762498701813",
        5944436301224),
    4: ("0.5660546963207247908501 0.7698532092893769448334",
        "0.1662326519182264723198 0.3962743074297074287917 0.7992457838180494340485 "
        "1.868578211551397013993", 2871801224232),
    5: ("0.5416351940699360436433 0.6681306146635561086766 0.8656526295018356087776",
        "0.1427955367872405791208 0.3227747343298969773627 0.5882509609305870449465 "
        "1.062885190868376726616 2.355774292477662519372", 1395562571988),
    6: ("0.5286244429801268233154 0.6149969467181580645855 0.7552793782161814704691 "
        "0.9172857769615126053299",
        "0.1254792672598158196561 0.274652290155810932033 0.4740877674819736037419 "
        "0.7738540760308584961827 1.319968907381792262035 2.838966921054946515161",
        680835996082)
}


def read(x, y):
    return x*x/(x*x+y*y)


def rule(exponent):
    """Return exact thickness ratios, offset and linear prediction coefficients."""
    nodes = [F(1,2), *map(F, CASES[exponent][0].split()), F(1)]
    assert all(u < v for u,v in zip(nodes,nodes[1:]))
    base = prod((A-r)/(A+r) for r in nodes)
    coeffs = [-base * prod((r+s)/(r-s) for s in [A]+nodes if s != r) for r in nodes]
    return nodes, base/2, coeffs


def solve(rows, rhs):
    aug = [list(map(F, row)) + [F(val)] for row,val in zip(rows,rhs,strict=True)]
    for i in range(len(aug)):
        k = next(k for k in range(i,len(aug)) if aug[k][i])
        aug[i], aug[k] = aug[k], aug[i]
        pivot = [x/aug[i][i] for x in aug[i]]
        for k in range(len(aug)):
            if k != i:
                aug[k] = [x - aug[k][i]*y for x,y in zip(aug[k],pivot)]
        aug[i] = pivot
    return [row[-1] for row in aug]


def witness(exponent):
    """Return tilt nodes and signed half-difference of probabilities."""
    nodes, _, _ = rule(exponent)
    y = [F(1,10**12), *map(F,CASES[exponent][1].split()), F(10**12)]
    assert len(y) == len(nodes)+2 and min(y)>0
    m = len(y)
    signs = [(-1)**j for j in range(m)]
    rows = [signs, [1]*m]+[[read(x,r) for r in y] for x in nodes]
    eps = F(1,10**exponent)
    rho = solve(rows,[1,0]+[s*eps for s in signs[:-2]])
    assert all(z*s>0 for z,s in zip(rho,signs)) and sum(rho) == 0
    assert sum(abs(z) for z in rho) == 1
    for i,x in enumerate(nodes):
        assert sum(z*read(x,r) for z,r in zip(rho,y)) == signs[i]*eps
    return y, rho


def polynomial(tilts):
    """Product of t+y^2 in t=x^2."""
    p = [F(1)]
    for y in tilts:
        p = [a*y*y + b for a,b in zip(p+[0],[0]+p)]
    return p


def positive(poly):
    """Strict positivity on [1/4,1] by Bernstein subdivision."""
    n = len(poly)-1
    a,h = F(1,4),F(3,4)
    u = [sum(poly[k]*comb(k,j)*a**(k-j)*h**j for k in range(j,n+1))
         for j in range(n+1)]
    bern = [sum(u[j]*F(comb(k,j),comb(n,j)) for j in range(k+1)) for k in range(n+1)]
    den = lcm(*(z.denominator for z in bern))
    pending = [([int(z*den) for z in bern],0)]
    leaves = 0
    while pending:
        coeffs, depth = pending.pop()
        if min(coeffs)>0:
            leaves += 1
            continue
        assert depth < 80 and coeffs[0]>0 and coeffs[-1]>0
        left,right = [],[]
        while coeffs:
            left.append(coeffs[0] << (len(coeffs)-1))
            right.append(coeffs[-1] << (len(coeffs)-1))
            coeffs = [x+y for x,y in zip(coeffs,coeffs[1:])]
        pending += [(left,depth+1),(right[::-1],depth+1)]
    return leaves


def certify(k):
    nodes, offset, weights = rule(k)
    eps = F(1,10**k)
    upper = abs(offset)+eps*sum(map(abs,weights))
    y, rho = witness(k)
    # Tiny mixing with a common positive tilt leaves strict margin at every reading.
    keep = 1 - F(1,10**16)
    denominator = polynomial(y)
    numerator = [F(0)] * len(denominator)
    for j,z in enumerate(rho):
        term = [0]+polynomial(y[:j]+y[j+1:])
        numerator = [a+z*b for a,b in zip(numerator,term)]
    boxes = [positive([eps*q + sign*keep*p for p,q in zip(numerator,denominator)])
             for sign in (1,-1)]
    lower = keep * sum(z*read(A,r) for z,r in zip(rho,y))
    start = CASES[k][2]
    assert F(start,10**14) < lower <= upper < F(start+1,10**14)
    print(f"error cap 1e-{k}, {len(nodes)} reads, boxes {boxes}, "
          f"minimax in ({start},{start+1}) x 1e-14")


if __name__ == "__main__":
    for exponent in CASES:
        certify(exponent)
