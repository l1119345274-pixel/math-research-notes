"""Exact autocorrelation certificate. Run with Python 3, with 062_profile.json beside it."""
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from math import comb, factorial, gcd
from pathlib import Path
import json

PROFILE_HASH = "1e82f60851d7392254b432b2e2d0240bf6282a195ba122f45c4e52c450fc834e"
S = Fraction(1, 2**220)
MARGIN = Fraction(1, 2**136)


def lcm(a, b):
    return a // gcd(a, b) * b


def shift(coeffs, step):
    """Coefficients of P(x + step) in increasing powers of x."""
    n = len(coeffs)
    powers = [step**i for i in range(n)]
    return [sum(coeffs[k] * comb(k, j) * powers[k-j] for k in range(j, n))
            for j in range(n)]


def bernstein(coeffs, step):
    """Bernstein coefficients of P(step*x) times n!."""
    n = len(coeffs)-1
    scaled = [c * factorial(j) * factorial(n-j) * step**j for j, c in enumerate(coeffs)]
    return [sum(scaled[j] * comb(i, j) for j in range(i+1)) for i in range(n+1)]


def certify(b, depth=0):
    if min(b) >= 0:
        return 1
    if b[0] < 0 or b[-1] < 0 or depth >= 120:
        raise ArithmeticError("unresolved Bernstein interval")
    # de Casteljau subdivision at 1/2; scale both child vectors by 2^n.
    n = len(b)-1
    left, right = [b[0] << n], [b[-1] << n]
    for i in range(1, n+1):
        b = [x+y for x, y in zip(b, b[1:])]
        left.append(b[0] << (n-i))
        right.append(b[-1] << (n-i))
    return certify(left, depth+1) + certify(right[::-1], depth+1)


def whole(x):
    if x.denominator != 1:
        raise ArithmeticError("inexact integer conversion")
    return x.numerator


def split(control):
    n=len(control)-1
    left=[control[0]<<n]
    right=[control[-1]<<n]
    for i in range(1,n+1):
        control=[x+y for x,y in zip(control,control[1:])]
        left.append(control[0]<<(n-i))
        right.append(control[-1]<<(n-i))
    return left,right[::-1]

def variation(control):
    signs=[1 if u>0 else -1 for u in control if u]
    assert signs
    return sum(u!=v for u,v in zip(signs,signs[1:]))

def record_piece(d,width,scale,depth,runs):
    # Integrate the derivative on one subinterval with no sign variation.
    assert variation(d)==0 and d[0] and d[-1]
    sign=1 if d[0]>0 else -1
    # Original Bernstein coefficients scaled by 56!, 2^(56*depth).
    # Width is (initial integer width)/2^depth. Average of 57 coefficients.
    rise=Fraction(abs(sum(d))*width,(scale*factorial(57))<<(57*depth))
    if runs and sign==runs[-1][0]:
        runs[-1]=(sign,max(runs[-1][1],rise))
    else:
        runs.append((sign,rise))

def isolate(d,width,scale,depth,runs):
    # Count simple roots in this open dyadic interval using Descartes.
    assert d[0] and d[-1] and depth<=125
    v=variation(d)
    if v==0:
        record_piece(d,width,scale,depth,runs)
        return 0,depth
    if v==1:
        # Find a nonempty interval of fixed derivative sign at either end.
        for side in (0,1):
            child=d
            j=depth
            while variation(child)>0:
                child=split(child)[side]
                j+=1
                assert j<=125
            record_piece(child,width,scale,j,runs)
        return 1,depth
    left,right=split(d)
    a,x=isolate(left,width,scale,depth+1,runs)
    b,y=isolate(right,width,scale,depth+1,runs)
    return a+b,max(x,y)

def shape(poly,width,scale,runs):
    d=bernstein([i*poly[i] for i in range(1,len(poly))],width)
    if not any(d):return 0,0,0,0
    roots,maxdepth=isolate(d,width,scale,0,runs)
    return roots,maxdepth,1 if d[0]>0 else -1,1 if d[-1]>0 else -1


def solve():
    raw = Path(__file__).with_name("062_profile.json").read_bytes()
    if sha256(raw).hexdigest() != PROFILE_HASH:
        raise ValueError("unexpected source data")
    data = json.loads(raw)
    T = Fraction(data["T"])
    assert S == Fraction(data["s"])
    old_raw=Path(__file__).with_name("062_reference.json").read_bytes()
    assert sha256(old_raw).hexdigest()=="0982b66574487a1e8e20c1991bd4d1de863c1498bdc0a793b83a2a49ca7db910"
    ref=json.loads(old_raw)
    assert (Fraction(ref["T"])-Fraction(ref["margin"]))/(1+Fraction(ref["M"]))**2==Fraction(data["old_bound"])==Fraction(ref["bound"])
    pieces = [(-S/2, S/2, [1/S])]
    for aa, bb, cs in data["pieces"]:
        a, b = Fraction(aa), Fraction(bb)
        if a == 1:
            assert b == 1 + S/2
        pieces.append((a, b, list(map(Fraction, cs))))
    t1=Fraction(data["t1"])
    assert pieces[1][0]==t1 and all(pieces[i][1]==pieces[i+1][0] for i in range(1,len(pieces)-1))
    D = K = 1
    for a, b, c in pieces:
        D = lcm(lcm(D, a.denominator), b.denominator)
    for a, b, c in pieces:
        for i, v in enumerate(c):
            K = lcm(K, (v/D**i).denominator)

    # H(x) = K f(x/D), with integer knots and integer local coefficients.
    jumps = defaultdict(lambda: [0]*29)
    mass = Fraction(0)
    for a, b, c in pieces:
        A, B = whole(a*D), whole(b*D)
        if A >= B or len(c) > 29:
            raise ValueError("bad piece")
        coeffs = [whole(v*K/D**i) for i, v in enumerate(c)]
        certify(bernstein(coeffs, B-A))
        mass += sum(Fraction(v*(B-A)**(i+1), i+1)
                    for i, v in enumerate(coeffs)) / K / D
        for i, v in enumerate(coeffs):
            jumps[A][i] += v*factorial(i)
        for i, v in enumerate(shift(coeffs, B-A)):
            jumps[B][i] -= v*factorial(i)

    # Local polynomial changes of 57! times the autocorrelation of H.
    changes = defaultdict(lambda: [0]*58)
    for x, f in jumps.items():
        for y, g in jumps.items():
            poly = changes[y-x]
            for i, v in enumerate(f):
                if v:
                    for j, w in enumerate(g):
                        if w:
                            degree = i+j+1
                            poly[degree] += ((-1)**(i+1) * v*w *
                                             (factorial(57)//factorial(degree)))
    changes.setdefault(0, [0]*58)
    changes.setdefault(D, [0]*58)
    scale = K*K*D*factorial(57)
    cutoff = whole((T-MARGIN)*scale)
    lo=1-5*t1
    hi=2*t1
    ids=[8,11,14,17,20,23,27,30,34,37]
    pts=[whole((lo+(hi-lo)*Fraction(i,64))*D) for i in ids]
    checks=0
    shapes,runs=[],[]
    changes.setdefault(whole(t1*D), [0]*58)
    knots=sorted(changes)
    poly = [0]*58
    cells = leaves = upper_cells = 0
    for a, b in zip(knots, knots[1:]):
        poly = [v+w for v, w in zip(poly, changes[a])]
        if 0 <= a < D:
            for i,p in enumerate(pts,1):
                if a<=p<b:
                    z=0
                    for c in reversed(poly):z=z*(p-a)+c
                    assert ((-1)**(i-1))*(Fraction(z,scale)-T)>Fraction(2,10**43)
                    checks+=1
            test = poly.copy()
            test[0] -= cutoff
            leaves += certify(bernstein(test, b-a))
            if a>=t1*D:
                high=[-x for x in poly]
                high[0]+=whole((T+MARGIN)*scale)
                certify(bernstein(high,b-a))
                upper_cells+=1
            shapes.append(shape(poly,b-a,scale,runs))
            cells += 1
        poly = shift(poly, b-a)
    if any(v+w for v, w in zip(poly, changes[knots[-1]])):
        raise ArithmeticError("correlation must vanish beyond the last knot")
    nonempty=[(j+1,s[0]) for j,s in enumerate(shapes) if s[0]]
    roots=sum(s[0] for s in shapes)
    turns=[i for i,(p,q) in enumerate(zip(shapes,shapes[1:]),1) if p[3]*q[2]<0]
    assert roots==114 and len(turns)==10
    assert all(s[2] for s in shapes[:37]) and not any(s[2] for s in shapes[37:])
    assert len(runs)==125 and runs[0][0]==-1 and runs[-1][0]==-1
    floor=min(e for sign,e in runs)
    assert floor>Fraction(47,10**75)
    assert nonempty==[(11,17),(12,12),(18,18),(19,11),(25,17),(26,11),(32,28)]
    assert turns==[10,12,14,15,19,21,24,28,29,32]
    assert max(s[1] for s in shapes)==8
    print('interval index and root count',nonempty)
    print('interior roots, max depth',roots,max(s[1] for s in shapes))
    print('knots changing sign after intervals',turns)
    print('monotone runs and minimum certified change (display only)',len(runs),float(floor))
    print('smallest five changes',sorted((float(e),j+1) for j,(_,e) in enumerate(runs))[:5])
    assert checks==10 and mass<Fraction(5,2)
    print("upper cells",upper_cells,"alternating rigorous signs",checks)
    bound = (T-MARGIN)/mass**2
    old = Fraction(data["old_bound"])
    target = Fraction("0.410378195722515456620959705443425185743803")
    if bound <= target or bound-old <= Fraction(4034, 10**35):
        raise ArithmeticError("lower bound not reached")
    print("lag cells and certified leaves", cells, leaves)
    print("value times 10^50, rounded down", (bound*10**50).__floor__())
    print("gain times 10^50, rounded down", ((bound-old)*10**50).__floor__())
    print("PASS: C1c > 0.410378195722515456620959705443425185743803")


if __name__ == "__main__":
    solve()
