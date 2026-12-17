"""Check the nonuniform 3x3-core FEI construction using integers only (Python 3)."""
from collections import Counter
from itertools import product
from functools import lru_cache

F = 1 << 220


def divup(x, y):
    return -((-x)//y)


def log_scaled(num, den):
    """Enclose F ln(num/den) for 1 <= num/den <= 2."""
    assert den <= num <= 2*den
    a, b = num-den, num+den
    l, h = F*a//b, divup(F*a, b)
    x, y = l, h
    lo = hi = 0
    for j in range(82):
        lo += 2*x//(2*j+1)
        hi += divup(2*y, 2*j+1)
        x = x*l*l//(F*F)
        y = divup(y*h*h, F*F)
    hi += divup(2*y*F*F, 165*(F*F-h*h))
    return lo, hi


LOG2_LO, LOG2_HI = log_scaled(2, 1)


@lru_cache(None)
def phi_point(a):
    """Enclose F times -(a/F)^2 log2((a/F)^2), given a >= 0."""
    if a == 0:
        return 0, 0
    k = F.bit_length()-a.bit_length()
    lo, hi = log_scaled(a << k, F)
    # -log2(a/F) = k - log2((a << k)/F)
    l = k*F-divup(hi*F, LOG2_LO)
    h = k*F-lo*F//LOG2_HI
    return 2*a*a*l//(F*F), divup(2*a*a*h, F*F)


class Ball:
    """[l/F,h/F] with outward rounding at every operation."""
    def __init__(self, l, h=None):
        self.l = l
        self.h = l if h is None else h
        assert self.l <= self.h

    def __add__(self, other):
        return Ball(self.l+other.l, self.h+other.h)

    def __sub__(self, other):
        return Ball(self.l-other.h, self.h-other.l)

    def __mul__(self, other):
        p = [a*b for a in (self.l, self.h) for b in (other.l, other.h)]
        return Ball(min(p)//F, divup(max(p), F))

    def times(self, n):
        return Ball(min(n*self.l, n*self.h), max(n*self.l, n*self.h))

    def over(self, n):
        assert n > 0
        return Ball(self.l//n, divup(self.h, n))


def val(n):
    return Ball(n*F)


def phi(z):
    # phi is even and increasing on [0, 1/2].
    a = 0 if z.l <= 0 <= z.h else min(abs(z.l), abs(z.h))
    b = max(abs(z.l), abs(z.h))
    assert 2*b <= F
    return Ball(phi_point(a)[0], phi_point(b)[1])


def spectrum():
    cells = list(product(range(3), repeat=2))

    def mask(points):
        return sum(1 << cells.index(p) for p in points)

    axes = [mask(p for p in cells if p[i] == c) for i in range(2) for c in range(3)]
    diags = [mask((i,j) for i,j in cells if (i+d*j)%3 == c)
             for d in (1,2) for c in range(3)]
    core = [int(any(x&m == m for m in axes))-int(any(x&m == 0 for m in diags))
            for x in range(512)]
    assert core.count(1) == core.count(-1) == 247
    edges = []
    for i,j in cells:
        l = mask((a,b) for a,b in cells if a != i and b != j)
        edges.append((l, l + (1 << (3*i+j))))
    zeros = {x for x in range(512) if not core[x]}
    assert zeros == {x for e in edges for x in e}
    assert all(sum((x ^ (1 << j)) in zeros for j in range(9)) == 1 for x in zeros)
    for j in range(9):
        assert sum(c * (1 if x & (1 << j) else -1)
                   for x,c in enumerate(core)) == 114
    freq = Counter()
    for s in range(512):
        signs = [(-1)**bin(x&s).count("1") for x in range(512)]
        a = sum(sign*c for sign,c in zip(signs, core))
        changes = [signs[h]-signs[l] for l,h in edges]
        freq[a, sum(changes[1:]), changes[0]] += 1
    return freq


FREQ = spectrum()
ZERO = val(0)
J = val(133).over(128)


def core_entropy(m, z):
    out = ZERO
    for (a, b, c), count in FREQ.items():
        out = out + phi((val(a)+m.times(b)+z.times(c)).over(512)).times(count)
    return out


def side(m, h):
    return (val(1)-m*m).times(16) + h - phi(m)


def node(X, Y):
    """Eight ordinary edges use X, the marked edge uses Y."""
    m, h, j = X
    z, g, k = Y
    p = (val(57)+z).over(256)
    energy = core_entropy(m,z) + (side(m,h).times(8)+side(z,g)).over(256)
    return p, energy, J + (j.times(8)+k).over(256)


def stack(A, B):
    """Three copies of A above B, with the marked core input connected."""
    p, h, j = A
    z, g, k = B
    for _ in range(3):
        z, g, k = p*z, h+p*g, j+p*k
    return z, g, k


def run():
    # Blank denotes a fresh dictator whose marked dummy input is ignored.
    blank = (ZERO, ZERO, ZERO)
    base = node(blank, blank)
    Q = stack(base, base)
    for _ in range(20):
        A = node(Q, Q)
        Q = stack(A, A)
    A = node(Q, Q)
    _, g, k = node(Q, blank)
    # Here we mark the actual auxiliary dictator instead of the core input.
    T = (val(1).over(256), g, k)
    for _ in range(2):
        T = stack(A, node(Q, T))
    _, h, j = node(T, T)
    assert j.l > 0
    den = 10**36
    low = h.l*den//j.h
    high = divup(h.h*den, j.l)
    print("H/(I-1) certified enclosure", low, high, "over", den)
    if low <= 6521851167347822924*10**18:
        raise ArithmeticError("claimed lower bound failed")
    print("PASS: monotone FEI constant > 6.521851167347822924")


if __name__ == "__main__":
    run()
