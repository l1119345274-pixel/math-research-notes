"""Exact integer interval verification of Question 097. Run with Python 3."""
from math import factorial

# Costs are integer multiples of 1 / SCALE.
SCALE = 10**23
U, V = 20464604635458756405842, 20473844461317148884158
P, Q = 12725583638973314243879427722346, 10**31
M = 500
F = 10**56  # internal fixed point, directed outwards


def ceildiv(a, b):
    return -((-a) // b)


def lower_exp_minus(a, b):
    """Return floor(F times the 39th Taylor partial sum of exp(-a/b))."""
    assert 0 < a < b
    total = 0
    for j in range(40):
        total += (-a)**j * b**(39-j) * (factorial(39) // factorial(j))
    return total * F // (factorial(39) * b**39)


def upper_exp_minus(a, b):
    """Return ceil(F times the 40th Taylor partial sum)."""
    assert 0 < a < b
    total = 0
    for j in range(41):
        total += (-a)**j * b**(40-j) * (factorial(40) // factorial(j))
    return ceildiv(total * F, factorial(40) * b**40)


def exp_powers(cost, upper):
    x = upper_exp_minus(cost*Q, SCALE*P) if upper else lower_exp_minus(cost, SCALE)
    powers = [F]
    for _ in range(2*M):
        w = powers[-1]*x
        powers.append(ceildiv(w, F) if upper else w//F)
    return powers


def log_interval(a):
    """Bounds on F log(a/F) by the series for 2 atanh((a-F)/(a+F))."""
    assert F <= a < 32*F
    lo = F*(a-F)//(a+F)
    hi = ceildiv(F*(a-F), a+F)
    assert hi < F
    x, y = lo, hi
    l, h = 0, 0
    for j in range(1100):
        l += 2*x//(2*j+1)
        h += ceildiv(2*y, 2*j+1)
        x = x*lo*lo//(F*F)
        y = ceildiv(y*hi*hi, F*F)
    h += ceildiv(2*y*F*F, 2201*(F*F-hi*hi))
    return l, h


def update(table, z, a, b):
    # If two representatives have equal cost, either one suffices.
    c = U*a + V*b
    if z not in table or c < table[z][0]:
        table[z] = c, a, b


def solve():
    semigroup = sorted({4*a+5*b for a in range(2*M//4+1)
                        for b in range((2*M-4*a)//5+1)})
    sums = {}
    for i in semigroup:
        for j in semigroup:
            if i+j > 2*M:
                break
            update(sums, 71*i+72*j, i, j)

    # For differences, k[e] is a witnessed cost. Exact optimality is unnecessary.
    k = {}
    for a in semigroup:
        for b in semigroup:
            if a+b > M:
                break
            k[a-b] = min(k.get(a-b, M+1), a+b)
    diffs = {}
    for i, a in k.items():
        for j, b in k.items():
            if a+b <= M:
                update(diffs, 71*i+72*j, a, b)

    x, y = exp_powers(U, False), exp_powers(V, False)
    d_lo = sum(x[i]*y[j]//F for _, i, j in diffs.values())
    x, y = exp_powers(U, True), exp_powers(V, True)
    s_hi = sum(ceildiv(x[i]*y[j], F) for _, i, j in sums.values())
    ld = log_interval(d_lo)[0]
    ls = log_interval(s_hi)[1]
    gap = Q*ld - P*ls
    assert (len(diffs),len(sums))==(71989,68652)
    assert V*M<10**26 and 10**36*gap>270000*F*Q
    assert (2*P-Q)*10**31>12141814250959739291180415698854*P
    print("difference / sum labels", len(diffs), len(sums))
    print("D lower numerator", d_lo, "denominator", F)
    print("S upper numerator", s_hi, "denominator", F)
    print("log gap lower numerator", gap, "denominator", F*Q)
    if gap*10**33 <= 270*F*Q:
        raise ArithmeticError("certificate failed")
    print("PASS: C3e >", P, "/", Q)



def compare_ali():
    # A specific finite set from Sohaib Ali's PROOF3.md, commit aeb62133816d.
    from fractions import Fraction as R
    a,b=16081466450610438,16088727277398987
    N=10**30
    budget=122940603052782312010573486150015532681918837241
    digits=sorted({4*i+5*j for i in range(51) for j in range((200-4*i)//5+1)})
    def labels(sign):
        one={}
        for i in digits:
            for j in digits:
                z=i+sign*j
                one[z]=min(one.get(z,401),i+j)
        ans={}
        for i,x in one.items():
            for j,y in one.items():
                z=71*i+72*j
                w=a*x+b*y
                if z not in ans or ans[z][0]>w:ans[z]=w,x,y
        return ans
    def weights(T,lam,upper):
        def powers(c):
            e=lam*c
            op=upper_exp_minus if upper else lower_exp_minus
            t=op(e.numerator,e.denominator)
            v=[F]
            for k in range(400):v.append(ceildiv(v[-1]*t,F) if upper else v[-1]*t//F)
            return v
        A=powers(a);B=powers(b)
        return {z:(ceildiv(A[x]*B[y],F) if upper else A[x]*B[y]//F) for z,(_,x,y) in T.items()}
    u=R(12725583638973314,10**33)
    v=R(100000000000000013204726,10**40)
    diffs=labels(-1)
    sums=labels(1)
    assert (len(diffs),len(sums))==(52231,51373)
    LD=R(log_interval(sum(weights(diffs,u,True).values()))[1],F)+u*2*budget/N
    L=weights(sums,v,False)
    H=sum(weights(sums,v,True).values())
    counts={z:2*((N*t)//(2*H)) for z,t in L.items() if z}
    counts[0]=N-sum(counts.values())
    cost=sum(sums[z][0]*k for z,k in counts.items())
    assert counts[0]>0 and all(c>=0 and c%2==0 for c in counts.values())
    assert cost<=2*budget and sums[0][0]==0
    q0=R(counts[0],N)
    loss=q0*(q0*H/F-1)
    assert 0<=loss<R(11,10**26)
    # log(N+1) < 93 since N+1 < 10^31 and log(10) < 3.
    LS=R(log_interval(sum(L.values()))[0],F)+v*cost/N-loss-R(93*len(sums),N)
    cap=R(1272558363897331424337,10**21)
    assert LS>0 and cap*LS>LD
    assert 2*budget-cost==308911298986045206534672
    assert ceildiv(LD.numerator*10**32,LD.denominator)==643190752752598066434423938482601
    assert LS.numerator*10**32//LS.denominator==505431240719494396419870854519727
    assert R(P,Q)-cap>R(509,10**22)
    print('Ali comparison. Sum cost slack:',2*budget-cost,'nonzero types',sum(c>0 for c in counts.values()))
    print('Ali scaled logs, upper D and lower S, rounded outwards at 10^-32:')
    print(ceildiv(LD.numerator*10**32,LD.denominator),LS.numerator*10**32//LS.denominator)
    print('PASS: specific Ali set ratio <',cap.numerator,'/',cap.denominator)

if __name__ == "__main__":
    if not __debug__:raise RuntimeError("Do not disable assertions")
    solve()
    compare_ali()
