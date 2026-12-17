"""Exact interval certificate for the two-law entropy inequality. Python 3, stdlib."""
from pathlib import Path
from fractions import Fraction
from collections import defaultdict
import json

unit = 10**105
def ceil(a,b):
    return (a+b-1)//b

def log_unit(a,b):
    assert b<=a<=2*b
    zlo = unit*(a-b)//(a+b)
    zhi = ceil(unit*(a-b),a+b)
    tlo,thi = zlo,zhi
    left,right = 0,0
    for j in range(125):
        left += 2*tlo//(2*j+1)
        right += ceil(2*thi,2*j+1)
        tlo = tlo*zlo*zlo//(unit**2)
        thi = ceil(thi*zhi*zhi,unit**2)
    right += ceil(2*thi*unit**2,251*(unit**2-zhi**2))
    return left,right
two = log_unit(2,1)
def information(w,P):
    n = 0
    while 2*w<=P:
        w *= 2
        n += 1
    lo,hi=log_unit(P,w)
    return lo+n*two[0],hi+n*two[1]

def entropy(law,P):
    tables=[defaultdict(int) for _ in range(5)]
    assert 70<len(law)<90 and sum(w for x,y,w in law)==P
    for x,y,w in law:
        assert type(w)==int and w>0 and type(x)==int and type(y)==int
        for m,a in zip(tables,(x,y,x+y,x+2*y,x-y)):
            assert abs(a)<=42
            m[a]+=w
    assert len(tables[4])==len(law)
    return [[sum(w*information(w,P)[j] for w in m.values()) for j in (0,1)] for m in tables]

data=json.loads(Path(__file__).with_name("004_data.json").read_text())
N,P=data['n'],data['P']
assert 0<N<P
A,B=entropy(data['A'],P),entropy(data['B'],P)
def mix(i,j):
    return N*A[i][j]+(P-N)*B[i][j]
bound=Fraction(mix(4,0),max(mix(i,1) for i in range(4)))
goal=Fraction('1.67489421130711623021689080542677732350600341673190316036968487496')
assert bound>goal
print('New entropy ratio floor * 10^78',bound.numerator*10**78//bound.denominator)
assert len(data['A'])==81 and len(data['B'])==79
from hashlib import sha256
raw=Path(__file__).with_name('004_Bronder.json').read_bytes()
assert sha256(raw).hexdigest()=='8099f6cc5766ec1075aee0525767f709d59ddfecbe499c6353ed7d9513b4ee08'
old=json.loads(raw)
# The original law masses are close to, but not exactly, 10^120.
a,b=old['points']
s,t=old['multiplicities']
U=sum(r[2] for r in a)
V=sum(r[2] for r in b)
L,R=entropy(a,U),entropy(b,V)
def old_mix(i,j):
    return s*V*L[i][j]+t*U*R[i][j]
old_upper=Fraction(old_mix(4,1),max(old_mix(i,0) for i in range(4)))
print('Reference ratio upper floor * 10^78',old_upper.numerator*10**78//old_upper.denominator)
assert goal-old_upper>Fraction(28,10**64)
print('PASS. Strict gain over pinned witness > 2.8e-63')
