"""Integer-only lower bound on the nonconstant majorant of the Herglotz polynomial."""
from math import isqrt
from fractions import Fraction
t = Fraction('0.35589544544644026977793705041726582243816271212831369735641892883125988900904655')
r = Fraction('0.302825279490987594821834194063173855725667276911722753225750783793881399594300379284786863889666598813107083958064216025')
u,v = t.numerator,t.denominator
C,S,D = v*v-u*u, 2*u*v, v*v+u*u
assert C*C + S*S == D*D
scale = 10**440
N = 10**145
degree = 270
coeff = {(0,0):(scale,0)}
total = 0
rpower = scale
for d in range(1, degree+1):
    rpower = (rpower*r.numerator)//r.denominator
    for i in range(d+1):
        j = d-i
        x,y = coeff.get((i-1,j),(0,0))
        a,b = coeff.get((i,j-1),(0,0))
        p,q = coeff.get((i-1,j-1),(0,0))
        real = (C*(x+a))//D - p - (scale if i==j==1 else 0)
        imag = (C*(y+b)+(S*scale if d==1 else 0))//D - q
        coeff[i,j] = real,imag
        lower = max(0,isqrt(real*real+imag*imag)-2*4**d)
        total += lower*rpower*(N-i)*(N-j)//(N*N*scale)
print("lower bound for excess =", total-scale, "/", scale)
assert total > scale + scale//10**125
assert r < Fraction('0.302825279490987594821834194063173855726')-Fraction(1,10**42)

# Test the other published parameter at our smaller radius, with an upper tail.
def compare(t,r,maxd):
    u,v=t.numerator,t.denominator
    C,S,D=v*v-u*u,2*u*v,v*v+u*u
    coeff={(0,0):(scale,0)}
    acc=0
    w=scale
    for d in range(1,maxd+1):
        w=-(-w*r.numerator//r.denominator)
        for i in range(d+1):
            j=d-i
            x,y=coeff.get((i-1,j),(0,0))
            a,b=coeff.get((i,j-1),(0,0))
            m,n=coeff.get((i-1,j-1),(0,0))
            re=C*(x+a)//D-m-(scale if i==j==1 else 0)
            im=(C*(y+b)+(S*scale if d==1 else 0))//D-n
            coeff[i,j]=re,im
            acc+=-(-(isqrt(re*re+im*im)+1+2*4**d)*w//scale)
    return Fraction(acc,scale)+2*r**(maxd+1)*((maxd+2)-(maxd+1)*r)/(1-r)**2
old=Fraction('0.355895445446440269777937050417265822438107')
ref=compare(old,r,270)
print('038 old Herglotz majorant upper bound minus 1 (display only)',float(ref-1))
assert r < Fraction('0.302825279490987594821834194063173855725667276911722753225751')
assert ref < 1 - Fraction(1,10**81)
print('038 PASS. Also separated from old parameter using infinite tail.')
