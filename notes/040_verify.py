"""An integer Bernstein certificate, including tail, for a quadratic-phase entire function."""
from fractions import Fraction as F
from math import comb, factorial
A = -1912057093895922681778155039927512633430
B = -2048974309808601184779911399056869747563
D = 10**40
N = 11
beta = F('0.58507881967451359318240387243937635')
rho = F(29,100)
assert (A*A+B*B)*rho.denominator**2 < D**2*rho.numerator**2
tail = 2*rho**((N+1)*(N+2)//2)/(1-rho**(N+2))
bound = 1/beta - tail
assert bound>0
def mul(x,y):
    return (x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0])
T = N*(N+1)//2
powers=[(1,0)]
for _ in range(T):
    powers.append(mul(powers[-1], (A,B)))
R=[[1]+[0]*N,[-3,4]+[0]*(N-1)]
for n in range(1,N):
    R.append([(4*R[n][i-1] if i else 0)-2*R[n][i]-R[n-1][i] for i in range(N+1)])
real,imag=[0]*(N+1),[0]*(N+1)
for n in range(N+1):
    j=n*(n+1)//2
    a,b=powers[j]
    c=D**(T-j)
    for i,x in enumerate(R[n]):
        real[i]+=a*x*c
        imag[i]+=b*x*c
degree=2*N+1
diff=[bound.numerator**2 * D**(2*T)] + [0]*degree
for i in range(N+1):
    for j in range(N+1):
        diff[i+j+1]-=4*bound.denominator**2*(real[i]*real[j]+imag[i]*imag[j])
scaled=[v*factorial(j)*factorial(degree-j) for j,v in enumerate(diff)]
control=[sum(scaled[j]*comb(i,j) for j in range(i+1)) for i in range(degree+1)]
def certify(b,depth=0):
    if min(b)>0:
        return 1,depth
    assert depth<125 and b[0]>0 and b[-1]>0
    l,r=[b[0]<<degree],[b[-1]<<degree]
    for i in range(1,degree+1):
        b=[x+y for x,y in zip(b,b[1:])]
        l.append(b[0]<<(degree-i))
        r.append(b[-1]<<(degree-i))
    a,u=certify(l,depth+1)
    b,v=certify(r[::-1],depth+1)
    return a+b,max(u,v)
print('leaves, depth',certify(control))
assert beta-F('0.585078819674513477028434145442')>F(116,10**18)
print('PASS. beta exceeds', beta)
# A strict upper bound on the *value* of the Ali reference function, at one angle.
x=F('0.638040014212835629403212496425974')
a=F(-191205709389592268177816,10**24)
b=F(-204897430980860118477991,10**24)
assert a*a+b*b<rho*rho
A0,B0=F(1),F(0)
s,t=F(0),F(0)
for j in range(N+1):
    poly=sum(v*x**i for i,v in enumerate(R[j]))
    s,t=s+A0*poly,t+B0*poly
    for _ in range(j+1):
        A0,B0=A0*a-B0*b,A0*b+B0*a
upper=F('0.58507881967451359318240373')
assert 4*x*(s*s+t*t)>(1/upper+tail)**2
assert beta-upper>F('1.42e-25')
print('040 reference beta is strictly below',upper)
