"""Arithmetic checks and small examples only. The general assertions use the written proofs."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, isqrt

if not __debug__:
    raise RuntimeError('Keep Python assertions enabled')

def check020():
    def norm(x,y): return x*x+x*y+y*y
    a=[(i,j) for i in range(-4,5) for j in range(-4,5) if norm(i,j)<=9]
    assert len(a)==37 and {norm(*p) for p in a if norm(*p)<=4}=={0,1,3,4}
    near=[v for v in a if norm(*v)==1]
    for i,j in a:
        if 1<=norm(i,j)<=4:
            pts=[v for v in near if norm(v[0]-i,v[1]-j)==1]
            assert len(pts)==1+(norm(i,j)<4)
    assert 74*(F(1,18)+F(1,1024))**2<F(1,4)
    assert 1-F(17321,20000) > F(22,7*6*4) and 17321**2>3*10000**2
    print('020 lattice intersection lists, small-angle packing and chord constants OK')

def check026():
    assert 1-F(22,140)**2/2>F(98765,100000)
    assert (32*98765**2)**10000 > 20**483*(27*100000**2)**10000
    assert 32**20000>27**20000*4**2451
    for q in [3,5,7,11,13,17,19,23,29,31,37,41]:
        n=3*q-1
        k=n//2
        assert [i for i in range(k) if (k-i)%q==0]==[k-q]
        assert comb(n,k)*(n+1)>=2**n
        assert sum(comb(n,j) for j in range(q))**3*2**(2*n)<=3**(3*n)
    print('026 integer exponent inequality, sample intersection layers OK')

def check048():
    def mul(z,w):return (z[0]*w[0]-z[1]*w[1],z[0]*w[1]+z[1]*w[0])
    def power(z,n):
        out=(1,0)
        for _ in range(n):out=mul(out,z)
        return out
    def valuation(x):
        assert x!=0
        n=0
        while x%3==0:x//=3;n+=1
        return n
    roots=[mul((10**((9-i)//2),0),power((1,3),i)) for i in [1,3,5,7,9]]
    assert len(set(roots+[(x,-y) for x,y in roots]))==10
    assert all(x*x+y*y==10**9 for x,y in roots)
    z=[(1,0)]*5
    for n in range(244):
        f=sum(y for x,y in z)
        assert f+3**n and (n==0 or valuation(f)==1+valuation(n))
        z=[mul(x,y) for x,y in zip(z,roots)]
    print('048 example, Gaussian integer checks for indices 0 through 243 OK')

def check049(d):
    A=range(1,d+1);B=range(d+1,2*d+1);C=range(2*d+1,3*d+1)
    pos=[frozenset(part) for part in [A,B,C]]
    neg={frozenset((-a,-b,-c)) for a,b,c in product(A,B,C)}
    count=0
    def resolve(u,v,x):
        nonlocal count
        count+=1
        assert x in u and -x in v
        clause=(u-{x})|(v-{-x})
        assert all(-z not in clause for z in clause)
        return clause
    goal=pos[0]
    for a in A:
        out=pos[1]
        for b in B:
            cl=pos[2]
            for c in C:
                left=frozenset((-a,-b,-c))
                assert left in neg
                cl=resolve(cl,left,c)
            assert cl=={-a,-b}
            out=resolve(out,cl,b)
        goal=resolve(goal,out,a)
    assert not goal and count==d**3+d**2+d
    print('049 verified binary resolution steps',d,count)

def check055():
    y=F(157,50)
    assert 20/y+2*y-y*y-25/y**2>0
    assert 2-4+F(10,8)<0
    for r in (0,1,2,3,100):
        for a in (F(1),F(2),F(41,20),F(21,10),F(107,50)):
            u=r*(r+1)+a*(1-a)+(r+a)*a
            v=(r+a)*a+(r+a+1)
            t=(r+a+1)-(r+a+1)*(r+a+2)
            assert u==(r+a)*(r+1) and v==(r+a)*(a+1)+1 and u+v+t==0
    print('055 tail determinant and two-step coefficients OK')

def check089():
    # Diagonal two-particle example g=1, J=2, all nonempty supports in a 12-site interval.
    energies=[]
    for mask in range(1,1<<12):
        e=mask.bit_count()+2*sum((((mask<<2)>>i)&7).bit_count()==1 for i in range(14))
        energies.append((e,mask.bit_count()))
    assert min(energies)==(6,2) and min(e for e,k in energies if k==1)==7
    print('089 first example, all 4095 nonempty configurations of length 12 OK')

def check061_063():
    def conv(v):
        a=[0]*(2*len(v)-1)
        for i,u in enumerate(v):
            for j,w in enumerate(v):a[i+j]+=u*w
        return a
    checked=0
    for n in range(1,6):
        for v in product((-2,-1,0,1,2), repeat=n):
            if sum(v)==0:continue
            for positive in [True,False]:
                if positive:
                    if min(v)<0: continue
                    t,g,loss=F(1,4*n),F(3,5*n),F(1,100*n*n)
                else:
                    r=isqrt(isqrt(2*n-1))+1
                    t,g,loss=F(1,16*n*r),F(1,4*n*r),F(11,4096*n*n*r*r)
                b=[w*(1+s*t*(1-g*i)) for i,w in enumerate(v) for s in (1,-1)]
                assert sum(b)==2*sum(v) and (not positive or min(b)>=0)
                assert max(map(abs,conv(b)))<=2*(1-loss)*max(map(abs,conv(v)))
                checked+=1
    print('061/063 checked exact subdivisions on',checked,'small signed or nonnegative arrays')

if __name__=='__main__':
    check020();check026();check048()
    for d in (2,3,4,5,10):check049(d)
    check055();check089();check061_063()
