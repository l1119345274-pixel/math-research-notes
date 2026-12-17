from flint import arb,ctx
from fractions import Fraction as F
# Arb gives rigorous enclosures. The high initial precision is for the tail moments.
if not __debug__: raise RuntimeError("Assertions required")
ctx.dps=270
pi=arb.pi()
M=256
J=96
r=[0]*(M+1)
for a in range(-16,17):
 for b in range(-16,17):
  if 0<a*a+b*b<=M:r[a*a+b*b]+=1
pairs=[(k,v) for k,v in enumerate(r) if v]
def moment(m):
 s=arb(m)
 beta=(s.zeta(arb(1)/4)-s.zeta(arb(3)/4))/4**m
 return 4*s.zeta()*beta-sum(arb(v)/(k**m) for k,v in pairs)
mom=[None]+[moment(j+1)*(-1)**(j+1) for j in range(1,J+1)]
ctx.dps=132
pi=arb.pi()
def jet(s):
 x=arb(s)
 assert abs(x)<=arb(16)
 f=d=e=arb(0)
 for k,v in pairs:
  u=1/(x+k)
  f+=v*x*u/k;d+=v*u**2;e-=2*v*u**3
 a=b=c=arb(0)
 for i in range(J,0,-1):
  a=a*x+mom[i]
  b=b*x+i*mom[i]
  if i>1:c=c*x+i*(i-1)*mom[i]
 err=arb('0 +/- 1e-105')
 return [(f+a*x+err)/pi,(d+b+err)/pi,(e+c+err)/pi]
def point(s):
 x=arb(s);g,h,j=jet(x)
 d=x**2*h/(g-x*h)
 y=1+d.log()
 t=(1+d/x)*g-d.log()-y.log()
 m=g/x-(1+1/y)/d
 u=(h-g/x)/x;v=j*(1+d/x)-2*d*u/x
 l=-u/v
 sec=(1+1/y+1/y**2)/d**2+u*l
 return d,t,m,l,sec
def ab(x):
    return arb(x.numerator)/x.denominator

def line(x):
    s=ab(x)
    if not x:return arb(0),jet(0)[1]
    if x<=16:g=jet(s)[0]
    else:g=s.log()+arb('0.823')+1/(pi*s)
    return g,g/s

def check_line(a,b,s):
    g,h=line(s)
    for d in (a,b):
        val=g+h*d-d.log()-(1+d.log()).log()
        assert val<arb('2.156225528154'), (a.str(15),b.str(15),str(s),val.str(24))

def grid(start,end,step):
    n=(end-start)/step
    assert n.denominator==1
    return [start+i*step for i in range(int(n))]
def cover(seq,a,b):
    lines=[line(s) for s in seq]
    now=a
    count=0
    for i,(g,h) in enumerate(lines):
        if i==len(lines)-1:
            nxt=b
        else:
            G,H=lines[i+1]
            assert h>H
            nxt=(G-g)/(h-H)
            if nxt<now:continue
            if nxt>b:nxt=b
        assert nxt>now
        check_line(now,nxt,seq[i])
        count+=1
        now=nxt
        if now is b:break
    assert now is b
    return count

def verify():
    # A global envelope for s >= 16 and a closed-form bound for delta >= exp(5).
    assert jet(16)[0]-arb(16).log()-1/(16*pi)<arb('0.82283')
    r=(-4*pi).exp()
    assert 8*r/(pi*(1-r)**2)<arb('0.00001')
    assert arb(5).exp()<149
    assert arb('1.823')+(arb(5).log()-arb('.177'))/5+arb(1)/50+arb(6)/(pi*25*arb(5).exp())<arb('2.14')
    # Unique solution for the stationarity equation in the core.
    left,right=F('8.18'),F('8.20')
    dl,dr=point(ab(left))[0],point(ab(right))[0]
    assert point(ab(left))[2]>0 and point(ab(right))[2]<0
    for i in range(200):
        s=arb(str(F('8.18')+F(2*i+1,20000)),str(F(1,20000)))
        assert s.contains(ab(left+F(i,10000))) and s.contains(ab(left+F(i+1,10000)))
        d,t,m,l,sec=point(s)
        assert l>0 and sec<0 and d>1
    # Outside the core, check both endpoints of each convex majorant.
    seq=grid(F(0),F(7),F('.1'))+grid(F(7),F('8.10'),F('.02'))+grid(F('8.10'),left,F('.002'))+[left]
    numl=cover(seq,arb(1),dl)
    seq=grid(right,F('8.30'),F('.002'))+grid(F('8.30'),F(9),F('.02'))+grid(F(9),F(16),F('.1'))+[F(16)*F(11,10)**i for i in range(45)]
    numr=cover(seq,dr,arb(149))
    print('outer cells',numl,numr)
    scale=10**99
    root=F('8.18930592760459679684798324552886138984570870556206232323057112371057662472')
    s=ab(root)
    for _ in range(2):
        d,t,m,l,sec=point(s)
        s=(s-m*l/sec).mid()
    i=int((s*scale).floor().unique_fmpz())
    assert point(arb(i)/scale)[2]>0 and point(arb(i+1)/scale)[2]<0
    mid=arb(2*i+1)/(2*scale)
    X=mid+arb(0,arb(1)/(2*scale))
    assert X.contains(arb(i)/scale) and X.contains(arb(i+1)/scale)
    d,t,m,l,sec=point(X)
    print('s',i,'/ 10^99 to next tick')
    print('delta',d.str(96),'L',t.str(96))
    low=F('2.156225528154212956122778645481081017276197628895305645140199072564676242349878621679492113')
    assert t>ab(low) and t<ab(low+F(1,10**90))
    print('PASS',len(str(low.numerator))-1)
if __name__=='__main__':verify()
