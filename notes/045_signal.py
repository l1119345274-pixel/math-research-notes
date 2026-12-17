"""A finite gate calculation for 045. Uses the conditional mean core of Gu,
the three successive recursions of Kawane and independent second-order boxes.
The notation, proof of sufficiency and checks on marker entropy are in 045.md.
"""
from functools import lru_cache
from collections import Counter
from flint import arb,ctx
ctx.prec=168
one=arb(1)
zero=arb(0)
log2=arb(2).log()
il=1/log2
def f(a,b=1):return arb(a)/b
def lg(a):return a.log()*il
# x = c + d t + E(t) t^2   for |t| <= rho. Boxes are outward rounded.
class J:
    __slots__=('c','d','e')
    def __init__(self,c,d=zero,e=zero):
        self.c,self.d,self.e=c,d,e
    def __neg__(x):return J(-x.c,-x.d,-x.e)
    def __add__(x,y):
        if isinstance(y,J):return J(x.c+y.c,x.d+y.d,x.e+y.e)
        return J(x.c+y,x.d,x.e)
    __radd__=__add__
    def __sub__(x,y):
        if isinstance(y,J):return J(x.c-y.c,x.d-y.d,x.e-y.e)
        return J(x.c-y,x.d,x.e)
    def __rsub__(x,y):return J(y-x.c,-x.d,-x.e)
    def __mul__(x,y):
        if isinstance(y,J):
            return J(x.c*y.c,x.c*y.d+x.d*y.c,x.c*y.e+x.e*y.c+x.slope()*y.slope())
        return J(x.c*y,x.d*y,x.e*y)
    __rmul__=__mul__
    def slope(x):return x.d+box*x.e
    def iv(x):return x.c+box*x.slope()
    def __repr__(x):return x.iv().str(13)
def sq(x):return x*x
def logm(x):
    r=x.iv()
    assert r>0
    t=x.slope()/r
    return J(lg(x.c),x.d*il/x.c,(x.e/x.c-t*t/2)*il)
def hval(x):
    if x.is_zero():return zero
    if x>0 or x<0:return -x*x*lg(x*x)
    a=abs(x).upper()
    assert a<f(1,2)
    return arb(0,(-a*a*lg(a*a)).upper())
def h(x):
    r=x.iv()
    if not (r>0 or r<0):
        return J(hval(r))
    L=lg(abs(x.c))
    der=-2*x.c*(2*L+il)
    return J(-2*x.c*x.c*L,der*x.d,der*x.e-(2*lg(abs(r))+3*il)*sq(x.slope()))
Z=J(zero)
U=(1,2,3,6)
V=(4,5,7,8)
# Core geometry: s[i,j] are the prescribed labels, with a free bit at i.
def signs(i,j):
    if i==j:return 0
    return -1 if i//3==j//3 or i%3==j%3 else 1
def walsh(vals):
    a=vals.copy()
    for i in range(9):
        m=1<<i
        for j in range(512):
            if not j&m:a[j],a[j+m]=a[j]+a[j+m],a[j+m]-a[j]
    return a
def geom():
    vals=[]
    for s in range(512):
        x=[2*((s>>j)&1)-1 for j in range(9)]
        pos=any(all(x[j]>0 for j in range(9) if k(j)==r)
                for k in (lambda j:j//3,lambda j:j%3) for r in range(3))
        neg=any(all(x[j]<0 for j in range(9) if (j//3+a*(j%3))%3==r)
                for a in (1,2) for r in range(3))
        assert not (pos and neg)
        vals.append(int(pos)-int(neg))
        assert sum(all(j==i or x[j]==signs(i,j) for j in range(9)) for i in range(9))==int(not pos and not neg)
    assert vals.count(1)==vals.count(-1)==247
    for s,y in enumerate(vals):
        for i in range(9):
            if s&(1<<i):continue
            assert y<=vals[s+(1<<i)]
            if y==vals[s+(1<<i)]==0:
                assert all(j==i or 2*((s>>j)&1)-1==signs(i,j) for j in range(9))
    w=walsh(vals)
    assert all(c%2==0 for c in w)
    assert all(w[1<<j]==114 for j in range(9))
    return [a//2 for a in w]
L=geom()
q=f(1,256)
def ech(i,s):
    x=1
    for j in range(9):
        if i!=j and s&(1<<j):x*=signs(i,j)
    return x
sign_table=[[ech(i,s) for s in range(512)] for i in range(9)]
# Share exactly equal algebraic subexpressions in the biased Walsh expansion.
@lru_cache(None)
def plan(group,uniform):
    n=max(group)+1
    vals={}
    fac={}
    ids=[]
    def intern(book,x):
        if x not in book:book[x]=len(book)
        return book[x]
    for s in range(512):
        a=[0]*(2*n)
        for i,k in enumerate(group):
            a[2*k+((s>>i)&1)]+=sign_table[i][s]
        ids.append(intern(vals,(L[s],tuple((j,t) for j,t in enumerate(a) if t))))
    ops=[]
    for j,k in enumerate(group):
        if uniform[k]:continue
        cache={}
        for s in range(512):
            if s&(1<<j):continue
            pair=(ids[s],ids[s+(1<<j)])
            if pair not in cache:
                cache[pair]=len(vals)+len(ops)
                ops.append((*pair,k))
            ids[s]=cache[pair]
    weights=[]
    for s in range(1,512):
        idx=tuple(sorted(k for j,k in enumerate(group) if s&(1<<j) and not uniform[k]))
        weights.append((ids[s],intern(fac,idx)))
    pivs=[ids[1<<j] for j in range(9)]
    epat=Counter((k,tuple(sorted((group[j],signs(i,j)) for j in range(9) if j!=i))) for i,k in enumerate(group))
    return list(vals),ops,ids[0],pivs,list(fac),Counter(weights),epat
# An edge entry is (intercept, marker probability, psi, derivative on signals,
# classic flag). "classic" uses Gu's lower bound for private entropy.
def node(pattern,wires,edges):
    x=[w[0] for w in wires]
    vv=[1-sq(y) for y in x]
    lv=[logm(v) for v in vv]
    pc,steps,iz,ip,patterns,counts,epat=plan(pattern,tuple(y is Z for y in x))
    args=[z for e in edges for z in e[:2]]
    a=[(sum((args[j]*v for j,v in comb),Z)+l)*q for l,comb in pc]
    for i,j,k in steps:a.append(a[i]+x[k]*a[j])
    z=a[iz]
    piv=[a[i] for i in ip]
    wt=[]
    for t in patterns:
        v=J(one); l=Z
        for i in t:v=v*vv[i];l=l+lv[i]
        wt.append((v,l))
    g=1-sq(z)
    psi=g*(logm(g)+C)
    H={}
    for (id0,id1),n in counts.items():
        if id0 not in H:H[id0]=h(a[id0])
        w,l=wt[id1]
        psi=psi+(H[id0]-sq(a[id0])*l)*w*n
    lam=Z
    for j,k in enumerate(pattern):
        psi=psi+piv[j]*(wires[k][1]-vv[k]*C)
        lam=lam+piv[j]*wires[k][2]
    logp=[]
    for y in x:
        pp=logm(1+y);nn=logm(1-y)
        ent=((1+y)*pp+(1-y)*nn)*f(1,2)
        logp.append({1:pp+ent,-1:nn+ent})
    for (i,pat),n in epat.items():
        Q=J(q); ex=J(arb(16))
        for j,s in pat:
            if x[j] is Z:continue
            Q=Q*(1+x[j]*s)
            ex=ex-logp[j][s]
        t,m,p,r,classic=edges[i]
        if classic:
            assert abs(x[i].iv())<f(1,1000)
            val=p-C*(1-m)-h(m)-sq(x[i])*f(1,30)+(1-sq(m))*ex
        else:
            v=vv[i]
            u=1-sq(t+x[i]*m)
            val=p-u*logm(u)-v*(h(m)-sq(m)*lv[i])-(u-v*m)*C+(u-v*sq(m))*ex
        psi=psi+Q*val*n
        lam=lam+Q*r*n
    return (z,psi,lam),piv
def base(depth):
    m=zero
    ps=zero
    for j in range(depth):
        freq=Counter((z,sum(sign_table[i][s] for i in range(9) if s&(1<<i))) for s,z in enumerate(L))
        h0=sum(n*hval((a+m*d)*q) for (a,d),n in freq.items())
        p=(57+m)*q
        phi=h0+144*q-C*(266*q)+9*q*(ps-hval(m)-16*m*m)
        m,ps=p**4,phi*(1+p+p*p+p**3)
    assert f(24,10000)<m<f(25,10000)
    assert f(25,10000)*(3*il+2*lg(arb(21)))<f(1,30)
    return (Z,J(m),J(ps),Z,True)
raw=(Z,Z,Z)
def mask(k):
    return (0,)+tuple(1 if i in U[:k] else 2 for i in range(1,9))
def circuit(mid,rad,goal,klist=(2,3),layout=(8,6,5,7,5),depth=1):
    global C,box
    C=arb(goal)
    box=arb(0,rad.upper())
    b=J(mid,one)
    basegate=base(13)
    signal=(b,Z,J(one))
    # Exact recursive expansion for the distinguished marker before applying
    # the balanced private entropy estimate to the terminal gate.
    @lru_cache(None)
    def root(y,l):
        if l==0:return basegate
        m=J(one)
        t=(y,Z,Z)
        for _ in range(4):
            e=root(t[0],l-1)
            t,P=node((0,)+(1,)*8,[t,raw],[e,basegate])
            m=m*P[0]
        return (Z,m,t[1],Z,False)
    def sub(y,sched,l,cache):
        if l<0:return root(y,depth)
        if (y,l) in cache:return cache[y,l]
        m=J(one)
        w=(y,Z,Z)
        for k,extra in sched:
            pts=[w,extra,raw]
            ed=[root(w[0],depth),sub(extra[0],sched,l-1,cache),sub(Z,sched,l-1,cache)]
            w,P=node(mask(k),pts,ed)
            m=m*P[0]
        out=(w[0]-m*y,m,w[1],w[2],False)
        cache[y,l]=out
        return out
    def tower(n,a,beta):
        hist=[raw];cc={}
        for i in range(n):
            u=hist[-1]
            priv=sub(u[0],a if i==0 else beta,1,{} if i==0 else cc)
            hist.append(node((0,)*9,[u],[priv])[0])
        return hist
    def rule(y=raw,z=raw,t=raw,k=0):
        return ((4,signal),(4,y),(4,z),(k,t))
    G=tower(max(layout[:3]),rule(),rule())
    i,j,k,l,m=layout
    H=tower(max(l,m),rule(G[i],G[j],G[k],4),rule(G[i],G[j]))
    out={}
    for v in klist:
        K=tower(10,rule(H[l],H[m],H[m],v),rule(H[l],H[m]))[-1]
        out[v]=K
    closure=node(mask(4),[raw,signal,(-b,Z,Z)],[root(Z,depth),root(b,depth),root(-b,depth)])[0]
    root.cache_clear()
    return b,out,closure

CANDIDATE='6.5218511676831'
COEFS=(176000,-48400,-238000,24000,-1900,140)
def pot(x):
    y=(10**6*x-450)/30
    t=zero
    for c in COEFS[::-1]:
        t=(t+c)*y
    return f(21,5)*x-f(1,400)+t/10**10
def check_branch(lo,hi,k):
    center=f(lo+hi,2*10**8)
    radius=f(hi-lo,2*10**8)
    b,parts,close=circuit(center,radius,CANDIDATE,(k,))
    z,ps,w=parts[k]
    def ev(j,t):return j.c+t*(j.d+t*j.e)
    assert w.iv()>0 and close[1].iv()>f(4,10**7)
    assert A<ev(z,-radius) and ev(z,radius)<B
    print('k',k,'M endpoints',ev(z,-radius),ev(z,radius),'closing Psi',close[1].iv())
    D=8192
    md=one
    mw=one
    for j in range(D):
        # Covers every point, including both endpoints of every subinterval.
        t=radius*(f(2*j+1-D,D)+arb(0,f(1,D).upper()))
        g=center+t
        m=ev(z,t)
        weight=ev(w,t)
        dp=ev(ps,t)+m*pot(m)-g*weight*pot(g)
        pv=m-g*weight
        assert dp>f(6,10**11) and pv>f(3,10**9)
        md=min(md,dp.lower())
        mw=min(mw,pv.lower())
    print('branches',D,'min drift >=',md,'min M-bW >=',mw)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    A=f(42646,10**8);B=f(47576,10**8)
    assert A<f(7,16384)<B and B<f(1,2000)
    assert pot((A+B)/2+arb(0,((B-A)/2).upper()))<0
    assert pot(f(7,16384))>-1
    assert 14*arb(CANDIDATE)+2<100
    check_branch(42646,43050,3)
    check_branch(43050,47576,2)
    print('045 PASS: C_mon >',CANDIDATE)
