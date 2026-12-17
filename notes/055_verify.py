"""Reconstruct and certify the fourteen initial cases in note 055 with rational arithmetic."""
from fractions import Fraction as F
from itertools import product
from math import prod,comb
from pathlib import Path
import json
Wcases=['11a1','111a1','1a11','1a111','1a1a1']
Vcases=['111a11','111a1a1','11a11','11a1a1','1a1111','1a111a1','1a11a1','1a1a11','1a1a1a1']
D=4
T=range(D+1)
def inverse(A):
    n=len(A)
    rows=[list(row)+[F(i==j) for j in range(n)] for i,row in enumerate(A)]
    for i in range(n):
        a=rows[i][i]
        assert a!=0
        rows[i]=[x/a for x in rows[i]]
        for j in range(n):
            if j!=i:
                rows[j]=[x-rows[j][i]*y for x,y in zip(rows[j],rows[i])]
    assert all(row[j]==int(i==j) for i,row in enumerate(rows) for j in range(n))
    return [row[n:] for row in rows]
def bern(x):
    return [comb(D,i)*(x**i)*((1-x)**(D-i)) for i in T]
inv=inverse([bern(F(i,D)) for i in T])
def spd(flat,d):
    # LDL^t via successive Schur complements.
    A=[flat[i*d:(i+1)*d] for i in range(d)]
    assert A==[list(r) for r in zip(*A)]
    pivots=[]
    while A:
        p=A[0][0]
        assert p>0,('nonpositive pivot',p)
        pivots.append(p)
        A=[[a-b*c/p for a,b in zip(row[1:],A[0][1:])] for row in A[1:] for c in [row[0]]]
    return min(pivots)
def sample(shape,vals,box,corners,scale):
    N=len(shape)
    n=N+1
    V=shape in Vcases
    r=range(n)
    nodes=range(n+1)
    variables=iter(lo+(hi-lo)*u for (lo,hi),u in zip(box,vals))
    h=[next(variables) if c=='a' else F(1) for c in shape]
    t=[sum(h[:i],F()) for i in r]
    S=t[-1]
    A=4*S+2
    w=[F()]*n
    L=[[F() for _ in r] for _ in r]
    for id,(weights,skips) in corners.items():
        factor=prod(u if b=='1' else 1-u for u,b in zip(vals,id))/scale
        if not V:
            assert len(weights)==N
            for i,a in enumerate(weights):w[i]+=a*factor
        for key,c in skips.items():
            i,j=divmod(int(key),10)
            assert abs(i-j)>1
            L[i][j]+=c*factor
    if V:w=[2*a for a in h]+[F()]
    else:w[N]=A-sum(w)
    prev=F()
    for k in range(N):
        back=h[k]*A-w[k]*(2*S-t[k])+prev-sum((t[i]-t[k])*L[i][k] for i in r if abs(i-k)>1)
        cross=sum(L[i][j]-L[j][i] for i in range(k+1) for j in range(k+1,n) if j-i>1)
        prev=back+h[k]*(sum(w[:k+1])-cross)
        L[k+1][k]=back/h[k]
        L[k][k+1]=prev/h[k]
    for k in r:
        assert sum(L[k])-sum(L[i][k] for i in r)==w[k]-((2*S if V else A) if k==N else 0)
    # Twice the target minus twice the nonnegative combination of interpolation inequalities.
    # Coordinates 0..N are the gradients. The last coordinate is x0 minus x*.
    M=[[F() for _ in nodes] for _ in nodes]
    M[n][n]=F(2)
    if V:
        x=[-z for z in h]+[F(),F(1)]
        for i,j in product(nodes,repeat=2):M[i][j]-=2*x[i]*x[j]
        M[N][N]-=2*S*(S+1)
    for j in r:
        M[j][j]+=w[j]
        M[j][n]-=w[j]
        M[n][j]-=w[j]
        for k in range(j):
            f=w[j]*h[k]
            M[j][k]+=f
            M[k][j]+=f
        for i in r:
            if not L[i][j]:continue
            f=L[i][j]
            M[i][i]+=f
            M[j][j]+=f
            M[i][j]-=f
            M[j][i]-=f
            for k in range(min(i,j),max(i,j)):
                c=f*h[k] if i<j else -f*h[k]
                M[j][k]+=c
                M[k][j]+=c
    assert all(sum(row[:-1])+row[-1]*(2*S+1)==0 for row in M)
    if V:assert not any(M[n])
    keep=list(range(N))+([] if V else [n])
    H=prod(h)
    return [H*x for x in w+[a for row in L for a in row]+[M[i][j] for i in keep for j in keep]]
def verify(shape,box,corners,scale,depth=0):
    q=shape.count('a')
    assert set(corners)=={''.join(x) for x in product('01',repeat=q)}
    N=len(shape)
    d=N if shape in Vcases else N+1
    indices=list(product(T,repeat=q))
    grid={idx:sample(shape,[F(i,D) for i in idx],box,corners,scale) for idx in indices}
    for axis in range(q):
        new={}
        for idx in indices:
            vectors=[grid[idx[:axis]+(i,)+idx[axis+1:]] for i in T]
            new[idx]=[sum(a*b for a,b in zip(inv[idx[axis]],row)) for row in zip(*vectors)]
        grid=new
    pivots=[]
    for idx,v in grid.items():
        assert min(v[:-d*d])>=0,(shape,idx,min(v[:-d*d]),v.index(min(v[:-d*d])))
        pivots.append(spd(v[-d*d:],d))
    return min(pivots)

def verify_words():
    # Before the first letter is chosen, a nonempty word must begin with 1.
    # Thereafter use just the tokens 1 and a1. A word with four initial 1s
    # has reached potential parameter 4 and no longer needs special treatment.
    w=set(Wcases+['1a1']); v=set(Vcases)
    used=set()
    def walk(shape):
        if shape=='1111':return
        if shape in v:
            assert len(shape)>=4
            used.add(shape)
            return
        if 'a' in shape:
            assert shape in w
            used.add(shape)
        assert len(shape)<8
        walk(shape+'1')
        walk(shape+'a1')
    walk('1')
    assert used==w|v and not w&v

def analytic():
    a=F(107,50)
    y=a+1
    assert 2*a*a-a-7>0
    assert 20/y+2*y-y*y-25/y**2>0
    assert (a-2)/a==F(7,107)
    assert (a+1)*F(7,107)<1
    # For 1a1, test the cleared polynomial identities at enough points.
    # A 4 by 4 determinant of the cleared matrix has degree at most 8.
    from itertools import permutations
    def det(M):
        k=len(M)
        return sum((-1)**sum(perm[i]>perm[j] for i in range(k) for j in range(i+1,k))
                   *prod(M[i][perm[i]] for i in range(k)) for perm in permutations(range(k)))
    for a in map(F,range(1,13)):
        d=2*a+3
        u=(a+1)*(2*a+5)/d
        w=[F(2),2*u-2,(a+2)*(2*a+5)/d,(a+2)*(2*a+5)/d]
        # 1a1 is a W case. Its only non-adjacent edge is 1 -> 3.
        spec={'0':[w[:3],{'13':u}],'1':[w[:3],{'13':u}]}
        vals=sample('1a1',[F()],[(a,a)],spec,F(1))
        assert vals[:4]==[a*x for x in w]
        target={(0,1):4,(1,0):2,(1,2):u,(1,3):u,(2,3):2*a+5}
        assert vals[4:20]==[a*target.get((i,j),0) for i,j in product(range(4),repeat=2)]
        M=[[x/(2*a) for x in vals[20+4*i:24+4*i]] for i in range(4)]
        minors=[2,-(a+1)*(2*a+5)*(2*a*a-9*a-19)/d**2,
                -(a+1)*(2*a+5)**2*(2*a**3+5*a*a-14*a-27)/(2*d**2),
                -(a+1)*(2*a+5)**2*(2*a*a-a-7)/(4*d**2)]
        for k in range(1,5):assert det([row[:k] for row in M[:k]])==minors[k-1]
        assert (4*a+10)*(a-1)**2-24==2*(a+1)*(2*a*a-a-7)

def main():
    if not __debug__:raise RuntimeError('assertions must be enabled')
    verify_words()
    analytic()
    raw=json.loads(Path(__file__).with_name('055_weights.json').read_text())
    assert type(raw['scale'])==int
    scale=F(raw['scale'])
    assert scale==1000
    assert sorted(raw['data'])==sorted(Wcases+Vcases)
    total=0
    for shape,params in raw['data'].items():
        box=[(F(1),F(107,50))]*shape.count('a')
        for ws,skips in params.values():
            assert (ws is None)==(shape in Vcases)
            assert all(type(k)==int for k in (ws or [])+list(skips.values()))
        p=verify(shape,box,params,scale)
        count=(D+1)**len(box)
        total+=count
        print('V' if shape in Vcases else 'W',shape,count,'positive Bernstein matrices. Min pivot times 10000, rounded down:',int(p*10000))
    assert total==310
    print('055 PASS. 310 rational matrices, weights, flow conservation, null vectors and all initial patterns.')
if __name__=='__main__':main()
