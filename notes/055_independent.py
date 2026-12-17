"""Second check of the finite inequalities in 055. Standard library, no optimizer.
Rebuild the original interpolation forms by evaluating scalar trajectories.
Use different interpolation nodes, Lagrange polynomials, and integer determinants.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb,lcm,prod
from pathlib import Path
import json

nodes=[Q(0),Q(1,3),Q(1,2),Q(2,3),Q(1)]
def lagrange_row(t):
    # Coefficients of product_{x!=t} (z-x)/(t-x), in Bernstein degree four.
    p=[Q(1)]
    for x in nodes:
        if x==t:continue
        p=[(a-x*b)/(t-x) for a,b in zip([Q(0)]+p,p+[Q(0)])]
    return [sum(p[k]*Q(comb(j,k),comb(4,k)) for k in range(j+1)) for j in range(5)]
lag=[lagrange_row(t) for t in nodes]

def positive(m):
    d=lcm(*(x.denominator for row in m for x in row))
    b=[[int(x*d) for x in row] for row in m]
    assert b==list(map(list,zip(*b)))
    prev=1
    for k in range(len(b)):
        pivot=b[k][k]
        assert pivot>0
        for i in range(k+1,len(b)):
            for j in range(k+1,len(b)):
                v=b[i][j]*pivot-b[i][k]*b[k][j]
                b[i][j],res=divmod(v,prev)
                assert not res
        prev=pivot

def evaluate(word,spec,pt,scale):
    n=len(word)
    b=range(n+1)
    z=iter(1+Q(57,50)*x for x in pt)
    h=[next(z) if c=='a' else Q(1) for c in word]
    t=[sum(h[:i],Q(0)) for i in b]
    s=t[-1]; total=4*s+2
    strong=spec['0'*len(pt)][0] is None
    w=[Q(0)]*(n+1)
    if strong:w=[2*q for q in h]+[Q(0)]
    flow={}
    for key,(ww,other) in spec.items():
        coeff=prod(x if flag=='1' else 1-x for x,flag in zip(pt,key))/scale
        if not strong:
            for j in range(n):w[j]+=ww[j]*coeff
        for label,value in other.items():
            i,j=divmod(int(label),10)
            flow[i,j]=flow.get((i,j),0)+coeff*value
    if not strong:w[n]=total-sum(w)
    for j in range(n):
        # Solve the null-vector equation for the backward arc, then use
        # balance at this single vertex instead of a cut.
        need=h[j]*total-w[j]*(2*s-t[j])
        v=sum((t[i]-t[j])*flow.get((i,j),0) for i in b)
        flow[j+1,j]=(need-v)/h[j]
        flow[j,j+1]=w[j]+sum(flow.get((i,j),0)-flow.get((j,i),0) for i in b)
    def scalar(z,f):
        g=z[:-1]
        x=[z[-1]]
        for a,u in zip(h,g):x.append(x[-1]-a*u)
        T=x[0]**2
        if strong:T-=x[-1]**2+2*s*f[n]+s*(s+1)*g[n]**2
        else:T-=total*f[n]
        for j in b:T-=w[j]*(-f[j]+g[j]*x[j]-Q(1,2)*g[j]**2)
        for (i,j),r in flow.items():
            if r:T-=r*(f[i]-f[j]-g[j]*(x[i]-x[j])-Q(1,2)*(g[i]-g[j])**2)
        return T
    size=n+2
    zeros=[Q(0)]*size
    ids=[[Q(i==j) for j in range(size)] for i in range(size)]
    for f in ids[:-1]:assert scalar(zeros,f)==0
    v=[Q(1)]*(n+1)+[2*s+1]
    assert scalar(v,zeros)==0
    diag=[scalar(e,zeros) for e in ids]
    for i,e in enumerate(ids):assert scalar([a+b for a,b in zip(e,v)],zeros)==diag[i]
    if strong:assert diag[-1]==0
    rem=list(range(n))+([] if strong else [n+1])
    m=[scalar([x+y for x,y in zip(ids[i],ids[j])],zeros)-diag[i]-diag[j] for i in rem for j in rem]
    out=w+[flow.get((i,j),Q()) for i in b for j in b]+m
    return [x*prod(h) for x in out],len(rem)
def verify(book):
    scale=book['scale']
    c=0
    for word,spec in book['data'].items():
        r=word.count('a')
        table={}
        for key in product(range(5),repeat=r):
            table[key],d=evaluate(word,spec,[nodes[x] for x in key],scale)
        for axis in range(r):
            change={}
            for idx in table:
                col=[table[idx[:axis]+(k,)+idx[axis+1:]] for k in range(5)]
                change[idx]=[sum(lag[k][idx[axis]]*a for k,a in enumerate(row)) for row in zip(*col)]
            table=change
        for poly in table.values():
            assert min(poly[:-d*d])>=0
            positive([poly[-d*d:][j*d:j*d+d] for j in range(d)])
            c+=1
        print('Independent scalar check',word,len(table),flush=True)
    assert c==310
    print('PASS: independently reconstructed',c,'Bernstein matrices. All leading minors positive.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    verify(json.loads(Path(__file__).with_name('055_weights.json').read_text()))
