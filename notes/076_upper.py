"""Rational upper bound on what the stated 18-site class can achieve.
No upper bound on the physical ground-state energy is inferred."""
from importlib import import_module
from fractions import Fraction as Q
from pathlib import Path
import json
import numpy as np
C=import_module('076_extended')

def row_basis(rows):
    # Kept rows of the original matrix, and a row-echelon basis.
    pivots={}
    keep=[]
    for index,values in enumerate(rows):
        row=[Q(x) for x in values]
        for j,b in pivots.items():
            if row[j]:
                a=row[j]
                row=[x-a*y for x,y in zip(row,b)]
        if not any(row):continue
        j=next(i for i,a in enumerate(row) if a)
        p=row[j]
        pivots[j]=[x/p for x in row]
        keep.append(index)
    return keep

def solve(A,b):
    # Solve A^T t=b, with rows indexed by the chosen Pauli strings.
    a=[list(map(Q,line))+[v] for line,v in zip(zip(*A),b)]
    for i in range(len(a)):
        r=next(r for r in range(i,len(a)) if a[r][i])
        a[i],a[r]=a[r],a[i]
        p=a[i][i]
        a[i]=[v/p for v in a[i]]
        for r in range(len(a)):
            if r==i:continue
            c=a[r][i]
            a[r]=[v-c*w for v,w in zip(a[r],a[i])]
    t=[v[-1] for v in a]
    assert all(sum(t[i]*row[j] for i,row in enumerate(A))==b[j] for j in range(len(b)))
    return t

def physical_rows():
    # A different Pauli axis for each pair uniquely reads off a matching coefficient.
    operators=[C.Counter({((0,1),):1,((0,4),):1})]
    for k,expected in enumerate([3,10,8],1):
        orbits,M=C.deg(k)
        basis=[v for degree,v in C.basis if degree==k]
        # Build every uncompressed row directly by summing the six color placements.
        images=[C.Counter(C.act(m,g) for m in orb for g in C.groups()[1][:6]) for orb in orbits]
        keys=sorted(set().union(*(col.keys() for col in images)))
        full=[[col[match] for col in images] for match in keys]
        assert len(row_basis(M))==len(row_basis(full))
        assert all(sum(a*b for a,b in zip(row,v))==0 for row in full for v in basis)
        dim=len(orbits)-len(row_basis(full))
        assert dim==len(basis)==len(row_basis(basis))==expected
        print('Matching degree',k,'local orbits',len(orbits),'rank',len(orbits)-dim,'kernel dimension',dim)
        for v in basis:
            operators.append(C.Counter({matching:a for a,orb in zip(v,orbits) for matching in orb if a}))
    rows={}
    for i in range(6):
        j=(i+1)%6
        where=[j,i,6+2*i,7+2*i,(i+2)%6,6+2*j,7+2*j]
        for col,op in enumerate(operators):
            for m,val in op.items():
                M=C.act(m,where)
                rows.setdefault(M,[0]*22)[col]+=val
    A=list(rows.values())
    ids=row_basis([row[1:] for row in A])
    assert len(ids)==21
    return [A[i] for i in ids]

def moments(filename):
    norm=0
    values=[0]*22
    entries=json.loads(filename.read_text())
    assert len(entries)==5
    for word,vector in entries:
        s=tuple(int(c) for c in word)
        assert s in C.bracelets() and all(type(x)==int for x in vector)
        st,par,sr,ad,dim=C.space(s)
        assert len(vector)==len(st)
        norm+=sum(d*x*x for d,x in zip((1+par).tolist(),vector))
        for r,e,it,jt,R,m in C.pieces(s,st,par,sr,ad,dim):
            shifts=4+par[r]+par[e]-m[it]-m[jt]
            assert (shifts%2==0).all() and min(shifts)>=0 and max(shifts)<=6
            labels=(it*len(m)+jt).tolist()
            agg=[0]*(len(m)**2)
            for i,j,k,b in zip(r.tolist(),e.tolist(),labels,(shifts//2).tolist()):
                agg[k]+=(vector[i]*vector[j])<<b
            # Python integer products and sums only after converting to object.
            col=R.reshape(22,-1).astype(object)@np.array(agg,dtype=object)
            assert all(type(v)==int for v in col)
            values=[a+b for a,b in zip(values,col.tolist())]
    assert norm>0
    return Q(values[0],64*norm),[Q(v,4*norm) for v in values[1:]]

def check():
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    C.cancellation()
    A=physical_rows()
    h,g=moments(Path(__file__).with_name('076_upper.json'))
    t=solve([r[1:] for r in A],g)
    err=sum(abs(u)*(1+Q(abs(row[0]),16)) for u,row in zip(t,A))
    assert h+err < Q('-0.5458188789394')
    print('Test expectation',h,'residual bound',err)
    print('Floor E*10^16',h*10**16//1,'upper error*10^16',-((-err)*10**16//1))
    print('PASS: no real coefficients in this class yield a cluster bound above -0.5458188789394.')
if __name__=='__main__':check()
