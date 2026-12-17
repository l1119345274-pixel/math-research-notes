"""Exact cancellation and integer spectral checks for the 21 corrections in 076."""
import ctypes as ct
from time import time
from itertools import product,permutations,combinations
from collections import Counter

def matchings(points):
    if not points:
        yield ()
        return
    for q in points[1:]:
        for m in matchings([v for v in points[1:] if v!=q]):
            yield ((points[0],q),)+m
def groups():
    small=[]
    large=[]
    for i in range(2):
        def flip(t):return tuple(([x+3 if 1<=x<=3 else x-3 if x>3 else 0 for x in t] if i else t))
        for a,b in product(((2,3),(3,2)),((5,6),(6,5))):small.append(flip([0,1,*a,4,*b]))
        for a,b,c in permutations((1,2,3)):
            large.append(flip([0,a,b,c,3+b,3+a,3+c]))
    return small,large
def act(M,g):return tuple(sorted(tuple(sorted([g[i],g[j]])) for i,j in M))
def deg(k):
    H,G=groups()
    allm=[m for pts in combinations(range(7),2*k) for m in matchings(list(pts))]
    orbits=[sorted({act(m,g) for g in H}) for m in allm if m==min(act(m,g) for g in H)]
    mat=[]
    for orb in orbits:
        mat.append(Counter(min(act(m,g) for g in G) for m in orb))
    rows=sorted(set().union(*(x.keys() for x in mat)))
    return orbits,[[count[k] for count in mat] for k in rows]

from pathlib import Path
from functools import lru_cache
import numpy as np
import scipy.sparse as sp
from math import prod
basis = [[1, [-2, 1, 0, 0, 0, 0, 0]],
 [1, [0, 0, -1, 0, 0, 2, 0]],
 [1, [0, 0, 0, -4, -1, 0, 2]],
 [2, [-2, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]],
 [2, [0, 0, -1, 1, -1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]],
 [2, [0, 0, 0, 1, -1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]],
 [2, [0, 0, -1, -1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]],
 [2, [0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]],
 [2, [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0]],
 [2, [0, 0, 0, 0, 0, 0, -1, -2, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]],
 [2, [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, -2, 1, 0, 0, 0, 0, 0, 0, 0, 0]],
 [2, [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2, 0, 0, 1, 0, 4, 0]],
 [2, [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2, -2, 0, 1, 0, 4]],
 [3, [-1, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]],
 [3, [0, -1, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]],
 [3, [0, 0, 0, 0, 0, 0, 0, 0, 0, -1, -1, 1, 1, 0, 0, 0, 0, 0, 0, 0]],
 [3, [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, 1, 0, 1, 0, 0, 0, 0, 0, 0]],
 [3, [0, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, -1, 0, 0, 1, 0, 0, 0, 0, 0]],
 [3, [1, 0, -1, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]],
 [3, [0, 1, 0, -1, -1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]],
 [3, [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, -2, 4, 0, 0]]]
coeff = (25672170226799,
 -82565025236,
 1219265609948,
 788602666278,
 -1060708700835,
 282313355536,
 403204307852,
 -1054278935981,
 -1981720652854,
 1063008092079,
 800684359554,
 437174568406,
 -426283899385,
 304887968097,
 -87083293661,
 249840047614,
 -334285375200,
 -30328532395,
 211747688277,
 -203704856028,
 -48572591683)
bits=50
alpha=614537424951097
r_bits=52
den_bits=52
shift=2*r_bits-den_bits
def perms(a,b):
    v=np.arange(128)
    f=(v>>(6-a)^v>>(6-b))&1
    return v^(f<<(6-a))^(f<<(6-b))
@lru_cache(None)
def ops():
    ident=np.eye(128,dtype=np.int64)
    @lru_cache(None)
    def op(pair):return 2*ident[perms(*pair)]-ident
    def matching(pairs):
        T=ident
        for a,b in pairs:T=2*T[perms(a,b)]-T
        return T
    base=op((0,1))+op((0,4))
    allops=[base]
    degrees=[1]
    for degree in (1,2,3):
        third,rows=deg(degree)
        raw=np.stack([sum(matching(m) for m in orb) for orb in third])
        for k,v in basis:
            if degree!=k:continue
            assert len(v)==len(third)
            assert all(sum(a*b for a,b in zip(v,r))==0 for r in rows)
            allops.append(sum(coeff*x for coeff,x in zip(v,raw) if coeff))
            degrees.append(k)
    assert len(allops)==1+len(basis)
    return np.array(allops),np.array(degrees)
@lru_cache(None)
def block(s,t):
    # order: centre, previous, next, left external spin, right external spin
    dims=[2,2,2,1+2*s,1+2*t]
    states=list(product(*(range(i) for i in dims)))
    U=np.zeros((128,len(states)),dtype=np.int64)
    m=[]
    def pairs(a,i):
        if not a:return [(0,1,1),(1,0,-1)]
        if i==0:return [(0,0,1)]
        if i==1:return [(0,1,1),(1,0,1)]
        return [(1,1,1)]
    for j,(x,y,z,p,q) in enumerate(states):
        m.append(int(not s or p==1)+int(not t or q==1))
        for a,b,r in pairs(s,p):
            for c,d,h in pairs(t,q):
                idx=64*x+32*y+16*a+8*b+4*z+2*c+d
                U[idx,j]=r*h
    assert np.array_equal(U.T@U,np.diag(2**np.array(m)))
    A,degrees=ops()
    R=(U.T@A)@U
    assert np.array_equal(R,R.transpose(0,2,1))
    levels=np.sum(states,axis=1)
    assert not R[:,levels[:,None]!=levels].any()
    return R,np.array(m),np.array(states)
def bracelets():
    def canonical(t):return min(q[i:]+q[:i] for q in (t,t[::-1]) for i in range(6))
    return sorted({canonical(s) for s in product((0,1),repeat=6)},key=lambda s:(sum(s),s))
def space(s):
    dim=[2]*6+[1+2*y for y in s]
    mx=np.array(dim,dtype=np.int64)-1
    states=np.array(list(product(*(range(d) for d in dim))),dtype=np.int64)
    states=states[states.sum(axis=1)==sum(mx)//2]
    parity=(states[:,6:]==1).sum(axis=1)%2
    strides=np.array([prod(dim[i+1:]) for i in range(12)])
    addresses=states@strides
    assert np.all(states+states[::-1]==mx)
    return states,parity,strides,addresses,dim
def pieces(s,st,parity,strides,addr,dim):
    for i in range(6):
        j=(i+1)%6
        idx=[j,i,(i+2)%6,6+i,6+j]
        R,m,L=block(s[i],s[j])
        local=np.ravel_multi_index(st[:,idx].T,[dim[k] for k in idx])
        assert np.array_equal(st[:,idx],L[local])
        mask=R.any(axis=0)
        rows,cols=np.nonzero(mask[local])
        source=local[rows]
        p=L@strides[idx]
        target=addr[rows]+p[cols]-p[source]
        ends=np.searchsorted(addr,target)
        assert np.array_equal(addr[ends],target)
        yield rows,ends,source,cols,R,m

def cancellation():
    assert len(coeff)==len(basis)==21
    assert [k for k,v in basis]==[1]*3+[2]*10+[3]*8
    assert bits==50 and r_bits==den_bits==52 and shift==52
    assert 0<alpha<2**50
    H,G=groups()
    for degree,v in basis:
        orbs,rows=deg(degree)
        origin=Counter()
        for a,orb in zip(v,orbs):
            for m in orb:
                origin[m]+=a
        assert all(all(origin[act(m,h)]==val for m,val in origin.items()) for h in H)
        totals=Counter()
        for g in G[:6]:
            for m,val in origin.items():totals[act(m,g)]+=val
        assert all(z==0 for z in totals.values())
    print('All 21 local sums over the 6 admissible orientations cancel term by term.')
    # Absolute row norm bound in the ordinary product basis, in units of 2^-50.
    bound=2*(2**46)*3
    for v,(deg_i,row) in zip(coeff,basis):
        o,_=deg(deg_i)
        bound+=abs(v)*(3**deg_i)*sum(abs(a)*len(orb) for a,orb in zip(row,o))
    bound*=6
    print('Row norm bound',bound)
    assert bound<2**54 and 32*bound+8*alpha<2**60

def integer_matrix(s):
    st,par,sr,ad,dim=space(s)
    d=1+par
    W=np.array([2**46,*coeff],dtype=np.int64)
    A=sp.diags(4*alpha*d,dtype=np.int64,format='csr')
    for r,e,it,jt,R,m in pieces(s,st,par,sr,ad,dim):
        num=np.tensordot(W,R,axes=(0,0))
        shift=4+par[r]+par[e]-m[it]-m[jt]
        assert (shift%2==0).all() and min(shift)>=0 and max(shift)<=6
        vals=num[it,jt]*(1<<(shift//2))
        A+=sp.csr_matrix((vals,(r,e)),shape=A.shape)
    assert A.dtype==np.int64 and (A-A.T).nnz==0 and (A-A[::-1,::-1]).nnz==0
    assert np.max(np.abs(A.data))<2**60
    return A
def run():
    cancellation()
    if not __debug__: raise RuntimeError('Run with Python assertions enabled')
    func=ct.CDLL(str(Path(__file__).resolve().with_name('076_strong.so'))).residual
    ptr=np.ctypeslib.ndpointer(dtype=np.int64,ndim=2, flags='C_CONTIGUOUS')
    func.argtypes=[ct.c_int,ptr,ptr,ct.c_int];func.restype=ct.c_int64
    worst=0;start=time()
    print('coefficients',coeff,'alpha',alpha,'denominator',2**bits,flush=True)
    for s in bracelets():
        matrix=integer_matrix(s)
        n=matrix.shape[0]//2
        vals=[]
        for sign in (1,-1):
            arr=(matrix[:n,:n]+sign*matrix[:n,-1:n-1:-1]).toarray(order='C')
            assert np.max(np.abs(arr))<2**61
            L=np.linalg.cholesky(arr/2**den_bits)
            R=np.ascontiguousarray(np.rint(L*2**r_bits),dtype=np.int64)
            val=func(n,R,arr,shift)
            assert val>=0,(s,val)
            vals.append(val)
            worst=max(worst,val)
        print(''.join(map(str,s)),n,*vals,round(time()-start,2),flush=True)
    print('worst',worst,'certified neg magnitude',(alpha/2**bits+worst/2**(2*r_bits)),flush=True)
    assert (alpha*2**(2*r_bits-bits)+worst)*10**12<545818878940*2**(2*r_bits)
    print('PASS: physical energy per site >= -0.545818878940.')
if __name__=='__main__':run()
