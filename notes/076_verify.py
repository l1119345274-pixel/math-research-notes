from pathlib import Path
import ctypes as ct
from functools import lru_cache
from itertools import product
from time import time
import numpy as np
import scipy.sparse as sp

def bracelets():
    def canonical(t):
        return min(q[i:]+q[:i] for q in (t, t[::-1]) for i in range(6))
    return sorted({canonical(s) for s in product((0,1),repeat=6)},key=lambda s:(sum(s),s))

def integer_matrix(s):
    dim=[2]*6+[1+2*y for y in s]
    mx=np.array(dim,dtype=np.int64)-1
    states=np.array(list(product(*(range(d) for d in dim))),dtype=np.int64)
    states=states[states.sum(axis=1)==sum(mx)//2]
    n=len(states)
    d=1+((states[:,6:]==1).sum(axis=1)%2)
    D=sp.diags(d,format='csr',dtype=np.int64)
    twice_inv=sp.diags(2//d,format='csr',dtype=np.int64)
    strides=np.array([np.prod(dim[i+1:],dtype=np.int64) for i in range(12)])
    addresses=states@strides
    assert np.all(states+states[::-1]==mx)
    @lru_cache(None)
    def dot(i,j):
        if mx[i]==0 or mx[j]==0: return sp.csr_matrix((n,n),dtype=np.int64)
        ok=np.flatnonzero((states[:,i]<mx[i]) & (states[:,j]>0))
        addresses2=addresses[ok]+strides[i]-strides[j]
        q=np.searchsorted(addresses,addresses2)
        assert np.array_equal(addresses[q],addresses2)
        # Off diagonal of 4 times the congruence-transformed dot product.
        if mx[i]==mx[j]:
            assert np.all(d[ok]==d[q])
            value=2*mx[i]*d[ok]
        else:
            assert np.all(d[ok]*d[q]==2)
            value=np.full(len(q),4,dtype=np.int64)
        step=sp.csr_matrix((value,(ok,q)),(n,n))
        diag=(2*states[:,i]-mx[i])*(2*states[:,j]-mx[j])*d
        return sp.diags(diag,format='csr',dtype=np.int64)+step+step.T
    xy=K=Q=L=0
    for i in range(6):
        a=4*s[i]-3
        X=dot(i,(i+1)%6)
        T=dot(i+6,i)+dot(i+6,(i+1)%6)
        xy+=X
        K+=T
        Q+=8*a*X-T@twice_inv@T+24*D-4*T+8*X+8*a*D
        L+=-2*dot(i+6,6+(i+1)%6)+dot(i+6,(i+2)%6)+dot(i+6,(i-1)%6)+4*dot(i,(i+2)%6)
    # Q = 128 S(sum Q_i) S, other two-spin matrices scaled by 4.
    A,B,C,F=coeff
    R=32*((2**(bits-1)-A-4*B)*xy+A*((4*sum(s)-18)*D)+B*K+F*L)+C*Q+128*alpha*D
    assert R.dtype==np.int64
    assert (R-R.T).nnz==0 and (R-R[::-1,::-1]).nnz==0
    return R

bits=27
coeff=(5340052,10843150,1167804,32597)
alpha=73791599
r_bits=40
den_bits=bits+7
shift=2*r_bits-den_bits
def run():
    if not __debug__: raise RuntimeError('Run with Python assertions enabled')
    func=ct.CDLL(str(Path(__file__).resolve().with_name('076_gram.so'))).residual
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
            L=np.linalg.cholesky(arr/2**den_bits)
            R=np.ascontiguousarray(np.rint(L*2**r_bits),dtype=np.int64)
            val=func(n,R,arr,shift)
            assert val>=0,(s,val)
            vals.append(val)
            worst=max(worst,val)
        print(''.join(map(str,s)),n,*vals,round(time()-start,2),flush=True)
    print('worst',worst,'certified neg magnitude',(alpha/2**bits+worst/2**(2*r_bits)),flush=True)
    assert (alpha*2**(2*r_bits-bits)+worst)*1000000000<549790257*2**(2*r_bits)
if __name__=='__main__':run()
