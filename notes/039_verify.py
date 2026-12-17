"""Independent replay of the entire unbounded Laguerre positivity claim. Integer arithmetic."""
from pathlib import Path
from fractions import Fraction as F
from itertools import accumulate
from hashlib import sha256
from math import factorial, comb
from tempfile import TemporaryDirectory
import json, subprocess, sys
HERE=Path(__file__).resolve().parent
DEG=32
A=58
B=59
DELTA=F(1,2**34)
def read(name,h):
    data=(HERE/name).read_bytes()
    assert sha256(data).hexdigest()==h
    return json.loads(data)
def coefficients():
    w=list(map(F,read('039_BCK.json','ae71adf610b66f2742021b8abcb7fb0156d79936db44b727eee18fe4891213a8')['coefficients']))
    g=list(map(F,read('039_Du.json','5506207b3f5866a5e56e341c42937632ea6ddc62cf0f6a998c6ac01f73bdf904')['g_modes']))
    assert len(w)==8193 and len(g)==150
    for k,u in enumerate(g):w[k]+=u
    corr=read('039_delta.json','68541a78d3b93fd4d97fb6e08feda7acdb4fc2f0d7f9f1049dca7d0d3afbaf65')
    assert len(corr['delta'])==560 and corr['denominator']==2**52 and corr['left']=='1.380799788'
    for i,z in enumerate(corr['delta']):w[i]+=F(z,2**52)
    D=max(v.denominator for v in w)
    L=1<<35000
    a=L
    v=0
    for i,u in enumerate(w):
        assert (u*D).denominator==1
        v+=int(D*u)*a
        for n in [2*i+1,2*i+2]:
            a,r=divmod(a*(2*n-1),2*n)
            assert r==0
    assert v<0
    print('Q(0)',v/(D*L),'norm',float(sum(map(abs,w))),flush=True)
    def atan_inv(m,n):
        return sum(F((-1)**j,(2*j+1)*m**(2*j+1)) for j in range(n))
    pi=16*atan_inv(5,20)-4*atan_inv(239,21)
    upper=F(corr['left'])**2/(2*pi)
    assert upper<F('0.303446096418997456')<F('0.303479908505028455')-F('3.381')/10**5
    print('upper ceiling 10^18:',-((-upper*10**18).__floor__()),flush=True)
    assert sum(map(abs,w))<232 and min(accumulate(reversed(w)))>0
    return w
def table(w):
    # The (d/dx)/256 operator sends b_n to b_{n-1} times 1 (even n)
    # or n/32768 (odd n).
    a=[u*2**A for u in w]
    for j in range(DEG+1):
        r=[u.__floor__() for u in a]
        assert all(-2**63<=v<2**63 for v in r)
        yield ' '.join(map(str,r))+'\n'
        for k in range(len(w)):
            n=4*k-j
            if n<=0:a[k]=F(0)
            elif n%2:a[k]*=F(n,32768)

def bern_matrix(left,right,den=1):
    # map coefficients of s^j/j! to DEG! * den^DEG times Bernstein coefficients
    # on the interval [left/den, right/den].
    return [[sum(comb(k,i)*(factorial(DEG-i)//factorial(j-i))*(right-left)**i*left**(j-i)
                 for i in range(min(k,j)+1))*den**(DEG-j)
            for j in range(DEG+1)] for k in range(DEG+1)]
def positive(b,k,depth=0):
    if min(b)>0:return (1,depth)
    if b[0]<=0 or b[-1]<=0 or depth>32:
        raise ArithmeticError(('positivity failure',k,depth,b[0],b[-1]))
    left=[b[0]<<DEG];right=[b[-1]<<DEG]
    for i in range(1,DEG+1):
        b=[x+y for x,y in zip(b,b[1:])]
        left.append(b[0]<<(DEG-i));right.append(b[-1]<<(DEG-i))
    n,t=positive(left,k,depth+1)
    m,s=positive(right[::-1],k,depth+1)
    return n+m,max(t,s)
def verify(rows):

    low=F('1.380799788')*256-89*4
    assert -4<low<4
    full=bern_matrix(-4,4)
    first=bern_matrix(low.numerator,4*low.denominator,low.denominator)
    count,leaves,depth=0,0,0
    for line in rows:
        k,*a=map(int,line.split())
        assert k==89+2*count and len(a)==DEG+1
        a[0]-=1<<(A+B-34)
        b=[sum(u*v for u,v in zip(row,a)) for row in (first if count==0 else full)]
        n,d=positive(b,k)
        leaves+=n
        depth=max(depth,d)
        count+=1
    assert 89+2*(count-1)==16383
    assert (leaves,depth)==(8630,7)
    print('centers, Bernstein leaves, maximum subdivisions',count,leaves,depth,flush=True)
def main():
    if not __debug__:raise RuntimeError('Assertions required')
    w=coefficients()
    tail=466*F(4**33,factorial(33))/(1-F(4,34))
    err=55*(232*F(1,2**48)+2*8193*F(1,2**58))+tail
    assert sum(F(4**j,factorial(j)) for j in range(33))<55 and err<DELTA
    print('absolute error bound for the rescaled polynomial < 2^-34',float(err),flush=True)
    with TemporaryDirectory() as folder:
        binary=Path(folder).resolve()/'hermite'
        subprocess.run(['c++','-O3','-std=c++17',str(HERE/'039_hermite.cpp'),'-o',str(binary)],check=True)
        inp=''.join(table(w)).encode('ascii')
        res=subprocess.run([str(binary)],input=inp,stdout=subprocess.PIPE,check=True)
        verify(res.stdout.splitlines())
    print('PASS: positive on [1.380799788^2,65536] and by positive suffixes thereafter.')
if __name__=='__main__':main()
