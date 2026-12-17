"""Integer-only reconstruction of the December reference spectra (little endian)."""
from array import array
from hashlib import sha256
from pathlib import Path
import gzip,json,lzma,sys
P=Path(__file__).resolve().parent/'latest'
def read(name):
    return json.loads((P/name).read_text())
def check(a,expected):
    assert sha256(a).hexdigest()==expected
    print('matched',len(a),expected,flush=True)
def rnd(x,d):
    return (x+d//2)//d if x>=0 else -((-x+d//2)//d)
def polish(h,cfg):
    K,D,A=cfg['K'],cfg['D'],cfg['A']
    assert len(h)%K==0 and len(A)==2*K+2
    L=len(h)//K
    den=D*L
    for j,x in enumerate(h):
        if x:
            b,r=divmod(j,L)
            i=2*b
            s=1-2*(j&1)
            y=(L-r)*(A[i]+s*A[i+1])+r*(A[i+2]+s*A[i+3])
            h[j]=x+rnd(x*y,den)
def split(h,cfg):
    n=len(h)
    out=array('q',[0])*(2*n)
    if cfg['kind']=='affine':
        u,v=int(cfg['a'])*n,int(cfg['b'])
        den=int(cfg['D'])*n
        for j,x in enumerate(h):
            if x:
                d=rnd(x*(u-v*j),den)
                out[2*j]=x+d
                out[2*j+1]=x-d
    else:
        assert cfg['kind']=='poly'
        a,b,c,d=(int(z)*n**(3-i) for i,z in enumerate(cfg['c']))
        den=int(cfg['D'])*n**3
        for j,x in enumerate(h):
            if x:
                u=rnd(x*(a+j*(b+j*(c+j*d))),den)
                out[2*j]=x+u
                out[2*j+1]=x-u
    return out
def build(q,source):
    assert sys.byteorder=='little' and array('q').itemsize==8
    h=array('q')
    with gzip.open(source,'rb') as f:
        h.frombytes(f.read())
    if q==63:
        delta=(P/'delta.i16le.xz').read_bytes()
        check(delta,'2e02b7ab75b9b308fa02b2c7ade18257f83d737eb4e0c2ac082aeb4ae948ee60')
        d=array('h')
        d.frombytes(lzma.decompress(delta))
        assert len(d)==len(h)==13107200
        for i,t in enumerate(d):
            h[i]+=t
        check(h,'b9bdb0d2bd14186d602d76b41b929155ae1c70057f5811cdb50011858fbe9508')
        for i,t in [(1894400,2425),(3532800,9761),(3840000,1720),(4147200,1094)]:
            h[i]-=t
        check(h,'e1b1cc5f1aa6a8e1e9672c9c0ac00e95f5d0949f213b2d1c5cd9d3f569bac435')
    else:
        assert q==61 and len(h)==8388608
        record=read('RESULTS.json')
        check(h,record['upstream_raw_sha256'])
        for i,t in read('patch.json'):
            h[i]+=t
        check(h,record['patched_sha256'])
        h=array('q',(sum(h[i:i+32]) for i in range(0,len(h),32)))
        for cfg in record['stages']:
            if cfg['kind']=='polish':
                assert cfg['file'] in ('polish_1.json','polish_2.json')
                polish(h,read(cfg['file']))
            else:
                h=split(h,cfg)
            check(h,cfg['sha256'])
        check(h,'ddd9e7a7d92bf3b05332c96d59ea84c183e8e008e06e33321e69010e9979ff1d')
    return h
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    v=build(int(sys.argv[1]),sys.argv[2])
    print(len(v),sum(v),min(v),max(v),sum(t*t for t in v),flush=True)
    with open(sys.argv[3],'wb') as f:
        v.tofile(f)
