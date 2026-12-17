"""Run the exact C++17 certificate for 061 and 063. Defaults to offline inputs."""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as F
from math import isqrt
from tempfile import TemporaryDirectory
from decimal import Decimal as D, getcontext
from rebuild import build
import argparse, sys, subprocess, shutil
from urllib.request import urlopen

HERE=Path(__file__).resolve().parent
getcontext().prec=54
C={
61: ('1a','sidon-autocorrelation','6e48666980fb0fd65c8fb5dd04ba21a119f833e5',
     'e49b06c92d66e8a4ee4345e004a09d910f6f7ee7f6f87cd09346c6dbd600e006',
     (33554432,47051344014854066319918,49570835509987418341740600261750754320,46028575,207),
     (47051344014854066605752,49570835509987423779223685817910293774),
     '1.502664613332933889','1.46e-16'),
63: ('1d','signed-autocorrelation','c86fb579e9d1d8cbc23da5520a7fedff5c702fb4',
     '57880d6d51710daede051a01c25dc6922d91bb0594ae494ad08622f3223621f5',
     (13107200,224818210567588223641,2798208794857191242361981379092050,11174477,289),
     (224818210567588281312,2798208794857213495182044494273818),
     '1.451299567136522792','1.079e-14')}
def digest(p):
    h=sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024**2),b''):h.update(b)
    return h.hexdigest()

def run(q,root,download,binary,tmp):
    k,slug,commit,h,expected,base,goal,gain=C[q]
    n=expected[0]
    p=root/(k+'.gz')
    if not p.exists() and download:
        url=('https://raw.githubusercontent.com/math-optimization-problems/c'+k+'-'+slug+'/'+commit+
             '/upper-bound-exact/certificate/witness_c'+k+'_N'+str(8388608 if q==61 else n)+'.i64le.gz')
        print('Retrieving published input',url,flush=True)
        p=tmp/(k+'.gz')
        with urlopen(url, timeout=90) as src,p.open('wb') as f:
            shutil.copyfileobj(src,f)
    if not p.exists():raise FileNotFoundError(str(p)+' missing. Specify --inputs or --download.')
    assert digest(p)==h
    v=build(q,p)
    assert len(v)==n and sum(v)==base[0]
    last=-1
    edits=(HERE/f'{q:03d}_delta.txt').read_text().splitlines()
    assert len(edits)==expected[-1]
    for line in edits:
        i,t=map(int,line.split())
        assert last<i<n and t!=0
        v[i]+=t
        last=i
    raw=tmp/(k+'.bin')
    with raw.open('wb') as f:v.tofile(f)
    assert digest(raw)==('2ad12298b56635a23ad7fe1288d6b62e2fa0528363a96c2a77a5892147047215' if q==61 else
                         '10416a3ba96a420639b643380fa2608bbd5442e6ed39639d4e33b6d0b59ab5bd')
    B=sum(x*x for x in v)
    del v
    assert raw.stat().st_size==8*n
    with raw.open('rb') as f:
        line=subprocess.check_output([str(binary),str(q)],stdin=f,cwd=HERE,text=True)
    print(line.strip(),flush=True)
    d=dict(zip(line.split()[::2],map(int,line.split()[1::2])))
    assert tuple(d[k] for k in ('n','S','peak','k'))==expected[:-1] and d['second']<d['peak']
    s,m=base
    old=F(2*n*m,s*s)
    new=F(2*n*d['peak'],d['S']**2)
    assert new<F(goal) and old-new>F(gain)
    print('integer witness',q,new,D(new.numerator)/D(new.denominator),'gain',D((old-new).numerator)/(old-new).denominator,flush=True)
    print('squares',B,flush=True)
    # B' <= 2(1+t^2) B, M' not needed below. For the signed problem
    # apply B<=25 M on the first split, then use the universal bound.
    assert q==61 or B<=25*d['peak']
    refined=new
    for j in range(4):
        m=n*2**j
        r=isqrt(isqrt(2*m-1))+1
        assert (r-1)**4<2*m<=r**4
        if q==63 and j==0:r=5
        refined*=1-(F(1,100*m*m) if q==61 else F(11,4096*m*m*r*r))
    assert refined<F('1.502664613332933871' if q==61 else '1.451299567136522791')
    print('PASS. Four refinements',q,D(refined.numerator)/D(refined.denominator),flush=True)
if __name__=='__main__':
    if not __debug__ or sys.byteorder!='little':raise RuntimeError('Requires assertions and little-endian machine')
    ap=argparse.ArgumentParser()
    ap.add_argument('--inputs',default=HERE/'data',type=Path)
    ap.add_argument('--download',action='store_true',help='fetch missing pinned public arrays from GitHub')
    ap.add_argument('--question',choices=list(C),type=int)
    args=ap.parse_args()
    with TemporaryDirectory() as folder:
        tmp=Path(folder).resolve()
        binary=tmp/'convolution'
        subprocess.run(['c++','-std=c++17','-O3',str(HERE/'convolution.cpp'),'-o',str(binary)],check=True)
        for q in ([args.question] if args.question else C):run(q,args.inputs,args.download,binary,tmp)
