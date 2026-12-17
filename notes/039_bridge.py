"""Rigorous local checks for the nonnegative self-Fourier addition."""
from flint import arb, ctx
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as F
import json
ctx.prec=192
p=Path(__file__).resolve().parent/'039_sonny'/'cert_93a.json'
D=p.read_bytes()
assert sha256(D).hexdigest()=='470baf14133a9b2e20428ab8b6d5bbf9dd619fb81d7f9bb0300d320ade434cd2'
data=json.loads(D)
pi=arb.pi()
def val(q):
    q=F(q)
    return arb(q.numerator)/q.denominator
pairs=[]
for row in data['pairs']:
    a,s,c=map(val,row)
    pairs.append((s,c,pi*a,pi/a,2*pi*s,2*c/a.sqrt()))
def g(x,der=False):
    y=arb(0)
    for s,c,A,B,T,u in pairs:
        d=x-s
        e=x+s
        f=(-A*d*d).exp()
        h=(-A*e*e).exp()
        v=u*(-B*x*x).exp()
        if der:
            y-=2*A*c*(f*d+h*e)+v*(2*B*x*(T*x).cos()+T*(T*x).sin())
        else:
            y+=c*(f+h)+v*(T*x).cos()
    return y
def second(x):
    r=arb(0)
    for s,c,A,B,T,u in pairs:
        for d in (x-s,x+s):
            r+=c*(-A*d*d).exp()*((2*A*d)**2-2*A)
        r+=u*(-B*x*x).exp()*(((2*B*x)**2-2*B-T*T)*(T*x).cos()+4*B*x*T*(T*x).sin())
    return r
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Requires assertions')
    b0=F('0.55073111432')
    b=val(b0)
    c0=F('0.55073110870')
    c=val(c0)
    R=val(data['radius_r'])
    n=135
    a=val('0.000008081')
    lam=val('0.0003555512')
    w1=(2+(2*pi/n).cos())/3
    o=g(arb(0))
    z=g(b)
    z1=g(b,True)
    print('origin',o+lam*(1+2*a*n/3),'at b',z+lam*w1,'slope',z1)
    assert b>a>0 and R>b+a and o+lam*(1+2*a*n/3)<0 and z+lam*w1>0
    assert z1>val('44.128')
    for j in range(32):
        mid=c+(2*j+1)*(R-c)/64
        rad=((R-c)/64).upper()
        v=second(mid+arb(0,rad))
        assert 0 > v > -35000, (j,v)
    def lower(d):return z+val('44.128')*d-17500*d*d
    print('Taylor bound at b+a, R',lower(a),lower(R-b))
    assert lower(a)>0 and lower(R-b)>0
    old=F('0.3033048105949456')
    assert old-b0*b0>F('0.0000000503')
    from decimal import Decimal as D
    print('039 PASS. Upper bound',b0*b0,D(b0.numerator)**2/D(b0.denominator)**2)

    # Obstruction for the full cone of nonnegative self-Fourier corrections.
    assert c<b and c>0 and o<0
    d=val('0.000008')
    q=val('0.999')
    E=val('0.000395')
    f=g(c);slope=g(c,True)
    assert 0<d<c/2 and c+d<R
    assert f<(1-E)*o<q*o<0 and slope<val('44.129')<-q*o/d
    assert 1-f/o<val('0.00039439')
    # If a correction worked at c, its deficit would be <= E. The right
    # side of the inequality only decreases when E is increased.
    rhs=arb(0)
    for k in range(1,50):
        w=1-(2*pi*k*c*c).cos()-2*pi*c*d
        h=q-(2*E).sqrt()-k*k*E
        assert w>0 and h>0
        rhs+=w*h*h
    rhs*=2*d/q
    print('039 correction barrier: deficit',1-f/o,'derivative',slope,'weighted lower bound',rhs)
    assert rhs>val('0.00039918')>E
    assert c0*c0==F('0.30330475408993121569')
    assert b0**2-c0**2<F('0.000000006191')
    print('PASS: any nonnegative self-Fourier addition to this g has squared final radius >', c0*c0)
