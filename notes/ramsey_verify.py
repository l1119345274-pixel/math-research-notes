"""The raw integer counts are the outputs of 022_count.cpp and 100_count.cpp."""
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal, getcontext
getcontext().prec=45
def show(x):
    return Decimal(x.numerator)/Decimal(x.denominator)
def read(question):
    return [tuple(map(int,x.split())) for x in Path(__file__).with_name(question+'_counts.txt').read_text().splitlines()]
def evaluate(red,blue,n,x):
    return sum((a*x**i + b*(1-x)**i) for i,(a,b) in enumerate(zip(red,blue)))/n
for question,old,expected,n in [
  ('022',F(141,457),F(62996970773869175491,38208246329257435856896),2*512**4),
  ('100',F(49,113),F(291642684592835492281149,6451130939727446197512699904),2048**5)]:
    raw=read(question)
    if question=='022':
        red=[a for c,i,a in raw if c==1]
        blue=[a for c,i,a in raw if c==0]
    else:
        red=[r for i,r,b in raw]
        blue=[b for i,r,b in raw]
    def objective(x):return evaluate(red,blue,n,x)
    def derivative(x):
        return sum(i*(red[i]*x**(i-1)-blue[i]*(1-x)**(i-1)) for i in range(1,len(red)))
    print(question,objective(old),expected)
    assert objective(old)==expected
    lo=0
    hi=10**18
    while hi-lo>1:
        mid=(lo+hi)//2
        if derivative(F(mid,10**18))<0:lo=mid
        else:hi=mid
    x=min((F(lo,10**18),F(hi,10**18)),key=objective)
    print('x',x,show(x),'new',objective(x),show(objective(x)))
    eps=F(1,10**20)
    if question=='100':
        expected=F(164822746211390042296618987193,3645876183002948623203822745944064)
        assert objective(F(183,422))==expected
        assert x==F('0.433650113087563153')
        assert objective(x)<F('0.00004520799334321384081258')
        assert objective(x)+15*eps/2048<F('0.00004520799334321384089')
    else:
        assert x==F('0.308509659817036488')
        assert objective(x)+F(10,512*10**22)<F('0.00164877943429184638')
    print('improvement over later reference',show(expected-objective(x)))
    assert objective(x)<expected
    if question=='022':
        public=F(1610998912284106855769456749,977085763430832241672736210944)
        assert objective(F(3049,9883))==public
        tax=F(10,512*10**22)
    else:
        public=F(74914549705283230600451866438529054135,1657108492662805434606443703473304860884992)
        assert objective(F(1232,2841))==public
        tax=15*eps/2048
    print('December reference',show(public),'margin',show(public-objective(x)),'recursive margin',show(public-objective(x)-tax))
    assert objective(x)+tax<public
