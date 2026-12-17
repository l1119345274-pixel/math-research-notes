"""Exact endpoint comparisons and equality cases for 020. Integer arithmetic only."""
def patch(m):
    return {(i,j) for i in range(m) for j in range(m-1) if j==0 or i%6 in (0,1,3)}
def count(p):
    return sum(((i+1,j) in p)+((i,j+1) in p)+((i+1,j-1) in p) for i,j in p)
def patterns(m):
    x=[0]+[sign*d for sign in (1,-1) for d in [*range(1,7),*(m-i for i in range(7))]]
    return [(r,s) for r in x for s in [0,1,2,m-3,m-2,m-1,m]]
def matrix(m):
    A=patch(m)
    n=m*m//2
    I=(5*m*m-2*m)//6-1
    assert len(A)==n and count(A)==I
    B={(m-1-i,m-1-j) for i,j in A}
    assert not A&B and len(A|B)==m*m
    assert count(A|B)==3*m*m-4*m+1
    C={(m-1-i,m-2-j) for i,j in A}
    assert len(A&C)==m and len(A|C)==m*(m-1)
    assert count(A|C)==3*m*m-7*m+3
    def deg(i,j):
        return sum((i+u,j+v) in A for u,v in ((1,0),(-1,0),(0,1),(0,-1),(1,-1),(-1,1)))
    degrees=[deg(i,j) for i,j in A]
    assert min(degrees)==1 and degrees.count(1)==m//6+1
    assert {(i,j,deg(i,j)) for i in range(-1,m+1) for j in range(-1,m)
            if (i,j) not in A and deg(i,j)>4}=={(i,1,5) for i in range(2,m,6)}
    H=2*I+n-m//2-1
    assert H>=2*I
    def gap(r,s):
        return H-count(A|{(i+r,j+s) for i,j in A})
    assert gap(-1,1)==0
    if m in (6,12,18):
        assert min(gap(r,s) for r in range(-m,m+1) for s in range(m+1))==0
    return [gap(r,s) for r,s in patterns(m)]
def small_rotations(m):
    A=patch(m)
    B=A
    O=3*m*m-4*m+1
    mins=[]
    equal=set()
    for t in range(6):
        best=m*O
        for r in range(-3*m,3*m+1):
            for s in range(-3*m,3*m+1):
                moved={(i+r,j+s) for i,j in B}
                h=len(A&moved)
                z=m*(O-count(A|moved))-(3*m-2)*h
                assert z>=0
                best=min(z,best)
                if z==0:equal.add((t,r,s,h))
        mins.append(best)
        B={(-j,i+j) for i,j in B}
    assert equal=={(3,m-1,m-1,0),(3,m-1,m-2,m)}
    if m==6:assert mins==[6,36,30,0,30,36]
    print('m=%d: six rotation gaps'%m,mins,'equality',sorted(equal))
def main():
    if not __debug__:raise RuntimeError('requires assertions')
    matrix(6);matrix(12)
    rows=[matrix(m) for m in (18,24,30,36)]
    assert all(len(z)==189 for z in rows)
    coeff=[]
    shifts=patterns(18)
    for i,(a,b,c,d) in enumerate(zip(*rows)):
        pol=(a,b-a,c-2*b+a)
        assert min(pol)>=0 and d-3*c+3*b-a==0
        assert (pol==(0,0,0))==(shifts[i]==(-1,1))
        coeff.append(pol)
    table=[]
    for j in range(7):
        group=[coeff[k] for k in range(j,189,7) if shifts[k]!=(-1,1)]
        table.append(tuple(map(min,zip(*group))))
    assert table==[(33,12,0),(2,1,0),(20,7,0),(137,118,36),(148,122,36),(134,117,36),(152,123,36)]
    print('020: 189 quadratic comparisons OK. Column minima:',table)
    print('Full translation tests at m=6,12,18 OK.')
    small_rotations(6)
    small_rotations(12)
    print('m=18: n=162, pure shift optimum 688, lattice shift optimum 678, half turn 901, h=18 gives 849.')
if __name__=='__main__':main()
