"""Finite checks for the uniform-excess construction and the translate-summing bound.
The general theorem and its limiting argument are proved in 003.md.
"""
from itertools import combinations,product
from math import isqrt
from fractions import Fraction as Q

def plus(A,B):return {x+y for x in A for y in B}
def minus(A,B):return {x-y for x in A for y in B}
def prime(p):return p>1 and all(p%i for i in range(2,isqrt(p)+1))

def build(X,Y,k):
    S=len(plus(X,Y));D=len(minus(X,Y))
    assert D>S>1 and min(X)==min(Y)==0 and D**k>2*max(X|Y)
    p=next(p for p in range(D**k+1,2*D**k) if prime(p))
    def image(Z,c):
        return {sum(x*y for x,y in zip(z,c))%p for z in product(Z,repeat=k)}
    # Find a successful projection by direct search in the small examples.
    for tail in product(range(p),repeat=k-1):
        c=(1,)+tail
        U=image(X,c);V=image(Y,c)
        if 2*len(minus(U,V))>=D**k:break
    else:raise AssertionError('No small example found')
    B=plus(V,{0,p,2*p})
    b=max(B)
    P=plus(U,B);M=minus(U,B)
    assert 4*len(U)<=D**k and len(U)<=S**k
    assert 2*p<=b<3*p and len(P)<=6*S**k and 2*len(M)>=D**k
    for m in [32*D**k,32*D**k+1,37*D**k+2,47*D**k-1]:
        assert 32*D**k<=m<32*D**(k+1)
        repeat=m//(24*S**k)
        E=repeat*(len(P)-len(U))
        assert repeat>=1 and 4*E<=m
        r=(m-E+b-1)//b
        extra=m-E-b
        gaps=[]
        for i in range(r-1):
            gaps.append(min(b,extra))
            extra-=gaps[-1]
        assert not extra
        for N in [m,m+1,m+73,2*m+19]:
            F=N-repeat*len(U)
            assert F>=r*p
            lengths=[F-(r-1)*p]+[p]*(r-1)
            start=0;A=set()
            for h,gap in zip(lengths,gaps+[0]):
                A.update(range(start,start+h))
                start+=h+gap
            assert len(A)==F and len(plus(A,B))==len(minus(A,B))==F+m-E
            for j in range(repeat):
                A.update(start+5*p*(j+1)+x for x in U)
            assert len(A)==N and len(plus(A,B))==N+m
            diff=len(minus(A,B))
            assert diff==F+m-E+repeat*len(M)
            assert 4*(diff-N)>=repeat*D**k
            assert max(A)<=N+m+5*p*repeat
            assert 12*p*repeat*S**k<=m*D**k
    print('003 example D,S,k,p,vector:',D,S,k,p,c,'16 checks')

def small():
    # Direct double counting for all triples of nonempty subsets of {0,1,2,3}.
    sets=[set(z) for k in range(1,5) for z in combinations(range(4),k)]
    for A,B,U in product(sets,repeat=3):
        count_minus=count_plus=0
        for shift in minus(A,U):
            X=A & {shift+u for u in U}
            count_minus+=len(minus(X,B))
            count_plus+=len(plus(X,B))
        assert len(minus(A,B))*len(U)<=count_minus
        assert count_plus<=len(plus(A,B))*len(plus(U,B))
    r=Q('1.2725583638973314243879427722346')
    assert 2-1/r>Q('1.2141814250959739291180415698854')
    print('003 translate counts:',len(sets)**3,'triples. Rational transfer checked.')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Keep assertions enabled')
    small()
    for x,y,k in [({0,1,3},{0,1,3},2),({0,1,3},{0,1,3},3),
                  ({0,1,3,7},{0,1,3},2),({0,1,3,7},{0,1,3,7},2)]:
        build(x,y,k)
