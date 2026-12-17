"""Direct integer check on several finite periodic diamond graphs."""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product

def verify(period):
    shifts = [(0,0,0),(1,0,0),(0,1,0),(0,0,1)]
    def shift(u,c,sgn):
        return tuple((k+sgn*d)%period for k,d in zip(u,shifts[c]))
    def walk(site, color):
        side,u=site
        v=shift(u,color,1-2*side)
        return (1-side,v),(u if side==0 else v,color)
    def bond(a,b):
        return tuple(sorted((a,b)))
    def pair(a,b,c,d):
        return tuple(sorted((bond(a,b),bond(c,d))))
    vertices=list(product(range(period),repeat=3))
    incident=defaultdict(set)
    for u in vertices:
        for c in range(4):
            w,x=walk((0,u),c)
            incident[0,u].add(x)
            incident[w].add(x)
    target={bond(i,j) for tetra in incident.values() for i,j in combinations(tetra,2)}
    rings={}
    for u in vertices:
        for abc in permutations(range(4),3):
            site=(0,u)
            xs=[];tetra=[]
            for color in abc+abc:
                site,x=walk(site,color)
                xs.append(x)
                tetra.append(incident[site])
            assert site==(0,u)
            outer=[sorted(tetra[i]-{xs[i],xs[(i+1)%6]}) for i in range(6)]
            assert len(set(xs+sum(outer,[])))==18
            rings[frozenset(xs)]=xs,outer
    n=4*period**3
    assert len(rings)==n and len(target)==3*n
    outer_bonds=Counter();inner_bonds=Counter();mixed=Counter();L=Counter();Q=Counter()
    orientations=defaultdict(list)
    for xs,outer in rings.values():
        for i in range(6):
            u,v=outer[i];x,y,z=[xs[(i+j)%6] for j in range(3)]
            assert len({x[1],y[1],z[1]})==3
            assert {a[1] for a in outer[i]}==set(range(4))-{x[1],y[1]}
            assert {a[1] for a in outer[(i+1)%6]}==set(range(4))-{y[1],z[1]}
            # Order the two sides of y by the black/white endpoints.
            assert (x[0]==y[0])!=(z[0]==y[0])
            orientations[y].append((x[1],z[1]) if x[0]==y[0] else (z[1],x[1]))
            outer_bonds[bond(u,v)]+=1
            inner_bonds[bond(x,y)]+=1
            for a,b in product([u,v],[x,y]):mixed[bond(a,b)]+=1
            Q[pair(u,v,x,y)]+=2
            Q[pair(u,x,v,y)]-=1
            Q[pair(u,y,v,x)]-=1
            left=outer[i];right=outer[(i+1)%6]
            for a,b in product(left,right): L[bond(a,b)]-=2
            for a in left:L[bond(a,z)]+=1
            for b in right:L[bond(x,b)]+=1
            L[bond(x,z)]+=4
    assert len(orientations)==n
    for y,pairs in orientations.items():
        assert len(pairs)==6 and set(pairs)==set(permutations(set(range(4))-{y[1]},2))
    for counter,total in [(outer_bonds,2),(inner_bonds,2),(mixed,8)]:
        assert set(counter)==target and set(counter.values())=={total}
    assert set(Q.values())=={0} and set(L.values())=={0}
    print('period',period,'sites',n,'rings',len(rings),'bonds',len(target),
          'all six orientations at each spin, bond weights 2/2/8, L and Q cancel identically')

if __name__=='__main__':
    for period in (4,5,6): verify(period)
