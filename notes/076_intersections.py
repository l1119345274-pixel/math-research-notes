"""Exact, infinite-lattice overlap enumeration and reduction for the 18-site ring.
An edge is (coordinate of its black endpoint, color).  External indices are
6+2*i (third in-plane color) and 7+2*i (missing color) at tetrahedron i.
"""
from itertools import permutations,product,combinations
from collections import Counter,defaultdict

origin=(0,0,0)
shifts=(origin,(1,0,0),(0,1,0),(0,0,1))

def add(u,d,sign=1):
    return tuple(x+sign*y for x,y in zip(u,d))

def walk(site, color):
    side,u=site
    v=add(u,shifts[color],1-2*side)
    return (1-side,v),(u if side==0 else v,color)

def ring(u,abc):
    site=(0,u)
    xs=[];tetra=[]
    for color in abc+abc:
        site,x=walk(site,color)
        xs.append(x)
        tetra.append({walk(site,c)[1] for c in range(4)})
    assert site==(0,u)
    outer=[sorted(tetra[i]-{xs[i],xs[(i+1)%6]},key=lambda x:x[1] not in abc) for i in range(6)]
    assert len(set(xs+sum(outer,[])))==18 and all(len(p)==2 for p in outer)
    return tuple(xs+sum(outer,[]))

def dihedral(a,b):
    return tuple((a*i+b)%6 for i in range(6))+tuple(
        6+2*((a*i+b+min(a,0))%6)+p for i in range(6) for p in (0,1))

D=[dihedral(a,b) for a in (1,-1) for b in range(6)]
def canon(indices):
    return min(tuple(sorted(d[i] for i in indices)) for d in D)

def tetra(i):
    return {i,(i+1)%6,6+2*i,7+2*i}
small=[tetra(i)|tetra((i+1)%6) for i in range(6)]
large=[small[i]|tetra((i+2)%6) for i in range(6)]

def check():
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    base=ring(origin,(0,1,2))
    # Every nonempty intersection fixes the translation by a pair of equal colors.
    allr={}
    for abc in permutations(range(4),3):
        raw=ring(origin,abc)
        for (x,t),(y,s) in product(raw,base):
            if t!=s:continue
            R=ring(add(y,x,-1),abc)
            key=frozenset(R[:6])
            if key in allr:
                old=allr[key]
                assert any(tuple(old[i] for i in d)==R for d in D)
            allr[key]=R
    assert len({frozenset(R) for R in allr.values()})==len(allr)==103
    I=defaultdict(list)
    for key,R in allr.items():
        if key==frozenset(base[:6]):continue
        v=tuple(i for i,x in enumerate(base) if x in R)
        I[canon(v)].append((set(v),R))
    counts=Counter({k:len(v) for k,v in I.items()})
    assert counts==Counter({tuple(sorted(large[0])):6,tuple(sorted(small[0])):18,
                     tuple(sorted(tetra(0))):12,(7,11):6,(6,):36,(7,):24})
    print('Other intersecting rings, by representative',dict(counts))
    cuts=I[tuple(sorted(large[0]))]
    assert {frozenset(v) for v,R in cuts}=={frozenset(s) for s in large}
    R=next(r for v,r in cuts if v==large[0])
    g={0:7,7:0,3:11,11:3,1:1,2:2,6:6,10:10,8:8,9:9}
    # Align the second ring with the first and optionally exchange slots 8 and 9.
    def same(d,sw):
        def f(i):return 17-i if sw and i in (8,9) else i
        return all(f(d[R.index(base[i])])==j for i,j in g.items())
    assert any(same(d,sw) for d in D for sw in (0,1))
    left=(0,6,7);right=(3,10,11)
    for a,b in product(left,right):
        hits=[(v,r) for vv in I.values() for v,r in vv if a in v and b in v]
        assert len(hits)==1+int((a,b) in [(0,3),(7,11)])
        for v,r in hits:
            if v!=large[0]:
                assert v & large[0]=={a,b}
                if (a,b)==(0,3):
                    assert canon((r.index(base[a]),r.index(base[b])))==(7,11)
    for size in range(3,11):
        for S in map(set,combinations(large[0],size)):
            if S.intersection(left) and S.intersection(right):
                assert sum(S<=v for vv in I.values() for v,r in vv)==1
    print('PASS: the 10-site exchange is (0 7)(3 11) up to the allowed swaps.')
    direct_ranks(base,list(allr.values()))

def direct_ranks(base, rings):
    # Alternative dimension count on the full 18-slot ring, imposing only global sums.
    from importlib import import_module
    C=import_module('076_extended')
    row_basis=import_module('076_upper').row_basis
    def swap(i):
        d=list(range(18))
        d[6+2*i],d[7+2*i]=d[7+2*i],d[6+2*i]
        return tuple(d)
    generators=[dihedral(1,1),dihedral(-1,0),swap(0)]
    look=[{i:r.index(site) for i,site in enumerate(base) if site in r} for r in rings]
    for k,want in enumerate((3,10,8),1):
        ids={}
        count=0
        for S in large:
            for pts in combinations(sorted(S),2*k):
                for M in C.matchings(list(pts)):
                    if M in ids:continue
                    q=[M]
                    ids[M]=count
                    for cur in q:
                        for h in generators:
                            nxt=C.act(cur,h)
                            if nxt not in ids:
                                ids[nxt]=count
                                q.append(nxt)
                            assert ids[nxt]==count
                    count+=1
        rows=set()
        for M in ids:
            supp={a for pair in M for a in pair}
            row=tuple(sorted(ids[C.act(M,d)] for d in look if supp<=d.keys()))
            assert ids[M] in row
            rows.add(row)
        rank=len(row_basis([[r.count(i) for i in range(count)] for r in sorted(rows)]))
        print('Global check: degree',k,'matchings',len(ids),'orbits',count,'rank',rank,'kernel',count-rank)
        assert count-rank==want

if __name__=='__main__':check()
