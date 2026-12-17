"""Cross-check the 22 rational moments with 18 individual spins in the product basis.
Only the coefficient vectors and the input integers are shared with the reduced procedure.
The final comparison imports the reduced procedure after this calculation.
"""
from collections import defaultdict
from fractions import Fraction as Q
from importlib import import_module
from itertools import product,combinations
from pathlib import Path
import json

def product_vector(word,vals):
    s=list(map(int,word))
    e=s.count(0)%2
    basis=[range(2)]*6+[range(1+2*u) for u in s]
    choices=[(0,1,1),(1,0,-1)]
    pair={ (0,0):choices,(1,0):[(0,0,1)],(1,1):[(0,1,1),(1,0,1)],(1,2):[(1,1,1)] }
    j=0
    norm=0
    out={}
    for a in product(*basis):
        if sum(a)!=3+sum(s):continue
        mid=a[6:].count(1)
        q=mid%2
        num=6+e+q-mid-s.count(0)
        assert num>=0 and num%2==0
        coeff=vals[j] << (num//2)
        norm+=vals[j]**2*(1+q)
        j+=1
        for poses in product(*(pair[k,v] for k,v in zip(s,a[6:]))):
            b=list(a[:6])
            c=coeff
            for left,right,sign in poses:
                b.extend((left,right));c*=sign
            key=tuple(b)
            assert len(key)==18 and sum(key)==9 and key not in out
            out[key]=c
    assert j==len(vals) and sum(x*x for x in out.values())==norm*2**(6+e)
    return out,2**(1-e)

def match_orbits(k):
    edges=list(combinations(range(7),2))
    remain={m for m in combinations(edges,k) if len({v for p in m for v in p})==2*k}
    orbits=[]
    while remain:
        first=min(remain)
        orb=[first];remain.remove(first)
        for m in orb:
            for g in [[0,1,3,2,4,5,6],[0,1,2,3,4,6,5],[0,4,5,6,1,2,3]]:
                u=tuple(sorted(tuple(sorted((g[a],g[b]))) for a,b in m))
                if u in remain:
                    remain.remove(u);orb.append(u)
                else:assert u in orb
        orbits.append(orb)
    # The coefficient table uses support order first, then the least matching.
    def index(orb):
        rep=min(orb)
        return sorted(v for pair in rep for v in pair),rep
    return sorted(orbits,key=index)

def direct(inputs,basis):
    # Sum all six local reduced density matrices without spin-sector compression.
    R=[[0]*128 for i in range(128)]
    norm=0
    for word,vals in inputs:
        v,mult=product_vector(word,vals)
        norm+=mult*sum(x*x for x in v.values())
        for i in range(6):
            j=(i+1)%6
            which=[j,i,6+2*i,7+2*i,(i+2)%6,6+2*j,7+2*j]
            rest=[r for r in range(18) if r not in which]
            groups=defaultdict(list)
            for a,x in v.items():
                loc=sum(a[h]<<slot for slot,h in enumerate(which))
                groups[tuple(a[h] for h in rest)].append((loc,x))
            for group in groups.values():
                for left,x in group:
                    row=R[left]
                    val=x*mult
                    for right,y in group:row[right]+=val*y
        print('Direct expansion',word,len(v),'nonzero-basis slots',flush=True)
    assert norm>0 and sum(R[i][i] for i in range(128))==6*norm
    # Z acts as +1 on equal bits, as -1 on unequal bits plus twice their swap.
    def evaluate(m):
        ans=0
        for i,row in enumerate(R):
            vec=[(i,1)]
            for a,b in m:
                if ((i>>a)^(i>>b))&1:
                    mask=(1<<a)|(1<<b)
                    vec=[t for j,c in vec for t in ((j,-c),(j^mask,2*c))]
            ans+=sum(c*row[j] for j,c in vec)
        return ans
    base=Q(evaluate([(0,1)])+evaluate([(0,4)]),16*norm)
    raw={k:[sum(evaluate(m) for m in orb) for orb in match_orbits(k)] for k in (1,2,3)}
    assert all(len(a)==len(raw[k]) for k,a in basis)
    return base,[Q(sum(x*y for x,y in zip(a,raw[k])),norm) for k,a in basis]

def main():
    if not __debug__:raise RuntimeError('Keep assertions enabled')
    data=Path(__file__).with_name('076_upper.json')
    inputs=json.loads(data.read_text())
    C=import_module('076_extended')
    first=direct(inputs,C.basis)
    second=import_module('076_upper').moments(data)
    assert len(first[1])==21 and first==second
    print('PASS: all 22 moments agree exactly in the original 18-spin product basis.')
if __name__=='__main__':main()
