"""Exhaust the possible repeats at collision excess 1, 2, 3 in a four-side trace.
Slots 0..3 lie within one side. Slot 4+i is the boundary between i-1 and i.
A type for a repeated label is a disjoint family of slots. Non-repeated slots
do not enter this check. Boundary sizes alternate u,v; the upper bounds below
are affine on u,v >= 2 (a maximum of finitely many affine bounds is allowed).
"""
from itertools import combinations,combinations_with_replacement,product
from collections import Counter

def check():
    footprints=[{i} for i in range(4)]+[{(i-1)%4,i} for i in range(4)]
    types=[]
    for h in range(2,5):
        for s in combinations(range(8),h):
            if sum(len(footprints[i]) for i in s)!=len(set.union(*(footprints[i] for i in s))):continue
            owner={side:i for i in s for side in footprints[i]}
            gaps=set()
            for b in range(4):
                j,k=owner.get((b-1)%4,8),owner.get(b,8)
                if j!=k and max(j,k)<8 and min(j,k)<4:gaps.add(b)
            types.append((s,gaps))
    census=Counter()
    for r in range(1,4):
        for blocks in combinations_with_replacement(types,r):
            a=sum(len(s)-1 for s,_ in blocks)
            if a>3:continue
            census[a]+=1
            gaps=set.union(*(g for _,g in blocks))
            occ=Counter(i-4 for s,_ in blocks for i in s if i>=4)
            # A side with no repeated auxiliary keeps the entire connected core.
            # If it contains a repeated boundary, its slots cannot lie in a component
            # made of singletons alone. This sharpens the exceptional triple case.
            for side in range(4):
                if any(side in s for s,_ in blocks):continue
                left,right=side,(side+1)%4
                if occ[left]+occ[right]:
                    gaps=gaps-{left,right}
            for u,v in product([2,3,4,11,20],repeat=2):
                cap=[u,v,u,v]
                if any(occ[i]>cap[i] for i in range(4)):continue
                b=r+sum(cap[i]-occ[i] for i in gaps)
                assert 2*(u+v)+3*a-b>=8,(u,v,a,b,blocks)
    print('slot types',len(types),'multisets at excess 1,2,3',*[census[a] for a in range(1,4)])
if __name__=='__main__':
    check()
    print('PASS')

