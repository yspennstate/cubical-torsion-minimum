"""Complete the residual box in the lattice lower bound.

Orient a length-two direction with both transverse sections of length
six along axis 3. Write a cycle as its three horizontal layers and
the intervening two section curves. Work over F2 until the final,
exact rational rank test.
"""
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import json
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from enumerate_box import cells, facets, independent, positions, require


def run():
    side = (1,2,2,2)
    F = list(cells(side,2))
    E = {e:i for i,e in enumerate(cells(side,1))}
    index = {f:i for i,f in enumerate(F)}
    cols = [[(E[e],v) for e,v in facets(f)] for f in F]
    cuts = [sum(1<<i for i,(p,a) in enumerate(F) if k in a and p[k]==s)
            for k,n in enumerate(side) for s in range(n)]
    f3 = list(cells(side[:3],2))
    e3 = list(cells(side[:3],1))
    idx = {e:i for i,e in enumerate(e3)}
    d3 = [sum(1<<idx[e] for e,v in facets(f)) for f in f3]
    def mask(cells3, v, t, vertical=False):
        return sum(1<<index[(cells3[i][0]+(t,),cells3[i][1]+((3,) if vertical else ()))]
                   for i in positions(v))
    # The end layers both have >= 2 faces. There are 10 horizontal
    # faces, so no horizontal layer can have more than 8 faces.
    choices = defaultdict(list)
    for n in range(9):
        for I in combinations(range(len(f3)), n):
            bd = face = 0
            for i in I:
                bd ^= d3[i]
                face |= 1<<i
            choices[(bd,n)].append(face)
    ends = [b for b,n in choices if b.bit_count()==6]
    ends = sorted(set(ends))
    left = defaultdict(list)
    right = defaultdict(list)
    for b in ends:
        for n in range(2,9):
            for v in choices.get((b,n),()):
                left[b,n].append(mask(f3,v,0)|mask(e3,b,0,True))
                right[b,n].append(mask(f3,v,2)|mask(e3,b,1,True))
    counts = Counter()
    hits=[]
    for a in ends:
        for b in ends:
            for l in range(2,9):
                if (a,l) not in left:
                    continue
                for r in range(2,11-l):
                    if (b,r) not in right:
                        continue
                    for v in choices.get((a^b,10-l-r),()):
                        h=mask(f3,v,1)
                        for bottom in left[a,l]:
                            for top in right[b,r]:
                                B = bottom|h|top
                                counts['assembled']+=1
                                if any((B&c).bit_count()<6 for c in cuts):
                                    continue
                                counts['after_cut_test']+=1
                                total=0
                                for i in positions(B):
                                    for j,s in cols[i]:
                                        total ^= 1<<j
                                require(total==0 and B.bit_count()==22,'cycle encoding')
                                if independent(B,cols):
                                    hits.append(hex(B))
    print(json.dumps(dict(side=side,curves=len(ends),counts=dict(counts),
                          independent=hits[:20],total=len(hits)),indent=2))


if __name__=="__main__":
    run()
