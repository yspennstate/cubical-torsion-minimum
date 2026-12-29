"""Independent cross-checks of the witnesses and symmetry count."""
from itertools import product
from pathlib import Path
import json
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from enumerate_box import cells, positions, facets, require
from verify_surface import matrix, smith


def frozen(data):
    return frozenset((tuple(p),tuple(a)) for p,a in data)


def transform(B, permutation, reversal, side=(1,1,2,2)):
    return frozenset((tuple(side[i]-p[j]-(j in A) if reversal[i] else p[j]
                            for i,j in enumerate(permutation)),
                     tuple(i for i,j in enumerate(permutation) if j in A)) for p,A in B)


def run():
    here = Path(__file__).resolve().parent
    B = frozen(json.loads((here/'faces24.json').read_bytes()))
    other = frozen(json.loads((here/'independent24.json').read_bytes()))
    require(transform(other,(3,2,0,1),(0,0,1,0))==B, "congruence of the two witnesses")
    early = frozen(json.loads((here/'faces28.json').read_bytes()))
    require(smith(matrix(early))==[1]*27+[2], "earlier witness")
    F=list(cells((1,1,2,2),2))
    report=json.loads((here/'box_result.json').read_bytes())
    hits={frozenset(F[k] for k in positions(int(v,16))) for v in report['masks_in_face_order']}
    orbit={transform(B,p+q,s) for p in [(0,1),(1,0)] for q in [(2,3),(3,2)]
           for s in product(range(2),repeat=4)}
    require(len(orbit)==64 and hits==orbit, "one free orbit")
    walk="0001/23 0001/03 1001/23 1001/12 0011/01 0011/13 0001/23"
    loop=[tuple(tuple(map(int,q)) for q in z.split('/')) for z in walk.split()]
    require(set(loop)<=B, "missing square")
    factors=[]
    for f,g in zip(loop,loop[1:]):
        u,v=dict(facets(f)),dict(facets(g))
        e,=set(u)&set(v)
        factors.append(-u[e]*v[e])
    require(factors==[-1,1,1,1,1,1], "wrong closed walk")
    print("One free orbit of 64. Congruence, earlier example, and orientation walk verified.")


if __name__=='__main__':
    run()
