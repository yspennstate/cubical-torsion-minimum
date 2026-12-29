"""Search the 1 x 1 x 2 x 2 rectangular grid using integer arithmetic.

We test all nonzero binary cycles of support at most 24 for rational
column independence. This checks the size of a smallest even-torsion
support in this particular grid. It does not minimize the rank defect
among larger supports, or cover the unrestricted infinite lattice.
"""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify_surface import facets, require, certify


def cells(side, dim):
    for a in combinations(range(len(side)),dim):
        for p in product(*(range(n+1-(i in a)) for i,n in enumerate(side))):
            yield p,a


def positions(mask):
    while mask:
        v = mask & -mask
        yield v.bit_length()-1
        mask ^= v


def basis(vectors):
    echelon = {}
    for v in vectors:
        while v:
            i = v.bit_length()-1
            if i in echelon:
                v ^= echelon[i]
            else:
                echelon[i] = v
                break
    return list(echelon.values())


def independent(support, columns):
    # Rational column rank by sparse exact elimination. All operations
    # here are on Python integers, without modular rank shortcuts.
    pivots = {}
    for k in positions(support):
        col = dict(columns[k])
        while col:
            j = min(col)
            if j not in pivots:
                pivots[j] = col
                break
            pivot = pivots[j]
            a,b = pivot[j],col[j]
            if a != 1:
                col = {i:a*x for i,x in col.items()}
            for i,x in pivot.items():
                v = col.get(i,0)-b*x
                if v:
                    col[i]=v
                else:
                    col.pop(i,None)
        else:
            return False
    return True


def run():
    sides=(1,1,2,2)
    F = list(cells(sides,2))
    facets_index = {f:j for j,f in enumerate(F)}
    edges = {e:i for i,e in enumerate(cells(sides,1))}
    columns = [[(edges[e],v) for e,v in facets(f)] for f in F]
    r2 = len(basis(sum(1<<i for i,v in col) for col in columns))
    generators = basis(sum(1<<facets_index[f] for f,v in facets(c))
                       for c in cells(sides,3))
    require(len(generators)==len(F)-r2==24, "cycle span dimension")
    edge_bits = [sum(1<<i for i,v in col) for col in columns]
    for gen in generators:
        z=0
        for f in positions(gen):
            z ^= edge_bits[f]
        require(z==0, "generator has boundary")
    counts = Counter()
    hits=[]
    v=0
    for n in range(1,1<<len(generators)):
        v ^= generators[(n & -n).bit_length()-1]
        m = v.bit_count()
        if m>24:
            continue
        counts[m]+=1
        if independent(v, columns):
            hits.append(v)
    require(hits and min(x.bit_count() for x in hits)==24, "unexpected minimum")
    input_data=json.loads(Path(__file__).with_name("faces24.json").read_bytes())
    chosen=sum(1<<facets_index[(tuple(p),tuple(a))] for p,a in input_data)
    require(chosen in hits,"published example absent")
    for support in hits:
        certify([F[i] for i in positions(support)])
    result=dict(box=sides, edges=len(edges), squares=len(F), binary_boundary_rank=r2,
                dimension=len(generators), cycles=(1<<len(generators))-1,
                checked_by_size=dict(sorted(counts.items())),
                minimum_even_torsion_support_in_box=min(x.bit_count() for x in hits),
                number_of_minimizers=len(hits), example_in_search=True,
                masks_in_face_order=[hex(m) for m in sorted(hits)])
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    run()
