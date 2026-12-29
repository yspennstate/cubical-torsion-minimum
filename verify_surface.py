"""Integer verification of a finite cubical boundary and its stack quotients.

Uses no external packages, network services or floating point calculations.
The input lists the lower corner and the two active axes of each square.
"""
from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path
from hashlib import sha256
import json


def require(ok, label):
    if not ok:
        raise ValueError(label)


def shift(c, axis, amount):
    p, a = c
    return p[:axis]+(p[axis]+amount,)+p[axis+1:], a


def facets(c):
    p, a = c
    for k, i in enumerate(a):
        low = p, a[:k]+a[k+1:]
        yield low, (-1)**k
        yield shift(low, i, 1), (-1)**(k+1)


def coface(c, i):
    p, a = c
    return p, tuple(sorted(a+(i,)))


def connected(graph):
    todo = [next(iter(graph))]
    seen = set(todo)
    while todo:
        z = todo.pop()
        for nxt in graph[z]:
            if nxt not in seen:
                todo.append(nxt)
                seen.add(nxt)
    return len(seen) == len(graph)


def smith(matrix):
    # Pivot by a smallest entry. Euclidean row and column operations
    # clear its cross. If a remaining entry is not divisible by it,
    # bring that entry onto the cross and reduce the pivot again.
    a = [list(row) for row in matrix]
    diagonal = []
    while a and a[0]:
        active = [(abs(t), i, j) for i,row in enumerate(a)
                  for j,t in enumerate(row) if t]
        if not active:
            break
        val, i, j = min(active)
        a[i], a[0] = a[0], a[i]
        for row in a:
            row[j], row[0] = row[0], row[j]
        if a[0][0] < 0:
            a[0] = [-x for x in a[0]]
        for i in range(1, len(a)):
            q = a[i][0]//val
            if q:
                a[i] = [x-q*y for x,y in zip(a[i], a[0])]
        for j in range(1, len(a[0])):
            q = a[0][j]//val
            if q:
                for row in a:
                    row[j] -= q*row[0]
        if any(row[0] for row in a[1:]) or any(a[0][1:]):
            continue
        bad = next((i for i,row in enumerate(a[1:],1)
                    if any(t % val for t in row[1:])), None)
        if bad is not None:
            a[0] = [x+y for x,y in zip(a[0], a[bad])]
            continue
        diagonal.append(val)
        a = [row[1:] for row in a[1:]]
    require(all(b % a == 0 for a,b in zip(diagonal,diagonal[1:])), "Smith divisibility")
    return diagonal


def matrix(B, axis=None):
    rows = {e for f in B for e,_ in facets(f)}
    if axis is None:
        return [[dict(facets(f)).get(e,0) for f in sorted(B)] for e in sorted(rows)]
    def bottom(cell):
        if axis in cell[1]:
            return None
        while True:
            prev = shift(cell, axis, -1)
            join = coface(prev, axis)
            if len(cell[1]) == 1:
                ok = join in B
            else:
                ok = all(g in B for g,_ in facets(join))
            if not ok:
                return cell
            cell = prev
    projected = {}
    for f in B:
        col = bottom(f)
        if col is None:
            continue
        signed = Counter()
        for e, v in facets(f):
            row = bottom(e)
            if row is not None:
                signed[row] += v
        signed = {k:v for k,v in signed.items() if v}
        require(col not in projected or projected[col]==signed, "inconsistent stack")
        projected[col] = signed
    cols = sorted(projected)
    return [[projected[f].get(e,0) for f in cols] for e in sorted({bottom(e) for e in rows}-{None})]


def certify(faces):
    B = {(tuple(x), tuple(a)) for x,a in faces}
    require(len(B)==len(faces), "duplicate squares")
    box = (1,1,2,2)
    for p,a in B:
        require(len(p)==4 and len(a)==2 and 0<=a[0]<a[1]<=3, "invalid dimensions")
        require(all(type(n) is int for n in p+a), "integer input required")
        require(all(0<=p[i]<=box[i]-(i in a) for i in range(4)), "outside box")
    links = defaultdict(lambda:defaultdict(set))
    incidence = defaultdict(list)
    for f in B:
        edges = dict(facets(f))
        vertices = defaultdict(list)
        for e, sign in edges.items():
            incidence[e].append((f, sign))
            for v, _ in facets(e):
                vertices[v].append(e)
        for v,(a,b) in vertices.items():
            links[v][a].add(b)
            links[v][b].add(a)
    require(all(len(I)==2 for I in incidence.values()), "edge degree")
    for graph in links.values():
        require(connected(graph) and all(len(set(s))==2 for s in graph.values()),
                "a vertex link is not a circle")
    dual = defaultdict(dict)
    for (f,a),(g,b) in incidence.values():
        dual[f][g] = dual[g][f] = -a*b
    require(connected(dual), "disconnected dual")
    sign = {min(B):1}
    todo = [min(B)]
    twist = False
    while todo:
        f = todo.pop()
        for g,v in dual[f].items():
            if g not in sign:
                sign[g] = v*sign[f]
                todo.append(g)
            elif sign[g] != v*sign[f]:
                twist=True
    require(twist, "orientable example")
    numbers = [len(links),len(incidence),len(B)]
    chi = numbers[0]-numbers[1]+numbers[2]
    require(chi==1 and numbers==[25,48,24], "cell counts")
    data = {}
    for i in [None,0,1,2,3]:
        mat = matrix(B,i)
        diag = smith(mat)
        require([x for x in diag if x>1]==[2], "wrong torsion")
        if i is None:
            require(diag==[1]*23+[2], "wrong whole Smith form")
        data[str(i) if i is not None else "original"]={
            "rows":len(mat), "columns":len(mat[0]), "rank":len(diag),
            "smith":diag}
    return dict(f_vector=numbers, euler_characteristic=chi, vertex_links="cycles",
                dual="connected, inconsistent orientation", defect=4*len(B)-2*len(B),
                matrices=data)


if __name__ == "__main__":
    f = Path(__file__).with_name("faces24.json").read_bytes()
    info=certify(json.loads(f))
    info["faces_sha256"]=sha256(f).hexdigest()
    print(json.dumps(info,indent=2))
