"""Independent exact equality check for the four-dimensional grid.

The separate smaller-box computation covers widths <= (1,1,2,2).
Here use normalized coordinate order and consider every other possible
box of a minimum family with 24 squares and cuts of size at least six.
"""
import json
from collections import Counter,defaultdict
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from enumerate_box import basis,cells,facets,independent,positions,require


def span(gens):
    v=0
    yield v
    for i in range(1,1<<len(gens)):
        v^=gens[(i&-i).bit_length()-1]
        yield v


def setup(side):
    F=list(cells(side,2))
    rows={e:i for i,e in enumerate(cells(side,1))}
    col=[[(rows[e],s) for e,s in facets(f)] for f in F]
    cuts=[sum(1<<i for i,(p,a) in enumerate(F) if k in a and p[k]==t)
          for k,n in enumerate(side[:-1]) for t in range(n)]
    fidx={f:i for i,f in enumerate(F)}
    side3=side[:-1]
    H=list(cells(side3,2))
    E=list(cells(side3,1))
    eidx={e:i for i,e in enumerate(E)}
    edges=[sum(1<<eidx[e] for e,s in facets(f)) for f in H]
    layer=[[1<<fidx[(p+(t,),a)] for p,a in H] for t in range(side[-1]+1)]
    cross=[[1<<fidx[(p+(t,),a+(3,))] for p,a in E] for t in range(side[-1])]
    cache={}
    def lift(t,v,kind=0):
        key=(t,v,kind)
        if key not in cache:
            tab=cross[t] if kind else layer[t]
            cache[key]=sum(tab[i] for i in positions(v))
        return cache[key]
    def encode(layers,curves):
        return (sum(lift(t,v) for t,v in enumerate(layers))
                |sum(lift(t,v,1) for t,v in enumerate(curves)))
    return H,E,edges,col,cuts,encode


def echelon(edges):
    pivots={}
    kernel=[]
    for f,e in enumerate(edges):
        mask=1<<f
        while e:
            j=e.bit_length()-1
            if j not in pivots:
                pivots[j]=(e,mask)
                break
            r,v=pivots[j]
            e^=r
            mask^=v
        else:
            kernel.append(mask)
    def filling(e):
        v=0
        while e:
            r,mask=pivots[e.bit_length()-1]
            e^=r
            v^=mask
        return v
    return list(span(kernel)),filling


def six_curves(E):
    # In the full box a six-edge even graph is a simple circuit.
    graph=defaultdict(list)
    for j,e in enumerate(E):
        (v,_),(w,_)=list(facets(e))
        graph[v].append((w,1<<j))
        graph[w].append((v,1<<j))
    curves=set()
    def extend(start,path,mask):
        for v,e in graph[path[-1]]:
            if len(path)==6:
                if v==start:
                    curves.add(mask|e)
            elif v>start and v not in path:
                extend(start,path+[v],mask|e)
    for v in graph:
        extend(v,[v],0)
    return sorted(curves)


def allowed_layers(f,kernel):
    g=defaultdict(list)
    for cycle in kernel:
        mask=f^cycle
        n=mask.bit_count()
        if 2<=n<=10:
            g[n].append(mask)
    return dict(g)


def two(side,H,E,edges,encode,result):
    kernel,fill=echelon(edges)
    full=(min(side)==2)
    cap=12 if full else 14
    if full:
        curves=six_curves(E)
    else:
        curves=sorted(y for y in span(basis(edges)) if y.bit_count() in (6,8))
    maps={a:fill(a) for a in curves}
    fillings={a:allowed_layers(f,kernel) for a,f in maps.items()}
    result.update(curves=len(curves),closed=len(kernel))
    for a,left in fillings.items():
        for b,right in fillings.items():
            length=a.bit_count()+b.bit_count()
            if length>cap:
                continue
            result['ordered_pairs']+=1
            budget=24-length
            base=maps[a]^maps[b]
            options=defaultdict(list)
            for i,li in left.items():
                for j,rj in right.items():
                    v=budget-i-j
                    if v>=0:
                        options[v].append((li,rj))
            for q in kernel:
                m=base^q
                for li,rj in options.get(m.bit_count(),()):
                    for l in li:
                        for r in rj:
                            yield encode((l,m,r),(a,b))


def small_layers(edges,lower,upper):
    for n in range(lower,upper+1):
        for I in combinations(range(len(edges)),n):
            m=b=0
            for i in I:
                m+=1<<i
                b^=edges[i]
            yield m,b,n


def three(side,H,E,edges,encode,result):
    ends=defaultdict(list)
    mlim=18 if sum(side)==8 else 20
    for m,a,n in small_layers(edges,2,4):
        if 6<=a.bit_count()<=mlim-12:
            ends[n,a].append(m)
    mids=list(small_layers(edges,0,2))
    for (nl,a),left in ends.items():
        for h1,d1,n1 in mids:
            b=a^d1
            if b.bit_count()<6:
                continue
            for h2,d2,n2 in mids:
                if nl+n1+n2>4:
                    continue
                c=b^d2
                length=a.bit_count()+b.bit_count()+c.bit_count()
                if c.bit_count()<6 or length>mlim:
                    continue
                nr=24-length-nl-n1-n2
                for r in ends.get((nr,c),()):
                    for l in left:
                        yield encode((l,h1,h2,r),(a,b,c))


def examine(side):
    H,E,edges,col,cuts,encode=setup(side)
    aux=Counter()
    count=passed=ind=0
    generate=two if side[-1]==2 else three
    for v in generate(side,H,E,edges,encode,aux):
        count+=1
        if any((v&c).bit_count()<6 for c in cuts):
            continue
        passed+=1
        bd=0
        for i in positions(v):
            for j,s in col[i]:
                bd^=1<<j
        require(v.bit_count()==24 and bd==0,"not a binary cycle")
        if independent(v,col):
            ind+=1
    return dict(side=side,assembled=count,pass_cuts=passed,rationally_independent=ind,aux=dict(aux))


if __name__=='__main__':
    cases=[(1,1,1,3),(1,1,2,3),(1,2,2,3),(1,1,3,3),(1,2,2,2),(2,2,2,2)]
    print(json.dumps([examine(side) for side in cases],indent=2))
