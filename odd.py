"""Exclude small odd-primary obstructions by necessary geometric conditions.

The input projection lives in a three-dimensional box. A horizontal
layer of n faces is represented by its support, its covered edges,
and its singly covered edges. This first stage needs no field.
"""
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import sys
import json

sys.path.insert(0,str(Path(__file__).resolve().parent))
from enumerate_box import facets,positions
from equality import setup,echelon


def candidate_masks(mandatory,optional,low,high):
    k=mandatory.bit_count()
    if k>high or k+optional.bit_count()<low:
        return
    inds=[1<<t for t in positions(optional)]
    for n in range(max(low-k,0),min(len(inds),high-k)+1):
        for I in combinations(inds,n):
            yield mandatory|sum(I)


def classify(side):
    H,E,edges,col,cuts,encode=setup(side)
    vertex_masks=defaultdict(int)
    for j,e in enumerate(E):
        for v,_ in facets(e):
            vertex_masks[v]|=1<<j
    inc=list(vertex_masks.values())
    cap={(1,1,1,1):12,(1,1,1,2):20,(1,1,2,2):18,(1,2,2,2):14}[side]
    max_cross=cap-(6 if side[-1]==2 else 0)
    ends=defaultdict(list)
    middle=defaultdict(list)
    checks=Counter()
    closed,_=echelon(edges)
    bad=set(closed)-{0}
    # A rationally independent set of horizontal faces in dimension
    # three cannot contain any complete nonzero binary cycle.
    unit=[c for c in bad if c.bit_count()<=10]
    def data():
        yield 0,0,0,0
        bit=[1<<k for k in range(len(H))]
        def more(i,mask,cover,single,k):
            for j in range(i,len(H)):
                m=mask|bit[j]
                if k+1>=6 and any(not(v&~m) for v in unit):
                    continue
                a=edges[j]
                c=cover|a
                s=(single&~a)|(a&~cover)
                yield m,c,s,k+1
                if k<9:
                    yield from more(j+1,m,c,s,k+1)
        yield from more(0,0,0,0,0)
    status={}
    for m,c,s,k in data():
        checks['layers']+=1
        if k<=8 and s.bit_count()<=cap:
            middle[k].append((m,c,s))
        if k<2 or s.bit_count()>max_cross:
            continue
        for v in candidate_masks(s,c^s,6,max_cross):
            if k+v.bit_count()+6*(side[-1]-1)+2>24:
                continue
            if v not in status:
                status[v]=all((v&t).bit_count()!=1 for t in inc)
            if status[v]:
                ends[v].append((k,m))
                checks['end_masks']+=1
    return ends,middle,dict(checks)



def good_middle(mid,edge_count):
    # Use bit sets to intersect the conditions on each row. A mandatory
    # edge in a xor b must occur. A singleton must belong to a union b.
    tables={}
    for n,layers in mid.items():
        N=len(layers)
        nbyte=(N+7)//8
        c=[bytearray(nbyte) for _ in range(edge_count)]
        s=[bytearray(nbyte) for _ in range(edge_count)]
        for j,(m,cover,single) in enumerate(layers):
            for i in positions(cover):
                c[i][j//8]|=1<<(j%8)
            for i in positions(single):
                s[i][j//8]|=1<<(j%8)
        tables[n]=(list(x[0] for x in layers),[int.from_bytes(x,'little') for x in c],
                   [~int.from_bytes(x,'little') for x in s])
    def generate(a,b,mx):
        for n in range(mx+1):
            if n not in tables or n*4<(a^b).bit_count():
                continue
            masks,covered,not_single=tables[n]
            okay=(1<<len(masks))-1
            for j in positions(a^b):
                okay &= covered[j]
                if not okay:break
            if okay:
                for j in positions(((1<<edge_count)-1)^(a|b)):
                    okay &= not_single[j]
                    if not okay:break
            for i in positions(okay):
                yield n,masks[i]
    return generate


def process(side):
    H,E,edges,col,cuts,encode=setup(side)
    ends,mid,stage=classify(side)
    total=Counter()
    witnesses=[]
    mx={(1,1,1,1):12,(1,1,1,2):20,(1,1,2,2):18,(1,2,2,2):14}[side]
    bd=[sum(1<<i for i,_ in f) for f in col]
    generate=good_middle(mid,len(E))
    # First and last layers can be exchanged by reversing the last axis.
    for a,left in sorted(ends.items()):
        for b,right in ([(a,left)] if side[-1]==1 else sorted(ends.items())):
            if b<a:continue
            v=a.bit_count()+(b.bit_count() if side[-1]==2 else 0)
            if v>mx:continue
            allowed=24-v
            k=allowed-min(left)[0]-min(right)[0]
            if k<0:continue
            total['pairs']+=1
            for n,middle in ([(0,0)] if side[-1]==1 else generate(a,b,k)):
                total['interiors']+=1
                for nl,l in left:
                    if n+nl+2>allowed:continue
                    for nr,r in right:
                        if n+nl+nr>allowed or (a==b and r<l):continue
                        N=v+n+nl+nr
                        if N<3*sum(side):continue
                        total['assembled']+=1
                        B=encode((l,r),(a,)) if side[-1]==1 else encode((l,middle,r),(a,b))
                        if any((B&c).bit_count()<6 for c in cuts):continue
                        total['passes']+=1
                        piv={}
                        for i in positions(B):
                            u=bd[i]
                            while u:
                                j=u.bit_length()
                                if j not in piv:
                                    piv[j]=u
                                    break
                                u^=piv[j]
                            if not u:break
                        if len(piv)!=N:continue
                        total['binary_independent']+=1
                        witnesses.append((N,hex(B)))
    return dict(side=side,counts=dict(total),examples=witnesses[:5])


if __name__=='__main__':
    cases=[(1,1,1,1),(1,1,1,2),(1,1,2,2),(1,2,2,2)]
    print(json.dumps([process(side) for side in cases],indent=2))
