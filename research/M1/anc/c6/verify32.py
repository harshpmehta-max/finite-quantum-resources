"""Verify every six-axis unit-vector recipe without calling either search algorithm."""
from itertools import combinations,groupby
from collections import defaultdict,Counter
from fractions import Fraction as F
from pathlib import Path
import json
P=Path(__file__).resolve().parent
def verify(rows,lines):
    sides=[rows,[tuple(i for i,s in enumerate(rows) if j in s) for j in range(7)]]
    edges=sorted((i,j) for i in range(7) for j in rows[i])
    assert len(edges)==32
    hubs={(a,i) for a in (0,1) for i,s in enumerate(sides[a]) if len(s)==7}
    seen=defaultdict(set);triple=False
    for raw in lines:
        fields=raw.split();selected=None
        if fields[0]=='D':
            code,e,i,j=map(int,fields[1:5]);selected=(code//7,code%7,e,i,j)
            assert fields[1:5] and i<j
            seen[code,e].add((i,j))
        else:assert fields[0]=='T';triple=True
        recs,enc=fields[-2:];data=bytes.fromhex(enc);assert len(data)==len(edges)
        mask=dict(zip(edges,data));exceptions=set();rs=set();private=set();fixed=set()
        used=False
        for rec in recs.strip('/').split('/'):
            a,h,e,i,j,x,y,z=map(int,rec)
            assert (a,h) in hubs-rs and len({x,y,z})==3 and max(x,y,z)<6 and e!=h and i!=j
            rs.add((a,h));pick=(a,h,e,min(i,j),max(i,j))
            if selected==pick:used=True
            else:assert len(sides[a][e])==3
            cells=[(r,c) if not a else (c,r) for r,c in [(h,i),(h,j),(e,i),(e,j)]]
            assert private.isdisjoint(cells) and cells[3] not in fixed
            private.add(cells[3]);fixed.update(cells[:3])
            expected=[1<<x,1<<x,1<<y,(1<<y)|(1<<z)]
            assert list(map(mask.__getitem__,cells))==expected
            for r in (h,e):
                t=(a,r,min(i,j),max(i,j));assert t not in exceptions;exceptions.add(t)
        assert rs==hubs and (selected is None or used)
        for k,m in mask.items():assert m>0 and m<64 and m.bit_count()==(2 if k in private else 1)
        for a in (0,1):
            for r,row in enumerate(sides[a]):
                for i,j in combinations(row,2):
                    p,q=((r,i),(r,j)) if a==0 else ((i,r),(j,r))
                    assert bool(mask[p]&mask[q])==((a,r,i,j) in exceptions)
    if triple:return 'triple'
    for a,h in hubs:
        bad_indices=set()
        for e,row in enumerate(sides[a]):
            if e==h:continue
            missing=set(combinations(row,2))-seen[7*a+h,e]
            if not missing:return 'donor'
            bad_indices.update(z for pair in missing for z in pair)
        if sum((F(1,len(sides[1-a][i])) for i in range(7) if i not in bad_indices),F(0))>=1:return 'capacity'
    raise ValueError(rows)
def main():
    raws=(P/'atlas32.txt').read_text().splitlines();res=Counter();nrec=0
    blocks=(P/'atlas_recipes.txt').read_text().split('R ')[1:]
    assert len(blocks)==len(raws)==len(set(raws))
    for raw,block in zip(raws,blocks):
        head,*lines=block.splitlines();assert head==raw
        rows=[tuple(i for i in range(7) if a>>i&1) for a in map(int,raw.split())]
        if lines: res[verify(rows,lines)]+=1
        else: res['unresolved']+=1
        nrec+=len(lines)
    print(len(raws),nrec,res)
    (P/'atlas_proof.json').write_text(json.dumps(dict(supports=len(raws),checked_recipes=nrec,outcomes=res),indent=2))
if __name__=='__main__':main()
