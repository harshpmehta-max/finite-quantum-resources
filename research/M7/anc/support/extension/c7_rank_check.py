from c7_rank import *
import gzip
def run():
    with gzip.open(D/'c7_farkas.json.gz','rt',encoding='utf8') as f:proof=json.load(f)
    peel.powers=powers;peel.degree=degree
    surviving=[j for j in sorted(set(range(65))-set(parent)) if peel.study('trans',parent,(j,))]
    assert set(surviving)==set(map(int,proof)) and len(surviving)==35
    ncert=0;graph=0
    for j in surviving:
        ix=parent+[j];adj,opt,grp,ok=prepare(ix);_,masks=certify(ix,3);ys=proof[str(j)]
        assert set(masks)==set(map(int,ys))
        if not masks:graph+=1;continue
        f=StrikeFace('trans',ix);assert f.c[0].contains(8);out,b=mat(f)
        for mask in masks:
            act={tuple(sorted((i,k))) for i in range(9) for k in range(9) if adj[i]>>k&1}|{t for h,t in enumerate(opt) if mask>>h&1}
            M=arb_mat(list(map(list,zip(*[a for e,a in out if e in act]))))
            Y=arb_mat([ys[str(mask)]])
            assert abs((Y*b)[0,0])>8*sum(abs(q) for q in (Y*M).entries());ncert+=1
    assert (ncert,graph)==(528,25)
    print('all 528 supplied integer masks verified on 10 supports; all graphs excluded on 25 others',flush=True)
if __name__=='__main__':run()

