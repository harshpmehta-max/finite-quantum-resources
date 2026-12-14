from c7_rank import *
import cert,push_chord as ch
def key(word):
    ex=degree(word,4)
    def nn(p):return tuple(a for j,k in enumerate(p,1) for a in [j if k>0 else -j]*abs(k))
    a=nn(ex);b=nn([-t for t in ex]);return (a,1) if a<=b else (b,-1)
def run():
    # Known feasible control: whole parent and unrestricted entries. A separating Farkas certificate must fail.
    f=StrikeFace('trans',parent);out,b=mat(f)
    fl=arb_mat(list(map(list,zip(*[a for edge,a in out]))))
    assert not sep(fl,b,None) and f.c[0].contains(8)
    cert.moment=key;ch.moment=key
    ex={degree(w[k],4):k for k in parent}
    for k in range(65):ex.setdefault(degree(w[k],4),k)
    result={}
    for k in sorted(set(ex.values())-set(parent)):
        ix=parent+[k];adj,opt,groups,ok=ch.prepare(ix)
        _,masks=ch.certify(ix,3)
        f=StrikeFace('trans',ix);out,b=mat(f);left=[]
        for mask in masks:
            act={tuple(sorted((i,k))) for i in range(9) for k in range(9) if adj[i]>>k&1}|{t for h,t in enumerate(opt) if mask>>h&1}
            M=arb_mat(list(map(list,zip(*[a for edge,a in out if edge in act]))))
            if not sep(M,b,None):left.append(mask)
        result[k]=[len(masks),len(left)];print(k,result[k],flush=True)
        (D/'c7_laurent.json').write_text(json.dumps(result))
if __name__=='__main__':run()

