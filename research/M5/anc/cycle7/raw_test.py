from signed_affine import *
from itertools import product
from cone import matches,shape,letter
def main(name):
    o=json.loads((HERE/name).read_text());x=o['numerators'];d=o['den'];eta=F(o['eta']);maps,n=diagrams()
    @lru_cache(None)
    def moment(w):
        sk=shape(w)
        if sk not in maps:return 0
        a=[];b=[]
        for l,t in zip(w,sk):(a if t%2 else b).extend(divmod(l%9,3))
        return sum(x[maps[sk][k]] for k in matches(tuple(a),tuple(b)))
    def target(i,j):
        a,b=divmod(i,3);c,e=divmod(j,3)
        return ((3-eta)*int(i==j)-3*(1-eta)*int((a,b)==(e,c)))/6
    choi=0
    for u,v,s,t in product(range(9),repeat=4):
        assert moment((18+u,v,9+s,27+t))==d*target(u,t)*target(v,s);choi+=1
    # All uncompressed component forms of the polarized terminal identity, including every neutral two-letter multiplier.
    words=[()]+[(9*(2*h+ss)+i,9*(2*h+1-ss)+j) for h,ss,i,j in product(range(2),range(2),range(9),range(9))]
    ret=0
    for w in words:
        m=moment(w)
        for i,j,a,b in product(range(3),repeat=4):
            z=0
            for o,p in product(range(3),repeat=2):
                z+=moment(w+(letter(2,p,j),letter(0,o,i),letter(1,o,a),letter(3,p,b)))
                z+=moment(w+(letter(2,p,i),letter(0,o,j),letter(1,o,b),letter(3,p,a)))
            assert z==2*m*int((i,j)==(a,b));ret+=1
    record=dict(eta=str(eta),raw_product=choi,raw_terminal=ret,failures=0)
    print(record);(HERE/(Path(name).stem+'_raw.json')).write_text(json.dumps(record))
if __name__=='__main__':
    import sys
    main(sys.argv[1])

