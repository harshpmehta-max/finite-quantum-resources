from extension import *
from collections import Counter
from pathlib import Path
import sys
def main(ix,tag='interior'):
    eta=list(map(F,('2/5','11/25','12/25','99/200','39/100','19/50','79/200','77/200','31/80')))[ix]
    maps,x=point(ix,tag,eta);anchor=exact(maps,len(x),eta)
    words=[()]+[(letter(2*h+b,i//3,i%3),letter(2*h+1-b,j//3,j%3)) for h,b,i,j in product(range(2),range(2),range(9),range(9))]
    # Column has norm squared two on the alternating test |01>-|10>.
    D=2**20;lin=Counter({0:2*D**2});z={}
    for l in (HERE/f'extension_{ix}.txt.alt').read_text().splitlines():
        nums=list(map(int,l.split()));z[nums[0]]=nums[1:]
    @lru_cache(None)
    def loc(w):
        sk=shape(w)
        if sk not in maps:return ()
        p=[];n=[]
        for a,s in zip(w,sk):(p if s%2 else n).extend(divmod(a%9,3))
        return tuple(maps[sk][i] for i in matches(tuple(p),tuple(n)))
    def add(w,v):
        for j in loc(w):lin[j]+=v
    for row in range(9):
        ids=[i for i,l in z.items() if l[row]]
        for p,i in enumerate(ids):
            w=adj(words[i]);u=z[i][row]
            for j in ids[:p+1]:add(w+words[j],u*z[j][row]*(1+int(i!=j)))
            for col,sg in [(1,1),(3,-1)]:
                a,b=divmod(row,3);c,d=divmod(col,3);coef=-2*D*u*sg
                for o,k in product(range(3),repeat=2):
                    add(w+(letter(2,o,b),letter(0,k,a),letter(1,k,c),letter(3,o,d)),coef)
                if row==col:add(w,-coef)
    val=sum(v*x[i] for i,v in lin.items())/D**2
    print('exact alternative cut at submitted model',float(val),flush=True)
    assert val<0
    raw={i:j for i,j in lin.items() if j};(HERE/f'cut_{ix}.json').write_text(json.dumps(dict(den=D**2,row=raw,value=str(val)),separators=(',',':')))
    c0=sum(v*anchor[i] for i,v in lin.items());chart=json.loads((HERE/'affine_chart.json').read_text()); piv={p for p,_ in chart}
    for p,rr in reversed(chart):
        zz=lin.pop(p,0)
        for j,v in rr:lin[j]-=zz*F(v)
    fre=sorted(set(range(len(x)))-piv);terms=[c0]+[F(lin[i]) for i in fre];q=lcm(*(v.denominator for v in terms))
    with (HERE/f'side{ix}.txt').open('w') as f:print(q*D**2,*[int(v*q) for v in terms],file=f)
if __name__=='__main__':main(int(sys.argv[1]),sys.argv[2] if len(sys.argv)>2 else 'interior')

