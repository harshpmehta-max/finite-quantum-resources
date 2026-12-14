from signed_affine import *
from cone import letter,shape,matches
from itertools import product
def point(ix,tag,eta):
    maps,n=diagrams();anchor=exact(maps,n,eta)
    zz=[F(s) for s in (HERE/(tag+str(ix)+'.point')).read_text().split()]
    seed=[F(round(z*2**64),2**64) for z in zz]
    chart=json.loads((HERE/'affine_chart.json').read_text());piv={p for p,row in chart}
    d=dict(zip(sorted(set(range(n))-piv),seed))
    for p,row in chart:d[p]=-sum(F(v)*d[j] for j,v in row)
    return maps,[anchor[i]+d[i] for i in range(n)]
def adj(w):
    return tuple((q+9 if q%18<9 else q-9) for q in reversed(w))
def build(ix,tag,eta,raw=None):
    if raw is None:maps,x=point(ix,tag,eta)
    else:maps,_=diagrams();x=raw
    den=lcm(*(v.denominator for v in x));xx=[int(q*den) for q in x]
    (HERE/f'primal_{ix}.json').write_text(json.dumps(dict(eta=str(eta),den=den,numerators=xx),separators=(',',':')))
    @lru_cache(None)
    def moment(w):
        sk=shape(w)
        if sk not in maps:return 0
        p=[];n=[]
        for a,s in zip(w,sk):(p if s%2 else n).extend(divmod(a%9,3))
        return sum(xx[maps[sk][i]] for i in matches(tuple(p),tuple(n)))
    ws=[()]+[(letter(2*h+b,i//3,i%3),letter(2*h+1-b,j//3,j%3)) for h,b,i,j in product(range(2),range(2),range(9),range(9))]
    adjw=[adj(w) for w in ws];N=len(ws)
    G=np.empty((N,N),dtype=object)
    for i in range(N):
        for j in range(i+1):G[i,j]=G[j,i]=moment(adjw[i]+ws[j])
    W=np.empty((N,81),dtype=object)
    for i,w in enumerate(adjw):
        for l,k in product(range(9),repeat=2):
            a,b=divmod(l,3);c,d=divmod(k,3)
            W[i,9*l+k]=sum(moment(w+(letter(2,o,b),letter(0,p,a),letter(1,p,c),letter(3,o,d))) for o,p in product(range(3),repeat=2))-int(l==k)*moment(w)
    assert all(W[i,9*l+k]==-W[i,9*(3*(l%3)+l//3)+(3*(k%3)+k//3)] for i in range(N) for l,k in product(range(9),repeat=2))
    # Schur complement on the exact support via FLINT. Export decimal integers.
    with (HERE/f'extension_{ix}.txt').open('w') as f:
        print(N,81,den,file=f);print(*map(int,G.ravel()),file=f);print(*map(int,W.ravel()),file=f)
    print('localizer contractions assembled',len(ws),flush=True)
if __name__=='__main__':
    import sys
    if len(sys.argv)>1 and sys.argv[1].endswith('.json'):
        obj=json.loads((HERE/sys.argv[1]).read_text());build(sys.argv[2],'',F(obj['eta']),[F(v,obj['den']) for v in obj['numerators']])
    else:
        i=int(sys.argv[1]) if len(sys.argv)>1 else 2
        build(i,'interior',list(map(F,('2/5','11/25','12/25','99/200','39/100','19/50','79/200')))[i])

