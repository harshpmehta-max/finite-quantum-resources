from signed_affine import *
from extension import point
import sys
ETAS=list(map(F,('2/5','11/25','12/25','99/200','39/100','19/50','79/200','77/200','31/80','153/400','61/160','303/800','609/1600')))
def export(ix,tag):
    maps,x=point(ix,tag,ETAS[ix]);_,_,cap=constraints(maps,probe_eta=ETAS[ix])
    h=sum(x[j]*k for j,k in cap)
    if h>4:
        # The affine anchor has cap three. Any adjustment is subjected to all original Gram tests.
        anchor=exact(maps,len(x),ETAS[ix]);t=F(2)*(h-4)/(h-3);x=[a+t*(b-a) for a,b in zip(x,anchor)]
    q=lcm(*(v.denominator for v in x));(HERE/f'model_{ix}_{tag}.json').write_text(json.dumps(dict(eta=str(ETAS[ix]),den=q,numerators=[int(v*q) for v in x]),separators=(',',':')))
def audit(path):
    r=json.loads(path.read_text());eta=F(r['eta']);q=r['den'];x=r['numerators'];maps,n=diagrams();assert len(x)==n
    rows,b,cap=constraints(maps,probe_eta=eta)
    def dot(row):return F(sum(x[j]*a for j,a in row),q)
    assert len(rows)==45987 and all(dot(r)==rhs for r,rhs in zip(rows,b));limit=dot(cap);assert limit<=4
    rank=[];bad=[]
    for ib,H in enumerate(integral_blocks(x,q)):
        n=len(H);p=1;r=0
        while len(H):
            ds=[int(v) for v in np.diag(H)];h=max(range(len(H)),key=ds.__getitem__)
            if min(ds)<0:bad.append(ib);break
            if not ds[h]:
                if H.any():bad.append(ib)
                break
            if h:H[[h,0]]=H[[0,h]];H[:,[h,0]]=H[:,[0,h]]
            piv=H[0,0];B=piv*H[1:,1:]-np.outer(H[1:,0],H[0,1:]);H,rem=np.divmod(B,p) if B.dtype!=object else (B//p,B%p)
            assert not rem.any();p=piv;r+=1
        rank.append(r)
    record=dict(eta=str(eta),rank=rank,cap=str(limit),negative=bad,affine_rows=len(rows),PSD=len(rank)-len(bad),den=q)
    (path.parent/(path.stem+'_audit.json')).write_text(json.dumps(record));print(path.stem,record['PSD'],record['cap'],flush=True)
if __name__=='__main__':
    if sys.argv[1]=='export':
        i=int(sys.argv[2]);tag=sys.argv[3];export(i,tag);audit(HERE/f'model_{i}_{tag}.json')
    else:audit(Path(sys.argv[1]))




