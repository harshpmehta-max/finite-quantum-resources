from common8 import *
from audit import audit
def psd(rows):
 n=len(rows);a=np.array(rows,dtype=object);p=1;r=0
 while len(a):
  diag=list(np.diag(a));k=max(range(len(diag)),key=diag.__getitem__)
  if min(diag)<0:return -1
  if diag[k]==0:return -1 if a.any() else r
  if k:a[[0,k]]=a[[k,0]];a[:,[0,k]]=a[:,[k,0]]
  pivot=a[0,0];A=pivot*a[1:,1:]-np.outer(a[1:,0],a[0,1:]);assert not (A%p).any();a=A//p;p=pivot;r+=1
 return r
def check(path):
 eta,x=readpoint(path);q=lcm(*(a.denominator for a in x));nums=list(map(lambda a:int(q*a),x));A=sparse.load_npz(D/'reduced_original.npz');sizes=json.loads((D/'arrow_sizes.json').read_text())['norms'];y=[]
 for i in range(A.shape[0]):
  l,r=A.indptr[i:i+2]; y.append(sum(int(v)*nums[j] for j,v in zip(A.indices[l:r],A.data[l:r])))
 out=[];i=0
 for k,nm in enumerate(sizes):
  n=len(nm);j,t=np.triu_indices(n);h=np.empty((n,n),object);nr=len(j);h[j,t]=h[t,j]=y[i:i+nr];i+=nr;h[0,0]+=(1+k)*q
  out.append(psd(h))
 audit(path);native=json.loads((path.parent/(path.stem+'_audit.json')).read_text())
 status={'eta':str(eta),'cap':native['cap'],'affine':native['affine_rows'],'old_PSD':native['PSD'],'arrow_ranks':out};(path.parent/(path.stem+'_arrow.json')).write_text(json.dumps(status,indent=2));print(status,flush=True);return status
def export(tag,name):
 files={'381':'best_primal.json','400':'model_0_interior.json','440':'model_1_interior.json','480':'model_2_interior.json','495':'model_3_interior.json'}
 eta,x=readpoint(OLD/files[tag]);d=np.load(D/(name+'.npy'));chart=json.loads((OLD/'affine_chart.json').read_text());pivs={p for p,_ in chart};fre=sorted(set(range(len(x)))-pivs)
 h=dict(zip(fre,[F(round(a*2**70),2**70) for a in d]))
 for p,terms in chart:h[p]=-sum(F(v)*h[j] for j,v in terms)
 path=D/(name+'.json');savepoint(path,eta,[z+h[i] for i,z in enumerate(x)]);return path
if __name__=='__main__':
 if sys.argv[1]=='export':check(export(sys.argv[2],sys.argv[3]))
 else:check(Path(sys.argv[1]))

