from common8 import *
import extension,subprocess
def run(path):
 eta,x=readpoint(path);extension.HERE=D;extension.build(path.stem,'',eta,x)
 f=D/('extension_'+path.stem+'.txt')
 exe=(D/'extension.exe') if (D/'extension.exe').exists() else OLD/'extension.exe'
 run=subprocess.run([str(exe),str(f)],capture_output=True,text=True,check=True)
 lines=run.stdout.strip().splitlines();h=[F(s.split()[-1]) for s in lines[1:]];rank=int(lines[0].split()[1]);assert 'consistency_failures 0' in lines[0]
 # Independent positivity check for the full G by its exact disconnected components.
 from verify import psd
 from scipy.sparse.csgraph import connected_components
 with f.open() as t:
  n,c,den=map(int,t.readline().split());g=np.array([int(z) for z in t.readline().split()],object).reshape(n,n)
 k,labels=connected_components(sparse.csr_matrix((g!=0).astype(int)),directed=False)
 ranks=[psd(g[np.ix_(labels==j,labels==j)]) for j in range(k)];assert min(ranks)>=0 and sum(ranks)==rank
 assert min(h)>0
 record=dict(eta=str(eta),G_rank=rank,components=ranks,range_failures=0,sym=str(h[0]),alt=str(h[1]),arrow_rank=9*rank+9)
 (D/(path.stem+'_raw_arrow.json')).write_text(json.dumps(record,indent=2))
 print('unreduced',eta,rank,[float(z) for z in h],flush=True)
if __name__=='__main__':run(Path(sys.argv[1]).resolve())

