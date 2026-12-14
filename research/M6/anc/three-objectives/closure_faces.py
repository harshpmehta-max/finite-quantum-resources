from pathlib import Path
import sys
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D/'referee/mn_certificates/kl'))
from faces import *
import correct
from correct import Face
D=Path(__file__).resolve().parent
correct.D=D/'closure_newfaces';correct.D.mkdir(exist_ok=True)
def run():
 rows0=json.loads((D/'closure_search.json').read_text())
 (correct.D/'box.json').write_text(json.dumps(rows0))
 for i,row in enumerate(rows0):
  roots=optima(matH(row));_,h,L=isolate(row,np.angle(roots[0][1][1:]));print(i,h,'min diagonal',min(float(L[k,k].real) for k in range(4)),'rank1 PSD feasibility',l1(L),'relative tops',[round(roots[0][0]-v[0],8) for v in roots[:5]],flush=True)
  if not l1(L):
   f=Face('box_'+str(i))
   if not (correct.D/(f.name+'_face.npz')).exists():f.fit()
   f.verify()
if __name__=='__main__':run()
