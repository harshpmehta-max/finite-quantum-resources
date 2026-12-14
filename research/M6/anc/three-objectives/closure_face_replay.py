from closure_faces import *
import closure_smallface_impl as lower
from fractions import Fraction as F
from search import sc_lower
from model import Model
def main():
 rows0=json.loads((D/'closure_search.json').read_text())
 for i,row in enumerate(rows0):
  basis=np.array([complex(a,b) for a,b in row['h']]);lo=sc_lower(basis,10**6,row['atom']);assert lo==F(row['lo'])
  for n,up in row['lifts']:
   m=Model(n=='67');T=np.load(D/f'closure_search_{i}_{n}.npz')['T']
   assert m.upper(basis,10**6,[T])==F(up)>=lo
  mod=correct if i==0 else lower;mod.D=correct.D
  f=mod.Face('box_'+str(i));f.verify()
if __name__=='__main__':main()
