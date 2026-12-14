import json
import push_mod as m
from push_kernel import rows,exp
from pathlib import Path
D=Path(__file__).resolve().parent
W=rows(False)
for ix in json.loads((D/'push_free10.json').read_bytes()):
 words=[W[j] for j in ix]
 A=m.data([m.ex.index(exp(w)) for w in words],words)
 assert A is not None and m.nmat(A[:,:-1]).rank()==(len(ix)-5)**2==25
print('16/16 cyclic compressed coefficient systems have full 25-column rank modulo 401.')
