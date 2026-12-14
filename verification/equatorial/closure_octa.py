"""Integer symmetry-coordinate assembly used by the exact interval certificate.
The exact three generators are supplied by closure_octa_exact.run().
No numerical optimizer, fitted certificate, or historical payload is required.
"""
from words import adj, moment

def grp():
    raise RuntimeError("Exact generators must be supplied by the acceptance routine")

def layout(keys):
 acts=grp();keys=set(keys);coords={():[(0,1,0)]};dim=1;roots=[]
 for root in sorted(keys):
  if root in coords:continue
  pars={root:(0,0)};todo=[root];valid=set(range(8)) # allowed complex phases of root in units pi/8 modulo pi
  while todo:
   w=todo.pop();aa,t=pars[w]
   for p,e,h in acts:
    w1=tuple((1+int(p[abs(i)-1]))*(1 if i>0 else -1) for i in w)
    k,sg=moment(w1);ss=-sum((1 if i>0 else -1)*int(e[abs(i)-1]) for i in w)
    # anti: conjugate m(w)=zeta^ss conj^b m(k)
    aa1=(((-1)**h)*aa-ss)*sg%8;t1=t^int(h)^int(sg<0)
    if k not in pars:pars[k]=(aa1,t1);todo.append(k)
    else:
     aa0,t0=pars[k]
     valid={l for l in valid if (2*aa1+(-1)**t1*l-2*aa0-(-1)**t0*l)%16==0}
  rr=[0,4] if len(valid)==8 else sorted(valid)
  assert len(rr)<=2
  if len(valid) not in (8,1,0):raise Exception(valid)
  for k,(aa,t) in pars.items():coords[k]=[(dim+i,1,(2*aa+(-1)**t*l)%16) for i,l in enumerate(rr)]
  roots.extend([(root,l) for l in rr]);dim+=len(rr)
 return dim,coords,roots
