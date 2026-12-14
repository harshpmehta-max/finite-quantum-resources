import zipfile,io,json,sys,numpy as np,hashlib,math
from fractions import Fraction as F
from decimal import Decimal
from pathlib import Path
path=Path(sys.argv[1])
assert hashlib.sha256(path.read_bytes()).hexdigest()=="b0328da43a060da1fdc1dcefbb0e8f07d07f5bcb9f7d47122c398f2255e711f7"
z=zipfile.ZipFile(path); pol=json.loads(z.read('exact_witness_spectra.json')); grid=json.loads(z.read('mub/primary_grid.json'),parse_float=Decimal)
assert len(pol)==len(grid)==55
T=1<<56; SAFE=1<<112
def val(c,k):
 x=c[0];w=1
 for t in c[1:]:w*=T;x=x*k+t*w
 return x
def bracket(c,a):
 m=round(float(a)*T)
 for e in range(40,51):
  l,u=m-(1<<e),m+(1<<e); vl,vu=val(c,l),val(c,u)
  if vl*vu<0:break
 else:raise ValueError(('no bracket',a))
 while u-l>1<<16:
  h=(u+l)//2; vh=val(c,h)
  if not vh:return (F(h,T),F(h,T))
  if vl*vh<0:u=h
  else:l=h;vl=vh
 return F(l,T),F(u,T)
def deflate(p,root,n):
 for _ in range(n):
  a=[p[0]]
  for c in p[1:]:a.append(c+root*a[-1])
  assert a.pop()==0
  p=a
 return p
def int_root(nn,p):
 if p==2:return math.isqrt(nn)
 l,u=0,1<<((nn.bit_length()+p-1)//p)
 while u-l>1:
  m=(u+l)//2
  if m**p<=nn:l=m
  else:u=m
 return l
outs=[]; maxgap=F(0);maxwidth=F(0);disjoint={i:0 for i in range(12,18)};not_contained=dict(disjoint);total=0
for a,b in zip(pol,grid):
 q,label=a['q'],a['trace_label']; assert(q,label)==(b['q'],b['trace_label'])
 if label.startswith('t'): tl=tu=F(int(label[1:]))
 else:
  ex=2 if label=='sqrt' else 3; y=q*SAFE**ex; j=int_root(y,ex)
  tl=F(j,SAFE);tu=tl if j**ex==y else F(j+1,SAFE)
 if 'coefficients_descending' not in a:
  h=(q-1)//2; I=[((tl-h)/(q-h),(tu-h)/(q-h),q-h),(F(1),F(1),h)]
 else:
  p=list(map(int,a['coefficients_descending']))
  m=np.load(io.BytesIO(z.read('mub/'+b['primary_matrix'])),allow_pickle=False)
  vv=list(np.linalg.eigvalsh(m['A']+1j*m['B']));out=[]
  known={(7,'sqrt'):(-25973513018,4),(11,'t4'):(-24988893135,5)}.get((q,label))
  if known:
   k,n=known;p=deflate(p,k,n);out.append((F(k),F(k),n));vv=[v for v in vv if abs(v-k)>0.0001];assert len(vv)==q-n
  assert len(vv)==len(p)-1
  out += [(*bracket(p,v),1) for v in vv];out.sort()
  assert sum(n for l,u,n in out)==q and all(u<l2 for (l,u,_),(l2,u2,_) in zip(out,out[1:]))
  I=[(tl/q+l/(1<<36),tu/q+u/(1<<36),n) for l,u,n in out]
 assert all(u<l2 for (l,u,_),(l2,u2,_) in zip(I,I[1:]))
 vals=sorted(map(F,b['primal_spectrum']));flat=[(l,u) for l,u,n in I for _ in range(n)];assert len(flat)==len(vals)==q;total+=q
 for (l,u),v in zip(flat,vals):
  maxgap=max(maxgap,abs(l-v),abs(u-v));maxwidth=max(maxwidth,u-l)
  for k in disjoint:
   scale=10**k;v0=round(v*scale);rlo=F(2*v0-1,2*scale);rhi=F(2*v0+1,2*scale)
   disjoint[k]+=int(u<rlo or l>rhi)
   not_contained[k]+=int(l<=rlo or u>=rhi)
 outs.append([q,label,[[str(l),str(u),n] for l,u,n in I]])
j=json.dumps(outs,separators=(',',':')).encode()
summary={'rows':len(outs),'eigenvalues_with_multiplicity':total,'isolating_intervals':sum(len(x[2]) for x in outs),'max_enclosure_width':str(maxwidth),'max_float_discrepancy_over_bracket_upper':float(maxgap),'archived_decimal_rounded_interval_disjoint':disjoint,'not_strictly_contained_in_archived_rounding_cell':not_contained,'certificate_byte_length':len(j),'certificate_sha256':hashlib.sha256(j).hexdigest()}
if len(sys.argv)>2:
 with Path(sys.argv[2]).open("xb") as f:f.write(j)
print(json.dumps(summary,indent=2))
