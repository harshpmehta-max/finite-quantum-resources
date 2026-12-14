import zipfile,io,sys,ast,numpy as np,hashlib,json,math,random,itertools
from pathlib import Path
from fractions import Fraction
from decimal import Decimal,localcontext,ROUND_CEILING,ROUND_FLOOR
archive=Path(sys.argv[1]); out=Path(sys.argv[2]) if len(sys.argv)>2 else None
assert hashlib.sha256(archive.read_bytes()).hexdigest()=="b0328da43a060da1fdc1dcefbb0e8f07d07f5bcb9f7d47122c398f2255e711f7"
z=zipfile.ZipFile(archive)
M=1<<20;S=1<<22
tree=ast.parse(z.read('rectangular/rect_opt.py'));block=[n for n in tree.body if isinstance(n,(ast.FunctionDef,ast.ClassDef)) and n.name in ('equipartition','Model')]
for n in block:
 if n.name=='Model':n.body=[w for w in n.body if isinstance(w,ast.FunctionDef) and w.name=='__init__']
exec(compile(ast.Module(body=block,type_ignores=[]),'<archived support>','exec'))
tree=ast.parse(z.read('rectangular/certify_rect.py'));block=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in ('matrix_norm','interval_grids','rigorous_summaries','cancellation_counts')]
f=next(n for n in block if n.name=='interval_grids');assert isinstance(f.body[-1],ast.Return)
f.body[-1].value.elts += [ast.Name(id='P',ctx=ast.Load()),ast.Name(id='Q',ctx=ast.Load())]
exec(compile(ast.fix_missing_locations(ast.Module(body=block,type_ignores=[])),'<archived certificate kernels>','exec'))
for q in (3,4,5):
 for seed in (211,809):
  model=Model(q,seed);payload=z.read(f'rectangular/grams_{q}_{seed}.npz')
  f=np.load(io.BytesIO(payload),allow_pickle=False);R=f['real'].astype(np.int64);I=f['imag'].astype(np.int64)
  counts=cancellation_counts(model,R,I)
  Vh=hashlib.sha256();gridlo=[];gridhi=[];widths=[];minpos=[];p_arrays=[];q_arrays=[]
  for i in range(model.m):
   X=np.eye(model.d,dtype=np.int64)*M;Y=np.zeros_like(X)
   X[model.ib,model.jb]=R[i];X[model.jb,model.ib]=R[i];Y[model.ib,model.jb]=I[i];Y[model.jb,model.ib]=-I[i]
   ev,le,eta,P,Q=interval_grids(X,Y);egrid=math.ceil(eta*M)
   gridlo.append(np.maximum(0,le-egrid));gridhi.append(le+egrid);widths.append(eta);minpos.append(Fraction(int(le[0]),M)-eta)
   p_arrays.append(P);q_arrays.append(Q)
   for a in (P,Q):Vh.update(a.astype('<i8',copy=False).tobytes(order='C'))
  got=rigorous_summaries(gridlo,gridhi,q);expected=json.loads(z.read(f'rectangular/cert_{q}_{seed}.json'))
  assert counts==expected['cancellation'] and min(minpos)>0
  assert got['area_lower']>=expected['area_lower'] and got['area_upper_for_witness']<=expected['area_upper_for_witness'] and got['entropy_upper_bits']<=expected['entropy_upper_bits'] and got['purity_lower']>=expected['purity_lower'],(got,expected)
  if out is not None:
   with (out/f'M12-rounded-eigenvectors-{q}-{seed}.npz').open("xb") as fh: np.savez_compressed(fh,P=np.stack(p_arrays),Q=np.stack(q_arrays),scale=S)
  print(json.dumps({'q':q,'seed':seed,'dimension':model.d,'row_count':model.m,'cert':got,'lambda_floor':str(min(minpos)),'largest_eta':str(max(widths)),'counts':counts,'round_array_sha256':Vh.hexdigest(),'original_npz_sha256':hashlib.sha256(payload).hexdigest()}),flush=True)
