from pathlib import Path
import os,sys,json
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
D=Path(__file__).resolve().parent
OLD=D/'cycle7'
sys.path.insert(0,str(OLD))
import signed_affine as sa
from fractions import Fraction as F
from functools import lru_cache
from collections import Counter
from math import lcm
import numpy as np
from scipy import sparse, linalg as la
from extension import adj
from cone import letter,shape,matches
from itertools import product
def readpoint(path):
 o=json.loads(Path(path).read_text());return F(o['eta']),[F(z,o['den']) for z in o['numerators']]
def savepoint(path,eta,x):
 den=lcm(*(u.denominator for u in x));path.write_text(json.dumps(dict(eta=str(eta),den=den,numerators=[int(z*den) for z in x]),separators=(',',':')))
def tangent():
 chart=json.loads((OLD/'affine_chart.json').read_text());pivs={p for p,_ in chart};free=sorted(set(range(15281))-pivs)
 dirs={j:{i:F(1)} for i,j in enumerate(free)}
 for p,red in chart:
  a=Counter()
  for j,coeff in red:
   for i,v in dirs[j].items():a[i]-=F(coeff)*v
  dirs[p]={k:v for k,v in a.items() if v}
 ls=np.array([(j,i,int(756*v)) for j,row in dirs.items() for i,v in row.items()],np.int64)
 return sparse.coo_matrix((ls[:,2],(ls[:,0],ls[:,1])),shape=(15281,len(free))).tocsr(),free

