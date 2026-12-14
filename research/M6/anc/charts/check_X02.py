from fractions import Fraction as F
from itertools import permutations,combinations
from pathlib import Path
import json
def read(p):return json.loads(p.read_bytes())
def add(x,y):return (x[0]+y[0],x[1]+y[1])
def mul(x,y):return (x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def conj(x):return (x[0],-x[1])
def leading_det(g,d):
 total=(0,0)
 for perm in permutations(range(d)):
  parity=sum(perm[i]>perm[j] for i,j in combinations(range(d),2))
  t=((-1)**parity,0)
  for i,j in enumerate(perm):t=mul(t,g[i][j])
  total=add(total,t)
 assert total[1]==0
 return total[0]
def verify(base):
 a=read(base/'U3-original-joint_W5_random_227_cut_0123_proof.json')
 v=read(base/'U3-original-joint_W5_random_227_cut_0123_verified.json')
 y=[tuple(map(F,q)) for q in read(base/'M6-X02-exact-witness.json')]
 h1,h2=a['matrix_denominator'],a['phase_parameter_denominator']
 edges=[(0,1),(0,2),(0,3),(0,4),(1,3),(1,4),(2,3),(2,4)]
 labels=[[0,2,3,4],[0,1,3,4],[0,4,1,2],[0,3,1,2]]
 raw=[]; num=0
 for k,atoms in enumerate(a['atoms'],1):
  cols=labels[k-1]; block=[(0,0)]*8;mass=0
  for atom in atoms:
   m=atom['diag'];mass+=m
   g=[[(m,0) if i==j else (0,0) for j in range(4)] for i in range(4)]
   for (i,j),q in zip(combinations(range(4),2),atom['upper_entries']):g[i][j]=tuple(q);g[j][i]=conj(q)
   assert all(leading_det(g,j)>0 for j in range(1,5));num+=1
   t=atom['cayley_numerator'];s=atom['sign'];u=(F(s*(h2*h2-t*t),h2*h2+t*t),F(s*2*h2*t,h2*h2+t*t))
   for e,(i,j) in enumerate(edges):
    v0=(1,0) if i!=k else conj(u);v1=(1,0) if j!=k else u
    r=0 if i==k else cols.index(i);c=0 if j==k else cols.index(j)
    block[e]=add(block[e],mul(mul(v0,g[r][c]),v1))
  raw.append([tuple(F(x,mass) for x in q) for q in block])
 # The original certificate uses the first chart as reference and the real crosspolytope in the 16 split coordinates.
 eps=raw[0][0][0]/y[0][0]-1
 assert all(q==tuple(x/(1+eps) for x in q0) for q,q0 in zip(y,raw[0]))
 ds=[sum(abs(a-b) for e,f in zip(raw[0],v1) for a,b in zip(e,f)) for v1 in raw]
 assert max(ds)<=eps<=F(v['crosspolytope_mismatch_upper'])
 for yy,box in zip(y,v['projected_edge_intervals']):
  for x,interval in zip(yy,box):assert F(interval[0])<=x<=F(interval[1])
 r=next(r for r in read(base/'U3-original-jensen_cut_results.json') if r['name']=='wheel_four_chart_corner')
 g=F(r['normalized_Jensen_gap_lower_exact'])
 assert g==(F(r['four_chart_point_value'][0])-F(r['scalar_and_level2'][1]))/F(r['normalization'][1])
 assert g>F('0.00480107975711')
 return dict(positive_leading_minors=4*num,positive_gram_blocks=num,charts=len(raw),atoms_per_chart=[len(a) for a in a['atoms']],matrix_denominator=h1,cayley_denominator=h2,common_witness_reconstructed=True,common_coordinates_inside_archived_enclosures=True,mismatch_upper=v['crosspolytope_mismatch_upper'],margin_exact=str(g),comparison_status='quotient conditional on the supplied score endpoints; no upper dual is bundled')
if __name__=='__main__':
 import sys
 print(json.dumps(verify(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent),indent=2))

