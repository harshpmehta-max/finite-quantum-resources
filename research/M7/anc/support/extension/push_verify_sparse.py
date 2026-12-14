from pathlib import Path
import gzip,json
from push_chord import certify,prepare
from push_patterns import assemble
from push_pattern_exact import verify
from push_cliques import checks,basis_cliques
from push_trans_free import supports,grouping
from universal_faces import check,face,coeffs,ex
from push_face import StrikeFace,w
from push_kernel import adj,cyc
from model import moment
import itertools as it
D=Path(__file__).resolve().parent
def read(name):return json.load(gzip.open(D/name,'rt'))
def rows0(path):return [list(map(int,line.split(','))) for line in path.read_text().splitlines()]
def main():
 for k in [8,9,10]:
  good,left=read(f'push_duals{k}.json.gz')
  assert sorted(rows0(D/f'push_cyc{k}.final'))==sorted([s for s,_ in good]+[s for s,_ in left])
  tar=coeffs('cyc')
  for s,y in good:assert check(face([ex[i] for i in s],'cyc',tar),y,2**32)
  assert len(left)==(2 if k==10 else 0)
 print('All remaining scalar cycle duals and partitions verified.')
 good,bad=read('push_trans8_ob.json.gz');hard=json.loads((D/'push_trans8.hard').read_text())
 assert sorted(hard)==sorted([s for s,_ in good]+bad)
 tar=coeffs('trans')
 for s,y in good:assert check(face([ex[i] for i in s],'trans',tar),y,2**32)
 ab,good,rest=read('push_trans_free.json.gz')
 assert sorted(grouping(supports(bad)))==sorted((tuple(s),n) for x in [ab,good,rest] for s,n,*_ in x)
 for s,n in ab:
  ks={moment(adj(w[i])+w[j])[0] for i in s for j in s}
  assert any(moment(adj(w[i])+w[j])[0] not in ks for i,j in it.combinations(range(5),2))
 for s,n,y in good:assert check(StrikeFace('trans',s),y,2**32)
 patterns=json.loads((D/'push_chord.json').read_text());assert [s for s,n,h in rest]==[s for s,_ in patterns]
 assert all(certify(s,2)[1]==rr[0]==[] and certify(s,3)[1]==rr[1] for s,rr in patterns)
 proofs=read('push_pattern_duals.json.gz');cl=json.loads((D/'push_cliques.json').read_text())
 assert sorted((s,m) for s,rr in patterns for m in rr[1])==sorted((s,m) for s,m,y in proofs+cl)
 for s,m,y in proofs:
  f,idx,ms,A,b=assemble(s,m);assert verify(f,idx,y)
 for s,m,y in cl:
  f=StrikeFace('trans',s);checks(f,basis_cliques(s,m),y,2**32)
 print('Transitive: every eight-word support excludes ranks two and three.')
if __name__=='__main__':main()
