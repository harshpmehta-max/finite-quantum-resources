from pathlib import Path
import json,gzip,hashlib
D=Path(__file__).resolve().parent
expected=[(8,25467,3,3),(9,314131,42,19),(10,2704051,1966,992)]
def count(p):
 with p.open('rb') as f:return sum(1 for line in f)
for k,a,b,c in expected:
 assert [count(D/f'push_cyc{k}.csv'),count(D/f'push_cyc{k}.csv.left'),count(D/f'push_cyc{k}.final')]==[a,b,c]
assert count(D/'push_trans8.csv')==52584
assert len(json.loads((D/'push_free10.json').read_text()))==16
assert len(json.loads((D/'push_trans8.hard').read_text()))==2837
print('Exhaustive partitions match reported counts.')

