from c6_geometry import identities
identities()

from c6_sat import lattice,D,s
from pathlib import Path
import re,json
K,_=lattice('full')
text=(D.parents[1]/'M7_word_support_K3.tex').read_text(encoding='utf-8')
table=text.split('Root numerator',1)[1].split('end{tabular}',1)[0]
pairs=re.findall(r'\\\(([\d,]+)\\\)&\\\(\(([-\d,]+)\)\\\)',table)
seen=set()
for label,w in pairs:
 vec=s.Matrix(list(map(int,w.split(','))))
 odd=tuple(i+1 for i,z in enumerate(vec) if z%2)
 assert tuple(map(int,label.split(',')))==odd and odd not in seen
 assert (vec.T*K*vec)[0]==-8 and (K*vec)[1]==0
 seen.add(odd)
tab=json.loads((D/'c6_sat_full.json').read_bytes())
assert len(seen)==7 and seen=={tuple(i+1 for i,z in enumerate(g['generators'][0]) if (z//4)%2) for g in tab['groups'] if g['index']==2}
print('All seven literal printed root numerators: correct cosets, norm -8, F2 intersection zero.')
