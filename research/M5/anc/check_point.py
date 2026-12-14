from pathlib import Path
from fractions import Fraction as F
import json,sys
from verify import check
p=Path(sys.argv[1]); r=check(p)
assert r['affine']==45987 and r['old_PSD']==183 and F(r['cap'])<4 and r['arrow_ranks']==[38,34]
print('Accepted native inequalities and reduced arrow',r)
raw=json.loads(p.with_name(p.stem+'_raw_arrow.json').read_text())
assert raw['arrow_rank']==2610 and 2*F(raw['sym'])-F(raw['alt'])==1 and F(raw['alt'])>0
if F(r['eta'])==F(1889,5000):assert F('2.33e-7')<F(raw['alt'])<F('2.35e-7')
print('Archived raw receipt parsed; uncompressed elimination is a separate run.')
