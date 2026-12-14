from fractions import Fraction as F
import json
from pathlib import Path
root=Path(__file__).resolve().parent
cut=json.loads((root/'cut_0.json').read_text())
p=json.loads((root.parent/'cycle7/model_0_interior.json').read_text())
assert F(p['eta'])==F(2,5)
val=F(sum(int(v)*int(p['numerators'][int(i)]) for i,v in cut['row'].items()),cut['den']*p['den'])
assert val==F(cut['value']) and val < -F(2676,10000)
print(val)
