from pathlib import Path
import sys,json,subprocess
from fractions import Fraction as F
d=Path(__file__).resolve().parent/'cycle7'
before=json.loads((d/'dual_chart.json').read_text())
subprocess.run([sys.executable,'dual_chart.py'],cwd=d,check=True)
r=json.loads((d/'dual_chart.json').read_text());assert r==before
a,b,c=map(F,r['coeff']); f=lambda x:(a*x+b)*x+c
lo,hi=F(3750509407,10**10),F(3750509408,10**10)
assert f(lo)<0<f(hi) and min(2*a*F(3,8)+b,a+b)>0
print('Confirmed exact rational dual and strict root enclosure',str(lo),str(hi))
