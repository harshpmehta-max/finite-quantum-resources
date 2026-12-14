"""A quadratic 17-word certificate at D=2B for 0 < (C-B)/B <= 1."""
from c8_arc17 import *
file=D/'c8_flat17.json'
def build():
    out=[]
    for v0 in map(F,['1/4','1/3','1/2']):
        raw=np.load(D/f'c8_fl{v0.numerator}_{v0.denominator}.npz')['Q']*float(2*v0)
        out.append([[[str(F(float(val)).limit_denominator(2000)) for val in (x.real,x.imag)] for x in row] for row in raw])
    file.write_text(json.dumps(out))
def test():
    nodes=list(map(sp.Rational,['1/2','2/3','1']));data=json.loads(file.read_text());Q=sp.zeros(17)
    for j,h in enumerate(nodes):
        M=sp.Matrix([[sp.Rational(a)+sp.I*sp.Rational(b) for a,b in row] for row in data[j]])
        Q+=M*sp.prod((v-t)/(h-t) for t in nodes if h!=t)
    Q=Q.applyfunc(sp.expand);assert Q==Q.H
    verify(Q,4,v,v+v*v,2*v,v)
if __name__=='__main__':
    import sys
    if '--build' in sys.argv:build()
    test()

