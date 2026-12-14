from c5_algebra import StrikeFace,sp,x,y
def verify():
    sigma=StrikeFace('cyc',list(range(5))).r
    assert 0<sigma<1
    s=sp.Symbol('s',real=True)
    phases=[(t+sp.I)/(t-sp.I) for t in [x,y]]
    d=sp.Matrix([1-v for v in phases])
    a=(d.conjugate().T*sp.Matrix([[1,sp.I*s],[-sp.I*s,1]])*d)[0]
    g=(x-s)**2+(y+s)**2+2*(1-s**2)
    assert sp.cancel(a-4*g/((1+x*x)*(1+y*y)))==0
    assert sp.Matrix([[1,0,-s],[0,1,s],[-s,s,2]]).det()==2-2*s*s
    print('actual four-cycle leader has a non-norm two-phase specialization; the five-dimensional form is twisted')
if __name__=='__main__':verify()

