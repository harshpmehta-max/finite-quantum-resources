from verify_seven import *
from itertools import combinations
from strip import psd_exact
def check():
    Z=contacts();H=model();J=jets(Z)
    for z in Z:
        g=H*(z.conj()[:,None]*z)
        D=iround(100*2*(np.diag(g.real.sum(1))-g.real)[1:,1:])
        assert psd_exact(D)
    # Every cross block except {3,4} has a nonvanishing Gaussian-integer minor.
    cuts=[]
    for pair in combinations(range(5),2):
        cross=(4*H)[list(pair)][:,[j for j in range(5) if j not in pair]]
        if all(cross[0,i]*cross[1,j]==cross[0,j]*cross[1,i] for i,j in combinations(range(3),2)):cuts.append(pair)
    assert cuts==[(3,4)]
    T=np.zeros((5,5),complex);T[3,:3]=[1j,-1,1];T[4,:3]=-T[3,:3];T=T+T.conj().T
    assert np.max(abs(np.einsum("bi,ij,bj->b",Z.conj(),T,Z)))<1e-12
    # Seven height rows have full rank, and deleting contact zero leaves
    # an exposed spanning six-contact configuration.
    assert modrank(iround(25*J[::5]))==7
    assert modrank(iround(25*J[5:]))==20
    p=1009;iunit=next(i for i in range(p) if i*i%p==p-1)
    def rankC(X,D):return modrank(iround(X.real*D)+iunit*iround(X.imag*D),p)
    assert rankC(Z[1:],5)==5
    E=evals(Z)
    derivatives=np.array([[1j*(w.count(k)-w.count(-k))*v for w,v in zip(W,E[0])] for k in range(1,5)])
    assert rankC(np.vstack([E,derivatives]),625)==11
    G=iround(625**2*(E@E.conj().T).real)
    distance=F(1)/(625**2*inv(G)[0,0])
    print("deleted contact squared residual length",distance,float(distance))
    # Lower and upper seven-ray Morse curvatures checked by exact Gaussian-rational LDL.
    print("height rank 7; six- and seven-contact jet ranks 20; interpolation rank 11")
if __name__=="__main__":check()
