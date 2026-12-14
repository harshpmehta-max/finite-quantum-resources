from closure_factor import *
from cert import acb,arb,arb_mat,acb_mat,star
from scipy.linalg import qr
def run():
 data=np.load(D0/'closure_trans_8_4.npz');ids=list(data['ids'])
 f=StrikeFace('trans',ids);P,J=f.spaces();n=f.N;r=4
 z=acb_mat([[acb(arb(float(x.real)),arb(float(x.imag))) for x in row] for row in data['Z']])
 Z=P*z
 def coord(M,k):
  return sum((M[i,j].real if v==1 else M[i,j].imag*int(v.imag))*1 for i,j,v in f.loc[k])
 E=Z*star(Z);res=[coord(E,k)-f.c[k] for k in range(f.nv)]
 ds=[]
 for v in (1,1j):
  for i in range(n):
   for j in range(r):
    Y=acb_mat(n,r)
    for k in range(n):Y[k,j]=P[k,i]*acb(int(complex(v).real),int(complex(v).imag))
    t=Y*star(Z);M=t+star(t)
    ds.append([coord(M,k) for k in range(f.nv)])
 a=np.array(ds,float).T
 sel=qr(a.T,pivoting=True)[2][:29];cols=qr(a[sel],pivoting=True)[2][:29]
 omit=[i for i in range(f.nv) if i not in sel]
 assert not arb_mat([list(J[i]) for i in omit]).det().contains(0)
 inv=arb_mat([[ds[j][i] for j in cols] for i in sel]).inv()
 err=inv*arb_mat([[res[i]] for i in sel])
 def fn(m):return sum(x*x for x in m.entries()).sqrt()
 rad=arb(1)/10**7
 assert fn(err)<rad/2
 # Coordinate map norm <= 2N by entrywise Frobenius and Cauchy-Schwarz (each entry contributes to at most two coordinates)
 assert 2*(2*n)*fn(inv)*rad<arb(1)/2
 print('trans rank <=4: 29x29 ball inverse, Frobenius norm',fn(inv),'Newton error',fn(err),'Lipschitz <1/2 on radius 1e-7, 10 omitted jets independent')
if __name__=='__main__':run()
