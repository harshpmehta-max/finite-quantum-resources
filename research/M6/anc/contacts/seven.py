from screen import *
from itertools import combinations
from fractions import Fraction as F

def model():
    m=np.zeros((5,5),complex)
    for i in range(3):m[i,(i+1)%3]=-.75-1j
    m[3,:3]=2.25;m[4,:3]=.5;m[3,4]=-.75
    return objective(m)

def contacts():
    zs=[]
    for w,t in [(1j,-1),(.6+.8j,1)]:
        for i in range(3):zs.append(np.r_[np.roll([1,w,w.conjugate()],i),1,t])
    zs.append(np.ones(5))
    return np.array(zs)

def jets(zs):
    rows=[]
    for z in zs:
        e=np.array([z[i].conj()*z[j] for i,j in combinations(range(5),2)])
        def row(v,c):return np.r_[c,v.real,v.imag]
        rows.append(row(e,1))
        for k in range(1,5):
            rows.append(row(1j*e*np.array([int(j==k)-int(i==k) for i,j in combinations(range(5),2)]),0))
    return np.stack(rows)

def modrank(A,p=1009):
    A=A.astype(np.int64)%p
    row=0
    for j in range(A.shape[1]):
        k=next((i for i in range(row,len(A)) if A[i,j]),None)
        if k is None:continue
        A[[k,row]]=A[[row,k]]
        A[row]=A[row]*pow(int(A[row,j]),-1,p)%p
        for i in range(row+1,len(A)):A[i]=(A[i]-A[i,j]*A[row])%p
        row+=1
    return row

if __name__=="__main__":
    H=model();Z=contacts();J=jets(Z)
    print("scores",np.einsum("bi,ij,bj->b",Z.conj(),H,Z).real)
    print("jet rank",modrank(np.rint(J*25)),np.linalg.svd(J,compute_uv=False))
    print("singleton rank",np.linalg.matrix_rank(Z))
    from full2 import run
    print(run("seven_scaled",4*H))
