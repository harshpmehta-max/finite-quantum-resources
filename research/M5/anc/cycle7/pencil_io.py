from signed_affine import *
from scipy import sparse
def read():
    with (HERE/'pencil.bin').open('rb') as f:
        n,den,k,l=map(int,np.fromfile(f,'<i4',4));ns=[]
        for ix in range(n):
            nr=int(np.fromfile(f,'<i4',1)[0]);ns.append(np.fromfile(f,'<i8',nr))
        rows,cols,z=map(int,np.fromfile(f,'<i4',3));ip=np.fromfile(f,'<i4',rows+1);js=np.fromfile(f,'<i4',z);vs=np.fromfile(f,'<i8',z)
    return ns,den,sparse.csr_matrix((vs,js,ip),shape=(rows,cols))
def main():
    ns,den,C=read()
    for ix in range(4):
        a=(HERE/f'seed{ix}.txt').read_text().splitlines();y=list(map(int,a[1].split()));off=0;counts=[0,0,0]
        for b in ns:
            m=len(b);i,j=np.triu_indices(m);idx=np.arange(len(i))+off
            ds=[i[k] for k in np.where((i==j)&(C.indptr[idx]==C.indptr[idx+1]))[0] if y[idx[k]]==0];counts[0]+=len(ds)
            for k in range(len(i)):
                if i[k] in ds or j[k] in ds:
                    if C.indptr[idx[k]]!=C.indptr[idx[k]+1]:counts[1]+=1
                    elif y[idx[k]]:counts[2]+=1
            off+=len(i)
        print(ix,counts)
if __name__=='__main__': main()

