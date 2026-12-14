import itertools as it
from push_face import *
from push_kernel import cyc,adj
from cert import acb,arb,acb_mat,ctx,powers,degree,coeffs
from itertools import product
from collections import defaultdict
ctx.prec=256
def part(M,I,J):return acb_mat([[M[i,j] for j in J] for i in I])
def ids_by_qr(array,n):
    return list(map(int,la.qr(array,pivoting=True,mode='economic')[2][:n]))
def nullmat(V):
    ids=ids_by_qr(np.array(V.tolist(),complex),5);extra=[j for j in range(V.ncols()) if j not in ids]
    coef=-part(V,range(5),ids).solve(part(V,range(5),extra));N=acb_mat(V.ncols(),len(extra))
    for i,u in enumerate(ids):
        for j in range(len(extra)):N[u,j]=coef[i,j]
    for j,v in enumerate(extra):N[v,j]=1
    return N
def run():
    source=json.loads((D0/'push_free10.json').read_text())[0]
    r,h,H,contacts=coeffs('cyc');tar={():h}
    for i,j in it.combinations(range(5),2):
        u=cyc(adj(w[i])+w[j]);v=cyc(adj(w[j])+w[i]);tar[u]=-H[i,j];tar[v]=-H[j,i]
    for pair in [(5,7),(6,8),(13,28),(15,29),(37,39),(47,63),(49,61),(49,63),(52,53)]:
        ids=sorted(set(source)|set(pair));ww=[w[j] for j in ids];e=ids.index(pair[0])
        V=acb_mat([[powers(z,degree(t,4)) for t in ww] for z in contacts])
        N=nullmat(V.conjugate()) # columns belong to ker(conj(V)); Q=N T N*
        pairs=defaultdict(list)
        for i,j in product(range(12),repeat=2):pairs[cyc(adj(ww[i])+ww[j])].append((i,j))
        keys=list(pairs);keys.append('diagonal');pairs['diagonal']=[(e,e)]
        def row(key):return [sum((N[i,a]*N[j,b].conjugate() for i,j in pairs[key]),acb(0)) for a,b in product(range(7),repeat=2)]
        mat=acb_mat([row(k) for k in keys])
        selected=ids_by_qr(np.array(mat.tolist(),complex).T,49)
        rhs=acb_mat([[tar.get(keys[k],0),int(keys[k]=='diagonal')] for k in selected])
        ans=part(mat,selected,range(49)).solve(rhs)
        mats=[N*acb_mat([[ans[7*i+j,l] for j in range(7)] for i in range(7)])*N.conjugate().transpose() for l in range(2)]
        approx=[np.array(Q.tolist(),complex) for Q in mats]
        seen=0;stack=[(0,8)];deep=0
        while stack:
            a,b=stack.pop();t=(a+b)/2;rad=(b-a)/2;C=approx[0]+t*approx[1]
            col=ids_by_qr(C,5);rr=ids_by_qr(C[:,col].T,5)
            block=part(mats[0],rr,col)+part(mats[1],rr,col)*acb(arb(t,rad))
            if block.det().contains(0):
                assert rad>2**-25
                stack.extend([(a,t),(t,b)])
            else:seen+=1;deep=max(deep,round(np.log2(4/rad)))
        print(pair,'verified covering intervals',seen,'deepest bisection',deep,flush=True)
if __name__=='__main__':run()
