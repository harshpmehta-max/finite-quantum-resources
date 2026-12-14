"""Explicit invariant-coefficient SDP assembly and numerical solve. Python, NumPy, SciPy, SCS."""
from itertools import permutations,product
from functools import lru_cache,reduce
from math import gcd
from pathlib import Path
from collections import Counter
import json, sys,struct,subprocess, argparse
import numpy as np
from scipy import sparse
from blocks import grade
P=Path(__file__).resolve().parent
def skcode(sk):
    v=0
    for s in sk:v=4*v+s+1
    return v
def letter(s,o,i):return (s//2)*18+(s%2)*9+3*o+i
def shape(w):return tuple(2*(a//18)+(a%18)//9 for a in w)
def allowed(s):return not grade([(a//2,(-1,1)[a%2]) for a in s])
@lru_cache(None)
def perms(n):return tuple(permutations(range(n)))
def diagrams():
    ids={};maps={}
    for l in (0,2,4,6):
        for sk in product(range(4),repeat=l):
            if not allowed(sk):continue
            if l==0:ids[(),()]=0;maps[sk]=[0];continue
            orders=[]
            for rev in (False,True):
                for i in range(l):
                    order=tuple((i+(-j if rev else j))%l for j in range(l))
                    kind=tuple(sk[k]^int(rev) for k in order)
                    orders.append((kind,rev,order))
            m=min(x[0] for x in orders); arrangements=[]
            sig=[j for j in range(2*l) if sk[j//2]%2]
            neg=[j for j in range(2*l) if not sk[j//2]%2]
            for k,rev,order in orders:
                if k!=m:continue
                seq=[2*r+i for r in order for i in range(2)]
                plus=[a for a in seq if (sk[a//2]%2)^rev]
                minus=[a for a in seq if not ((sk[a//2]%2)^rev)]
                v0,v1=(neg,sig) if rev else (sig,neg)
                arrangements.append((rev,[v0.index(a) for a in plus],[minus.index(a) for a in v1]))
            out=[]
            for perm in perms(l):
                iv=[0]*l
                for a,b in enumerate(perm):iv[b]=a
                # pair i on the plus side with perm[i] on the minus side
                mm=min(tuple(dst[(iv if rev else perm)[j]] for j in src) for rev,src,dst in arrangements)
                key=m,mm
                out.append(ids.setdefault(key,len(ids)))
            maps[sk]=out
    return maps,len(ids)
@lru_cache(None)
def matches(pos,neg):
    if sorted(pos)!=sorted(neg):return ()
    return tuple(int(i) for i,perm in enumerate(perms(len(pos))) if all(pos[j]==neg[p] for j,p in enumerate(perm)))
def pp(sk,extra):
    signs=[a%2 for a in sk for j in range(2)]+list(extra)
    n=sum(signs)
    for pos in product(range(3),repeat=n):
        if pos and (pos[0]!=0 or any(v>1+max(pos[:k]) for k,v in enumerate(pos) if k)):continue
        for neg in sorted(set(permutations(pos))):
            ps,ns=iter(pos),iter(neg)
            ix=[next(ps) if a else next(ns) for a in signs]
            yield tuple(letter(a,ix[2*i],ix[2*i+1]) for i,a in enumerate(sk)),ix[2*len(sk):]
def constraints(maps, depolarizing_control=False, probe_eta=None):
    eq={};xs=[];rhs=[]
    def add(row,b=0,probe=None):
        z=sorted((j,int(v)) for j,v in row.items() if v)
        if not z:
            assert not b
            return
        d=reduce(gcd,[abs(v) for j,v in z]+[abs(b)])*(1 if z[0][1]>0 else -1)
        key=tuple((j,v//d) for j,v in z)
        from fractions import Fraction
        target=(Fraction(probe,d) if probe is not None else Fraction(b,d)) if probe_eta is not None else b//d
        b=b//d
        if key in eq:
            assert eq[key]==b
            return
        eq[key]=b;xs.append(key);rhs.append(target)
    def term(c,w,f=1):
        sk=shape(w);p=[];n=[]
        for a,s in zip(w,sk):(p if s%2 else n).extend(divmod(a%9,3))
        for i in matches(tuple(p),tuple(n)):c[maps[sk][i]]+=f
    add({0:1},1)
    for sk in maps:
        if len(sk)>4:continue
        for mode in (0,1):
            for w,(i,j) in pp(sk,(1-mode,mode)):
                for tm in (0,1):
                    c=Counter();d=2*tm
                    for k in range(3):
                        ext=(letter(d+1,k,i),letter(d,k,j)) if mode==0 else (letter(d,i,k),letter(d+1,j,k))
                        term(c,w+ext)
                    if i==j:term(c,w,-1)
                    add(c)
    target=(2,0,1,3)
    for w,_ in pp(target,()):
        f=1;fprobe=81
        for a,b in ((w[0],w[3]),(w[1],w[2])):
            o,i=divmod(a%9,3);p,j=divmod(b%9,3)
            f*=(3*int((o,i)==(p,j)) if depolarizing_control else
                4*int((o,i)==(p,j))-3*int((o,i)==(j,p)))
            if probe_eta is not None:
                fprobe*=((3-probe_eta)*int((o,i)==(p,j))-3*(1-probe_eta)*int((o,i)==(j,p)))/6
        c=Counter();term(c,w,81);add(c,f,fprobe if probe_eta is not None else None)
    for sk in maps:
        if len(sk)>2:continue
        for w,(i,j,a,b) in pp(sk,(0,0,1,1)):
            c=Counter()
            for i0,i1,a0,a1 in ((i,j,a,b),(j,i,b,a)):
                for o,p in product(range(3),repeat=2):
                    term(c,w+(letter(2,p,i1),letter(0,o,i0),letter(1,o,a0),letter(3,p,a1)))
            if (i,j)==(a,b):term(c,w,-2)
            add(c)
    cap=Counter()
    for a,b,o,p in product(range(3),repeat=4):
        term(cap,(letter(2,o,a),letter(3,o,b),letter(2,p,b),letter(3,p,a)))
    return xs,rhs,sorted(cap.items())
def save_maps(maps,n):
    with (P/"maps.bin").open("wb") as f:
        f.write(struct.pack("ii",n,len(maps)))
        for s,v in maps.items():
            f.write(struct.pack("ii",skcode(s),len(v)));f.write(np.array(v,dtype=np.int32).tobytes())
    with (P/"basis.bin").open("wb") as f:
        vs=json.loads((P/"highest.json").read_text());f.write(struct.pack("i",len(vs)))
        for block in vs:
            f.write(struct.pack("i",len(block)))
            for v in block:
                f.write(struct.pack("i",len(v)));f.write(np.array(v,dtype=np.int32).tobytes())
def run(exe,steps,reuse=False,prefix="numeric",rho=1.e-6,pdhg=False,accelerate=False,assemble_only=False):
    maps,n=diagrams();print("invariant coefficients",n,flush=True)
    if not reuse:save_maps(maps,n)
    xs,b,cut=constraints(maps);print("linear equality tests",len(xs),flush=True)
    if not reuse:subprocess.run([str(exe.resolve())],cwd=P,check=True)
    if assemble_only:return
    blocks=json.loads((P/"highest.json").read_text())
    scales=[]
    for block in blocks:
        norms=[sum(v*v for _,v in w)**.5 for w in block]
        for j in range(len(block)):
            for i in range(j,len(block)):scales.append((1 if i==j else np.sqrt(2))/(norms[i]*norms[j]))
    a=np.fromfile(P/"gram.bin",dtype=np.int32).reshape(-1,3)
    psd=sparse.coo_matrix((-a[:,2]*np.asarray(scales)[a[:,0]],(a[:,0],a[:,1])),shape=(len(scales),n)).tocsc()
    row=[];col=[];val=[]
    for r,ls in enumerate([*xs,cut]):
        for j,x in ls:row.append(r);col.append(j);val.append(x)
    L=sparse.coo_matrix((val,(row,col)),shape=(len(xs)+1,n)).tocsr()
    norms=np.maximum(np.sqrt(np.asarray(L.multiply(L).sum(axis=1)).ravel()),1)
    eq=sparse.diags(1/norms)@L
    A=sparse.vstack([eq,psd],format="csc")
    b=np.r_[np.r_[b,4]/norms,np.zeros(len(scales))]
    print("A shape",A.shape,"nnz",A.nnz,flush=True)
    if pdhg:
        from first_order import fit
        return fit(A,b,len(xs),list(map(len,blocks)),steps,P,prefix,accelerate)
    import scs
    # Solve numerically only. Return exact multipliers or a certified model separately.
    sol=scs.solve(dict(A=A,b=b,c=np.zeros(n)),dict(z=len(xs),l=1,s=[len(v) for v in blocks]),
        max_iters=steps,eps_rel=1.e-6,eps_abs=1.e-6,verbose=True,rho_x=rho,
        **({"linear_solver":"cpu_indirect"} if hasattr(scs,"LinearSolver") else {"use_indirect":True}))
    print(sol["info"],flush=True)
    np.savez_compressed(P/(prefix+"_point.npz"),x=sol["x"],y=sol["y"],s=sol["s"])
    (P/(prefix+"_status.json")).write_text(json.dumps(sol["info"],default=str))
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--assembler",type=Path,required=True);ap.add_argument("--iters",type=int,default=1000)
    ap.add_argument("--reuse-gram",action="store_true")
    ap.add_argument("--output-prefix",default="numeric")
    ap.add_argument("--rho",type=float,default=1.e-6)
    ap.add_argument("--pdhg",action="store_true")
    ap.add_argument("--accelerate",action="store_true")
    ap.add_argument("--assemble-only",action="store_true")
    args=ap.parse_args();run(args.assembler,args.iters,args.reuse_gram,args.output_prefix,args.rho,args.pdhg,args.accelerate,args.assemble_only)
