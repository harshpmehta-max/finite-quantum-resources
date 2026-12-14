from signed_affine import *
from collections import Counter
from math import isqrt
C6=HERE/'cycle6_base'
sys.path.insert(0,str(C6))
from metric import metric_cost
def main():
    cf=json.loads((C6/'focus_0.375_dual.json').read_text());s=cf['factor_denominator']**2;cm=cf['cap_multiplier'];mult=cf['equalities']
    maps,n=diagrams();rows,default,cap=constraints(maps);r=np.zeros(n,dtype=object)
    for k,rr in zip(mult,rows):
        for i,v in rr:r[i]+=k*v
    for i,v in cap:r[i]+=cm*v
    g=np.fromfile(BASE/'gram.bin',dtype=np.int32).reshape(-1,3);vec=[]
    for u in cf['gram_factors']:
        u=np.array(u,dtype=object);ii,jj=np.triu_indices(len(u));vec.extend((u@u.T)[ii,jj]*(1+(ii!=jj)))
    vec=np.array(vec,dtype=object)
    for i in range(0,len(g),60000):
        a,b,c=g[i:i+60000].T;np.subtract.at(r,b,vec[a]*c.astype(object))
    orbits={min(ids):(sk,ids) for sk,ids in maps.items() if sk};chart=json.loads((HERE/'affine_chart.json').read_text())
    R0=int(r[0]);r[0]=0;delta=np.zeros(n,dtype=object)
    # Eliminate low pivot components. Only homogeneous low-chart rows are used.
    for p,ls in chart:
        if p>=133:continue
        z=int(r[p]);delta[p]+=F(z)
        for j,v in ls: delta[j]+=F(z)*F(v)
    assert delta[0]==0
    den=lcm(*(F(d).denominator for d in delta));dv=np.array([int(F(d)*den) for d in delta],dtype=object)
    costs=[]
    for _,(sk,ids) in orbits.items():
        m=len(sk);c=Counter(ids);a=metric_cost(m,ids,r,c)
        if all(dv[i]==0 for i in ids):costs.append((a,F(0),F(0)));continue
        b=metric_cost(m,ids,dv,c)/den**2
        cc=(metric_cost(m,ids,r*den+dv,c)/den**2-a-b)/2
        costs.append((a,b,cc))
    eta_test=F(3751,10000)
    def coefs(vals):a=2*(vals[2]+vals[0]-2*vals[1]);return a,vals[2]-vals[0]-a,vals[0]
    def val(P,t):return (P[0]*t+P[1])*t+P[2]
    bs=[];cash=[]
    for eta in (F(0),F(1,2),F(1)):
        rr,b,_=constraints(maps,probe_eta=eta);assert rr==rows
        bs.append(sum(a*z for a,z in zip(mult,b))+4*cm-R0)
        x=exact(maps,n,eta);cash.append(sum(F(v)*x[i] for i,v in enumerate(delta) if v))
    A=coefs(bs);Q=coefs(cash)
    def charge(theta):
        s=0
        for a,b,c in costs:
            x=(a-2*theta*c+theta**2*b)*F(19,96)
            u=isqrt(x.numerator//x.denominator);s+=u+int(u*u<x)
        return s
    grid=[F(i,128) for i in range(-16,145)];best=min(grid,key=lambda t:charge(t)-t*val(Q,eta_test))
    poly=[a-best*q for a,q in zip(A,Q)];poly[-1]+=charge(best)
    lo=3750000000;hi=5000000000
    while hi-lo>1:
        mid=(lo+hi)//2
        if val(poly,F(mid,10**10))<0:lo=mid
        else:hi=mid
    assert val(poly,F(3,8))<0 and min(val((0,2*poly[0],poly[1]),t) for t in (F(3,8),F(1,2)))>0
    out=dict(theta=str(best),coeff=list(map(str,poly)),last_grid=str(F(lo,10**10)),first_nonnegative_grid=str(F(hi,10**10)),charge=str(charge(best)),base_charge=str(charge(F(0))),affine_charge=list(map(str,Q)))
    print(out,flush=True);(HERE/'dual_chart.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':main()

