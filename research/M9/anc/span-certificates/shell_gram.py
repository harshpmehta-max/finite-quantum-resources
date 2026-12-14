"""Test the tracial cut Gram constraint. Tangents are rational global inequalities."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import os, sys, json
import numpy as np
from thermal_lp import shell,words
from cut_test import approx

def key_at(j,h,i,v,a,k):
    u=words(1)[i]; v=words(2)[v]; a=words(1)[a]; b=words(2)[k]
    if j==2:u,v,a,b=v,u,b,a
    return ('f',h-sum(a)+sum(u),a+v,u+b)

def linear(spec):
    j,h,terms=spec;out={}
    for v,c0,c1,vals in terms:
        for i,c in enumerate([F(c0),F(c1)]):
            for a,k in product(range(2),range(4)):
                g=F(vals[k]); key=key_at(j,h,i,v,a,k)
                # m_delta uses a common Bob marginal, here the setting i=0.
                w=2*g*c*(-1)**a-(g*g if i==0 else 0)
                out[key]=out.get(key,F())+w
    # Two chosen orthogonal coefficient vectors must give 2*their squared norm.
    c0,c1=map(F,terms[0][1:3])
    return h,out,2*(c0*c0+c1*c1)

def scan(N,w,exact=False):
    proposed=[]
    for j in (1,2):
        for h in range(N+1):
            ph=w.get(('p',h),0)
            if ph<=0:continue
            P=[[[[w.get(key_at(j,h,i,v,a,k),0) for k in range(4)] for a in range(2)]
                for i in range(2)] for v in range(4)]
            M=[[P[v][0][0][k]+P[v][0][1][k] for k in range(4)] for v in range(4)]
            mu=[[[P[v][i][0][k]-P[v][i][1][k] for k in range(4)] for i in range(2)] for v in range(4)]
            # common diagonal slack is also adjustable through unequal multipliers;
            # this finite family uses equal/unequal norm rotations.
            for c0,c1 in ((1,1),(2,1),(1,2),(3,1),(1,3)):
                terms=[];score=0
                for a,b in ((c0,c1),(c1,-c0)):
                    best=(-1,None)
                    for v in range(4):
                        x=[a*mu[v][0][k]+b*mu[v][1][k] for k in range(4)]
                        gs=[(F(x[k])/F(M[v][k]) if exact else x[k]/M[v][k])
                            if M[v][k]>0 else 0 for k in range(4)]
                        val=sum(g*z for g,z in zip(gs,x))
                        if val>best[0]:best=(val,(v,a,b,gs))
                    score+=best[0];v,a,b,gs=best[1]
                    terms.append([v,a,b,[str(F(g).limit_denominator(256)) for g in gs]])
                viol=score-2*(c0*c0+c1*c1)*ph
                if viol>(0 if exact else 1e-8):
                    proposed.append((float(viol),[j,h,terms]))
    return proposed

def run(N,a):
    specs=[];seen=set();history=[]
    for _ in range(25):
        w,val=shell(3,N,a,equilibrium=True,facets=[linear(s) for s in specs],hook=approx)
        proposed=scan(N,w);added=0
        for v,s in sorted(proposed,reverse=True):
            k=json.dumps(s)
            if k not in seen:
                specs.append(s);seen.add(k);added+=1
                if added>=24:break
        history.append([val,added])
        if added==0:break
    name=f'gram_n{N}_a{a.numerator}-{a.denominator}'
    root=Path(__file__).resolve().parent
    os.environ['THERMAL_CERT_PREFIX']=str(root/'certificates'/name)
    res=shell(3,N,a,equilibrium=True,facets=[linear(s) for s in specs])
    os.environ.pop('THERMAL_CERT_PREFIX',None)
    d=dict(t=3,N=N,a=str(a),tag=name,exact=res,specs=specs,history=history)
    (root/(name+'.json')).write_text(json.dumps(d,indent=1)+'\n',encoding='utf-8')
    print(json.dumps([res,len(specs),history]))
if __name__=='__main__':
    n,p,q=map(int,sys.argv[1:4]);run(n,F(p,q))
