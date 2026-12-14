from c6_finish import *
from collections import Counter
def ck(tag):
    obs=json.loads((D/f'c6_{tag}.json').read_text());old=json.loads((D/f'c6_equal_{tag}.json').read_text());more=json.loads((D/f'c6_more_{tag}.json').read_text())
    counts=Counter();cc={};width=[]
    for o in obs:
        row={'den':4096,'h':o['h']};name=o['label'];t=np.angle([a*(1+1j*b/1e9)/(1-1j*b/1e9) for a,b in o['t']])[1:];prefix='c6gram_'
        if name in more:n,t=more[name];prefix='c6more_'
        else:n=old[name]
        z,h,L=isolate(row,t);H=hball(row);g=[sum(H[i,j]*z[j] for j in range(5))*z[i].conjugate() for i in range(5)];assert all(t.real>0 for t in g)
        assert all(abs(H[i,j])>0 for i,j in it.combinations(range(5),2)) and any(abs((H[i,j]*H[j,k]*H[k,i]).imag)>0 for i,j,k in it.combinations(range(5),3))
        if n==5:assert l1(L)
        else:
            w=rows(False)[:5]+[(-1,2),(-1,3),(-1,4)] if n==8 else wordset(4)
            if n not in cc:cc[n]=Center(w)
            H=-acb_mat([[z[i].conjugate()*H[i,j]*z[j] for j in range(5)] for i in range(5)]);H[0,0]+=h
            q=np.load(D/(prefix+tag+'_'+name.replace('/','_')+'.npz'))['q'];assert cc[n].verify(cc[n].co(H,rows(False)[:5]),z,q)>0
            if n==24:
                ws=[u for u in w if 0<=u.count(4)-u.count(-4)<=1];c1=Center(ws)
                Js=np.zeros((c1.nv,5));Js[0,0]=1
                for j,k in enumerate(c1.keys[1:],1):Js[2*j-1,0]=1;Js[2*j,1:]=exp(k)
                c1.jjt=Js@Js.T;cs=c1.co(H,rows(False)[:5])
                data=D/'c6_last_split.npz'
                if '--fit' in sys.argv:
                    q0=newton(c1,np.array(cs,float));assert q0 is not None;np.savez_compressed(data,q=q0)
                q0=np.load(data)['q'];assert c1.verify(cs,z,q0)>0
                print('exceptional generic split length',len(ws))
        counts[n]+=1
    print(tag,'all exact, all ten entries and strict diagonal plus flux checks',counts)
if __name__=='__main__':ck('sweep');ck('direct')

