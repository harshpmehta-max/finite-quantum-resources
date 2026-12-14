from c4_free import *
from c4_endpoint import isolate
def sharp_score(g,e):return score(coll(eps=0),g)+e*score(coll(eps=1)-coll(eps=0),g)
def main(replay):
    _,e=isolate();L=coll(eps=sp.Rational(str(float(e))))
    pool=robustgrid();V=np.array([features(np.exp(2j*np.pi*np.array(p)/6)) for p in pool])
    rng=np.random.default_rng(281787);dest=D/'c4_frontier_primal.json';log=json.loads(dest.read_text()) if replay else []
    for knd,d in enumerate((6,8,0)):
        if not replay:
            if d:
                u=[haar(d,rng) for _ in range(4)]
                stages=[[chart(t) for t in group] for group in [u,ascend(L,u,5),ascend(L,u,14)]]
            else:
                B0=np.column_stack([np.ones(4),-np.eye(4)]);M=B0.T@np.array(L,complex)@B0
                def calc(th):return M.trace().real+2*sum((M[i,j]*v).real for (i,j),v in zip(edges,inner(formula(np.exp(1j*th)))))
                th=.43+.87*np.arange(28);stages=[freezing(th)]
                for k in range(8):
                    J=np.array([(calc(th+b*np.pi/2)-calc(th-b*np.pi/2))/2 for b in np.eye(28)]);th-=.15*J
                    if k in (2,7):stages.append(freezing(th))
        prev=None
        for k in range(3):
            seed=log[knd*3+k]['data'] if replay else stages[k]
            if d:
                us=[eye(d)]+[unchart(t) for t in seed];test(us,d);g=gram(us)
            else:
                ph=phasevec(seed);g=[acb(v) for v in inner(formula(ph,acb(0,1)))];separation(ph)
            v=sharp_score(g,e);assert v>0 and (prev is None or v<prev);prev=v
            if replay:atoms=log[knd*3+k]['atoms']
            else:atoms=law(g,pool,V);log.append({'data':seed,'atoms':atoms})
            verify_law(atoms,g);print('sharp contact norm, dimension',d,'stage',k,'score',float(v),flush=True)
    if not replay:dest.write_text(json.dumps(log))
if __name__=='__main__':main('--verify' in sys.argv)
