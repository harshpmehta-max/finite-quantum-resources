from c6_contacts import ray
from c4_endpoint import *
from push_face import StrikeFace
import cert,correct,numpy as np, json
from pathlib import Path
import sys
D=Path(__file__).resolve().parent
def make(n,k):
    d=arb(n)/k;H,pts=ray(d)
    cert.coeffs=lambda name:(d,1+d/2-sum(H[i,i].real for i in range(5)),H,[p[1:] for p in pts])
    if '--split' in sys.argv:
        W=cert.rows(False);ids=[i for i,w in enumerate(W) if w.count(4)-w.count(-4) in (0,1)]
        return cert.StrikeFace(f'c6split{n}_{k}',ids)
    return cert.StrikeFace(f'c6d{n}_{k}')
if __name__=='__main__':
    n,k=map(int,sys.argv[1:3]);q=make(n,k);correct.D=D
    if '--verify' not in sys.argv:q.fit()
    q.verify()

