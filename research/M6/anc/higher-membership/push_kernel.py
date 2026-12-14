import itertools as it
from pathlib import Path
import sys
D=Path(__file__).resolve().parent;sys.path.insert(0,str(D/'referee/mn_certificates/kl'))
from model import adj,cyc,rows
def exp(w):return tuple(w.count(j)-w.count(-j) for j in range(1,5))
def main():
 for plus in [False,True]:
  w=rows(plus);cs={cyc(adj(a)+b) for a in w for b in w}
  es={exp(k) for k in cs};n=len(w)
  print(n,'abelian rows',len(set(map(exp,w))),'oriented cyclic classes',len(cs),'abelian difference labels',len(es),'kerA',n*n-len(cs),'kerJA',n*n-len(es),'consistency',len(cs)-len(es))
if __name__=='__main__':main()
