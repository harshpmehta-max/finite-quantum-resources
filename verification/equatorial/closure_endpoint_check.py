from closure_octa_exact import *
def check():
 n=arb(3).sqrt();s=arb(2).sqrt();I=acb(0,1)
 X=acb_mat([[1,0,1/s,1/s,1/s,1/s],[0,1,1/s,I/s,-1/s,-I/s]])
 D=star(X)*X;r=(1+arb(6).sqrt())/4;G=acb_mat(6,6)
 for a,b,d in product((-1,1),repeat=3):
  u=acb_mat([[((1+d/n)/2).sqrt()],[acb(a,b)/(6*(1+d/n)).sqrt()]])
  v=star(X)*u;z=acb_mat([[x/abs(x)] for x in v.entries()]);G+=z*star(z)/8
 assert all(x.contains(0) and abs(x)<arb(2)**-300 for x in (G-(eye(6)+r*(D-eye(6)))).entries())
 assert r<arb(7)/8<(arb.pi()/8).cos()
 print('All 36 entries: explicit eight-atom law. Ordered bound r* < 7/8 < cos(pi/8).')
if __name__=='__main__':check();run()
