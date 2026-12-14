import itertools as it
def five():
    from cert import coeffs,arb,acb,acb_mat,star
    r,h,H,pts=coeffs('ray')
    X=acb_mat([[acb(1)]+z for z in pts]);G=star(X)*X/6;w=acb(-1,arb(3).sqrt())/2
    T=acb_mat([[1,0],[0,1]]+[[1/arb(2).sqrt(),w**j/arb(2).sqrt()] for j in range(3)])
    C=T.conjugate()*T.transpose()
    for i,j in it.product(range(5),repeat=2):
        want=r*C[i,j]+(1-r if i==j else 0)
        assert (G[i,j]-want).contains(0)
    print('six-atom endpoint all 25 moments confirmed',r)
