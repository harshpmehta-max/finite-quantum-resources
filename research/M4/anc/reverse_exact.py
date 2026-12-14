"""Independent-bath-size coherence certificate, standard library. Decimal intervals."""
import json
from decimal import Decimal as D, getcontext
getcontext().prec=75


class I:
    def __init__(self, lo, hi=None):
        if isinstance(lo,I): self.lo,self.hi=lo.lo,lo.hi
        else:
            self.lo=D(str(lo)); self.hi=self.lo if hi is None else D(str(hi))
    def __neg__(self):return I(-self.hi,-self.lo)
    def __add__(self,other):
        o=I(other)
        return I((self.lo+o.lo).next_minus(),(self.hi+o.hi).next_plus())
    __radd__=__add__
    def __sub__(self,other):return self+(-I(other))
    def __rsub__(self,other):return I(other)+(-self)
    def __mul__(self,other):
        o=I(other); vals=[a*b for a in (self.lo,self.hi) for b in (o.lo,o.hi)]
        return I(min(vals).next_minus(),max(vals).next_plus())
    __rmul__=__mul__
    def __truediv__(self,other):
        o=I(other);assert not o.lo<=0<=o.hi
        return self*I((1/o.hi).next_minus(),(1/o.lo).next_plus())
    def ln(self):
        assert self.lo>0
        return I(self.lo.ln().next_minus(),self.hi.ln().next_plus())
    def sqrt(self):
        assert self.lo>=0
        return I(self.lo.sqrt().next_minus(),self.hi.sqrt().next_plus())
    def serial(self):return [str(self.lo),str(self.hi)]


def mm(a,b):return [[sum(a[i][k]*b[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
def scale(k,a):return [[k*e for e in row] for row in a]
def add(a,b):return [[a[i][j]+b[i][j] for j in range(2)] for i in range(2)]
def diag(a,b):return [[I(a),I(0)],[I(0),I(b)]]
def tr(a):return a[0][0]+a[1][1]
def det(a):return a[0][0]*a[1][1]-a[0][1]*a[1][0]
def inv(a):
    d=det(a);assert d.lo>0
    return scale(I(1)/d,[[a[1][1],-a[0][1]],[-a[1][0],a[0][0]]])


def verify():
    s=I('0.8215');t=I('0.88546');off=I('0.78456')
    q0=I('0.1');q1=I('0.9');c=I(3).sqrt()/2
    j=[[I('0.9375'),c],[c,I('0.8125')]]
    g=[[s,off],[off,t]];eye=diag(1,1)
    assert det(j).lo>0 and det(g).lo>0
    d=det(j).sqrt()
    root=scale(I(1)/(tr(j)+2*d).sqrt(),add(j,diag(d,d)))
    invroot=inv(root)
    w=mm(mm(root,diag(q0,q1)),root)
    m=mm(mm(invroot,g),invroot)
    disc=((m[0][0]-m[1][1])*(m[0][0]-m[1][1])+4*m[0][1]*m[1][0]).sqrt()
    low,high=(tr(m)-disc)/2,(tr(m)+disc)/2
    assert low.lo>0 and high.lo>low.hi
    ph=scale(I(1)/(high-low),add(m,diag(-low,-low)))
    pl=add(eye,scale(I(-1),ph))
    logm=add(scale(low.ln(),pl),scale(high.ln(),ph))
    cross=(high.ln()-low.ln())/(high-low)
    grad=add(add(scale(I(1)/low,mm(mm(pl,w),pl)),scale(I(1)/high,mm(mm(ph,w),ph))),
             scale(cross,add(mm(mm(ph,w),pl),mm(mm(pl,w),ph))))
    dmat=mm(mm(invroot,grad),invroot)
    a,b=I('0.0625'),I('0.1875')
    m01,m10=(1-t)/a,(1-s)/b
    tlog=tr(mm(w,logm))+q0*a*m01.ln()+q1*b*m10.ln()
    # Pick a rational diagonal matrix Z with I_A tensor Z >= K.
    z0,z1=I('0.94558'),I('0.05463')
    slack00,slack11=z0-dmat[0][0],z1-dmat[1][1]
    det_slack=slack00*slack11-dmat[0][1]*dmat[1][0]
    isolated01,isolated10=z1-q0/m01,z0-q1/m10
    assert min(slack00.lo,slack11.lo,det_slack.lo,isolated01.lo,isolated10.lo)>0
    lower=(1-tlog-z0-z1)/I(2).ln()
    assert lower.lo>D('0.1128')
    # For this fixed G0 the relaxed objective is affine in the probe.
    # Its endpoints bound from above the best converse possible with this relaxation.
    endpoints=[]
    for r0,r1 in ((I(1),I(0)),(I(0),I(1))):
        wend=mm(mm(root,diag(r0,r1)),root)
        endpoints.append(-(tr(mm(wend,logm))+r0*a*m01.ln()+r1*b*m10.ln())/I(2).ln())
    assert max(q.hi for q in endpoints)<D('0.131')
    return {"precision_decimal_digits":getcontext().prec,"x":"9/10","physical_coherence":"sqrt(3)/2",
            "G0_diagonal":["0.8215","0.11454","0.1785","0.88546"],"G0_off_diagonal":"0.78456",
            "Z":["0.94558","0.05463"],"two_by_two_determinant_slack":det_slack.serial(),
            "diagonal_slacks":[v.serial() for v in (slack00,slack11,isolated01,isolated10)],
            "lower_test_bits_outward":lower.serial(),"trial_reverse_cost_endpoints_bits":[q.serial() for q in endpoints],
            "certificate":"Delta_irr >= lower_test > 0.1128 bits; reverse relaxation alone <=0.131 bits"}
if __name__=="__main__": print(json.dumps(verify(),indent=2))

