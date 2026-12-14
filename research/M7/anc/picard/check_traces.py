from c6_factors import fr,D,t,S
import json
for p,a,half,rk,sq in [(59,7,[59,-44,-2,41,19,-82],12,-15),(73,32,[73,-41,128,-167,155,-232],12,-85)]:
 assert fr(p,a)==(rk,sq)
 traces=json.loads((D/f'c6_tr_{p}_{a}_6.json').read_bytes())
 P=S.Poly.from_list(half+half[-2::-1],t)
 assert P.eval(1)==64 and P.eval(-1)=={59:240,73:1360}[p]
 # Normalized known lattice, extra -1, residual degree ten. Recover power sums directly from the printed reciprocal polynomial.
 coeff=P.monic().all_coeffs();power=[]
 for k,v in enumerate(traces,1):
  power.append(-sum(coeff[j]*power[k-j-1] for j in range(1,k))-k*coeff[k])
  known=11 if p%4==1 else 7+4*(-1)**k
  assert v==p**k*(known+(-1)**k+power[-1])
 assert all(P.gcd(S.Poly(S.cyclotomic_poly(k,t),t)).degree()==0 for k in range(1,201) if S.totient(k)<=10)
print('3/17 is nonsquare: v_3(3/17)=1. Fixed trace deductions verified.')
