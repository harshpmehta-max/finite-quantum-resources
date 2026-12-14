from fractions import Fraction as F
from itertools import permutations,combinations
from math import prod
types=[((0,0,5),5),((0,1,1),36),((0,2,3),14),((1,2,2),288)]
assert sum(w for _,w in types)==343 and max(sum(row) for row,_ in types)==5
for k in range(4):
 for S in combinations(range(3),k):
  v=0
  for row,w in types:
   pp=set(permutations(row))
   v+=F(w,343*len(pp))*sum(prod(F(p[i],p[i]+1) for i in S) for p in pp)
  assert v==F(4,7)**k
  print(S,v)
a=F(4,7)
assert (a**3-2*(1-a)**3)/3==F(10,1029)
print('strict cutoff 10/1029, equality not excluded')
