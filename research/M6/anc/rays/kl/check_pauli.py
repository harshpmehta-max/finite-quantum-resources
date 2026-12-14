from correct import Face
from radial import isolate
from flint import arb
for case,left,right in [('full','0.95290083119293454860','0.95290083119293454861'),('edge','0.99265724601547246295','0.99265724601547246296')]:
 x,z=isolate(case);assert arb(left)<x[-5]<arb(right)
 Face(case).verify()
 print(case,x[-5])
