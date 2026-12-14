import numpy as np
from fractions import Fraction as F
def psd_exact(B):
    # Complex Gaussian integer Hermitian determinants via real-block LDL pivots.
    D=np.block([[B.real,-B.imag],[B.imag,B.real]]).astype(np.int64)
    C=[[F(int(x)) for x in r] for r in D]
    for j in range(len(C)):
        if C[j][j]<=0:return False
        for i in range(j+1,len(C)):
            for l in range(j+1,len(C)):C[i][l]-=C[i][j]*C[j][l]/C[j][j]
    return True
