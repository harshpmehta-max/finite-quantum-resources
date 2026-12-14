"""Exact characteristic polynomials for the 55 primary witnesses."""
import argparse
import json
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parent
def charpoly(real,imag):
    """Faddeev–LeVerrier over Gaussian integers with a Cayley–Hamilton check."""
    q=len(real)
    real,imag=real.astype(object),imag.astype(object)
    previous_real=np.eye(q,dtype=int).astype(object)
    previous_imag=np.zeros((q,q),dtype=int).astype(object)
    coefficients=[1]
    diag=np.diag_indices(q)
    for j in range(1,q+1):
        current_real=real@previous_real-imag@previous_imag
        current_imag=real@previous_imag+imag@previous_real
        trace=current_real.trace()
        assert current_imag.trace()==0 and trace%j==0
        coefficient=-trace//j
        coefficients.append(int(coefficient))
        current_real[diag]+=coefficient
        previous_real,previous_imag=current_real,current_imag
    assert not np.any(previous_real) and not np.any(previous_imag)
    return [str(x) for x in coefficients]
def results():
    rows=json.loads((ROOT/'mub/primary_grid.json').read_text())
    output=[]
    for row in rows:
        q=row['q']; label=row['trace_label']
        entry=dict(q=q,trace_label=label,globally_optimal=row['globally_certified'])
        if row['globally_certified']:
            h=(q-1)//2
            entry.update(eigenvalues=['1',f'(t-{h})/{q-h}'],multiplicities=[h,q-h])
        else:
            data=np.load(ROOT/'mub'/row['primary_matrix'])
            entry.update(variable='z=2^36*(lambda-t/q)',
                         coefficients_descending=charpoly(data['A'], data['B']))
        output.append(entry)
    return output
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--build',action='store_true')
    args=parser.parse_args()
    out=ROOT/'exact_witness_spectra.json'
    data=results()
    if args.build:out.write_text(json.dumps(data,indent=2)+'\n')
    else:assert data==json.loads(out.read_text())
    print(len(data),'exact spectra validated')
