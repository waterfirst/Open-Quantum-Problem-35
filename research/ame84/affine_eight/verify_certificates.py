"""Check the archived 16-label lower bounds using integer arithmetic, without an LP solver."""
import json
import numpy as np
from check import coefficients, complement_errors
from witness import HERE
from frames import INDICES, PARITY, original


def verify():
    data=json.loads((HERE/'rank-four-lp.json').read_text())
    certs=data['certificates']
    rows,c,_=original()
    err=complement_errors(rows)
    fixed=[c[1],c[2],1466]
    plane,_=coefficients(err,fixed)
    paulis=np.arange(256)
    seen=set()
    basic=0
    for t in range(1,len(INDICES)):
        if t in plane or t!=min(plane^t): continue
        _,n=coefficients(err,fixed+[t])
        n=n.ravel()
        # At least 3 units of squared nonidentity Pauli expectation, each at most 1.
        if n[0]+sum(sorted(n[1:])[:3])>=3:
            basic+=1
            continue
        record=certs[str(t)]
        denominator=record['denominator']
        assert isinstance(denominator,int) and denominator>0
        # Keep the identity coefficient as variable s_0=1 in this checker.
        residual=[int(cost)*denominator for cost in n]
        for row,weight in record['multipliers']:
            assert isinstance(weight,int) and weight>=0
            if isinstance(row,int):
                assert 0<=row<256
                anti=PARITY[((row>>4)&(paulis%16))^((row%16)&(paulis>>4))]
                co=2*anti-1
                co[row]+=4
                residual=[r+weight*int(v) for r,v in zip(residual,co)]
            else:
                i,j=row
                assert 0<i<256 and 0<j<256 and i!=j
                residual[i]+=weight
                residual[j]+=weight
                residual[0]-=weight
                if not PARITY[((i>>4)&(j%16))^((i%16)&(j>>4))]:
                    residual[i^j]-=weight
        assert residual[0]+sum(min(0,v) for v in residual[1:])>=3*denominator
        seen.add(str(t))
    assert seen==set(certs) and basic+len(seen)==2047
    return {'elementary':basic,'rational_certificates':len(seen),'all_spaces':basic+len(seen)}


if __name__=='__main__':
    print(json.dumps(verify()))
