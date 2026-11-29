"""Rational zero-objective point for a specified Pauli-square relaxation on seven ququarts."""
from fractions import Fraction
from math import comb
import json

def main():
    # s[w] denotes a squared Pauli expectation in the relaxation, constant at fixed weight.
    values = []
    for sites in range(8):
        target = Fraction(4**sites, 4**min(sites, 8-sites))
        known = sum(comb(sites,w)*15**w*value for w,value in enumerate(values))
        values.append((target-known)/15**sites)
    assert values[0] == 1 and values[1:5] == [0]*4
    assert min(values)>=0 and max(values[1:])<=Fraction(1,2)
    assert sum(comb(7,w)*15**w*value for w,value in enumerate(values)) == 4**7 // 4
    slack = []
    for p in range(8):
        # Character transform on 7 sites. On the p nonidentity positions the local
        # signed enumerator is (1-z), on the others (1+15z).
        transformed = sum(value * sum((-1)**a*comb(p,a)*comb(7-p,w-a)*15**(w-a)
                              for a in range(max(0,w-(7-p)), min(w,p)+1))
                          for w,value in enumerate(values))
        slack.append(4*transformed/4**7-values[p])
    assert min(slack)>=0
    # For distinct nonidentity Paulis, the sum of any two s is <= 1.
    # This implies both the anticommuting and commuting pair inequalities.
    print(json.dumps(dict(squared_expectations=list(map(str,values)),
                          rank_four_slack=list(map(str,slack)),relaxed_loss=0),indent=2))

if __name__ == '__main__':
    main()
