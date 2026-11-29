from fractions import Fraction as F
import json
from pathlib import Path
# Stabilizer state: tensor product of four ququart Bell pairs.
# Purity of subset is 4^-number_of_pairs_crossing_the_cut.
pairs=[(0,1),(2,3),(4,5),(6,7)]
s0=sum((-1)**S.bit_count()*F(1,4**sum(((S>>a)&1)!=((S>>b)&1) for a,b in pairs)) for S in range(256))
assert s0==F(81,16)
def compositions(n,k):
 if k==1:yield(n,);return
 for i in range(n+1):
  for r in compositions(n-i,k-1):yield(i,)+r
parts=list(compositions(8,6))
assert len(parts)==1287
assert sum(max(p)>=4 for p in parts)==741
result=dict(stabilizer_bell_product_s0=str(s0),antisymmetric_probability=str(s0/256),integer_s0_claim=False,total_count_patterns=len(parts),known_by_support_rule=sum(max(p)>=4 for p in parts),not_fixed_by_support_rule=sum(max(p)<4 for p in parts),mixed_U4_multiplicity=20,mixed_isotypic_dimension=40)
Path(__file__).with_name('audit.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result))
