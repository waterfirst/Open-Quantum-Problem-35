"""Recover one explicit obstruction from sets of occupied computational coordinates."""
import json,sys
from itertools import combinations
from pathlib import Path
import numpy as np
root,out=map(Path,sys.argv[1:3])
sample=json.loads((out/'screen.json').read_text())[0]
C=np.load(root/'support.npy')
union=np.concatenate((C,(C+sample['shift'])%4))
for cut in combinations(range(8),4):
    comp=tuple(i for i in range(8) if i not in cut)
    rows={}
    for w in union.tolist():
        rows.setdefault(tuple(w[i] for i in cut),set()).add(tuple(w[j] for j in comp))
    for a,b in combinations(sorted(rows),2):
        shared=rows[a]&rows[b]
        if len(shared)==1:
            w=dict(shift=sample['shift'],row_axes=[i+1 for i in cut],column_axes=[i+1 for i in comp],rows=[a,b],unique_common_column=shared.pop())
            print(w)
            (out/'witness.json').write_text(json.dumps(w,indent=2))
            sys.exit(0)
raise RuntimeError('missing advertised witness')
