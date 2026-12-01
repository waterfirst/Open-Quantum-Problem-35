"""Export small Pauli generators without lossy JavaScript 64-bit integers."""
import json
from itertools import combinations
from pathlib import Path

import numpy as np

here = Path(__file__).resolve().parent
research = here.parent / "research"
odd = research / "ame_odd_coupling"
signs = np.load(research/"ame84/oa1024/phase_recombination/graph-signs.npy") < 0
graph = [[1 << j, 0] for j in range(16)]
for i,j in combinations(range(16),2):
    if signs[(1<<i)|(1<<j)] ^ signs[1<<i] ^ signs[1<<j] ^ signs[0]:
        graph[i][1] |= 1<<j
        graph[j][1] |= 1<<i
# Multiplication by (-1)^((a.x)(b.x)) adds the alternating bilinear form.
tie = json.loads((research / "ame84/dirac/tie.json").read_text())
a,b = tie["plane"]
dirac = [[x, z ^ (b if a & x else 0) ^ (a if b & x else 0)] for x,z in graph]
for i, row in enumerate(dirac):
    row[1] &= ~(1 << i)
data = {8: graph, "dirac": dirac}
entries = [(19, json.loads((odd/"result.json").read_text())["generators"])]
entries.extend((r["n"], r["generators"]) for r in json.loads((odd/"seed-families.json").read_text())
               if r["n"] in (21,23))
for n,rows in entries:
    data[n] = [[word & (2**32-1), word >> 32] for word in rows]
(here/"data.js").write_text("const generators = "+json.dumps(data, indent=1)+";\n")
