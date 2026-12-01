"""Export small Pauli generators without lossy JavaScript 64-bit integers."""
import hashlib
import json
import re
import sys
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
sys.path.insert(0, str(research / "ame84/dirac"))
from phase_spectrum import classify

def read_gates(n):
    gates = []
    for line in (odd / f"seed{n}.qasm").read_text().splitlines():
        line = line.strip()
        if not line or line.startswith(("//", "OPENQASM", "include", "qreg")):
            continue
        match = re.fullmatch(r"(h|s|cx) q\[(\d+)\](?:, q\[(\d+)\])?;", line)
        if match is None:
            raise ValueError(f"Unsupported circuit instruction: {line}")
        op, first, second = match.groups()
        assert (op == "cx") == (second is not None)
        gates.append([op, int(first)] + ([int(second)] if second is not None else []))
    return gates

phase = classify()
classes = ["flat", "out", "in", "split"]
codes = "".join(str(classes.index(phase[m])) for m in range(256))
circuits = {n: read_gates(n) for n in (19,21,23)}
(here/"data.js").write_text(
    "const generators = "+json.dumps(data, indent=1)+";\n"
    + "const phaseClasses = "+json.dumps(codes)+";\n"
    + "const seedGates = "+json.dumps(circuits, separators=(",",":"))+";\n")

# Pages can cache the HTML and scripts for different lengths of time.
# Re-run this exporter after updating a player asset to refresh its URL.
def version_asset(match):
    attribute, filename = match.groups()
    digest = hashlib.sha256((here / filename).read_bytes()).hexdigest()[:12]
    return f'{attribute}="{filename}?v={digest}"'

index = here / "index.html"
index.write_text(re.sub(r'(href|src)="([\w.-]+\.(?:css|js))(?:\?v=[0-9a-f]+)?"',
                        version_asset, index.read_text()))
