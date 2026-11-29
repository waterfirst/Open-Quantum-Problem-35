"""Compile the cut-rank enumerator in a temporary directory and feed it the graph."""
from fractions import Fraction
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    g = np.load(root / "oa1024/phase_recombination/graph-signs.npy", allow_pickle=False)
    rows = [sum(1 << j for j in range(16) if i != j and
                g[0]*g[1<<i]*g[1<<j]*g[(1<<i)^(1<<j)] < 0) for i in range(16)]
    with tempfile.TemporaryDirectory() as tmp:
        executable = str(Path(tmp) / "pairs")
        subprocess.run(["c++","-std=c++20","-O3","-march=native",str(root/"biaxial_pairs.cpp"),
                        "-o",executable], check=True)
        arguments = " ".join(map(str,rows))
        sample = json.loads((root / "biaxial-gates.json").read_text())
        pair = [x | (z << 16) for x,z in sample["pauli_masks"]]
        corners = {}
        for order in (0,1):
            for t1,t2 in ((0,0),(1,0),(0,1),(1,1)):
                gates = pair if order == 0 else pair[::-1]
                data = f"{arguments} {t1*gates[0]} {t2*gates[1]}"
                value = subprocess.check_output([executable],input=data,text=True)
                corners[order,t1,t2] = Fraction(int(value),35)
        # Compare the exact corner ranks + bilinear interpolation against all
        # 50 independently contracted Gaussian-integer wavefunctions.
        for case in sample["observations"]:
            o = case["order"]
            a,b = (Fraction(case[key]) for key in ("t1","t2"))
            u,v = (4*t*t/(1+t*t)**2 for t in (a,b))
            score = sum(corners[o,i,j]*weight_i*weight_j for i,weight_i in enumerate((1-u,u))
                        for j,weight_j in enumerate((1-v,v)))
            assert score == Fraction(case["loss"])
        subprocess.run([executable],input=arguments,text=True,check=True)
