"""Export ideal purified seed circuits using stim==1.15.0; ignore reference outputs."""
from pathlib import Path
import json

import stim
from search import basis_of

HERE = Path(__file__).resolve().parent


def prepare(n, rows):
    checks = [stim.PauliString("".join("IXZY"[((r >> i)&1) + 2*((r >> (32+i))&1)]
                                       for i in range(n))) for r in rows]
    encoder = stim.Tableau.from_stabilizers(checks, allow_underconstrained=True)
    circuit = stim.Circuit()
    refs = n-len(rows)
    for j in range(refs):
        circuit.append("H", [n+j])
        circuit.append("CX", [n+j, len(rows)+j])
    circuit += encoder.to_circuit()
    sim = stim.TableauSimulator()
    sim.do(circuit)
    assert all(sim.peek_observable_expectation(check) == 1 for check in checks)
    on_reference = []
    for p in sim.canonical_stabilizers():
        xs,zs = p.to_numpy()
        on_reference.append(sum((int(xs[n+i]) << i) | (int(zs[n+i]) << (i+refs))
                                for i in range(refs)))
    assert n+refs-len(basis_of(on_reference)) == len(rows)
    return circuit.to_qasm(open_qasm_version=2)


if __name__ == "__main__":
    rows19 = json.loads((HERE/"result.json").read_text())["generators"]
    others = json.loads((HERE/"seed-families.json").read_text())
    for n, rows in [(19, rows19)]+[(s["n"], s["generators"]) for s in others if s["n"] in (21,23)]:
        qasm = prepare(n, rows)
        (HERE/f"seed{n}.qasm").write_text(f"// Observe qubits 0..{n-1}; ignore the references.\n"+qasm)
