"""Integer decoupling test for a one-ququart to seven-ququart encoding."""
from itertools import combinations
from pathlib import Path
import json

import numpy as np


def audit():
    path = Path(__file__).resolve().parents[1] / "oa1024/phase_recombination/graph-signs.npy"
    raw = np.load(path, allow_pickle=False)
    assert raw.shape == (65536,) and np.all(np.abs(raw) == 1)
    tensor = raw.reshape((4,)*8).astype(np.int32)
    norm = int(np.vdot(tensor, tensor))
    all_sites = set(range(8))
    results = []
    for ref in range(8):
        failed = []
        physical = sorted(all_sites - {ref})
        for triple in combinations(physical, 3):
            order = (ref, *triple, *sorted(set(physical) - set(triple)))
            m = tensor.transpose(order).reshape(256, 256)
            gram = (m @ m.T).reshape(4, 64, 4, 64)
            env = gram.trace(axis1=0, axis2=2)
            ref_state = gram.trace(axis1=1, axis2=3)
            assert np.array_equal(64*env, norm*np.eye(64, dtype=np.int32))
            assert np.array_equal(4*ref_state, norm*np.eye(4, dtype=np.int32))
            if np.array_equal(4*gram.reshape(256, 256), np.kron(np.eye(4, dtype=np.int32), env)):
                continue
            joint = gram.reshape(256, 256)
            assert np.array_equal(joint @ joint, (norm//64) * joint)
            # Pauli labels X^x Z^z on the two reference bits, up to scalar phase.
            visible = []
            for x in range(4):
                for z in range(4):
                    if (x or z) and np.any(sum((-1)**((j & z).bit_count()) * gram[j, :, j^x, :]
                                               for j in range(4))):
                        visible.append((x,z))
            assert len(visible) == 3
            commute = all(((x&t).bit_count() + (z&y).bit_count()) % 2 == 0
                          for (x,z),(y,t) in combinations(visible, 2))
            if ref == 0:
                # In the X basis verify four distinguishable labels directly. The
                # missing factor 1/2 in the Walsh rotation only rescales Grams.
                h = np.array([[(-1)**((i & j).bit_count()) for j in range(4)]
                              for i in range(4)], dtype=np.int32)
                rotated = (h @ m.reshape(4, -1)).reshape(4, 64, 256)
                blocks = [row @ row.T for row in rotated]
                assert all(np.trace(block) == norm for block in blocks)
                for i, j in combinations(range(4), 2):
                    assert not np.any(rotated[i] @ rotated[j].T)
                    assert not np.any(blocks[i].astype(np.int64) @ blocks[j])
            failed.append(dict(erased=[s+1 for s in triple], visible_Paulis=visible,
                               commuting=commute, mutual_information_bits=2))
        assert len(failed) == 1
        results.append(dict(reference=ref+1, corrected_triples=34, failure=failed[0]))
    return results


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
