"use strict";

// Eigenvalues below are scaled by D, the dimension of the smaller half.
function phaseSpectrum(mask, angle) {
  const d = 4 ** Math.min(binCount(mask), 8 - binCount(mask));
  const rad = (angle * Math.PI) / 180;
  const kind = Number(phaseClasses[mask]);
  let groups;
  if (kind === 0) groups = [[1, d]];
  else if (kind === 3) {
    const v = angle === 180 ? 0 : (Math.sqrt(3) * Math.sin(rad)) / 2;
    groups = [
      [1 - v, d / 2],
      [1 + v, d / 2],
    ];
  } else {
    const v = (1 + (kind === 1 ? 1 : -1) * Math.cos(rad)) / 2;
    groups = [
      [1 - v, (3 * d) / 4],
      [1 + 3 * v, d / 4],
    ];
  }
  let rank = 0,
    entropy = 0,
    purity = 0;
  for (const [scaled, multiplicity] of groups) {
    const p = scaled / d;
    if (p > 0) {
      rank += multiplicity;
      entropy -= multiplicity * p * Math.log2(p);
      purity += multiplicity * p * p;
    }
  }
  const flat = kind === 0 || angle === 0 || angle === 180;
  const levels = flat
    ? [[1 / rank, BigInt(rank)]]
    : groups
        .filter(([scaled]) => scaled > 0)
        .map(([scaled, count]) => [scaled / d, BigInt(count)])
        .reverse();
  return { rank: BigInt(rank), entropy, purity, flat, levels };
}

function phaseLoss(kind, angle) {
  const rad = (angle * Math.PI) / 180;
  if (kind === 0) return 0;
  if (kind === 3) return angle === 180 ? 0 : 0.75 * Math.sin(rad) ** 2;
  const v = (1 + (kind === 1 ? 1 : -1) * Math.cos(rad)) / 2;
  return 3 * v * v;
}
const meanLoss = (angle) =>
  (3 + 15 * Math.sin((angle * Math.PI) / 180) ** 2) / 35;

// A column is a bit mask of stabilizer generators. Signs do not affect spectra.
const prepared = new Map();
function circuitFrames(n) {
  if (prepared.has(n)) return prepared.get(n);
  const gates = seedGates[n],
    wires = n + (n === 21 ? 8 : 7);
  const x = new Uint32Array(wires),
    z = Uint32Array.from(x, (_, j) => 1 << j);
  const frames = [];
  function snapshot() {
    frames.push({ x: x.slice(), z: z.slice() });
  }
  snapshot();
  for (const [op, a, b] of gates) {
    if (op === "h") [x[a], z[a]] = [z[a], x[a]];
    else if (op === "s") z[a] ^= x[a];
    else {
      x[b] ^= x[a];
      z[a] ^= z[b];
    }
    snapshot();
  }
  const result = { gates, wires, frames };
  prepared.set(n, result);
  return result;
}

function circuitEntropy(frame, mask) {
  const total = frame.x.length,
    basis = new Uint32Array(total);
  let projectedRank = 0;
  for (let i = 0; i < total; i++) {
    if (mask & (1 << i)) continue;
    for (let word of [frame.x[i], frame.z[i]]) {
      while (word) {
        const pivot = 31 - Math.clz32(word);
        if (!basis[pivot]) {
          basis[pivot] = word;
          projectedRank++;
          break;
        }
        word ^= basis[pivot];
      }
    }
  }
  return binCount(mask) - total + projectedRank;
}
