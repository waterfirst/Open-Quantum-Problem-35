"use strict";
const el = (id) => document.getElementById(id);
const params = new URLSearchParams(location.search);
let en =
  params.get("lang") === "en" ||
  (!params.has("lang") && !navigator.language.startsWith("ko"));
let n = [8, 19, 21, 23].includes(Number(params.get("n")))
  ? Number(params.get("n"))
  : 8;
let dirac = false,
  target = false,
  selected = 0,
  supports,
  witness;
const t = (ko, eng) => (en ? eng : ko);
const binCount = (mask) => {
  let count = 0;
  while (mask) {
    mask &= mask - 1;
    count++;
  }
  return count;
};
const localD = () => (n === 8 ? 4 : n === 21 ? 514 : 262);
function stateSupports() {
  const rows = generators[n === 8 && dirac ? "dirac" : n],
    length = 2 ** rows.length;
  const x = new Uint32Array(length),
    z = new Uint32Array(length);
  supports = new Uint32Array(length);
  let min = n + 1;
  for (let i = 1; i < length; i++) {
    const bit = i & -i,
      prev = i ^ bit,
      g = rows[31 - Math.clz32(bit)];
    x[i] = x[prev] ^ g[0];
    z[i] = z[prev] ^ g[1];
    const mask = x[i] | z[i];
    if (n === 8) {
      for (let j = 0; j < 8; j++)
        if ((mask >> (2 * (7 - j))) & 3) supports[i] |= 1 << j;
    } else supports[i] = mask;
    const w = binCount(supports[i]);
    if (w < min) {
      min = w;
      witness = supports[i];
    }
  }
  if (n === 8) witness = dirac ? 57 : 75; // Physical parties 1, 2, 4, 7.
}
function setSystem(value) {
  n = value;
  dirac = false;
  stateSupports();
  selected = n === 8 ? witness : 2 ** Math.floor(n / 2) - 1;
  target = false;
  render();
}
function button(parent, text, handler, pressed) {
  const b = document.createElement("button");
  b.type = "button";
  b.textContent = text;
  b.onclick = handler;
  b.setAttribute("aria-pressed", String(pressed));
  parent.append(b);
  return b;
}
function render() {
  document.documentElement.lang = en ? "en" : "ko";
  document
    .querySelectorAll("[data-ko]")
    .forEach(
      (node) => (node.textContent = en ? node.dataset.en : node.dataset.ko),
    );
  el("lang").textContent = t("English", "한국어");
  el("intro").textContent = t(
    "입자를 눌러 관찰할 부분을 바꿔 보세요. 남겨 둔 입자에서 어떤 정보를 읽을 수 있을까요?",
    "Choose the parties you can observe. How much information survives when you trace out the rest?",
  );
  const systems = el("systems");
  systems.replaceChildren();
  for (const value of [8, 19, 21, 23])
    button(
      systems,
      t(value + "입자", value + " parties"),
      () => setSystem(value),
      n === value,
    );
  const modes = el("modes");
  modes.replaceChildren();
  button(
    modes,
    n === 8
      ? t("그래프 후보", "Graph candidate")
      : t("큐비트 시드", "Qubit seed"),
    () => {
      target = false;
      dirac = false;
      stateSupports();
      render();
    },
    !target && !dirac,
  );
  if (n === 8)
    button(
      modes,
      t("디랙 구성", "Dirac construction"),
      () => {
        target = false;
        dirac = true;
        stateSupports();
        render();
      },
      !target && dirac,
    );
  button(
    modes,
    n === 8
      ? t("AME 목표 · 가정", "AME target · hypothetical")
      : t("구성된 AME", "Constructed AME"),
    () => {
      target = true;
      render();
    },
    target,
  );
  const d = target || n === 8 ? localD() : 2,
    a = binCount(selected);
  const full = BigInt(d) ** BigInt(a);
  let rank,
    count = 0;
  if (target) rank = BigInt(d) ** BigInt(Math.min(a, n - a));
  else {
    for (const mask of supports) if ((mask & ~selected) === 0) count++;
    rank = full / BigInt(count);
  }
  el("dimension").textContent = t("입자당 ", "Local dimension ") + d;
  el("kept").textContent = t("선택한 입자", "Observed parties");
  el("number").textContent = a;
  el("total").textContent = t("전체 " + n + "개", "out of " + n);
  const nodes = el("nodes");
  nodes.replaceChildren();
  for (let i = 0; i < n; i++) {
    const active = Boolean(selected & (1 << i)),
      angle = (2 * Math.PI * i) / n - Math.PI / 2;
    const b = button(
      nodes,
      String(i + 1),
      () => {
        selected ^= 1 << i;
        render();
        el("nodes").children[i].focus();
      },
      active,
    );
    b.className = "node";
    b.setAttribute("aria-label", t("입자 ", "Party ") + (i + 1));
    b.style.left = 50 + 41 * Math.cos(angle) + "%";
    b.style.top = 50 + 41 * Math.sin(angle) + "%";
  }
  el("cutPanel").hidden = n !== 8;
  if (n === 8) {
    const tiles = el("cutTiles");
    tiles.replaceChildren();
    for (let mask = 1; mask < 256; mask += 2) {
      if (binCount(mask) !== 4) continue;
      const ids = Array.from({ length: 8 }, (_, j) => j + 1)
        .filter((i) => mask & (1 << (i - 1)))
        .join("");
      const bad = !target && mask === witness;
      const tile = button(
        tiles,
        ids,
        () => {
          selected = mask;
          render();
        },
        selected === mask || selected === (255 ^ mask),
      );
      tile.className = bad ? "bad" : "";
      tile.setAttribute(
        "aria-label",
        ids +
          " · " +
          (bad ? t("결함", "defect") : t("최대혼합", "maximally mixed")),
      );
    }
    el("cutSummary").textContent = target
      ? t("35 / 35 · 목표", "35 / 35 · target")
      : "34 / 35";
    el("cutHint").textContent = t(
      "숫자는 한쪽에 남긴 네 입자입니다. 색이 진한 주황 칸은 결함 분할입니다.",
      "Each label names the four parties on one side. Orange marks the defective cut.",
    );
  }
  el("preset").textContent =
    n === 8
      ? t("결함 분할", "Defective cut")
      : t("최소 무게 지지집합", "Minimum-weight support");
  el("balanced").textContent = t("앞쪽 절반", "First half");
  el("invert").textContent = t("여집합", "Complement");
  el("verdict").textContent =
    rank === full
      ? t("최대혼합", "Maximally mixed")
      : t("일부 차원만 점유", "Partially occupied");
  if (!a)
    el("why").textContent = t(
      "선택한 입자가 없어 부분상태의 차원은 1입니다.",
      "The empty subset has a one-dimensional state.",
    );
  else if (target)
    el("why").textContent =
      n === 8
        ? t(
            "AME(8,4)가 존재한다면 이 분할에서 기대하는 스펙트럼입니다.",
            "This is the target spectrum if AME(8,4) exists.",
          )
        : t(
            "구성 정리와 순수 상태의 슈미트 분해로 얻은 스펙트럼입니다.",
            "The construction theorem and pure-state Schmidt decomposition determine this spectrum.",
          );
  else
    el("why").textContent = t(
      "선택 영역에만 작용하는 비항등 안정화자는 " + (count - 1) + "개입니다.",
      count -
        1 +
        " nonidentity stabilizer(s) act entirely on the selected subset.",
    );
  el("rank").textContent = rank.toString();
  el("purity").textContent = rank === 1n ? "1" : "1 / " + rank;
  const entropy = Math.log2(Number(rank));
  el("entropy").textContent = Number(entropy.toFixed(4)) + " bit";
  const ratio = Number(rank) / Number(full),
    pct = 100 * ratio;
  el("density").textContent =
    (pct === 100
      ? "100"
      : pct < 0.001
        ? pct.toExponential(2)
        : Number(pct.toFixed(3))) + "%";
  el("fill").style.width = pct + "%";
  el("spectrumText").textContent = t(
    "전체 " + full + "차원 중 " + rank + "차원이 같은 확률을 갖습니다.",
    rank + " of " + full + " dimensions have equal nonzero probability.",
  );
  el("methodTitle").textContent =
    n === 8
      ? t("한 분할에서 드러나는 결함", "The cut that reveals the defect")
      : t(
          "시드에서 " + n + "입자 AME까지",
          "From a seed to a " + n + "-party AME",
        );
  const k = Math.floor(n / 2),
    refs = n === 21 ? 8 : 7;
  el("method").textContent =
    n === 8
      ? t(
          "공개 그래프 후보는 균형 분할 35개 중 34개에서 최대혼합입니다. 결함 분할 1247에서는 가능한 256차원 중 64차원만 차지합니다. 두 모드를 눌러 목표와 비교하세요.",
          "The graph passes 34 of 35 balanced cuts. On 1247 its marginal occupies 64 of 256 dimensions. Switch modes to compare it with the AME target.",
        )
      : t(
          "시드의 " +
            k +
            "입자 축약은 모두 최대혼합입니다. 유한체 결합을 거친 첫 예는 AME(" +
            n +
            "," +
            localD() +
            ")입니다. QASM은 시드를 준비하며, 마지막 참조 큐비트 " +
            refs +
            "개를 무시하면 혼합상태를 얻습니다.",
          "Every " +
            k +
            "-party seed marginal is maximally mixed. The first field in this construction gives AME(" +
            n +
            "," +
            localD() +
            "). The QASM prepares the seed. Discard its final " +
            refs +
            " reference qubits to obtain the mixture.",
        );
  const repo =
    "https://github.com/waterfirst/Open-Quantum-Problem-35/blob/main/";
  if (n === 8 && dirac && !target)
    el("method").textContent = t(
      "네 반교환 행렬을 이용하면 1247의 랭크는 256으로 회복되지만 1456의 랭크가 64가 됩니다. 두 분할을 번갈아 선택해 보세요. 평균 손실은 여전히 3/35입니다.",
      "Four anticommuting matrices restore rank 256 on 1247 and reduce the rank on 1456 to 64. Select these two cuts to compare. The mean loss remains 3/35.",
    );
  el("proof").href =
    repo +
    (n === 8
      ? dirac && !target
        ? "research/ame84/dirac/tie.json"
        : "research/ame84/erasure_subspaces/REPORT.md"
      : "research/ame_odd_coupling/FAMILIES.md");
  el("proof").textContent = t("구성과 검산 ↗", "Construction and evidence ↗");
  el("circuit").hidden = n === 8;
  el("circuit").href = "../research/ame_odd_coupling/seed" + n + ".qasm";
  el("circuit").download = "seed" + n + ".qasm";
  el("circuit").textContent = t("시드 회로 받기 ↓", "Download seed circuit ↓");
}
el("lang").onclick = () => {
  en = !en;
  render();
};
el("preset").onclick = () => {
  selected = witness;
  render();
};
el("balanced").onclick = () => {
  selected = 2 ** Math.floor(n / 2) - 1;
  render();
};
el("invert").onclick = () => {
  selected ^= 2 ** n - 1;
  render();
};
setSystem(n);
