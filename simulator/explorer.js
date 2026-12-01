"use strict";
const el = (id) => document.getElementById(id);
const params = new URLSearchParams(location.search);
let en =
  params.get("lang") === "en" ||
  (!params.has("lang") && !navigator.language.startsWith("ko"));
let n = 8,
  target = false,
  selected = 0,
  witness = 75;
const t = (ko, eng) => (en ? eng : ko);
function binCount(mask) {
  let count = 0;
  while (mask) {
    mask &= mask - 1;
    count++;
  }
  return count;
}
const localD = () => (n === 8 ? 4 : n === 21 ? 514 : 262);
const repo = "https://github.com/waterfirst/Open-Quantum-Problem-35/blob/main/";
function button(parent, text, handler, pressed) {
  const b = document.createElement("button");
  b.type = "button";
  b.textContent = text;
  b.onclick = handler;
  b.setAttribute("aria-pressed", String(pressed));
  parent.append(b);
  return b;
}
function setSystem(value, angle) {
  stopPlayback();
  n = value;
  target = false;
  step =
    n === 8
      ? Number.isFinite(angle)
        ? Math.round(Math.max(0, Math.min(180, angle)))
        : 0
      : seedGates[n].length;
  selected = n === 8 ? 75 : 2 ** Math.floor(n / 2) - 1;
  if (n !== 8) {
    const x = new Uint32Array(2 ** generators[n].length),
      z = x.slice();
    let best = n + 1;
    for (let i = 1; i < x.length; i++) {
      const bit = i & -i,
        g = generators[n][31 - Math.clz32(bit)];
      x[i] = x[i ^ bit] ^ g[0];
      z[i] = z[i ^ bit] ^ g[1];
      const mask = x[i] | z[i],
        w = binCount(mask);
      if (w < best) {
        witness = mask;
        best = w;
      }
    }
  }
  render();
}
function selectSubset(mask) {
  if (target) stopPlayback();
  selected = mask;
  render();
}
function switchMode(isTarget, newStep) {
  stopPlayback();
  target = isTarget;
  if (!target) step = newStep;
  render();
}
function marginal() {
  const a = binCount(selected);
  if (target) {
    const k = Math.min(a, n - a),
      d = localD(),
      rank = BigInt(d) ** BigInt(k);
    return {
      rank,
      entropy: k * Math.log2(d),
      purity: 1 / Number(rank),
      flat: true,
    };
  }
  if (n === 8) return phaseSpectrum(selected, step);
  const entropy = circuitEntropy(circuitFrames(n).frames[step], selected);
  return {
    rank: 2n ** BigInt(entropy),
    entropy,
    purity: 2 ** -entropy,
    flat: true,
  };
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
    "분할을 고르고 재생해 보세요. 위상과 양자 게이트가 관찰할 수 있는 정보의 양을 바꿉니다.",
    "Choose a subset and press play to see how phases and quantum gates change the information it holds.",
  );
  const systems = el("systems");
  systems.replaceChildren();
  for (const size of [8, 19, 21, 23])
    button(
      systems,
      t(size + "입자", size + " parties"),
      () => setSystem(size),
      size === n,
    );
  const modes = el("modes");
  modes.replaceChildren();
  button(
    modes,
    n === 8
      ? t("그래프 후보 · 0°", "Graph · 0°")
      : t("큐비트 시드", "Qubit seed"),
    () => switchMode(false, n === 8 ? 0 : seedGates[n].length),
    false,
  );
  if (n === 8)
    button(
      modes,
      t("디랙 구성 · 180°", "Dirac · 180°"),
      () => switchMode(false, 180),
      false,
    );
  button(
    modes,
    n === 8
      ? t("AME 목표 · 가정", "AME target · hypothetical")
      : t("구성된 AME", "Constructed AME"),
    () => switchMode(true, step),
    target,
  );
  const nodes = el("nodes");
  nodes.replaceChildren();
  for (let i = 0; i < n; i++) {
    const angle = (2 * Math.PI * i) / n - Math.PI / 2;
    const b = button(
      nodes,
      String(i + 1),
      () => {
        selectSubset(selected ^ (1 << i));
        el("nodes").children[i].focus();
      },
      false,
    );
    b.className = "node";
    b.setAttribute("aria-label", t("입자 ", "Party ") + (i + 1));
    b.style.left = 50 + 41 * Math.cos(angle) + "%";
    b.style.top = 50 + 41 * Math.sin(angle) + "%";
  }
  const d = target || n === 8 ? localD() : 2;
  el("dimension").textContent = t("입자당 ", "Local dimension ") + d;
  el("total").textContent = t(
    " / " + n + "개 입자 선택",
    " / " + n + " parties selected",
  );
  el("preset").textContent =
    n === 8
      ? t("결함 분할", "Defective cut")
      : t(
          "최종 시드의 최소 무게 지지집합",
          "Final seed: minimum-weight support",
        );
  el("balanced").textContent = t("앞쪽 절반", "First half");
  el("invert").textContent = t("여집합", "Complement");
  el("methodTitle").textContent =
    n === 8
      ? t("위상과 손실을 계산하는 방법", "How the phase path is calculated")
      : t("큐비트 시드와 전체 AME", "The qubit seed and the coupled AME");
  el("method").textContent =
    n === 8
      ? t(
          "그래프 후보의 두 이진 패리티가 모두 1인 진폭에 위상 exp(iθ)를 곱합니다. 180°에서 디랙 구성과 국소 위상만큼 차이 납니다. 다섯 점에서 정수 행렬 항등식을 검사해 모든 각도의 부분계 스펙트럼을 구했습니다.",
          "Each amplitude whose two binary parities are both one gains a phase exp(iθ). At 180° this agrees with the Dirac construction up to local phases. Integer matrix identities at five points certify the subset spectra for all angles.",
        )
      : t(
          "게이트는 공개한 QASM 순서를 따릅니다. 이상적인 클리퍼드 회로를 추적해 참조 큐비트를 제외한 부분계의 스펙트럼을 계산합니다. 전체 AME 모드는 구성 정리에서 얻은 값입니다.",
          "Playback follows the published QASM in order. An ideal Clifford simulation gives the spectrum of each data subset after tracing out the references. The full AME mode uses the construction theorem.",
        );
  el("proof").href =
    repo +
    (n === 8
      ? "research/ame84/dirac/PHASE_PATH.md"
      : "research/ame_odd_coupling/FAMILIES.md");
  el("proof").textContent = t("구성과 검산 ↗", "Construction and evidence ↗");
  el("circuit").hidden = n === 8;
  el("circuit").href = "../research/ame_odd_coupling/seed" + n + ".qasm";
  el("circuit").download = "seed" + n + ".qasm";
  el("circuit").textContent = t("시드 회로 받기 ↓", "Download seed circuit ↓");
  configureScope();
  drawFrame();
}
function formatPercent(value) {
  if (value >= 1e6 || (value > 0 && value < 0.01))
    return value.toExponential(2) + "%";
  return Number(value.toFixed(2)) + "%";
}
function drawFrame() {
  el("verdict")
    .closest("section")
    .setAttribute("aria-live", playing ? "off" : "polite");
  const result = marginal(),
    a = binCount(selected),
    d = target || n === 8 ? localD() : 2;
  const full = BigInt(d) ** BigInt(a),
    uniform = result.flat && result.rank === full;
  const modeButtons = el("modes").children;
  modeButtons[0].setAttribute(
    "aria-pressed",
    String(!target && (n !== 8 || step === 0)),
  );
  if (n === 8)
    modeButtons[1].setAttribute(
      "aria-pressed",
      String(!target && step === 180),
    );
  const percent = result.flat
    ? 100 * Number(full / result.rank - 1n)
    : 100 * Math.max(0, Number(full) * result.purity - 1);
  const rate = formatPercent(percent);
  el("selectionLoss").textContent = rate;
  el("selectionLoss").classList.toggle("positive", percent > 0);
  el("selectionLoss").classList.toggle("compact", rate.length > 6);
  el("liveLoss").textContent = rate;
  const ids = Array.from({ length: n }, (_, i) => i + 1).filter(
    (i) => selected & (1 << (i - 1)),
  );
  el("selectedIds").textContent = "A = {" + ids.join(", ") + "}";
  el("number").textContent = a;
  const gate =
    !target && n !== 8 && step ? seedGates[n][step - 1].slice(1) : [];
  Array.from(el("nodes").children).forEach((b, i) => {
    b.setAttribute("aria-pressed", String(Boolean(selected & (1 << i))));
    b.classList.toggle("on-gate", gate.includes(i));
  });
  el("verdict").textContent = uniform
    ? t("최대혼합", "Maximally mixed")
    : result.rank < full
      ? t("일부 차원만 점유", "Partially occupied")
      : t("고윳값이 서로 다름", "Unequal eigenvalues");
  if (!a)
    el("why").textContent = t(
      "빈 부분계의 차원은 1입니다.",
      "The empty subsystem has dimension one.",
    );
  else if (target)
    el("why").textContent =
      n === 8
        ? t(
            "가정한 AME(8,4)의 목표 스펙트럼입니다.",
            "This is the target spectrum for a hypothetical AME(8,4).",
          )
        : t(
            "구성 정리가 보장하는 AME 부분계 스펙트럼입니다.",
            "The AME construction guarantees this subset spectrum.",
          );
  else if (!result.flat)
    el("why").textContent = t(
      "현재 위상에서 양의 고윳값이 두 크기로 나뉩니다.",
      "At this phase the positive eigenvalues have two distinct sizes.",
    );
  else {
    const count = full / result.rank - 1n;
    el("why").textContent = t(
      "양의 고윳값이 모두 같은 크기입니다.",
      "All positive eigenvalues have the same size.",
    );
    if (n !== 8 || step === 0 || step === 180)
      el("why").textContent = t(
        "선택 영역에만 작용하는 비항등 안정화자는 " + count + "개입니다.",
        count + " nonidentity stabilizer(s) act entirely on this subset.",
      );
  }
  el("rank").textContent = result.rank.toString();
  el("entropy").textContent = Number(result.entropy.toFixed(4)) + " bit";
  el("purity").textContent = result.flat
    ? result.rank === 1n
      ? "1"
      : "1 / " + result.rank
    : Number(result.purity.toPrecision(7));
  const pct = (100 * Number(result.rank)) / Number(full);
  el("density").textContent =
    (pct < 0.001 ? pct.toExponential(2) : Number(pct.toFixed(3))) + "%";
  el("fill").style.width = pct + "%";
  el("spectrumText").textContent = t(
    "전체 " +
      full +
      "차원 중 " +
      result.rank +
      "차원이 양의 고윳값을 가집니다.",
    result.rank + " of " + full + " dimensions have positive eigenvalues.",
  );
  drawScope(result);
  drawEigen(result, full);
}
el("lang").onclick = () => {
  en = !en;
  render();
};
el("preset").onclick = () =>
  selectSubset(n === 8 ? (step > 90 ? 57 : 75) : witness);
el("balanced").onclick = () => selectSubset(2 ** Math.floor(n / 2) - 1);
el("invert").onclick = () => selectSubset(selected ^ (2 ** n - 1));
el("play").onclick = togglePlayback;
el("prev").onclick = () => seek(position() - 1);
el("next").onclick = () => seek(position() + 1);
el("speed").onclick = () => {
  speed = speed === 1 ? 2 : speed === 2 ? 0.5 : 1;
  syncPlaybackClock();
  render();
};
el("scrub").oninput = (e) => seek(Number(e.target.value));
document.addEventListener("visibilitychange", syncPlaybackClock);
window.addEventListener("pageshow", syncPlaybackClock);
if (typeof ResizeObserver === "function") {
  new ResizeObserver(drawFrame).observe(el("scopePlot"));
} else {
  window.addEventListener("resize", drawFrame);
}
setSystem(
  [8, 19, 21, 23].includes(Number(params.get("n")))
    ? Number(params.get("n"))
    : 8,
  Number(params.get("angle")),
);
if (
  params.get("play") === "1" &&
  !matchMedia("(prefers-reduced-motion: reduce)").matches
)
  togglePlayback();

// Both plots support point-and-seek; the range input provides keyboard scrubbing.
function seekAtPointer(event) {
  const box = event.currentTarget.getBoundingClientRect();
  if (event.currentTarget === el("scopeTrace") || target || n === 8) {
    const fraction = Math.max(
      0,
      Math.min(1, (event.clientX - box.left - 33) / (box.width - 47)),
    );
    seek(fraction * maxStep());
  } else {
    const gates = seedGates[n],
      size = box.width < 420 ? 13 : 21;
    const start = Math.max(
      0,
      Math.min(gates.length - size, step - 1 - Math.floor(size / 2)),
    );
    const index = Math.max(
      0,
      Math.min(
        size - 1,
        Math.floor(((event.clientX - box.left - 38) / (box.width - 50)) * size),
      ),
    );
    seek(start + index + 1);
  }
}
el("scopePlot").onclick = seekAtPointer;
el("scopeTrace").onclick = seekAtPointer;
