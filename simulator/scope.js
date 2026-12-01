"use strict";
const palette = {
  amber: "#ffb477",
  cyan: "#61ead3",
  lilac: "#c7b3ff",
  line: "#355454",
  text: "#b5cbc7",
  white: "#f1f6ed",
};
let step = 0,
  playing = false,
  speed = 1,
  animation = 0,
  startTime = 0,
  startStep = 0;
let traceKey = "",
  traceData = [];
const cutMasks = Array.from({ length: 256 }, (_, i) => i)
  .filter((m) => m & 1 && m.toString(2).split("1").length === 5)
  .sort((a, b) => cutName(a).localeCompare(cutName(b)));
const maxStep = () => (target ? n : n === 8 ? 180 : seedGates[n].length);
const position = () => (target ? binCount(selected) : step);
function stopPlayback() {
  playing = false;
  cancelAnimationFrame(animation);
}
function applyStep(value) {
  const i = Math.max(0, Math.min(maxStep(), Math.round(value)));
  if (target) selected = 2 ** i - 1;
  else step = i;
}
function advancePlayback(time) {
  if (!playing || document.hidden) return;
  const elapsed = Math.max(0, time - startTime);
  const next = Math.min(
    maxStep(),
    startStep + Math.floor((elapsed * maxStep() * speed) / 12000),
  );
  if (next !== position()) {
    applyStep(next);
    if (next === maxStep()) playing = false;
    drawFrame();
  }
  if (playing) animation = requestAnimationFrame(advancePlayback);
}
function syncPlaybackClock() {
  cancelAnimationFrame(animation);
  if (!playing || document.hidden) return;
  startTime = performance.now();
  startStep = position();
  animation = requestAnimationFrame(advancePlayback);
}
function togglePlayback() {
  if (playing) stopPlayback();
  else {
    if (position() === maxStep()) applyStep(0);
    playing = true;
    syncPlaybackClock();
  }
  render();
}
function seek(value) {
  stopPlayback();
  applyStep(value);
  render();
}
function selectedExtra() {
  return (
    n === 8 &&
    !target &&
    binCount(selected) === 4 &&
    ![1, 2].includes(Number(phaseClasses[selected]))
  );
}
function cutName(mask) {
  return Array.from({ length: 8 }, (_, i) => i + 1)
    .filter((i) => mask & (1 << (i - 1)))
    .join("");
}
function buildTiles() {
  const tiles = el("cutTiles");
  tiles.replaceChildren();
  for (const mask of cutMasks) {
    const b = button(
      tiles,
      cutName(mask),
      () => {
        selectSubset(mask);
        el("cutTiles")
          .querySelector('[data-mask="' + mask + '"]')
          .focus({ preventScroll: true });
      },
      false,
    );
    b.dataset.mask = mask;
  }
}
function updateTiles() {
  let good = 0;
  for (const b of el("cutTiles").children) {
    const mask = Number(b.dataset.mask),
      loss = target ? 0 : phaseLoss(Number(phaseClasses[mask]), step);
    const clear = loss < 1e-12;
    if (clear) good++;
    const active = selected === mask || selected === (255 ^ mask);
    b.className = clear ? "" : "bad";
    b.setAttribute("aria-pressed", String(active));
    b.style.setProperty("--strength", String(Math.sqrt(loss / 3)));
    b.title =
      cutName(mask) + " · " + t("손실률 ", "Loss ") + formatPercent(100 * loss);
    b.setAttribute("aria-label", b.title);
  }
  el("cutSummary").textContent =
    good + "/35 " + t("최대혼합", "maximally mixed");
}
function canvasView(id) {
  const canvas = el(id),
    box = canvas.getBoundingClientRect(),
    scale = Math.min(2, window.devicePixelRatio || 1);
  if (!box.width || !box.height) return null;
  const w = Math.round(box.width * scale),
    h = Math.round(box.height * scale);
  if (canvas.width !== w || canvas.height !== h) {
    canvas.width = w;
    canvas.height = h;
  }
  const ctx = canvas.getContext("2d");
  if (!ctx) return null;
  ctx.setTransform(scale, 0, 0, scale, 0, 0);
  ctx.clearRect(0, 0, box.width, box.height);
  return { ctx, w: box.width, h: box.height };
}
function line(ctx, x1, y1, x2, y2, color, width = 1) {
  ctx.beginPath();
  ctx.strokeStyle = color;
  ctx.lineWidth = width;
  ctx.moveTo(x1, y1);
  ctx.lineTo(x2, y2);
  ctx.stroke();
}
function label(ctx, str, x, y, align = "left", color = palette.text) {
  ctx.fillStyle = color;
  ctx.font = "11px ui-monospace, monospace";
  ctx.textAlign = align;
  ctx.fillText(str, x, y);
}
function plotLines(id, series, maximum, xMax, xNow, axisLabel, stair = false) {
  const view = canvasView(id);
  if (!view) return;
  const { ctx, w, h } = view,
    left = 33,
    right = w - 14,
    top = 15,
    bottom = h - 28;
  const xx = (i) => left + ((right - left) * i) / xMax,
    yy = (y) => bottom - ((bottom - top) * y) / maximum;
  for (let j = 0; j <= 3; j++) {
    const y = stair ? Math.round((maximum * j) / 3) : (maximum * j) / 3;
    line(ctx, left, yy(y), right, yy(y), palette.line);
    label(ctx, Number(y.toFixed(1)), left - 6, yy(y) + 4, "right");
  }
  for (let i = 0; i <= 4; i++) {
    const v = Math.round((i * xMax) / 4);
    line(ctx, xx(v), top, xx(v), bottom, "#254244");
    label(ctx, String(v) + axisLabel, xx(v), bottom + 17, "center");
  }
  for (const { color, values, dashed } of series) {
    ctx.beginPath();
    ctx.lineWidth = 2.4;
    ctx.strokeStyle = color;
    ctx.setLineDash(dashed ? [5, 4] : []);
    values.forEach((v, i) => {
      if (!i) ctx.moveTo(xx(i), yy(v));
      else {
        if (stair) ctx.lineTo(xx(i), yy(values[i - 1]));
        ctx.lineTo(xx(i), yy(v));
      }
    });
    ctx.stroke();
    ctx.setLineDash([]);
  }
  line(ctx, xx(xNow), top, xx(xNow), bottom, "#edf7ef", 1);
  for (const s of series) {
    ctx.beginPath();
    ctx.arc(xx(xNow), yy(s.values[xNow]), 3.6, 0, 2 * Math.PI);
    ctx.fillStyle = s.color;
    ctx.fill();
    ctx.strokeStyle = "#0d292a";
    ctx.lineWidth = 1;
    ctx.stroke();
  }
}
function wireWindow(model) {
  const view = canvasView("scopePlot");
  if (!view) return;
  const { ctx, w, h } = view;
  const left = 38,
    right = w - 12,
    top = 16,
    bottom = h - 19;
  const windowSize = w < 420 ? 13 : 21;
  const start = Math.max(
    0,
    Math.min(
      model.gates.length - windowSize,
      step - 1 - Math.floor(windowSize / 2),
    ),
  );
  const xx = (g) => left + ((right - left) * (g - start + 0.5)) / windowSize;
  const gap = 6;
  const yy = (wire) =>
    top +
    ((bottom - top - gap) * wire) / (model.wires - 1) +
    (wire >= n ? gap : 0);
  ctx.fillStyle = "#203f41";
  ctx.fillRect(left, yy(n) - 3, right - left, bottom - yy(n) + 7);
  for (let i = 0; i < model.wires; i++)
    line(ctx, left, yy(i), right, yy(i), i < n ? "#345052" : "#526566", 0.7);
  for (const i of [0, n - 1, n, model.wires - 1])
    label(
      ctx,
      (i < n ? "Q" : "R") + (i < n ? i + 1 : i - n + 1),
      left - 6,
      yy(i) + 3,
      "right",
    );
  if (step > 0) {
    const x = xx(step - 1);
    ctx.fillStyle = "#9de4c621";
    ctx.fillRect(x - 7, top - 7, 14, bottom - top + 14);
  }
  for (let i = start; i < start + windowSize; i++) {
    const [gate, a, b] = model.gates[i],
      active = i === step - 1,
      x = xx(i);
    const c = active ? palette.amber : i < step ? palette.cyan : "#75908f";
    if (gate === "cx") {
      line(ctx, x, yy(a), x, yy(b), c, active ? 2 : 1.1);
      ctx.fillStyle = c;
      ctx.beginPath();
      ctx.arc(x, yy(a), 2.8, 0, 2 * Math.PI);
      ctx.fill();
      ctx.beginPath();
      ctx.arc(x, yy(b), 4.2, 0, 2 * Math.PI);
      ctx.fillStyle = "#143335";
      ctx.fill();
      ctx.strokeStyle = c;
      ctx.stroke();
      line(ctx, x - 3, yy(b), x + 3, yy(b), c);
      line(ctx, x, yy(b) - 3, x, yy(b) + 3, c);
    } else {
      ctx.fillStyle = c;
      ctx.fillRect(x - 5.5, yy(a) - 5.5, 11, 11);
      label(ctx, gate.toUpperCase(), x, yy(a) + 3.6, "center", "#0d292a");
    }
  }
  label(ctx, "#" + (start + 1), left, bottom + 17);
  label(ctx, "#" + (start + windowSize), right, bottom + 17, "right");
}
function keyItem(color, text) {
  const e = document.createElement("span"),
    chip = document.createElement("i");
  chip.style.background = color;
  e.append(chip, text);
  el("plotKey").append(e);
}
const angles = Array.from({ length: 181 }, (_, i) => i);
const phaseLines = [
  { color: palette.amber, values: angles.map((i) => phaseLoss(1, i)) },
  { color: palette.cyan, values: angles.map((i) => phaseLoss(2, i)) },
  { color: palette.lilac, values: angles.map(meanLoss), dashed: true },
];
function configureScope() {
  el("scopePlot").classList.toggle("circuit", !target && n !== 8);
  el("cutPanel").hidden = n !== 8;
  el("tracePanel").hidden = n === 8;
  el("instrumentSystem").textContent =
    t(n + "입자", n + " parties") +
    "  /  " +
    (target ? "AME" : n === 8 ? "θ" : "QASM");
  el("instrumentTitle").textContent = target
    ? t("부분계의 크기와 얽힘", "Entanglement by subset size")
    : n === 8
      ? t("결함은 어떻게 이동할까?", "How does the defect move?")
      : t("시드 준비 회로", "Seed preparation circuit");
  el("plotTitle").textContent = target
    ? t("선택 입자 수에 따른 엔트로피 (bit)", "Entropy by subset size (bits)")
    : n === 8
      ? t(
          "위상각에 따른 분할 손실 (1 = 100%)",
          "Cut loss along the phase path (1 = 100%)",
        )
      : t(
          "데이터·참조 큐비트에 적용한 게이트",
          "Gates on data and reference qubits",
        );
  el("plotKey").replaceChildren();
  if (target) keyItem(palette.cyan, t("AME 스펙트럼", "AME spectrum"));
  else if (n === 8) {
    keyItem(palette.amber, "1247");
    keyItem(palette.cyan, "1456");
    keyItem(palette.lilac, t("35개 평균", "35-cut mean"));
    if (selectedExtra()) keyItem("#d9e790", cutName(selected));
  } else {
    keyItem(palette.cyan, t("적용 완료", "Applied"));
    keyItem(palette.amber, t("현재 게이트", "Current gate"));
    keyItem("#75908f", t("다음 게이트", "Upcoming"));
  }
  el("cutHint").textContent = t(
    "칸을 눌러 분할 선택 · 주황이 진할수록 큰 손실",
    "Select a cut · Brighter amber means greater loss",
  );
  el("scrub").max = maxStep();
  el("scrub").setAttribute(
    "aria-label",
    target
      ? t("선택 입자 수", "Observed parties")
      : n === 8
        ? t("위상각", "Phase angle")
        : t("회로 단계", "Circuit step"),
  );
  el("prev").ariaLabel = t("한 단계 뒤로", "Back one step");
  el("next").ariaLabel = t("한 단계 앞으로", "Forward one step");
  el("speed").ariaLabel = t("재생 속도", "Playback speed") + " " + speed + "×";
  el("speed").textContent = speed + "×";
  el("traceTitle").textContent = target
    ? t("부분계 스펙트럼", "Subset spectrum")
    : t("선택한 부분계의 엔트로피 (bit)", "Selected subset entropy (bits)");
  el("scopePlot").setAttribute("aria-label", el("plotTitle").textContent);
  if (target && n !== 8) el("scopeTrace").hidden = true;
  else el("scopeTrace").hidden = false;
  if (n === 8) buildTiles();
}
function drawScope(result) {
  const p = position(),
    m = maxStep();
  el("scrub").value = p;
  el("prev").disabled = p === 0;
  el("next").disabled = p === m;
  el("play").textContent = playing
    ? t("Ⅱ  일시정지", "Ⅱ  Pause")
    : t("▶  재생", "▶  Play");
  el("play").setAttribute("aria-pressed", String(playing));
  el("instrumentPosition").textContent = target
    ? String(p)
    : n === 8
      ? p + "°"
      : p + " / " + m;
  el("instrumentUnit").textContent = target
    ? t("관찰하는 입자", "observed parties")
    : n === 8
      ? t("위상각 θ", "phase angle θ")
      : t("적용한 게이트", "gates applied");
  if (n === 8) updateTiles();
  if (target) {
    const s = Array.from(
      { length: n + 1 },
      (_, a) => Math.min(a, n - a) * Math.log2(localD()),
    );
    plotLines(
      "scopePlot",
      [{ color: palette.cyan, values: s }],
      Math.max(...s),
      n,
      p,
      "",
    );
    el("frameText").textContent =
      n === 8
        ? t("AME(8,4)의 가정된 목표", "Hypothetical AME(8,4) target")
        : t("구성 정리의 스펙트럼", "Spectrum from the construction theorem");
    el("frameStats").textContent =
      "S(A) = " + Number(result.entropy.toFixed(3)) + " bit";
    el("traceNote").textContent =
      t("양의 고윳값은 모두 1 / ", "All nonzero eigenvalues equal 1 / ") +
      result.rank +
      ".";
  } else if (n === 8) {
    const curves = selectedExtra()
      ? [
          ...phaseLines,
          {
            color: "#d9e790",
            values: angles.map((i) =>
              phaseLoss(Number(phaseClasses[selected]), i),
            ),
          },
        ]
      : phaseLines;
    plotLines("scopePlot", curves, 3, 180, p, "°");
    el("frameText").textContent =
      t("선택한 부분계의 순도", "Selected subset purity") +
      "  " +
      Number(result.purity.toPrecision(6));
    el("frameStats").textContent =
      t("35개 평균", "35-cut mean") +
      "  " +
      formatPercent(100 * meanLoss(p)) +
      "  (L=" +
      meanLoss(p).toFixed(5) +
      ")";
  } else {
    const model = circuitFrames(n);
    if (traceKey !== n + "-" + selected) {
      traceKey = n + "-" + selected;
      traceData = model.frames.map((f) => circuitEntropy(f, selected));
    }
    wireWindow(model);
    plotLines(
      "scopeTrace",
      [{ color: palette.cyan, values: traceData }],
      Math.max(3, ...traceData),
      m,
      p,
      "",
      true,
    );
    const gate = p ? model.gates[p - 1] : null;
    const wire = (i) => (i < n ? "Q" + (i + 1) : "R" + (i - n + 1));
    el("frameText").textContent = gate
      ? "#" +
        p +
        "   " +
        gate[0].toUpperCase() +
        "   " +
        gate.slice(1).map(wire).join(" → ")
      : t("초기 상태 |0…0⟩", "Initial state |0…0⟩");
    el("frameStats").textContent = "S(A) = " + result.entropy + " bit";
    el("traceNote").textContent = t(
      "Q는 데이터 큐비트이고 R은 부분 추적할 참조 큐비트입니다.",
      "Q marks data wires. R marks references that are traced out.",
    );
    el("scopeTrace").setAttribute(
      "aria-label",
      el("traceTitle").textContent + " " + result.entropy + " bit",
    );
  }
}

function drawEigen(result, full) {
  const view = canvasView("eigenPlot");
  if (!view) return;
  const { ctx, w, h } = view,
    top = 5,
    bottom = h - 7,
    right = w - 2,
    left = 1;
  const levels = result.levels || [[1 / Number(result.rank), result.rank]];
  const peak = levels[0][0];
  ctx.fillStyle = "#e5e9e0";
  ctx.fillRect(left, top, right - left, bottom - top);
  let x = left;
  for (const [index, [value, mult]] of levels.entries()) {
    const width = ((right - left) * Number(mult)) / Number(full);
    const height = ((bottom - top) * value) / peak;
    ctx.fillStyle = index === 0 ? "#298572" : "#79b7a3";
    ctx.fillRect(x, bottom - height, width, height);
    x += width;
  }
  const baseline = bottom - (bottom - top) / (Number(full) * peak);
  ctx.setLineDash([4, 4]);
  line(ctx, left, baseline, right, baseline, "#463628", 1.3);
  ctx.setLineDash([]);
  const parts = levels.map(([v, c]) => Number(v.toPrecision(4)) + " × " + c);
  if (result.rank < full) parts.push("0 × " + (full - result.rank));
  el("eigenText").textContent =
    t("고윳값 × 개수", "Eigenvalue × count") +
    "  " +
    parts.join("   ·   ") +
    t("   |   점선: 최대혼합 기준", "   |   Dashed: maximally mixed level");
  el("eigenPlot").setAttribute("aria-label", el("eigenText").textContent);
}
