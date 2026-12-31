(() => {
  "use strict";
  const $ = id => document.getElementById(id);
  const engine = createWidV7();
  const version = "Build " + engine.build;
  $("build").textContent = version;
  $("guideTitle").textContent = "Using Arch · " + version;
  document.title = "Arch · " + version + " · Quantum Simulator";
  const paths = {
    help: '<circle cx="12" cy="12" r="9.25"/><path d="M9.3 9a2.75 2.75 0 1 1 4.5 2.2c-1.1.8-1.8 1.1-1.8 2.4M12 17h.01"/>',
    folder: '<path d="M3 19V6a2 2 0 0 1 2-2h5l2 2h6a2 2 0 0 1 2 2v2M3 19l2.5-8a1.4 1.4 0 0 1 1.4-1H21a1 1 0 0 1 1 1.3L20 19a1.4 1.4 0 0 1-1.5 1H4a1 1 0 0 1-1-1Z"/>',
    play: '<path d="M6 4.5Q6 3 7.5 4l12 7q1.5 1 0 2l-12 7Q6 21 6 19.5Z" fill="currentColor"/>',
    stop: '<rect x="5" y="5" width="14" height="14" rx="2" fill="currentColor"/>',
    file: '<path d="M14 3H6a1 1 0 0 0-1 1v16a1 1 0 0 0 1 1h12a1 1 0 0 0 1-1V8l-5-5ZM14 3v5h5M9 12h6m-6 4h5"/>',
    code: '<path d="m7 6-5 6 5 6M17 6l5 6-5 6M14 4l-4 16"/>',
    down: '<path d="m5 9 7 7 7-7"/>',
    library: '<rect x="3" y="4" width="7" height="7" rx="1"/><rect x="14" y="4" width="7" height="7" rx="1"/><rect x="3" y="15" width="7" height="5" rx="1"/><rect x="14" y="15" width="7" height="5" rx="1"/>',
    download: '<path d="M12 3v12m-5-5 5 5 5-5M4 15v4q0 1.5 1.5 1.5h13Q20 20.5 20 19v-4"/>',
    info: '<circle cx="12" cy="12" r="9"/><path d="M12 11v5m0-9v.25"/>',
    circuit: '<path d="M2 6h4m6 0h10M2 18h12m6 0h2M17 6v9M9 9v9"/><rect x="6" y="3" width="6" height="6" rx="1.2"/><rect x="14" y="15" width="6" height="6" rx="1.2"/><circle cx="9" cy="18" r="1.35" fill="currentColor"/><circle cx="17" cy="6" r="1.35" fill="currentColor"/>',
    plus: '<path d="M12 5v14M5 12h14"/>',
    minus: '<path d="M5 12h14"/>',
    expand: '<path d="M4 9V4h5m6 0h5v5m0 6v5h-5m-6 0H4v-5"/>',
    collapse: '<path d="M9 4v5H4m16 0h-5V4m0 16v-5h5M4 15h5v5"/>',
    pulse: '<path d="M1.5 12h4L9 4l5.25 16L18 12h4.5"/>',
    target: '<circle cx="12" cy="12" r="7.5"/><circle cx="12" cy="12" r="2.3"/><path d="M12 1v5m0 12v5M1 12h5m12 0h5"/>',
    copy: '<rect x="8" y="8" width="12" height="13" rx="2"/><path d="M15 5V4a1 1 0 0 0-1-1H5a2 2 0 0 0-2 2v10a1 1 0 0 0 1 1h1"/>',
    chip: '<rect x="5" y="5" width="14" height="14" rx="2"/><path d="M9 2v3m6-3v3M9 19v3m6-3v3M2 9h3m-3 6h3M19 9h3m-3 6h3"/><rect x="9" y="9" width="6" height="6" rx="1"/>',
    close: '<path d="m5 5 14 14M5 19 19 5"/>',
  };

  function setIcon(el, name) {
    el.innerHTML = `<svg class="icon" aria-hidden="true" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-linejoin="round" stroke-linecap="round">${paths[name]}</svg>`;
  }
  for (const el of document.querySelectorAll("[data-icon]")) setIcon(el, el.dataset.icon);

  // A small interference pattern across the title bar.
  const wave = $('wave');
  let ribbons = "";
  for (let i = 0; i < 17; ++i) {
    let d = "";
    for (let j = 0; j <= 180; ++j) {
      const x = j / 180, t = i / 16;
      const envelope = Math.sin(x * Math.PI) ** 1.6;
      const y = 35 + envelope * (Math.sin(x * Math.PI * 5.5 - 2.2 * t + .45) * 19 +
                Math.sin(x * Math.PI * 8 + 3 * t) * 5 + (t - .5) * 13);
      d += (j ? "L" : "M") + (500 * x).toFixed(1) + " " + y.toFixed(1);
    }
    ribbons += `<path d="${d}" stroke="url(#spectrum)" opacity="${.22 + .21 * (i/16)}" fill="none" stroke-width=".78"/>`;
  }
  wave.innerHTML = `<defs><linearGradient id="spectrum"><stop stop-color="#55eab8" stop-opacity="0"/><stop offset=".27" stop-color="#4ee9b5"/><stop offset=".54" stop-color="#48e8b3"/><stop offset=".75" stop-color="#39c697"/><stop offset="1" stop-color="#48daa9" stop-opacity="0"/></linearGradient></defs>${ribbons}`;

  const presets = [
    ["Ring interference", 5, engine._EXAMPLE],
    ["Bell pair", 2, `OPENQASM 3.0;
include "stdgates.inc";

qubit[2] q;
bit[2] c;

// Prepare a Bell pair
h q[0];
cx q[0], q[1];

c = measure q;
`],
    ["GHZ state", 8, `OPENQASM 2.0;
include "qelib1.inc";

qreg q[8];
creg c[8];

h q[0];
cx q[0], q[1];
cx q[1], q[2];
cx q[2], q[3];
cx q[3], q[4];
cx q[4], q[5];
cx q[5], q[6];
cx q[6], q[7];

measure q -> c;
`],
    ["Phase rotations", 4, `OPENQASM 3.0;
include "stdgates.inc";

qubit[4] q;
bit[4] c;

h q;
t q[1];
cx q[0], q[3];
ry(pi/7) q[1];
rz(-0.35) q[0];
cp(3*pi/8) q[1], q[3];
rx(0.42) q[2];
cx q[2], q[1];
h q[3];

c = measure q;
`],
    ["Three-wire gates", 5, `OPENQASM 3.0;
include "stdgates.inc";

qubit[5] q;
bit[5] c;

h q[0];
h q[1];
ccx q[0], q[1], q[2];
ry(pi/3) q[3];
cswap q[2], q[3], q[4];
ccz q[0], q[1], q[4];
h q[1];

c = measure q;
`],
    ["Mixed · seed 69", 24, `qreg q[24];
h q[0];
h q[1];
h q[2];
h q[3];
h q[4];
h q[5];
h q[6];
h q[7];
h q[8];
h q[9];
h q[10];
h q[11];
h q[12];
h q[13];
h q[14];
h q[15];
h q[16];
h q[17];
h q[18];
h q[19];
h q[20];
h q[21];
h q[22];
h q[23];
t q[0];
t q[1];
t q[2];
t q[3];
t q[4];
t q[8];
t q[10];
t q[12];
t q[13];
t q[14];
t q[15];
t q[16];
t q[17];
t q[18];
t q[19];
t q[20];
t q[21];
t q[22];
cx q[23],q[16];
cx q[16],q[6];
cx q[6],q[3];
cx q[3],q[20];
cx q[20],q[12];
cx q[12],q[2];
cx q[2],q[8];
cx q[8],q[11];
cx q[11],q[14];
cx q[14],q[0];
cx q[0],q[1];
cx q[1],q[18];
cx q[18],q[19];
cx q[19],q[13];
cx q[13],q[17];
cx q[17],q[10];
cx q[10],q[15];
cx q[15],q[22];
cx q[22],q[21];
cx q[21],q[7];
cx q[7],q[5];
cx q[5],q[9];
cx q[9],q[4];
h q[0];
h q[1];
h q[2];
h q[3];
h q[4];
h q[5];
h q[6];
h q[7];
h q[8];
h q[9];
h q[10];
h q[11];
h q[12];
h q[13];
h q[14];
h q[15];
h q[16];
h q[17];
h q[18];
h q[19];
h q[20];
h q[21];
h q[22];
h q[23];
t q[0];
t q[2];
t q[3];
t q[4];
t q[5];
t q[6];
t q[7];
t q[9];
t q[10];
t q[11];
t q[12];
t q[13];
t q[14];
t q[17];
t q[18];
t q[19];
t q[20];
t q[21];
t q[22];
t q[23];
cx q[16],q[18];
cx q[18],q[12];
cx q[12],q[1];
cx q[1],q[2];
cx q[2],q[14];
cx q[14],q[13];
cx q[13],q[4];
cx q[4],q[3];
cx q[3],q[11];
cx q[11],q[5];
cx q[5],q[7];
cx q[7],q[15];
cx q[15],q[0];
cx q[0],q[6];
cx q[6],q[9];
cx q[9],q[22];
cx q[22],q[23];
cx q[23],q[19];
cx q[19],q[21];
cx q[21],q[20];
cx q[20],q[10];
cx q[10],q[8];
cx q[8],q[17];
h q[0];
h q[1];
h q[2];
h q[3];
h q[4];
h q[5];
h q[6];
h q[7];
h q[8];
h q[9];
h q[10];
h q[11];
h q[12];
h q[13];
h q[14];
h q[15];
h q[16];
h q[17];
h q[18];
h q[19];
h q[20];
h q[21];
h q[22];
h q[23];
`],
  ];

  const source = $("source"), basis = $("basis"), run = $("run");
  const file = $("file"), tip = $("tip"), status = $("status");
  const tabs = ["amps", "positions", "polynomial"];
  const stats = ["qubits", "depth", "swaps", "hiddenCount", "factors"];
  const fileNames = {amps: "amplitudes.tsv", positions: "positions.tsv", polynomial: "polynomial.txt"};
  const controls = [...document.querySelectorAll('[role="tab"]')];
  const mac = /Mac|iPhone|iPad/.test(navigator.platform);
  let compiled = null, results = null, parts = null;
  let candidates = null, rankedCandidates = null, probed = null;
  let oracleSession = null, oracleTargets = [], oracleByProbability = false;
  const partial = new Map(), equations = new Map();
  let current = "amps", running = false, filename = "", initial = "";
  let toastTimeout = null, fileRequest = 0;

  if (mac) {
    for (const key of document.querySelectorAll("kbd")) key.textContent = key.textContent.replace("Ctrl", "⌘");
  }
  $("gateList").textContent = engine.gates.join("  ");
  $("open").setAttribute("aria-label", "Open QASM file");

  function message(text, state = "", elapsed = "") {
    status.className = state;
    $("message").textContent = text;
    $("message").title = text;
    $("duration").textContent = elapsed;
  }
  function notify(text, error = false) {
    clearTimeout(toastTimeout);
    const toast = $("toast");
    const owner = $("oracleDialog").open ? $("oracleDialog") : document.body;
    if (toast.parentElement !== owner) owner.append(toast);
    toast.textContent = text;
    toast.hidden = false;
    toast.classList.toggle("error", error);
    toastTimeout = setTimeout(() => { toast.hidden = true; }, 3000);
  }
  function showTip(text, event) {
    const owner = document.querySelector("dialog[open]") || document.body;
    if (tip.parentElement !== owner) owner.append(tip);
    tip.textContent = text;
    tip.hidden = false;
    const {width, height} = tip.getBoundingClientRect();
    tip.style.left = Math.max(6, Math.min(innerWidth - width - 10, event.clientX + 14)) + "px";
    tip.style.top = Math.max(6, event.clientY + 22 + height < innerHeight
      ? event.clientY + 16 : event.clientY - height - 10) + "px";
  }
  function hideTip() { tip.hidden = true; }
  const drawCircuit = createCircuitViewer($("circuit"), showTip, hideTip, setIcon);
  document.addEventListener("pointerdown", hideTip);
  window.addEventListener("blur", hideTip);
  window.addEventListener("resize", hideTip);

  const escape = s => s.replaceAll("&", "&amp;").replaceAll("<", "&lt;").replaceAll(">", "&gt;");
  const gates = new Set(engine.gates);
  const words = new Set(["openqasm", "include", "bit", "qubit", "qreg", "creg", "measure", "barrier"]);
  const token = /\/\/[^\n]*|\/\*[\s\S]*?(?:\*\/|$)|"[^"\n]*"|(?:\d*\.)?\d+(?:[eE][-+]?\d+)?|[\p{L}_][\p{L}\p{N}_]*/gu;
  function highlight(s) {
    let out = "", last = 0;
    for (const match of s.matchAll(token)) {
      const word = match[0], key = word.toLowerCase();
      out += escape(s.slice(last, match.index));
      let kind;
      if (word[0] === "/") kind = "comment";
      else if (word[0] === '"') kind = "literal";
      else if (words.has(key)) kind = "keyword";
      else if (gates.has(key)) kind = "operand";
      else if (/^[\d.]/.test(word) || key === "pi" || word === "π") kind = "numeric";
      const html = escape(word);
      out += kind ? `<span class="${kind}">${html}</span>` : html;
      last = match.index + word.length;
    }
    return out + escape(s.slice(last));
  }

  let lines = [], caret = 0, lineStart = [0], lastRange = "";
  function editorUpdate() {
    const pre = $("highlight"), numbers = $("numbers");
    const lineHeight = parseFloat(getComputedStyle(source).lineHeight);
    const first = Math.max(0, Math.floor(source.scrollTop / lineHeight) - 3);
    const last = Math.min(lines.length, first + Math.ceil(source.clientHeight / lineHeight) + 9);
    const begin = lines.length > 600 ? first : 0, end = lines.length > 600 ? last : lines.length;
    const range = begin + "-" + end;
    if (lastRange !== range) {
      pre.innerHTML = highlight(lines.slice(begin, end).join("\n")) + "\n ";
      lastRange = range;
    }
    const pad = parseFloat(getComputedStyle(source).paddingTop);
    pre.style.paddingTop = pad + begin * lineHeight + "px";
    pre.style.paddingBottom = pad + (lines.length - end) * lineHeight + "px";
    pre.scrollTop = source.scrollTop;
    pre.scrollLeft = source.scrollLeft;
    const gutter = [];
    for (let i = first; i < last; ++i) gutter.push(i === caret && document.activeElement === source
      ? `<span>${i + 1}</span>` : String(i + 1));
    numbers.innerHTML = gutter.join("\n");
    numbers.style.transform = `translateY(${first * lineHeight - source.scrollTop}px)`;
    $("lineFocus").style.top = pad + caret * lineHeight - source.scrollTop + "px";
    $("lineFocus").hidden = document.activeElement !== source;
  }

  function updateLines() {
    lines = source.value.split("\n");
    lineStart = [0];
    for (const line of lines) lineStart.push(lineStart.at(-1) + line.length + 1);
    lastRange = "";
    $("editor").style.setProperty("--gutter", Math.max(50, String(lines.length).length * 8 + 30) + "px");
    editorUpdate();
  }
  function cursorMoved() {
    let l = 0, r = lineStart.length - 1;
    while (r - l > 1) {
      const i = (l + r) >> 1;
      if (lineStart[i] <= source.selectionStart) l = i;
      else r = i;
    }
    caret = l;
    editorUpdate();
  }
  source.addEventListener("scroll", editorUpdate, {passive: true});
  source.addEventListener("focus", cursorMoved);
  source.addEventListener("blur", editorUpdate);
  source.addEventListener("selectionchange", cursorMoved);
  source.addEventListener("keyup", cursorMoved);
  source.addEventListener("click", cursorMoved);
  new ResizeObserver(editorUpdate).observe(source);

  function signMarkup(text) {
    return escape(text).replace(/([zu])\[\d+\]/g, (word, key) =>
      `<span class="${key === "z" ? "output" : "hidden"}-sign">${word}</span>`);
  }
  function digits(bits) {
    if (bits.length > 32) return `<span class="shortened">${bits.slice(0, 8)}…${bits.slice(-9)}</span>`;
    return `<span class="digits${bits.length > 8 ? " long" : ""}" aria-label="${bits}">` +
      Array.from(bits, b => `<span${b === "1" ? ' class="one"' : ""}>${b}</span>`).join("") + "</span>";
  }
  function probabilityData(s) {
    const [c, e = "0"] = s.split(/[eE]/);
    if (Number(c) === 0) return {label: "0%", log: -Infinity};
    const log = Math.log10(Number(c)) + Number(e);
    let label = (100 * Number(s)).toFixed(4).replace(/\.?0+$/, "") + "%";
    if (log < -6) {
      const exponent = Math.floor(log) + 2;
      label = `${(10 ** (log + 2 - exponent)).toFixed(3)}e${exponent}%`;
    }
    return {label, log};
  }
  function amplitudeMarkup(z) {
    const [, re, imaginary] = complexParts.exec(z) || [];
    if (!re) return escape(z);
    const op = imaginary[0], im = imaginary.slice(1);
    return `${re}<span class="operator">${op === "-" ? "−" : "+"}</span><span class="imaginary">${im}i</span>`;
  }
  function oracleMethod(row) {
    if (!row) return "Pending";
    const {method, estimated, omitted, rotations, weighted, joint, baked, phase} = row.summary;
    if (method === "basis") return "Deterministic basis state";
    if (phase?.backend === "pair-exact") return phase.correctionDirections ?
      "Bosonic Pair · corrected projection" : "Bosonic Pair · exact blocks";
    if (phase?.backend === "pair-symbolic") return "Bosonic Pair · symbolic estimate";
    if (phase?.backend === "quartic") return "Spinor projection estimate";
    if (estimated) return `Estimate · ${omitted} of ${rotations} residual rotations omitted`;
    if (method === "grover") return "Verified Grover circuit";
    if (method === "amplification") return "Verified amplification";
    if (row.summary.pfaffian) return "Direct numerical amplitude · spinor Pfaffian";
    if (phase?.rotations) return row.exact ? "Exact scalar · phase polynomial" : "Direct numerical amplitude · phase polynomial";
    if (joint) return "Direct numerical amplitude · coherent sum";
    if (baked) return row.exact ? "Exact scalar · Pauli-frame baking" : "Direct numerical amplitude · Pauli-frame baking";
    if (weighted) return "Direct numerical amplitude · complex ratio";
    return row.exact ? "Exact scalar" : "Direct numerical amplitude";
  }
  function estimateNotice(summary) {
    if (summary.normWarning) {
      const p = summary.totalProbability;
      const mass = p > 0 && Number.isFinite(p) ? p.toPrecision(8) : "2^(" + summary.logMass.toFixed(3) + ")";
      return `Norm warning · Total probability was ${mass} before renormalization. Amplitudes may be inaccurate.`;
    }
    if (summary.phase?.backend === "quartic") return "Spinor projection estimate · Normalized probabilities. Phase and probability may be inaccurate.";
    if (summary.phase?.backend === "pair-symbolic") {
      const count = summary.phase.approximatedSigns;
      return `Bosonic Pair estimate · ${count.toLocaleString()} approximate sign interactions. Phase and magnitude may be far off.`;
    }
    const method = summary.phase?.tableFree ? "phase polynomial" : `${summary.active} active bits`;
    return `Estimate · ${method} · ${summary.omitted} of ${summary.rotations} residual rotations omitted. Phase and probability may be inaccurate.`;
  }
  // Preserve the existing TSV columns for consumers of older exports.
  function exportPins(row) {
    return row ? [0, 0, 0, "", row.summary.estimated ? "Estimate" : row.exact ? "Exact" : "Numerical"] : ["", "", "", "", ""];
  }
  const pinColumns = "Pin events\tForced signs\tCorrected signs\tCorrections\tPrototype status";
  function shortAddress(x) {
    return x.length > 16 ? x.slice(0, 6) + "…" + x.slice(-6) : x;
  }
  function rankByProbability(rows, probabilityOf) {
    // Stable ties retain their original query order.
    return rows.sort((a, b) => engine.compareProbabilityText(probabilityOf(b), probabilityOf(a)));
  }
  let display = "table";
  // Scale in log space so even values below Number.MIN_VALUE stay visible.
  const complexParts = /^([+-]?[\d.]+(?:e[+-]?\d+)?)([+-][\d.]+(?:e[+-]?\d+)?)i$/i;
  function componentSize(text, peak) {
    const [c,e = 0] = text.split(/e/i);
    if (!Number(c) || !Number.isFinite(peak)) return 0;
    return Math.sign(Number(c))*Math.min(1,10**(Math.log10(Math.abs(Number(c))) + Number(e) - peak));
  }
  function components(z, peak) {
    const match = complexParts.exec(z);
    return match ? [componentSize(match[1],peak),componentSize(match[2],peak)] : [];
  }
  function inlineBars(z, peak) {
    const bars = components(z,peak).map(v =>
      `<i style="left:${50+50*Math.min(0,v)}%;width:${50*Math.abs(v)}%"></i>`).join("");
    return `<span class="signed-bars" aria-hidden="true">${bars}</span>`;
  }
  function plotRows(rows, peak) {
    const magnitude = display === "magnitude";
    const plot = $("ampPlot");
    plot.classList.toggle("magnitude",magnitude);
    const top = Number.isFinite(peak) ? Math.floor(peak) : 0;
    const scale = !Number.isFinite(peak) ? "0" : top < -3 ?
      (10**(peak-top)).toFixed(2)+"e"+top : (10**peak).toPrecision(3);
    const axis = magnitude ? [scale,"0"] : [scale,"0","−"+scale];
    plot.innerHTML = '<div class="scale">'+axis.map(t=>`<span>${t}</span>`).join("")+'</div><div class="series">'+
      rows.map(([x],i)=>{
        const row = results?.full[i] ?? partial.get(x)?.full[0];
        if (!row) return '<span></span>';
        const [re,im] = components(row[2],peak);
        const values = magnitude ? [Math.hypot(re,im)] : [re,im];
        const bars = values.map(v=>{
          const size = (magnitude ? 100 : 50) * Math.min(1,Math.abs(v));
          return `<i style="bottom:${magnitude ? 0 : v<0 ? 50-size : 50}%;height:${size}%"></i>`;
        }).join("");
        const label = `Address ${x} · ${row[2]} · ${probabilityData(row[3]).label}`;
        return `<button data-address="${x}" title="${label}" aria-label="${label}">${bars}<span>${shortAddress(x)}</span></button>`;
      }).join("")+'</div>';
  }
  $("ampPlot").onclick = event => {
    const bar = event.target.closest("[data-address]");
    if (bar) inspect(bar.dataset.address);
  };
  for (const button of $("ampTools").querySelectorAll("button")) {
    button.onclick = () => {
      display = button.dataset.display;
      for (const item of button.parentNode.children) item.setAttribute("aria-pressed", String(item === button));
      $("ampTable").hidden = display !== "table";
      $("ampPlot").hidden = display === "table";
      $("ampTools").querySelector(".bar-key").innerHTML = display === "magnitude" ?
        "<span>Magnitude |A|</span>" : "<span>Real</span><span>Imaginary</span>";
      renderRows();
      view();
    };
  }
  function renderRows() {
    if (!results && candidates.length && candidates.every(([x]) => partial.has(x))) {
      // Keep the original list for the oracle's query indices, including
      // when its dialog first opens after the batch has already finished.
      rankedCandidates = rankByProbability(candidates.slice(), ([x]) => partial.get(x).full[0][3]);
      hideTip();
      view();
    }
    const rows = results?.short ?? rankedCandidates ?? candidates;
    $("probabilityHeading").setAttribute("aria-sort", results || rankedCandidates ? "descending" : "none");
    const peak = results?.full.length ? probabilityData(results.full[0][3]).log :
      Math.max(-Infinity, ...Array.from(partial.values(), row => probabilityData(row.full[0][3]).log));
    $("ampTools").hidden = !(results?.full.length || partial.size);
    if (display !== "table") plotRows(rows, peak/2);
    $("ampRows").innerHTML = rows.map(([x, bits, amp], i) => {
      const addr = shortAddress(x);
      const start = `<tr data-row="${i}">
        <td><button class="address-btn" aria-label="Inspect address ${x}">${addr}</button></td>
        <td>${digits(bits)}</td>`;
      const done = partial.get(x);
      if (!results && !done) {
        return start + `<td class="sum-link">A(${addr}) <span>${equations.has(x) ? "Equation" : "View sum"} ↗</span></td>
          <td class="sum-prob">|A(${addr})|²</td></tr>`;
      }
      const {label, log} = probabilityData((results?.full[i] ?? done.full[0])[3]);
      const width = log === -Infinity ? 0 : Math.min(100, 100 * 10 ** (log - peak));
      const fullAmp = (results?.full[i] ?? done.full[0])[2];
      return start + `<td><div class="amp-number">${inlineBars(fullAmp,peak/2)}<span>${amplitudeMarkup(amp ?? done.short[0][2])}</span></div></td>
        <td><div class="prob"><div class="track"><div class="fill" style="width:${width}%"></div></div><span class="percent">${label}</span></div></td></tr>`;
    }).join("");
    $("badge").hidden = !rows.length;
    $("badge").textContent = rows.length;
    if (current === "amps") setExportEnabled();
  }
  $("ampRows").onpointermove = event => {
    if (event.pointerType === "touch") return;
    const cell = event.target.closest("td");
    if (!cell) return;
    const row = (results?.full ?? rankedCandidates ?? candidates)[Number(cell.parentElement.dataset.row)];
    const values = partial.get(row[0])?.full[0] ?? row;
    const readout = oracleSession?.rows.get(row[0]);
    const text = cell.cellIndex >= 2 && readout ? oracleMethod(readout) + " " + values[cell.cellIndex] :
      values[cell.cellIndex] ?? `Inspect A(${values[0]})`;
    showTip(text.length > 680 ? text.slice(0, 335) + "…" + text.slice(-335) : text, event);
  };
  $("ampRows").onpointerleave = hideTip;
  $("ampRows").onclick = event => {
    const row = event.target.closest("[data-row]");
    if (row && !getSelection()?.toString()) inspect((results?.short ?? rankedCandidates ?? candidates)[Number(row.dataset.row)][0]);
  };
  for (const el of document.querySelectorAll(".scroll-table")) el.onscroll = hideTip;

  function showCompiled(data) {
    compiled = data;
    const {n, depth, swaps, hidden, power, factors} = data.stats;
    // Keep the signed polynomial for display and export. The worker
    // prepares its separate address lookup from the logical gates.
    compiled.poly = new engine.OutputPolynomial(n, hidden, power, data.terms);
    [n, depth, swaps, hidden, factors].forEach((n, i) => {
      $(stats[i]).textContent = n.toLocaleString("en-US");
    });
    $("factorRows").innerHTML = data.listing.map(([i, factor]) =>
      `<tr><td>${i}</td><td>${signMarkup(factor)}</td></tr>`).join("");
    drawCircuit(data);
  }

  function showExpression() {
    const el = $("expression");
    el.replaceChildren();
    if (parts.length <= 3000) {
      el.innerHTML = parts.map(part => `<p>${signMarkup(part)}</p>`).join("");
    } else {
      // One text node avoids a very large token tree on massive circuits.
      el.textContent = parts.join("\n\n  × ");
    }
  }
  function setExportEnabled() {
    const ready = current === "amps" ? results?.full.length || partial.size :
      current === "positions" ? compiled?.listing.length : parts;
    $("copy").disabled = $("save").disabled = !ready;
  }
  function view() {
    if (current === "polynomial" && compiled && !parts) {
      parts = Array.from(compiled.poly.parts());
      showExpression();
    }
    const hasResult = current === "amps" ? (results?.short ?? candidates)?.length :
      current === "positions" ? compiled?.listing.length : parts;
    setExportEnabled();
    $("inspect").disabled = !compiled;
    $("scoreInfo").classList.toggle("norm-warning", Boolean(results?.summary.normWarning));
    $("scoreInfo").hidden = !candidates?.length || Boolean(results && !results.summary.estimated &&
      !results.summary.normWarning && !results.summary.candidateSource);
    const empty = $("resultEmpty");
    empty.hidden = Boolean(hasResult);
    if (!hasResult && !empty.classList.contains("error")) {
      empty.textContent = current === "positions" && compiled ? "This polynomial has no stored factors." :
        running ? compiled ? "Finding candidate addresses…" : "Building the polynomial…" :
        "Run a circuit to see its results";
    }
    const caption = $("caption");
    if (current === "amps") caption.textContent = candidates && !results ?
      (rankedCandidates ? "Highest probability first · Select a row to inspect its amplitude." :
        "Candidate order · Results sort by probability when complete.") :
      display === "table" ? "Bars scale to the largest magnitude and probability shown. Select a row to inspect." :
      "Basis addresses · Select a bar to inspect its amplitude.";
    if (current === "positions") caption.textContent = "The first 16 Walsh factors in storage order.";
    if (current === "polynomial") caption.innerHTML =
      '<span class="output-sign">z</span> &nbsp;Output signs &nbsp;&nbsp; <span class="hidden-sign">u</span> &nbsp;Hidden signs';
  }

  function selectTab(name) {
    current = name;
    for (const item of tabs) {
      $(item).hidden = item !== name;
      $("tab-" + item).setAttribute("aria-selected", String(name === item));
      $("tab-" + item).tabIndex = name === item ? 0 : -1;
    }
    view();
  }
  controls.forEach((button, i) => {
    button.onclick = () => selectTab(tabs[i]);
    button.onkeydown = event => {
      const dir = event.key === "ArrowRight" ? 1 : event.key === "ArrowLeft" ? -1 : 0;
      if (!dir) return;
      event.preventDefault();
      const next = (i + dir + tabs.length) % tabs.length;
      selectTab(tabs[next]);
      controls[next].focus();
    };
  });

  let clockTimer, started;
  function busy(active, elapsed = 0) {
    clearInterval(clockTimer);
    if (!active) $("ampProgress").hidden = true;
    if (active) {
      started = performance.now() - elapsed;
      clockTimer = setInterval(() => {
        $("duration").textContent = ((performance.now() - started) / 1000).toFixed(1) + " s";
      }, 250);
    }
    running = active;
    run.classList.toggle("stop", active);
    run.title = active ? "Stop simulation (Esc)" : "Run simulation (Ctrl+Enter)";
    setIcon($("runIcon"), active ? "stop" : "play");
    $("runLabel").textContent = active ? "Stop" : "Run simulation";
    run.querySelector("kbd").textContent = active ? "Esc" : (mac ? "⌘ ↵" : "Ctrl ↵");
    $("results").setAttribute("aria-busy", String(active));
  }
  function invalidate() {
    clearOracle();
    $("oracleDialog").close();
    compiled = results = parts = candidates = rankedCandidates = probed = null;
    partial.clear();
    equations.clear();
    $("probe").close();
    $("addressSum").textContent = "";
    $("equationText").textContent = "";
    $("ampHeading").textContent = "Amplitude";
    $("probabilityHeading").textContent = "Probability";
    $("scoreText").textContent = "";
    $("savePhase").disabled = false;
    hideTip();
    drawCircuit(null);
    busy(false);
    $("resultEmpty").className = "empty";
    $("badge").hidden = true;
    $("ampTools").hidden = true;
    $("ampPlot").replaceChildren();
    for (const id of stats) $(id).textContent = "–";
    for (const id of ["ampRows", "factorRows", "expression"]) $(id).replaceChildren();
    for (const el of document.querySelectorAll(".scroll-table, #polynomial")) el.scrollTo(0, 0);
    view();
  }
  function onEdit() {
    ++fileRequest;
    if (compiled || oracleSession || $("resultEmpty").classList.contains("error")) invalidate();
    $("changed").hidden = source.value === initial;
    message("Ready to run", "dirty");
  }
  source.oninput = () => { updateLines(); onEdit(); };
  basis.oninput = onEdit;
  const candidateLabels = {
    marginal: "u → z marginalization",
    prefix: "sequential prefix mass",
    analytic: "analytic F₂ polarity",
  };
  function readCutwidthBits() {
    const el = $("cutwidthBits");
    if (!el) return 26;
    const raw = Number(el.value.trim());
    if (!Number.isFinite(raw)) return 26;
    return Math.max(0, Math.trunc(raw));
  }
  function syncOracleControls(syncBitsFromPreset = false) {
    const mode = $("signalBits").value;
    if (syncBitsFromPreset && /^\d+$/.test(mode) && $("cutwidthBits")) {
      $("cutwidthBits").value = mode;
    }
    const estimates = $("allowEstimates");
    estimates.disabled = mode === "phase";
    if ($("candidateMode")) $("candidateMode").disabled = mode === "pfaffian" || mode === "pair";
    if ($("cutwidthBits")) $("cutwidthBits").disabled = mode === "pair" || mode === "auto" || mode === "phase";
  }
  $("signalBits").onchange = () => {
    syncOracleControls(true);
    onEdit();
  };
  if ($("cutwidthBits")) {
    $("cutwidthBits").oninput = () => {
      const mode = $("signalBits").value;
      if (/^\d+$/.test(mode)) $("signalBits").value = "bits";
      onEdit();
    };
    $("cutwidthBits").onchange = () => {
      $("cutwidthBits").value = String(readCutwidthBits());
    };
  }
  $("signalBits").value = "pfaffian";
  $("allowEstimates").checked = true;
  syncOracleControls(false);
  if ($("candidateMode")) $("candidateMode").onchange = onEdit;
  $("allowEstimates").onchange = onEdit;
  basis.onkeydown = event => {
    if (event.key === "Enter" && !running) { event.preventDefault(); build(); }
  };

  function receive(data) {
    if (data.type === "phaseEquation") {
      $("savePhase").disabled = false;
      if (data.error) notify(data.error, true);
      else download(`phase-${data.address}.txt`, data.text + "\n");
      return;
    } else if (data.type === "compiled") {
      showCompiled(data);
      message("Polynomial ready · Preparing the Oracle…", "busy");
    } else if (data.type === "candidates") {
      candidates = data.words.map(x => [String(x), x.toString(2).padStart(compiled.stats.n, "0")]);
      renderRows();
      $("ampHeading").textContent = data.summary.estimated ? "Est. amplitude" : "Amplitude";
      $("probabilityHeading").textContent = data.summary.estimated ? "Est. probability" : "Probability";
      $("scoreText").textContent = data.summary.estimated || data.summary.normWarning ? estimateNotice(data.summary) :
        data.summary.phase?.correctionDirections ? "Bosonic Pair restored all projected signs. The search estimates which addresses to show." :
        data.summary.candidateSource ? "Bosonic Pair estimates which addresses to show. It computes each amplitude and probability with exact blocks." :
        "Reading amplitudes…";
      message(`Reading ${candidates.length} amplitudes…`, "busy", duration(data.elapsed));
    } else if (data.type === "equation") {
      if (!compiled) return;
      equations.set(String(data.address), data);
      if ($("probe").open && probed === data.address) showEquation(data);
      return;
    } else if (data.type === "row") {
      partial.set(String(data.address), data);
      renderRows();
      if ($("probe").open && probed === data.address) readNumber(probed);
      return;
    } else if (data.type === "results") {
      busy(false);
      results = data;
      if (data.summary.phase?.backend === "pair-symbolic") $("scoreText").textContent = estimateNotice(data.summary);
      rankedCandidates = null;
      partial.clear();
      renderRows();
      const n = data.short.length;
      message(`Simulation complete · ${n} ${data.summary.estimated ? "estimate" : "candidate"}${n === 1 ? "" : "s"}`, "", duration(data.elapsed));
      if ($("probe").open && probed !== null) readNumber(probed);
    } else if (data.type === "error") {
      busy(false);
      message(data.message, "error");
      $("resultEmpty").className = "empty error";
      $("resultEmpty").textContent = data.message;
      if (candidates) $("scoreText").textContent = "Calculation interrupted. Completed amplitudes and exact expressions are still available.";
      else if (data.compiled && data.action === "build") selectTab("positions");
    }
    view();
  }

  function duration(ms) {
    return ms < 1000 ? ms.toFixed(1) + " ms" : (ms / 1000).toFixed(2) + " s";
  }

  function build() {
    ++fileRequest;
    invalidate();
    busy(true);
    selectTab("amps");
    message("Routing gates and building the polynomial…", "busy");
    try {
      ensureOracle().build();
    } catch (error) {
      receive({type: "error", message: error.message});
    }
  }
  function stop() {
    if (compiled && candidates?.length) {
      stopOracle();
      busy(false);
      $("scoreText").textContent = `${partial.size} of ${candidates.length} amplitudes complete. Select a row to inspect it.`;
      message("Simulation stopped", "dirty");
      view();
      return;
    }
    invalidate();
    message("Simulation stopped", "dirty");
  }
  run.onclick = () => running ? stop() : build();

  function showOriginalSum() {
    if (probed !== null && $("formula").open && !$("addressSum").textContent) {
      $("addressSum").textContent = Array.from(compiled.poly.parts(probed)).join("\n  ");
      $("addressSum").scrollTop = 0;
    }
  }
  $("formula").ontoggle = showOriginalSum;
  function askAddress(resume = false) {
    probed = null;
    $("probeProgress").hidden = true;
    $("formula").hidden = true;
    $("contracted").hidden = true;
    $("oneOracle").hidden = true;
    try {
      const x = engine.parseBasis($("address").value.trim());
      const {n} = compiled.stats;
      if (x < 0n || x >= 1n << BigInt(n)) throw Error("Expected an unsigned " + n + "-bit address.");
      probed = x;
      const key = String(x);
      $("oneOracle").hidden = false;
      $("addressSum").textContent = "";
      $("formula").hidden = false;
      $("formula").open = !equations.has(key) && !oracleSession.rows.has(key);
      if (equations.has(key)) showEquation(equations.get(key));
      if (oracleSession.rows.has(key)) readNumber(x);
      else {
        showAnswer([key, x.toString(2).padStart(n, "0"), `A(${x})`, `|A(${x})|²`]);
        if (resume || !oracleSession.paused) oracleSession.inspect(key);
      }
      showOriginalSum();
    } catch (error) {
      showAnswer(null, error.message);
    }
  }
  function showEquation({summary, text}) {
    const {method} = summary;
    $("equationInfo").textContent = summary.estimated || summary.normWarning ? estimateNotice(summary) :
      summary.method === "basis" ? "Deterministic basis state · No hidden signs" :
      summary.phase?.correctionDirections ? "Bosonic Pair · corrected projection · all sign interactions restored" :
      summary.phase?.backend === "pair-exact" ? "Bosonic Pair · exact block evolution" :
      method === "amplification" ?
      `Verified amplitude amplification · target ${summary.marked} · ${summary.iterations} iteration(s) · ${summary.ancillas} restored workspace qubits` :
      method === "grover" ?
      `Grover · ${summary.data} data qubits · ${summary.ancillas} restored workspace qubits` +
      (summary.kickback === undefined ? "" : ` · q[${summary.kickback}] in |−⟩`) +
      ` · ${summary.marked} marked · ${summary.iterations} iteration(s)` :
      `Direct read · ${summary.pfaffian ? "spinor Pfaffian" + (summary.active ? ` (${summary.active} active bits)` : "") : summary.phase?.tableFree ? "phase polynomial" : summary.active + " active bits"} · all ${summary.rotations} residual rotations retained` +
      (summary.weighted ? ` · ${summary.weighted} handled by complex ratios` : "") +
      (summary.joint ? ` · ${summary.joint} handled by coherent summation` : "") +
      (summary.baked ? ` · ${summary.baked} handled by Pauli-frame baking` : "") +
      (summary.pfaffian ? ` · ${summary.pfaffian} handled by spinor Pfaffian` : "") +
      (summary.candidateMode && candidateLabels[summary.candidateMode] ? ` · top 16 via ${candidateLabels[summary.candidateMode]}` : "");
    $("equationText").textContent = text;
    $("savePhase").hidden = method !== "signal";
    $("equationText").scrollTop = 0;
    $("contracted").hidden = false;
    $("contracted").open = true;
    $("formula").open = false;
  }
  function readNumber(x) {
    const key = String(x), row = oracleSession.rows.get(key);
    if (row) showAnswer(row.full, null, row.exact, row);
  }
  function inspect(address) {
    if (!compiled) return;
    hideTip();
    $("address").value = address ?? "0";
    $("probe").showModal();
    $("address").select();
    askAddress();
  }
  function exactForm(parts, symbols, power) {
    let text = "";
    for (const [i, n] of parts.entries()) {
      if (!n) continue;
      const magnitude = n < 0n ? -n : n;
      text += n < 0n ? (text ? " − " : "−") : (text ? " + " : "");
      if (magnitude !== 1n || !symbols[i]) text += magnitude;
      text += symbols[i];
    }
    if (!text) return "0";
    if (!power) return text;
    const exponent = power % 2 ? `(${-power}/2)` : -power / 2;
    return text === "1" ? `2^${exponent}` : `(${text}) × 2^${exponent}`;
  }
  function exactAmplitude(exact) {
    const value = exactForm(exact.coefficients, ["", "ω", "i", "ω³"], exact.power);
    return exact.zeta ? "exp(iπ/8) × (" + value + ")" : value;
  }
  function showAnswer(row, error, exact, readout) {
    $("query").disabled = false;
    $("answer").className = error ? "error" : "";
    if (error) { $("answer").textContent = error; return; }
    const [x, bits, amp, p] = row;
    const algebra = exact ? `<dt>Exact amplitude (ω = exp(iπ/4))</dt>
      <dd>${exactAmplitude(exact)}</dd>
      <dt>Exact probability</dt><dd>${exactForm([exact.whole, exact.root], ["", "√2"], 2 * exact.exponent)}</dd>` : "";
    const estimated = readout?.summary.estimated;
    const value = `<dt>${estimated ? "Est. amplitude" : "Amplitude"}</dt><dd>${amplitudeMarkup(amp)}</dd>
      <dt>${estimated ? "Est. probability" : "Probability"}</dt><dd>${p}</dd>`;
    $("answer").innerHTML = `<dl><dt>Address</dt><dd>${x}</dd><dt>Basis state</dt><dd>|${bits}⟩</dd>${value}${algebra}</dl>`;
    if (readout) {
      const note = document.createElement("p");
      note.className = "path-note";
      note.textContent = oracleMethod(readout);
      $("answer").append(note);
    }
  }
  $("probeForm").onsubmit = e => { e.preventDefault(); askAddress(true); };
  $("saveSum").onclick = () => download(`amplitude-${probed}.txt`, $("addressSum").textContent + "\n");
  $("saveEquation").onclick = () => download(`equation-${probed}.txt`, $("equationText").textContent + "\n");
  $("savePhase").onclick = () => {
    $("savePhase").disabled = true;
    oracleSession.exportPhase(probed);
  };
  $("oneOracle").onclick = () => openOracle([String(probed)]);
  $("openOracle").onclick = $("allOracle").onclick = () =>
    openOracle((results?.full ?? candidates)?.map(row => row[0]) ?? ["0"]);


  function clearOracle() {
    oracleSession?.stop();
    oracleSession = null;
    oracleTargets = [];
    $("oracleBody").hidden = true;
    $("oracleStatus").textContent = $("oracleTargets").value = "";
    $("oracleStatus").className = "";
    $("oracleRows").replaceChildren();
    $("oracleMath").open = false;
  }
  function openOracle(words) {
    $("oracleDialog").showModal();
    $("oracleTargets").value = words.join(", ");
    queryOracle(words, "candidates");
  }
  function ensureOracle() {
    const mode = $("signalBits").value;
    const bits = readCutwidthBits();
    const candidateMode = $("candidateMode")?.value;
    const maxBits = mode === "pair" || mode === "auto" || mode === "phase" || mode === "pfaffian" ? mode :
      (mode === "bits" ? bits : Number(mode));
    return oracleSession ??= createAmplitudeOracle(engine, source.value,
      engine.parseBasis(basis.value.trim()), updateOracle, receive,
      {maxBits,
        ...(mode === "pfaffian" ? {cutwidthBits: bits} : {}),
        requireFull:mode === "phase" || !$("allowEstimates").checked,
        ...(candidateMode && !$("candidateMode").disabled ? {candidateMode} : {})});
  }
  function queryOracle(words, mode = "manual") {
    try {
      if (!words.length || words.length > 16) throw Error("Choose 1 to 16 addresses.");
      const {n} = ensureOracle().circuit;
      const addresses = words.map(word => {
        const x = engine.parseBasis(word);
        if (x < 0n || x >= 1n << BigInt(n)) throw Error("Expected an unsigned " + n + "-bit address.");
        return String(x);
      });
      oracleTargets = addresses;
      oracleByProbability = mode === "candidates";
      $("oracleBody").hidden = false;
      $("oracleStatus").className = "";
      oracleSession.query(addresses);
    } catch (error) {
      oracleTargets = [];
      $("oracleBody").hidden = true;
      $("oracleStatus").className = "error";
      $("oracleStatus").textContent = error.message;
    }
  }
  function oracleTableRows() {
    const entries = Array.from(oracleTargets.entries());
    const {rows} = oracleSession;
    if (oracleByProbability && oracleTargets.every(x => rows.has(x))) {
      rankByProbability(entries, ([, x]) => rows.get(x).full[3]);
    }
    return entries;
  }
  function showProgress(id, label, fraction) {
    const box = $(id);
    box.hidden = !label;
    if (!label) return;
    const [name, bar, percent] = box.children;
    name.textContent = name.title = label;
    if (fraction == null) {
      bar.removeAttribute("value");
      percent.textContent = "…";
    } else {
      bar.value = fraction;
      percent.textContent = fraction > 0 && fraction < 0.01 ? "<1%" : Math.floor(100*fraction) + "%";
    }
  }
  function updateOracle(session, progressOnly = false) {
    if (oracleSession !== session) return;
    const {rows, error, paused, summary, progress} = session;
    const current = progress ? String(progress.address) : session.current;
    const active = current != null && !paused && !error;
    const label = active && `A(${current})`;
    const count = oracleTargets.filter(x => rows.has(x)).length;
    const done = count === oracleTargets.length;
    showProgress("ampProgress", session.building && progress &&
      `${progress.index+1}/${progress.total} · ${label}`, progress?.fraction);
    showProgress("probeProgress", $("probe").open && probed !== null &&
      !rows.has(String(probed)) && label, progress?.fraction);
    if (oracleTargets.length) {
      const complete = count === 1 ? `A(${oracleTargets[0]})` : `${count} amplitudes`;
      showProgress("oracleProgress", done ? complete : label, done ? 1 : progress?.fraction);
    }
    // Progress ticks must not rebuild the results table or disturb selection.
    if (progressOnly) return;
    const stage = progress ? "Resolving amplitude…" :
      session.building ? "Preparing the circuit…" : "Preparing the Oracle…";
    if (!results && candidates) {
      let added = false;
      for (const [x] of candidates) {
        const z = rows.get(x);
        if (!z || partial.has(x)) continue;
        partial.set(x, {short:[z.short], full:[z.full], exact:[z.exact]});
        added = true;
      }
      if (added) renderRows();
    }
    if ($("probe").open && probed !== null) {
      if (rows.has(String(probed))) readNumber(probed);
      else if (error) showAnswer(null, error);
    }
    if (!oracleTargets.length) return;
    const ranked = done && oracleByProbability && count > 1;
    const {n, start} = session.circuit;
    $("oracleStatus").className = error ? "error" : "";
    $("oracleStatus").textContent = error || (paused && !done ? "Stopped · " : "") +
      count + " / " + oracleTargets.length + " addresses · " + (done ? "Oracle complete" : paused ? "Query to resume" : stage) +
      (ranked ? " · Highest probability first" : "");
    $("oracleMeta").textContent = `${n} qubits · input ${start}` +
      (summary?.estimated || summary?.normWarning ? " · " + estimateNotice(summary) :
        summary?.phase?.tableFree ? " · Phase polynomial · all rotations retained" : "");
    $("oracleStop").hidden = !session.busy;
    $("oracleOrder").hidden = !done || count < 2;
    $("oracleOrder").textContent = ranked ? "Use query order" : "Sort by probability";
    const exactRows = oracleTargets.some(x => rows.get(x)?.exact);
    $("oracleHeading").textContent = summary?.estimated ? "Est. amplitude" : exactRows ? "Amplitude · exact" : "Amplitude";
    $("oracleProbability").textContent = summary?.estimated ? "Est. probability" : "Probability";
    $("oracleProbability").setAttribute("aria-sort", ranked ? "descending" : "none");
    $("copyOracle").disabled = $("saveOracle").disabled = !count;
    const peak = Math.max(-Infinity,...oracleTargets.map(x=>rows.has(x) ? probabilityData(rows.get(x).full[3]).log : -Infinity))/2;
    $("oracleRows").innerHTML = oracleTableRows().map(([i, x]) => {
      const z = rows.get(x);
      let text = error ? "Interrupted" : paused ? "Stopped" : current === x ? "Evaluating…" : "Queued";
      if (z) {
        text = inlineBars(z.full[2],peak) + amplitudeMarkup(z.full[2]) + "<small>" + oracleMethod(z) + "</small>";
        if (z.exact) text += "<small>Exact · " + exactAmplitude(z.exact) + "</small>";
      }
      const probability = z ? probabilityData(z.full[3]).label : "—";
      return '<tr><td>' + i + '</td><td>' + x + '</td><td>' + text + '</td><td>' + probability + '</td></tr>';
    }).join("");
  }
  function stopOracle() {
    if (!oracleSession) return;
    oracleSession.stop();
    updateOracle(oracleSession);
  }
  $("oracleStop").onclick = () => oracleSession?.building ? stop() : stopOracle();
  $("oracleOrder").onclick = () => {
    oracleByProbability = !oracleByProbability;
    updateOracle(oracleSession);
  };
  $("oracleTargets").oninput = () => {
    oracleTargets = [];
    $("oracleBody").hidden = true;
    $("oracleStatus").textContent = "";
  };
  $("oracleForm").onsubmit = event => {
    event.preventDefault();
    const text = $("oracleTargets").value.trim();
    queryOracle(text ? text.split(/[,\s]+/) : []);
  };
  $("saveOracle").onclick = () => {
    const lines = oracleTableRows().map(([j,x]) => {
      const z = oracleSession.rows.get(x);
      const method = oracleMethod(z);
      return [j,x,method,z?.full[2],z?.full[3],...exportPins(z)].join("\t");
    });
    download("oracle.tsv", `Index\tAddress\tMethod\tAmplitude\tProbability\t` + pinColumns + "\n" + lines.join("\n") + "\n");
  };

  $("inspect").onclick = () => inspect();
  $("help").onclick = () => $("guide").showModal();
  $("basisHelp").onclick = () => {
    $("guide").showModal();
    $("basis-note").scrollIntoView({block: "center"});
  };
  for (const button of document.querySelectorAll("[data-close]")) {
    button.onclick = () => button.closest("dialog").close();
  }
  for (const modal of document.querySelectorAll("dialog")) {
    modal.addEventListener("click", event => {
      if (event.target !== modal) return;
      const r = modal.getBoundingClientRect();
      if (event.clientX < r.left || event.clientX > r.right || event.clientY < r.top || event.clientY > r.bottom) {
        modal.close();
      }
    });
  }

  function load(text, name, example = false) {
    filename = name;
    source.value = text.replace(/^\uFEFF/, "");
    initial = source.value;
    caret = 0;
    source.setSelectionRange(0, 0);
    source.scrollTo(0, 0);
    if (example) basis.value = "0";
    $("filename").textContent = filename;
    $("filename").title = filename;
    $("changed").hidden = true;
    document.title = filename + " · Arch · " + version;
    updateLines();
    build();
  }
  function example(i) {
    const [name, , text] = presets[i];
    const slug = name.toLowerCase().replace(/[^a-z\d]+/g, "-");
    load(text, slug + ".qasm", true);
  }
  const menu = $("presets"), examples = $("examples");
  function toggleMenu(open) {
    if (open) {
      [...menu.children].forEach((el, i) => el.setAttribute("aria-current", String(source.value === presets[i][2])));
    }
    menu.hidden = !open;
    examples.setAttribute("aria-expanded", String(open));
  }
  presets.forEach(([name, n], i) => {
    const button = document.createElement("button");
    button.innerHTML = `<span>${name}</span><small>${n} qubits</small>`;
    button.onclick = () => { toggleMenu(false); example(i); examples.focus(); };
    menu.append(button);
  });
  examples.onclick = () => toggleMenu(menu.hidden);
  document.addEventListener("pointerdown", event => {
    if (!event.target.closest(".example-wrap")) toggleMenu(false);
  });
  document.addEventListener("focusin", event => {
    if (!event.target.closest(".example-wrap")) toggleMenu(false);
  });
  async function readFile(entry) {
    if (!entry) return;
    const version = ++fileRequest;
    try {
      const bytes = await entry.arrayBuffer();
      const text = new TextDecoder("utf-8", {fatal: true}).decode(bytes);
      if (version === fileRequest) load(text, entry.name);
    } catch (error) {
      notify(`Unable to read ${entry.name}. ${error.message}`, true);
    }
  }
  $("open").onclick = () => file.click();
  file.onchange = () => { readFile(file.files[0]); file.value = ""; };
  document.addEventListener("dragover", event => {
    if (!event.dataTransfer.types.includes("Files")) return;
    event.preventDefault();
    $("drop").hidden = false;
  });
  document.addEventListener("dragleave", event => {
    if (!event.relatedTarget) $("drop").hidden = true;
  });
  document.addEventListener("drop", event => {
    $("drop").hidden = true;
    if (!event.dataTransfer.files.length) return;
    event.preventDefault();
    if (!document.querySelector("dialog[open]")) readFile(event.dataTransfer.files[0]);
  });

  // Resolve completed rows when the button is clicked. The oracle updates
  // the live table without producing a separate simulator "results" event.
  function amplitudeText(rows, name = "Address") {
    const headings = oracleSession?.summary?.estimated ?
      "Estimated amplitude\tEstimated probability" : "Amplitude\tProbability";
    return [name + "\tBasis state\t" + headings,
      ...rows.filter(Boolean).map(row => row.join("\t"))].join("\n");
  }
  function resultText() {
    if (current === "amps") {
      const rows = results?.full ?? (rankedCandidates ?? candidates).map(([x]) => partial.get(x)?.full[0]);
      return amplitudeText(rows, "Candidate address");
    }
    if (current === "positions") return compiled.positions;
    return parts.join(" ");
  }
  function download(name, text) {
    const blob = new Blob([text], {type: "text/plain;charset=utf-8"});
    const url = URL.createObjectURL(blob);
    const anchor = document.createElement("a");
    anchor.href = url;
    anchor.download = name;
    document.body.append(anchor);
    anchor.click();
    anchor.remove();
    setTimeout(() => URL.revokeObjectURL(url), 10000);
  }
  $("saveSource").onclick = () => download(filename, source.value);
  $("save").onclick = () => download(fileNames[current], resultText() + "\n");
  $("copy").onclick = () => copyText(resultText());
  $("copyOracle").onclick = () => copyText(amplitudeText(
    oracleTableRows().map(([, x]) => oracleSession.rows.get(x)?.full)));
  async function copyText(text) {
    try {
      await navigator.clipboard.writeText(text);
    } catch {
      const hidden = document.createElement("textarea");
      hidden.value = text;
      hidden.style.cssText = "position:fixed;top:0;left:-100vw;opacity:0;";
      ($("oracleDialog").open ? $("oracleDialog") : document.body).append(hidden);
      hidden.select();
      let success = false;
      try { success = document.execCommand("copy"); } finally { hidden.remove(); }
      if (!success) { notify("Clipboard unavailable. Use the download button to save the result.", true); return; }
    }
    notify("Copied to clipboard");
  }

  const split = $("split");
  function resizeTo(percent) {
    const limit = Math.max(24, Math.min(56, percent));
    $("workspace").style.setProperty("--editor-width", limit + "%");
    split.setAttribute("aria-valuenow", String(Math.round(limit)));
  }
  split.onpointerdown = e => {
    split.setPointerCapture(e.pointerId);
    document.body.classList.add("resizing");
  };
  split.onpointermove = e => {
    if (!split.hasPointerCapture(e.pointerId)) return;
    const start = $("editor").getBoundingClientRect().left;
    const width = $("results").getBoundingClientRect().right - start;
    resizeTo(100 * (e.clientX - start - split.clientWidth / 2) / width);
  };
  split.onlostpointercapture = () => document.body.classList.remove("resizing");
  split.ondblclick = () => resizeTo(32);
  split.onkeydown = event => {
    if (!["ArrowLeft", "ArrowRight"].includes(event.key)) return;
    event.preventDefault();
    resizeTo(Number(split.getAttribute("aria-valuenow")) + (event.key === "ArrowRight" ? 2 : -2));
  };
  document.onkeydown = event => {
    if (document.querySelector("dialog[open]") || event.defaultPrevented) return;
    if (event.key === "Escape") {
      if (!menu.hidden) { toggleMenu(false); examples.focus(); }
      else if (running) stop();
      return;
    }
    if (event.key === "?" && !event.target.matches("textarea,input")) $("guide").showModal();
    if (!event.ctrlKey && !event.metaKey) return;
    const key = event.key.toLowerCase();
    if (!["s", "o", "enter"].includes(key)) return;
    event.preventDefault();
    if (key === "s") $(event.shiftKey ? "saveSource" : "save").click();
    else if (key === "o") file.click();
    else if (!running) build();
  };
  example(0);
})();
