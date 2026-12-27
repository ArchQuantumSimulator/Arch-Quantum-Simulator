// Coherent amplitude oracle and phase-sensitive readout. The inputs are
// the logical gates, input word and requested addresses. No score, peak
// search, Walsh expression or previously computed amplitude is needed.
function createAmplitudeOracle(engine, source, addresses, start) {
  "use strict";
  const [n, gates] = engine._parse(source);
  const bit = j => 1n << BigInt(j);
  function word(value) {
    if (typeof value === "string" && value.trim()) value = engine.parseBasis(value);
    if (Number.isSafeInteger(value)) value = BigInt(value);
    if (typeof value !== "bigint" || value < 0n || value >= bit(n)) {
      throw new RangeError("Expected an unsigned " + n + "-bit address");
    }
    return value;
  }
  start = word(start ?? 0n);
  const targets = Object.freeze(Array.from(addresses, word));
  if (!targets.length || targets.length > 16) throw new RangeError("Choose 1 to 16 addresses");
  const r = Math.ceil(Math.log2(targets.length)), slots = 2 ** r;
  const bits = r + 2, labels = targets.map(String);
  const q = j => "q[" + j + "]", aux = j => "work[" + j + "]";
  const flag = "result[0]", axis = "result[1]";
  const index = Array.from({length: r}, (_, j) => "result[" + (j+2) + "]");
  const controlledWork = gates.some(([op]) => ["ccx","ccz","cswap","cp","cu1","crz"].includes(op));
  const work = Math.max(0, r-1, Number(controlledWork));
  const basisBits = x => {
    const wires = [];
    for (let j = 0; x; x >>= 1n, ++j) if (x & 1n) wires.push(q(j));
    return wires;
  };

  // XOR a table entry into the data, with an optional branch control.
  // Unused slots select zero. Each prefix AND is reversed before reuse.
  function lookup(out, select, enable) {
    for (let j = 0; j < targets.length; ++j) {
      if (!targets[j]) continue;
      const negate = select.filter((_, k) => !(j & (1 << k))).map(a => "x " + a + ";");
      const controls = enable ? [enable, ...select] : [...select];
      const ladder = [];
      for (let i = 0; controls.length > 2; ++i) {
        const [a, b] = controls.splice(0, 2);
        ladder.push("ccx " + a + ", " + b + ", " + aux(i) + ";");
        controls.unshift(aux(i));
      }
      out.push(...negate, ...ladder);
      for (const t of basisBits(targets[j])) {
        out.push(["x ","cx ","ccx "][controls.length] + [...controls, t].join(", ") + ";");
      }
      out.push(...ladder.reverse(), ...negate.reverse());
    }
  }

  // Controlled U must include U's global phase. For example, a controlled
  // RZ cannot be replaced by CP, and controlled SX = H CP(pi/2) H.
  function controlled(out, [op, wires, angle]) {
    const [a,b,c] = wires.map(q), w = aux(0);
    const emit = (name, ...args) => out.push(name + " " + args.join(", ") + ";");
    const phase = {s:"pi/2", sdg:"-pi/2", t:"pi/4", tdg:"-pi/4"};
    const turn = (name, theta, ...args) => emit(name + "(" + theta + ")", ...args);
    switch (op) {
      case "id": case "barrier": break;
      case "x": case "y": case "z": emit("c" + op, flag, a); break;
      case "s": case "sdg": case "t": case "tdg":
      case "p": case "u1": turn("cp", angle ?? phase[op], flag, a); break;
      case "sx": case "sxdg":
        emit("h", a); turn("cp", op === "sx" ? "pi/2" : "-pi/2", flag, a); emit("h", a);
        break;
      case "h":
        // Ry(pi/4) Z Ry(-pi/4) = H. The two scalar phases cancel.
        emit("sdg", a); emit("h", a); emit("tdg", a); emit("h", a); emit("s", a);
        emit("cz", flag, a);
        emit("sdg", a); emit("h", a); emit("t", a); emit("h", a); emit("s", a);
        break;
      case "rz": turn("crz", angle, flag, a); break;
      case "rx": case "ry":
        if (op === "ry") emit("sdg", a);
        emit("h", a); turn("crz", angle, flag, a); emit("h", a);
        if (op === "ry") emit("s", a);
        break;
      case "cx": case "cy": case "cz":
        if (op === "cy") emit("sdg", b);
        if (op === "cz") emit("h", b);
        emit("ccx", flag, a, b);
        if (op === "cz") emit("h", b);
        if (op === "cy") emit("s", b);
        break;
      case "swap": emit("cswap", flag, a, b); break;
      case "rzz":
        emit("cx", a, b); turn("crz", angle, flag, b); emit("cx", a, b);
        break;
      case "cp": case "cu1": case "crz":
        emit("ccx", flag, a, w);
        turn(op === "crz" ? "crz" : "cp", angle, w, b);
        emit("ccx", flag, a, w);
        break;
      case "ccx": case "ccz": case "cswap":
        emit("ccx", flag, a, w);
        if (op === "ccz") emit("h", c);
        emit(op === "cswap" ? "cswap" : "ccx", w, b, c);
        if (op === "ccz") emit("h", c);
        emit("ccx", flag, a, w);
        break;
      default: throw new Error("Missing controlled gate for " + op);
    }
  }

  function header(scratch) {
    const out = ["OPENQASM 3.0;", 'include "stdgates.inc";', "",
      "// Arch amplitude oracle. Input " + start + ". Index j selects targets[j].",
      "// targets = [" + labels.join(", ") + "]", "qubit[" + n + "] q;"];
    if (scratch) out.push("qubit[" + scratch + "] work;");
    return out;
  }

  // Reusable unitary. Projecting q onto zero yields diag(<y_j|U|s>).
  // Index is an input register, so leave it unprepared and unmeasured.
  function blockQasm() {
    const out = header(Math.max(0, r-2));
    if (r) out.push("qubit[" + r + "] idx;");
    if (r) out.push("// Supply the index j in idx. Initialize q and any workspace to zero.");
    out.push(r ? "// The amplitude at q = 0 is A(targets[j]) for input index j." :
      "// Run from zero. The amplitude at q = 0 is A(" + start + " -> " + targets[0] + ").");
    for (const t of basisBits(start)) out.push("x " + t + ";");
    for (const gate of gates) out.push(...engine.qasmGate(gate));
    lookup(out, index.map((_, i) => "idx[" + i + "]"));
    return out.join("\n") + "\n";
  }

  // One experiment reports both quadratures for every j. Only result
  // is measured. The n data wires are traced out, not postselected.
  function qasm() {
    const out = header(work);
    out.push("qubit[" + bits + "] result;", "bit[" + bits + "] c;",
      "// Run from zero. Read c as [index][axis][sign], sign on the right.",
      "// Suffixes 00, 01, 10, 11 give real+, real-, imag+, imag-.",
      "h result;", "", "// Reference arm |0>|y_j>");
    out.push("x " + flag + ";");
    lookup(out, index, flag);
    out.push("x " + flag + ";", "", "// Signal arm |1> U|s>");
    for (const t of basisBits(start)) out.push("cx " + flag + ", " + t + ";");
    for (const gate of gates) controlled(out, gate);
    out.push("", "// Axis 1 multiplies the signal arm by -i.",
      "cp(-pi/2) " + axis + ", " + flag + ";", "h " + flag + ";", "c = measure result;");
    return out.join("\n") + "\n";
  }

  const key = i => i.toString(2).padStart(bits, "0");
  const keys = Array.from({length: 4*slots}, (_, i) => key(i));
  function expression(j) {
    if (!Number.isInteger(j) || j < 0 || j >= targets.length) throw new RangeError("Invalid oracle index");
    const [a,b,c,d] = keys.slice(4*j, 4*j+4);
    return "A(" + labels[j] + ") = " + (2*slots) + " × [(P(" + a + ") − P(" + b +
      ")) + i(P(" + c + ") − P(" + d + "))]";
  }

  // The same decoder handles hardware counts or exact-simulator probabilities.
  // Each axis is conditioned separately for finite shots. Empty bins do
  // not constitute evidence of a zero amplitude.
  function decode(input) {
    if (!input || typeof input !== "object" || ("counts" in input) === ("probabilities" in input)) {
      throw new Error("Supply either counts or probabilities.");
    }
    if (input.targets !== undefined && (!Array.isArray(input.targets) ||
        input.targets.length !== targets.length || input.targets.some((x,i) => word(x) !== targets[i]))) {
      throw new Error("The readout address order does not match this oracle.");
    }
    const shots = "counts" in input;
    const data = shots ? input.counts : input.probabilities;
    if (!data || typeof data !== "object" || Array.isArray(data)) throw new Error("Expected a bitstring map.");
    const bins = new Float64Array(keys.length);
    for (const [s, value] of Object.entries(data)) {
      if (s.length !== bits || /[^01]/.test(s)) throw new Error("Expected " + bits + "-bit readout keys.");
      if (!Number.isFinite(value) || value < 0 || (shots ? !Number.isSafeInteger(value) : value > 1)) {
        throw new Error("Invalid " + (shots ? "count" : "probability") + " at " + s);
      }
      bins[parseInt(s, 2)] = value;
    }
    const total = bins.reduce((a,b) => a+b, 0);
    if (shots && (!Number.isSafeInteger(total) || !total)) throw new Error("Expected a positive shot count.");
    if (!shots && Math.abs(total - 1) > 1e-8) throw new Error("Probabilities must sum to one.");
    function component(i) {
      const sum = bins[i] + bins[i+1];
      if (shots && !sum) throw new Error("No shots for readout pair " + key(i) + " / " + key(i+1));
      if (!shots && Math.abs(sum * 2*slots - 1) > 1e-7) throw new Error("Incorrect axis weight at " + key(i));
      return (bins[i] - bins[i+1]) * (shots ? 1/sum : 2*slots);
    }
    const rows = targets.map((address, j) => {
      const real = component(4*j), imag = component(4*j+2);
      if (!shots && Math.hypot(real, imag) > 1+1e-7) throw new Error("Invalid amplitude at index " + j);
      return {address, real, imag};
    });
    return {kind: shots ? "shots" : "numeric", shots: shots ? total : undefined, rows};
  }

  return Object.freeze({n, start, targets, slots, bits, qubits: n + work + bits,
    blockQasm, qasm, expression, decode,
    run: options => archOracleReadout(engine, qasm(), n, work, keys, targets, decode, options)});
}

if (typeof module !== "undefined" && module.exports) module.exports = createAmplitudeOracle;

// Independent, bounded execution of the actual readout gates, including
// both arms and the measurement marginal. This backend never calls the
// Walsh reader. It stores only populated basis states. Exact mode uses
// Z[ζ], ζ = exp(iπ/8), ζ^8 = -1, with one shared 2^(-h/2) factor.
function archOracleReadout(engine, source, n, work, keys, targets, decode, options = {}) {
  const maxStates = options.maxStates ?? 65536, maxSteps = options.maxSteps ?? 4000000;
  const [, gates] = engine._parse(source);
  const bit = j => 1n << BigInt(j);
  const turns = {s:4, sdg:-4, t:2, tdg:-2, z:8, cz:8};
  let exact = true;
  const program = gates.map(([op, qs, angle]) => {
    const mask = qs.map(bit), t = mask.pop(), controls = mask.reduce((a,b) => a|b, 0n);
    let phase = turns[op] ?? 0;
    if (angle !== null) {
      const info = {};
      engine._rotation(angle, info);
      const scale = op === "cp" ? 2 : 1;
      if (info.turns !== undefined) phase = info.turns * scale;
      else if (Number(angle) === 0) phase = 0;
      else {
        exact = false;
        const [a, b] = angle.replace(/\s/g, "").split("pi");
        const mult = a.replace(/\*$/, "");
        const theta = b === undefined ? Number(a) :
          Number(["", "+", "-"].includes(mult) ? mult + "1" : mult) * Math.PI / Number(b.slice(1) || 1);
        phase = theta * scale * 4 / Math.PI;
        if (!Number.isFinite(phase)) throw new Error("Non-finite oracle rotation.");
      }
    }
    return {op, t, controls, phase, swap: mask[1], first: mask[0]};
  });

  function zero() { return Array(8).fill(0n); }
  function turn(v, k) {
    const out = zero();
    for (let i = 0; i < 8; ++i) out[(i+k)&7] = (i+k)&8 ? -v[i] : v[i];
    return out;
  }
  function add(a, b, sign = 1n) {
    const out = zero();
    for (let i = 0; i < 8; ++i) out[i] = a[i] + sign*b[i];
    return out;
  }
  function norm(a) {
    const out = zero();
    for (let i = 0; i < 8; ++i) if (a[i]) {
      for (let j = 0; j < 8; ++j) if (a[j]) {
        out[(i-j)&7] += (i < j ? -1n : 1n)*a[i]*a[j];
      }
    }
    return out;
  }
  function rotate(v, k) {
    if (!k) return v;
    if (exact) return turn(v, k);
    const theta = k * Math.PI / 8;
    const c = Math.cos(theta), s = Math.sin(theta);
    return [v[0]*c - v[1]*s, v[0]*s + v[1]*c];
  }
  const unit = zero();
  unit[0] = 1n;
  let state = new Map([[0n, exact ? unit : [1,0]]]), h = 0, steps = 0;
  for (const {op, t, controls, phase, swap, first} of program) {
    steps += state.size;
    if (steps > maxSteps || (op === "h" && 2*state.size > maxStates)) {
      return {kind: "limit", states: state.size, steps, rows: []};
    }
    if (op === "h") ++h;
    const next = new Map();
    for (let [x, v] of state) {
      const one = Boolean(x & t);
      if (op === "h") {
        // Accumulate both inputs before dropping a zero output.
        if (one && state.has(x ^ t)) continue;
        const lo = state.get(x & ~t), hi = state.get(x | t);
        for (const sign of [1,-1]) {
          const y = sign > 0 ? x & ~t : x | t;
          if (exact) {
            const a = add(lo ?? zero(), hi ?? zero(), BigInt(sign));
            if (a.some(Boolean)) next.set(y, a);
          } else {
            const re = ((lo?.[0] ?? 0) + sign*(hi?.[0] ?? 0))*Math.SQRT1_2;
            const im = ((lo?.[1] ?? 0) + sign*(hi?.[1] ?? 0))*Math.SQRT1_2;
            if (re || im) next.set(y, [re,im]);
          }
        }
        continue;
      }
      if (op === "cswap") {
        if ((x & first) && Boolean(x & swap) !== one) x ^= t | swap;
      } else if ((x & controls) === controls) {
        switch (op) {
          case "cy": v = rotate(v, one ? -4 : 4); x ^= t; break;
          case "x": case "cx": case "ccx": x ^= t; break;
          case "crz": v = rotate(v, one ? phase : -phase); break;
          case "cp": case "cz": case "t": case "tdg": case "s": case "sdg":
            if (one) v = rotate(v, phase);
            break;
          default: throw new Error("Unknown oracle instruction " + op);
        }
      }
      next.set(x, v);
    }
    state = next;
  }

  // Marginalise the data register, checking that the scratch was cleaned.
  const scratch = (bit(work)-1n) << BigInt(n);
  const bins = keys.map(() => exact ? zero() : 0);
  for (const [x,v] of state) {
    if (x & scratch) throw new Error("Oracle left nonzero scratch bits.");
    const i = Number(x >> BigInt(n+work));
    bins[i] = exact ? add(bins[i], norm(v)) : bins[i] + v[0]*v[0] + v[1]*v[1];
  }
  if (!exact) {
    const probabilities = Object.fromEntries(keys.map((s,i) => [s, bins[i]]));
    return {...decode({probabilities}), probabilities};
  }

  function simplify(a, power) {
    if (!a.some(Boolean)) return {a, power:0};
    while (power > 0 && a.every(x => !(x & 1n))) {
      a = a.map(x => x >> 1n);
      power--;
    }
    return {a, power};
  }
  function component(a, power) {
    // Scale large integers before conversion. Pair opposite real parts
    // first so exactly vanishing quadratures display as zero.
    const value = x => {
      const shift = Math.max(0, power - 1000);
      return Number(x >> BigInt(shift)) * 2 ** (shift - power);
    };
    return value(a[0]) + value(a[1]-a[7])*Math.cos(Math.PI/8)
      + value(a[2]-a[6])*Math.SQRT1_2 + value(a[3]-a[5])*Math.sin(Math.PI/8);
  }
  function display({a,power}) {
    let s = "";
    for (let i = 0; i < 8; ++i) {
      if (!a[i]) continue;
      const mag = a[i] < 0n ? -a[i] : a[i];
      s += a[i] < 0n ? (s ? " − " : "−") : s ? " + " : "";
      s += (i && mag === 1n ? "" : String(mag)) + ["","ζ","ζ²","ζ³","i","ζ⁵","ζ⁶","ζ⁷"][i];
    }
    return power ? "(" + s + ") / 2^" + power : s || "0";
  }
  // P(j,b,0)+P(j,b,1) = 1/(2*slots) exactly. Cancel that common
  // denominator before converting any differences to binary64.
  const shift = Math.log2(keys.length / 2);
  for (let i = 0; i < bins.length; i += 2) {
    const sum = add(bins[i], bins[i+1]);
    if (sum[0] !== bit(h-shift) || sum.slice(1).some(Boolean)) throw new Error("Oracle normalization failed.");
  }
  const rows = targets.map((address,j) => {
    const i = 4*j;
    const x = add(bins[i], bins[i+1], -1n), y = add(bins[i+2], bins[i+3], -1n);
    const {a, power} = simplify(add(x, turn(y,4)), h-shift);
    const p = simplify(norm(a), 2*power);
    return {address, real: component(a, power), imag: component(turn(a,-4), power),
      score: component(p.a,p.power), exactAmplitude: display({a,power}), exactProbability: display(p)};
  });
  const probabilities = Object.fromEntries(keys.map((s,i) => [s, component(bins[i],h)]));
  return {kind: "exact", rows, probabilities};
}
