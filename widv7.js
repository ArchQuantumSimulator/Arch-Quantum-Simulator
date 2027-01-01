/*
 * Arch · Wid V7, signed Walsh polynomial simulator
 * Browser-native port of widv7.py. No DOM or I/O in this file.
 *
 * A mask is a BigInt. Bit 0 is the sign; bits 1..n are physical z signs;
 * the remaining bits are hidden u signs. Indices and lengths are Numbers.
 * Keep the factory self-contained so the very same code runs in a local
 * worker on file://, in a browser console and in the differential tests.
 */
function createWidV7(kernelFactory) {
  "use strict";
  const makeKernel = kernelFactory ?? (typeof archKernel === "function" ? archKernel :
    (typeof require === "function" ? (() => { try { return require("./kernel.js"); } catch { return null; } })() : null));
  let sharedSpinorWasm = null;
  function getSpinorWasm(minBytes) {
    if (!makeKernel) return null;
    if (!sharedSpinorWasm) {
      const exp = makeKernel();
      if (!exp || typeof exp.wy_flush_panel !== "function") return null;
      sharedSpinorWasm = exp;
    }
    const curBytes = sharedSpinorWasm.memory.buffer.byteLength;
    if (curBytes < minBytes) {
      if (minBytes > 4294901760) return null;
      const extraPages = Math.ceil((minBytes - curBytes) / 65536);
      try {
        sharedSpinorWasm.memory.grow(extraPages);
      } catch {
        return null;
      }
    }
    return sharedSpinorWasm;
  }

  const bit = j => 1n << BigInt(j);
  const bitLength = x => x === 0n ? 0 : (x < 0n ? -x : x).toString(2).length;
  const indexOfBit = b => bitLength(b) - 1;
  const mod = (x, m) => ((x % m) + m) % m;
  const compare = (x, y) => x < y ? -1 : x > y ? 1 : 0;
  const absInt = x => x < 0n ? -x : x;

  function* _bits(mask) {
    while (mask) {
      const b = mask & -mask;
      yield b;
      mask ^= b;
    }
  }

  // Word-parallel POPCNT (SWAR) for one 32-bit chunk. BigInt masks are
  // evaluated lazily one machine word at a time: AND the mask with a
  // history word, then popcount. No 2^k branch-sign table is built.
  function pop32(x) {
    x -= (x >>> 1) & 0x55555555;
    x = (x & 0x33333333) + ((x >>> 2) & 0x33333333);
    return (((x + (x >>> 4)) & 0x0f0f0f0f) * 0x01010101) >>> 24;
  }

  function bitCount(mask) {
    let count = 0;
    for (; mask > 0n; mask >>= 32n) count += pop32(Number(mask & 0xffffffffn));
    return count;
  }

  function parity(mask) {
    let p = 0;
    for (; mask > 0n; mask >>= 32n) p ^= pop32(Number(mask & 0xffffffffn)) & 1;
    return p;
  }

  // Bit 0 is the constant minus sign. The next n bits encode output
  // signs, z[j] = (-1)^x[j]. Retain every hidden sign above them.
  function specializeSigns(n, x) {
    const assignment = (x << 1n) | 1n;
    const visible = bit(n + 1) - 1n;
    return m => (m & ~visible) | BigInt(parity(m & assignment));
  }

  function repr(s) {
    const quote = s.includes("'") && !s.includes('"') ? '"' : "'";
    const escaped = s.replace(/['"\\\p{C}\p{Z}]/gu, ch => {
      if (ch === quote || ch === "\\") return "\\" + ch;
      if (ch === "\n") return "\\n";
      if (ch === "\r") return "\\r";
      if (ch === "\t") return "\\t";
      if (ch === " " || ch === "'" || ch === '"') return ch;
      const code = ch.codePointAt(0);
      const width = code <= 255 ? 2 : code <= 65535 ? 4 : 8;
      return (width === 2 ? "\\x" : width === 4 ? "\\u" : "\\U") +
        code.toString(16).padStart(width, "0");
    });
    return quote + escaped + quote;
  }

  class OutputPolynomial {
    constructor(n, hidden, power, factors) {
      this.n = n;
      this.hidden = hidden;
      this.power = power;
      for (const factor of factors) {
        for (const term of factor) Object.freeze(term);
        Object.freeze(factor);
      }
      this.factors = Object.freeze(factors);
      Object.freeze(this);
    }

    first16() { return this.factors.slice(0, 16); }
    basis_amplitudes(k = 16) { return top16_direct(this, k); }

    format_factor(factor) {
      return "(" + factor.map(([coefficient, mask]) => {
        const parts = coefficient === "1" ? [] : [coefficient];
        for (const sign of _bits(mask >> 1n)) {
          const j = indexOfBit(sign);
          parts.push(j < this.n ? `z[${j}]` : `u[${j - this.n}]`);
        }
        return (mask & 1n ? "-" : "+") + (parts.join("*") || "1");
      }).join("").replace(/^\++/, "") + ")";
    }

    *parts(address = null) {
      const x = address === null ? null : checkedAddress(this.n, address);
      const specialize = x === null ? null : specializeSigns(this.n, x);
      let head = `A(${x ?? "z"}) = 2^(-${this.power}/2)`;
      if (this.hidden) head += ` sum_{u in {-1,+1}^${this.hidden}}`;
      yield head;
      for (const factor of this.factors) {
        yield this.format_factor(specialize ? factor.map(([c, m]) => [c, specialize(m)]) : factor);
      }
    }

    toString() { return Array.from(this.parts()).join(" "); }
  }

  class LayeredRing {
    constructor(depth, swaps, poly) {
      this.depth = depth;
      this.swaps = swaps;
      this.poly = poly;
      Object.freeze(this);
    }

    read() { return this.poly; }
    first16() { return this.poly.first16(); }
    basis_amplitudes(k = 16) { return this.poly.basis_amplitudes(k); }
  }

  const _SINGLE = new Set("id h x y z s sdg t tdg sx sxdg rx ry rz p u1".split(" "));
  const _PAIR = new Set("cx cy cz swap cp cu1 crz rzz".split(" "));
  const _TRIPLE = new Set(["ccx", "ccz", "cswap"]);
  const _GATES = new Set([..._SINGLE, ..._PAIR, ..._TRIPLE]);
  const _ANGLES = new Set("rx ry rz p u1 cp cu1 crz rzz".split(" "));
  const _PHASES = {s: "pi/2", sdg: "-pi/2", t: "pi/4", tdg: "-pi/4"};
  const adjoint = {s: "sdg", sdg: "s", t: "tdg", tdg: "t", sx: "sxdg", sxdg: "sx"};

  function inverseAngle(angle) {
    return angle.startsWith("-") ? angle.slice(1) : "-" + angle.replace(/^\+/, "");
  }

  // Python accepts Unicode decimal digits in register declarations and angles.
  function decimalDigits(s) {
    return s.replace(/\p{Nd}/gu, ch => {
      const cp = ch.codePointAt(0);
      if (cp < 128) return ch;
      let base = cp;
      while (/\p{Nd}/u.test(String.fromCodePoint(base - 1))) --base;
      return String((cp - base) % 10);
    });
  }

  function _parse(source) {
    source = source.replace(/^\uFEFF+/, "").replace(/\/\/[^\n]*|\/\*.*?\*\//gs, " ").trim();
    if (!source.endsWith(";")) throw new Error("Expected a final semicolon");
    const quantum = new Map(), classical = new Map(), gates = [];
    let n = 0, measured = false;

    function resolve(arg, registers) {
      const match = /^([\p{L}\p{N}_]+)(?:\s*\[\s*(\p{Nd}+)\s*\])?$/u.exec(arg.trim());
      if (!match || !registers.has(match[1])) throw new Error(`Unknown operand ${repr(arg)}`);
      const reg = registers.get(match[1]);
      if (match[2] === undefined) return reg;
      const index = Number(decimalDigits(match[2]));
      if (index >= reg.length) throw new Error(`Index out of bounds in ${repr(arg)}`);
      return {offset: reg.offset + index, length: 1};
    }

    for (const raw of source.split(";")) {
      const line = raw.trim();
      if (!line || /^(?:OPENQASM\s+[23](?:\.0)?|include\s+"(?:qelib1|stdgates)\.inc")$/.test(line)) continue;
      const decl2 = /^([qc]reg)\s+([\p{L}\p{N}_]+)\s*\[\s*(\p{Nd}+)\s*\]$/u.exec(line);
      const decl3 = /^(qubit|bit)\s*(?:\[\s*(\p{Nd}+)\s*\])?\s+([\p{L}\p{N}_]+)$/u.exec(line);
      if (decl2 || decl3) {
        const [, kind, name, width] = decl2 || [line, decl3[1], decl3[3], decl3[2]];
        const size = Number(decimalDigits(width || "1"));
        if (!size || quantum.has(name) || classical.has(name)) {
          throw new Error(`Invalid declaration ${repr(line)}`);
        }
        if (kind === "qreg" || kind === "qubit") {
          quantum.set(name, {offset: n, length: size});
          n += size;
        } else {
          classical.set(name, {offset: 0, length: size});
        }
        continue;
      }
      if (/^barrier(?![\p{L}\p{N}_])/u.test(line)) {
        if (line.slice(7).trim()) {
          for (const arg of line.slice(7).split(",")) resolve(arg, quantum);
        }
        gates.push(["barrier", [], null]);
        continue;
      }
      const readout = /^measure\s+(.+?)\s*->\s*(.+)$/s.exec(line);
      const assignment = /^(?:(.+?)\s*=\s*)?measure\s+(.+)$/s.exec(line);
      if (readout || assignment) {
        const [src, dst] = readout ? readout.slice(1) : [assignment[2], assignment[1]];
        const wires = resolve(src, quantum);
        if (dst && wires.length !== resolve(dst, classical).length) {
          throw new Error("Measurement size mismatch");
        }
        measured = true;
        continue;
      }
      if (measured) throw new Error("Only terminal measurements are supported");
      const gate = /^([\p{L}\p{N}_]+)\s*(?:\((.*)\))?\s+(.+)$/su.exec(line);
      if (!gate || !_GATES.has(gate[1].toLowerCase())) {
        throw new Error(`Unsupported instruction ${repr(line)}`);
      }
      const name = gate[1].toLowerCase(), args = gate[3];
      let angle = gate[2] ?? null;
      if ((angle !== null) !== _ANGLES.has(name)) {
        throw new Error(`Missing or unexpected angle for ${name}`);
      }
      if (angle !== null) {
        angle = angle.trim().replaceAll("π", "pi");
        if (!/^[+-]?(?:(?:\p{Nd}+(?:\.\p{Nd}*)?|\.\p{Nd}+)(?:[eE][+-]?\p{Nd}+)?|(?:\p{Nd}+(?:\.\p{Nd}+)?\s*\*\s*)?pi(?:\s*\/\s*0*[1-9]\p{Nd}*)?)$/u.test(angle)) {
          throw new Error(`Use radians or a multiple of pi, got ${repr(angle)}`);
        }
      }
      const regs = args.split(",").map(arg => resolve(arg, quantum));
      const arity = _TRIPLE.has(name) ? 3 : _PAIR.has(name) ? 2 : 1;
      const count = regs.reduce((best, r) => Math.max(best, r.length), 0);
      if (regs.length !== arity || regs.some(r => r.length !== 1 && r.length !== count)) {
        throw new Error(`Incompatible operands in ${repr(line)}`);
      }
      for (let i = 0; i < count; ++i) {
        const wires = regs.map(r => r.offset + (r.length === 1 ? 0 : i));
        if (new Set(wires).size !== arity) throw new Error(`Repeated wire in ${repr(line)}`);
        gates.push([name, wires, angle]);
      }
    }
    if (!n) throw new Error("Expected at least one qubit");
    return [n, gates];
  }

  // A pair may commute past unrelated wires, including other elements
  // of a register broadcast. Every operand must see the same predecessor.
  // Match angle literals before rounding or decomposing any gate.
  function cancelInverses(n, gates) {
    const stacks = Array.from({length: n}, () => []);
    const removed = new Set();
    const symmetric = new Set(["cz", "ccz", "swap", "rzz", "cp", "cu1"]);
    for (const [i, [op, wires, angle]] of gates.entries()) {
      if (op === "barrier" || op === "id") continue;
      const j = stacks[wires[0]].at(-1);
      if (j !== undefined && gates[j][0] === (adjoint[op] ?? op) &&
          wires.every((q, k) => stacks[q].at(-1) === j && (symmetric.has(op) || gates[j][1][k] === q)) &&
          (angle === null || inverseAngle(angle.replace(/\s/g, "")) ===
            gates[j][2].replace(/\s/g, "").replace(/^\+/, ""))) {
        for (const q of wires) stacks[q].pop();
        removed.add(j);
        removed.add(i);
      } else {
        for (const q of wires) stacks[q].push(i);
      }
    }
    return removed.size ? gates.filter((_, i) => !removed.has(i)) : gates;
  }

  function* _decompose(gates) {
    for (const [name, wires, angle] of gates) {
      if (!_TRIPLE.has(name)) {
        yield [name, wires, angle];
        continue;
      }
      const [a, b, c] = wires;
      if (name === "cswap") yield ["cx", [c, b], null];
      if (name !== "ccz") yield ["h", [c], null];
      for (const [op, sites] of [
        ["cx", [b, c]], ["tdg", [c]], ["cx", [a, c]], ["t", [c]],
        ["cx", [b, c]], ["tdg", [c]], ["cx", [a, c]], ["t", [b]],
        ["t", [c]], ["cx", [a, b]], ["t", [a]], ["tdg", [b]],
        ["cx", [a, b]],
      ]) yield [op, sites, null];
      if (name !== "ccz") yield ["h", [c], null];
      if (name === "cswap") yield ["cx", [c, b], null];
    }
  }

  // A matching per clock tick. Odd rings need a third matching for
  // the closing edge. On a two-site ring there is just one edge.
  function edgeSlot(n, a, b) {
    if (Math.abs(a - b) === 1) return Math.min(a, b) % 2;
    return n % 2 ? 2 : 1;
  }

  // Wid V7 restores the placement after each operation. Its layer order
  // determines the numbering of hidden signs in the archived reader.
  // For that order alone, keep the clock but omit the round-trip swaps
  // and record each operation on its logical wires.
  function _layers(n, gates, {logicalOnly = false, annotate = false} = {}) {
    const ready = Array(n).fill(0);
    const period = 2 + n % 2;
    const schedule = [];
    let swaps = 0;
    const depth = () => ready.reduce((best, x) => Math.max(x, best), 0);

    function place(name, sites, angle = null, logical = null) {
      let layer = ready[sites[0]];
      if (sites.length === 2) {
        const [a, b] = sites;
        layer = Math.max(ready[a], ready[b]);
        layer += mod(edgeSlot(n, a, b) - layer, period);
      }
      for (const q of sites) ready[q] = layer + 1;
      if (logicalOnly && !logical) return;
      const gate = [layer, name, logicalOnly ? logical : sites, angle];
      if (annotate) gate.push(logical);
      schedule.push(gate);
    }

    for (const [name, sites, angle] of _decompose(gates)) {
      if (name === "barrier") {
        ready.fill(depth());
      } else if (sites.length === 1) {
        place(name, sites, angle, sites);
      } else {
        let [a, b] = sites;
        const distance = mod(b - a, n);
        const step = distance <= n - distance ? 1 : -1;
        const trip = [];
        while (mod(a + step, n) !== b) {
          const edge = [a, mod(a + step, n)];
          trip.push(edge);
          place("swap", edge);
          a = edge[1];
        }
        place(name, [a, b], angle, sites);
        for (let j = trip.length - 1; j >= 0; --j) place("swap", trip[j]);
        swaps += 2 * trip.length;
      }
    }
    schedule.sort((a, b) => a[0] - b[0]);
    return [depth(), swaps, schedule];
  }

  // Route all ready pairs together. The fifth field is the logical
  // operand list, or null for an inserted swap. A source SWAP is a real
  // operation on two logical wires and never changes this placement.
  function routeRing(n, gates, maxDepth, maxSwaps) {
    const period = 2 + n % 2;
    const at = Array.from({length: n}, (_, i) => i), site = at.slice();
    const priority = Array(n).fill(Infinity), schedule = [];
    let depth = 0, swaps = 0;

    function exchange(a, b) {
      schedule.push([depth, "swap", [a, b], null, null]);
      const x = at[a], y = at[b];
      site[x] = b; site[y] = a;
      at[a] = y; at[b] = x;
      ++swaps;
    }

    // Choose signed distances home with zero total displacement. Each
    // exchange of inverted destinations reduces the sum of squares.
    // With no inversion, the distances are nondecreasing around the
    // ring, hence identical and all zero.
    function restore() {
      const travel = at.map((q, i) => mod(q - i, n));
      const laps = travel.reduce((a, b) => a + b, 0) / n;
      if (!laps) return true;
      const order = Array.from(travel.keys()).sort((a, b) => travel[b] - travel[a]);
      for (let i = 0; i < laps; ++i) travel[order[i]] -= n;
      while (travel.some(d => d !== 0)) {
        if (depth >= maxDepth || swaps >= maxSwaps) return false;
        const slot = depth % period;
        for (let a = slot === 2 ? n - 1 : slot; a < n; a += 2) {
          const b = (a + 1) % n;
          if (edgeSlot(n, a, b) !== slot || travel[a] <= travel[b] + 1) continue;
          exchange(a, b);
          const d = travel[a];
          travel[a] = travel[b] + 1;
          travel[b] = d - 1;
        }
        ++depth;
      }
      return swaps <= maxSwaps;
    }

    const block = [];
    function flush() {
      if (!block.length) return true;
      // Reverse queues let each wire expose its next operation in O(1).
      const queues = new Map(), ready = new Set();
      function consider(i) {
        if (i !== undefined && block[i][1].every(q => queues.get(q).at(-1) === i)) ready.add(i);
      }
      for (let i = block.length - 1; i >= 0; --i) {
        for (const q of block[i][1]) {
          if (!queues.has(q)) queues.set(q, []);
          queues.get(q).push(i);
        }
      }
      for (const queue of queues.values()) consider(queue.at(-1));
      while (ready.size) {
        if (depth >= maxDepth || swaps > maxSwaps) return false;
        const slot = depth % period, moves = [], done = [];
        for (const i of ready) {
          const [name, qs, angle] = block[i];
          const a = site[qs[0]], b = site[qs[1]];
          const distance = qs.length === 2 ? mod(b - a, n) : 0;
          if (distance <= 1 || distance === n - 1) {
            // Hold adjacent operands together until their matching.
            for (const q of qs) priority[q] = -1;
            if (qs.length === 1 || edgeSlot(n, a, b) === slot) {
              schedule.push([depth, name, qs.map(q => site[q]), angle, qs]);
              done.push(i);
            }
          } else {
            const step = distance * 2 <= n ? 1 : -1;
            const x = mod(a + step, n), y = mod(b - step, n);
            priority[qs[0]] = priority[qs[1]] = i;
            if (edgeSlot(n, a, x) === slot) moves.push([a, x]);
            if (edgeSlot(n, b, y) === slot) moves.push([b, y]);
          }
        }
        // Earlier ready gates win contested edges. Each edge belongs
        // to one matching, so both ends may request the same exchange.
        const winners = moves.filter(([a, b]) => priority[at[a]] < priority[at[b]]);
        for (const [a, b] of winners) exchange(a, b);
        for (const i of ready) for (const q of block[i][1]) priority[q] = Infinity;
        for (const i of done) {
          ready.delete(i);
          for (const q of block[i][1]) {
            const queue = queues.get(q);
            queue.pop();
            consider(queue.at(-1));
          }
        }
        ++depth;
      }
      block.length = 0;
      return restore();
    }

    for (const gate of _decompose(gates)) {
      if (gate[0] !== "barrier") block.push(gate);
      else if (!flush()) return null;
    }
    return flush() ? [depth, swaps, schedule] : null;
  }

  function _polynomial(n, gates, start) {
    const wires = Array.from({length: n}, (_, q) => (start >> BigInt(q)) & 1n);
    let paths = 0, power = 0;
    const factors = [];

    function phase(mask, angle) {
      const e = `exp(i*(${angle}))`;
      factors.push([[`(1+${e})`, 0n], [`(1-${e})`, mask]]);
      power += 2;
    }

    function rz(mask, angle) {
      factors.push([[`cos((${angle})/2)`, 0n], [`i*sin((${angle})/2)`, mask ^ 1n]]);
    }

    function cz(a, b) {
      // (-1)^(x*y) = (1 + Sx + Sy - Sx*Sy)/2.
      if (a < 2n || b < 2n) {
        if (a && b) factors.push([["1", a === 1n ? b : a]]);
      } else {
        factors.push([["1", 0n], ["1", a], ["1", b], ["1", a ^ b ^ 1n]]);
        power += 2;
      }
    }

    for (const [, name, sites, angle] of gates) {
      const q = sites[0], a = wires[q];
      if (name === "id") continue;
      if (name === "x" || name === "y" || name === "z") {
        if (name !== "x") factors.push([[name === "y" ? "i" : "1", a]]);
        if (name !== "z") wires[q] ^= 1n;
      } else if (Object.hasOwn(_PHASES, name) || name === "p" || name === "u1") {
        phase(a, _PHASES[name] ?? angle);
      } else if (name === "rz") {
        rz(a, angle);
      } else if (["h", "sx", "sxdg", "rx", "ry"].includes(name)) {
        const t = wires[q] = bit(n + ++paths);
        if (name === "h") {
          cz(a, t);
          power += 1;
        } else {
          power += 2;
          if (name === "sx" || name === "sxdg") {
            factors.push([["1", 0n], ["i", a ^ t ^ BigInt(name === "sxdg")]]);
          } else if (name === "rx") {
            factors.push([[`exp(-i*(${angle})/2)`, 0n], [`exp(i*(${angle})/2)`, a ^ t]]);
          } else {
            const c = `cos((${angle})/2)`, s = `sin((${angle})/2)`;
            factors.push([[c, 0n], [c, a ^ t], [s, a], [s, t ^ 1n]]);
          }
        }
      } else {
        const r = sites[1], b = wires[r];
        if (name === "swap") {
          wires[q] = b;
          wires[r] = a;
        } else if (name === "cz") {
          cz(a, b);
        } else if (name === "cx" || name === "cy") {
          if (name === "cy") {
            factors.push([["1", 0n], ["1", a], ["i", b], ["i", a ^ b ^ 1n]]);
            power += 2;
          }
          wires[r] ^= a;
        } else if (name === "rzz") {
          rz(a ^ b, angle);
        } else if (name === "crz") {
          rz(b, `(${angle})/2`);
          rz(a ^ b, `-(${angle})/2`);
        } else if (name === "cp" || name === "cu1") {
          phase(a, `(${angle})/2`);
          phase(b, `(${angle})/2`);
          phase(a ^ b, `-(${angle})/2`);
        } else {
          throw new Error(`Unsupported gate ${repr(name)}`);
        }
      }
    }
    return _align(n, wires, paths, power, factors);
  }

  function _align(n, wires, paths, power, factors) {
    // Solve z[q] = wire[q]. Each dependent row adds its signed indicator.
    const pivots = new Map();
    for (let q = 0; q < n; ++q) {
      let row = wires[q] ^ bit(q + 1);
      while (bitLength(row) > n + 1) {
        const pivot = bitLength(row) - 1;
        if (!pivots.has(pivot)) {
          pivots.set(pivot, row);
          break;
        }
        row ^= pivots.get(pivot);
      }
      if (bitLength(row) <= n + 1) {
        factors.push([["1", 0n], ["1", row]]);
        power += 2;
      }
    }

    const images = [], visible = bit(n + 1) - 1n;
    function substitute(mask) {
      let result = mask & visible;
      for (const b of _bits(mask >> BigInt(n + 1))) result ^= images[indexOfBit(b)];
      return result;
    }

    let hidden = 0;
    for (let j = n + 1; j <= n + paths; ++j) {
      images.push(pivots.has(j) ? substitute(pivots.get(j) ^ bit(j)) : bit(n + ++hidden));
    }
    const aligned = factors.map(factor => factor.map(([coeff, mask]) => [coeff, substitute(mask)]));
    return new OutputPolynomial(n, hidden, power, aligned);
  }

  // An identity proved from the gates belongs to this immutable polynomial.
  const shortcuts = new WeakMap();
  const reductions = new WeakMap();
  // The Oracle follows the input gates, before routing, sign folding or
  // polynomial projection. Retain them only while the circuit is live.
  const circuits = new WeakMap();
  const bondCircuits = new WeakSet();

  // Large numerical circuits with repeated interactions in a rotated
  // basis can use the oracle's block contraction directly. Check that the
  // two wires have not interacted with another pair in between.
  function hasRotatedBonds(n, gates) {
    if (gates.some(([, qs]) => qs.length > 2) ||
        !gates.some(([, , angle]) => angle && !angle.includes("pi") && Number(angle))) return false;
    const last = Array(n), pendingH = Array(n).fill(false);
    for (const [op, [a,b]] of gates) {
      if (b === undefined) {
        if (op === "h") pendingH[a] = true;
        continue;
      }
      const same = last[a] && last[a] === last[b];
      const rotated = pendingH[a] || pendingH[b] || (same && last[a].rotated);
      if (same && rotated) return true;
      last[a] = last[b] = {rotated};
      pendingH[a] = pendingH[b] = false;
    }
    return false;
  }

  // Abstract interpretation in the computational basis. Unknown (-1)
  // includes entangled wires. Fold controls before _decompose can introduce
  // the two Hadamards of a Toffoli. Never infer a constant from weight alone.
  function foldBasisControls(n, gates, start) {
    const bits = start.toString(2).padStart(n,"0");
    const state = Int8Array.from(bits, Number).reverse();
    let weight = state.reduce((a,b) => a+b,0), peakWeight = weight;
    let reversible = true, changed = false;
    const out = [];
    function toggle(q) {
      if (state[q] < 0) return;
      state[q] ^= 1;
      weight += state[q] ? 1 : -1;
      peakWeight = Math.max(peakWeight,weight);
    }
    for (const gate of gates) {
      const [op,[a,b,c],angle] = gate;
      let next = gate;
      switch (op) {
        case "id": case "barrier": break;
        case "x": toggle(a); break;
        case "y": reversible = false; toggle(a); break;
        case "swap": [state[a],state[b]] = [state[b],state[a]]; break;
        case "cx": case "cy":
          if (op === "cy") reversible = false;
          if (state[a] === 0) next = null;
          else if (state[a] === 1) {
            next = [op === "cx" ? "x" : "y",[b],null];
            toggle(b);
          } else state[b] = -1;
          break;
        case "ccx":
          if (state[a] === 0 || state[b] === 0) next = null;
          else if (state[a] === 1 && state[b] === 1) {
            next = ["x",[c],null];
            toggle(c);
          } else {
            if (state[a] === 1 || state[b] === 1) next = ["cx",[state[a] === 1 ? b : a,c],null];
            state[c] = -1;
          }
          break;
        case "cswap":
          if (state[a] === 0 || (state[b] >= 0 && state[b] === state[c])) next = null;
          else if (state[a] === 1) {
            next = ["swap",[b,c],null];
            [state[b],state[c]] = [state[c],state[b]];
          } else state[b] = state[c] = -1;
          break;
        case "ccz": case "cz": case "cp": case "cu1": {
          reversible = false;
          if (gate[1].some(q => state[q] === 0)) next = null;
          else {
            const live = gate[1].filter(q => state[q] !== 1);
            // Keep one known-one operand when the phase is global.
            if (!live.length) live.push(a);
            if (live.length === 1) next = op === "cp" || op === "cu1" ?
              ["p",live,angle] : ["z",live,null];
            else if (live.length === 2 && op === "ccz") next = ["cz",live,null];
          }
          break;
        }
        case "crz":
          reversible = false;
          if (state[a] === 0) next = null;
          if (state[a] === 1) next = ["rz",[b],angle];
          break;
        case "rzz":
          reversible = false;
          if (state[a] >= 0 || state[b] >= 0) {
            const known = state[a] >= 0 ? a : b;
            next = ["rz",[known === a ? b : a],state[known] ? inverseAngle(angle) : angle];
          }
          break;
        case "z": case "s": case "sdg": case "t": case "tdg":
        case "p": case "u1": case "rz":
          reversible = false;
          break;
        default:
          // H, SX, RX and RY can all introduce superposition.
          reversible = false;
          for (const q of gate[1]) state[q] = -1;
      }
      if (next !== gate) changed = true;
      if (next) out.push(next);
    }
    if (!reversible) return {gates:changed ? out : gates};
    const word = BigInt("0b"+state.reverse().join(""));
    return {gates:out,word,peakWeight};
  }

  function basisProgram(n, {word,peakWeight}) {
    const phase = Object.freeze({mode:"basis",backend:"basis",peakWeight});
    const summary = Object.freeze({method:"basis",phase,rank:n,active:0,required:0,
      maxBits:null,rotations:0,omitted:0,estimated:false,errorBound:0,totalProbability:1});
    return {summary,value:x => scored(x === word ? cone : czero),candidates:k => k ? [word] : []};
  }

  // The browser requests an optimized, annotated physical schedule.
  // The default library call retains Wid V7's desktop schedule format.
  function compile_qasm(source, start = 0n, onSchedule = null, {optimizeRouting = false} = {}) {
    const [n, gates] = _parse(source);
    if (Number.isSafeInteger(start)) start = BigInt(start);
    if (typeof start !== "bigint" || start < 0n || bitLength(start) > n) {
      throw new Error(`Expected an unsigned ${n}-bit input`);
    }
    return compileGates(n, gates, start, onSchedule, optimizeRouting);
  }

  function compileGates(n, gates, start, onSchedule, optimizeRouting = false) {
    const folded = foldBasisControls(n,gates,start);
    // The diagram still describes the source. Polynomial paths describe
    // the equivalent circuit specialized to this particular input.
    const reference = _layers(n, gates, {logicalOnly: optimizeRouting, annotate: optimizeRouting});
    let routed = reference;
    if (optimizeRouting && reference[1]) {
      routed = routeRing(n, gates, reference[0], reference[1]) ?? _layers(n, gates, {annotate: true});
    }
    const [depth, swaps, schedule] = routed;
    let poly;
    if (folded.word !== undefined) {
      poly = _polynomial(n, [], folded.word);
    } else if (folded.gates === gates) {
      poly = _polynomial(n, reference[2], start);
    } else {
      const logical = Array.from(_decompose(folded.gates), gate => [0,...gate]);
      poly = _polynomial(n, logical.filter(([,op]) => op !== "barrier"), start);
    }
    const ring = new LayeredRing(depth, swaps, poly);
    circuits.set(ring.poly, {n, start, routedGates: null, gates: onSchedule ?
      gates.map(([op, qs, angle]) => [op, qs.slice(), angle]) : gates});
    if (folded.word !== undefined) {
      if (onSchedule) onSchedule(schedule, gates);
      return ring;
    }
    const amplification = !start && matchAmplification(n, gates);
    if (amplification) {
      shortcuts.set(ring.poly, options => amplificationReader(ring.poly, amplification, options));
    } else {
      const grover = groverReader(ring.poly, gates, start);
      if (grover) shortcuts.set(ring.poly, () => grover);
      else {
        // Preserve the original factors, sign numbering and routing for the
        // inspector. Both candidate selection and scoring use the same reduction.
        const reduced = cancelInverses(n, folded.gates);
        if (ring.poly.hidden >= 64 && hasRotatedBonds(n, reduced)) bondCircuits.add(ring.poly);
        if (reduced !== folded.gates) {
          const logical = _layers(n, reduced, {logicalOnly: true})[2];
          reductions.set(ring.poly, {
            poly: _polynomial(n, logical, start),
            stats: {hidden: ring.poly.hidden, cancelledPairs: (folded.gates.length - reduced.length) / 2},
          });
        }
      }
    }
    if (onSchedule) onSchedule(schedule, gates);
    return ring;
  }

  // Binary64 helpers ------------------------------------------------------
  // Keep the same scales as int / int, float.as_integer_ratio and ldexp
  // even when the numerator and denominator alone exceed Number.MAX_VALUE.
  const scratch = new DataView(new ArrayBuffer(8));
  const MANTISSA = (1n << 52n) - 1n;

  function integerRatio(x) {
    if (!Number.isFinite(x)) throw new RangeError("math domain error");
    if (!x) return [0n, 1n];
    scratch.setFloat64(0, Math.abs(x));
    const bits = scratch.getBigUint64(0);
    const e = Number(bits >> 52n);
    let p = (bits & MANTISSA) | (e ? 1n << 52n : 0n);
    let shift = (e || 1) - 1075;
    if (shift < 0) {
      const removed = Math.min(-shift, indexOfBit(p & -p));
      p >>= BigInt(removed);
      shift += removed;
    }
    if (x < 0) p = -p;
    return shift >= 0 ? [p << BigInt(shift), 1n] : [p, bit(-shift)];
  }

  // Positive integers, round to nearest with ties to even.
  function roundRatio(n, d) {
    const q = n / d, twice = (n % d) << 1n;
    return q + BigInt(twice > d || (twice === d && (q & 1n) !== 0n));
  }

  function ratio(n, d) {
    if (d === 0n) throw new RangeError("division by zero");
    if (d < 0n) return -ratio(n, -d);
    if (n < 0n) return -ratio(-n, d);
    if (n <= 9007199254740992n && d <= 9007199254740992n) return Number(n) / Number(d);
    if (!n) return 0;
    let exponent = bitLength(n) - bitLength(d);
    if (exponent >= 0 ? n < d << BigInt(exponent) : n << BigInt(-exponent) < d) --exponent;
    const unit = Math.max(-1074, exponent - 52);
    const mant = unit > 0 ? roundRatio(n, d << BigInt(unit)) : roundRatio(n << BigInt(-unit), d);
    return Number(mant) * 2 ** unit;
  }

  function ldexp(x, shift) {
    if (!x || !Number.isFinite(x)) return x;
    if (shift >= -1022 && shift <= 1023) {
      const result = x * 2 ** shift;
      if (!Number.isFinite(result)) throw new RangeError("math range error");
      return result;
    }
    if (shift < -2100) return x < 0 ? -0 : 0;
    if (shift > 2100) throw new RangeError("math range error");
    const [n, d] = integerRatio(x);
    const result = shift < 0 ? ratio(n, d << BigInt(-shift)) : ratio(n << BigInt(shift), d);
    if (!Number.isFinite(result)) throw new RangeError("math range error");
    return result;
  }

  // JS engines may round Math.sin/cos differently. Each binary64 bit goes
  // into an integer coefficient, so round once after a high-precision
  // reduction by pi/2 and evaluation of the same cosine and sine.
  const ARG_BITS = 1280n, TRIG_BITS = 192n, TRIG_UNIT = 1n << TRIG_BITS;
  let halfPi = null;
  function atanInverse(q) {
    let term = (1n << ARG_BITS) / q, acc = 0n;
    for (let k = 1n; term; k += 2n) {
      acc += term / k;
      term /= -q * q;
    }
    return acc;
  }

  function sincos(x) {
    if (Math.abs(x) < 2 ** -28) return [1, x];
    if (halfPi === null) halfPi = 8n * atanInverse(5n) - 2n * atanInverse(239n);
    const [num, den] = integerRatio(Math.abs(x));
    const fixed = (num << ARG_BITS) / den;
    const quadrant = (fixed + (halfPi >> 1n)) / halfPi;
    const r = (fixed - quadrant * halfPi) >> (ARG_BITS - TRIG_BITS);
    const rr = -(r * r >> TRIG_BITS);
    let c = TRIG_UNIT, s = r, ct = c, st = s;
    for (let j = 2n; ct || st; j += 2n) {
      ct = ct * rr / (TRIG_UNIT * j * (j - 1n));
      st = st * rr / (TRIG_UNIT * j * (j + 1n));
      c += ct;
      s += st;
    }
    const a = ratio(c, TRIG_UNIT), b = ratio(s, TRIG_UNIT);
    const [cosine, sine] = [[a, b], [-b, a], [-a, -b], [b, -a]][Number(quadrant & 3n)];
    return [cosine, x < 0 ? -sine : sine];
  }

  class _Z {
    // a + b sqrt(2) + i(c + d sqrt(2)). Each factor's scale is external.
    constructor(a = 0n, b = 0n, c = 0n, d = 0n) {
      this.a = a;
      this.b = b;
      this.c = c;
      this.d = d;
    }

    nonzero() { return Boolean(this.a || this.b || this.c || this.d); }
    equals(o) { return this.a === o.a && this.b === o.b && this.c === o.c && this.d === o.d; }
    neg() { return new _Z(-this.a, -this.b, -this.c, -this.d); }
    add(o) { return new _Z(this.a + o.a, this.b + o.b, this.c + o.c, this.d + o.d); }
    sub(o) { return this.add(o.neg()); }

    mul(other) {
      const {a, b, c, d} = this;
      if (typeof other === "bigint") return new _Z(a * other, b * other, c * other, d * other);
      const {a: e, b: f, c: g, d: h} = other;
      return new _Z(a*e + 2n*b*f - c*g - 2n*d*h, a*f + b*e - c*h - d*g,
                    a*g + 2n*b*h + c*e + 2n*d*f, a*h + b*g + c*f + d*e);
    }
  }
  const _ZERO = new _Z(), _ONE = new _Z(1n), _I = new _Z(0n, 0n, 1n);

  function _rotation(angle, info) {
    let divisor = 2;
    const half = /^(-?)\((.+)\)\/2$/s.exec(angle);
    if (half) {
      divisor = half[1] ? -4 : 4;
      angle = half[2];
    }
    angle = decimalDigits(angle);
    let theta;
    if (angle.includes("pi")) {
      const [prefix, suffix] = angle.replace(/\s/g, "").split("pi");
      let multiple = prefix.replace(/\*+$/, "");
      if (["", "+", "-"].includes(multiple)) multiple += "1";
      const digits = (multiple.split(".")[1] || "").length;
      const num = BigInt(multiple.replace(".", ""));
      const den = BigInt(divisor) * 10n ** BigInt(digits) * BigInt(suffix.slice(1) || 1);
      if ((8n * num) % den === 0n) {
        const turns = (8n * num) / den;
        if (info) info.turns = Number(turns & 15n);
        const tangent = new _Z(-1n, 1n);
        let [p, q] = [[_ONE, _ZERO], [_ONE, tangent], [_ONE, _ONE],
                      [tangent, _ONE]][Number(turns & 3n)];
        for (let j = 0; j < Number((turns >> 2n) & 3n); ++j) [p, q] = [q.neg(), p];
        return [p, q];
      }
      theta = ratio(mod(num, 2n * absInt(den)), den) * Math.PI;
    } else {
      theta = Number(angle) / divisor;
    }
    const [cosine, sine] = sincos(theta);
    const [p, r] = integerRatio(cosine), [q, s] = integerRatio(sine);
    const common = r > s ? r : s;
    return [new _Z(p * (common / r)), new _Z(q * (common / s))];
  }

  function _coefficients(factor, info) {
    const first = factor[0][0];
    if (first === "1" || first === "i") {
      return [factor.map(([c]) => c === "1" ? _ONE : _I), _ONE];
    }
    let p, q;
    for (const [prefix, suffix] of [["(1+exp(i*(", ")))"], ["exp(-i*(", ")/2)"], ["cos((", ")/2)"]]) {
      if (first.startsWith(prefix) && first.endsWith(suffix)) {
        [p, q] = _rotation(first.slice(prefix.length, -suffix.length), info);
        break;
      }
    }
    if (!p) throw new Error(`Unrecognized coefficient ${repr(first)}`);
    const norm = p.mul(p).add(q.mul(q)), iq = _I.mul(q);
    if (first.startsWith("(1+")) {
      const phase = p.add(iq).mul(p.add(iq));
      return [[norm.add(phase), norm.sub(phase)], norm.mul(norm)];
    }
    if (first.startsWith("exp")) return [[p.sub(iq), p.add(iq)], norm];
    if (factor.length === 4) return [[p, p, q, q], norm];
    return [[p, iq], norm];
  }

  function _multiply_scales(values) {
    while (values.length > 1) {
      const next = [];
      for (let i = 0; i < values.length; i += 2) {
        next.push(i + 1 < values.length ? values[i].mul(values[i + 1]) : values[i]);
      }
      values = next;
    }
    return values[0] || _ONE;
  }

  function _scaled(a, b) {
    const shift = Math.max(bitLength(a), bitLength(b)), base = bit(shift);
    if (a * b < 0n) {
      const diff = a * a - 2n * b * b, k = bitLength(diff);
      return [ratio(diff, bit(k)) / (ratio(a, base) - ratio(b, base) * Math.SQRT2), k - shift];
    }
    return [ratio(a, base) + ratio(b, base) * Math.SQRT2, shift];
  }

  // The source switches to Decimal for tiny components so p = r² + i²
  // can still be ordered and printed. Mirror its 28-digit, half-even
  // context with a signed integer coefficient and an unbounded exponent.
  const pow10 = e => 10n ** BigInt(e);
  const digits = n => absInt(n).toString().length;
  class Decimal {
    constructor(c = 0n, e = 0) { this.c = c; this.e = e; }

    static fromText(text) {
      const [mantissa, exponent = "0"] = text.split(/[eE]/);
      const [whole, fraction = ""] = mantissa.split(".");
      return new Decimal(BigInt(whole + fraction), Number(exponent) - fraction.length);
    }

    static fromFloat(x) {
      if (x instanceof Decimal) return x;
      const [p, q] = integerRatio(x), shift = indexOfBit(q);
      return new Decimal(p * 5n ** BigInt(shift), -shift);
    }

    static power2(e) {
      return (e >= 0 ? new Decimal(bit(e)) : new Decimal(5n ** BigInt(-e), e)).round();
    }

    round(precision = 28) {
      const excess = digits(this.c) - precision;
      if (excess <= 0) return this;
      let n = roundRatio(absInt(this.c), pow10(excess)), exp = this.e + excess;
      if (digits(n) > precision) { n /= 10n; ++exp; }
      return new Decimal(this.c < 0n ? -n : n, exp);
    }

    mul(o) { return new Decimal(this.c * o.c, this.e + o.e).round(); }

    add(o) {
      const exp = Math.min(this.e, o.e);
      return new Decimal(this.c * pow10(this.e - exp) + o.c * pow10(o.e - exp), exp).round();
    }

    div(o) {
      const a = absInt(this.c), b = absInt(o.c);
      if (!a) return new Decimal(0n, this.e - o.e);
      let scale = 27 + digits(b) - digits(a);
      if (scale >= 0 ? a * pow10(scale) < b * pow10(27) : a < b * pow10(27 - scale)) ++scale;
      const n = a * pow10(Math.max(scale, 0)), d = b * pow10(Math.max(-scale, 0));
      let c = roundRatio(n, d);
      if (n % d === 0n) {
        while (scale > 0 && c % 10n === 0n) { c /= 10n; --scale; }
      }
      if ((this.c < 0n) !== (o.c < 0n)) c = -c;
      return new Decimal(c, this.e - o.e - scale).round();
    }

    valueOf() { return Number(`${this.c}e${this.e}`); }
    toString() { return formatNumber(this, 28); }
  }

  function compareProb(a, b) {
    if (typeof a === "number" && typeof b === "number") return compare(a, b);
    a = Decimal.fromFloat(a);
    b = Decimal.fromFloat(b);
    if (!a.c || !b.c) return compare(a.c, b.c);
    const size = (digits(a.c) + a.e) - (digits(b.c) + b.e);
    if (size) return size;
    const exp = Math.min(a.e, b.e);
    return compare(a.c * pow10(a.e - exp), b.c * pow10(b.e - exp));
  }

  // Worker results arrive as decimal strings. Converting to Number first
  // would lose significant digits and turn very small probabilities into zero.
  function compareProbabilityText(a, b) {
    return compareProb(Decimal.fromText(a), Decimal.fromText(b));
  }

  // Python g-format for the desktop view (10 digits) and TSV (17 digits).
  function formatNumber(value, precision, forceSign = false) {
    const decimal = value instanceof Decimal;
    const sign = (decimal ? value.c < 0n : value < 0 || Object.is(value, -0))
      ? "-" : forceSign ? "+" : "";
    if (!decimal && !Number.isFinite(value)) return sign + (Number.isNaN(value) ? "nan" : "inf");
    const rounded = Decimal.fromFloat(value).round(precision);
    let s = absInt(rounded.c).toString();
    const exponent = rounded.e + s.length - 1;
    if (!decimal) s = s.replace(/0+$/, "") || "0";
    if (decimal ? rounded.e > 0 || exponent < -6 : exponent >= precision || exponent < -4) {
      const exp = String(Math.abs(exponent)).padStart(decimal ? 1 : 2, "0");
      return sign + s[0] + (s.length > 1 ? "." + s.slice(1) : "") +
        "e" + (exponent < 0 ? "-" : "+") + exp;
    }
    if (exponent < 0) return sign + "0." + "0".repeat(-1 - exponent) + s;
    if (exponent >= s.length - 1) return sign + s.padEnd(exponent + 1, "0");
    return sign + s.slice(0, exponent + 1) + "." + s.slice(exponent + 1);
  }

  const complex = (real, imag) => ({real, imag});
  const czero = complex(0, 0), cone = complex(1, 0);
  const cneg = z => complex(-z.real, -z.imag);
  const cadd = (u, v) => complex(u.real + v.real, u.imag + v.imag);
  const csub = (u, v) => complex(u.real - v.real, u.imag - v.imag);
  const cmul = (u, v) => complex(u.real*v.real - u.imag*v.imag, u.real*v.imag + u.imag*v.real);
  const ceq = (u, v) => u.real === v.real && u.imag === v.imag;
  const normSq = z => z.real * z.real + z.imag * z.imag;
  function probability(z) {
    if (z.score !== undefined) return z.score;
    if (z.real instanceof Decimal) return z.real.mul(z.real).add(z.imag.mul(z.imag));
    return normSq(z);
  }
  function scored(z) {
    return z.score === undefined ? Object.freeze({...z, score: probability(z)}) : z;
  }

  function _put(poly, mask, value) {
    const old = poly.get(mask);
    if (old !== undefined) value = old.add(value);
    if (value.nonzero()) poly.set(mask, value);
    else poly.delete(mask);
  }

  function _product(left, right) {
    const result = new Map();
    if (left.size < right.size) [left, right] = [right, left];
    for (const [a, u] of left) {
      for (const [b, v] of right) _put(result, a ^ b, u.mul(v));
    }
    return result;
  }

  function _scope(masks) {
    let mask = 0n;
    for (const row of masks) mask |= row;
    return mask;
  }

  // Both projection passes remove a group of factors and append its
  // replacements. Keep membership in insertion order so ties, products
  // and floating-point accumulation follow the original sequence.
  class ProjectionIndex {
    constructor(signs, buckets) {
      this.groups = new Map();
      this.active = new Map();
      for (const sign of signs) this.groups.set(sign, {sign, factors:new Set(), size:0});
      this.hidden = _scope(this.groups.keys());
      for (const bucket of buckets) this.add(bucket);
    }

    add(bucket) {
      const scope = _scope(bucket.keys()) & this.hidden;
      this.active.set(bucket, scope);
      for (const sign of _bits(scope)) {
        const group = this.groups.get(sign);
        group.factors.add(bucket);
        group.size += bucket.size;
      }
    }

    remove(group) {
      for (const bucket of group.factors) {
        for (const sign of _bits(this.active.get(bucket) ^ group.sign)) {
          const other = this.groups.get(sign);
          other.factors.delete(bucket);
          other.size -= bucket.size;
        }
        this.active.delete(bucket);
      }
      this.groups.delete(group.sign);
    }

    smallest() {
      let best;
      for (const group of this.groups.values()) {
        if (!best || group.factors.size < best.factors.size ||
            (group.factors.size === best.factors.size && group.size < best.size)) best = group;
      }
      return best;
    }
  }

  const zFloat = (a, b) => a || b ? ldexp(..._scaled(a, b)) : 0;
  function _z_to_complex(num, den, power) {
    if (!num.nonzero()) return czero;
    const [denMant, denExp] = _scaled(den.a, den.b);
    const effMant = Math.sqrt(denMant) * (denExp & 1 ? Math.SQRT2 : 1);
    const effExp = Math.floor(denExp / 2);
    const oddSqrt = power & 1 ? Math.SQRT1_2 : 1;
    const halfPow = Math.floor(power / 2), squareLimit = Math.sqrt(2 ** -1022);

    function part(a, b) {
      if (!(a || b)) return [0, 0, 0];
      const [mant, exp] = _scaled(a, b);
      const shift = exp - effExp - halfPow;
      return [mant, shift, ldexp(mant / effMant, shift) * oddSqrt];
    }

    const [reMant, reShift, r] = part(num.a, num.b);
    const [imMant, imShift, i] = part(num.c, num.d);
    if ((reMant && Math.abs(r) < squareLimit) || (imMant && Math.abs(i) < squareLimit)) {
      const dBot = Decimal.fromFloat(effMant), dOdd = Decimal.fromFloat(oddSqrt);
      const tiny = (mant, shift) => mant ? Decimal.fromFloat(mant).div(dBot)
        .mul(Decimal.power2(shift)).mul(dOdd) : new Decimal();
      return complex(tiny(reMant, reShift), tiny(imMant, imShift));
    }
    return complex(r, i);
  }

  // Iteration order breaks ties in min(remaining, key=cost) and in Z8.
  // Match a 64-bit CPython int set for these non-negative one-bit keys,
  // including its growth and probing order. No keys are added after removal.
  const setCapacity = new WeakMap();
  function orderedSigns(values, copy = false) {
    const modulus = (1n << 61n) - 1n;
    let capacity = 8, count = 0;
    if (copy && values.size * 5 >= 7 * 3) {
      while (capacity <= values.size * 2) capacity *= 2;
    }
    if (copy && setCapacity.get(values) === capacity) return new Set(values);
    let table = Array(capacity);

    function insert(key) {
      let perturb = key % modulus;
      const mask = table.length - 1, bigMask = BigInt(mask);
      let index = Number(perturb & bigMask);
      for (;;) {
        const end = index + 9 <= mask ? index + 9 : index;
        for (let j = index; j <= end; ++j) {
          if (table[j] === key) return false;
          if (table[j] === undefined) { table[j] = key; return true; }
        }
        perturb >>= 5n;
        index = (index * 5 + 1 + Number(perturb & bigMask)) & mask;
      }
    }

    for (const key of values) {
      if (!insert(key)) continue;
      if (++count * 5 < (table.length - 1) * 3 || copy) continue;
      const old = table;
      const goal = count * (count > 50000 ? 2 : 4);
      while (capacity <= goal) capacity *= 2;
      table = Array(capacity);
      for (const k of old) if (k !== undefined) insert(k);
    }
    const signs = new Set(table.filter(x => x !== undefined));
    setCapacity.set(signs, table.length);
    return signs;
  }

  function signDifference(values, removed) {
    const signs = orderedSigns(values);
    if (Math.floor(signs.size / 4) > removed.size) {
      const copy = orderedSigns(signs, true);
      for (const b of removed.keys()) copy.delete(b);
      return copy;
    }
    return orderedSigns(Array.from(signs).filter(b => !removed.has(b)));
  }

  function _cz_masks(factor) {
    if (factor.length === 4 && factor[0][0] === "1" && factor[0][1] === 0n &&
        factor[1][0] === "1" && factor[2][0] === "1" && factor[3][0] === "1" &&
        factor[3][1] === (factor[1][1] ^ factor[2][1] ^ 1n)) {
      return [factor[1][1], factor[2][1]];
    }
    return null;
  }

  // Exact inverse identities on the *stored factors*. The compiled
  // polynomial stays untouched. If a sign occurs only in two consecutive
  // RY factors with opposite rotations, summing it gives 4 δ(a,t).
  // Solve that equality just like _align. It may expose another pair.
  function foldInverseRotations(poly) {
    const isRy = f => f.length === 4 && f[0][0].startsWith("cos((");
    const isRz = f => f.length === 2 && f[0][0].startsWith("cos((");
    if (!poly.hidden || !poly.factors.some(f => isRy(f) && f[0][0].startsWith("cos((-"))) return poly;
    const angleOf = f => f[0][0].slice(5, -4).replace(/\s/g, "").replace(/^\+/, "");
    const opposite = a => a.startsWith("-") ? a.slice(1) : "-" + a;
    const inverse = (a, b) => {
      if (opposite(a) !== b) return false;
      // For radians the binary64 cosine is even and the sine odd. For
      // symbolic angles check the actual encoded coefficients as well.
      if (!a.includes("pi")) return Number.isFinite(Number(a));
      const [p, q] = _rotation(a), [r, s] = _rotation(b);
      return p.equals(r) && q.equals(s.neg());
    };
    const visible = bit(poly.n + 1) - 1n;
    const active = poly.factors.slice(), removed = new Set();
    const incidence = new Map(), cancellations = new Map(), pending = [];
    const links = [], keys = [];
    let power = poly.power;

    function erase(i) {
      if (keys[i] !== null && cancellations.get(keys[i]) === i) cancellations.delete(keys[i]);
      for (const pivot of links[i]) {
        const refs = incidence.get(pivot);
        refs.delete(i);
        if (refs.size === 2) pending.push(pivot);
      }
      active[i] = null;
    }

    function record(i, f) {
      let mask = 0n;
      for (const [, m] of f) mask |= m;
      mask &= ~visible;
      active[i] = f;
      links[i] = [];
      keys[i] = null;
      if (!mask) return;
      let key, reverse;
      const sides = _cz_masks(f);
      if (sides) {
        const [a, b] = sides.sort(compare);
        key = reverse = "c" + a.toString(16) + "/" + b.toString(16);
      } else if (isRz(f)) {
        const id = "r" + f[1][1].toString(16) + "/";
        const angle = angleOf(f);
        key = id + angle;
        reverse = id + opposite(angle);
      }
      if (key !== undefined) {
        const j = cancellations.get(reverse);
        if (j !== undefined && (sides || inverse(angleOf(f), angleOf(active[j])))) {
          if (sides) power -= 4;
          erase(j);
          active[i] = null;
          return;
        }
        cancellations.set(key, i);
        keys[i] = key;
      }
      for (const u of _bits(mask)) {
        const pivot = indexOfBit(u);
        links[i].push(pivot);
        if (!incidence.has(pivot)) incidence.set(pivot, new Set());
        const refs = incidence.get(pivot);
        refs.add(i);
        if (refs.size === 2) pending.push(pivot);
      }
    }

    for (let i = 0; i < active.length; ++i) record(i, active[i]);
    while (pending.length) {
      const pivot = pending.pop(), refs = incidence.get(pivot);
      if (refs.size !== 2) continue;
      const [i, j] = refs;
      let first = active[i], second = active[j];
      if (!isRy(first) || !isRy(second)) continue;
      const u = bit(pivot);
      if (first[2][1] & u) [first, second] = [second, first];
      const mid = first[3][1] ^ 1n, input = first[2][1], output = second[3][1] ^ 1n;
      if (!(mid & u) || mid !== second[2][1] || ((input | output) & u)) continue;
      if (!inverse(angleOf(first), angleOf(second))) continue;
      erase(i);
      erase(j);
      power -= 4;
      removed.add(pivot);
      const equality = input ^ output;
      if (equality & ~visible) {
        const q = bitLength(equality) - 1, b = bit(q);
        removed.add(q);
        const updates = [];
        for (const idx of Array.from(incidence.get(q) ?? [])) {
          const next = active[idx].map(([c, m]) => [c, m & b ? m ^ equality : m]);
          updates.push([idx, next]);
          erase(idx);
        }
        for (const [idx, next] of updates) record(idx, next);
      } else if (equality) {
        active.push([["1", 0n], ["1", equality]]);
        power += 2;
      }
    }
    if (!removed.size) return poly;
    const images = new Map();
    for (let q = poly.n + 1; q <= poly.n + poly.hidden; ++q) {
      if (!removed.has(q)) images.set(q, bit(poly.n + 1 + images.size));
    }
    const factors = active.filter(Boolean).map(f => f.map(([c, m]) => {
      let out = m & visible;
      for (const u of _bits(m & ~visible)) out ^= images.get(indexOfBit(u));
      return [c, out];
    }));
    return new OutputPolynomial(poly.n, images.size, power, factors);
  }

  function _fold_signs(poly) {
    if (!poly.factors.some(f => f.length === 1)) return poly;
    const factors = poly.factors.slice(), unmatched = new Map();
    for (const [i, f] of factors.entries()) {
      if (f.length === 1 && f[0][0] === "1") {
        const m = f[0][1];
        if (unmatched.has(m)) {
          factors[unmatched.get(m)] = factors[i] = [];
          unmatched.delete(m);
        } else unmatched.set(m, i);
      }
    }
    // Prefer the last occurrence, as in the Z-before-H polarity rule.
    for (let i = factors.length - 1; i >= 0 && unmatched.size; --i) {
      const sides = _cz_masks(factors[i]);
      if (!sides) continue;
      let [a, b] = sides;
      if (unmatched.has(a)) {
        factors[unmatched.get(a)] = [];
        unmatched.delete(a);
        b ^= 1n;
      }
      if (unmatched.has(b)) {
        factors[unmatched.get(b)] = [];
        unmatched.delete(b);
        a ^= 1n;
      }
      if (a !== sides[0] || b !== sides[1]) {
        factors[i] = [["1", 0n], ["1", a], ["1", b], ["1", a ^ b ^ 1n]];
      }
    }
    return new OutputPolynomial(poly.n, poly.hidden, poly.power, factors.filter(f => f.length));
  }

  function* _output_periods(poly, alternatives = null, negative = 0n) {
    const visible = bit(poly.n + 1) - 1n;
    let fixed = 1n, linear = 0n;
    const change = new Map();
    for (const factor of poly.factors) {
      const sides = _cz_masks(factor);
      if (sides) {
        const [a, b] = sides;
        if ((a & 1n) && (a & ~visible)) linear ^= b;
        if ((b & 1n) && (b & ~visible)) linear ^= a;
        for (const u of _bits(a & ~1n)) {
          change.set(u, (change.get(u) ?? 0n) ^ b ^ BigInt(Boolean(u & b)));
        }
        for (const u of _bits(b & ~1n)) change.set(u, (change.get(u) ?? 0n) ^ a);
      } else if (factor.length === 1) {
        const m = factor[0][1];
        linear ^= m;
        for (const u of _bits(m & ~1n)) change.set(u, (change.get(u) ?? 0n) ^ 1n);
      } else {
        for (const [, mask] of factor) fixed |= mask;
      }
    }

    const pivots = new Map(), pending = [];
    const order = Array.from(change.keys()).sort((a, b) =>
      compare(Boolean(a & fixed), Boolean(b & fixed)) ||
      compare(a <= visible, b <= visible) || compare(a, b));
    flips: for (const u of order) {
      if ((u & fixed) && (alternatives === null || u <= visible)) continue;
      let mask = change.get(u), shift = u;
      while (mask && !(mask === 1n && (u & fixed))) {
        const pivot = bitLength(mask);
        if (!pivots.has(pivot)) {
          if (mask === 1n && (shift & visible) && alternatives !== null) {
            alternatives.push([(shift & visible) >> 1n, 0n, 0]);
          }
          pivots.set(pivot, [mask, shift]);
          continue flips;
        }
        const [other, delta] = pivots.get(pivot);
        mask ^= other ^ BigInt(parity(other & shift));
        shift ^= delta;
      }
      if (u & fixed) {
        if ((shift & visible) && (shift & fixed) === u) pending.push([(shift & visible) >> 1n, u]);
      } else if (u <= visible) yield (shift & visible) >> 1n;
    }
    if (!pending.length) return;

    function hiddenFlips(mask) {
      let flips = 0n;
      while (mask & ~visible) {
        const row = pivots.get(bitLength(mask));
        if (!row || (row[1] & visible)) return null;
        mask ^= row[0];
        flips ^= row[1];
      }
      return flips & fixed;
    }

    negative ^= hiddenFlips(linear) ?? 0n;
    for (const [address, u] of pending) {
      const affected = hiddenFlips(u);
      if (affected === null) continue;
      const balance = bitCount(affected) - 2 * bitCount(negative & affected);
      alternatives.push([address, affected, u & negative ? -balance : balance]);
    }
  }

  function _output_offset(poly, freeMask) {
    let offset = 0n;
    for (const factor of poly.factors) {
      if (!freeMask) break;
      for (const [, mask] of factor) {
        const b = mask & ~1n;
        if ((b & freeMask) && bitCount(b) === 1) {
          if (mask & 1n) offset |= b;
          freeMask ^= b;
        }
      }
    }
    return offset >> 1n;
  }

  const unique = values => Array.from(new Set(values));
  function tupleOrder(a, b) {
    for (let i = 0; i < a.length; ++i) {
      const cmp = compare(a[i], b[i]);
      if (cmp) return cmp;
    }
    return 0;
  }

  function _order_candidates(candidates, origin, alternatives, covered, enoughTies, k) {
    let shared = 0n;
    for (const [delta, affected, balance] of alternatives) {
      if (balance < 0) origin ^= delta;
      if (bitCount(affected) === 1) shared |= affected;
    }
    let choices = [origin];
    const extend = delta => {
      choices = choices.concat(choices.slice(0, k - choices.length).map(x => x ^ delta));
    };
    for (const [delta, affected, balance] of alternatives) {
      if (affected && !balance && choices.length < k) extend(delta);
    }
    if (!enoughTies) {
      const ranks = new Map(candidates.map((x, i) => [x & covered, i]));
      const rank = ([delta, affected]) => [
        bitCount(affected & ~shared), bitCount(affected), ranks.get((origin ^ delta) & covered) ?? k,
      ];
      for (const [delta, affected] of alternatives.slice().sort((a, b) => tupleOrder(rank(a), rank(b)))) {
        if (choices.length >= k) break;
        if (affected) choices.push(origin ^ delta);
        else extend(delta);
      }
    }
    return unique(candidates.slice(0, 1).concat(choices, candidates)).slice(0, k);
  }

  function _representative(x, periods) {
    for (let i = periods.length - 1; i >= 0; --i) {
      const next = x ^ periods[i];
      if (next < x) x = next;
    }
    return x;
  }

  function _rank_pairs(rows, alternatives) {
    const center = rows.reduce((best, row) => compareProb(row[0], best[0]) > 0 ? row : best)[1];
    const weights = new Map(rows.map(([p, x]) => [x ^ center, Number(p)]));
    if (alternatives.some(([delta]) => !weights.has(delta))) return [];
    const pairs = [];
    for (const [i, [x, a]] of alternatives.entries()) {
      for (const [y, b] of alternatives.slice(0, i)) {
        if ((a & b) || weights.has(x ^ y)) continue;
        const coupled = alternatives.some(([, m]) => (m & a) && (m & b) && bitCount(m ^ a ^ b) <= 1);
        pairs.push([coupled, weights.get(x) * weights.get(y), center ^ x ^ y]);
      }
    }
    return pairs.sort((a, b) => tupleOrder(b, a)).map(([, , x]) => x);
  }

  const rowOrder = (a, b) => compareProb(b[0], a[0]) || compare(a[1], b[1]);

  function* _ordered_words(candidates, alternatives, periods, rows, k) {
    // This must be lazy. The caller scores each yielded word before we
    // decide which pairs or phases get the remaining slots.
    const groups = 1 + Number(BigInt(k - 1) >> BigInt(periods.length));
    const axes = (alternatives || []).filter(([, affected]) => !affected).map(([d]) => d);
    if (groups === 1 || !alternatives?.length || (periods.length && !axes.length)) {
      yield* candidates;
      return;
    }
    const reserve = axes.length ? Math.floor((groups - 1) / 2) : 0;
    const start = Math.min(1 + alternatives.length, k - reserve);
    yield* candidates.slice(0, start);
    if (start >= candidates.length) return;
    if (!axes.length) {
      const n = alternatives.length;
      const tail = n * (n - 1) / 2 <= Math.max(8 * k, 128) ? _rank_pairs(rows, alternatives) : [];
      yield* unique(tail.concat(candidates.slice(start))).slice(0, k - start);
      return;
    }
    let shifts = [0n];
    for (const axis of axes) {
      if (shifts.length >= k) break;
      shifts = shifts.concat(shifts.slice(0, k - shifts.length).map(x => x ^ axis));
    }
    const seen = new Set(rows.map(([, x]) => _representative(x, periods))), tail = [];
    for (const [, x] of rows.slice().sort(rowOrder)) {
      for (const d of shifts.slice(1)) {
        const first = _representative(x ^ d, periods);
        if (!seen.has(first)) {
          tail.push(x ^ d);
          seen.add(first);
        }
      }
      if (tail.length >= k - start) break;
    }
    yield* unique(tail.concat(candidates.slice(start))).slice(0, k - start);
  }

  // Top-k readout ---------------------------------------------------------
  // For an affine hidden phase, summing u gives the *same* indicator
  // 1+χ(L) immediately. Keep it factored instead of expanding e.g. a
  // 32-wire Deutsch–Jozsa oracle into billions of Walsh terms.
  function affineProjection(poly, visible) {
    if (!poly.hidden) return null;
    const linear = new Map(), rest = [];
    function include(mask, other) {
      for (const u of _bits(mask & ~visible)) linear.set(u, (linear.get(u) ?? 0n) ^ other);
    }
    for (const f of poly.factors) {
      if (!f.some(([, m]) => m & ~visible)) {
        rest.push(f);
        continue;
      }
      if (f.length === 1) { include(f[0][1], 1n); continue; }
      const sides = _cz_masks(f);
      if (!sides) return null;
      const [a, b] = sides;
      if ((a & ~visible) && (b & ~visible)) return null;
      if (a & ~visible) include(a, b);
      else include(b, a);
      // The residual visible-only CZ has constant magnitude.
    }
    for (const m of linear.values()) if (m) rest.push([["1", 0n], ["1", m]]);
    return rest;
  }

  function decodeFactors(poly, visibleMask, coefficients) {
    const active = [];
    let hiddenMask = 0n, negative = 0n;
    for (const [position, factor] of poly.factors.entries()) {
      const coeffs = coefficients[position];
      if (factor.length === 2 && factor[0][0].startsWith("(1+exp(i*(")) {
        const mask = factor[1][1];
        if ((_scaled(coeffs[0].c, coeffs[0].d)[0] < 0) !== Boolean(mask & 1n)) {
          negative ^= mask & ~1n;
        }
      }
      const d = new Map();
      for (const [i, [, m]] of factor.entries()) {
        hiddenMask |= m & ~visibleMask;
        _put(d, m, coeffs[i]);
      }
      active.push(d);
    }

    if (poly.hidden >= 12) {
      const affine = affineProjection(poly, visibleMask);
      if (affine) {
        const decoded = affine.map(f => {
          const [c] = _coefficients(f);
          const terms = new Map();
          for (const [i, [, m]] of f.entries()) _put(terms, m, c[i]);
          return Array.from(terms, ([m, v]) => [v, m]);
        });
        return {decoded, negative};
      }
    }

    const index = new ProjectionIndex(_bits(hiddenMask), active);
    for (const group of index.groups.values()) {
      if (!group.factors.size) continue;
      let estSize = 1;
      for (const d of group.factors) estSize *= d.size;
      if (estSize <= 512) {
        index.remove(group);
        let prod = new Map([[0n, _ONE]]);
        for (const d of group.factors) prod = _product(prod, d);
        const summed = new Map();
        for (const [m, v] of prod) if (!(m & group.sign)) summed.set(m, v.mul(2n));
        if (summed.size) index.add(summed);
      }
    }
    const decoded = Array.from(index.active.keys(), d => Array.from(d, ([m, v]) => [v, m]));
    return {decoded, negative};
  }

  function floatPut(bucket, mask, value) {
    const next = cadd(bucket.get(mask) ?? czero, value);
    if (next.real !== 0 || next.imag !== 0) bucket.set(mask, next);
    else bucket.delete(mask);
  }

  // A common positive power of two does not affect a projected ranking.
  // Bound the intermediate exponents before multiplying or squaring.
  function binaryExponent(value) {
    scratch.setFloat64(0, value);
    return ((scratch.getUint32(0) >>> 20) & 2047) - 1023;
  }

  function balanceBucket(bucket) {
    let peak = 0;
    for (const v of bucket.values()) peak = Math.max(peak, Math.abs(v.real), Math.abs(v.imag));
    if (peak && (peak > 16 || peak < 1 / 16)) {
      const shift = -binaryExponent(peak);
      for (const [m, v] of bucket) bucket.set(m, complex(ldexp(v.real, shift), ldexp(v.imag, shift)));
    }
    return bucket;
  }

  function floatProduct(left, right) {
    const next = new Map();
    for (const [m1, v1] of left) {
      for (const [m2, v2] of right) floatPut(next, m1 ^ m2, cmul(v1, v2));
    }
    return balanceBucket(next);
  }

  function projectHidden(decoded, visibleMask, boundPairs) {
    const buckets = [];
    for (const terms of decoded) {
      const fd = new Map();
      let shift = 0;
      for (const [c] of terms) {
        shift = Math.max(shift, bitLength(c.a), bitLength(c.b), bitLength(c.c), bitLength(c.d));
      }
      if (shift < 512) shift = 0;
      const value = (a, b) => {
        if (!shift) return zFloat(a, b);
        const [mant, exp] = _scaled(a, b);
        return ldexp(mant, exp - shift);
      };
      for (const [c, m] of terms) {
        const val = complex(value(c.a, c.b), value(c.c, c.d));
        floatPut(fd, m & ~1n, m & 1n ? cneg(val) : val);
      }
      if (fd.size) buckets.push(balanceBucket(fd));
    }

    function* hiddenSigns() {
      for (const bucket of buckets) {
        for (const m of bucket.keys()) yield* _bits(m & ~visibleMask);
      }
    }

    const index = new ProjectionIndex(orderedSigns(hiddenSigns()), buckets);
    let pinned = false;
    while (index.groups.size) {
      const group = index.smallest();
      const {sign:ub, factors:withU} = group;
      index.remove(group);
      if (!withU.size) continue;
      let est = 1;
      for (const b of withU) {
        est *= b.size;
        if (est > 4096) break;
      }
      // This pass only proposes addresses. Apply the same projection
      // budget to two-factor products on large block circuits. The full
      // numerical amplitude uses every path, independent of this ranking.
      if (est > 4096 && withU.size > (boundPairs ? 1 : 2)) {
        pinned = true;
        for (const b of withU) {
          const next = new Map();
          for (const [m, v] of b) floatPut(next, m & ~ub, v);
          if (next.size) index.add(balanceBucket(next));
        }
        continue;
      }
      let prod = new Map([[0n, cone]]);
      for (const b of withU) prod = floatProduct(prod, b);
      const summed = new Map();
      for (const [m, v] of prod) {
        if (!(m & ub)) summed.set(m, complex(v.real * 2, v.imag * 2));
      }
      if (summed.size) index.add(balanceBucket(summed));
    }
    return {buckets:[...index.active.keys()], pinned};
  }

  function buildBlocks(buckets, visibleMask) {
    const gf2 = new Map(), remaining = [];
    for (const b of buckets) {
      if (b.size === 2 && !(_scope(b.keys()) & ~visibleMask)) {
        const [[m0, v0], [m1, v1]] = b;
        // Only exact cancellation rules out one parity.
        if (ceq(v0, v1) || ceq(v0, cneg(v1))) {
          let row = (m0 ^ m1) & visibleMask, rhs = Number(!ceq(v0, v1));
          while (row) {
            const msb = bit(bitLength(row) - 1);
            if (gf2.has(msb)) {
              const [pm, pr] = gf2.get(msb);
              row ^= pm;
              rhs ^= pr;
            } else {
              gf2.set(msb, [row, rhs]);
              break;
            }
          }
          continue;
        }
      }
      remaining.push(b);
    }

    const pivots = Array.from(gf2.keys()).sort(compare);
    function substGf2Bucket(b) {
      if (!gf2.size) return b;
      const out = new Map();
      for (const [m, v] of b) {
        let cur = m, flip = 0;
        for (let j = pivots.length - 1; j >= 0; --j) {
          const piv = pivots[j];
          if (cur & piv) {
            const [pm, pr] = gf2.get(piv);
            cur ^= pm;
            flip ^= pr;
          }
        }
        floatPut(out, cur, flip ? cneg(v) : v);
      }
      return out;
    }

    const blocks = [];
    for (const b of remaining.map(substGf2Bucket)) {
      const sm = _scope(b.keys()) & visibleMask;
      if (sm) blocks.push([sm, b]);
    }
    // A union can never fit a previously rejected earlier block. Recheck
    // the current block after each merge, preserving the first-match order.
    for (let i = 0; i < blocks.length; ++i) {
      for (let j = i + 1; j < blocks.length; ++j) {
        const [m1, b1] = blocks[i], [m2, b2] = blocks[j];
        if ((m1 & m2) && bitCount(m1 | m2) <= 11) {
          blocks[i] = [m1 | m2, floatProduct(b1, b2)];
          blocks.splice(j, 1);
          j = i;
        }
      }
    }

    function complete(independent) {
      let full = independent << 1n;
      for (const piv of pivots) {
        const [pm, pr] = gf2.get(piv);
        if (pr ^ parity(pm & ~piv & full)) full |= piv;
      }
      return full >> 1n;
    }

    return {blocks, pivots, complete};
  }

  // Fast Walsh–Hadamard transform on a single block's local support.
  function blockTable(sm, bucket, k) {
    if (bitCount(sm) > 11) return wideBlockTable(sm, bucket, k);
    const qBits = Array.from(_bits(sm)), size = 2 ** qBits.length;
    const bitPos = new Map(qBits.map((b, i) => [b, i]));
    const vec = Array(size).fill(czero);
    for (const [m, v] of bucket) {
      let loc = 0;
      for (const lsb of _bits(m & sm)) loc += 2 ** bitPos.get(lsb);
      vec[loc] = cadd(vec[loc], v);
    }
    for (let step = 1; step < size; step *= 2) {
      for (let i = 0; i < size; i += 2 * step) {
        for (let j = i; j < i + step; ++j) {
          const u = vec[j], w = vec[j + step];
          vec[j] = cadd(u, w);
          vec[j + step] = csub(u, w);
        }
      }
    }
    const table = [];
    for (let loc = 0; loc < size; ++loc) {
      const weight = normSq(vec[loc]);
      if (weight > 0) {
        let xSub = 0n;
        for (let j = 0; j < qBits.length; ++j) if (Math.floor(loc / 2 ** j) % 2) xSub |= qBits[j] >> 1n;
        table.push([weight, xSub]);
      }
    }
    table.sort((a, b) => compare(b[0], a[0]));
    return table.slice(0, k);
  }

  // A single Walsh factor can involve hundreds of wires yet depend on
  // only one or two parities. Perform the same butterflies on independent
  // coordinates. Dropping dependent vector indices removes only additions
  // with zero. High pivots retain the original low-to-high butterfly order.
  function wideBlockTable(sm, bucket, k) {
    const basis = new Map();
    for (let mask of bucket.keys()) {
      mask &= sm;
      while (mask) {
        const high = bit(bitLength(mask) - 1);
        if (!basis.has(high)) { basis.set(high, mask); break; }
        mask ^= basis.get(high);
      }
    }
    const pivots = Array.from(basis.keys()).sort(compare);
    const support = _scope(pivots), equations = new Map();
    for (const pivot of pivots) {
      let row = basis.get(pivot);
      for (const lower of _bits((row ^ pivot) & support)) row ^= basis.get(lower);
      basis.set(pivot, row);
      // Express this frequency in terms of low *address* pivots, so
      // setting all free bits to zero gives the least physical address.
      let rhs = pivot;
      while (row) {
        const low = row & -row, other = equations.get(low);
        if (!other) { equations.set(low, [row ^ low, rhs]); break; }
        row ^= low | other[0];
        rhs ^= other[1];
      }
    }
    const solveOrder = Array.from(equations.keys()).sort((a, b) => compare(b, a));
    function address(loc, free) {
      let z = free;
      for (const low of solveOrder) {
        const [mask, rhs] = equations.get(low);
        if (parity(mask & z) ^ parity(rhs & loc)) z |= low;
      }
      return z >> 1n;
    }

    // Stream a sparse FWHT instead of allocating an array of 2^rank cells.
    const best = [];
    function butterfly(i, terms, loc) {
      if (!terms.size) return;
      if (i === pivots.length) {
        const p = normSq(terms.get(0n));
        if (p > 0 && (best.length < k || p >= best[0][0])) {
          heapPush(best, [p, -address(loc, 0n)]);
          if (best.length > k) heapPop(best);
        }
        return;
      }
      const pivot = pivots[i], pos = new Map(), neg = new Map();
      for (const [m, v] of terms) {
        floatPut(pos, m & ~pivot, v);
        floatPut(neg, m & ~pivot, m & pivot ? cneg(v) : v);
      }
      butterfly(i + 1, pos, loc);
      butterfly(i + 1, neg, loc | pivot);
    }
    const terms = new Map();
    for (const [m, v] of bucket) floatPut(terms, m & support, v);
    butterfly(0, terms, 0n);

    const shifts = [0n];
    for (const u of _bits(sm & ~_scope(solveOrder))) {
      if (shifts.length >= k) break;
      const delta = address(0n, u), count = Math.min(shifts.length, k - shifts.length);
      for (let j = 0; j < count; ++j) shifts.push(shifts[j] ^ delta);
    }
    const result = [];
    for (const [p, minusX] of best) {
      for (const delta of shifts) result.push([p, (-minusX) ^ delta]);
    }
    return result.sort(rowOrder).slice(0, k);
  }

  function heapPush(heap, item) {
    let i = heap.length;
    heap.push(item);
    while (i > 0) {
      const p = Math.floor((i - 1) / 2);
      if (tupleOrder(item, heap[p]) >= 0) break;
      heap[i] = heap[p];
      i = p;
    }
    heap[i] = item;
  }

  function heapPop(heap) {
    const best = heap[0], last = heap.pop();
    if (heap.length) {
      let i = 0;
      while (2 * i + 1 < heap.length) {
        let child = 2 * i + 1;
        if (child + 1 < heap.length && tupleOrder(heap[child + 1], heap[child]) < 0) ++child;
        if (tupleOrder(heap[child], last) >= 0) break;
        heap[i] = heap[child];
        i = child;
      }
      heap[i] = last;
    }
    return best;
  }

  function cartesianPool(tables, complete, offset, k) {
    // Pack the index tuple in mixed radix with the first index most
    // significant. Integer order is exactly lexicographic tuple order.
    const strides = Array(tables.length);
    let stride = 1n;
    for (let j = tables.length - 1; j >= 0; --j) {
      strides[j] = stride;
      stride *= BigInt(tables[j].length);
    }
    const pool = [], seen = new Set(), cap = Math.max(k * 8, 128);
    const indices = Array(tables.length).fill(0);
    const weighted = [], normalized = [];
    for (const [i, table] of tables.entries()) {
      if (table.some(([p]) => p !== 1)) {
        weighted.push(i);
        normalized[i] = table.map(([p]) => {
          const e = binaryExponent(p);
          return [ldexp(p, -e), e];
        });
      }
    }
    function priority(key, changed) {
      let prob = 1, power = 0;
      for (const j of weighted) {
        const w = normalized[j][indices[j] + Number(changed === j)];
        prob *= w[0];
        power += w[1];
        if (prob >= 2) { prob /= 2; ++power; }
      }
      return [-power, -prob, key];
    }
    const queue = [priority(0n, -1)];
    while (queue.length && pool.length < cap) {
      const [, , key] = heapPop(queue);
      let x = 0n, last = 0;
      for (let i = 0; i < tables.length; ++i) {
        indices[i] = Number((key / strides[i]) % BigInt(tables[i].length));
        if (indices[i]) last = i;
        x |= tables[i][indices[i]][1];
      }
      const word = complete(x ^ offset);
      if (!seen.has(word)) {
        seen.add(word);
        pool.push(word);
      }
      // Give every tuple one parent by decrementing its last nonzero
      // entry. Its parent must pop earlier (greater weight or smaller
      // tied tuple). The same heap order needs no set of all full tuples.
      for (let i = last; i < tables.length; ++i) {
        if (indices[i] + 1 >= tables[i].length) continue;
        const next = key + strides[i];
        heapPush(queue, priority(next, i));
      }
    }
    return pool;
  }

  function projectedCandidates(poly, requested, visibleMask, negative, buckets, pinned, refine) {
    const {blocks, pivots, complete} = buildBlocks(buckets, visibleMask);
    const k = pinned ? Math.max(requested, 16) : requested;
    const alternatives = pinned ? [] : null;
    const periods = poly.hidden ? Array.from(_output_periods(poly, alternatives, negative)) : [];
    const enoughTies = bit(periods.length) >= BigInt(k);
    const tables = [];
    let covered = 0n;
    for (const [sm, b] of blocks) {
      covered |= sm;
      const table = blockTable(sm, b, k);
      if (table.length) tables.push(table);
    }

    const independent = visibleMask & ~1n & ~_scope(pivots);
    const freeMask = independent & ~covered;
    const origin = pinned ? _output_offset(poly, independent) : 0n;
    const offset = origin & (freeMask >> 1n);
    const free = Array.from(_bits(freeMask >> 1n));
    const deferFree = pinned && tables.length > 0;
    if (!deferFree) {
      for (const b of free) tables.push([[1, 0n], [1, b]]);
    }

    let candidates = [];
    if (tables.length || pivots.length) {
      const pool = cartesianPool(tables, complete, offset, k);
      // Re-score every pooled word against every contracted output factor.
      const allItems = buckets.filter(b => _scope(b.keys()) & visibleMask)
        .map(b => Array.from(b, ([m, v]) => [m & visibleMask, v]));
      const rescored = [];
      for (const x of pool) {
        const zn = x << 1n;
        let amp = cone, power = 0;
        for (const items of allItems) {
          let acc = czero;
          for (const [m, v] of items) acc = parity(m & zn) ? csub(acc, v) : cadd(acc, v);
          amp = cmul(amp, acc);
          if (ceq(amp, czero)) break;
          const peak = Math.max(Math.abs(amp.real), Math.abs(amp.imag));
          if (peak > 2 ** 256 || peak < 2 ** -256) {
            const e = binaryExponent(peak);
            amp = complex(ldexp(amp.real, -e), ldexp(amp.imag, -e));
            power += 2 * e;
          }
        }
        const p = normSq(amp), e = binaryExponent(p);
        rescored.push([p ? power + e : -Infinity, ldexp(p, -e), x]);
      }
      rescored.sort((a, b) => compare(b[0], a[0]) || compare(b[1], a[1]));
      candidates = rescored.slice(0, k).map(([, , x]) => x);
      if (alternatives?.length) {
        candidates = _order_candidates(candidates, complete(origin), alternatives, covered >> 1n, enoughTies, k);
      }
      if (deferFree && !enoughTies) {
        const seen = new Set(candidates);
        const affine = complete(0n);
        for (let i = free.length - 1; i >= 0 && candidates.length < k; --i) {
          const delta = complete(free[i]) ^ affine;
          for (const x of candidates.slice()) {
            if (!seen.has(x ^ delta)) {
              candidates.push(x ^ delta);
              seen.add(x ^ delta);
              if (candidates.length === k) break;
            }
          }
        }
      }
      if (refine) candidates = refine(candidates, freeMask >> 1n, rescored, k);
    }
    if (!candidates.length) candidates = [0n];
    return {candidates, alternatives, periods, enoughTies, k};
  }

  const isPhase = first => first.startsWith("(1+exp(i*(") && first.endsWith(")))");
  function xor_to_z8(uMask, cb) {
    const sign = cb ? -1 : 1;
    const bits = Array.from(_bits(uMask));
    const out = cb ? [[0n, 1]] : [];
    for (const [i, b1] of bits.entries()) {
      out.push([b1, sign & 7]);
      for (let j = i + 1; j < bits.length; ++j) {
        out.push([b1 | bits[j], (-2 * sign) & 7]);
        for (let l = j + 1; l < bits.length; ++l) out.push([b1 | bits[j] | bits[l], 4]);
      }
    }
    return out;
  }

  // Algebraic readout ----------------------------------------------------
  // The one scoring route evaluates
  //
  //   Σ_u ω^P(u) ∏_j W_j(parity(mask_j & u)),    ω = exp(iπ/4).
  //
  // P is the Wid Z8 polynomial. A two-entry weight retains the *exact*
  // coefficient pair of a rotation whose ratio isn't an eighth root.
  // Z[ω] is closed under + and ×; ω⁴ = -1, √2 = ω - ω³. Converting
  // a coefficient from Wid's _Z and turning it by ω costs no rounding.
  class Cyclotomic {
    constructor(a, b, c, d, exponent = 0) {
      this.exponent = exponent;
      this.a = a;
      this.b = b;
      this.c = c;
      this.d = d;
    }
    static fromZ({a, b, c, d}) { return new Cyclotomic(a, b + d, c, d - b); }
    nonzero() { return Boolean(this.a || this.b || this.c || this.d); }
    equals(o) { return this.exponent === o.exponent && this.a === o.a && this.b === o.b && this.c === o.c && this.d === o.d; }
    add(o) {
      if (this.exponent > o.exponent) return o.add(this);
      const k = BigInt(o.exponent - this.exponent);
      return new Cyclotomic(this.a + (o.a << k), this.b + (o.b << k),
                            this.c + (o.c << k), this.d + (o.d << k), this.exponent);
    }
    sub(o) { return this.add(o.turn(4)); }

    turn(k) {
      const {a, b, c, d} = this;
      switch (k & 7) {
        case 0: return this;
        case 1: return new Cyclotomic(-d, a, b, c, this.exponent);
        case 2: return new Cyclotomic(-c, -d, a, b, this.exponent);
        case 3: return new Cyclotomic(-b, -c, -d, a, this.exponent);
        case 4: return new Cyclotomic(-a, -b, -c, -d, this.exponent);
        case 5: return new Cyclotomic(d, -a, -b, -c, this.exponent);
        case 6: return new Cyclotomic(c, d, -a, -b, this.exponent);
        case 7: return new Cyclotomic(b, c, d, -a, this.exponent);
      }
    }

    mul(o) {
      if (this === UNIT) return o;
      if (o === UNIT) return this;
      const {a, b, c, d} = this, {a: e, b: f, c: g, d: h} = o;
      return new Cyclotomic(a*e - b*h - c*g - d*f, a*f + b*e - c*h - d*g,
                            a*g + b*f + c*e - d*h, a*h + b*g + c*f + d*e, this.exponent + o.exponent);
    }

    // Convert only once, after the entire algebraic sum. When b and d
    // have different parity, multiply both sides of the quotient by 2.
    amplitude(denom, power) {
      power -= 2 * this.exponent;
      const {a, b, c, d} = this;
      if ((b - d) & 1n) return _z_to_complex(new _Z(2n*a, b-d, 2n*c, b+d), denom, power + 2);
      return _z_to_complex(new _Z(a, (b-d)/2n, c, (b+d)/2n), denom, power);
    }
    key() { return `${this.a},${this.b},${this.c},${this.d}`; }
  }

  const UNIT = Cyclotomic.fromZ(_ONE), NIL = Cyclotomic.fromZ(_ZERO);
  const TWO = UNIT.add(UNIT), ROOT2 = UNIT.turn(1).sub(UNIT.turn(3));

  function relativeTurn(a, b) {
    for (const k of [0, 4, 2, 6, 1, 7, 3, 5]) if (b.equals(a.turn(k))) return k;
    return -1;
  }

  // For f = Σ c_m [m·x]_2 (mod 8), Δ_a Δ_b Δ_c f = 4 T(a,b,c),
  // T = XOR_{odd c_m} m ⊗ m ⊗ m. A direction in the radical of T has
  // only even linear and 4-divisible pair coefficients in f. Find the
  // full radical without expanding a cubic polynomial. Repeated indices
  // matter: e.g. the third difference of f(x) = x need not vanish.
  function phaseSignature(masks) {
    const odd = new Set();
    for (const m of masks) if (m && !odd.delete(m)) odd.add(m);
    const diagonal = new Map();
    for (const m of odd) for (const u of _bits(m)) {
      diagonal.set(u, (diagonal.get(u) || 0n) ^ m);
    }
    // T(a,a,b) is bilinear in characteristic two. Its rows are also
    // rows of the full flattening. Stop once they span all odd masks.
    const span = linearBasis(odd), diag = linearBasis(diagonal.values());
    let rows = span;
    if (diag.length !== span.length) {
      const mixed = new Map();
      for (const m of odd) {
        let rest = m;
        for (const u of _bits(m)) {
          rest ^= u;
          for (const v of _bits(rest)) {
            const pair = u | v;
            mixed.set(pair, (mixed.get(pair) || 0n) ^ m);
          }
        }
      }
      const combined = linearBasis(diag.concat([...mixed.values()]));
      if (combined.length < span.length) rows = combined;
    }
    return {rows, rank: rows.length, diagonalRank: diag.length, odd: odd.size};
  }

  // Affine Gaussian elimination followed by the quadratic Gauss sum.
  // Keep arbitrary weights and the support of the third difference as
  // parameters. The remaining directions admit Dickson pair elimination
  // or an i-valued one-bit trace, even if every variable met a T gate.
  function reducePhaseProgram(poly, instructions, deltas, hidden = (bit(poly.hidden) - 1n) << BigInt(poly.n + 1)) {
    const visible = bit(poly.n + 1) - 1n;
    const basis = new Map(), checks = [];
    let free = hidden, protectedBits = 0n, twos = 0, roots = 0, planes = 0, constraints = 0;

    // A row is left · b = right · (1,x,t), where t names the new
    // independent parities. Reuse a pivot's bit position for its t.
    function bind(mask, protect) {
      let left = mask & hidden, right = mask & visible;
      while (left) {
        const u = left & -left, row = basis.get(u);
        if (!row) {
          free ^= u;
          if (protect) { protectedBits |= u; right ^= u; }
          basis.set(u, {left, right});
          return;
        }
        left ^= row.left;
        right ^= row.right;
      }
      if (!protect && right) checks.push(right);
    }
    function translate(mask) {
      let left = mask & hidden, right = mask & visible;
      while (left) {
        const u = left & -left, row = basis.get(u);
        if (row) { left ^= row.left; right ^= row.right; }
        else { left ^= u; right ^= u; }
      }
      return right;
    }
    for (const mask of deltas) bind(mask, false);
    const pivots = basis.size;
    const turns = new Map(), rest = [];
    let constant = 0;
    // Combine equal parities before classifying them. Two T phases
    // on the same parity, for instance, give one even turn.
    for (const op of instructions) {
      if (op[0] !== "phase") { rest.push(op); continue; }
      let [, m, c] = op;
      if (pivots) m = translate(m);
      if (m & 1n) { constant += c; c = -c; m ^= 1n; }
      if (m) turns.set(m, ((turns.get(m) || 0) + c) & 7);
    }
    const odd = [];
    for (const [m, c] of turns) if ((c & 1) && (m & hidden)) odd.push(m);
    // Include external bits here so that the symbolic result is correct
    // for every output y. A second pass can specialize them to one word.
    const signature = phaseSignature(odd);
    for (const m of signature.rows) bind(m & hidden, true);
    for (const [op, m] of rest) if (op === "weight") bind(m & hidden, true);
    // A full-rank set of protected parities leaves no quadratic direction.
    // Preserve the original sparse masks in this case.
    if (!free && !pivots) {
      return {instructions, checks, bits: Array.from(_bits(hidden)), pivots, twos, roots, planes, constraints};
    }

    const reduced = [], graph = new Map();
    for (const u of _bits(free)) graph.set(u, {c: 0, links: 0n, low: 0n});
    // For each free bit u keep c*u + 4*u*L, where L is an affine XOR
    // of its neighbours. Terms on external bits can pass straight through.
    function phase(m, c) {
      c &= 7;
      if (!m || !c) return;
      const external = m & ~free;
      if (external) reduced.push(["phase", external, c]);
      for (const u of _bits(m & free)) {
        const row = graph.get(u);
        row.c = (row.c + c) & 7;
        // The pair coefficient in a lifted XOR is -2*c. Add its
        // low two bits in parallel. All low bits must cancel on free
        // directions, leaving 4*u*L. Cubics cancel by construction.
        if (c & 1) {
          row.links ^= row.low & (m ^ u);
          row.low ^= m ^ u;
        }
        if (c & 2) row.links ^= m ^ u;
      }
    }
    function cz(a, b) {
      if ((a & ~free) && (b & ~free)) reduced.push(["cz", a & ~free, b & ~free]);
      for (const u of _bits(a & free)) graph.get(u).links ^= b;
      for (const u of _bits(b & free)) graph.get(u).links ^= a;
      for (const u of _bits(a & b & free)) graph.get(u).c ^= 4;
    }
    function take(u) {
      const row = graph.get(u);
      graph.delete(u);
      free ^= u;
      for (const v of _bits(row.links & free)) graph.get(v).links ^= u;
      return row;
    }
    for (const [m, c] of turns) if (c) phase(translate(m), c);
    for (const [op, m, a, b] of rest) {
      if (op === "cz") cz(translate(m), translate(a));
      else reduced.push([op, translate(m), a, b]);
    }
    for (const row of graph.values()) {
      if (row.low || (row.c & 1)) throw new Error("Non-quadratic direction in Gauss elimination");
    }
    while (free) {
      const {c, links} = take(free & -free);
      if (c & 2) {
        // 1 + i^s (-1)^L = √2 ω^s i^(-s L), s = ±1.
        const s = c === 2 ? 1 : -1;
        ++roots;
        constant += s;
        phase(links, -2 * s);
      } else {
        // 1 + (-1)^(L XOR c/4) = 2 [L = c/4].
        ++twos;
        const row = links ^ BigInt(c >> 2), candidates = row & free;
        if (candidates) {
          // Σ_{u,v} (-1)^(uv + uR + vS) = 2 (-1)^(RS).
          ++planes;
          const v = candidates & -candidates, sub = row ^ v;
          const other = take(v);
          phase(sub, other.c);
          cz(sub, other.links);
        } else if (row) { checks.push(row); ++constraints; }
      }
    }
    if (constant & 7) reduced.push(["phase", 1n, constant & 7]);
    // A quadratic sum can constrain a formerly protected parity. Solve
    // that constraint once as well. Every pass removes at least one bit.
    if (checks.some(m => m & protectedBits)) {
      const next = reducePhaseProgram(poly, reduced, checks, protectedBits);
      next.twos += twos;
      next.roots += roots;
      next.pivots += pivots;
      next.planes += planes;
      next.constraints += constraints;
      return next;
    }
    return {instructions: reduced, checks, bits: Array.from(_bits(protectedBits)), pivots, twos, roots, planes, constraints};
  }

  // Pivot on the lowest bit, so enumerating the free bits in ascending
  // order gives the lowest accepted words even when checks overlap.
  function supportedWords(n, checks, count) {
    const rows = new Map();
    let free = bit(n + 1) - 2n;
    for (let row of checks) {
      while (row > 1n) {
        const mask = row & ~1n, pivot = mask & -mask;
        if (rows.has(pivot)) row ^= rows.get(pivot);
        else { rows.set(pivot, row); free ^= pivot; break; }
      }
      if (row === 1n) return [];
    }
    const pivots = [...rows].sort(([a], [b]) => compare(b, a));
    const out = [];
    for (let i = 0; i < count; ++i) {
      let word = 1n, code = BigInt(i), rest = free;
      while (code && rest) {
        const u = rest & -rest;
        if (code & 1n) word |= u;
        code >>= 1n;
        rest ^= u;
      }
      if (code) break;
      for (const [u, row] of pivots) if (parity(word & row)) word |= u;
      out.push(word >> 1n);
    }
    return out;
  }

  // The coefficients of 1, ω, i, ω³ already combine opposite phases.
  // Compute the norm in Z[√2] before converting either component to a
  // display number. This keeps exact ties, cancellations and tiny scores.
  function surdValue(a, b, exponent) {
    if (!a && !b) return 0;
    const [mant, exp] = _scaled(a, b);
    return exp - exponent < -1021
      ? Decimal.fromFloat(mant).mul(Decimal.power2(exp - exponent))
      : ldexp(mant, exp - exponent);
  }

  // ζ = exp(iπ/8). Only a global unit of ζ can remain outside Z[ω].
  const zetaNumerator = UNIT.add(UNIT.turn(1));
  const zetaNorm = new _Z(2n, 1n);
  function phaseResult(value, power, zeta = false) {
    const {a, b, c, d} = value;
    const rotated = zeta && value.mul(zetaNumerator).amplitude(zetaNorm, power);
    power -= 2 * value.exponent;
    let whole = a*a + b*b + c*c + d*d;
    let root = a*b + b*c + c*d - d*a;
    let exponent = power;
    const reduced = whole | absInt(root);
    if (reduced) {
      const shift = indexOfBit(reduced & -reduced);
      whole >>= BigInt(shift);
      root >>= BigInt(shift);
      exponent -= shift;
    } else exponent = 0;
    const shift = Math.floor(power / 2) + 1;
    const component = (x, y) => (power & 1) ? surdValue(y, x, shift) : surdValue(2n*x, y, shift);
    let real = rotated ? rotated.real : component(a, b - d);
    let imag = rotated ? rotated.imag : component(c, b + d);
    const score = surdValue(whole, root, exponent);
    if ([score, real, imag].some(v => v instanceof Decimal)) {
      real = Decimal.fromFloat(real);
      imag = Decimal.fromFloat(imag);
    }
    return Object.freeze({real, imag, score, exact: Object.freeze({
      coefficients: Object.freeze([a, b, c, d]), power, whole, root, exponent, zeta,
    })});
  }

  function checkIterations(k) {
    if (!Number.isSafeInteger(k) || k < 0) throw new RangeError("Expected a nonnegative integer Grover step count");
  }

  // Let t = 2-4p for the probability p of the ONE marked address.
  // B_0=0, B_1=1, B_{k+1}=t B_k-B_{k-1}.  The marked multiplier
  // is B_{k+1}+B_k and the unmarked multiplier is B_{k+1}-B_k.
  // Fast doubling computes both in the original coefficient ring.
  // This also covers p=0, p=1 and negative (phase-reversing) gains.
  function groverGain(t, one, minus, k, marked) {
    function pair(j) {
      if (j === 1) return [one, t];
      const [a, b] = pair(Math.floor(j / 2));
      const even = a.mul(b.add(b).add(minus.mul(t).mul(a)));
      const odd = b.mul(b).add(minus.mul(a).mul(a));
      return j % 2 ? [odd, t.mul(odd).add(minus.mul(even))] : [even, odd];
    }
    const [a, b] = pair(k);
    return b.add(marked ? a : minus.mul(a));
  }

  function groverOutput(z, target, marked, k) {
    checkIterations(k);
    if (!k) return z;
    if (z.exact && target.exact) {
      const {coefficients, power, zeta} = z.exact;
      const {whole, root, exponent} = target.exact;
      // √2 = ω - ω³. Retain the sign and complex phase, including ζ.
      const p4 = new Cyclotomic(whole, root, 0n, -root, 2 - exponent);
      const gain = groverGain(TWO.sub(p4), UNIT, UNIT.turn(4), k, marked);
      return phaseResult(new Cyclotomic(...coefficients).mul(gain), power, zeta);
    }
    const p = probability(target);
    if (p instanceof Decimal || z.real instanceof Decimal) {
      const t = new Decimal(2n).add(new Decimal(-4n).mul(Decimal.fromFloat(p)));
      const gain = groverGain(t, new Decimal(1n), new Decimal(-1n), k, marked);
      return complex(Decimal.fromFloat(z.real).mul(gain), Decimal.fromFloat(z.imag).mul(gain));
    }
    let gain = (marked ? 3 : 1) - 4*p;
    if (k > 1) {
      // Evaluate around the nearer endpoint to avoid dividing by zero.
      const s = Math.sqrt(Math.min(1, Math.max(0, marked ? p : 1 - p)));
      gain = s ? Math.sin((2*k + 1)*Math.asin(s)) / s : 2*k + 1;
      if (!marked && k % 2) gain = -gain;
    }
    return complex(gain*z.real, gain*z.imag);
  }

  function groverStep(z, iterations = 1) {
    return groverOutput(z, z, true, iterations);
  }

  function groverExpression(address, iterations = 1) {
    checkIterations(iterations);
    const a = `A(${address})`;
    if (!iterations) return `G₀(${address}) = ${a}`;
    if (iterations === 1) return `G(${address}) = (3 - 4 |${a}|²) ${a}`;
    return `G_${iterations}(${address}) = R_${iterations} ${a},  p = |${a}|²\n` +
      "R_0 = 1,  R_1 = 3 - 4p,  R_(j+1) = (2 - 4p) R_j - R_(j-1)";
  }

  // Emit a logical gate on q in flat OpenQASM 3, preserving global phase.
  function qasmGate([op, qs, angle], inverse = false) {
    if (op === "barrier" || op === "id") return [];
    if (inverse) {
      op = adjoint[op] ?? op;
      if (angle !== null) angle = inverseAngle(angle);
    }
    const args = qs.map(j => `q[${j}]`).join(", "), t = `q[${qs.at(-1)}]`;
    if (op === "rzz") return [`cx ${args};`, `rz(${angle}) ${t};`, `cx ${args};`];
    if (op === "ccz") return [`h ${t};`, `ccx ${args};`, `h ${t};`];
    if (op === "sxdg") return [`sx ${t};`, `x ${t};`];
    if (op === "cu1") op = "cp";
    if (op === "u1") op = "p";
    return [op + (angle === null ? "" : "(" + angle + ")") + " " + args + ";"];
  }

  // Materialize one amplified circuit for an independent run. The exported
  // circuit starts at zero, including the clean scratch for both reflections.
  function groverQasm(source, address, start = 0n, iterations = 1) {
    const [n, gates] = _parse(source);
    checkIterations(iterations);
    address = checkedAddress(n, address);
    start = checkedAddress(n, start);
    const q = j => "q[" + j + "]", tmp = j => "aux[" + j + "]";
    const lines = ["OPENQASM 3.0;", 'include "stdgates.inc";', "",
      "// " + (iterations === 1 ? "One Grover step" : iterations + " Grover steps") +
        " marking " + address + ". Run from zero.",
      "qubit[" + n + "] q;"];
    if (iterations && n > 3) lines.push("qubit[" + (n - 3) + "] aux;");
    lines.push("bit[" + n + "] c;");
    function reflect(x) {
      const invert = [], tree = [];
      for (let j = 0; j < n; ++j) if (!(bit(j) & x)) invert.push("x " + q(j) + ";");
      for (let j = 0; j < n - 3; ++j) {
        tree.push("ccx " + (j ? tmp(j - 1) : q(0)) + ", " + q(j + 1) + ", " + tmp(j) + ";");
      }
      lines.push(...invert, ...tree);
      if (n === 1) lines.push("z q[0];");
      else if (n === 2) lines.push("cz q[0], q[1];");
      else {
        const t = q(n-1), a = n > 3 ? tmp(n-4) : q(0);
        lines.push("h " + t + ";", "ccx " + a + ", " + q(n-2) + ", " + t + ";", "h " + t + ";");
      }
      lines.push(...tree.reverse(), ...invert.reverse());
    }
    lines.push("", "// Prepare U|s>");
    for (const u of _bits(start)) lines.push("x " + q(indexOfBit(u)) + ";");
    for (const gate of gates) lines.push(...qasmGate(gate));
    const preparation = lines.join("\n") + "\n";
    lines.length = 0;
    lines.push("", "// Mark the selected address");
    reflect(address);
    lines.push("", "// Apply U dagger");
    for (let i = gates.length - 1; i >= 0; --i) lines.push(...qasmGate(gates[i], true));
    lines.push("", "// Reflect about |s>, including the overall minus sign");
    reflect(start);
    lines.push("x q[0];", "z q[0];", "x q[0];", "z q[0];", "", "// Apply U");
    for (const gate of gates) lines.push(...qasmGate(gate));
    return preparation + (lines.join("\n") + "\n").repeat(iterations) + "c = measure q;\n";
  }

  // Recognize a clean amplified circuit from the actual gates, even with
  // all export comments removed. The CCX ladders and their reversals,
  // the basis preparations, U dagger, the global minus and every copy
  // of U must match. On any discrepancy use ordinary circuit evaluation.
  function matchAmplification(width, gates) {
    const n = width <= 3 ? width : (width + 3) / 2;
    if (!Number.isInteger(n) || !gates.some(([op]) => op === "z")) return null;
    const ops = gates.filter(([op]) => op !== "barrier" && op !== "id");
    const key = ([name, qs, theta]) => name + ":" + qs.join(",") + (theta ? "/" + theta.replace(/^\+/, "") : "");
    const keys = ops.map(key);
    const matches = (i, pattern) => i >= 0 && pattern.every((g, j) => keys[i+j] === g);
    const minus = ["x:0", "z:0", "x:0", "z:0"];
    if (!keys.some((g, i) => g === "x:0" && matches(i, minus))) return null;
    const ladder = [];
    for (let j = 0; j < n - 3; ++j) ladder.push(`ccx:${j ? n+j-1 : 0},${j+1},${n+j}`);
    const h = "h:" + (n-1);
    const core = n === 1 ? ["z:0"] : n === 2 ? ["cz:0,1"] :
      [...ladder, h, `ccx:${n > 3 ? 2*n-4 : 0},${n-2},${n-1}`, h, ...ladder.reverse()];
    const len = core.length, full = bit(n)-1n;
    function reflected(i, count) {
      let word = full, last = -1;
      for (let j = 0; j < count; ++j) {
        const at = i-count+j, q = ops[at]?.[1][0];
        if (!(q > last && q < n) || keys[at] !== "x:" + q || keys[at] !== keys[i+len+count-1-j]) return null;
        last = q;
        word ^= bit(q);
      }
      return word;
    }
    // The exporter writes SX† as SX X. Normalise consecutive powers
    // of SX before comparing the emitted inverse to the reversed U.
    function canonical(list, inverse) {
      const powers = ["", "sx", "x", "sxdg"], out = [];
      for (const [op, qs, theta] of list) {
        const r = powers.indexOf(op);
        if (r > 0) {
          const q = ":" + qs[0], prev = powers.findIndex(p => p + q === out.at(-1));
          if (prev > 0) out.pop();
          const power = (Math.max(0, prev) + (inverse ? -r : r)) & 3;
          if (power) out.push(powers[power] + q);
        } else {
          const arg = inverse && theta ? inverseAngle(theta) : theta;
          out.push(key([inverse ? adjoint[op] ?? op : op, qs, arg]));
        }
      }
      return out.join(" ");
    }
    const cores = [];
    for (let i = 0; i < keys.length; ++i) {
      if (matches(i, core)) {
        cores.push(i);
        i += len - 1;
        if (n > 3 && cores.length === 2) break;
      }
    }
    for (const b of cores) {
      for (let r = 0; r <= n; ++r) {
        if (!matches(b+len+r, minus)) continue;
        const start = reflected(b, r);
        if (start === null || !matches(0, Array.from(_bits(start), u => "x:" + indexOfBit(u)))) continue;
        const prep = n-r, end = b+len+r+minus.length, period = end-prep;
        if (period <= 0) continue;
        // U is the suffix after the last complete iteration.
        const iterations = Math.floor((ops.length - prep) / period);
        const left = ops.length - iterations*period;
        if (!iterations || left < prep) continue;
        const a = cores.find(i => i >= left && i <= left+n && i+len <= b-r);
        if (a === undefined) continue;
        const marked = reflected(a, a-left);
        if (marked === null || a+len+(a-left) > b-r) continue;
        const forward = ops.slice(prep, left);
        if (forward.some(([, qs]) => qs.some(q => q >= n))) continue;
        const inverse = ops.slice(a+len+(a-left), b-r);
        if (canonical(forward.slice().reverse(), true) !== canonical(inverse, false)) continue;
        // From the second U onwards the whole sequence is periodic.
        if (keys.slice(end).some((g, i) => g !== keys[prep+i])) continue;
        return {n, gates: forward, start, marked, iterations};
      }
    }
    return null;
  }

  // Collapse U (O_y U† R_s U)^k to the preparation and two scalar
  // multipliers. Only the target equation is shared across output rows.
  function amplificationReader(poly, {n, gates, start, marked, iterations}, options) {
    const base = compileGates(n, gates, start).poly;
    const {evaluate, project} = prepareReader(base, options);
    const summary = Object.freeze({...evaluate.summary, method: "amplification",
      data: n, ancillas: poly.n - n, hidden: poly.hidden, baseHidden: base.hidden, marked, iterations});
    let target;
    function contract(address) {
      if (address >= bit(n)) {
        return scalarEquation(address, NIL, [], {...summary, power: 0, zeta: false, weighted: false}, _ONE, "", {});
      }
      target ??= evaluate.contract(marked);
      const hit = address === marked;
      const row = hit ? target : evaluate.contract(address);
      const both = !hit && !target.summary.closed;
      const stats = Object.freeze({...summary, closed: target.summary.closed && row.summary.closed,
        signs: row.summary.signs + (both ? target.summary.signs : 0),
        functions: row.summary.functions + (both ? target.summary.functions : 0),
        width: Math.max(target.summary.width, row.summary.width)});
      const combine = (t, z) => scored(groverOutput(z, t, hit, iterations));
      const z = row.oneShot(), t = target.oneShot();
      let solution = z && z.exact?.whole === 0n ? z : z && t ? combine(t, z) : null;
      const oneShot = () => solution;
      function solve() { return solution ??= combine(target.solve(), row.solve()); }
      async function solveAsync(run) {
        return solution ??= combine(await target.solveAsync(run), await row.solveAsync(run));
      }
      function workEstimate() {
        return (target.oneShot() ? 0n : target.workEstimate()) + (hit || row.oneShot() ? 0n : row.workEstimate());
      }
      function toString() {
        // Scope each copy of F and W to its own definition of B.
        const term = e => "Definition of B(" + e.address + ") with local symbols\n" +
          e.toString().replace(/^A\(/, "B(");
        const factor = hit ? "3" : "1";
        const first = iterations === 1 ? `(${factor} - 4p)` : "R_" + iterations;
        const out = [`A(${address}) = ${first} * B(${address})`, `p = |B(${marked})|²`];
        if (iterations > 1) out.push(`R_0 = 1, R_1 = ${factor} - 4p, R_(j+1) = (2 - 4p) R_j - R_(j-1)`);
        out.push("", term(target));
        if (!hit) out.push("", term(row));
        return out.join("\n");
      }
      function grover(k = 1) {
        const z = oneShot();
        return {expression: groverExpression(address, k), amplitude: z ? groverStep(z, k) : null};
      }
      return Object.freeze({address, summary: stats, oneShot, solve, solveAsync, workEstimate, grover, toString});
    }
    const read = x => contract(x).solve();
    read.summary = summary;
    read.contract = contract;
    read.support = k => unique([marked, ...project(k)]).slice(0, k);
    return read;
  }

  // Reduced ordered Boolean decision diagram. An interned node represents
  // a Boolean function on every data word. Equality proves that a workspace
  // bit was restored even when the oracle used many reversible gates.
  function oracleDiagram(data, limit) {
    const nodes = [{level: -1, count: 0n}, {level: -1, count: 1n}];
    const unique = new Map(), cache = new Map();
    function count(id, width = data.length) {
      const u = nodes[id];
      return u.count << BigInt(width - u.level - 1);
    }
    function node(level, lo, hi) {
      if (lo === hi) return lo;
      const key = level + "," + lo + "," + hi;
      if (unique.has(key)) return unique.get(key);
      if (nodes.length >= 100000) throw limit;
      const id = nodes.length;
      nodes.push({level, lo, hi, count: count(lo, level) + count(hi, level)});
      unique.set(key, id);
      return id;
    }
    function combine(x, y, xor) {
      if (x > y) [x, y] = [y, x];
      if (!x) return xor ? y : 0;
      if (x === y) return xor ? 0 : x;
      if (!xor && x === 1) return y;
      const key = (x * 100000 + y) * 2 + Number(xor);
      if (cache.has(key)) return cache.get(key);
      const a = nodes[x], b = nodes[y], level = Math.max(a.level, b.level);
      const branch = name => combine(a.level === level ? a[name] : x,
        b.level === level ? b[name] : y, xor);
      const result = node(level, branch("lo"), branch("hi"));
      if (cache.size >= 400000) throw limit;
      cache.set(key, result);
      return result;
    }
    function test(id, x) {
      while (id > 1) {
        const u = nodes[id];
        id = x & bit(data[u.level]) ? u.hi : u.lo;
      }
      return id;
    }
    function words(id, fixed, k) {
      const result = [];
      function visit(i, p, x) {
        if (!p || result.length >= k) return;
        if (i < 0) { result.push(x); return; }
        const u = nodes[p];
        visit(i - 1, i === u.level ? u.lo : p, x);
        visit(i - 1, i === u.level ? u.hi : p, x | bit(data[i]));
      }
      visit(data.length - 1, id, fixed);
      return result;
    }
    return {count, words, test, variable: i => node(i, 0, 1),
      xor: (x, y) => combine(x, y, true), and: (x, y) => combine(x, y, false)};
  }

  // A diffusion layer may be written H0 X0 H1 X1 ... (and X0 H0 X1 H1
  // on the way out). Commute only disjoint pairs, on a private gate list.
  function groupReflectionLayers(ops) {
    for (let i = 0; i + 3 < ops.length; ++i) {
      const a = ops[i][0], b = ops[i + 1][0];
      if (!(a === "h" && b === "x" || a === "x" && b === "h")) continue;
      const seen = new Set(), second = [];
      let j = i;
      while (ops[j]?.[0] === a && ops[j + 1]?.[0] === b) {
        const q = ops[j][1][0];
        if (q !== ops[j + 1][1][0] || seen.has(q)) break;
        seen.add(q);
        ops[i + second.length] = ops[j];
        second.push(ops[j + 1]);
        j += 2;
      }
      if (second.length < 2) continue;
      for (let k = 0; k < second.length; ++k) ops[i + second.length + k] = second[k];
      i = j - 1;
    }
  }

  // Exact 1-qubit Clifford action in Z[ω] / 2^(pow/2) for verifying phase-kickback preparation & cleanup:
  function applyKickbackClifford(state, op) {
    let {c0, c1, pow} = state;
    if (op === "x") [c0, c1] = [c1, c0];
    else if (op === "z") c1 = c1.turn(4);
    else if (op === "y") [c0, c1] = [c1.turn(6), c0.turn(2)];
    else if (op === "s") c1 = c1.turn(2);
    else if (op === "sdg") c1 = c1.turn(6);
    else if (op === "h") { [c0, c1] = [c0.add(c1), c0.sub(c1)]; pow += 1; }
    else return null;
    // Cancel common factors of 2 whenever pow >= 2 and all 8 cyclotomic integer entries are even:
    const evenCyc = z => !(z.a & 1n) && !(z.b & 1n) && !(z.c & 1n) && !(z.d & 1n);
    const halfCyc = z => new Cyclotomic(z.a >> 1n, z.b >> 1n, z.c >> 1n, z.d >> 1n, z.exponent);
    while (pow >= 2 && evenCyc(c0) && evenCyc(c1)) {
      c0 = halfCyc(c0);
      c1 = halfCyc(c1);
      pow -= 2;
    }
    return {c0, c1, pow};
  }

  // Verify H(data) [ O H(data) R_0 H(data) ]^k before CCX decomposition.
  // Both O and R_0 must restore all workspace and preserve any kickback state
  // (including kickback ancillas prepared before/after H(data) and cleaned up at readout).
  function groverReader(poly, gates, start) {
    const rawOps = gates.filter(([op]) => op !== "barrier" && op !== "id");
    if (!rawOps.length) return null;
    const limit = {};

    function tryWithKickback(opsIn, extKickback = undefined, kbEndState = null) {
      const ops = opsIn.slice();
      if (ops[0]?.[0] !== "h" || ops.at(-1)?.[0] !== "h") return null;
      groupReflectionLayers(ops);
      let size = 0;
      while (ops.at(-1 - size)?.[0] === "h") ++size;

      function recognize(n) {
        if (n < 1 || n > 1024 || ops.length < 3*n + 2) return null;
        const data = ops.slice(-n).map(([, [q]]) => q).sort((a, b) => a - b);
        const mask = data.reduce((s, q) => s | bit(q), 0n);
        if (bitCount(mask) !== n || (mask & start)) return null;
        if (extKickback !== undefined && (bit(extKickback) & mask)) return null;
        let pos = 0;
        function layer() {
          let rest = mask;
          for (let j = 0; j < n; ++j) {
            const gate = ops[pos + j];
            if (gate?.[0] !== "h") return false;
            rest ^= bit(gate[1][0]);
          }
          if (rest) return false;
          pos += n;
          return true;
        }
        if (!layer()) return null;
        let kickback = extKickback, flag = 0n;
        let kbC0 = UNIT, kbC1 = NIL, kbPow = 0;
        if (kickback !== undefined && kbEndState) {
          kbC0 = kbEndState.c0; kbC1 = kbEndState.c1; kbPow = kbEndState.pow;
          if (kbC0.nonzero() && kbC1.nonzero()) flag = bit(kickback);
        } else if (kickback === undefined && ops[pos]?.[0] === "x" && ops[pos + 1]?.[0] === "h") {
          const q = ops[pos][1][0];
          if (ops[pos + 1][1][0] === q && !(bit(q) & (mask | start)) &&
              ops.slice(pos + 2).every(([op, qs]) => !qs.includes(q) ||
                (qs.at(-1) === q && ["x", "cx", "ccx"].includes(op)))) {
            kickback = q;
            flag = bit(q);
            kbC0 = UNIT; kbC1 = UNIT.turn(4); kbPow = 1;
            pos += 2;
          }
        }
        const bdd = oracleDiagram(data, limit), {and, xor} = bdd;
        const initial = Array.from({length: poly.n}, (_, i) =>
          i === kickback ? 0 : Number(Boolean(start & bit(i))));
        let zero = 1;
        for (const [j, q] of data.entries()) {
          initial[q] = bdd.variable(j);
          zero = and(zero, xor(1, initial[q]));
        }
        let global = 0;
        function block() {
          const wire = initial.slice(), phase = [0, 0, 0], hadamard = new Set();
          function turn(control, k) {
            for (let i = 0; i < 3; ++i) if (k & (1 << i)) {
              let carry = control;
              for (let j = i; j < 3 && carry; ++j) {
                const a = phase[j];
                phase[j] = xor(a, carry);
                carry = and(a, carry);
              }
            }
          }
          const from = pos;
          while (pos < ops.length) {
            const [op, qs, angle] = ops[pos];
            const t = qs.at(-1), a = wire[t];
            if (op === "h") {
              if (!hadamard.size && layer()) {
                if (pos - n === from || wire.some((w, q) => w !== initial[q])) return null;
                if (phase[0] > 1 || phase[1] > 1) return null;
                global += 2 * phase[0] + 4 * phase[1];
                return phase[2];
              }
              if (!hadamard.delete(t)) hadamard.add(t);
            } else {
              if (qs.slice(0, -1).some(q => hadamard.has(q))) return null;
              const control = qs.slice(0, -1).reduce((p, q) => and(p, wire[q]), 1);
              if (op === "x" || op === "cx" || op === "ccx") {
                if (t === kickback) turn(control, 4);
                else if (hadamard.has(t)) turn(and(control, a), 4);
                else wire[t] = xor(a, control);
              } else if (hadamard.has(t)) return null;
              else if (op === "z" || op === "cz" || op === "ccz") turn(and(control, a), 4);
              else if (op === "swap" || op === "cswap") {
                const q = qs.at(-2);
                const change = and(op === "swap" ? 1 : wire[qs[0]], xor(wire[q], a));
                wire[q] = xor(wire[q], change);
                wire[t] = xor(a, change);
              } else if (Object.hasOwn(_PHASES, op) || ["p","u1","cp","cu1","rz","rzz"].includes(op)) {
                const info = {};
                _rotation(_PHASES[op] ?? angle, info);
                if (info.turns === undefined) return null;
                if (op === "rz" || op === "rzz") global -= info.turns;
                turn(op === "rzz" ? xor(control, a) : and(control, a), info.turns);
              } else return null;
            }
            ++pos;
          }
          return null;
        }
        let oracle = null, iterations = 0;
        while (pos < ops.length) {
          const phase = block();
          if (phase === null) return null;
          if (oracle === null) oracle = phase;
          if (phase !== oracle) {
            if (phase !== xor(oracle, 1)) return null;
            global += 8;
          }
          const reflection = block();
          if (reflection === zero) global += 8;
          else if (reflection !== xor(zero, 1)) return null;
          ++iterations;
        }
        if (!iterations) return null;
        const N = bit(n), M = bdd.count(oracle);
        const multiply = ([a,b,c,d], [e,f,g,h]) =>
          [a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h];
        let matrix = [N-2n*M, -2n*M, 2n*(N-M), N-2n*M], row = [1n,0n,0n,1n];
        for (let k = iterations; k; k = Math.floor(k/2)) {
          if (k % 2) row = multiply(row, matrix);
          if (k > 1) matrix = multiply(matrix, matrix);
        }
        let nums = [row[0] + row[1], row[2] + row[3]];
        const both = absInt(nums[0]) | absInt(nums[1]);
        const shift = indexOfBit(both & -both);
        nums = nums.map(v => v >> BigInt(shift));
        const hasKb = kickback !== undefined ? 1 : 0;
        const power = (2*iterations + 1)*n - 2*shift + kbPow, zeta = Boolean(global & 1);
        const summary = Object.freeze({method: "grover", closed: true, hidden: poly.hidden, remaining: 0,
          data: n, ancillas: poly.n - n - hasKb, kickback, marked: M, iterations, global: global & 15, power, zeta, weighted: false});
        const baseCoeffs = nums.map(v => new Cyclotomic(v, 0n, 0n, 0n).turn(global >> 1));
        let fixedOut = start;
        let coeffs;
        if (kickback !== undefined) {
          fixedOut &= ~bit(kickback);
          if (flag) {
            coeffs = [...baseCoeffs.map(z => z.mul(kbC0)), ...baseCoeffs.map(z => z.mul(kbC1))];
          } else if (kbC1.nonzero()) {
            fixedOut |= bit(kickback);
            coeffs = baseCoeffs.map(z => z.mul(kbC1));
          } else {
            coeffs = baseCoeffs.map(z => z.mul(kbC0));
          }
        } else {
          coeffs = baseCoeffs;
        }
        const which = x => (x & ~(mask | flag)) !== fixedOut ? -1 : bdd.test(oracle, x) + (flag && (x & flag) ? 2 : 0);
        const values = coeffs.map(z => phaseResult(z, power, zeta)), outside = phaseResult(NIL, 0);
        const read = x => values[which(x)] ?? outside;
        read.score = x => read(x).score;
        read.summary = summary;
        read.contract = x => {
          const i = which(x);
          return scalarEquation(x, coeffs[i] ?? NIL, [], summary, _ONE, "", {}, values[i] ?? outside);
        };
        const complement = xor(oracle, 1);
        function words(id, k) {
          const xs = bdd.words(id, fixedOut, k);
          return flag ? xs.concat(xs.map(x => x | flag)).sort(compare).slice(0, k) : xs;
        }
        read.support = k => {
          const diff = compare(absInt(nums[1]), absInt(nums[0]));
          if (!diff) return words(1, k);
          const high = diff > 0 ? oracle : complement;
          const low = diff > 0 ? complement : oracle;
          const list = words(high, k);
          return list.concat(words(low, k - list.length));
        };
        return read;
      }
      return recognize(size) || recognize(size - 1);
    }

    try {
      const direct = tryWithKickback(rawOps);
      if (direct) return direct;

      // Detect a dedicated phase-kickback ancilla wire prepared into ±|−⟩ before the first multi-qubit gate
      // and optionally cleaned up by 1-qubit Cliffords after the last multi-qubit gate:
      let first2 = -1, last2 = -1;
      for (let i = 0; i < rawOps.length; ++i) {
        if (rawOps[i][1].length > 1) {
          if (first2 < 0) first2 = i;
          last2 = i;
        }
      }
      if (first2 >= 0) {
        const candKbs = new Set();
        for (let i = first2; i <= last2; ++i) {
          const [op, qs] = rawOps[i];
          if (qs.length > 1 && (op === "cx" || op === "ccx")) candKbs.add(qs.at(-1));
        }
        for (const kb of candKbs) {
          let validBody = true;
          for (let i = first2; i <= last2; ++i) {
            const [op, qs] = rawOps[i];
            if (qs.includes(kb) && !(qs.at(-1) === kb && (op === "x" || op === "cx" || op === "ccx"))) {
              validBody = false; break;
            }
          }
          if (!validBody) continue;
          const b0 = (start & bit(kb)) ? 1 : 0;
          let st = {c0: b0 ? NIL : UNIT, c1: b0 ? UNIT : NIL, pow: 0};
          for (let i = 0; i < first2 && st; ++i) {
            const [op, qs, ang] = rawOps[i];
            if (qs[0] === kb) st = ang === null ? applyKickbackClifford(st, op) : null;
          }
          // Must enter the multi-qubit body in an exact eigenstate proportional to |−⟩ (c1 === -c0):
          if (!st || !st.c0.nonzero() || !st.c1.equals(st.c0.turn(4))) continue;
          for (let i = last2 + 1; i < rawOps.length && st; ++i) {
            const [op, qs, ang] = rawOps[i];
            if (qs[0] === kb) st = ang === null ? applyKickbackClifford(st, op) : null;
          }
          if (!st) continue;
          const stripped = rawOps.filter((_, i) => !((i < first2 || i > last2) && rawOps[i][1][0] === kb));
          const found = tryWithKickback(stripped, kb, st);
          if (found) return found;
        }
      }
      return null;
    } catch (e) { if (e === limit) return null; throw e; }
  }

  // Direct Oracle --------------------------------------------------------
  // Keep a Clifford reference state and complex coefficients for its Pauli
  // translates. In the reference state each supported word has magnitude
  // 2^(-rank/2). A stabilizer i^k X^x Z^z gives the phase change from y to
  // y XOR x as i^k (-1)^(z.y). Keep one nonzero word to fix global phase.
  const lowBit = x => x & -x;

  function parity32(x) {
    x ^= x >>> 16;
    x ^= x >>> 8;
    x ^= x >>> 4;
    return (0x6996 >>> (x & 15)) & 1;
  }

  function signalParity(mask) {
    let x = 0;
    for (; mask; mask >>= 32n) x ^= Number(mask & 0xffffffffn);
    return parity32(x);
  }

  // A column is a bitset of rotation indices, independent of the number
  // of physical wires. P[j] contains exactly i < j with g_j.f_i = 1.
  // Packed Uint32Array word columns avoid quadratic multi-kilobyte BigInt XOR churn.
  function phaseColumns(ops, key) {
    const Wo = Math.max(1, (ops.length + 31) >>> 5);
    const wordCols = new Map();
    for (let j = 0; j < ops.length; ++j) {
      const jw = j >>> 5, jm = (1 << (j & 31)) >>> 0;
      let mask = ops[j][key];
      for (let base = 0; mask; base += 32, mask >>= 32n) {
        let v = Number(mask & 0xffffffffn) >>> 0;
        while (v) {
          const qb = base + 31 - Math.clz32(v & -v);
          let col = wordCols.get(qb);
          if (!col) { col = new Uint32Array(Wo); wordCols.set(qb, col); }
          col[jw] |= jm;
          v &= v - 1;
        }
      }
    }
    let columnsCache = null;
    const scratch = new Uint32Array(Wo);
    function projectWords(mask, dst) {
      dst.fill(0);
      for (let base = 0; mask; base += 32, mask >>= 32n) {
        let v = Number(mask & 0xffffffffn) >>> 0;
        while (v) {
          const col = wordCols.get(base + 31 - Math.clz32(v & -v));
          if (col) for (let w = 0; w < Wo; ++w) dst[w] ^= col[w];
          v &= v - 1;
        }
      }
      return dst;
    }
    function project(mask) {
      projectWords(mask, scratch);
      return wordsToBigInt(scratch, 0, Wo);
    }
    return {
      Wo,
      projectWords,
      get columns() {
        if (!columnsCache) {
          columnsCache = new Map();
          for (const [qb, col] of wordCols) columnsCache.set(bit(qb), wordsToBigInt(col, 0, Wo));
        }
        return columnsCache;
      },
      project,
    };
  }

  // Scan machine words without narrowing the mask itself to 32 bits.
  function* phaseIndices(mask) {
    for (let base = 0; mask; base += 32, mask >>= 32n) {
      for (let v = Number(mask & 0xffffffffn); v; v &= v-1) {
        yield base + 31 - Math.clz32(v & -v);
      }
    }
  }

  // A lazy evaluator for a complete exported equation, including rows
  // outside any estimate. The two linear masks encode powers of i. Pair
  // signs and negative sine weights each contribute an extra half turn.
  function oraclePhasePolynomial(eq) {
    let odd = 0n, high = 0n, negative = 0n;
    const ops = eq.rotations.map(({f,g,l,theta}, j) => {
      if (l & 1) odd |= bit(j);
      if (l & 2) high |= bit(j);
      if (theta < 0) negative |= bit(j);
      return {x:BigInt(f), z:BigInt(g)};
    });
    const {columns, project} = phaseColumns(ops, "x");
    const tests = [..._bits(BigInt(eq.constraintMask))].map(p =>
      [columns.get(p) || 0n, Number(Boolean(BigInt(eq.target) & p))]);
    const rows = [];
    function row(j) {
      if (!Number.isSafeInteger(j) || j < 0 || j >= ops.length) throw new RangeError("Invalid phase row");
      return rows[j] ??= project(ops[j].z) & (bit(j)-1n);
    }
    function at(history) {
      const s = checkedAddress(ops.length, history);
      let pairs = high;
      for (const j of phaseIndices(s)) pairs ^= row(j);
      const q = (bitCount(s & odd) + 2*signalParity(pairs & s)) & 3;
      const phase = q ^ (2*signalParity(s & negative));
      const allowed = tests.every(([mask,t]) => signalParity(mask & s) === t);
      return {allowed, q, phase};
    }
    return Object.freeze({size:ops.length, odd, high, negative, row, at});
  }

  function pauliProduct(a, b) {
    return {x: a.x ^ b.x, z: a.z ^ b.z, k: (a.k + b.k + 2*signalParity(a.z & b.x)) & 3};
  }

  function signalAngle(angle) {
    const text = decimalDigits(angle).replace(/\s/g, "");
    if (!text.includes("pi")) {
      const t = Number(text);
      if (!Number.isFinite(t)) throw new RangeError("Rotation must be finite");
      // Range reduction before rounding to quarter turns also works for
      // large radian literals. Spin rotations have period 4π.
      return Math.abs(t) > 4*Math.PI ? 2*Math.atan2(Math.sin(t/2), Math.cos(t/2)) : t;
    }
    const [prefix, suffix] = text.split("pi");
    let m = prefix.replace(/\*$/, "");
    if (["", "+", "-"].includes(m)) m += "1";
    const num = BigInt(m.replace(".", ""));
    const den = 10n ** BigInt((m.split(".")[1] || "").length) * BigInt(suffix.slice(1) || 1);
    return ratio(num % (4n*den), den) * Math.PI;
  }

  // A CZ with no later mixing on either wire is a sign at readout. Leaving
  // it in the reference can couple independent translation coordinates.
  // Keep the conjugation for exporting the original physical Paulis.
  function outputSigns(gates) {
    const diagonal = new Set(["barrier","id","z","s","sdg","t","tdg","p","u1","rz",
      "cz","cp","cu1","crz","rzz","ccz"]);
    const mixed = new Set(), skip = new Set(), pairs = [];
    for (let j = gates.length-1; j >= 0; --j) {
      const [op, wires] = gates[j];
      if (op === "cz" && wires.every(q => !mixed.has(q))) {
        const [a,b] = wires.map(bit);
        pairs.push([a,b]);
        skip.add(j);
      } else if (!diagonal.has(op)) {
        for (const q of wires) mixed.add(q);
      }
    }
    function turns(x) {
      let phase = 0;
      for (const [a,b] of pairs) if ((x & a) && (x & b)) phase ^= 8;
      return phase;
    }
    function conjugate(p) {
      if (!pairs.length) return p;
      let {x,z,k} = p;
      for (const [a,b] of pairs) {
        if (x & a) z ^= b;
        if (x & b) z ^= a;
        if ((x & a) && (x & b)) k ^= 2;
      }
      return {...p, z, k};
    }
    return {gates:skip.size ? gates.filter((_,j) => !skip.has(j)) : gates, turns, conjugate};
  }

  // Split each axial rotation into a Clifford and a residual rotation
  // about the same axis. Keep P versus Rz and their global phases distinct.
  function signalGates(gates) {
    const plan = [], angles = new Map();
    const quarter = Math.PI/2;
    let turns = 0, offset = 0, symbolic = true;
    const h = q => plan.push(["h", q]);
    const x = q => plan.push(["x", q]);
    const cx = (a, b) => plan.push(["cx", a, b]);
    function s(q, k) { if (k & 3) plan.push(["s", q, k & 3]); }
    function rz(q, theta, phaseGate = false) {
      const k = Math.round(theta/quarter), residual = theta - k*quarter;
      if (!phaseGate) turns -= 2*k;
      else if (Math.abs(residual) === quarter/2) turns += Math.sign(residual);
      else offset += residual/2;
      s(q, k);
      if (residual) {
        if (Math.abs(residual) !== quarter/2) symbolic = false;
        plan.push(["r", q, residual]);
      }
    }
    function zz(a, b, theta) { cx(a,b); rz(b,theta); cx(a,b); }
    for (const [op, [a,b], angle] of _decompose(gates)) {
      let t = 0;
      if (angle !== null) {
        if (!angles.has(angle)) angles.set(angle, signalAngle(angle));
        t = angles.get(angle);
        if (t && !angle.includes("pi")) symbolic = false;
      }
      switch (op) {
        case "barrier": case "id": break;
        case "h": h(a); break;
        case "x": x(a); break;
        case "y": s(a,2); x(a); turns += 4; break;
        case "z": s(a,2); break;
        case "s": s(a,1); break;
        case "sdg": s(a,-1); break;
        case "t": case "tdg": rz(a, op === "t" ? quarter/2 : -quarter/2, true); break;
        case "sx": case "sxdg": h(a); s(a,op === "sx" ? 1 : -1); h(a); break;
        case "rx": h(a); rz(a,t); h(a); break;
        case "ry": s(a,-1); h(a); rz(a,t); h(a); s(a,1); break;
        case "rz": rz(a,t); break;
        case "u1": case "p": rz(a,t,true); break;
        case "cx": cx(a,b); break;
        case "cz": h(b); cx(a,b); h(b); break;
        case "cy": s(b,-1); cx(a,b); s(b,1); break;
        case "swap": cx(a,b); cx(b,a); cx(a,b); break;
        case "cp": case "cu1": rz(a,t/2,true); rz(b,t/2); zz(a,b,-t/2); break;
        case "crz": rz(b,t/2); zz(a,b,-t/2); break;
        case "rzz": zz(a,b,t); break;
        default: throw new Error("Unsupported Oracle gate " + op);
      }
    }
    return {plan, turns, offset, symbolic};
  }

  function bigIntToWords(mask, dst, off, W) {
    for (let w = 0; w < W; ++w) {
      dst[off + w] = mask ? (Number(mask & 0xffffffffn) >>> 0) : 0;
      if (mask) mask >>= 32n;
    }
  }
  function wordsToBigInt(src, off, W) {
    let hi = W - 1;
    while (hi >= 0 && src[off + hi] === 0) --hi;
    if (hi < 0) return 0n;
    let res = BigInt(src[off + hi] >>> 0);
    for (let w = hi - 1; w >= 0; --w) res = (res << 32n) | BigInt(src[off + w] >>> 0);
    return res;
  }
  function dotWords(A, aOff, B, bOff, W) {
    let x = 0;
    for (let w = 0; w < W; ++w) x ^= A[aOff + w] & B[bOff + w];
    return parity32(x);
  }
  function xorWords(A, aOff, B, bOff, W) {
    for (let w = 0; w < W; ++w) A[aOff + w] ^= B[bOff + w];
  }
  function lowBitWordIndex(A, off, W) {
    for (let w = 0; w < W; ++w) {
      const v = A[off + w];
      if (v) return (w << 5) + 31 - Math.clz32(v & -v);
    }
    return -1;
  }

  function signalReference(bits, plan, start) {
    const n = bits.length, W = Math.max(1, (n + 31) >>> 5);
    const rowX = new Uint32Array(n * W), rowZ = new Uint32Array(n * W);
    const rowK = new Uint8Array(n);
    const rowPiv = new Int32Array(n).fill(-1), pivRow = new Int32Array(n).fill(-1);
    const pivotOrder = new Map();
    const wordW = new Uint32Array(W);
    bigIntToWords(start, wordW, 0, W);
    for (let q = 0; q < n; ++q) {
      const qw = q >>> 5, qm = (1 << (q & 31)) >>> 0;
      rowZ[q * W + qw] = qm;
      if (wordW[qw] & qm) rowK[q] = 2;
    }
    let turns = 0;
    function pivot(rIdx, bBit) {
      if (bBit < 0) return;
      rowPiv[rIdx] = bBit;
      pivRow[bBit] = rIdx;
      pivotOrder.set(bBit, rIdx);
      const bw = bBit >>> 5, bm = (1 << (bBit & 31)) >>> 0, rOff = rIdx * W, rk = rowK[rIdx];
      for (let a = 0; a < n; ++a) {
        if (a === rIdx) continue;
        const aOff = a * W;
        if (rowX[aOff + bw] & bm) {
          rowK[a] = (rowK[a] + rk + 2 * dotWords(rowZ, aOff, rowX, rOff, W)) & 3;
          xorWords(rowX, aOff, rowX, rOff, W);
          xorWords(rowZ, aOff, rowZ, rOff, W);
        }
      }
    }
    function update(bBit) {
      const rIdx = pivRow[bBit];
      const bw = bBit >>> 5, bm = (1 << (bBit & 31)) >>> 0;
      if (rIdx >= 0) {
        if (rowX[rIdx * W + bw] & bm) pivot(rIdx, bBit);
        else {
          pivRow[bBit] = -1;
          rowPiv[rIdx] = -1;
          pivotOrder.delete(bBit);
          pivot(rIdx, lowBitWordIndex(rowX, rIdx * W, W));
        }
      }
      for (let a = 0; a < n; ++a) {
        if (rowPiv[a] < 0) {
          const lb = lowBitWordIndex(rowX, a * W, W);
          if (lb >= 0) { pivot(a, lb); break; }
        }
      }
    }
    for (let i = 0; i < plan.length; ++i) {
      const [op, a, b] = plan[i];
      if (op === "r") continue;
      const aw = a >>> 5, am = (1 << (a & 31)) >>> 0;
      if (op === "h") {
        const rIdx = pivRow[a];
        let singleX = false;
        if (rIdx >= 0 && rowX[rIdx * W + aw] === am) {
          singleX = true;
          for (let w = 0; w < W; ++w) if (w !== aw && rowX[rIdx * W + w] !== 0) { singleX = false; break; }
        }
        const k = singleX ? (rowK[rIdx] + 2 * dotWords(rowZ, rIdx * W, wordW, 0, W)) & 3 : null;
        const one = (wordW[aw] & am) !== 0;
        wordW[aw] &= ~am;
        if (k === 2) { wordW[aw] |= am; if (one) turns += 8; }
        if (k === 1) turns += 2;
        if (k === 3) turns -= 2;
        for (let g = 0; g < n; ++g) {
          const gOff = g * W, gx = (rowX[gOff + aw] & am) !== 0, gz = (rowZ[gOff + aw] & am) !== 0;
          if (gx && gz) rowK[g] ^= 2;
          if (gx !== gz) { rowX[gOff + aw] ^= am; rowZ[gOff + aw] ^= am; }
        }
        update(a);
      } else if (op === "s") {
        if (wordW[aw] & am) turns += 4 * b;
        for (let g = 0; g < n; ++g) {
          const gOff = g * W;
          if (rowX[gOff + aw] & am) {
            rowK[g] = (rowK[g] + b) & 3;
            if (b & 1) rowZ[gOff + aw] ^= am;
          }
        }
      } else if (op === "cx") {
        const bw = b >>> 5, bm = (1 << (b & 31)) >>> 0;
        if (wordW[aw] & am) wordW[bw] ^= bm;
        for (let g = 0; g < n; ++g) {
          const gOff = g * W;
          if (rowX[gOff + aw] & am) rowX[gOff + bw] ^= bm;
          if (rowZ[gOff + bw] & bm) rowZ[gOff + aw] ^= am;
        }
        update(b);
      } else if (op === "x") {
        wordW[aw] ^= am;
        for (let g = 0; g < n; ++g) if (rowZ[g * W + aw] & am) rowK[g] ^= 2;
      }
    }
    const word = wordsToBigInt(wordW, 0, W);
    const pivots = new Map();
    const supW = new Uint32Array(W);
    for (const [bBit, g] of pivotOrder) {
      const pMask = bits[bBit];
      supW[bBit >>> 5] |= (1 << (bBit & 31)) >>> 0;
      pivots.set(pMask, {
        x: wordsToBigInt(rowX, g * W, W),
        z: wordsToBigInt(rowZ, g * W, W),
        k: rowK[g],
        pivot: pMask,
      });
    }
    const support = wordsToBigInt(supW, 0, W);
    function shift(x) {
      const coords = x & support;
      let a = {x:0n, z:0n, k:0};
      for (let m = coords; m; m &= m-1n) a = pauliProduct(a, pivots.get(lowBit(m)));
      return {t:x ^ a.x, z:a.z, k:(a.k + 2*signalParity(a.z & word)) & 3, coords};
    }
    return {word, turns, support, pivots, shift, _words: {W, rowX, rowZ, rowK, pivRow, wordW, supW}};
  }

  // Move rotations through their Clifford suffix via U R(P) = R(UPU†) U.
  // A coefficient label uses nonpivot bits for a translation t and pivot
  // bits for a sign (-1)^(m.coords). A Pauli permutes these labels by XOR,
  // multiplying by i^k (-1)^(z.label). Keep the original gate order.
  function signalRotations(bits, plan, ref) {
    const n = bits.length;
    const rw = ref._words;
    if (!rw) {
      const xs = bits.map(x => ({x, z:0n, k:0})), zs = bits.map(z => ({x:0n, z, k:0}));
      const rotations = [];
      for (let i = plan.length - 1; i >= 0; --i) {
        const [op,a,b] = plan[i];
        switch (op) {
          case "h": [xs[a], zs[a]] = [zs[a], xs[a]]; break;
          case "s":
            if (b & 1) xs[a] = pauliProduct(xs[a], zs[a]);
            xs[a].k = (xs[a].k + b) & 3;
            break;
          case "cx":
            xs[a] = pauliProduct(xs[a], xs[b]);
            zs[b] = pauliProduct(zs[b], zs[a]);
            break;
          case "x": zs[a].k ^= 2; break;
          case "r": {
            const p = zs[a], d = ref.shift(p.x);
            let x = d.t;
            for (const [bit, g] of ref.pivots) if (signalParity((d.z ^ p.z) & g.x)) x |= bit;
            const z = (p.z & ~ref.support) | d.coords;
            const k = (p.k - d.k + 2*signalParity(p.z & ref.word) + 2*signalParity(x & d.coords)) & 3;
            rotations.push({x, z, k, theta:b, output:{...p}});
            break;
          }
        }
      }
      return rotations.reverse();
    }
    const {W, rowX, rowZ, rowK, pivRow, wordW, supW} = rw;
    const xsX = new Uint32Array(n * W), xsZ = new Uint32Array(n * W), xsK = new Uint8Array(n);
    const zsX = new Uint32Array(n * W), zsZ = new Uint32Array(n * W), zsK = new Uint8Array(n);
    for (let q = 0; q < n; ++q) {
      const qw = q >>> 5, qm = (1 << (q & 31)) >>> 0;
      xsX[q * W + qw] = qm;
      zsZ[q * W + qw] = qm;
    }
    // Pre-transpose pivot g.x columns so `for ([bit, g] of ref.pivots) if (parity(dz & g.x)) x |= bit`
    // evaluates in O(popcount(dz) * W) word XORs with zero BigInt allocations:
    const colGX = new Uint32Array(n * W);
    for (let bBit = 0; bBit < n; ++bBit) {
      const rIdx = pivRow[bBit];
      if (rIdx < 0) continue;
      const bw = bBit >>> 5, bm = (1 << (bBit & 31)) >>> 0, rOff = rIdx * W;
      for (let w = 0; w < W; ++w) {
        let v = rowX[rOff + w];
        while (v) {
          const q = (w << 5) + 31 - Math.clz32(v & -v);
          colGX[q * W + bw] |= bm;
          v &= v - 1;
        }
      }
    }
    const tmpAX = new Uint32Array(W), tmpAZ = new Uint32Array(W);
    const tmpCoords = new Uint32Array(W), tmpX = new Uint32Array(W), tmpZ = new Uint32Array(W);
    const rotations = [];
    for (let i = plan.length - 1; i >= 0; --i) {
      const [op, a, b] = plan[i];
      switch (op) {
        case "h": {
          const aOff = a * W;
          for (let w = 0; w < W; ++w) {
            let t = xsX[aOff + w]; xsX[aOff + w] = zsX[aOff + w]; zsX[aOff + w] = t;
            t = xsZ[aOff + w]; xsZ[aOff + w] = zsZ[aOff + w]; zsZ[aOff + w] = t;
          }
          const tk = xsK[a]; xsK[a] = zsK[a]; zsK[a] = tk;
          break;
        }
        case "s": {
          const aOff = a * W;
          if (b & 1) {
            xsK[a] = (xsK[a] + zsK[a] + 2 * dotWords(xsZ, aOff, zsX, aOff, W)) & 3;
            xorWords(xsX, aOff, zsX, aOff, W);
            xorWords(xsZ, aOff, zsZ, aOff, W);
          }
          xsK[a] = (xsK[a] + b) & 3;
          break;
        }
        case "cx": {
          const aOff = a * W, bOff = b * W;
          xsK[a] = (xsK[a] + xsK[b] + 2 * dotWords(xsZ, aOff, xsX, bOff, W)) & 3;
          xorWords(xsX, aOff, xsX, bOff, W);
          xorWords(xsZ, aOff, xsZ, bOff, W);
          zsK[b] = (zsK[b] + zsK[a] + 2 * dotWords(zsZ, bOff, zsX, aOff, W)) & 3;
          xorWords(zsX, bOff, zsX, aOff, W);
          xorWords(zsZ, bOff, zsZ, aOff, W);
          break;
        }
        case "x": zsK[a] ^= 2; break;
        case "r": {
          const pOff = a * W, pk = zsK[a];
          tmpAX.fill(0); tmpAZ.fill(0);
          let ak = 0;
          for (let w = 0; w < W; ++w) {
            let m = (tmpCoords[w] = zsX[pOff + w] & supW[w]);
            while (m) {
              const bitIdx = (w << 5) + 31 - Math.clz32(m & -m);
              const rIdx = pivRow[bitIdx], rOff = rIdx * W;
              ak = (ak + rowK[rIdx] + 2 * dotWords(tmpAZ, 0, rowX, rOff, W)) & 3;
              xorWords(tmpAX, 0, rowX, rOff, W);
              xorWords(tmpAZ, 0, rowZ, rOff, W);
              m &= m - 1;
            }
          }
          const dk = (ak + 2 * dotWords(tmpAZ, 0, wordW, 0, W)) & 3;
          for (let w = 0; w < W; ++w) tmpX[w] = zsX[pOff + w] ^ tmpAX[w];
          for (let w = 0; w < W; ++w) {
            let dz = tmpAZ[w] ^ zsZ[pOff + w];
            while (dz) {
              const q = (w << 5) + 31 - Math.clz32(dz & -dz);
              xorWords(tmpX, 0, colGX, q * W, W);
              dz &= dz - 1;
            }
          }
          for (let w = 0; w < W; ++w) tmpZ[w] = (zsZ[pOff + w] & ~supW[w]) | tmpCoords[w];
          const k = (pk - dk + 2 * dotWords(zsZ, pOff, wordW, 0, W) + 2 * dotWords(tmpX, 0, tmpCoords, 0, W)) & 3;
          rotations.push({
            x: wordsToBigInt(tmpX, 0, W),
            z: wordsToBigInt(tmpZ, 0, W),
            k,
            theta: b,
            output: {x: wordsToBigInt(zsX, pOff, W), z: wordsToBigInt(zsZ, pOff, W), k: pk},
          });
          break;
        }
      }
    }
    return rotations.reverse();
  }

  // Any diagonal rotation commuting with the remaining shifts is just
  // an output phase. Keep it for every address, at no cost in active bits.
  function outputPhases(rotations, phases, accepts = () => true) {
    const span = new Map(), keep = [];
    for (let i = rotations.length - 1; i >= 0; --i) {
      const op = rotations[i], {x,z,k} = op.output;
      if (!x && Array.from(span.values()).every(m => !signalParity(m & z))) {
        phases.push([z, k & 2 ? -op.theta : op.theta]);
      } else if (accepts(op)) {
        let m = x;
        while (m && span.has(lowBit(m))) m ^= span.get(lowBit(m));
        if (m) span.set(lowBit(m), m);
        keep.push(op);
      }
    }
    return keep.reverse();
  }

  function signalBasis(rotations, support, limit) {
    // Favor directions with high accumulated squared rotation angle.
    // Packed Uint32Array Gaussian elimination avoids quadratic multi-kilobyte BigInt XOR churn.
    const weights = new Map();
    let maxBit = bitLength(support);
    for (const {x, theta} of rotations) {
      if (x) {
        weights.set(x, (weights.get(x) ?? 0) + theta * theta);
        const bl = bitLength(x);
        if (bl > maxBit) maxBit = bl;
      }
    }
    const W = Math.max(1, (maxBit + 31) >>> 5);
    const supW = new Uint32Array(W);
    bigIntToWords(support, supW, 0, W);
    const pivSlot = new Int32Array(Math.max(1, maxBit)).fill(-1);
    const chosenWords = [];
    const chosenBig = new Map(), chosenList = [];
    const curW = new Uint32Array(W);

    function pivotOutsideOrAny(arr) {
      for (let w = 0; w < W; ++w) {
        const out = arr[w] & ~supW[w];
        if (out) return (w << 5) + 31 - Math.clz32(out & -out);
      }
      return lowBitWordIndex(arr, 0, W);
    }
    function hasOutside(arr) {
      for (let w = 0; w < W; ++w) if (arr[w] & ~supW[w]) return true;
      return false;
    }

    const signs = [];
    for (const [x] of [...weights].sort((a, b) => b[1] - a[1])) {
      bigIntToWords(x, curW, 0, W);
      while (hasOutside(curW)) {
        const p = pivotOutsideOrAny(curW), slot = pivSlot[p];
        if (slot < 0) break;
        xorWords(curW, 0, chosenWords[slot], 0, W);
      }
      if (hasOutside(curW)) {
        const p = pivotOutsideOrAny(curW);
        const copy = Uint32Array.from(curW), bigM = wordsToBigInt(copy, 0, W);
        pivSlot[p] = chosenWords.length;
        chosenWords.push(copy);
        chosenBig.set(bit(p), bigM);
        chosenList.push(bigM);
      } else if (lowBitWordIndex(curW, 0, W) >= 0) {
        signs.push(Uint32Array.from(curW));
      }
    }
    const translations = chosenList.length;
    for (const mArr of signs) {
      let lb = lowBitWordIndex(mArr, 0, W);
      while (lb >= 0 && pivSlot[lb] >= 0) {
        xorWords(mArr, 0, chosenWords[pivSlot[lb]], 0, W);
        lb = lowBitWordIndex(mArr, 0, W);
      }
      if (lb >= 0) {
        const bigM = wordsToBigInt(mArr, 0, W);
        pivSlot[lb] = chosenWords.length;
        chosenWords.push(mArr);
        chosenBig.set(bit(lb), bigM);
        chosenList.push(bigM);
      }
    }
    const required = chosenList.length;
    const retained = chosenList.slice(0, limit);
    const freq = Math.max(0, retained.length - translations);
    const dirs = retained.slice(translations).concat(retained.slice(0, translations));
    const pivot = x => lowBit((x & ~support) || x);
    const useBigCodes = dirs.length > 31;
    const codes = new Map(dirs.map((x, i) => [pivot(x), useBigCodes ? bit(i) : ((1 << i) >>> 0)]));
    function locate(x, translationOnly = false) {
      let index = useBigCodes ? 0n : 0;
      while (x) {
        const p = pivot(x);
        if (!codes.has(p)) return -1;
        x ^= chosenBig.get(p);
        index = useBigCodes ? (index ^ codes.get(p)) : ((index ^ codes.get(p)) >>> 0);
        if (translationOnly) x &= ~support;
      }
      return useBigCodes ? Number(index) : index;
    }
    return {dirs, freq, locate, required, translations};
  }

  // Each residual rotation is a two-entry unitary. Visit each pair once
  // and keep both complex outputs, including the interference term.
  function floatingSignals(size, ops, freq) {
    const data = new Float64Array(2*size);
    data[0] = 1;
    let active = 1;
    for (const {diff, mask, k, theta} of ops) {
      const [c, sine] = sincos(theta/2), s = k & 2 ? -sine : sine;
      if (!diff) {
        for (let i = 0; i < active; ++i) {
          const a = data[2*i], b = data[2*i+1], v = parity32(i & mask) ? s : -s;
          data[2*i] = c*a - v*b;
          data[2*i+1] = c*b + v*a;
        }
        continue;
      }
      active = Math.max(active, 2**(32 - Math.clz32(diff)));
      const step = (diff & -diff) >>> 0, re = k & 1 ? s : 0, im = k & 1 ? 0 : -s;
      for (let base = 0; base < active; base += step*2) for (let i = base; i < base+step; ++i) {
        const u = i*2, v = ((i ^ diff) >>> 0)*2;
        const a = data[u], b = data[u+1], d = data[v], e = data[v+1];
        const flip = parity32(i & mask) ? -1 : 1;
        const r = re*flip, f = im*flip;
        data[v] = c*d + r*a - f*b;
        data[v+1] = c*e + r*b + f*a;
        data[u] = c*a - r*d - f*e;
        data[u+1] = c*b - r*e + f*d;
      }
    }
    // Rotate the pure sign coordinates back into the readout basis once.
    const freqLim = 2 ** freq;
    for (let step = 1; step < freqLim; step *= 2) {
      for (let base = 0; base < size; base += 2*step) for (let i = 2*base; i < 2*(base+step); ++i) {
        const a = data[i], b = data[i+2*step];
        data[i] = (a+b)*Math.SQRT1_2;
        data[i+2*step] = (a-b)*Math.SQRT1_2;
      }
    }
    return {
      weight: i => data[2*i]**2 + data[2*i+1]**2,
      amplitude(i, turns, offset, rank) {
        const power = rank - freq;
        const [c, s] = sincos((turns & 3)*Math.PI/8 + offset);
        const a = data[2*i], b = data[2*i+1];
        let re = a*c - b*s, im = a*s + b*c;
        if (turns & 4) [re, im] = [-im, re];
        if (turns & 8) { re = -re; im = -im; }
        if (power > 960) {
          const scale = Decimal.power2(-Math.floor(power/2)).mul(Decimal.fromFloat(power & 1 ? Math.SQRT1_2 : 1));
          return scored(complex(Decimal.fromFloat(re).mul(scale), Decimal.fromFloat(im).mul(scale)));
        }
        const scale = (power & 1 ? Math.SQRT1_2 : 1) * 2**(-Math.floor(power/2));
        return scored(complex(re*scale, im*scale));
      },
    };
  }

  function reducedPhase({a,b,c,d,exponent = 0}, power, turns) {
    const common = absInt(a) | absInt(b) | absInt(c) | absInt(d);
    if (!common) return phaseResult(NIL, 0);
    const shift = BigInt(indexOfBit(lowBit(common)));
    const z = new Cyclotomic(a >> shift, b >> shift, c >> shift, d >> shift);
    return phaseResult(z.turn((turns & 15) >> 1), power - 2*(Number(shift)+exponent), Boolean(turns & 1));
  }

  // For small symbolic tables keep the same butterfly in Z[ω]. For
  // θ = sπ/4, 2 exp(iθ/2) R_P(θ) = (1+ω^s) I + (1-ω^s) P.
  function exactSignals(size, ops, freq) {
    const data = new Array(size).fill(NIL);
    data[0] = UNIT;
    let correction = 0, power = 0;
    for (const {diff, mask, k, theta} of ops) {
      const s = Math.sign(theta);
      correction -= s;
      if (!diff) {
        for (let i = 0; i < size; ++i) {
          if ((k >> 1) ^ parity32(i & mask)) data[i] = data[i].turn(s);
        }
        continue;
      }
      power += 2;
      const step = diff & -diff;
      for (let base = 0; base < size; base += step*2) for (let i = base; i < base+step; ++i) {
        const j = i ^ diff, phase = 2*k + 4*parity32(i & mask);
        const a = data[i], b = data[j].turn(-phase);
        const sum = a.add(b), delta = a.sub(b).turn(s);
        data[i] = sum.add(delta);
        data[j] = sum.sub(delta).turn(phase);
      }
    }
    for (let step = 1; step < 1 << freq; step *= 2) {
      for (let base = 0; base < size; base += 2*step) for (let i = base; i < base+step; ++i) {
        const a = data[i], b = data[i+step];
        data[i] = a.add(b);
        data[i+step] = a.sub(b);
      }
    }
    return {
      weight: i => phaseResult(data[i], power+freq).score,
      amplitude(i, turns, offset, rank) {
        return reducedPhase(data[i], power + rank, turns + correction);
      },
    };
  }

  // Invert the prepared lookup. Sign bits of a table index are linear
  // functions of the support coordinates. Its other bits translate the
  // support. The unused coordinates affect phase only, so use the smallest
  // representatives in a probability tie.
  function signalCandidates(ref, tables, n, requested, translations) {
    const free = [];
    let unused = ref.support;
    function addFree(v) {
      for (const row of free) if (v & row.p) v ^= row.v;
      if (!v) return;
      const high = bit(indexOfBit(v));
      for (const row of free) if (row.v & high) row.v ^= v;
      free.push({p:high, v});
    }
    const bases = tables.map(({dirs, freq, mask}) => {
      const columns = new Map();
      function preimage(code, v = 0n) {
        while (code) {
          const p = code & -code, row = columns.get(p);
          if (!row) { columns.set(p, {code, v}); return 0n; }
          code ^= row.code;
          v ^= row.v;
        }
        return v;
      }
      for (const p of _bits(mask & ref.support)) {
        let code = 0;
        for (let j = 0; j < freq; ++j) if (dirs[j] & p) code |= 1 << j;
        addFree(preimage(code, ref.pivots.get(p).x));
      }
      unused &= ~mask;
      return dirs.map((d,j) => j < freq ? preimage(1 << j) : d & ~ref.support);
    });
    for (const p of _bits(unused)) addFree(ref.pivots.get(p).x);
    for (const d of translations) addFree(d);
    free.sort((a,b) => compare(a.p, b.p));
    function least(v) {
      for (const row of free) if (v & row.p) v ^= row.v;
      return v;
    }
    const byWeight = (a,b) => compareProb(b.p,a.p) || compare(a.word,b.word);
    let top = [{word:least(ref.word), p:1}];
    for (const [index, table] of tables.entries()) {
      const basis = bases[index].map(least), best = [];
      let word = 0n;
      for (let i = 0; i < 1 << basis.length; ++i) {
        if (i) word ^= basis[31 - Math.clz32(i & -i)];
        const p = table.weight(i ^ (i >>> 1));
        if (!p || (best.length === requested && p < best[requested-1].p)) continue;
        let at = best.length;
        while (at && (compareProb(p, best[at-1].p) || compare(best[at-1].word, word)) > 0) --at;
        if (at < requested) {
          best.splice(at, 0, {word,p});
          if (best.length > requested) best.pop();
        }
      }
      // Independent signals have a Cartesian product of probabilities.
      // Scale by the local peak to keep the ordering well above underflow.
      const next = [];
      for (const a of top) for (const b of best) {
        next.push({word:a.word ^ b.word, p:a.p*(b.p/best[0].p)});
      }
      top = next.sort(byWeight).slice(0, requested);
    }
    for (const row of free) {
      const next = top.map(({word, p}) => ({word:word ^ row.v, p}));
      top = top.concat(next).sort(byWeight).slice(0, requested);
    }
    const words = top.map(item => item.word);
    const last = bit(n)-1n;
    if (words.length < requested && !words.includes(last)) words.push(last);
    return words;
  }

  // Bits that never occur together in the rotation updates can evolve
  // independently. Every address picks exactly one scalar from each table.
  // There are no shared internal indices between tables.
  function independentSignals(ops) {
    const varying = ops.reduce((m, op) => m | op.x, 0n);
    const scope = op => (op.x | op.z) & varying;
    const masks = connectedMasks(new Set(ops.map(scope)));
    if (masks.length < 2) return [{mask:varying, ops}];
    const groups = masks.map(mask => ({mask, ops:[]}));
    const ids = new Map();
    for (const g of groups) for (const b of _bits(g.mask)) ids.set(b,g);
    for (const op of ops) (ids.get(lowBit(scope(op))) || groups[0]).ops.push(op);
    return groups;
  }

  function signalProduct(values) {
    if (values.length === 1) return values[0];
    if (values.every(z => z.exact)) {
      let v = UNIT, power = 0, turns = 0;
      for (const {exact} of values) {
        v = v.mul(new Cyclotomic(...exact.coefficients));
        power += exact.power;
        if (exact.zeta) ++turns;
      }
      return v.nonzero() ? phaseResult(v.turn(turns >> 1), power, Boolean(turns & 1)) : phaseResult(NIL, 0);
    }
    let a = 1, b = 0;
    for (const {real:c, imag:d} of values) {
      if (a instanceof Decimal || c instanceof Decimal || Math.max(Math.abs(a), Math.abs(b)) < 2**-450) {
        const x = Decimal.fromFloat(a), y = Decimal.fromFloat(b);
        const u = Decimal.fromFloat(c), v = Decimal.fromFloat(d);
        a = x.mul(u).add(y.mul(new Decimal(-v.c, v.e)));
        b = x.mul(v).add(y.mul(u));
      } else [a,b] = [a*c-b*d, a*d+b*c];
    }
    if (!(a instanceof Decimal) && Math.max(Math.abs(a), Math.abs(b)) < 2**-450 && (a || b)) {
      return scored(complex(Decimal.fromFloat(a), Decimal.fromFloat(b)));
    }
    return scored(complex(a,b));
  }

  function normLp(m, e) {
    if (!(m > 0)) return [0, -Infinity];
    const de = binaryExponent(m);
    return [ldexp(m, -de), e + de];
  }

  function probToLp(p) {
    if (typeof p === "number") return normLp(p, 0);
    if (!p || !p.c || p.c <= 0n) return [0, -Infinity];
    const bl = bitLength(p.c), shift = Math.max(0, bl - 53);
    const m0 = Number(p.c >> BigInt(shift));
    const log2 = Math.log2(m0) + shift + p.e * Math.log2(10);
    const e = Math.floor(log2);
    return normLp(2 ** (log2 - e), e);
  }

  function mulLp(a, b) {
    if (!a[0] || !b[0]) return [0, -Infinity];
    let m = a[0] * b[0], e = a[1] + b[1];
    if (m >= 2) { m *= 0.5; ++e; }
    else if (m < 1) { m *= 2; --e; }
    return [m, e];
  }

  function cmpLp(a, b) {
    return a[1] !== b[1] ? compare(a[1], b[1]) : compare(a[0], b[0]);
  }

  function nextCombBig(v) {
    const c = v & -v, r = v + c;
    return (((r ^ v) >> 2n) / c) | r;
  }

  const CANDIDATE_MODES = new Set(["prefix", "marginal", "analytic"]);

  // RREF free-space reduction & lexicographic expansion for probability-invariant coordinates.
  function buildFreeSpace(freeVectors) {
    const free = [];
    function addFree(v) {
      for (const row of free) if (v & row.p) v ^= row.v;
      if (!v) return;
      const high = bit(indexOfBit(v));
      for (const row of free) if (row.v & high) row.v ^= v;
      free.push({p: high, v});
    }
    for (const v of freeVectors) addFree(v);
    free.sort((a, b) => compare(a.p, b.p));
    function least(v) {
      for (const row of free) if (v & row.p) v ^= row.v;
      return v;
    }
    function expand(top, requested, n, byLpWord) {
      const dedup = new Map();
      for (const item of top) {
        if (!(item.lp[0] > 0)) continue;
        const w = least(item.word), prev = dedup.get(w);
        if (!prev || cmpLp(item.lp, prev) > 0) dedup.set(w, item.lp);
      }
      let list = [...dedup.entries()].map(([word, lp]) => ({word, lp})).sort(byLpWord).slice(0, requested);
      if (!list.length) list = [{word: least(0n), lp: [1, 0]}];
      for (const row of free) {
        const next = list.map(({word, lp}) => ({word: word ^ row.v, lp}));
        list = list.concat(next).sort(byLpWord).slice(0, requested);
      }
      const words = list.map(item => item.word);
      const last = bit(n) - 1n;
      if (words.length < requested && !words.includes(last)) words.push(last);
      return words;
    }
    return {free, least, expand};
  }

  // Compress a factor's kept Pauli ops to 32-bit SWAR ints (<=26 wires) or local BigInts (>26 wires).
  function prepareCompressedOps(keptOps) {
    let allWires = 0n;
    for (const op of keptOps) allWires |= op.x | op.z;
    const wires = [..._bits(allWires)];
    const fast = wires.length <= 26;
    const ops = keptOps.map(op => {
      const [cos, sin] = sincos(op.theta);
      if (fast) {
        let lx = 0, lz = 0;
        for (let i = 0; i < wires.length; ++i) {
          if (op.x & wires[i]) lx |= (1 << i);
          if (op.z & wires[i]) lz |= (1 << i);
        }
        return {...op, lx, lz, cos, sin};
      }
      let bx = 0n, bz = 0n;
      for (let i = 0; i < wires.length; ++i) {
        if (op.x & wires[i]) bx |= bit(i);
        if (op.z & wires[i]) bz |= bit(i);
      }
      return {...op, bx, bz, cos, sin};
    });
    return {wires, fast, ops};
  }

  function pushGroupObs(kept, qxBig, qzBig, wires, maxTerms) {
    if (wires.length <= 26) {
      let qx = 0, qz = 0;
      for (let i = 0; i < wires.length; ++i) {
        if (qxBig & wires[i]) qx |= (1 << i);
        if (qzBig & wires[i]) qz |= (1 << i);
      }
      const stride = 1 << wires.length;
      let map = new Map([[qx * stride + qz, {x: qx, z: qz, re: 1, im: 0}]]);
      let ux = qx, uz = qz;
      for (let j = kept.length - 1; j >= 0; --j) {
        const p = kept[j];
        if (!(p.lz & ux) && !(p.lx & uz)) continue;
        const next = new Map();
        const put = (x, z, re, im) => {
          const key = x * stride + z, o = next.get(key);
          if (o) {
            o.re += re; o.im += im;
            if (Math.abs(o.re) < 1e-16 && Math.abs(o.im) < 1e-16) next.delete(key);
          } else if (Math.abs(re) >= 1e-16 || Math.abs(im) >= 1e-16) {
            next.set(key, {x, z, re, im});
          }
        };
        for (const q of map.values()) {
          if (!(pop32((p.lz & q.x) ^ (p.lx & q.z)) & 1)) {
            put(q.x, q.z, q.re, q.im);
          } else {
            if (Math.abs(p.cos) >= 1e-16) put(q.x, q.z, q.re * p.cos, q.im * p.cos);
            const pk = (p.k + 2 * (pop32(p.lz & q.x) & 1)) & 3;
            let a = -q.im * p.sin, b = q.re * p.sin;
            if (pk & 1) { const tmp = a; a = -b; b = tmp; }
            if (pk & 2) { a = -a; b = -b; }
            put(p.lx ^ q.x, p.lz ^ q.z, a, b);
          }
        }
        if (next.size > maxTerms) {
          const arr = [...next.values()].sort((a, b) => (b.re * b.re + b.im * b.im) - (a.re * a.re + a.im * a.im));
          arr.length = maxTerms;
          map = new Map(arr.map(o => [o.x * stride + o.z, o]));
        } else map = next;
        ux = 0; uz = 0;
        for (const o of map.values()) { ux |= o.x; uz |= o.z; }
      }
      return [...map.values()];
    }
    const width = BigInt(wires.length + 2);
    let qx = 0n, qz = 0n;
    for (let i = 0; i < wires.length; ++i) {
      if (qxBig & wires[i]) qx |= bit(i);
      if (qzBig & wires[i]) qz |= bit(i);
    }
    let map = new Map([[(qx << width) | qz, {x: qx, z: qz, re: 1, im: 0}]]);
    let ux = qx, uz = qz;
    for (let j = kept.length - 1; j >= 0; --j) {
      const p = kept[j];
      if (!(p.bz & ux) && !(p.bx & uz)) continue;
      const next = new Map();
      const put = (x, z, re, im) => {
        const key = (x << width) | z, o = next.get(key);
        if (o) {
          o.re += re; o.im += im;
          if (Math.abs(o.re) < 1e-16 && Math.abs(o.im) < 1e-16) next.delete(key);
        } else if (Math.abs(re) >= 1e-16 || Math.abs(im) >= 1e-16) {
          next.set(key, {x, z, re, im});
        }
      };
      for (const q of map.values()) {
        if (!signalParity((p.bz & q.x) ^ (p.bx & q.z))) {
          put(q.x, q.z, q.re, q.im);
        } else {
          if (Math.abs(p.cos) >= 1e-16) put(q.x, q.z, q.re * p.cos, q.im * p.cos);
          const pk = (p.k + 2 * signalParity(p.bz & q.x)) & 3;
          let a = -q.im * p.sin, b = q.re * p.sin;
          if (pk & 1) { const tmp = a; a = -b; b = tmp; }
          if (pk & 2) { a = -a; b = -b; }
          put(p.bx ^ q.x, p.bz ^ q.z, a, b);
        }
      }
      if (next.size > maxTerms) {
        const arr = [...next.values()].sort((a, b) => (b.re * b.re + b.im * b.im) - (a.re * a.re + a.im * a.im));
        arr.length = maxTerms;
        map = new Map(arr.map(o => [(o.x << width) | o.z, o]));
      } else map = next;
      ux = 0n; uz = 0n;
      for (const o of map.values()) { ux |= o.x; uz |= o.z; }
    }
    return [...map.values()];
  }

  // Build observables (qx, qz) for each of the r local RREF dual directions of a wide factor:
  // If duals[j] flips support coords c_j = uToCoords(duals[j]), its readout observable is X^(c_j);
  // if duals[j] flips translation t_j = uToTrans(duals[j]), build dual Z^(test_j) orthogonal to other t_k.
  function buildFactorObservables(r, duals, uToCoords, uToTrans) {
    const tSlots = [], tVecs = [];
    const specs = new Array(r);
    for (let j = 0; j < r; ++j) {
      const cj = uToCoords(duals[j]), tj = uToTrans(duals[j]);
      if (cj && !tj) {
        specs[j] = {j, kind: "s", qx: cj, qz: 0n};
      } else if (tj) {
        tSlots.push(j);
        tVecs.push(tj);
        specs[j] = {j, kind: "t", qx: cj, qz: 0n};
      } else {
        specs[j] = {j, kind: "s", qx: 0n, qz: 0n};
      }
    }
    if (tSlots.length) {
      const bas = [];
      for (let k = 0; k < tSlots.length; ++k) {
        let v = tVecs[k], id = bit(k);
        for (const row of bas) if (v & row.piv) { v ^= row.v; id ^= row.id; }
        if (!v) continue;
        const piv = lowBit(v);
        for (const row of bas) if (row.v & piv) { row.v ^= v; row.id ^= id; }
        bas.push({piv, v, id});
      }
      for (let k = 0; k < tSlots.length; ++k) {
        let test = 0n;
        for (const row of bas) if (row.id & bit(k)) test |= row.piv;
        specs[tSlots[k]].qz = test;
      }
    }
    return specs;
  }

  // =========================================================================
  // Wide-Factor Mechanism 1 ("prefix"): Sequential O(r) Bit-Prefix Subcube Mass
  // =========================================================================
  function widePrefixMassSeeds(subOps, r, duals, uToCoords, uToTrans, cap) {
    if (!subOps || !subOps.length) return [0n];
    const {wires, fast, ops: cOps} = prepareCompressedOps(subOps);
    const specs = buildFactorObservables(r, duals, uToCoords, uToTrans);
    const maxObsTerms = fast ? 256 : Math.max(24, Math.min(64, Math.floor(1536 / Math.max(1, r))));
    const maxPiTerms = fast ? 48 : Math.max(24, Math.min(48, Math.floor(1024 / Math.max(1, r))));
    const beamWidth = Math.min(cap, 12);

    // Push support observables first (compact & exact!) to marginalize over translations t:
    const activeSpecs = [];
    for (const sp of specs) {
      if (sp.kind !== "s" && specs.some(x => x.kind === "s")) continue;
      if (!sp.qx && !sp.qz) continue;
      const obs = pushGroupObs(cOps, sp.qx, sp.qz, wires, maxObsTerms);
      let xs = fast ? 0 : 0n;
      for (const o of obs) xs |= o.x;
      activeSpecs.push({...sp, obs, xSpan: xs});
    }
    activeSpecs.sort((a, b) => a.obs.length - b.obs.length);
    const B = activeSpecs.length;
    if (!B) return [0n];
    const remX = new Array(B + 1).fill(fast ? 0 : 0n);
    for (let d = B - 1; d >= 0; --d) remX[d] = remX[d + 1] | activeSpecs[d].xSpan;

    const zeroX = fast ? 0 : 0n, stride = fast ? (1 << wires.length) : 0, widthBig = BigInt(wires.length + 2);
    let beam = [{code: 0n, mass: 1.0, Pi: [{x: zeroX, z: zeroX, re: 1, im: 0}]}];
    for (let d = 0; d < B; ++d) {
      const c = activeSpecs[d], rx = remX[d + 1], next = [], fallback = [];
      const jb = bit(c.j);
      for (const st of beam) {
        const pos = new Map(), neg = new Map();
        const put = (mp, x, z, re, im) => {
          if (x & ~rx) return;
          z &= rx;
          const key = fast ? (x * stride + z) : ((x << widthBig) | z);
          const o = mp.get(key);
          if (o) { o.re += re; o.im += im; }
          else if (Math.abs(re) >= 1e-16 || Math.abs(im) >= 1e-16) mp.set(key, {x, z, re, im});
        };
        for (let i = 0; i < st.Pi.length; ++i) {
          const a = st.Pi[i];
          put(pos, a.x, a.z, 0.5 * a.re, 0.5 * a.im);
          put(neg, a.x, a.z, 0.5 * a.re, 0.5 * a.im);
          for (let j = 0; j < c.obs.length; ++j) {
            const b = c.obs[j];
            if ((a.x ^ b.x) & ~rx) continue;
            const anti = fast ? (pop32(a.z & b.x) & 1) : signalParity(a.z & b.x);
            const flip = anti ? -0.5 : 0.5;
            const re = flip * (a.re * b.re - a.im * b.im);
            const im = flip * (a.re * b.im + a.im * b.re);
            put(pos, a.x ^ b.x, a.z ^ b.z, re, im);
            put(neg, a.x ^ b.x, a.z ^ b.z, -re, -im);
          }
        }
        let mPos = 0, mNeg = 0;
        const pArr = [], nArr = [];
        for (const o of pos.values()) {
          if (Math.abs(o.re) < 1e-16 && Math.abs(o.im) < 1e-16) continue;
          if (o.x === zeroX) mPos += o.re;
          pArr.push(o);
        }
        for (const o of neg.values()) {
          if (Math.abs(o.re) < 1e-16 && Math.abs(o.im) < 1e-16) continue;
          if (o.x === zeroX) mNeg += o.re;
          nArr.push(o);
        }
        const trim = arr => {
          if (arr.length <= maxPiTerms) return arr;
          arr.sort((a, b) => ((a.x === zeroX && a.z === zeroX) ? -1 : (b.x === zeroX && b.z === zeroX) ? 1 : (b.re * b.re + b.im * b.im) - (a.re * a.re + a.im * a.im)));
          arr.length = maxPiTerms;
          return arr;
        };
        fallback.push({code: st.code, mass: mPos, Pi: d + 1 < B ? trim(pArr) : null});
        fallback.push({code: st.code | jb, mass: mNeg, Pi: d + 1 < B ? trim(nArr) : null});
        if (mPos > 1e-15) next.push({code: st.code, mass: mPos, Pi: d + 1 < B ? trim(pArr) : null});
        if (mNeg > 1e-15) next.push({code: st.code | jb, mass: mNeg, Pi: d + 1 < B ? trim(nArr) : null});
      }
      const chosen = next.length ? next : fallback;
      chosen.sort((a, b) => (b.mass - a.mass) || compare(a.code, b.code));
      if (chosen.length > beamWidth) chosen.length = beamWidth;
      beam = chosen;
    }

    // If factor also has translation rows (tKind), resolve their best assignment on top beam prefixes:
    const tSpecs = specs.filter(sp => sp.kind === "t");
    if (!tSpecs.length) return beam.map(st => st.code);
    // Estimate translation bit polarities via <0| U† Z_{test} U |0> for initial translation offset:
    let tDefault = 0n;
    for (const sp of tSpecs) {
      if (!sp.qz) continue;
      const obs = pushGroupObs(cOps, sp.qx, sp.qz, wires, Math.min(maxObsTerms, 96));
      let e1 = 0;
      for (const o of obs) if (o.x === zeroX) e1 += o.re;
      if (e1 < 0) tDefault |= bit(sp.j);
    }
    const seeds = [];
    for (const st of beam) {
      seeds.push(st.code | tDefault);
      if (tDefault) seeds.push(st.code);
    }
    return [...new Set(seeds)];
  }

  // =========================================================================
  // Wide-Factor Mechanism 2 ("marginal"): Walsh u -> z Marginalization + Parseval
  // =========================================================================
  // Coarse prefix-search weights only. These terms never enter a Bosonic
  // Pair amplitude, its normalization, or its detailed candidate search.
  function sparseRotationTerms(subOps, {rescale = false} = {}) {
    const maxTerms = 256;
    // Merge coincident Walsh monomials coherently before compression.
    let state = new Map([[0n, [1, 0]]]);
    for (const {x, z, k, theta} of subOps) {
      const [c, sine] = sincos(theta / 2);
      if (!x) {
        const s = (k & 2) ? -sine : sine;
        for (const [L, v] of state) {
          const sv = signalParity(L & z) ? s : -s;
          const ar = v[0], ai = v[1];
          v[0] = c * ar - sv * ai;
          v[1] = c * ai + sv * ar;
        }
        continue;
      }
      const next = new Map();
      const add = (key, dr, di) => {
        const o = next.get(key);
        if (o) { o[0] += dr; o[1] += di; }
        else next.set(key, [dr, di]);
      };
      for (const [L, [ar, ai]] of state) {
        add(L, c * ar, c * ai);
        const p = signalParity(L & z);
        const km1 = (k + 3 + 2 * p) & 3;
        const sa = sine * ar, sb = sine * ai;
        if (km1 === 0) add(L ^ x, sa, sb);
        else if (km1 === 1) add(L ^ x, -sb, sa);
        else if (km1 === 2) add(L ^ x, -sa, -sb);
        else add(L ^ x, sb, -sa);
      }
      if (next.size > maxTerms) {
        const arr = [...next.entries()].sort((a, b) => (b[1][0]**2 + b[1][1]**2) - (a[1][0]**2 + a[1][1]**2));
        arr.length = maxTerms;
        // Keep relative weights representable over long products.
        if (rescale && Math.hypot(...arr[0][1]) < 2**-256) {
          for (const [,v] of arr) { v[0] *= 2**256; v[1] *= 2**256; }
        }
        state = new Map(arr);
      } else {
        state = next;
      }
    }

    return state;
  }

  function wideWalshMarginalSeeds(subOps, r, duals, uToCoords, uToTrans, support, cap) {
    if (!subOps || !subOps.length) return [0n];
    const state = sparseRotationTerms(subOps);
    // Project `state` onto the factor's r coordinates:
    // Each duals[j] induces a coordinate delta (cj = uToCoords(duals[j]), tj = uToTrans(duals[j])).
    // For translation sector t = L & ~support, solve which tCode matches t, and map L & support to Walsh mask alpha in {0,1}^r!
    const cMasks = new Array(r), tMasks = new Array(r);
    const tCols = [];
    for (let j = 0; j < r; ++j) {
      cMasks[j] = uToCoords(duals[j]);
      tMasks[j] = uToTrans(duals[j]);
      if (tMasks[j]) {
        let v = tMasks[j], code = bit(j);
        for (const row of tCols) if (v & row.piv) { v ^= row.v; code ^= row.code; }
        if (v) {
          const piv = lowBit(v);
          for (const row of tCols) if (row.v & piv) { row.v ^= v; row.code ^= code; }
          tCols.push({piv, v, code});
        }
      }
    }

    // Group Walsh monomials by translation code tCode:
    const byTCode = new Map();
    let sMaskBits = 0n;
    for (let j = 0; j < r; ++j) if (!tMasks[j]) sMaskBits |= bit(j);

    for (const [L, [vr, vi]] of state) {
      if (Math.abs(vr) < 1e-16 && Math.abs(vi) < 1e-16) continue;
      let tRem = L & ~support, tCode = 0n;
      for (const row of tCols) if (tRem & row.piv) { tRem ^= row.v; tCode ^= row.code; }
      if (tRem !== 0n) continue;
      const lSup = L & support;
      let alpha = 0n;
      for (let j = 0; j < r; ++j) if (!tMasks[j] && signalParity(lSup & cMasks[j])) alpha |= bit(j);
      let bucket = byTCode.get(tCode);
      if (!bucket) { bucket = new Map(); byTCode.set(tCode, bucket); }
      const prev = bucket.get(alpha);
      if (prev) { prev[0] += vr; prev[1] += vi; }
      else bucket.set(alpha, [vr, vi]);
    }

    // Exact Parseval subcube marginalization over support bits j in sMaskBits!
    const beamWidth = Math.min(cap, 16);
    let beam = [];
    for (const [tCode, bucket] of byTCode) {
      let mass = 0;
      for (const [vr, vi] of bucket.values()) mass += vr * vr + vi * vi;
      if (mass > 0) beam.push({code: tCode, mass, terms: bucket});
    }
    if (!beam.length) return [0n];
    beam.sort((a, b) => b.mass - a.mass);
    if (beam.length > beamWidth) beam.length = beamWidth;

    for (const jb of _bits(sMaskBits)) {
      const nextBeam = [];
      for (const st of beam) {
        const pMap = new Map(), nMap = new Map();
        for (const [alpha, [vr, vi]] of st.terms) {
          const rem = alpha & ~jb;
          const o0 = pMap.get(rem);
          if (o0) { o0[0] += vr; o0[1] += vi; } else pMap.set(rem, [vr, vi]);
          const sr = (alpha & jb) ? -vr : vr, si = (alpha & jb) ? -vi : vi;
          const o1 = nMap.get(rem);
          if (o1) { o1[0] += sr; o1[1] += si; } else nMap.set(rem, [sr, si]);
        }
        let m0 = 0, m1 = 0;
        for (const [vr, vi] of pMap.values()) m0 += vr * vr + vi * vi;
        for (const [vr, vi] of nMap.values()) m1 += vr * vr + vi * vi;
        if (m0 > 0) nextBeam.push({code: st.code, mass: m0, terms: pMap});
        if (m1 > 0) nextBeam.push({code: st.code | jb, mass: m1, terms: nMap});
      }
      nextBeam.sort((a, b) => (b.mass - a.mass) || compare(a.code, b.code));
      if (nextBeam.length > beamWidth) nextBeam.length = beamWidth;
      beam = nextBeam;
    }
    return beam.map(st => st.code);
  }

  // =========================================================================
  // Wide-Factor Mechanism 3 ("analytic"): Analytic F2 Walsh Polarity & Ising
  // =========================================================================
  function wideAnalyticF2Seeds(subOps, r, duals, uToCoords, uToTrans, cap) {
    if (!subOps || !subOps.length) return [0n];
    const {wires, fast, ops: cOps} = prepareCompressedOps(subOps);
    const specs = buildFactorObservables(r, duals, uToCoords, uToTrans);
    const maxObsTerms = fast ? 256 : Math.max(24, Math.min(64, Math.floor(1536 / Math.max(1, r))));
    const zeroX = fast ? 0 : 0n;

    const obsByX = new Array(r);
    const hField = new Float64Array(r);
    const Jmat = new Float64Array(r * r);
    const votes = [];

    for (let a = 0; a < r; ++a) {
      const sp = specs[a];
      const byX = new Map();
      let e1 = 0;
      if (sp.qx || sp.qz) {
        const rawObs = pushGroupObs(cOps, sp.qx, sp.qz, wires, maxObsTerms);
        for (const o of rawObs) {
          if (o.x === zeroX) e1 += o.re;
          let bucket = byX.get(o.x);
          if (!bucket) { bucket = []; byX.set(o.x, bucket); }
          bucket.push(o);
        }
      }
      obsByX[a] = byX;
      hField[a] = e1;
      if (Math.abs(e1) > 1e-16) votes.push({mask: bit(a), rhs: e1 < 0 ? 1 : 0, weight: Math.abs(e1)});
    }

    for (let a = 0; a < r; ++a) {
      for (let b = a + 1; b < r; ++b) {
        let c2 = 0;
        const sm = obsByX[a].size <= obsByX[b].size ? obsByX[a] : obsByX[b];
        const lg = sm === obsByX[a] ? obsByX[b] : obsByX[a];
        for (const [x, listA] of sm) {
          const listB = lg.get(x);
          if (!listB) continue;
          for (const oa of listA) for (const ob of listB) {
            const val = oa.re * ob.re - oa.im * ob.im;
            const anti = fast ? (pop32(oa.z & x) & 1) : signalParity(oa.z & x);
            c2 += anti ? -val : val;
          }
        }
        Jmat[a * r + b] = Jmat[b * r + a] = c2;
        if (Math.abs(c2) > 1e-16) votes.push({mask: bit(a) | bit(b), rhs: c2 < 0 ? 1 : 0, weight: Math.abs(c2)});
      }
    }

    // Closed-form Maximum-Weight Consistent F2 Gaussian Elimination:
    votes.sort((a, b) => b.weight - a.weight);
    const basis = [];
    for (const eqRow of votes) {
      let mk = eqRow.mask, rhs = eqRow.rhs;
      for (const b of basis) if (mk & b.piv) { mk ^= b.mask; rhs ^= b.rhs; }
      if (!mk) continue;
      const piv = lowBit(mk);
      for (const b of basis) if (b.mask & piv) { b.mask ^= mk; b.rhs ^= rhs; }
      basis.push({piv, mask: mk, rhs, weight: eqRow.weight});
    }
    let codeRref = 0n, pivMask = 0n;
    for (const b of basis) { pivMask |= b.piv; if (b.rhs) codeRref |= b.piv; }

    const flips = [];
    for (let c = 0; c < r; ++c) {
      const cb = bit(c);
      if (pivMask & cb) continue;
      let uFree = cb;
      for (const b of basis) if (b.mask & cb) uFree |= b.piv;
      flips.push({penalty: 0, flip: uFree});
    }
    for (const b of basis) flips.push({penalty: b.weight, flip: b.piv});
    flips.sort((a, b) => (a.penalty - b.penalty) || compare(a.flip, b.flip));

    let rrefList = [{code: codeRref, pen: 0}];
    for (let fIdx = 0; fIdx < Math.min(flips.length, 8); ++fIdx) {
      const fl = flips[fIdx];
      if (!fl.flip) continue;
      rrefList = rrefList.concat(rrefList.map(it => ({code: it.code ^ fl.flip, pen: it.pen + fl.penalty})))
        .sort((a, b) => a.pen - b.pen).slice(0, 12);
    }

    // Frustrated F2 Walsh-Ising energy maximization:
    const isingMap = new Map();
    for (let st = 0; st < 16; ++st) {
      const s = new Int8Array(r);
      for (let i = 0; i < r; ++i) {
        if (st === 0) s[i] = (codeRref & bit(i)) ? -1 : 1;
        else if (st === 1) s[i] = hField[i] >= 0 ? 1 : -1;
        else s[i] = (((st * 2654435761 + i * 2246822519) >>> 15) & 1) ? 1 : -1;
      }
      let imp = true, iter = 0;
      while (imp && iter < 12) {
        imp = false; ++iter;
        for (let i = 0; i < r; ++i) {
          let fld = hField[i];
          for (let j = 0; j < r; ++j) if (j !== i) fld += Jmat[i * r + j] * s[j];
          if (fld * s[i] < -1e-12) { s[i] = -s[i]; imp = true; }
        }
      }
      let code = 0n, E = 0;
      for (let i = 0; i < r; ++i) {
        if (s[i] < 0) code |= bit(i);
        E += hField[i] * s[i];
        for (let j = i + 1; j < r; ++j) E += Jmat[i * r + j] * s[i] * s[j];
      }
      isingMap.set(code, E);
    }
    const isingSeeds = [...isingMap.entries()].sort((a, b) => b[1] - a[1]).slice(0, 12).map(x => x[0]);
    return [...new Set([...rrefList.map(x => x.code), ...isingSeeds, 0n])];
  }

  // Fast bounded polynomial local Walsh-parity refinement (strict <= ~25ms budget per factor).
  function refineFactorPeaks(r, duals, seedCodes, evalAtU, cap, workWeight = 1) {
    const evalBudget = Math.min(1800, Math.max(48, Math.floor(8000000 / Math.max(1, workWeight))));
    let evalCount = 0;
    const uOfCode = code => {
      let u = 0n;
      for (let j = 0; j < r; ++j) if (code & bit(j)) u ^= duals[j];
      return u;
    };
    const cache = new Map();
    const scoreCode = code => {
      let lp = cache.get(code);
      if (lp === undefined) {
        ++evalCount;
        lp = evalAtU(uOfCode(code));
        cache.set(code, lp);
      }
      return lp;
    };
    const improvedEps = (cand, cur) => {
      if (cand[0] <= 0) return false;
      if (cur[0] <= 0) return true;
      if (cand[1] !== cur[1]) return cand[1] > cur[1];
      return cand[0] > cur[0] * (1 + 1e-13);
    };
    const climb1 = startCode => {
      let cur = startCode, curLp = scoreCode(cur), passes = 0;
      while (passes < 8 && evalCount < evalBudget) {
        ++passes;
        let bestC = cur, bestLp = curLp, got = false;
        for (let i = 0; i < r && evalCount < evalBudget; ++i) {
          const c1 = cur ^ bit(i), lp1 = scoreCode(c1);
          if (improvedEps(lp1, bestLp)) { bestLp = lp1; bestC = c1; got = true; }
        }
        if (!got) break;
        cur = bestC; curLp = bestLp;
      }
      return [cur, curLp];
    };
    const climb2Steepest = (startCode, startLp) => {
      let cur = startCode, curLp = startLp, passes = 0;
      while (passes < 6 && evalCount < evalBudget) {
        ++passes;
        let bestC = cur, bestLp = curLp, got = false;
        for (let i = 0; i < r && evalCount < evalBudget; ++i) {
          const ci = cur ^ bit(i), lpi = scoreCode(ci);
          if (improvedEps(lpi, bestLp)) { bestLp = lpi; bestC = ci; got = true; }
          for (let j = i + 1; j < r && evalCount < evalBudget; ++j) {
            const cij = ci ^ bit(j), lpij = scoreCode(cij);
            if (improvedEps(lpij, bestLp)) { bestLp = lpij; bestC = cij; got = true; }
          }
        }
        if (!got) break;
        cur = bestC; curLp = bestLp;
      }
      return [cur, curLp];
    };

    const peaks1 = new Map();
    const maxSeeds = Math.min(seedCodes.length, 16);
    for (let si = 0; si < maxSeeds && evalCount < evalBudget; ++si) {
      const [c1, lp1] = climb1(seedCodes[si]);
      peaks1.set(c1, lp1);
    }
    const peaks = new Map(peaks1);
    if (r <= 36 && evalCount < evalBudget) {
      const top1 = [...peaks1.entries()]
        .sort((a, b) => cmpLp(b[1], a[1]) || compare(a[0], b[0]))
        .slice(0, 4);
      for (const [c1, lp1] of top1) {
        if (evalCount >= evalBudget) break;
        const [c2, lp2] = climb2Steepest(c1, lp1);
        peaks.set(c2, lp2);
      }
    }
    // Iterative frontier expansion around the best discovered peaks in `cache`:
    for (let wave = 0; wave < 4 && evalCount < evalBudget; ++wave) {
      const frontier = [...cache.entries()]
        .filter(([, lp]) => lp[0] > 0)
        .sort((a, b) => cmpLp(b[1], a[1]) || compare(a[0], b[0]))
        .slice(0, Math.min(cap, 16));
      let added = 0;
      for (let fi = 0; fi < frontier.length && evalCount < evalBudget; ++fi) {
        const pk = frontier[fi][0];
        for (let i = 0; i < r && evalCount < evalBudget; ++i) {
          const ci = pk ^ bit(i);
          if (!cache.has(ci)) { scoreCode(ci); ++added; }
          if (wave === 0 && fi < 3 && r <= 22) {
            for (let j = i + 1; j < r && evalCount < evalBudget; ++j) {
              const cij = ci ^ bit(j);
              if (!cache.has(cij)) { scoreCode(cij); ++added; }
            }
          }
        }
      }
      if (!added) break;
    }
    const allPos = [];
    for (const [code, lp] of cache) if (lp[0] > 0) allPos.push({lp, code});
    allPos.sort((a, b) => cmpLp(b.lp, a.lp) || compare(a.code, b.code));
    if (allPos.length > cap) allPos.length = cap;
    return allPos;
  }

  // Unified polynomial-time factor decomposition + mode-dispatched wide-factor solver +
  // exact GF(2) probability-nullspace canonicalizer (`buildFreeSpace`).
  function polynomialCandidates(mode, circuit, ref, tables, frames, groups, n, requested, workspace) {
    const pivotEntries = [...ref.pivots.values()], P = pivotEntries.length;
    const pivotBitToU = new Map(pivotEntries.map((g, q) => [g.pivot, bit(q)]));
    const rawTrans = [];
    for (const table of tables) for (let j = table.freq; j < table.dirs.length; ++j) {
      const d = table.dirs[j] & ~ref.support; if (d) rawTrans.push(d);
    }
    for (const frame of frames) for (const d of frame.transDirs || frame.dirs || []) {
      const td = d & ~ref.support; if (td) rawTrans.push(td);
    }
    const transDirs = linearBasis(rawTrans), T = transDirs.length, D = P + T;
    // Build RREF basis over transDirs so any raw translation test mask `tm` maps to its exact reachable u-bits:
    const uWordDelta = [...pivotEntries.map(g => g.x), ...transDirs];
    const toUMask = (cm, tm = 0n) => {
      let m = 0n;
      for (const b of _bits(cm & ref.support)) m |= pivotBitToU.get(b) || 0n;
      if (tm) for (let r = 0; r < T; ++r) if (signalParity(tm & transDirs[r])) m |= bit(P + r);
      return m;
    };
    const uToCoords = u => { let c = 0n; for (const i of phaseIndices(u)) { if (i >= P) break; c ^= pivotEntries[i].pivot; } return c; };
    const uToTrans = u => { let t = 0n; for (let r = 0; r < T; ++r) if (u & bit(P + r)) t ^= transDirs[r]; return t; };
    const uToWord = u => { let w = ref.word; for (const i of phaseIndices(u)) w ^= uWordDelta[i]; return w; };

    function rrefRows(wMasks) {
      const basis = [];
      for (const [um, w] of wMasks) {
        let v = um;
        for (const row of basis) if (v & row.piv) { v ^= row.mask; row.w += w; }
        if (!v) continue;
        const piv = lowBit(v);
        for (const row of basis) if (row.mask & piv) row.mask ^= v;
        basis.push({piv, mask: v, w});
      }
      return basis;
    }

    const rawFactors = [];
    for (const table of tables) if (table.dirs.length) {
      const masks = [];
      for (let j = 0; j < table.freq; ++j) masks.push([table.dirs[j] & ref.support, 0n, 1]);
      // Map table translation bits onto dual tests in transDirs:
      const tDirsLocal = table.dirs.slice(table.freq).map(d => d & ~ref.support);
      if (tDirsLocal.length) {
        const tBas = [];
        for (let k = 0; k < tDirsLocal.length; ++k) {
          let v = tDirsLocal[k], id = bit(k);
          for (const row of tBas) if (v & row.piv) { v ^= row.v; id ^= row.id; }
          if (!v) continue;
          const piv = lowBit(v);
          for (const row of tBas) if (row.v & piv) { row.v ^= v; row.id ^= id; }
          tBas.push({piv, v, id});
        }
        for (let k = 0; k < tDirsLocal.length; ++k) {
          let test = 0n;
          for (const row of tBas) if (row.id & bit(k)) test |= row.piv;
          if (test) masks.push([0n, test, 1]);
        }
      }
      rawFactors.push({masks, work: 1, leaves: null, subOps: null, evalLp(coords, t) {
        let index = table.locate(t & table.mask, true);
        if (index < 0) return [0, -Infinity];
        for (let j = 0; j < table.freq; ++j) index |= signalParity(table.dirs[j] & coords) << j;
        return probToLp(table.weight(index));
      }});
    }
    for (const frame of frames) for (const f of frame.factors(workspace)) rawFactors.push(f);

    const bitUses = new Int32Array(D);
    const items = [];
    for (const f of rawFactors) {
      const uMasks = f.masks.map(([cm, tm, w = 1]) => [toUMask(cm, tm), w]).filter(([m]) => m);
      if (!uMasks.length) continue;
      const rows = rrefRows(uMasks);
      if (!rows.length) continue;
      const leaves = f.leaves ? f.leaves.map(l => ({...l, uMask: toUMask(l.mask[0], l.mask[1])})).filter(l => l.uMask) : null;
      for (const [m] of uMasks) for (const i of phaseIndices(m)) ++bitUses[i];
      items.push({rows, uMasks, leaves, subOps: f.subOps || null, work: f.work || 4, evalLp: f.evalLp});
    }

    // Merge overlapping small factors up to rank 10 (1,024 states, <0.5ms):
    for (let i = 0; i < items.length; ++i) {
      if (items[i].rows.length > 10) continue;
      for (let j = i + 1; j < items.length; ++j) {
        if (items[j].rows.length > 10) continue;
        const merged = rrefRows([...items[i].rows.map(r => [r.mask, r.w]), ...items[j].rows.map(r => [r.mask, r.w])]);
        if (merged.length < items[i].rows.length + items[j].rows.length && merged.length <= 10) {
          const fa = items[i], fb = items[j];
          items[i] = {rows: merged, uMasks: [...fa.uMasks, ...fb.uMasks], leaves: null, subOps: null,
            work: fa.work + fb.work, evalLp: (c, t) => mulLp(fa.evalLp(c, t), fb.evalLp(c, t))};
          items.splice(j, 1);
          j = i;
        }
      }
    }

    const cap = Math.max(requested * 2, 32);
    const entryOrder = (a, b) => cmpLp(b.lp, a.lp) || compare(a.code, b.code);
    const byLpWord = (a, b) => cmpLp(b.lp, a.lp) || compare(a.word, b.word);
    const eqBasis = [];
    let eqCount = 0;
    const solvedFactors = [];

    for (const item of items) {
      const r = item.rows.length;
      if (r <= 10) {
        const rows = item.rows.map(x => x.mask), duals = item.rows.map(x => x.piv);
        const total = 1 << r, entries = [];
        let u = 0n, maxLp = [0, -Infinity], minLp = [1, Infinity], posCount = 0;
        for (let i = 0; i < total; ++i) {
          if (i) u ^= duals[31 - Math.clz32(i & -i)];
          const g = i ^ (i >>> 1);
          const lp = item.evalLp(uToCoords(u), uToTrans(u));
          if (lp[0] > 0) {
            ++posCount;
            if (cmpLp(lp, maxLp) > 0) maxLp = lp;
            if (cmpLp(lp, minLp) < 0) minLp = lp;
            entries.push({lp, code: BigInt(g)});
          }
        }
        if (!entries.length) return [ref.word];
        if (posCount === total && maxLp[1] === minLp[1] && Math.abs(maxLp[0] - minLp[0]) <= 1e-14 * maxLp[0]) continue;
        entries.sort(entryOrder);
        solvedFactors.push({rows, entries});
        continue;
      }

      // Twin-symmetric linear-size Hamming-weight reduction (O(L) evaluations):
      if (item.leaves && item.leaves.length >= 2) {
        const privLeaves = [], usedPriv = new Set();
        for (const l of item.leaves) {
          let priv = -1;
          for (const idx of phaseIndices(l.uMask)) {
            if (bitUses[idx] === 1 && !usedPriv.has(idx)) {
              if (priv < 0 || uWordDelta[idx] < uWordDelta[priv]) priv = idx;
            }
          }
          if (priv >= 0) { usedPriv.add(priv); privLeaves.push({...l, priv, privBit: bit(priv)}); }
        }
        if (privLeaves.length >= 2) {
          const otherMasks = [];
          for (const [m, w] of item.uMasks) if (![...usedPriv].some(idx => Boolean(m & bit(idx)))) otherMasks.push([m, w]);
          for (const l of privLeaves) { const rest = l.uMask & ~l.privBit; if (rest) otherMasks.push([rest, 1]); }
          const hubRows = rrefRows(otherMasks), H = hubRows.length;
          if (H <= 5) {
            const allRows = [...hubRows.map(x => x.mask), ...privLeaves.map(l => l.uMask)];
            const budget = Math.max(32, 32 * privLeaves.length);
            let ok = true;
            const entries = [];
            for (let hCode = 0; hCode < (1 << H) && ok; ++hCode) {
              let uHub = 0n;
              for (let j = 0; j < H; ++j) if (hCode & (1 << j)) uHub ^= hubRows[j].piv;
              const baseWord = uToWord(uHub);
              const gMap = new Map();
              for (let li = 0; li < privLeaves.length; ++li) {
                const l = privLeaves[li], hb = bit(indexOfBit(uWordDelta[l.priv]));
                const p0 = signalParity(l.uMask & uHub), uZero = (baseWord & hb) ? 1 : 0;
                const parZero = p0 ^ uZero, sTheta = (parZero ^ l.flip) ? -l.theta : l.theta;
                const key = `${l.hub}:${sTheta}`;
                if (!gMap.has(key)) gMap.set(key, []);
                gMap.get(key).push({li, l, hb, uZero, parZero});
              }
              const gs = [...gMap.values()];
              let stCount = 1;
              for (const g of gs) { g.sort((a, b) => compare(a.hb, b.hb)); stCount *= (g.length + 1); if (stCount > budget) { ok = false; break; } }
              if (!ok) break;
              const hwCfgs = [], hws = new Int32Array(gs.length);
              const enumHw = (gi, uB) => {
                if (gi === gs.length) {
                  const lp = item.evalLp(uToCoords(uB), uToTrans(uB));
                  if (lp[0] > 0) hwCfgs.push({lp, hws: Array.from(hws)});
                  return;
                }
                const g = gs[gi];
                let uCur = uB;
                for (const itG of g) if (itG.uZero) uCur ^= itG.l.privBit;
                for (let hw = 0; hw <= g.length; ++hw) {
                  hws[gi] = hw; enumHw(gi + 1, uCur);
                  if (hw < g.length) uCur ^= g[hw].l.privBit;
                }
              };
              enumHw(0, uHub);
              hwCfgs.sort((a, b) => cmpLp(b.lp, a.lp));
              let emitted = 0;
              for (const cfg of hwCfgs) {
                if (emitted >= cap) break;
                let baseCode = BigInt(hCode);
                for (const g of gs) for (const {li, parZero} of g) if (parZero) baseCode |= bit(H + li);
                let partials = [baseCode];
                for (let gi = 0; gi < gs.length; ++gi) {
                  const g = gs[gi], hw = cfg.hws[gi];
                  if (!hw) continue;
                  const lim = bit(g.length), combs = [];
                  let comb = bit(hw) - 1n;
                  while (comb < lim && combs.length < cap - emitted) {
                    let mask = 0n;
                    for (const idx of phaseIndices(comb)) mask |= bit(H + g[idx].li);
                    combs.push(mask);
                    comb = nextCombBig(comb);
                  }
                  const nxt = [];
                  for (const a of partials) {
                    for (const b of combs) { nxt.push(a ^ b); if (nxt.length >= cap - emitted) break; }
                    if (nxt.length >= cap - emitted) break;
                  }
                  partials = nxt;
                }
                for (const code of partials) { entries.push({lp: cfg.lp, code}); if (++emitted >= cap) break; }
              }
            }
            if (ok && entries.length) {
              entries.sort(entryOrder);
              solvedFactors.push({rows: allRows, entries: entries.slice(0, cap)});
              continue;
            }
          }
        }
      }

      // Irreducible wide factor (r > 10): dispatch to the selected polynomial-time readout mechanism!
      const ordered = item.rows.slice().sort((a, b) => b.w - a.w);
      const rows = ordered.map(x => x.mask), duals = ordered.map(x => x.piv);
      const evalAtU = u => item.evalLp(uToCoords(u), uToTrans(u));
      // Locate subOps (from item.subOps or matching group's kept ops):
      let subOps = item.subOps;
      if (!subOps) {
        let touchMask = 0n;
        for (const u of duals) touchMask |= uToCoords(u) | uToTrans(u);
        for (const g of groups) {
          if (g.mask & touchMask) { subOps = g.ops.filter(op => !op.omitted); break; }
        }
      }
      let seedCodes;
      if (mode === "marginal") {
        seedCodes = wideWalshMarginalSeeds(subOps, r, duals, uToCoords, uToTrans, ref.support, cap);
      } else if (mode === "analytic") {
        seedCodes = wideAnalyticF2Seeds(subOps, r, duals, uToCoords, uToTrans, cap);
      } else {
        seedCodes = widePrefixMassSeeds(subOps, r, duals, uToCoords, uToTrans, cap);
      }
      const entries = refineFactorPeaks(r, duals, seedCodes, evalAtU, cap, item.work);
      if (entries.length) solvedFactors.push({rows, entries});
    }

    // Combine solvedFactors sequentially with GF(2)-consistent k-best beam:
    let beamRhs = [{rhs: 0n, lp: [1, 0]}];
    for (const f of solvedFactors) {
      const checks = [], pivots = [], localMap = [];
      for (let j = 0; j < f.rows.length; ++j) {
        let v = f.rows[j], comb = 0n;
        for (const b of eqBasis) if (v & b.piv) { v ^= b.mask; comb ^= b.src; }
        const jb = bit(j);
        if (!v) {
          let codeMask = jb;
          for (const [eb, pjb] of localMap) if (comb & eb) { codeMask ^= pjb; comb ^= eb; }
          checks.push({codeMask, comb});
        } else {
          const piv = lowBit(v), eb = bit(eqCount++);
          comb ^= eb;
          for (const b of eqBasis) if (b.mask & piv) { b.mask ^= v; b.src ^= comb; }
          eqBasis.push({piv, mask: v, src: comb});
          pivots.push({bit: jb, eqBit: eb});
          localMap.push([eb, jb]);
        }
      }
      const nextBeam = [];
      for (const st of beamRhs) {
        for (const entry of f.entries) {
          let ok = true;
          for (let c = 0; c < checks.length; ++c) {
            if (signalParity(entry.code & checks[c].codeMask) !== signalParity(checks[c].comb & st.rhs)) { ok = false; break; }
          }
          if (!ok) continue;
          let nr = st.rhs;
          for (const {bit: jb, eqBit} of pivots) if (entry.code & jb) nr |= eqBit;
          nextBeam.push({rhs: nr, lp: mulLp(st.lp, entry.lp)});
        }
      }
      if (!nextBeam.length) break;
      nextBeam.sort((a, b) => cmpLp(b.lp, a.lp));
      if (nextBeam.length > cap) nextBeam.length = cap;
      beamRhs = nextBeam;
    }

    const pivMask = eqBasis.reduce((m, b) => m | b.piv, 0n);
    const freeVecs = [];
    for (let c = 0; c < D; ++c) {
      const cb = bit(c);
      if (pivMask & cb) continue;
      let uFree = cb;
      for (const b of eqBasis) if (b.mask & cb) uFree |= b.piv;
      freeVecs.push(uToWord(uFree) ^ ref.word);
    }
    const {expand} = buildFreeSpace(freeVecs);
    const topWords = beamRhs.map(st => {
      let u = 0n;
      for (const b of eqBasis) if (signalParity(b.src & st.rhs)) u |= b.piv;
      return {word: uToWord(u), lp: st.lp};
    });
    return expand(topWords, requested, n, byLpWord);
  }

  // Push a diagonal frame through the next mixing Pauli without expanding
  // it into Pauli strings. D† X^a D acting at y contributes D(y^a)/D(y).
  // Only phases anticommuting with this shift change sign. A phase feeding
  // two mixers, or a mixer feeding another mixer, needs joint coefficients.
  function weightedFrame(ops, support) {
    const used = new Set(), schedule = [];
    for (const {x,z,k,theta} of ops) {
      if (x & ~support) return null;
      const sources = [];
      for (const prior of schedule) if (signalParity(z & prior.x)) {
        if ((prior.k & 1) || prior.sources.length || used.has(prior)) return null;
        used.add(prior);
        sources.push(prior);
      }
      schedule.push({x, z, k, theta, sources});
    }
    // In the readout coordinates, an isolated even-k rotation is a
    // diagonal phase. Its whole angle, including the sign, matters.
    const diagonal = [], mixers = [];
    for (const gate of schedule) {
      if (gate.sources.length || (gate.k & 1)) {
        const [c,s] = sincos(gate.theta/2);
        mixers.push({...gate, c, s});
      } else diagonal.push(gate);
    }
    const angle = (gate, y) => ((gate.k >> 1) ^ signalParity(gate.x & y)) ? -gate.theta : gate.theta;
    function value(coords) {
      let phase = 0;
      for (const gate of diagonal) phase -= angle(gate, coords)/2;
      let [a,b] = sincos(phase);
      for (const gate of mixers) {
        let ratio = 0;
        for (const prior of gate.sources) ratio += angle(prior, coords);
        let [u,v] = sincos(ratio);
        const k = (gate.k - 1 + 2*signalParity(gate.x & coords)) & 3;
        if (k & 1) [u,v] = [-v,u];
        if (k & 2) { u = -u; v = -v; }
        const re = gate.c + gate.s*u, im = gate.s*v;
        [a,b] = [a*re - b*im, a*im + b*re];
      }
      return complex(a,b);
    }
    const mask = ops.reduce((m,op) => m | op.x | op.z, 0n);
    function factors() {
      return mixers.map((gate, mi) => {
        const w = gate.theta * gate.theta || 1;
        const masks = [[gate.x & support, 0n, w]];
        const leaves = gate.sources.map((prior, li) => {
          const pw = prior.theta * prior.theta || 1;
          masks.push([prior.x & support, 0n, pw]);
          return {v: li, hub: mi, theta: prior.theta, mask: [prior.x & support, 0n], flip: (prior.k >> 1) & 1};
        });
        return {
          masks, leaves, subOps: [...gate.sources, gate], work: 1 + gate.sources.length,
          evalLp(coords) {
            let ratio = 0;
            for (const prior of gate.sources) ratio += angle(prior, coords);
            let [u, v] = sincos(ratio);
            const k = (gate.k - 1 + 2 * signalParity(gate.x & coords)) & 3;
            if (k & 1) [u, v] = [-v, u];
            if (k & 2) { u = -u; v = -v; }
            const re = gate.c + gate.s * u, im = gate.s * v;
            return probToLp(re * re + im * im);
          },
        };
      });
    }
    return {value, rotations:ops.length, mask, factors};
  }

  // Multiple rotations along one shift close on a single complex ratio
  // r = B(y ^ shift)/B(y), where B is relative to the Clifford reference.
  // With off-diagonal multiplier h this is a Möbius transformation
  // r' = (c*r - conj(h))/(c + h*r). Track the larger component so that
  // destructive interference at the target never makes a pole.
  function singleShiftFrame(ops, support) {
    const varying = ops.reduce((m, op) => m | op.x, 0n);
    if (varying & ~support) return null;
    let shift = 0n;
    for (const op of ops) {
      const m = op.z & varying;
      if (m && shift && m !== shift) return null;
      shift |= m;
    }
    if (!shift) return null;
    const gates = ops.map(({x,z,k,theta}) => {
      const [c,s] = sincos(theta/2);
      return {x, mixes:Boolean(z & varying), k, c, s};
    });
    function value(coords) {
      let y = coords, a = 1, b = 0, r = 1, t = 0;
      for (const {x,mixes,k,c,s} of gates) {
        const sine = ((k >> 1) ^ signalParity(x & y)) ? -s : s;
        if (!mixes) {
          [a,b] = [c*a + sine*b, c*b - sine*a];
          if (signalParity(x & shift)) {
            const u = c*c - sine*sine, v = 2*c*sine;
            [r,t] = [r*u - t*v, r*v + t*u];
          }
          continue;
        }
        const u = k & 1 ? sine : 0, v = k & 1 ? 0 : -sine;
        let fr = c + u*r - v*t, fi = u*t + v*r, gr = c*r - u, gi = c*t + v;
        if (gr*gr + gi*gi > fr*fr + fi*fi) {
          y ^= shift;
          [fr,fi,gr,gi] = [gr,gi,fr,fi];
        }
        [a,b] = [a*fr - b*fi, a*fi + b*fr];
        const norm = fr*fr + fi*fi;
        r = (gr*fr + gi*fi)/norm;
        t = (gi*fr - gr*fi)/norm;
      }
      return y === coords ? complex(a,b) : complex(a*r - b*t, a*t + b*r);
    }
    const mask = ops.reduce((m,op) => m | op.x | op.z, 0n);
    function factors() {
      const masks = [], leaves = [];
      let block = 0;
      ops.forEach((op, idx) => {
        const mixes = Boolean(op.z & varying), flips = signalParity(op.x & shift);
        if (!mixes && !flips) return;
        const w = op.theta * op.theta || 1;
        masks.push([op.x & support, 0n, w]);
        if (mixes) ++block;
        else if (!(op.k & 1)) leaves.push({v: idx, hub: block, theta: op.theta, mask: [op.x & support, 0n], flip: (op.k >> 1) & 1});
      });
      if (!masks.length) return [];
      return [{masks, leaves, subOps: ops, work: ops.length, evalLp: coords => probToLp(probability(value(coords)))}];
    }
    return {value, rotations:ops.length, mask, factors};
  }

  // Project past choices onto the remaining rows of the binary phase
  // matrix. Uses the caller's full work budget (uncapped when budget === null)
  // and compares natural vs greedy minimum-frontier elimination orders.
  function phaseStream(edges, mask, operand, budget = null) {
    function tryOrder(order) {
      const rows = new Map(), steps = [];
      let rem = mask, work = 0n, peak = 0;
      function insert(v) {
        while (v) {
          const p = lowBit(v);
          if (!rows.has(p)) { rows.set(p, v); return; }
          v ^= rows.get(p);
        }
      }
      for (let idx = 0; idx < order.length; ++idx) {
        const i = order[idx], p = bit(i);
        const stepWork = bit(rows.size);
        if (budget !== null && (stepWork > budget || work + stepWork > budget)) return null;
        work += stepWork;
        rem ^= p;
        const flip = edges[i] & rem;
        steps.push({p, flip, a: operand(i)});
        const old = rows.get(p);
        if (old) { rows.delete(p); insert(old ^ p); }
        insert(flip);
        if (budget !== null && bit(rows.size) > budget) return null;
        peak = Math.max(peak, rows.size);
      }
      return {steps, work, peak};
    }
    const natural = [...phaseIndices(mask)];
    const direct = tryOrder(natural);
    if ((direct && direct.peak <= 12) || natural.length > 512) return direct;
    const routed = [];
    let rem = mask, front = 0n;
    while (rem) {
      const pool = (front & rem) || rem;
      let bestI = -1, bestCost = 0x7fffffff;
      for (const cand of phaseIndices(pool)) {
        const c = bitCount((edges[cand] & rem) & ~front);
        if (c < bestCost) { bestCost = c; bestI = cand; if (c === 0) break; }
      }
      routed.push(bestI);
      rem ^= bit(bestI);
      front = (front | (edges[bestI] & rem)) & rem;
    }
    const alt = tryOrder(routed);
    if (!direct) return alt;
    if (!alt) return direct;
    return alt.work < direct.work ? alt : direct;
  }

  // Compile a signed polynomial sum. A vertex i has two scalar weights,
  // one for each s_i. An edge ij multiplies the term by (-1)^(s_i*s_j).
  // The graph is fixed across addresses. Conditioning changes only signs,
  // so both arms reuse the same instructions and the same scratch space.
  function foldPhaseGraph(edges, live, budget, priority = 0n) {
    const mLen = edges.length;
    const bits = edges.map((_, i) => bit(i));
    const degree = new Int32Array(mLen);
    const vHash = new Int32Array(mLen);
    const initHash = new Int32Array(mLen);
    for (let i = 0; i < mLen; ++i) {
      vHash[i] = (Math.imul(i + 1, 2654435761) ^ Math.imul(i + 19937, 2246822519)) | 0;
    }
    for (let i = 0; i < mLen; ++i) {
      const r = edges[i] & live;
      let d = 0, h = 0;
      for (const j of phaseIndices(r)) { ++d; h ^= vHash[j]; }
      degree[i] = d;
      initHash[i] = h;
    }
    const slot = bits.map((_, i) => i), used = bits.map(() => 0n);
    const root = {}, stack = [[root, live, 0n, 1n, degree, initHash]];
    let size = mLen, work = 0n, depth = 0, core = 0, liveRank = 0;
    while (stack.length) {
      let [node, mask, controls, visits, deg, rHash] = stack.pop();
      const steps = node.steps = [];
      function operand(i) {
        return {index: slot[i], sign: edges[i] & controls & ~used[i]};
      }
      function discard(i) {
        mask ^= bits[i];
        const hi = vHash[i];
        for (const j of phaseIndices(edges[i] & mask)) {
          --deg[j];
          rHash[j] ^= hi;
        }
      }
      let changed;
      do {
        changed = false;
        // O(1) incremental Zobrist hash buckets with exact BigInt row equality verification:
        const open = new Map(), closed = new Map();
        for (const i of phaseIndices(mask)) {
          const di = deg[i];
          let j, kind;
          if (di === 0) {
            kind = "scalar";
          } else if (di === 1) {
            kind = "leaf";
            j = indexOfBit(edges[i] & mask);
          } else {
            const ho = (rHash[i] ^ Math.imul(di, 0x9e3779b1)) | 0;
            const hc = ((rHash[i] ^ vHash[i]) ^ Math.imul(di + 1, 0x85ebca6b)) | 0;
            let row = null, candC;
            const candO = open.get(ho);
            if (candO !== undefined) {
              row = edges[i] & mask;
              if (typeof candO === "number") {
                if ((mask & bits[candO]) && deg[candO] === di && (edges[candO] & mask) === row) { kind = "equal"; j = candO; }
              } else {
                for (let k = 0; k < candO.length; ++k) {
                  const c = candO[k];
                  if ((mask & bits[c]) && deg[c] === di && (edges[c] & mask) === row) { kind = "equal"; j = c; break; }
                }
              }
            }
            if (j === undefined) {
              candC = closed.get(hc);
              if (candC !== undefined) {
                if (row === null) row = edges[i] & mask;
                const rowP = row | bits[i];
                if (typeof candC === "number") {
                  if ((mask & bits[candC]) && deg[candC] === di && ((edges[candC] & mask) | bits[candC]) === rowP) { kind = "opposite"; j = candC; }
                } else {
                  for (let k = 0; k < candC.length; ++k) {
                    const c = candC[k];
                    if ((mask & bits[c]) && deg[c] === di && ((edges[c] & mask) | bits[c]) === rowP) { kind = "opposite"; j = c; break; }
                  }
                }
              }
            }
            if (j === undefined) {
              if (candO === undefined) open.set(ho, i);
              else if (typeof candO === "number") open.set(ho, [candO, i]);
              else candO.push(i);
              if (candC === undefined) closed.set(hc, i);
              else if (typeof candC === "number") closed.set(hc, [candC, i]);
              else candC.push(i);
              continue;
            }
          }
          const step = {kind, a: operand(i)};
          if (j !== undefined) {
            step.b = operand(j);
            slot[j] = step.out = size++;
            used[j] = controls;
          }
          steps.push(step);
          discard(i);
          changed = true;
        }
      } while (changed && mask);
      if (node === root) core = bitCount(mask);
      work += visits * BigInt(steps.length);
      if (!mask) continue;
      if (budget !== null && work + visits > budget) return null;

      const parts = [];
      let remaining = mask;
      while (remaining) {
        let front = lowBit(remaining), part = 0n;
        while (front) {
          part |= front;
          let next = 0n;
          for (const i of phaseIndices(front)) next |= edges[i];
          front = next & remaining & ~part;
        }
        remaining ^= part;
        parts.push(part);
      }
      if (parts.length > 1) {
        node.parts = parts.map(part => {
          const child = {};
          // Components are vertex-disjoint within `mask`, so they can share `deg` and `rHash` safely!
          stack.push([child, part, controls, visits, deg, rHash]);
          return child;
        });
      } else {
        if (!controls && !priority) {
          const streamBudget = budget === null ? null : (budget > work ? budget - work : 0n);
          const stream = phaseStream(edges, mask, operand, streamBudget);
          if (stream) {
            node.stream = stream.steps;
            liveRank = Math.max(liveRank, stream.peak);
            work += stream.work;
            continue;
          }
        }
        let pivot = -1;
        for (const i of phaseIndices((mask & priority) || mask)) {
          if (pivot < 0 || deg[i] > deg[pivot]) pivot = i;
        }
        discard(pivot);
        node.pivot = operand(pivot);
        node.bit = bits[pivot];
        node.next = {};
        work += visits;
        depth = Math.max(depth, bitLength(visits));
        stack.push([node.next, mask, controls | node.bit, visits * 2n, deg, rHash]);
      }
    }
    if (budget !== null && work > budget) return null;
    return {root, size, work, core, depth, liveRank};
  }

  // Factor powers of two out of long products. Both complex components
  // use the same exponent, and addition aligns it before interference.
  function phaseScalar(real, imag, exponent = 0) {
    const mag = Math.max(Math.abs(real),Math.abs(imag));
    if (!mag) return czero;
    if (mag < 2**-256 || mag > 2**256) {
      const shift = Math.floor(Math.log2(mag)), scale = 2**shift;
      real /= scale;
      imag /= scale;
      exponent += shift;
    }
    return exponent ? {real, imag, exponent} : complex(real,imag);
  }
  function phaseNeg(z) {
    if (z instanceof Cyclotomic) return z.turn(4);
    if (z === czero) return z;
    return z.exponent ? {real:-z.real, imag:-z.imag, exponent:z.exponent} : cneg(z);
  }
  function phaseMul(a,b) {
    if (a instanceof Cyclotomic) return a.mul(b);
    return phaseScalar(a.real*b.real-a.imag*b.imag, a.real*b.imag+a.imag*b.real,
      (a.exponent || 0) + (b.exponent || 0));
  }
  function phaseAdd(a,b,sign = 1) {
    if (a instanceof Cyclotomic) return sign === 1 ? a.add(b) : a.sub(b);
    if (a === czero) return sign === 1 ? b : phaseNeg(b);
    if (b === czero) return a;
    const x = a.exponent || 0, y = b.exponent || 0, top = Math.max(x,y);
    const r = 2**(x-top), s = sign*2**(y-top);
    return phaseScalar(r*a.real+s*b.real, r*a.imag+s*b.imag, top);
  }
  function phaseValue(z) {
    if (!z.exponent) return z;
    const magnitude = z.exponent + Math.log2(Math.max(Math.abs(z.real), Math.abs(z.imag)));
    if (Math.abs(magnitude) < 450) {
      const s = 2**z.exponent;
      return complex(z.real*s,z.imag*s);
    }
    const s = Decimal.power2(z.exponent);
    return complex(s.mul(Decimal.fromFloat(z.real)), s.mul(Decimal.fromFloat(z.imag)));
  }

  function timesI(z,k) {
    if (z instanceof Cyclotomic) return z.turn(2*k);
    if (k & 1) z = phaseScalar(-z.imag, z.real, z.exponent);
    return k & 2 ? phaseNeg(z) : z;
  }

  // R = exp(-i θ P/2). To move an earlier R to the output, Q R =
  // R (R† Q R). For an anticommuting Q the adjoint is
  // cos(θ) Q + i sin(θ) P Q. The boundary R still uses half angles.
  function pauliWeights(theta, symbolic) {
    if (symbolic) {
      // Residual Clifford+T angles are ±π/4. Keep the adjoint in Z[ω,1/2].
      const s = Math.sign(theta), w = UNIT.turn(s);
      const cos = new Cyclotomic(0n,1n,0n,-1n,-1);
      return {cos, isin:cos.turn(2*s), u:UNIT.add(w), v:UNIT.sub(w), correction:-s};
    }
    const [c,s] = sincos(theta/2), [cos,sin] = sincos(theta);
    return {cos:complex(cos,0), isin:complex(0,sin), u:complex(c,0), v:complex(0,-s), correction:0};
  }

  // A column of the adjoint contains all earlier rotations acting on one
  // generator. A row acts on a whole downstream product by XOR of its
  // columns, since conjugation preserves products. Store the symplectic
  // commutator separately from the sign of multiplying P on the left.
  function pauliFrame(ops, symbolic, maxPairs = Infinity) {
    const F = phaseColumns(ops,"x"), G = phaseColumns(ops,"z"), angles = new Map();
    let width = 0, pairs = 0, correction = 0;
    const nodes = [];
    for (let j = 0; j < ops.length; ++j) {
      const {x, z, k, theta} = ops[j];
      if (!angles.has(theta)) angles.set(theta, pauliWeights(theta, symbolic));
      const weights = angles.get(theta);
      const later = -bit(j + 1), left = F.project(z) & later;
      const anti = left ^ (G.project(x) & later);
      pairs += bitCount(anti);
      if (pairs > maxPairs) return {nodes, F, width: BigInt(width), pairs, correction, symbolic};
      width = Math.max(width, bitLength(z));
      correction += weights.correction;
      nodes.push({x, z, k, anti, left, weights});
    }
    return {nodes, F, width:BigInt(width), pairs, correction, symbolic};
  }

  // A Pauli sum is keyed only by X,Z. Absorb i^k in the coefficient
  // before adding equal strings, so opposite terms cancel exactly in
  // the integer ring. No entry is indexed by a history of branch signs.
  function addPauli(sum, width, {x,z,k}, weight) {
    const key = (x << width) | z, old = sum.get(key);
    let w = timesI(weight,k);
    if (old) w = phaseAdd(old.weight,w);
    if (w instanceof Cyclotomic ? w.nonzero() : w.real || w.imag) {
      sum.set(key,{x,z,k:0,weight:w});
    } else if (old) sum.delete(key);
  }

  // B_m = R_0† ... R_(m-1)† P_m R_(m-1) ... R_0. Traverse earlier
  // rotations backwards. Each new P_j Q must itself be conjugated by
  // all the earlier rotations, including those commuting with P_m.
  function pushedGenerator({nodes,width,symbolic}, m, spend) {
    let terms = new Map(), involved = bit(m);
    addPauli(terms,width,nodes[m],symbolic ? UNIT : cone);
    for (let j=m-1; j>=0; --j) {
      const p = nodes[j];
      if (!(p.anti & involved)) continue;
      if (!spend(terms.size)) return null;
      const next = new Map();
      for (const q of terms.values()) {
        if (!signalParity((p.z & q.x) ^ (p.x & q.z))) {
          addPauli(next,width,q,q.weight);
        } else {
          addPauli(next,width,q,phaseMul(q.weight,p.weights.cos));
          addPauli(next,width,pauliProduct(p,q),phaseMul(q.weight,p.weights.isin));
        }
      }
      involved |= bit(j);
      terms = next;
    }
    return terms;
  }

  // Evaluate the operator product R(B_0)...R(B_last), including the
  // rotations pushed to the boundary. Only after the complete product
  // do we use Z^z |0> = |0> in the Clifford reference coordinates.
  // Terms are keyed by Pauli string (x,z), never by branch history,
  // and the whole frame is abandoned once workLimit merged terms
  // have been spent. For large Pauli spans keep the same adjoints
  // factored in masks.
  function bakedOperatorFrame(frame, mask, support, workLimit) {
    const {nodes,width,symbolic,correction} = frame;
    const size = Math.max(16,nodes.length), capacity = 8*size;
    const limit = workLimit ?? capacity*size;
    const rank = new Map(), dirs = new Map(), translations = mask & ~support;
    function insert(basis,x) {
      while (x) {
        const p = lowBit(x);
        if (!basis.has(p)) { basis.set(p,x); return; }
        x ^= basis.get(p);
      }
    }
    for (const p of nodes) {
      insert(rank,(p.x << width) | p.z);
      if (bit(rank.size) > BigInt(capacity)) return null;
      insert(dirs,p.x & translations);
    }
    let work = 0, product = new Map();
    const spend = count => (work += count) <= limit;
    addPauli(product,width,{x:0n,z:0n,k:0},symbolic ? UNIT : cone);
    for (let j=0; j<nodes.length; ++j) {
      const generator = pushedGenerator(frame,j,spend);
      if (!generator || !spend(product.size*(1+generator.size))) return null;
      const next = new Map(), {u,v} = nodes[j].weights;
      for (const a of product.values()) {
        addPauli(next,width,a,phaseMul(u,a.weight));
        const w = phaseMul(v,a.weight);
        for (const b of generator.values()) {
          addPauli(next,width,pauliProduct(a,b),phaseMul(w,b.weight));
        }
      }
      product = next;
    }
    const byShift = new Map(), boundary = new Map();
    for (const {x,weight} of product.values()) {
      const prior = byShift.get(x);
      byShift.set(x,prior ? phaseAdd(prior,weight) : weight);
    }
    for (const [x,w] of byShift) {
      const t = x & translations;
      if (!boundary.has(t)) boundary.set(t,[]);
      boundary.get(t).push([x & support,w]);
    }
    function value(coords,t) {
      let sum = symbolic ? NIL : czero;
      for (const [x,w] of boundary.get(t & translations) || []) {
        sum = phaseAdd(sum,w,signalParity(x & coords) ? -1 : 1);
      }
      return symbolic ? reducedPhase(sum,2*nodes.length,correction) : phaseValue(sum);
    }
    function factors() {
      const masks = [];
      for (const list of boundary.values()) for (const [x] of list) if (x) masks.push([x, 0n, 1]);
      for (const b of _bits(translations)) masks.push([0n, b, 1]);
      if (!masks.length) return [];
      return [{masks, leaves: null, work: Math.max(1, byShift.size), evalLp: (coords, t) => probToLp(probability(value(coords, t)))}];
    }
    return {value, dirs:[...dirs.values()], translations, rotations:nodes.length, factors,
      fixed:0, core:0, depth:0, liveRank:0, work:BigInt(work), terms:byShift.size};
  }

  // Zero-allocation Float64Array + SWAR bytecode compiler for numeric
  // phase plans (uncapped pivot bitwidth and uncapped GF(2) phaseStream rank).
  function compileFastPhasePlan(plan) {
    const pivotBits = [], bitToIdx = new Map();
    let maxStreamRank = 0;
    function scan(node) {
      if (node.parts) { for (const p of node.parts) scan(p); }
      else if (node.pivot) {
        if (!bitToIdx.has(node.bit)) {
          bitToIdx.set(node.bit, pivotBits.length);
          pivotBits.push(node.bit);
        }
        scan(node.next);
      }
    }
    scan(plan.root);
    const widePivots = pivotBits.length > 30;
    const toSignMask = big => {
      if (!big) return widePivots ? 0n : 0;
      if (widePivots) {
        let m = 0n;
        for (let i = 0; i < pivotBits.length; ++i) if (big & pivotBits[i]) m |= (1n << BigInt(i));
        return m;
      }
      let m = 0;
      for (let i = 0; i < pivotBits.length; ++i) if (big & pivotBits[i]) m |= (1 << i);
      return m;
    };
    const signFlip = (mask, ch) => {
      if (!mask) return 1;
      return (widePivots ? signalParity(mask & ch) : (pop32(mask & ch) & 1)) ? -1 : 1;
    };
    function compileStream(streamSteps) {
      let basis = [];
      const compiled = [];
      for (const {p, flip, a} of streamSteps) {
        const r = basis.length;
        maxStreamRank = Math.max(maxStreamRank, r);
        const nextBasis = [];
        const addSpan = v => {
          let rem = v;
          for (const b of nextBasis) if (rem & b.piv) rem ^= b.vec;
          if (!rem) return;
          const piv = rem & -rem;
          for (const b of nextBasis) if (b.vec & piv) b.vec ^= rem;
          nextBasis.push({piv, vec: rem, slot: 2 ** nextBasis.length});
        };
        for (let q = 0; q < r; ++q) addSpan(basis[q] & ~p);
        addSpan(flip);
        maxStreamRank = Math.max(maxStreamRank, nextBasis.length);
        const wideNext = nextBasis.length > 30;
        const encodeNext = v => {
          let rem = v;
          if (wideNext) {
            let code = 0n;
            for (let bi = 0; bi < nextBasis.length; ++bi) {
              const b = nextBasis[bi];
              if (rem & b.piv) { rem ^= b.vec; code |= (1n << BigInt(bi)); }
            }
            return Number(code);
          }
          let code = 0;
          for (let bi = 0; bi < nextBasis.length; ++bi) {
            const b = nextBasis[bi];
            if (rem & b.piv) { rem ^= b.vec; code |= (1 << bi); }
          }
          return code;
        };
        const uMap = new Float64Array(r);
        let hasPMask = 0n;
        for (let q = 0; q < r; ++q) {
          if (basis[q] & p) hasPMask |= (1n << BigInt(q));
          uMap[q] = encodeNext(basis[q] & ~p);
        }
        compiled.push({
          r, nextR: nextBasis.length, uMap,
          hasPMask32: r <= 30 ? Number(hasPMask) : 0,
          hasPMaskBig: hasPMask,
          flipCode: encodeNext(flip),
          aIdx: a.index, aSign: toSignMask(a.sign),
        });
        basis = nextBasis.map(b => b.vec);
      }
      return compiled;
    }
    function compileNode(node) {
      const steps = node.steps.map(st => ({
        kind: st.kind === "scalar" ? 0 : st.kind === "leaf" ? 1 : st.kind === "equal" ? 2 : 3,
        ai: st.a.index,
        as: toSignMask(st.a.sign),
        bi: st.b ? st.b.index : -1,
        bs: st.b ? toSignMask(st.b.sign) : (widePivots ? 0n : 0),
        oi: st.b ? st.out : -1,
      }));
      const pivPos = node.pivot ? bitToIdx.get(node.bit) : -1;
      return {
        steps,
        stream: node.stream ? compileStream(node.stream) : null,
        parts: node.parts ? node.parts.map(compileNode) : null,
        pivIdx: node.pivot ? node.pivot.index : -1,
        pivSign: node.pivot ? toSignMask(node.pivot.sign) : (widePivots ? 0n : 0),
        pivBit: pivPos < 0 ? (widePivots ? 0n : 0) : (widePivots ? (1n << BigInt(pivPos)) : (1 << pivPos)),
        next: node.next ? compileNode(node.next) : null,
      };
    }
    const cRoot = compileNode(plan.root);
    const re0 = new Float64Array(plan.size), im0 = new Float64Array(plan.size);
    const re1 = new Float64Array(plan.size), im1 = new Float64Array(plan.size);
    let stReA = null, stImA = null, stReB = null, stImB = null;
    function ensureStreamBuffers() {
      if (maxStreamRank <= 0 || stReA) return true;
      const stLen = 2 ** maxStreamRank;
      stReA = new Float64Array(stLen);
      stImA = new Float64Array(stLen);
      stReB = new Float64Array(stLen);
      stImB = new Float64Array(stLen);
      return true;
    }
    let outRe = 0, outIm = 0, outExp = 0;
    function run(nd, ch, meter) {
      let pr = 1, pi = 0, pe = 0;
      const stepsList = nd.steps, len = stepsList.length;
      for (let k = 0; k < len; ++k) {
        const st = stepsList[k], kind = st.kind, ai = st.ai;
        const ar = re0[ai], aim = im0[ai];
        const af = signFlip(st.as, ch);
        const br = af * re1[ai], bim = af * im1[ai];
        if (kind === 0) {
          const sr = ar + br, si = aim + bim;
          const nr = pr * sr - pi * si, ni = pr * si + pi * sr;
          pr = nr; pi = ni;
          const mag = Math.max(Math.abs(pr), Math.abs(pi));
          if (!mag) { outRe = 0; outIm = 0; outExp = 0; return; }
          if (mag < 2**-256 || mag > 2**256) {
            const sh = Math.floor(Math.log2(mag)), sc = 2**(-sh);
            pr *= sc; pi *= sc; pe += sh;
          }
          continue;
        }
        const bi = st.bi, oi = st.oi;
        const cr = re0[bi], cim = im0[bi];
        const bf = signFlip(st.bs, ch);
        const dr = bf * re1[bi], dim = bf * im1[bi];
        if (kind === 1) {
          const spr = ar + br, spi = aim + bim, smr = ar - br, smi = aim - bim;
          re0[oi] = cr * spr - cim * spi; im0[oi] = cr * spi + cim * spr;
          re1[oi] = dr * smr - dim * smi; im1[oi] = dr * smi + dim * smr;
        } else {
          const sgn = kind === 2 ? 1 : -1;
          re0[oi] = (ar * cr - aim * cim) + sgn * (br * dr - bim * dim);
          im0[oi] = (ar * cim + aim * cr) + sgn * (br * dim + bim * dr);
          re1[oi] = (ar * dr - aim * dim) + (br * cr - bim * cim);
          im1[oi] = (ar * dim + aim * dr) + (br * cim + bim * cr);
        }
      }
      if (meter) meter.advance(BigInt(len));
      if (nd.stream) {
        ensureStreamBuffers();
        let curR = stReA, curI = stImA, nxtR = stReB, nxtI = stImB;
        curR[0] = 1; curI[0] = 0;
        let sExp = 0;
        const steps = nd.stream;
        for (let si = 0; si < steps.length; ++si) {
          const {r, nextR, uMap, hasPMask32, hasPMaskBig, flipCode, aIdx, aSign} = steps[si];
          const nSize = 2 ** nextR;
          nxtR.fill(0, 0, nSize);
          nxtI.fill(0, 0, nSize);
          const ur = re0[aIdx], ui = im0[aIdx];
          const af = signFlip(aSign, ch);
          const vr = af * re1[aIdx], vi = af * im1[aIdx];
          const cSize = 2 ** r;
          if (meter) meter.tick(0n);
          if (r <= 30) {
            let restCode = 0, gray = 0;
            for (let step = 0; step < cSize; ++step) {
              if (meter && step && !(step & 16383)) meter.tick(BigInt(step));
              if (step) {
                const bitIdx = 31 - Math.clz32(step & -step);
                gray ^= (1 << bitIdx);
                restCode ^= uMap[bitIdx];
              }
              const zr = curR[gray], zi = curI[gray];
              if (!zr && !zi) continue;
              nxtR[restCode] += ur * zr - ui * zi;
              nxtI[restCode] += ur * zi + ui * zr;
              const fc = restCode ^ flipCode;
              if (hasPMask32 && (pop32(gray & hasPMask32) & 1)) {
                nxtR[fc] -= vr * zr - vi * zi;
                nxtI[fc] -= vr * zi + vi * zr;
              } else {
                nxtR[fc] += vr * zr - vi * zi;
                nxtI[fc] += vr * zi + vi * zr;
              }
            }
          } else {
            let restCode = 0n, gray = 0n;
            const flipBig = BigInt(flipCode);
            for (let step = 0n; step < BigInt(cSize); ++step) {
              if (meter && step && !(step & 16383n)) meter.tick(step);
              if (step) {
                const lb = step & -step;
                const bitIdx = bitLength(lb) - 1;
                gray ^= lb;
                restCode ^= BigInt(uMap[bitIdx]);
              }
              const gIdx = Number(gray);
              const zr = curR[gIdx], zi = curI[gIdx];
              if (!zr && !zi) continue;
              const rc = Number(restCode);
              nxtR[rc] += ur * zr - ui * zi;
              nxtI[rc] += ur * zi + ui * zr;
              const fc = Number(restCode ^ flipBig);
              if (hasPMaskBig && signalParity(gray & hasPMaskBig)) {
                nxtR[fc] -= vr * zr - vi * zi;
                nxtI[fc] -= vr * zi + vi * zr;
              } else {
                nxtR[fc] += vr * zr - vi * zi;
                nxtI[fc] += vr * zi + vi * zr;
              }
            }
          }
          if (meter) meter.advance(BigInt(cSize));
          const tmpR = curR, tmpI = curI;
          curR = nxtR; curI = nxtI; nxtR = tmpR; nxtI = tmpI;
          if ((si & 31) === 31 || si + 1 === steps.length) {
            let maxM = 0;
            for (let q = 0; q < nSize; ++q) {
              const m = Math.max(Math.abs(curR[q]), Math.abs(curI[q]));
              if (m > maxM) maxM = m;
            }
            if (!maxM) { outRe = 0; outIm = 0; outExp = 0; return; }
            if (maxM < 2**-200 || maxM > 2**200) {
              const sh = Math.floor(Math.log2(maxM)), sc = 2**(-sh);
              for (let q = 0; q < nSize; ++q) { curR[q] *= sc; curI[q] *= sc; }
              sExp += sh;
            }
          }
        }
        const sr = curR[0], si = curI[0];
        if (!sr && !si) { outRe = 0; outIm = 0; outExp = 0; return; }
        const nr = pr * sr - pi * si, ni = pr * si + pi * sr;
        pr = nr; pi = ni; pe += sExp;
        const mag = Math.max(Math.abs(pr), Math.abs(pi));
        if (mag < 2**-256 || mag > 2**256) {
          const sh = Math.floor(Math.log2(mag)), sc = 2**(-sh);
          pr *= sc; pi *= sc; pe += sh;
        }
      } else if (nd.parts) {
        for (let i = 0; i < nd.parts.length; ++i) {
          run(nd.parts[i], ch, meter);
          if (!outRe && !outIm) return;
          const nr = pr * outRe - pi * outIm, ni = pr * outIm + pi * outRe;
          pr = nr; pi = ni; pe += outExp;
          const mag = Math.max(Math.abs(pr), Math.abs(pi));
          if (mag < 2**-256 || mag > 2**256) {
            const sh = Math.floor(Math.log2(mag)), sc = 2**(-sh);
            pr *= sc; pi *= sc; pe += sh;
          }
        }
      } else if (nd.pivIdx >= 0) {
        const pi0 = nd.pivIdx;
        const ar = re0[pi0], aim = im0[pi0];
        const pf = signFlip(nd.pivSign, ch);
        const br = pf * re1[pi0], bim = pf * im1[pi0];
        if (meter) meter.advance(1n);
        run(nd.next, ch, meter);
        const r0 = ar * outRe - aim * outIm, i0 = ar * outIm + aim * outRe, e0 = outExp;
        run(nd.next, ch | nd.pivBit, meter);
        const r1 = br * outRe - bim * outIm, i1 = br * outIm + bim * outRe, e1 = outExp;
        let sr, si, se;
        if (!r0 && !i0) { sr = r1; si = i1; se = e1; }
        else if (!r1 && !i1) { sr = r0; si = i0; se = e0; }
        else {
          se = Math.max(e0, e1);
          const s0 = 2**(e0 - se), s1 = 2**(e1 - se);
          sr = s0 * r0 + s1 * r1; si = s0 * i0 + s1 * i1;
        }
        if (!sr && !si) { outRe = 0; outIm = 0; outExp = 0; return; }
        const nr = pr * sr - pi * si, ni = pr * si + pi * sr;
        pr = nr; pi = ni; pe += se;
        const mag = Math.max(Math.abs(pr), Math.abs(pi));
        if (mag < 2**-256 || mag > 2**256) {
          const sh = Math.floor(Math.log2(mag)), sc = 2**(-sh);
          pr *= sc; pi *= sc; pe += sh;
        }
      }
      outRe = pr; outIm = pi; outExp = pe;
    }
    const zeroChoice = widePivots ? 0n : 0;
    return {
      re0, im0, re1, im1, maxStreamRank, ensureStreamBuffers,
      eval(meter) { run(cRoot, zeroChoice, meter); return phaseScalar(outRe, outIm, outExp); },
    };
  }

  function sumPhaseGraph(plan, pairs, unit, meter) {
    function read({index, sign}, choices) {
      const pair = pairs[index];
      return sign && signalParity(sign & choices) ? [pair[0], phaseNeg(pair[1])] : pair;
    }
    function run(node, choices) {
      let product = unit;
      for (const step of node.steps) {
        const [a,b] = read(step.a, choices);
        if (step.kind === "scalar") {
          product = phaseMul(product, phaseAdd(a,b));
          continue;
        }
        const [c,d] = read(step.b, choices);
        if (step.kind === "leaf") {
          pairs[step.out] = [phaseMul(c,phaseAdd(a,b)), phaseMul(d,phaseAdd(a,b,-1))];
        } else {
          // Equal external neighborhoods depend only on s_i XOR s_j.
          // A mutual edge negates the 11 contribution in the even arm.
          pairs[step.out] = [phaseAdd(phaseMul(a,c),phaseMul(b,d),step.kind === "equal" ? 1 : -1),
            phaseAdd(phaseMul(a,d),phaseMul(b,c))];
        }
      }
      if (meter) meter.advance(BigInt(node.steps.length));
      if (node.stream) {
        let states = new Map([[0n,unit]]);
        for (const {p,flip,a} of node.stream) {
          const [u,v] = read(a, choices), next = new Map();
          function add(mask,z) {
            const prior = next.get(mask);
            next.set(mask, prior ? phaseAdd(prior,z) : z);
          }
          let processed = 0;
          for (const [mask,z] of states) {
            if (meter && !(processed++ & 16383)) meter.tick(BigInt(processed-1));
            const rest = mask & ~p;
            add(rest, phaseMul(u,z));
            add(rest ^ flip, phaseMul(mask & p ? phaseNeg(v) : v,z));
          }
          if (meter) meter.advance(BigInt(states.size));
          states = next;
        }
        product = phaseMul(product,states.get(0n));
      } else if (node.parts) {
        for (const part of node.parts) product = phaseMul(product, run(part,choices));
      } else if (node.pivot) {
        if (meter) meter.advance(1n);
        const [a,b] = read(node.pivot, choices);
        const zero = phaseMul(a, run(node.next,choices));
        const one = phaseMul(b, run(node.next,choices | node.bit));
        product = phaseMul(product, phaseAdd(zero,one));
      }
      return product;
    }
    return run(plan.root, 0n);
  }

  // Only used when estimates are allowed. Keep the address pivots and
  // an induced forest of strong rotations. Such a forest folds completely
  // by scalar and leaf updates. Admit extra controls while the worst-case
  // cost of a batch fits the quadratic work of constructing the signs.
  function phaseEstimate(ops, edges, live, mandatory, budget) {
    const parent = ops.map((_,i) => i);
    function root(i) {
      while (parent[i] !== i) i = parent[i] = parent[parent[i]];
      return i;
    }
    const importance = ops.map((op,i) => op.theta**2 / (1 + bitCount(edges[i] & live)));
    const order = [...phaseIndices(live & ~mandatory)].sort((a,b) => importance[b]-importance[a] || b-a);
    let keep = mandatory & live;
    for (const i of phaseIndices(keep)) {
      for (const j of phaseIndices(keep & edges[i] & (bit(i) - 1n))) parent[root(j)] = root(i);
    }
    const deferred = [];
    for (const i of order) {
      const roots = new Set();
      let cycle = false;
      for (const j of phaseIndices(keep & edges[i])) {
        const r = root(j);
        if (roots.has(r)) { cycle = true; break; }
        roots.add(r);
      }
      if (cycle) { deferred.push(i); continue; }
      for (const r of roots) parent[r] = i;
      keep |= bit(i);
    }
    // Admit all zero-branching leaves & twins (equal/opposite neighborhoods in keep),
    // then admit remaining deferred rotations up to actual folded phase-graph budget:
    const estBudget = budget !== null && budget < 32768n ? budget : 32768n;
    const open = new Map(), closed = new Map();
    for (const i of phaseIndices(keep)) {
      const row = edges[i] & keep, p = bit(i);
      open.set(row, i); closed.set(row | p, i);
    }
    const still = [];
    for (const i of deferred) {
      const row = edges[i] & keep, p = bit(i);
      if (!row || bitCount(row) <= 1 || open.has(row) || closed.has(row | p)) {
        keep |= p; open.set(row, i); closed.set(row | p, i);
      } else still.push(i);
    }
    let extra = 0n, batch = 16n * BigInt(Math.max(16, ops.length));
    for (const i of still) {
      if (batch * 2n > estBudget) break;
      batch *= 2n;
      const p = bit(i);
      keep |= p;
      extra |= p;
    }
    return {keep, extra};
  }

  // Solve the address constraints before summing any branches. For
  // s_p = t XOR parity(A), replace its two weights by the sum and
  // difference coefficients of that parity. Edges to the old neighbors
  // B contribute (-1)^(parity(A)*parity(B) + t*parity(B)).
  function polynomialFrame({ops,mask}, support, budget, omit, symbolic, skipEstimate = false) {
    const translations = mask & ~support;
    const F = phaseColumns(ops,"x"), G = phaseColumns(ops,"z");
    const Wo = F.Wo;
    const fW = new Uint32Array(Wo), gW = new Uint32Array(Wo), eW = new Uint32Array(Wo);
    const edges = ops.map(({x, z}, j) => {
      F.projectWords(z, fW);
      G.projectWords(x, gW);
      const jw = j >>> 5, jb = j & 31;
      for (let w = 0; w < jw; ++w) eW[w] = fW[w];
      const lowMask = jb === 0 ? 0 : (((1 << jb) - 1) >>> 0);
      const highMask = jb === 31 ? 0 : ((~((1 << (jb + 1)) - 1)) >>> 0);
      eW[jw] = ((fW[jw] & lowMask) | (gW[jw] & highMask)) >>> 0;
      for (let w = jw + 1; w < Wo; ++w) eW[w] = gW[w];
      return wordsToBigInt(eW, 0, Wo);
    });
    const rows = new Map(), checks = [], dirs = [];
    for (const b of _bits(translations)) {
      let row = F.columns.get(b), test = b;
      for (const [p,r] of rows) if (row & p) { row ^= r.row; test ^= r.test; }
      if (!row) { checks.push(test); continue; }
      const p = lowBit(row);
      for (const r of rows.values()) if (r.row & p) { r.row ^= row; r.test ^= test; }
      rows.set(p, {row,test});
    }
    let live = bit(ops.length)-1n;
    const substitutions = [];
    for (const [p,{row,test}] of rows) {
      const i = indexOfBit(p), a = row ^ p, b = edges[i] & live;
      dirs.push(ops[i].x & translations);
      substitutions.push({i, p, test, a, b});
      if (!a) { live ^= p; continue; }
      // The diagonal of the binary product is a linear sign.
      for (const j of phaseIndices(a)) edges[j] ^= b & ~bit(j);
      for (const j of phaseIndices(b)) edges[j] ^= a & ~bit(j);
      for (const j of phaseIndices(a ^ b)) edges[j] ^= p;
      edges[i] = a;
    }
    let plan = foldPhaseGraph(edges, live, budget);
    if (!plan) {
      if (skipEstimate) {
        omit(ops[0]);
        return {value: () => czero, dirs: [], translations: 0n, rotations: 0, factors: () => [],
          fixed: 0, core: 0, depth: 0, liveRank: 0, work: 0n};
      }
      const mandatory = substitutions.reduce((m,r) => m | r.p, 0n);
      const {keep, extra} = phaseEstimate(ops, edges, live, mandatory, budget);
      for (const i of phaseIndices(live & ~keep)) omit(ops[i]);
      live = keep;
      plan = foldPhaseGraph(edges, live, null, extra);
    }
    // For theta = +/- pi/4 use the same integer ring as exactSignals.
    // Factor out exp(-i theta/2)/2 from both choices, and 1/2 for
    // each nonconstant address substitution.
    const unit = symbolic ? UNIT : cone;
    let correction = 0, power = 0;
    const weights = ops.map(op => {
      if (op.omitted) return null;
      if (!symbolic) return sincos(op.theta/2);
      const s = Math.sign(op.theta);
      correction -= s;
      power += 2;
      return [UNIT.add(UNIT.turn(s)), UNIT.sub(UNIT.turn(s))];
    });
    for (const {a} of substitutions) if (a) power += 2;
    let useFast = Boolean(!symbolic && compileFastPhasePlan(plan));
    const fastMain = useFast ? compileFastPhasePlan(plan) : null;
    function ensureBuffers() {
      if (fastMain) fastMain.ensureStreamBuffers();
    }
    function value(coords, t, workspace, progress) {
      for (const test of checks) if (signalParity(test & t)) return symbolic ? phaseResult(NIL,0) : czero;
      if (useFast && fastMain) {
        try {
          const {re0, im0, re1, im1} = fastMain;
          for (let i = 0; i < ops.length; ++i) {
            if (!weights[i]) continue;
            const op = ops[i], [c, s] = weights[i];
            const k = (op.k - 1 + 2 * signalParity(op.x & coords)) & 3;
            const v = k & 2 ? -s : s;
            re0[i] = c; im0[i] = 0;
            if (k & 1) { re1[i] = 0; im1[i] = v; }
            else { re1[i] = v; im1[i] = 0; }
          }
          let factor = cone, signs = 0n;
          for (const {i, p, test, a, b} of substitutions) {
            const target = signalParity(test & t);
            const ur = re0[i], ui = im0[i];
            const sf = (signs & p) ? -1 : 1;
            const vr = sf * re1[i], vi = sf * im1[i];
            signs &= ~p;
            if (target) signs ^= b;
            if (!a) {
              factor = phaseMul(factor, target ? complex(vr, vi) : complex(ur, ui));
            } else {
              signs ^= a & b;
              re0[i] = (ur + vr) / 2; im0[i] = (ui + vi) / 2;
              re1[i] = (ur - vr) / 2; im1[i] = (ui - vi) / 2;
              if (target) signs ^= p;
            }
          }
          for (const i of phaseIndices(signs & live)) { re1[i] = -re1[i]; im1[i] = -im1[i]; }
          return phaseValue(phaseMul(factor, fastMain.eval(amplitudeMeter(plan.work,progress))));
        } catch (err) {
          if (!(err instanceof RangeError)) throw err;
          useFast = false;
        }
      }
      const pairs = new Array(plan.size);
      for (let i=0; i<ops.length; ++i) {
        if (!weights[i]) continue;
        const op = ops[i], [c,s] = weights[i];
        const k = (op.k - 1 + 2*signalParity(op.x & coords)) & 3;
        if (symbolic) { pairs[i] = [c, s.turn(2*(k+1))]; continue; }
        const v = k & 2 ? -s : s;
        pairs[i] = [complex(c,0), k & 1 ? complex(0,v) : complex(v,0)];
      }
      let factor = unit, signs = 0n;
      for (const {i,p,test,a,b} of substitutions) {
        const target = signalParity(test & t), u = pairs[i][0];
        const v = signs & p ? phaseNeg(pairs[i][1]) : pairs[i][1];
        signs &= ~p;
        if (target) signs ^= b;
        if (!a) {
          factor = phaseMul(factor, target ? v : u);
        } else {
          signs ^= a & b;
          pairs[i] = symbolic ? [u.add(v),u.sub(v)] : [complex((u.real+v.real)/2, (u.imag+v.imag)/2),
            complex((u.real-v.real)/2, (u.imag-v.imag)/2)];
          if (target) signs ^= p;
        }
      }
      for (const i of phaseIndices(signs & live)) pairs[i][1] = phaseNeg(pairs[i][1]);
      const result = phaseMul(factor, sumPhaseGraph(plan, pairs, unit, amplitudeMeter(plan.work,progress)));
      if (!symbolic) return phaseValue(result);
      return reducedPhase(result, power, correction);
    }
    function factors() {
      const signT = ops.map(() => 0n), signC = new Uint8Array(ops.length);
      const subPre = new Map(), list = [];
      for (const {i, test, a, b} of substitutions) {
        const preT = signT[i], preC = signC[i];
        signT[i] = 0n; signC[i] = 0;
        for (const j of phaseIndices(b)) signT[j] ^= test;
        if (!a) {
          if (!weights[i]) continue;
          const [u, v] = weights[i];
          const lp0 = symbolic ? probToLp(phaseResult(u, 0).score) : probToLp(u * u);
          const lp1 = symbolic ? probToLp(phaseResult(v, 0).score) : probToLp(v * v);
          if (cmpLp(lp0, lp1)) {
            list.push({
              masks: [[0n, test, ops[i].theta * ops[i].theta || 1]], leaves: null, work: 1,
              evalLp: (_, t) => signalParity(test & t) ? lp1 : lp0,
            });
          }
        } else {
          for (const j of phaseIndices(a & b)) signC[j] ^= 1;
          subPre.set(i, {preT, preC});
          signT[i] ^= test;
        }
      }
      const rootSteps = plan.root.steps;
      const producer = new Map();
      for (let si = 0; si < rootSteps.length; ++si) {
        const st = rootSteps[si];
        if (st.out !== undefined) producer.set(st.out, si);
      }
      function collectSlots(node, out) {
        for (const st of node.steps) {
          out.add(st.a.index);
          if (st.b) out.add(st.b.index);
        }
        if (node.stream) for (const st of node.stream) out.add(st.a.index);
        if (node.parts) for (const part of node.parts) collectSlots(part, out);
        if (node.pivot) { out.add(node.pivot.index); collectSlots(node.next, out); }
      }
      function makeSubFactor(seedSlots, buildRoot) {
        const neededSteps = new Set(), vertsSet = new Set();
        const queue = [...seedSlots];
        while (queue.length) {
          const slot = queue.pop();
          if (slot < ops.length) {
            if (weights[slot]) vertsSet.add(slot);
          } else if (producer.has(slot)) {
            const si = producer.get(slot);
            if (!neededSteps.has(si)) {
              neededSteps.add(si);
              const st = rootSteps[si];
              queue.push(st.a.index);
              if (st.b) queue.push(st.b.index);
            }
          }
        }
        const verts = [...vertsSet].sort((a, b) => a - b);
        if (!verts.length) return;
        const subSteps = [...neededSteps].sort((a, b) => a - b).map(si => rootSteps[si]);
        const subRoot = buildRoot(subSteps);
        const subPlan = {root: subRoot, size: plan.size};
        // Any two non-substitution vertices with the exact same live
        // neighbor mask and k-parity are graph-automorphism twins.
        const leaves = [];
        for (const v of verts) {
          if (subPre.has(v)) continue;
          leaves.push({
            v, hub: `${edges[v] & live}:${ops[v].k & 1}`, theta: ops[v].theta,
            mask: [ops[v].x & support, signT[v]],
            flip: ((ops[v].k >> 1) & 1) ^ signC[v],
          });
        }
        const masks = [];
        for (const v of verts) {
          const w = ops[v].theta * ops[v].theta || 1;
          const pre = subPre.get(v);
          if (pre) {
            masks.push([ops[v].x & support, pre.preT, w]);
            if (signT[v]) masks.push([0n, signT[v], w]);
          } else {
            masks.push([ops[v].x & support, signT[v], w]);
          }
        }
        const fastSub = !symbolic ? compileFastPhasePlan(subPlan) : null;
        const scratch = fastSub ? null : new Array(plan.size);
        function evalLp(coords, t) {
          for (const test of checks) if (signalParity(test & t)) return [0, -Infinity];
          if (fastSub) {
            const {re0, im0, re1, im1} = fastSub;
            for (let idx = 0; idx < verts.length; ++idx) {
              const v = verts[idx], op = ops[v], [c, s] = weights[v];
              const k = (op.k - 1 + 2 * signalParity(op.x & coords)) & 3;
              const sv = k & 2 ? -s : s;
              let ur = c, ui = 0, vr = k & 1 ? 0 : sv, vi = k & 1 ? sv : 0;
              const pre = subPre.get(v);
              if (pre) {
                if (signalParity(pre.preT & t) ^ pre.preC) { vr = -vr; vi = -vi; }
                const sr = (ur + vr) / 2, si = (ui + vi) / 2;
                vr = (ur - vr) / 2; vi = (ui - vi) / 2;
                ur = sr; ui = si;
              }
              if (signalParity(signT[v] & t) ^ signC[v]) { vr = -vr; vi = -vi; }
              re0[v] = ur; im0[v] = ui; re1[v] = vr; im1[v] = vi;
            }
            const z = fastSub.eval();
            const mag2 = z.real * z.real + z.imag * z.imag;
            if (!(mag2 > 0)) return [0, -Infinity];
            return normLp(mag2, 2 * (z.exponent || 0));
          }
          for (let idx = 0; idx < verts.length; ++idx) {
            const v = verts[idx], op = ops[v], [c, s] = weights[v];
            const k = (op.k - 1 + 2 * signalParity(op.x & coords)) & 3;
            let u0, v0;
            if (symbolic) {
              u0 = c; v0 = s.turn(2 * (k + 1));
            } else {
              const sv = k & 2 ? -s : s;
              u0 = complex(c, 0); v0 = k & 1 ? complex(0, sv) : complex(sv, 0);
            }
            const pre = subPre.get(v);
            if (pre) {
              if (signalParity(pre.preT & t) ^ pre.preC) v0 = phaseNeg(v0);
              const sum = symbolic ? u0.add(v0) : complex((u0.real + v0.real) / 2, (u0.imag + v0.imag) / 2);
              const diff = symbolic ? u0.sub(v0) : complex((u0.real - v0.real) / 2, (u0.imag - v0.imag) / 2);
              u0 = sum; v0 = diff;
            }
            if (signalParity(signT[v] & t) ^ signC[v]) v0 = phaseNeg(v0);
            scratch[v] = [u0, v0];
          }
          const z = sumPhaseGraph(subPlan, scratch, unit);
          if (symbolic) return probToLp(phaseResult(z, 0).score);
          const mag2 = z.real * z.real + z.imag * z.imag;
          if (!(mag2 > 0)) return [0, -Infinity];
          return normLp(mag2, 2 * (z.exponent || 0));
        }
        const hasBranch = Boolean(subRoot.parts || subRoot.pivot || subRoot.stream);
        let subOps = null;
        if (verts.length > 8) {
          // Close verts over any translation substitution pivots touching them so
          // subOps is an exact unitary rotation sequence in signalRotations coords.
          const opSet = new Set(verts);
          let grown = true;
          while (grown) {
            grown = false;
            for (const sub of substitutions) {
              if (!weights[sub.i]) continue;
              let touches = opSet.has(sub.i);
              if (!touches) {
                for (const v of opSet) {
                  const vb = bit(v);
                  if ((sub.a & vb) || (sub.b & vb)) { touches = true; break; }
                }
              }
              if (touches) {
                if (!opSet.has(sub.i)) { opSet.add(sub.i); grown = true; }
                for (const j of phaseIndices(sub.a | sub.b)) {
                  if (weights[j] && !opSet.has(j)) { opSet.add(j); grown = true; }
                }
              }
            }
          }
          subOps = [...opSet].sort((a, b) => a - b).map(j => ops[j]);
        }
        list.push({masks, leaves, subOps, work: hasBranch ? Math.max(Number(plan.work), subSteps.length + 1) : Math.max(1, subSteps.length + 1), evalLp});
      }

      for (const st of rootSteps) {
        if (st.kind !== "scalar") continue;
        const ai = st.a.index;
        if (ai < ops.length && !subPre.has(ai) && !(ops[ai].k & 1)) continue; // |cos +- i sin|^2 === 1
        makeSubFactor([ai], subSteps => ({steps: [...subSteps, st]}));
      }
      if (plan.root.parts) {
        for (const part of plan.root.parts) {
          const slots = new Set();
          collectSlots(part, slots);
          makeSubFactor(slots, subSteps => ({steps: subSteps, parts: [part]}));
        }
      } else if (plan.root.stream || plan.root.pivot) {
        const slots = new Set();
        if (plan.root.stream) for (const st of plan.root.stream) slots.add(st.a.index);
        if (plan.root.pivot) { slots.add(plan.root.pivot.index); collectSlots(plan.root.next, slots); }
        makeSubFactor(slots, subSteps => ({...plan.root, steps: subSteps}));
      }
      return list;
    }
    const fixed = substitutions.filter(r => !r.a).length;
    return {value, ensureBuffers, dirs, translations, mask, factors,
      core:plan.core, depth:plan.depth, liveRank:plan.liveRank, work:plan.work,
      rotations:bitCount(live)+fixed, fixed};
  }

  // Finish the dependencies of one output wire and its last partner
  // together. Only CX joins wires in the Clifford plan. Preserving each
  // wire's order interchanges only disjoint gates, so their conjugated
  // rotations commute. The exported equation stays in source order.
  function phaseOrder(n, plan, rotations) {
    const last = Array(n).fill(null), partner = Array.from({length:n}, (_,q) => q);
    const order = new Map();
    let index = 0;
    for (const [op,a,b] of plan) {
      if (op === "r") last[a] = {left:last[a], rotation:rotations[index++]};
      if (op === "cx") {
        last[a] = last[b] = {left:last[a], right:last[b]};
        partner[a] = b;
        partner[b] = a;
      }
    }
    for (let q = 0; q < n; ++q) {
      const stack = [last[partner[q]], last[q]];
      while (stack.length) {
        const node = stack[stack.length-1];
        if (!node || node.done) { stack.pop(); continue; }
        if (node.left && !node.left.done) stack.push(node.left);
        else if (node.right && !node.right.done) stack.push(node.right);
        else {
          if (node.rotation) order.set(node.rotation, order.size);
          node.done = true;
          stack.pop();
        }
      }
    }
    return (a,b) => order.get(a)-order.get(b);
  }

  // Reverse Cuthill-McKee (RCM) wire-routed topological causal schedules on the CX coupling graph,
  // reducing live active-bit cutwidth across multi-stride 20-cycle circuits:
  function phaseOrdersRouted(n, plan, rotations) {
    const last = Array(n).fill(null), partner = Array.from({length: n}, (_, q) => q);
    const adj = Array.from({length: n}, () => new Set());
    let index = 0;
    for (const [op, a, b] of plan) {
      if (op === "r") last[a] = {left: last[a], right: null, rotation: rotations[index++]};
      else if (op === "cx") {
        last[a] = last[b] = {left: last[a], right: last[b], rotation: null};
        partner[a] = b; partner[b] = a;
        adj[a].add(b); adj[b].add(a);
      }
    }
    const visited = new Uint8Array(n), rcm = [];
    while (rcm.length < n) {
      let start = 0, bestDeg = Infinity;
      for (let q = 0; q < n; ++q) {
        if (!visited[q] && adj[q].size < bestDeg) { bestDeg = adj[q].size; start = q; }
      }
      const queue = [start];
      visited[start] = 1;
      while (queue.length) {
        const u = queue.shift();
        rcm.push(u);
        const nbrs = [...adj[u]].filter(v => !visited[v]).sort((x, y) => adj[x].size - adj[y].size);
        for (const v of nbrs) { visited[v] = 1; queue.push(v); }
      }
    }
    function buildOrder(wires, withPartner) {
      const done = new Set(), ord = new Map();
      for (const q of wires) {
        const stack = withPartner ? [last[partner[q]], last[q]] : [last[q]];
        while (stack.length) {
          const node = stack[stack.length - 1];
          if (!node || done.has(node)) { stack.pop(); continue; }
          if (node.left && !done.has(node.left)) stack.push(node.left);
          else if (node.right && !done.has(node.right)) stack.push(node.right);
          else {
            if (node.rotation && !ord.has(node.rotation)) ord.set(node.rotation, ord.size);
            done.add(node);
            stack.pop();
          }
        }
      }
      return (a, b) => (ord.get(a) ?? 0) - (ord.get(b) ?? 0);
    }
    const rev = rcm.slice().reverse();
    return [buildOrder(rcm, false), buildOrder(rcm, true), buildOrder(rev, false), buildOrder(rev, true)];
  }

  // At cut j a history has label L = XOR of the f_i chosen so far.
  // Its only future uses are g_k.L for k > j and the final translation.
  // Keep exactly these parities on the span of the prefix f_i. Histories
  // with the same answers have identical continuations, so their complex
  // amplitudes can be added, even when the sum cancels to zero.
  function jointPhaseFrame({ops, mask}, support, full, limit) {
    const translations = mask & ~support;
    const maxBit = Math.max(1, bitLength(mask | support));
    const W = Math.max(1, (maxBit + 31) >>> 5);
    const mLen = ops.length;
    const pivBasis = new Int32Array(maxBit).fill(-1);
    const basisM = new Uint32Array(maxBit * W);
    const colWords = new Uint32Array(maxBit * W);
    const stepCode = new Uint32Array(mLen * W), stepAdded = new Int32Array(mLen).fill(-1);
    const curM = new Uint32Array(W);
    let bSize = 0;

    for (let j = 0; j < mLen; ++j) {
      bigIntToWords(ops[j].x, curM, 0, W);
      const cOff = j * W;
      for (let w = 0; w < W; ++w) {
        while (curM[w]) {
          const pBit = (w << 5) + 31 - Math.clz32(curM[w] & -curM[w]);
          const rIdx = pivBasis[pBit];
          if (rIdx < 0) {
            const id = bSize++;
            pivBasis[pBit] = id;
            basisM.set(curM, id * W);
            const idw = id >>> 5, idm = (1 << (id & 31)) >>> 0;
            stepCode[cOff + idw] |= idm;
            for (let kw = w; kw < W; ++kw) {
              let mv = curM[kw];
              while (mv) {
                const qb = (kw << 5) + 31 - Math.clz32(mv & -mv);
                colWords[qb * W + idw] |= idm;
                mv &= mv - 1;
              }
            }
            stepAdded[j] = id;
            w = W;
            break;
          }
          const rM = rIdx * W;
          for (let kw = w; kw < W; ++kw) curM[kw] ^= basisM[rM + kw];
          stepCode[cOff + (rIdx >>> 5)] ^= (1 << (rIdx & 31)) >>> 0;
        }
      }
    }

    const Wb = Math.max(1, (bSize + 31) >>> 5);
    const rows = new Map();
    const useBigSlots = limit > 30;
    let live = useBigSlots ? 0n : 0, width = 0;
    const prefixW = new Uint32Array(Wb);
    for (let id = 0; id < bSize; ++id) prefixW[id >>> 5] |= (1 << (id & 31)) >>> 0;
    const vScratch = new Uint32Array(W), opZWords = new Uint32Array(W);

    function insertWords(vArr, output = 0n, preferred = useBigSlots ? 0n : 0) {
      let test = useBigSlots ? 0n : 0;
      for (let w = 0; w < Wb; ++w) {
        while (vArr[w]) {
          const pBit = (w << 5) + 31 - Math.clz32(vArr[w] & -vArr[w]);
          const row = rows.get(pBit);
          if (!row) {
            if (rows.size >= limit) return useBigSlots ? -1n : -1;
            const slot = useBigSlots
              ? (preferred || ((live + 1n) & ~live))
              : ((preferred || ((live + 1) & ~live)) >>> 0);
            const copy = new Uint32Array(Wb);
            copy.set(vArr.subarray(0, Wb));
            rows.set(pBit, {v: copy, slot, output});
            live |= slot;
            width = Math.max(width, useBigSlots ? bitLength(slot) : (32 - Math.clz32(slot)));
            return test | slot;
          }
          const rv = row.v;
          for (let kw = w; kw < Wb; ++kw) vArr[kw] ^= rv[kw];
          test ^= row.slot;
          output ^= row.output;
        }
      }
      return test;
    }

    for (const b of _bits(translations)) {
      const qb = indexOfBit(b);
      vScratch.set(colWords.subarray(qb * W, qb * W + Wb));
      const res = insertWords(vScratch, b);
      if (useBigSlots ? (res < 0n) : (res < 0)) return null;
    }
    const terminal = [...rows.values()].map(({slot, output}) => ({slot, output}));
    const steps = new Array(mLen);
    const zeroSlot = useBigSlots ? 0n : 0;
    for (let j = mLen - 1; j >= 0; --j) {
      const op = ops[j], cOff = j * W, added = stepAdded[j];
      const adw = added >= 0 ? (added >>> 5) : 0, adm = added >= 0 ? ((1 << (added & 31)) >>> 0) : 0;
      let flip = zeroSlot;
      for (const row of rows.values()) {
        if (dotWords(row.v, 0, stepCode, cOff, Wb)) flip |= row.slot;
        if (added >= 0) row.v[adw] &= ~adm;
      }
      const create = added >= 0 ? (rows.get(added)?.slot || zeroSlot) : zeroSlot;
      if (create) { rows.delete(added); live ^= create; }
      if (added >= 0) prefixW[adw] ^= adm;
      vScratch.fill(0, 0, Wb);
      bigIntToWords(op.z & mask, opZWords, 0, W);
      for (let w = 0; w < W; ++w) {
        let zv = opZWords[w];
        while (zv) {
          const qb = (w << 5) + 31 - Math.clz32(zv & -zv);
          const qOff = qb * W;
          for (let kw = 0; kw < Wb; ++kw) vScratch[kw] ^= colWords[qOff + kw];
          zv &= zv - 1;
        }
      }
      for (let kw = 0; kw < Wb; ++kw) vScratch[kw] &= prefixW[kw];
      const common = live, test = insertWords(vScratch, 0n, create);
      if (useBigSlots ? (test < 0n) : (test < 0)) return null;
      const jump = flip & common;
      const [c, s] = sincos(op.theta / 2);
      if (useBigSlots) {
        steps[j] = {
          op, c, s, test: BigInt(test), jump: BigInt(jump),
          free: BigInt(common) ^ (BigInt(jump) & -BigInt(jump)),
          createSlot: BigInt(create), consumeSlot: BigInt(live ^ common),
          create: 2 * Number(create), consume: 2 * Number(live ^ common),
          change: signalParity(BigInt(jump) & BigInt(test)) ? -1 : 1,
        };
      } else {
        steps[j] = {op, c, s, test, jump, free: common ^ (jump & -jump),
          create: 2 * create, consume: 2 * (live ^ common), change: parity32(jump & test) ? -1 : 1};
      }
    }

    const canWasm = mLen > 0 && width >= 4 && width <= 27;
    let metaBuf = null, cosBuf = null, offMeta = 0, offCos = 0, offSin = 0, offData = 0, wasmMinBytes = 0;
    if (canWasm) {
      metaBuf = new Uint32Array(mLen * 6);
      cosBuf = new Float64Array(mLen);
      for (let j = 0; j < mLen; ++j) {
        const st = steps[j], base = j * 6;
        metaBuf[base]     = Number(st.test) >>> 0;
        metaBuf[base + 1] = Number(st.jump) >>> 0;
        metaBuf[base + 2] = Number(st.free) >>> 0;
        metaBuf[base + 3] = (st.create / 2) >>> 0;
        metaBuf[base + 4] = (st.consume / 2) >>> 0;
        metaBuf[base + 5] = st.change < 0 ? 1 : 0;
        cosBuf[j] = st.c;
      }
      offMeta = 4096;
      offCos  = offMeta + ((mLen * 24 + 63) & ~63);
      offSin  = offCos  + ((mLen * 8 + 63) & ~63);
      offData = offSin  + ((mLen * 16 + 63) & ~63);
      wasmMinBytes = offData + 16 * (2 ** width);
    }
    let fallbackData = null;

    // For each common index i, a and b are the two histories separated
    // only by the retiring test. The cosine arm takes a+b, the sine arm
    // takes a-b and flips the new parities. Visit XOR pairs together so
    // the entire update fits in one array. No division by A(x) is needed.
    function value(coords, t, data, progress) {
      if (translations && full.locate(t & translations, true) < 0) return complex(0,0);
      if (canWasm && data && width <= 27) {
        const wasm = getSpinorWasm(wasmMinBytes);
        if (wasm && typeof wasm.joint_phase_eval === "function") {
          const buf = wasm.memory.buffer;
          new Uint32Array(buf, offMeta, mLen * 6).set(metaBuf);
          new Float64Array(buf, offCos, mLen).set(cosBuf);
          const wSin = new Float64Array(buf, offSin, mLen * 2);
          for (let j = 0; j < mLen; ++j) {
            const {op, s} = steps[j];
            const k = (op.k - 1 + 2 * signalParity(op.x & coords)) & 3;
            const sine = k & 2 ? -s : s;
            wSin[j * 2]     = k & 1 ? 0 : sine;
            wSin[j * 2 + 1] = k & 1 ? sine : 0;
          }
          wasm.joint_phase_eval(offData, offMeta, offCos, offSin, mLen);
          let index = 0;
          for (const {slot, output} of terminal) if (signalParity(t & output)) index |= Number(slot);
          const wOut = new Float64Array(wasm.memory.buffer, offData + index * 16, 2);
          return complex(wOut[0], wOut[1]);
        }
      }
      if (!data || useBigSlots && width > 30) {
        let states = new Map([[0n, [1, 0]]]);
        for (let sj = 0; sj < steps.length; ++sj) {
          progress?.(sj/steps.length);
          const st = steps[sj], {op, c, s} = st;
          const testB = BigInt(st.test), jumpB = BigInt(st.jump);
          const createB = st.createSlot ?? BigInt(st.create / 2);
          const consumeB = st.consumeSlot ?? BigInt(st.consume / 2);
          const k = (op.k - 1 + 2 * signalParity(op.x & coords)) & 3;
          const sine = k & 2 ? -s : s, re = k & 1 ? 0 : sine, im = k & 1 ? sine : 0;
          const next = new Map();
          const baseSeen = new Set();
          for (const key of states.keys()) baseSeen.add(key & ~consumeB);
          for (const i of baseSeen) {
            if ((i ^ jumpB) < i) continue;
            const j = i ^ jumpB;
            const a = states.get(i) || [0, 0], d = states.get(j) || [0, 0];
            const b = consumeB ? (states.get(i | consumeB) || [0, 0]) : [0, 0];
            const e = consumeB ? (states.get(j | consumeB) || [0, 0]) : [0, 0];
            const sign = signalParity(i & testB) ? -1 : 1;
            const r = sign * re, z = sign * im;
            const ur = st.change * (r * (d[0] - e[0]) - z * (d[1] - e[1]));
            const ui = st.change * (r * (d[1] - e[1]) + z * (d[0] - e[0]));
            const vr = r * (a[0] - b[0]) - z * (a[1] - b[1]);
            const vi = r * (a[1] - b[1]) + z * (a[0] - b[0]);
            if (createB) {
              const u0r = c * (a[0] + b[0]), u0i = c * (a[1] + b[1]);
              if (u0r || u0i) next.set(i, [u0r, u0i]);
              if (j !== i) {
                const v0r = c * (d[0] + e[0]), v0i = c * (d[1] + e[1]);
                if (v0r || v0i) next.set(j, [v0r, v0i]);
              }
              if (ur || ui) next.set(i | createB, [ur, ui]);
              if (j !== i && (vr || vi)) next.set(j | createB, [vr, vi]);
            } else {
              const u0r = c * (a[0] + b[0]) + ur, u0i = c * (a[1] + b[1]) + ui;
              if (u0r || u0i) next.set(i, [u0r, u0i]);
              if (j !== i) {
                const v0r = c * (d[0] + e[0]) + vr, v0i = c * (d[1] + e[1]) + vi;
                if (v0r || v0i) next.set(j, [v0r, v0i]);
              }
            }
          }
          states = next;
        }
        let idxB = 0n;
        for (const {slot, output} of terminal) if (signalParity(t & output)) idxB |= BigInt(slot);
        const out = states.get(idxB);
        return out ? complex(out[0], out[1]) : complex(0, 0);
      }
      if (data.length < 2 * (2 ** width)) {
        fallbackData ??= new Float64Array(2 * (2 ** width));
        data = fallbackData;
      }
      data[0] = 1;
      data[1] = 0;
      let completed = 0;
      for (const {op, c, s, test, jump, free, change, create, consume} of steps) {
        progress?.(completed++/steps.length);
        const k = (op.k - 1 + 2*signalParity(op.x & coords)) & 3;
        const sine = k & 2 ? -s : s, re = k & 1 ? 0 : sine, im = k & 1 ? sine : 0;
        let i = 0;
        do {
          const u = 2*i, v = 2*(i ^ Number(jump));
          const ar = data[u], ai = data[u+1], dr = data[v], di = data[v+1];
          const br = consume ? data[u+consume] : 0, bi = consume ? data[u+consume+1] : 0;
          const er = consume ? data[v+consume] : 0, ei = consume ? data[v+consume+1] : 0;
          const sign = (useBigSlots ? signalParity(BigInt(i) & test) : parity32(i & test)) ? -1 : 1;
          const r = sign*re, z = sign*im;
          const ur = change*(r*(dr-er) - z*(di-ei)), ui = change*(r*(di-ei) + z*(dr-er));
          const vr = r*(ar-br) - z*(ai-bi), vi = r*(ai-bi) + z*(ar-br);
          if (create) {
            data[u] = c*(ar+br); data[u+1] = c*(ai+bi);
            data[v] = c*(dr+er); data[v+1] = c*(di+ei);
            data[u+create] = ur; data[u+create+1] = ui;
            data[v+create] = vr; data[v+create+1] = vi;
          } else {
            data[u] = c*(ar+br) + ur; data[u+1] = c*(ai+bi) + ui;
            data[v] = c*(dr+er) + vr; data[v+1] = c*(di+ei) + vi;
          }
          i = (i - Number(free)) & Number(free);
        } while (i);
      }
      let index = 0;
      for (const {slot, output} of terminal) if (signalParity(t & output)) index |= Number(slot);
      return complex(data[2*index], data[2*index+1]);
    }
    const transDirs = translations ? full.dirs.filter(d => d & translations) : [];
    const candidates = translations ? {mask:translations, freq:0, dirs:transDirs, weight:() => 1} : null;
    function factors(ws) {
      const masks = ops.map(op => [op.x & support, 0n, op.theta * op.theta || 1]);
      for (const {output} of terminal) if (output) masks.push([0n, output, 1]);
      let buf = ws || null;
      if (!buf) {
        try { buf = new Float64Array(2 * (2 ** width)); } catch { buf = null; }
      }
      return [{masks, leaves: null, subOps: ops, work: ops.length, evalLp: (coords, t) => probToLp(probability(value(coords, t, buf)))}];
    }
    return {value, candidates, transDirs, factors, width, rotations:ops.length, mask};
  }

  function extractSignalFrontEnd({n, gates, start}) {
    const bits = Array.from({length:n}, (_, q) => bit(q));
    const signs = outputSigns(gates);
    const {plan, turns, offset, symbolic} = signalGates(signs.gates);
    const ref = signalReference(bits, plan, start);
    const rotations = signalRotations(bits, plan, ref), phases = [];
    const pending = outputPhases(rotations, phases);
    const groups = independentSignals(pending);
    return {bits, signs, plan, turns, offset, symbolic, ref, rotations, phases, pending, groups};
  }

  function prepareSignals({n, gates, start}, policy, requireFull, frontEnd = null) {
    const automatic = policy === "auto" || policy === "polynomial" || policy === "pfaffian", tableFree = automatic || policy === "phase";
    const maxBits = tableFree ? 0 : policy;
    const {signs, plan, turns, offset, symbolic, ref, rotations, phases, pending, groups} =
      frontEnd || extractSignalFrontEnd({n, gates, start});
    for (const op of rotations) op.omitted = false;
    let omitted = 0, distance = 0;
    function omit(op) {
      op.omitted = true;
      ++omitted;
      distance += 2*Math.sin(Math.abs(op.theta)/4);
      return false;
    }
    const tables = [], frames = [];
    const freeDirs = [];
    let polynomial = 0, fixed = 0, core = 0, depth = 0, liveRank = 0, work = 0n, translated = 0n;
    function fold(group, budget, skipEstimate = false) {
      const frame = polynomialFrame(group, ref.support, budget, omit, symbolic, skipEstimate);
      frames.push(frame);
      polynomial += frame.rotations;
      fixed += frame.fixed;
      core += frame.core;
      depth = Math.max(depth, frame.depth);
      liveRank = Math.max(liveRank, frame.liveRank);
      work += frame.work;
      translated |= frame.translations;
      for (const d of frame.dirs) freeDirs.push(d);
    }
    let required = 0, weighted = 0, joint = 0, jointWidth = 0, bakedRotations = 0, order;
    function tryBaked(group) {
      if (Object.hasOwn(group, "_bakedCache")) return group._bakedCache;
      try {
        const maxPairs = 24 * group.ops.length;
        const frame = pauliFrame(group.ops, symbolic, maxPairs);
        if (frame.pairs > maxPairs) return (group._bakedCache = null);
        const baked = bakedOperatorFrame(frame, group.mask, ref.support,
          Math.min(32*group.ops.length*group.ops.length, 200000));
        if (!baked) return (group._bakedCache = null);
        baked.mask = group.mask;
        return (group._bakedCache = baked);
      } catch { return (group._bakedCache = null); }
    }
    function useBaked(baked) {
      frames.push(baked);
      bakedRotations += baked.rotations;
      work += baked.work;
      translated |= baked.translations;
      for (const d of baked.dirs) freeDirs.push(d);
    }
    for (const group of groups) {
      if (!group.ops.length) continue;
      if (tableFree) {
        const budget = policy === "pfaffian" ?
          BigInt(Math.max(131072, 8 * pending.length * group.ops.length)) :
          (automatic && !requireFull ?
            4n*BigInt(Math.max(16,pending.length))*BigInt(Math.max(16,group.ops.length)) : null);
        const before = {omitted, distance, polynomial, fixed, core, depth, liveRank, work, translated,
          freeDirs:freeDirs.length, frames:frames.length};
        fold(group, budget, policy === "pfaffian" || requireFull);
        if (omitted > before.omitted && budget !== null) {
          if (group._maxFailedPolyBudget === undefined || budget > group._maxFailedPolyBudget) {
            group._maxFailedPolyBudget = budget;
          }
        }
        if (omitted > before.omitted) {
          // Folding fit the budget only by omitting rotations. Keep
          // them all instead: first the single-scalar ratio frames
          // (one complex accumulator per address), then Heisenberg
          // baking into the Pauli frame. Both retain every rotation;
          // if neither fits, the folded estimate stands.
          const dropped = group.ops.filter(op => op.omitted);
          for (const op of group.ops) op.omitted = false;
          let frame = null, baked = null;
          if (!symbolic) {
            try { frame = weightedFrame(group.ops, ref.support) || singleShiftFrame(group.ops, ref.support); }
            catch { frame = null; }
          }
          if (!frame) baked = tryBaked(group);
          if (frame || baked) {
            frames.length = before.frames; freeDirs.length = before.freeDirs;
            omitted = before.omitted; distance = before.distance; polynomial = before.polynomial;
            fixed = before.fixed; core = before.core; depth = before.depth; liveRank = before.liveRank;
            work = before.work; translated = before.translated;
            if (baked) {
              useBaked(baked);
              polynomial += baked.rotations;
            } else {
              frames.push(frame);
              polynomial += frame.rotations;
              weighted += frame.rotations;
            }
          } else {
            for (const op of dropped) op.omitted = true;
          }
        }
        continue;
      }
      const full = signalBasis(group.ops, ref.support, maxBits);
      if (full.required > maxBits || bit(full.required) > 1048576n) {
        const frame = weightedFrame(group.ops, ref.support) || singleShiftFrame(group.ops, ref.support);
        if (frame) {
          frames.push(frame);
          weighted += frame.rotations;
          continue;
        }
        let coupled;
        if (full.translations <= maxBits) {
          coupled = jointPhaseFrame(group, ref.support, full, maxBits);
          if (!coupled || coupled.width > 8) {
            order ??= [phaseOrder(n, plan, rotations), ...phaseOrdersRouted(n, plan, rotations)];
            for (const cmp of order) {
              const targetLimit = coupled ? coupled.width - 1 : maxBits;
              if (targetLimit < 1) break;
              const ops = group.ops.slice().sort(cmp);
              if (ops.some((op, j) => op !== group.ops[j])) {
                const alt = jointPhaseFrame({ops, mask: group.mask}, ref.support, full, targetLimit);
                if (alt) {
                  coupled = alt;
                  if (coupled.width <= 6) break;
                }
              }
            }
          }
        }
        let coupledFitsDense = false;
        if (coupled && coupled.width <= 30) {
          try {
            new Float64Array(2 * (2 ** coupled.width));
            coupledFitsDense = true;
          } catch { coupledFitsDense = false; }
        }
        if (coupled && coupledFitsDense) {
          frames.push(coupled);
          joint += coupled.rotations;
          jointWidth = Math.max(jointWidth, coupled.width);
          continue;
        }
        // No dense table fits yet. Try baking rotations into the Pauli
        // operator frame (Heisenberg push-through) and table-free polynomial
        // phase folding / phaseStream with the full bit(maxBits) budget.
        const baked = tryBaked(group);
        if (baked) {
          useBaked(baked);
          continue;
        }
        if (maxBits > 0) {
          const basePolyBudget = 4n * BigInt(Math.max(16, pending.length)) * BigInt(Math.max(16, group.ops.length));
          // No phase graph can visit more than m * 2^m vertices. A large
          // user ceiling shouldn't itself require a giant BigInt.
          const m = group.ops.length;
          const bitBudget = bit(Math.min(maxBits,m + bitLength(BigInt(m))));
          const polyBudget = bitBudget > basePolyBudget ? bitBudget : basePolyBudget;
          if (group._maxFailedPolyBudget === undefined || polyBudget > group._maxFailedPolyBudget) {
            let polyOmitted = false;
            const pFrame = polynomialFrame(group, ref.support, polyBudget, op => {
              op.omitted = true; polyOmitted = true; return false;
            }, symbolic, true);
            if (!polyOmitted && (!coupled || pFrame.work <= bit(coupled.width))) {
              frames.push(pFrame);
              polynomial += pFrame.rotations;
              fixed += pFrame.fixed;
              core += pFrame.core;
              depth = Math.max(depth, pFrame.depth);
              liveRank = Math.max(liveRank, pFrame.liveRank);
              work += pFrame.work;
              translated |= pFrame.translations;
              for (const d of pFrame.dirs) freeDirs.push(d);
              continue;
            }
            if (polyOmitted) group._maxFailedPolyBudget = polyBudget;
            for (const op of group.ops) op.omitted = false;
          }
        }
        if (coupled) {
          frames.push(coupled);
          joint += coupled.rotations;
          jointWidth = Math.max(jointWidth, coupled.width);
          continue;
        }
      }
      required = Math.max(required, full.required);
      // Near-quarter-turn decimal literals can connect otherwise separate
      // signals. If the strong rotations all fit, omit only the very small
      // cross terms. Account for each in the same error bound as any skip.
      if (full.required > maxBits && !requireFull) {
        const weak = op => Math.abs(op.theta) < Math.sqrt(Number.EPSILON);
        const strong = group.ops.filter(op => !weak(op));
        if (strong.length !== group.ops.length) {
          const parts = independentSignals(strong);
          const basis = parts.map(g => signalBasis(g.ops, ref.support, maxBits));
          if (basis.every(b => b.required <= maxBits)) {
            const bits = parts.reduce((m,g) => m | g.mask, 0n);
            for (const part of parts) part.ops = [];
            for (const op of group.ops) {
              const m = op.x | (op.z & bits);
              const j = parts.findIndex(g => !(m & ~g.mask));
              if (j < 0 || basis[j].locate(op.x) < 0) omit(op);
              else parts[j].ops.push(op);
            }
            parts.forEach((g,i) => tables.push({...g, ...basis[i]}));
            continue;
          }
        }
      }
      tables.push({...group, ...full});
    }
    if (!tables.length) tables.push({ops:[], mask:0n, ...signalBasis([], ref.support, maxBits)});
    const active = Math.max(jointWidth, ...tables.map(g => g.dirs.length));
    required = Math.max(required, jointWidth);
    const candidateTables = tables.concat(frames.map(f => f.candidates).filter(Boolean));
    const rank = ref.pivots.size, available = candidateTables.reduce((m,g) => m | g.mask, translated);
    let power = rank;
    for (const table of tables) {
      const {dirs, locate, freq} = table;
      power -= freq;
      table.ops = outputPhases(table.ops, phases, op => {
        op.diff = locate(op.x);
        if (op.diff < 0) return omit(op);
        op.mask = 0;
        for (let j = 0; j < dirs.length; ++j) op.mask |= signalParity(op.z & dirs[j]) << j;
        return true;
      });
    }
    if (requireFull && omitted) {
      throw new RangeError(`The ${maxBits}-bit limit would omit ${omitted} residual rotations. No estimate returned.`);
    }
    const phase = tableFree || polynomial ? Object.freeze({mode:policy === "phase" ? "phase" : "polynomial",
      rotations:polynomial, fixed, core,
      depth, liveRank, work:String(work), tableFree:tableFree || active === 0,
      ...(bakedRotations ? {baked:bakedRotations} : {})}) : null;
    const summary = Object.freeze({method:"signal", closed:true, rank, active, required,
      maxBits:tableFree ? null : maxBits, ...(phase ? {phase} : {}),
      independent:groups.length, weighted, rotations:rotations.length, omitted, estimated:omitted > 0,
      ...(joint ? {joint} : {}), ...(bakedRotations ? {baked:bakedRotations} : {}),
      errorBound:Math.min(2,distance)});
    return {ref, turns, signs, offset, rotations, summary, symbolic, phases, frames, tables, groups,
      candidateTables, freeDirs, jointWidth, power, available};
  }

  function signalProgram(circuit, maxBits, requireFull, candidateMode, prepared = null, allowSparse = true) {
    const {ref, turns, signs, offset, summary: baseSummary, symbolic, phases, frames, tables, groups,
      candidateTables, freeDirs, jointWidth, power, available} = prepared || prepareSignals(circuit, maxBits, requireFull);
    const activeCandMode = candidateMode || "prefix";
    const summary = candidateMode || frames.length ? Object.freeze({...baseSummary, candidateMode: activeCandMode}) : baseSummary;
    const {n} = circuit;
    const algebraic = !summary.estimated && symbolic &&
      tables.every(g => (2 ** g.dirs.length) * Math.max(1,g.ops.length) <= 262144);
    // A frame starts with just index zero live. Every new index is
    // overwritten before it is read, so all frames can share one array.
    let workspace = null;
    if (summary.joint) {
      const wasmProbe = jointWidth >= 4 && jointWidth <= 27
        ? getSpinorWasm(65536 + 16 * (2 ** jointWidth))
        : null;
      if (wasmProbe && typeof wasmProbe.joint_phase_eval === "function") {
        workspace = new Float64Array(2);
      } else if (allowSparse) {
        try { workspace = new Float64Array(2 * (2 ** jointWidth)); } catch { workspace = null; }
      } else {
        workspace = new Float64Array(2 * (2 ** jointWidth));
      }
    }
    if (!allowSparse) {
      for (const frame of frames) if (frame.ensureBuffers) frame.ensureBuffers();
    }
    for (const table of tables) {
      const {dirs, ops, freq} = table;
      Object.assign(table, (algebraic ? exactSignals : floatingSignals)(2 ** dirs.length, ops, freq));
      delete table.ops;
    }
    function value(address,progress) {
      const {t,k,coords} = ref.shift(address ^ ref.word);
      if (t & ~available) return phaseResult(NIL, 0);
      let angle = offset, phase = turns + ref.turns + 4*k + signs.turns(address);
      for (const [mask,theta] of phases) {
        const shift = signalParity(address & mask) ? theta : -theta;
        if (algebraic) phase += Math.sign(shift);
        else angle += shift/2;
      }
      const values = [];
      for (const {dirs, freq, mask, locate, amplitude} of tables) {
        let index = locate(t & mask, true);
        if (index < 0) return phaseResult(NIL, 0);
        for (let j = 0; j < dirs.length; ++j) {
          const flip = signalParity(dirs[j] & coords);
          if (j < freq) index |= flip << j;
          else if ((index >> j) & flip) phase += 8;
        }
        values.push(amplitude(index, phase, angle, freq + (values.length ? 0 : power)));
        phase = angle = 0;
      }
      for (let i=0; i<frames.length; ++i) {
        const report = progress && (fraction => progress((i+fraction)/frames.length));
        values.push(frames[i].value(coords,t,workspace,report));
        if (i+1 < frames.length) report?.(1);
      }
      return signalProduct(values);
    }
    function candidates(k, lookup = value) {
      if (!k) return [];
      if (!frames.length) return signalCandidates(ref, candidateTables, n, k, freeDirs);
      const words = polynomialCandidates(activeCandMode, circuit, ref, tables, frames, groups, n, k, workspace);
      return words.map(x => [probability(lookup(x)), x]).sort(rowOrder).slice(0, k).map(row => row[1]);
    }
    return {summary, value, candidates};
  }

  // =========================================================================
  // Spinor / Thouless-Pfaffian Periodic-Ring Engine
  // - Exact mode (auto-detected on 1D periodic-ring matchgate / fSWAP / H-dual
  //   TFIM circuits): exact O(m * n^2 + n^3) complex amplitudes to ~1e-15.
  // - Forced mode (maxBits === "pfaffian"): try exact ring and signal
  //   contractions first. With estimates enabled, project onto a spinor
  //   using either one or two fermionic modes per qubit.
  // =========================================================================
  function complexPfaffian(Mre, Mim, N, limitK = N, inPlace = false) {
    if (N === 0 || limitK === 0) return [1, 0, 0];
    if ((N & 1) || (limitK & 1)) return [0, 0, 0];
    if (N >= 64) {
      const byteMat = N * N * 8;
      const offAr = 4096, offAi = offAr + byteMat, offNz = offAi + byteMat, offOut = offNz + ((N * 4 + 7) & ~7);
      const wasm = getSpinorWasm(offOut + 64);
      if (wasm) {
        const buf = wasm.memory.buffer;
        const wAr = new Float64Array(buf, offAr, N * N);
        const wAi = new Float64Array(buf, offAi, N * N);
        wAr.set(Mre);
        wAi.set(Mim);
        wasm.spinor_pfaffian(offAr, offAi, offNz, N, limitK, offOut);
        if (inPlace && limitK < N) {
          Mre.set(wAr);
          Mim.set(wAi);
        }
        const out = new Float64Array(buf, offOut, 3);
        return [out[0], out[1], out[2]];
      }
    }
    const Ar = inPlace ? Mre : Float64Array.from(Mre), Ai = inPlace ? Mim : Float64Array.from(Mim);
    const nzK = new Int32Array(N);
    let pfRe = 1, pfIm = 0, scaleExp = 0;
    for (let k = 0; k < limitK; k += 2) {
      const kN = k * N, k1 = k + 1, k1N = k1 * N;
      let piv = k1, best2 = 0;
      for (let p = k1; p < limitK; ++p) {
        const vr = Ar[kN + p], vi = Ai[kN + p];
        const m2 = vr * vr + vi * vi;
        if (m2 > best2) { best2 = m2; piv = p; }
      }
      if (best2 < 1e-300) return [0, 0, 0];
      if (piv !== k1) {
        pfRe = -pfRe; pfIm = -pfIm;
        const pivN = piv * N;
        let tr = Ar[kN + k1]; Ar[kN + k1] = Ar[kN + piv]; Ar[kN + piv] = tr;
        let ti = Ai[kN + k1]; Ai[kN + k1] = Ai[kN + piv]; Ai[kN + piv] = ti;
        Ar[k1N + piv] = -Ar[k1N + piv];
        Ai[k1N + piv] = -Ai[k1N + piv];
        for (let t = k1 + 1; t < piv; ++t) {
          const tN = t * N;
          tr = Ar[k1N + t]; Ar[k1N + t] = -Ar[tN + piv]; Ar[tN + piv] = -tr;
          ti = Ai[k1N + t]; Ai[k1N + t] = -Ai[tN + piv]; Ai[tN + piv] = -ti;
        }
        for (let j = piv + 1; j < N; ++j) {
          tr = Ar[k1N + j]; Ar[k1N + j] = Ar[pivN + j]; Ar[pivN + j] = tr;
          ti = Ai[k1N + j]; Ai[k1N + j] = Ai[pivN + j]; Ai[pivN + j] = ti;
        }
      }
      const pr = Ar[kN + k1], pi = Ai[kN + k1];
      const nr = pfRe * pr - pfIm * pi, ni = pfRe * pi + pfIm * pr;
      pfRe = nr; pfIm = ni;
      const mag = Math.max(Math.abs(pfRe), Math.abs(pfIm));
      if (mag < 2**-200 || mag > 2**200) {
        const sh = Math.floor(Math.log2(mag)), sc = 2**(-sh);
        pfRe *= sc; pfIm *= sc; scaleExp += sh;
      }
      const invD = 1 / (pr * pr + pi * pi);
      let cnt = 0;
      for (let j = k + 2; j < N; ++j) {
        if (Ar[kN + j] || Ai[kN + j] || Ar[k1N + j] || Ai[k1N + j]) nzK[cnt++] = j;
      }
      for (let ia = 0; ia < cnt; ++ia) {
        const i = nzK[ia], iN = i * N;
        const aik_r = -Ar[kN + i], aik_i = -Ai[kN + i];
        const aik1_r = -Ar[k1N + i], aik1_i = -Ai[k1N + i];
        const q0r = (aik_r * pr + aik_i * pi) * invD, q0i = (aik_i * pr - aik_r * pi) * invD;
        const q1r = (aik1_r * pr + aik1_i * pi) * invD, q1i = (aik1_i * pr - aik1_r * pi) * invD;
        for (let ib = ia + 1; ib < cnt; ++ib) {
          const j = nzK[ib];
          const ak1j_r = Ar[k1N + j], ak1j_i = Ai[k1N + j];
          const akj_r = Ar[kN + j], akj_i = Ai[kN + j];
          Ar[iN + j] += (q0r * ak1j_r - q0i * ak1j_i) - (q1r * akj_r - q1i * akj_i);
          Ai[iN + j] += (q0r * ak1j_i + q0i * ak1j_r) - (q1r * akj_i + q1i * akj_r);
        }
      }
    }
    return [pfRe, pfIm, scaleExp];
  }

  function mgMulC(a, b) { return [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]]; }
  function mgAddC(a, b) { return [a[0] + b[0], a[1] + b[1]]; }
  function mgSubC(a, b) { return [a[0] - b[0], a[1] - b[1]]; }
  function mgDivC(a, b) {
    const d = b[0] * b[0] + b[1] * b[1];
    return [(a[0] * b[0] + a[1] * b[1]) / d, (a[1] * b[0] - a[0] * b[1]) / d];
  }
  // Projection pivots depend on tiny differences in complex magnitudes.
  // Use the same arithmetic in the browser and the command-line reader.
  function mgMagnitude(x, y) {
    const a = Math.abs(x), b = Math.abs(y), hi = Math.max(a, b);
    if (!hi) return hi;
    const t = Math.min(a, b) / hi;
    return hi * Math.sqrt(1 + t*t);
  }
  function mgSqrtC([x, y]) {
    const r = mgMagnitude(x, y);
    if (!r) return [0, 0];
    // Compute the larger component first to avoid cancellation near an axis.
    const t = Math.sqrt(0.5 * (r + Math.abs(x)));
    return x >= 0 ? [t, y / (2*t)] :
      [Math.abs(y) / (2*t), y < 0 || Object.is(y,-0) ? -t : t];
  }

  function mgMul2(A, B) {
    return [
      mgAddC(mgMulC(A[0], B[0]), mgMulC(A[1], B[2])),
      mgAddC(mgMulC(A[0], B[1]), mgMulC(A[1], B[3])),
      mgAddC(mgMulC(A[2], B[0]), mgMulC(A[3], B[2])),
      mgAddC(mgMulC(A[2], B[1]), mgMulC(A[3], B[3])),
    ];
  }
  function mgKron2(A, B) {
    const out = new Array(16);
    for (let r = 0; r < 4; ++r) {
      const ar = r >> 1, br = r & 1;
      for (let c = 0; c < 4; ++c) {
        const ac = c >> 1, bc = c & 1;
        out[r * 4 + c] = mgMulC(A[ar * 2 + ac], B[br * 2 + bc]);
      }
    }
    return out;
  }
  function mgMul4(A, B) {
    const out = new Array(16);
    for (let r = 0; r < 4; ++r) {
      for (let c = 0; c < 4; ++c) {
        let s = [0, 0];
        for (let k = 0; k < 4; ++k) s = mgAddC(s, mgMulC(A[r * 4 + k], B[k * 4 + c]));
        out[r * 4 + c] = s;
      }
    }
    return out;
  }

  function mgGate1(op, t) {
    const s2 = Math.SQRT1_2;
    switch (op) {
      case "h": return [[s2, 0], [s2, 0], [s2, 0], [-s2, 0]];
      case "x": return [[0, 0], [1, 0], [1, 0], [0, 0]];
      case "y": return [[0, 0], [0, -1], [0, 1], [0, 0]];
      case "z": return [[1, 0], [0, 0], [0, 0], [-1, 0]];
      case "s": return [[1, 0], [0, 0], [0, 0], [0, 1]];
      case "sdg": return [[1, 0], [0, 0], [0, 0], [0, -1]];
      case "t": return [[1, 0], [0, 0], [0, 0], [s2, s2]];
      case "tdg": return [[1, 0], [0, 0], [0, 0], [s2, -s2]];
      case "sx": return [[0.5, 0.5], [0.5, -0.5], [0.5, -0.5], [0.5, 0.5]];
      case "sxdg": return [[0.5, -0.5], [0.5, 0.5], [0.5, 0.5], [0.5, -0.5]];
      case "rx": {
        const [c, s] = sincos(t / 2);
        return [[c, 0], [0, -s], [0, -s], [c, 0]];
      }
      case "ry": {
        const [c, s] = sincos(t / 2);
        return [[c, 0], [-s, 0], [s, 0], [c, 0]];
      }
      case "rz": {
        const [c, s] = sincos(t / 2);
        return [[c, -s], [0, 0], [0, 0], [c, s]];
      }
      case "p": case "u1": {
        const [c, s] = sincos(t);
        return [[1, 0], [0, 0], [0, 0], [c, s]];
      }
      default: return null;
    }
  }

  function mgGate2(op, reversed, t) {
    let M;
    switch (op) {
      case "cx":
        M = [[1,0],[0,0],[0,0],[0,0], [0,0],[1,0],[0,0],[0,0], [0,0],[0,0],[0,0],[1,0], [0,0],[0,0],[1,0],[0,0]];
        break;
      case "cy":
        M = [[1,0],[0,0],[0,0],[0,0], [0,0],[1,0],[0,0],[0,0], [0,0],[0,0],[0,0],[0,-1], [0,0],[0,0],[0,1],[0,0]];
        break;
      case "cz":
        M = [[1,0],[0,0],[0,0],[0,0], [0,0],[1,0],[0,0],[0,0], [0,0],[0,0],[1,0],[0,0], [0,0],[0,0],[0,0],[-1,0]];
        break;
      case "swap":
        M = [[1,0],[0,0],[0,0],[0,0], [0,0],[0,0],[1,0],[0,0], [0,0],[1,0],[0,0],[0,0], [0,0],[0,0],[0,0],[1,0]];
        break;
      case "cp": case "cu1": {
        const [c, s] = sincos(t);
        M = [[1,0],[0,0],[0,0],[0,0], [0,0],[1,0],[0,0],[0,0], [0,0],[0,0],[1,0],[0,0], [0,0],[0,0],[0,0],[c,s]];
        break;
      }
      case "crz": {
        const [c, s] = sincos(t / 2);
        M = [[1,0],[0,0],[0,0],[0,0], [0,0],[1,0],[0,0],[0,0], [0,0],[0,0],[c,-s],[0,0], [0,0],[0,0],[0,0],[c,s]];
        break;
      }
      case "rzz": {
        const [c, s] = sincos(t / 2);
        M = [[c,-s],[0,0],[0,0],[0,0], [0,0],[c,s],[0,0],[0,0], [0,0],[0,0],[c,s],[0,0], [0,0],[0,0],[0,0],[c,-s]];
        break;
      }
      default: return null;
    }
    if (!reversed) return M;
    const perm = [0, 2, 1, 3];
    return Array.from({length: 16}, (_, idx) => M[perm[idx >> 2] * 4 + perm[idx & 3]]);
  }

  function isParityMatrix4(M4) {
    const eps = 1e-11;
    for (const r of [0, 3]) {
      for (const c of [1, 2]) {
        if (Math.hypot(M4[r * 4 + c][0], M4[r * 4 + c][1]) > eps) return false;
        if (Math.hypot(M4[c * 4 + r][0], M4[c * 4 + r][1]) > eps) return false;
      }
    }
    return true;
  }

  function isMatchgateMatrix4(M4) {
    if (!isParityMatrix4(M4)) return false;
    const eps = 1e-11;
    const detA = mgSubC(mgMulC(M4[0], M4[15]), mgMulC(M4[3], M4[12]));
    const detB = mgSubC(mgMulC(M4[5], M4[10]), mgMulC(M4[6], M4[9]));
    return Math.hypot(detA[0] - detB[0], detA[1] - detB[1]) <= eps;
  }

  function tryFuseRingMatchgates(n, rawOps, dualH, allowInteracting = false) {
    const eps = 1e-11;
    const I2 = [[1, 0], [0, 0], [0, 0], [1, 0]];
    const H2 = [[Math.SQRT1_2, 0], [Math.SQRT1_2, 0], [Math.SQRT1_2, 0], [-Math.SQRT1_2, 0]];
    const H4 = mgKron2(H2, H2);
    let opsList = rawOps;
    if (dualH) {
      const firstIdx = new Int32Array(n).fill(-1), lastIdx = new Int32Array(n).fill(-1);
      for (let i = 0; i < opsList.length; ++i) {
        const [op, qs] = opsList[i];
        for (const q of qs) {
          if (firstIdx[q] < 0) firstIdx[q] = i;
          lastIdx[q] = i;
        }
      }
      const skip = new Set();
      for (let q = 0; q < n; ++q) {
        const fi = firstIdx[q], li = lastIdx[q];
        if (fi < 0 || li <= fi || opsList[fi][0] !== "h" || opsList[li][0] !== "h") return null;
        skip.add(fi); skip.add(li);
      }
      opsList = opsList.filter((_, i) => !skip.has(i));
    }

    const U1 = Array.from({length: n}, () => I2);
    const bondOf = new Array(n).fill(null);
    const touched2 = new Uint8Array(n);
    let initFlipMask = 0n;
    const initPhase0 = new Array(n).fill(null), initPhase1 = new Array(n).fill(null);
    const compiled = [];
    let m2Count = 0, hasInteracting = false, hasWrap = false;

    function absorbInitMonomial(q) {
      if (dualH || touched2[q]) return;
      const M = U1[q];
      const d0 = Math.hypot(M[0][0], M[0][1]), d3 = Math.hypot(M[3][0], M[3][1]);
      const o1 = Math.hypot(M[1][0], M[1][1]), o2 = Math.hypot(M[2][0], M[2][1]);
      if (d0 <= eps && d3 <= eps && o1 > eps && o2 > eps) {
        initFlipMask |= bit(q);
        initPhase0[q] = M[2];
        initPhase1[q] = M[1];
        U1[q] = I2;
      }
    }

    function commitBond(bond) {
      const {a, b} = bond;
      const M4 = mgMul4(mgKron2(U1[a], U1[b]), bond.U4);
      if (isMatchgateMatrix4(M4)) {
        if (b - a !== 1) hasWrap = true;
        if (hasInteracting && hasWrap) return false;
        U1[a] = I2; U1[b] = I2;
        bondOf[a] = null; bondOf[b] = null;
        compiled.push(["m2", a, b, M4]);
        ++m2Count;
        return true;
      }
      if (allowInteracting && b - a === 1 && !hasWrap && isParityMatrix4(M4)) {
        hasInteracting = true;
        U1[a] = I2; U1[b] = I2;
        bondOf[a] = null; bondOf[b] = null;
        compiled.push(["p2", a, b, M4]);
        ++m2Count;
        return true;
      }
      return false;
    }

    for (const [op, qs, t] of opsList) {
      if (qs.length === 1) {
        const q = qs[0];
        let g1 = mgGate1(op, t);
        if (!g1) return null;
        if (dualH) g1 = mgMul2(H2, mgMul2(g1, H2));
        U1[q] = mgMul2(g1, U1[q]);
        const bond = bondOf[q];
        if (bond && !allowInteracting) {
          const trial = mgMul4(mgKron2(U1[bond.a], U1[bond.b]), bond.U4);
          if (isMatchgateMatrix4(trial)) {
            if (bond.b - bond.a !== 1) hasWrap = true;
            U1[bond.a] = I2; U1[bond.b] = I2;
            bondOf[bond.a] = null; bondOf[bond.b] = null;
            compiled.push(["m2", bond.a, bond.b, trial]);
            ++m2Count;
          }
        }
      } else {
        const [s0, s1] = qs;
        const a = Math.min(s0, s1), b = Math.max(s0, s1);
        const isAdj = (b - a === 1) || (a === 0 && b === n - 1);
        if (!isAdj) return null;
        if (bondOf[a] && (bondOf[a].a !== a || bondOf[a].b !== b)) {
          if (!commitBond(bondOf[a])) return null;
        }
        if (bondOf[b] && (bondOf[b].a !== a || bondOf[b].b !== b)) {
          if (!commitBond(bondOf[b])) return null;
        }
        absorbInitMonomial(a);
        absorbInitMonomial(b);
        touched2[a] = 1;
        touched2[b] = 1;
        let g2 = mgGate2(op, s0 > s1, t);
        if (!g2) return null;
        if (dualH) g2 = mgMul4(H4, mgMul4(g2, H4));
        let bond = bondOf[a];
        if (!bond) {
          bond = {a, b, U4: mgMul4(g2, mgKron2(U1[a], U1[b]))};
          bondOf[a] = bondOf[b] = bond;
        } else {
          bond.U4 = mgMul4(g2, mgMul4(mgKron2(U1[a], U1[b]), bond.U4));
        }
        U1[a] = I2; U1[b] = I2;
        if (!allowInteracting && isMatchgateMatrix4(bond.U4)) {
          if (b - a !== 1) hasWrap = true;
          bondOf[a] = null; bondOf[b] = null;
          compiled.push(["m2", a, b, bond.U4]);
          ++m2Count;
        }
      }
    }
    for (let q = 0; q < n; ++q) {
      if (bondOf[q] && !commitBond(bondOf[q])) return null;
    }
    if (!m2Count) return null;

    let termFlipMask = 0n;
    const termPhase0 = new Array(n).fill(null), termPhase1 = new Array(n).fill(null);
    for (let q = 0; q < n; ++q) {
      const M = U1[q];
      const d0 = Math.hypot(M[0][0], M[0][1]), d3 = Math.hypot(M[3][0], M[3][1]);
      const o1 = Math.hypot(M[1][0], M[1][1]), o2 = Math.hypot(M[2][0], M[2][1]);
      if (o1 <= eps && o2 <= eps) {
        if (Math.hypot(M[0][0] - 1, M[0][1]) > eps || Math.hypot(M[3][0] - 1, M[3][1]) > eps) {
          compiled.push(["d1", q, M[0], M[3]]);
        }
      } else if (d0 <= eps && d3 <= eps) {
        termFlipMask |= bit(q);
        termPhase0[q] = M[1];
        termPhase1[q] = M[2];
      } else {
        return null;
      }
    }
    return {
      compiled, N: n, homogenized: false, hasInteracting,
      initFlipMask, initPhase0, initPhase1,
      termFlipMask, termPhase0, termPhase1,
    };
  }

  function tryFuseRoutedParityChain(n, rawOps) {
    const eps = 1e-11;
    const I2 = [[1, 0], [0, 0], [0, 0], [1, 0]];
    const SWAP4 = [[1,0],[0,0],[0,0],[0,0], [0,0],[0,0],[1,0],[0,0], [0,0],[1,0],[0,0],[0,0], [0,0],[0,0],[0,0],[1,0]];
    const U1 = Array.from({length: n}, () => I2);
    const bondOf = new Array(n).fill(null);
    const touched2 = new Uint8Array(n);
    let initFlipMask = 0n;
    const initPhase0 = new Array(n).fill(null), initPhase1 = new Array(n).fill(null);
    const logicalBlocks = [];

    function absorbInitMonomial(q) {
      if (touched2[q]) return;
      const M = U1[q];
      const d0 = Math.hypot(M[0][0], M[0][1]), d3 = Math.hypot(M[3][0], M[3][1]);
      const o1 = Math.hypot(M[1][0], M[1][1]), o2 = Math.hypot(M[2][0], M[2][1]);
      if (d0 <= eps && d3 <= eps && o1 > eps && o2 > eps) {
        initFlipMask |= bit(q);
        initPhase0[q] = M[2];
        initPhase1[q] = M[1];
        U1[q] = I2;
      }
    }

    function commitLogical(bond) {
      const {a, b} = bond;
      const M4 = mgMul4(mgKron2(U1[a], U1[b]), bond.U4);
      if (!isParityMatrix4(M4)) return false;
      U1[a] = I2; U1[b] = I2;
      bondOf[a] = null; bondOf[b] = null;
      logicalBlocks.push({q0: a, q1: b, U4: M4});
      return true;
    }

    for (const [op, qs, t] of rawOps) {
      if (qs.length === 1) {
        const q = qs[0], g1 = mgGate1(op, t);
        if (!g1) return null;
        U1[q] = mgMul2(g1, U1[q]);
      } else {
        const [s0, s1] = qs;
        const a = Math.min(s0, s1), b = Math.max(s0, s1);
        if (bondOf[a] && (bondOf[a].a !== a || bondOf[a].b !== b)) {
          if (!commitLogical(bondOf[a])) return null;
        }
        if (bondOf[b] && (bondOf[b].a !== a || bondOf[b].b !== b)) {
          if (!commitLogical(bondOf[b])) return null;
        }
        absorbInitMonomial(a);
        absorbInitMonomial(b);
        touched2[a] = 1;
        touched2[b] = 1;
        const g2 = mgGate2(op, s0 > s1, t);
        if (!g2) return null;
        let bond = bondOf[a];
        if (!bond) {
          bond = {a, b, U4: mgMul4(g2, mgKron2(U1[a], U1[b]))};
          bondOf[a] = bondOf[b] = bond;
        } else {
          bond.U4 = mgMul4(g2, mgMul4(mgKron2(U1[a], U1[b]), bond.U4));
        }
        U1[a] = I2; U1[b] = I2;
      }
    }
    for (let q = 0; q < n; ++q) {
      if (bondOf[q] && !commitLogical(bondOf[q])) return null;
    }
    if (!logicalBlocks.length) return null;

    // RCM bandwidth-minimizing initial Jordan-Wigner ordering on the logical interaction graph:
    const adj = Array.from({length: n}, () => new Map());
    for (const {q0, q1} of logicalBlocks) {
      adj[q0].set(q1, (adj[q0].get(q1) || 0) + 1);
      adj[q1].set(q0, (adj[q1].get(q0) || 0) + 1);
    }
    const placed = new Uint8Array(n);
    const initAt = [];
    for (let seedSearch = 0; seedSearch < n; ++seedSearch) {
      let startV = -1, bestDeg = 0x7fffffff;
      for (let v = 0; v < n; ++v) {
        if (placed[v] || adj[v].size === 0) continue;
        if (adj[v].size < bestDeg) { bestDeg = adj[v].size; startV = v; }
      }
      if (startV < 0) break;
      const queue = [startV];
      placed[startV] = 1;
      for (let head = 0; head < queue.length; ++head) {
        const u = queue[head];
        initAt.push(u);
        const nbrs = [...adj[u].entries()]
          .filter(([v]) => !placed[v])
          .sort((a, b) => (adj[a[0]].size - adj[b[0]].size) || (b[1] - a[1]));
        for (const [v] of nbrs) {
          if (!placed[v]) { placed[v] = 1; queue.push(v); }
        }
      }
    }
    for (let v = 0; v < n; ++v) if (!placed[v]) initAt.push(v);

    const at = initAt.slice(), site = new Int32Array(n);
    for (let p = 0; p < n; ++p) site[at[p]] = p;

    const compiled = [];
    let hasInteracting = false;
    const revPerm = [0, 2, 1, 3];
    for (const {q0, q1, U4} of logicalBlocks) {
      let pa = site[q0], pb = site[q1];
      while (Math.abs(pa - pb) > 1) {
        const step = pa < pb ? 1 : -1;
        const pn = pa + step;
        const pLo = Math.min(pa, pn);
        compiled.push(["p2", pLo, pLo + 1, SWAP4]);
        hasInteracting = true;
        const lqA = at[pa], lqN = at[pn];
        at[pa] = lqN; at[pn] = lqA;
        site[lqA] = pn; site[lqN] = pa;
        pa = pn;
      }
      const a = Math.min(pa, pb), b = a + 1;
      const M4 = pa < pb ? U4 : Array.from({length: 16}, (_, idx) => U4[revPerm[idx >> 2] * 4 + revPerm[idx & 3]]);
      if (isMatchgateMatrix4(M4)) {
        compiled.push(["m2", a, b, M4]);
      } else {
        compiled.push(["p2", a, b, M4]);
        hasInteracting = true;
      }
    }

    let termFlipMask = 0n;
    const termPhase0 = new Array(n).fill(null), termPhase1 = new Array(n).fill(null);
    for (let q = 0; q < n; ++q) {
      const p = site[q], M = U1[q];
      const d0 = Math.hypot(M[0][0], M[0][1]), d3 = Math.hypot(M[3][0], M[3][1]);
      const o1 = Math.hypot(M[1][0], M[1][1]), o2 = Math.hypot(M[2][0], M[2][1]);
      if (o1 <= eps && o2 <= eps) {
        if (Math.hypot(M[0][0] - 1, M[0][1]) > eps || Math.hypot(M[3][0] - 1, M[3][1]) > eps) {
          compiled.push(["d1", p, M[0], M[3]]);
        }
      } else if (d0 <= eps && d3 <= eps) {
        termFlipMask |= bit(p);
        termPhase0[p] = M[1];
        termPhase1[p] = M[2];
      } else {
        return null;
      }
    }
    return {
      compiled, N: n, homogenized: false, hasInteracting,
      initAt, finalAt: at,
      initFlipMask, initPhase0, initPhase1,
      termFlipMask, termPhase0, termPhase1,
    };
  }

  function compileMatchgateRing(n, gates, allowInteracting = false, includeClifford = false) {
    if (n < 2) return null;
    const angles = new Map(), rawOps = [];
    let hasNonClifford = false;
    const quarter = Math.PI / 2;
    for (const [op, qs, angle] of _decompose(gates)) {
      if (op === "barrier" || op === "id") continue;
      let t = 0;
      if (angle !== null) {
        if (!angles.has(angle)) angles.set(angle, signalAngle(angle));
        t = angles.get(angle);
        const res = t - Math.round(t / quarter) * quarter;
        if (Math.abs(res) > 1e-12) hasNonClifford = true;
      } else if (op === "t" || op === "tdg") {
        hasNonClifford = true;
      }
      rawOps.push([op, qs, t]);
    }
    if (!hasNonClifford && !includeClifford) return null;
    return tryFuseRingMatchgates(n, rawOps, false, allowInteracting) ||
           tryFuseRingMatchgates(n, rawOps, true, allowInteracting) ||
           (allowInteracting ? tryFuseRoutedParityChain(n, rawOps) : null);
  }

  // Un-restored dynamic 1D periodic-ring router: keeps logical wires at their live physical ring sites
  // across all cycles without end-of-block `restore()` SWAP bursts or `_layers` fallback.
  // Uses flat Int32Array wire queues and compact typed-array streams so routing scales to thousands of qubits with zero skips.
  function routeRingDynamic(n, gates) {
    if (n <= 2) {
      const id = Array.from({length: n}, (_, i) => i);
      return {routedGates: gates, at: id, site: id};
    }
    const block = [..._decompose(gates)].filter(([op]) => op !== "barrier" && op !== "id");
    const at = Array.from({length: n}, (_, i) => i), site = at.slice();
    if (!block.length) return {routedGates: [], at, site};

    const m = block.length, period = 2 + (n & 1);
    const priority = new Int32Array(n).fill(0x7fffffff);
    const deg = new Int32Array(n);
    for (let i = 0; i < m; ++i) for (const q of block[i][1]) ++deg[q];
    const qOff = new Int32Array(n + 1);
    for (let q = 0; q < n; ++q) qOff[q + 1] = qOff[q] + deg[q];
    const qBuf = new Int32Array(qOff[n]), qPos = Int32Array.from(qOff.subarray(0, n));
    for (let i = 0; i < m; ++i) for (const q of block[i][1]) qBuf[qPos[q]++] = i;
    const qHead = Int32Array.from(qOff.subarray(0, n));

    const inReady = new Uint8Array(m), ready = new Int32Array(n);
    let readyLen = 0;
    function consider(i) {
      if (i < 0 || inReady[i]) return;
      const qs = block[i][1];
      if (qs.length === 1) {
        if (qBuf[qHead[qs[0]]] === i) { inReady[i] = 1; ready[readyLen++] = i; }
      } else if (qBuf[qHead[qs[0]]] === i && qBuf[qHead[qs[1]]] === i) {
        inReady[i] = 1; ready[readyLen++] = i;
      }
    }
    for (let q = 0; q < n; ++q) if (qHead[q] < qOff[q + 1]) consider(qBuf[qHead[q]]);

    let cap = Math.max(64, m * 4), rLen = 0;
    let rOp = new Int32Array(cap), rS0 = new Int32Array(cap), rS1 = new Int32Array(cap);
    function pushRouted(opIdx, s0, s1) {
      if (rLen === cap) {
        cap *= 2;
        const no = new Int32Array(cap), n0 = new Int32Array(cap), n1 = new Int32Array(cap);
        no.set(rOp); n0.set(rS0); n1.set(rS1);
        rOp = no; rS0 = n0; rS1 = n1;
      }
      rOp[rLen] = opIdx; rS0[rLen] = s0; rS1[rLen] = s1; ++rLen;
    }

    const moveA = new Int32Array(2 * n), moveB = new Int32Array(2 * n);
    const doneRi = new Int32Array(n), doneGate = new Int32Array(n);
    let depth = 0;
    while (readyLen > 0) {
      const slot = depth % period;
      let moveLen = 0, doneLen = 0;
      for (let ri = 0; ri < readyLen; ++ri) {
        const i = ready[ri], qs = block[i][1];
        if (qs.length === 1) {
          pushRouted(i, site[qs[0]], -1);
          doneRi[doneLen] = ri; doneGate[doneLen++] = i;
          continue;
        }
        const q0 = qs[0], q1 = qs[1], a = site[q0], b = site[q1];
        const distance = mod(b - a, n);
        if (distance <= 1 || distance === n - 1) {
          priority[q0] = -1; priority[q1] = -1;
          if (edgeSlot(n, a, b) === slot) {
            pushRouted(i, a, b);
            doneRi[doneLen] = ri; doneGate[doneLen++] = i;
          }
        } else {
          const step = distance * 2 <= n ? 1 : -1;
          const x = mod(a + step, n), y = mod(b - step, n);
          priority[q0] = i; priority[q1] = i;
          if (edgeSlot(n, a, x) === slot) { moveA[moveLen] = a; moveB[moveLen++] = x; }
          if (edgeSlot(n, b, y) === slot) { moveA[moveLen] = b; moveB[moveLen++] = y; }
        }
      }
      let winLen = 0;
      for (let mi = 0; mi < moveLen; ++mi) {
        const a = moveA[mi], b = moveB[mi];
        if (priority[at[a]] < priority[at[b]]) { moveA[winLen] = a; moveB[winLen++] = b; }
      }
      for (let wi = 0; wi < winLen; ++wi) {
        const a = moveA[wi], b = moveB[wi];
        pushRouted(-1, a, b);
        const x = at[a], y = at[b];
        site[x] = b; site[y] = a; at[a] = y; at[b] = x;
      }
      for (let ri = 0; ri < readyLen; ++ri) {
        const qs = block[ready[ri]][1];
        priority[qs[0]] = 0x7fffffff;
        if (qs.length === 2) priority[qs[1]] = 0x7fffffff;
      }
      for (let di = doneLen - 1; di >= 0; --di) {
        ready[doneRi[di]] = ready[--readyLen];
      }
      for (let di = 0; di < doneLen; ++di) {
        const i = doneGate[di];
        for (const q of block[i][1]) {
          const h = ++qHead[q];
          if (h < qOff[q + 1]) consider(qBuf[h]);
        }
      }
      ++depth;
    }

    const stream = {block, rOp: rOp.subarray(0, rLen), rS0: rS0.subarray(0, rLen), rS1: rS1.subarray(0, rLen), length: rLen};
    return {
      stream,
      at,
      site,
      get routedGates() {
        const out = new Array(rLen);
        for (let k = 0; k < rLen; ++k) {
          const idx = rOp[k];
          if (idx < 0) out[k] = ["swap", [rS0[k], rS1[k]], null];
          else {
            const [name, , angle] = block[idx];
            out[k] = rS1[k] < 0 ? [name, [rS0[k]], angle] : [name, [rS0[k], rS1[k]], angle];
          }
        }
        return out;
      },
    };
  }

  // Exact wire-DAG peephole fusion for CX(a,b) * Rz_b(theta) * CX(a,b) === Rzz(theta)(a,b),
  // eliminating redundant CX pairs and Hadamard conjugations across QAOA / Ising cost layers:
  function fuseDiagonalGadgets(n, gates) {
    const wireHist = Array.from({length: n}, () => []);
    const res = [];
    for (const [op, qs, ang] of _decompose(gates)) {
      if (op === "barrier" || op === "id") continue;
      res.push([op, qs, ang]);
    }
    if (res.length < 3) return res;
    const dead = new Uint8Array(res.length);
    for (let i = 0; i < res.length; ++i) {
      const [op, qs] = res[i];
      if (op === "cx") {
        const [a, b] = qs;
        const ha = wireHist[a], hb = wireHist[b];
        if (ha.length >= 1 && hb.length >= 2) {
          const prevRzIdx = hb[hb.length - 1], prevCxB = hb[hb.length - 2], prevCxA = ha[ha.length - 1];
          if (prevCxA === prevCxB && !dead[prevCxA] && !dead[prevRzIdx]) {
            const gCx = res[prevCxA], gRz = res[prevRzIdx];
            if (gCx[0] === "cx" && gCx[1][0] === a && gCx[1][1] === b && gRz[0] === "rz" && gRz[1][0] === b) {
              res[prevCxA] = ["rzz", [a, b], gRz[2]];
              dead[prevRzIdx] = 1;
              dead[i] = 1;
              hb.pop();
              continue;
            }
          }
        }
      }
      for (const q of qs) wireHist[q].push(i);
    }
    const out = [];
    for (let i = 0; i < res.length; ++i) if (!dead[i]) out.push(res[i]);
    return out;
  }

  // Prefix search and peak refinement share no state with either reader.
  // Each block supplies its own marginal weights and scores for trial words.
  function marginalBeam(n, k, initial, extend) {
    const width = Math.max(k,16);
    let beam = [initial];
    for (let q=0; q<n; ++q) {
      const next = [];
      for (const st of beam) {
        for (let b=0; b<=1; ++b) {
          const child = extend(st,q,b);
          if (child) next.push({...child,word:b ? st.word | bit(q) : st.word});
        }
      }
      if (!next.length) break;
      next.sort((a,b) => (b.logM - a.logM) || compare(a.word,b.word));
      if (next.length > width) next.length = width;
      beam = next;
    }
    return beam.map(st => st.word);
  }

  function smallCandidatePeaks(n, k, score) {
    const all = [];
    let maxP = 0;
    for (let x = 0n; x < bit(n); ++x) {
      const p = score(x);
      const pn = Number(p);
      if (pn > maxP) maxP = pn;
      if (pn > 0) all.push([p, x, pn]);
    }
    const filtered = maxP > 0 ? all.filter(row => row[2] > 1e-28 * maxP) : all;
    filtered.sort(rowOrder);
    return filtered.slice(0,k);
  }

  function excitationPairs(n, activeSiteMask, at, weight) {
    const activeSites = [];
    for (let i = 0; i < n; ++i) if ((activeSiteMask >> BigInt(i)) & 1n) activeSites.push(i);
    const pairMasks = [];
    if (activeSites.length <= 28) {
      const scoredPairs = [];
      for (let ia = 0; ia < activeSites.length; ++ia) {
        const i = activeSites[ia], li = at ? at[i] : i;
        for (let ib = ia + 1; ib < activeSites.length; ++ib) {
          const j = activeSites[ib], lj = at ? at[j] : j;
          const w = weight(i,j);
          scoredPairs.push([w, bit(li) ^ bit(lj)]);
        }
      }
      scoredPairs.sort((a, b) => b[0] - a[0]);
      for (let idx = 0; idx < scoredPairs.length; ++idx) pairMasks.push(scoredPairs[idx][1]);
    } else {
      const maxSpan = n > 40 ? Math.min(n, 12) : n;
      for (let ia = 0; ia < activeSites.length; ++ia) {
        const i = activeSites[ia], li = at ? at[i] : i;
        for (let d = 1; d < maxSpan; ++d) {
          const j = (i + d) % n;
          if (!((activeSiteMask >> BigInt(j)) & 1n)) continue;
          if (j <= i && maxSpan === n) continue;
          const lj = at ? at[j] : j;
          pairMasks.push(bit(li) ^ bit(lj));
        }
      }
    }
    return pairMasks;
  }

  function refineCandidatePeaks(n, k, seeds, moves, score) {
    const evalMap = new Map();
    function scoreOut(word) {
      if (!evalMap.has(word)) evalMap.set(word,score(word));
      return evalMap.get(word);
    }
    for (const word of seeds) scoreOut(word);
    const maxEvals = n > 48 ? 320 : 800;
    const topSeeds = [...evalMap.entries()].sort((a, b) => compareProb(b[1], a[1]) || compare(a[0], b[0])).slice(0, 6);
    for (let [cur, curP] of topSeeds) {
      let imp = true, passes = 0;
      while (imp && passes < 5 && evalMap.size < maxEvals) {
        imp = false; ++passes;
        let bestW = cur, bestP = curP;
        for (let pi = 0; pi < moves.length && evalMap.size < maxEvals; ++pi) {
          const cand = cur ^ moves[pi];
          const p = scoreOut(cand);
          if (compareProb(p, bestP) > 0) { bestP = p; bestW = cand; imp = true; }
        }
        cur = bestW; curP = bestP;
      }
    }
    const topWave = [...evalMap.entries()].sort((a, b) => compareProb(b[1], a[1]) || compare(a[0], b[0])).slice(0, 8);
    for (const [pk] of topWave) {
      const lim = Math.min(moves.length, n);
      for (let pi = 0; pi < lim && evalMap.size < maxEvals + 224; ++pi) scoreOut(pk ^ moves[pi]);
    }
    const ranked = [];
    for (const [wOut, p] of evalMap) if (Number(p) > 0) ranked.push([p, wOut]);
    ranked.sort(rowOrder);
    return ranked.slice(0,k);
  }

  // Move terminal basis permutations and phases to readout. A gate may
  // cross later gates on disjoint wires. Store the forward phase and both
  // directions of the permutation so candidates and queries stay consistent.
  function factorReadout(n,gates) {
    const mixed = new Uint8Array(n), suffix = [], core = [];
    const ops = [..._decompose(gates)].filter(([op]) => op !== "id" && op !== "barrier");
    let permutes = false;
    for (let j = ops.length-1; j >= 0; --j) {
      const [op, wires, angle] = ops[j];
      if (wires.every(q => !mixed[q])) {
        const t = angle == null ? 0 : signalAngle(angle);
        const d = wires.length === 1 ? 2 : 4;
        const matrix = d === 2 ? mgGate1(op,t) : mgGate2(op,false,t);
        const [a,b] = wires.map(bit);
        const masks = d === 2 ? [0n,a] : [0n,b,a,a|b];
        const forward = [], inverse = [], phase = [];
        let count = 0;
        for (let i=0; i<d; ++i) for (let k=0; k<d; ++k) {
          const z = matrix[i*d+k];
          if (!z[0] && !z[1]) continue;
          ++count;
          forward[k] = inverse[i] = masks[i] ^ masks[k];
          phase[k] = z;
        }
        if (count === d) {
          permutes ||= forward.some(Boolean);
          suffix.push({a,b,forward,inverse,phase});
          continue;
        }
      }
      core.push(ops[j]);
      for (const q of wires) mixed[q] = 1;
    }
    core.reverse();
    suffix.reverse();
    function index(x,{a,b}) {
      const i = (x & a) ? 1 : 0;
      return b === undefined ? i : 2*i + ((x & b) ? 1 : 0);
    }
    function external(x) {
      for (const gate of suffix) x ^= gate.forward[index(x,gate)];
      return x;
    }
    function finish(x,z) {
      let phase = [1,0];
      for (const gate of suffix) {
        const i = index(x,gate);
        phase = mgMulC(phase,gate.phase[i]);
        x ^= gate.forward[i];
      }
      return scored(phaseValue(phaseMul(z,complex(...phase))));
    }
    function internal(x) {
      for (let j=suffix.length-1; j>=0; --j) {
        const gate = suffix[j];
        x ^= gate.inverse[index(x,gate)];
      }
      return x;
    }
    return {core,finish,internal,external,permutes,rotations:ops.length};
  }

  function pairProgram({n, gates, start}, estimateCandidates) {
    const {core,finish,internal,external,permutes,rotations} = factorReadout(n,gates);
    const program = symbolicPairBlocks(n,core,start,finish,estimateCandidates);
    const summary = Object.freeze({...program.summary,rotations,
      ...(estimateCandidates ? {candidateSource:"spinor-search"} : {})});
    if (!permutes) return {...program,summary};
    return {
      summary,
      evaluationGroup:x => program.evaluationGroup(internal(x)),
      value(x,progress) {
        return program.value(internal(x),progress);
      },
      candidates(k) {
        return program.candidates(k).map(external);
      },
    };
  }

  // Report probability before any corrective scaling. A missing full norm
  // is distinct from a small probability sum over the displayed candidates.
  function pairNorm(logMass) {
    if (!Number.isFinite(logMass)) throw new RangeError("Bosonic Pair lost the state norm. Cannot normalize amplitudes.");
    const totalProbability = 2**logMass;
    const normWarning = Math.abs(Math.expm1(logMass * Math.LN2)) > 1e-6;
    return {totalProbability,logMass,normWarning};
  }

  // Work counts can exceed the range of Number. Report at most one
  // thousand intermediate fractions, reserving 100% for the finished row.
  function amplitudeMeter(total,report) {
    if (!report || !total) return;
    let next = 0n;
    return {
      done:0n,
      tick(offset) {
        const completed = this.done + offset;
        if (completed < next || completed >= total) return;
        next = completed + total/1000n + 1n;
        report(Number(10000n*completed/total)/10000);
      },
      advance(amount) {
        this.done += amount;
        this.tick(0n);
      },
    };
  }

  // Each pair has two physical occupations, 00 and 11. Keep a block's
  // transformations implicit and bind the output only when it is queried.
  function symbolicPairBlocks(n, gates, start, finish, estimateCandidates) {
    const groups = Array.from({length:n}, (_,i) => [i]);
    for (const [, [a,b]] of gates) {
      if (b === undefined || groups[a] === groups[b]) continue;
      const merged = groups[a].concat(groups[b]);
      for (const q of merged) groups[q] = merged;
    }
    const local = new Int32Array(n), blocks = new Map();
    let entries = 0n;
    for (const wires of new Set(groups)) {
      wires.sort((a,b) => a-b);
      wires.forEach((q,i) => { local[q] = i; });
      blocks.set(wires, []);
      entries += bit(wires.length);
    }
    for (const [op,qs,angle] of gates) {
      blocks.get(groups[qs[0]]).push([op,qs.map(q => local[q]),angle]);
    }
    const states = Array.from(blocks, ([wires,ops]) => symbolicPairBlock(wires,ops,start));
    // The self sign makes every factor a rotation even if a cross sign
    // changes. Its squared norm is cos²(t/2) + sin²(t/2) = 1 symbolically.
    const norm = pairNorm(0);
    let totalWork;
    function value(x,progress) {
      // Cached symbolic products count as complete when reached.
      let meter;
      if (progress) {
        totalWork ??= states.reduce((sum,block) => sum + block.work(),0n);
        meter = amplitudeMeter(totalWork,progress);
      }
      let z = cone;
      for (const block of states) {
        z = phaseMul(z,block.value(x,meter));
        if (z === czero) break;
      }
      return finish(x,z);
    }
    function candidates(k) {
      let top = [[0,0n]];
      for (const block of states) {
        const best = block.candidates(k,estimateCandidates);
        top = top.flatMap(([p,x]) => best.map(([q,y]) => [p+q,x|y])).sort(rowOrder).slice(0,k);
      }
      return top.map(([,x]) => x);
    }
    // "work" counts logical block entries, regardless of storage.
    const projectedSigns = states.reduce((sum,b) => sum+b.projected,0);
    const correctionDirections = states.reduce((max,b) => Math.max(max,b.corrections),0);
    const approximatedSigns = states.reduce((sum,b) => sum+b.changed,0);
    const estimated = approximatedSigns !== 0;
    // State 2-norm errors add across unit-norm tensor factors. Report
    // only bounds tighter than the trivial distance of two unit vectors.
    const error = states.reduce((sum,b) => sum+b.error,0);
    const errorBound = !estimated ? 0 : error > 0 && error < 2 ? error : null;
    const phase = Object.freeze({mode:"pair",blocks:states.length,work:String(entries),symbolic:true,
      backend:estimated ? "pair-symbolic" : "pair-exact",normMethod:"unitarity",
      projectedSigns,correctionDirections,approximatedSigns});
    const summary = Object.freeze({method:"signal",phase,rank:n,active:0,required:0,maxBits:null,
      ...(!estimateCandidates && states.some(b => b.search) ? {candidateSource:"pair-search"} : {}),
      rotations:gates.length,omitted:0,estimated,errorBound,...norm});
    // Addresses in the same group can reuse each block's last evaluation.
    // Each block places its key on its own disjoint set of wires.
    const evaluationGroup = x => states.reduce((key,b) => key | b.group(x),0n);
    return {value,candidates,summary,evaluationGroup};
  }

  // A coefficient stays factored in the group algebra X^a X^b = X^(a XOR b).
  // A shift T_z negates each X^a with odd z.a. A rotation is the operator
  // cos(t/2) + i^(k-1) sin(t/2) X^x T_z. At a Walsh character u this gives
  // F'(u) = c F(u) + b (-1)^(x.u) F(u XOR z). There is no list of c_a.
  //
  // Each row has O(m) characters and there are at most O(m) coupled
  // rows. Check costs in log space before allocating values. Keep each
  // product within one 32-bit byte address space of complex doubles.
  function pairWorkspace(terms) {
    const bits = Math.ceil(Math.log2(Math.max(1,terms)));
    const limit = 32-Math.log2(2*Float64Array.BYTES_PER_ELEMENT);
    const dimensions = Math.min(8+bits,limit);
    const capacity = Math.min(dimensions+bits+2,limit);
    // A full projection can reuse the space of a batch of 16 queries.
    return {dimensions,capacity,shared:Math.min(dimensions+4,capacity)};
  }

  // Only earlier monomials can see a shift. Reduce their sign tests in
  // reverse order. Bits above j can be ignored at factor j and thereafter.
  function pairDirections(factors,dimensions,signs) {
    const basis = new Map(), axes = [], columns = [];
    for (let j=factors.length-1; j>=0; --j) {
      const z = factors[j].z, test = signs.project(z), mask = bit(j+1)-1n;
      let row = test & mask;
      while (row) {
        const p = lowBit(row);
        if (!basis.has(p)) {
          basis.set(p,row);
          axes.push(z);
          columns.push(test);
          break;
        }
        row ^= basis.get(p) & mask;
      }
    }
    if (axes.length <= dimensions) return axes;
    // Cover every required self sign, so each factor remains unitary.
    // Each direction fixes at least half the remaining tests by choosing
    // the majority at the last opportunity to flip each bit.
    const last = [];
    let rest = 0n;
    for (let i=columns.length-1; i>=0; --i) {
      last[i] = columns[i] & ~rest;
      rest |= columns[i];
    }
    const cover = [];
    while (rest) {
      let shift = 0n, flips = 0n;
      for (let i=0; i<axes.length; ++i) {
        const mask = last[i] & rest;
        if (bitCount(mask & flips)*2 < bitCount(mask)) {
          flips ^= columns[i];
          shift ^= axes[i];
        }
      }
      cover.push(shift);
      rest &= ~flips;
    }
    return linearBasis(cover.concat(axes));
  }

  // Bind a shift to the available arguments. Preserve its self sign first
  // so the two contributions always form a unitary rotation. Then satisfy
  // preceding signs by priority, breaking ties in reverse gate order.
  function pairShift(factors,j,dimensions,priority) {
    const space = Array.from({length:dimensions},(_,i) => 1 << i);
    const z = factors[j].z;
    let code = 0;
    function constrain(i) {
      const {sign,x} = factors[i];
      const pos = space.findIndex(v => parity32(sign & v));
      if (pos < 0) return;
      const [v] = space.splice(pos,1);
      if (parity32(code & sign) !== signalParity(x & z)) code ^= v;
      for (let p=0; p<space.length; ++p) if (parity32(space[p] & sign)) space[p] ^= v;
    }
    constrain(j);
    if (priority) {
      for (const i of priority) {
        if (!space.length) break;
        if (i < j) constrain(i);
      }
    } else {
      for (let i=j-1; i>=0 && space.length; --i) constrain(i);
    }
    return code;
  }

  // Project the signed shifts onto a common basis. Count differences only
  // at earlier factors. The current factor's sign is always constrained.
  function pairProjection(factors,columns,axes,fit) {
    const rows = [];
    function reduce(u) {
      let code = 0;
      for (const r of rows) if (u & r.p) { u ^= r.v; code ^= r.code; }
      return {key:u,code};
    }
    for (let i=0; i<axes.length; ++i) {
      const {key,code} = reduce(axes[i]);
      rows.push({p:lowBit(key),v:key,code:code ^ (1<<i)});
    }
    const flips = axes.map(a => columns.project(a));
    const cost = fit?.cost || bitCount;
    let changed = 0, distance = 0, error = 0;
    for (let j=0; j<factors.length; ++j) {
      const f = factors[j], {key,code} = reduce(f.z);
      f.sign = 0;
      for (let i=0; i<axes.length; ++i) if (signalParity(f.x & axes[i])) f.sign |= 1<<i;
      f.shift = code;
      if (!key) continue;
      f.shift = pairShift(factors,j,axes.length,fit?.priority);
      const mask = bit(j)-1n;
      let diff = columns.project(f.z);
      for (let i=0; i<axes.length; ++i) if ((f.shift>>>i)&1) diff ^= flips[i];
      diff &= mask;
      if (!diff) continue;
      // A move toggles one axis, or two of equal self parity.
      let errors = cost(diff);
      const pivot = f.sign & -f.sign, t = 31-Math.clz32(pivot);
      for (let i=0; i<axes.length; ++i) {
        const bit = 1<<i, pair = f.sign & bit;
        if (bit === pivot) continue;
        const delta = (flips[i] ^ (pair ? flips[t] : 0n)) & mask;
        const count = cost(diff ^ delta);
        if (count < errors) {
          diff ^= delta;
          errors = count;
          f.shift ^= bit ^ (pair ? pivot : 0);
        }
      }
      changed += bitCount(diff);
      if (fit) {
        distance += errors*fit.weights[j];
        error += 2*Math.min(1,errors)*fit.weights[j];
      }
    }
    return {changed,reduce,pivots:rows.reduce((mask,r) => mask | r.p,0n),distance,error};
  }

  // Flipping a sign at i changes the rotation by at most 2|sin(theta_i/2)|.
  // A shift at j exposes that difference only through its sine term. Use
  // these weights to prioritize strong interactions when the whole set of
  // residual tests cannot be carried. Neither rotation is removed.
  function pairWeightedProjection(factors,columns,axes,rowBits) {
    const weights = factors.map(f => Math.abs((f.weights ??= sincos(f.theta/2))[1]));
    // A few repeated angles can be scored with bitset intersections.
    const classes = new Map();
    for (let i=0; i<weights.length; ++i) {
      classes.set(weights[i],(classes.get(weights[i]) || 0n) | bit(i));
      if (classes.size > 8) break;
    }
    const priority = Array.from(factors.keys()).sort((a,b) => weights[b]-weights[a] || b-a);
    function cost(mask) {
      let sum = 0;
      if (classes.size > 8) {
        for (const i of phaseIndices(mask)) sum += weights[i];
      } else {
        for (const [weight,group] of classes) sum += weight*bitCount(group & mask);
      }
      return sum;
    }
    const fit = {cost,weights,priority};
    const primary = axes.length;
    let best = pairProjection(factors,columns,axes,fit);
    let score = best.distance, projected = best.changed;
    const strong = linearBasis(priority.map(i => factors[i].z).concat(axes));
    // Try a basis ordered by rotation strength. Each extra Walsh direction
    // doubles the row count. Keep it only if the weighted mismatch falls
    // by more than the increase in work.
    const self = factors.filter(f => signalParity(f.x & f.z));
    for (let i=0; i<=rowBits && primary+i<=strong.length && score; ++i) {
      const trial = strong.slice(0,primary+i);
      if (self.some(f => !trial.some(a => signalParity(a & f.x)))) continue;
      const copy = factors.map(f => ({...f}));
      const alt = pairProjection(copy,columns,trial,fit);
      const next = alt.distance*2**i;
      if (next < score) {
        axes.splice(0,axes.length,...trial);
        for (let j=0; j<copy.length; ++j) factors[j] = copy[j];
        best = alt;
        score = next;
        if (!i) projected = best.changed;
      } else if (i) break;
    }
    return {...best,projected};
  }

  function pairCoefficientExpression(ops,support,translations,dependent,space,resolve) {
    const factors = ops.map(({x,z,k,theta}) => {
      for (const [p,test] of dependent) if (z & p) z ^= test;
      return {x,z,k,theta};
    });
    // Extract the specified translation by a signed Walsh average. R_y
    // followed by a sign is a Hadamard on that character. The other half
    // of the normalization and the final sign are applied at the root.
    for (const p of _bits(translations)) factors.push({x:p,z:p,k:1,theta:Math.PI/2});
    const domain = support | translations;
    const columns = phaseColumns(factors,"x");
    const direct = bitCount(domain) <= space.shared;
    const directions = direct ? [..._bits(domain)] : pairDirections(factors,space.dimensions,columns);
    const primary = direct ? directions.length : Math.min(space.dimensions,directions.length);
    const axes = directions.slice(0,primary), size = 2**primary;
    // Use all residual directions when their Walsh moments fit. Otherwise
    // preserve the most influential sign interactions in the projection.
    const rowBits = space.capacity-primary;
    const fits = directions.length-primary <= rowBits;
    let {changed,reduce,pivots,error,projected=changed} = resolve && !fits ?
      pairWeightedProjection(factors,columns,axes,rowBits) : pairProjection(factors,columns,axes);
    if (resolve && changed && fits) {
      axes.push(...directions.slice(primary));
      ({changed,reduce,pivots} = pairProjection(factors,columns,axes));
    }
    const corrections = axes.length-primary;
    const extra = bitCount(translations);
    const half = phaseScalar(extra & 1 ? Math.SQRT1_2 : 1,0,-Math.floor(extra/2));

    // For F(p,e), with p in the projection and e in the residual space,
    // G(p,t) = mean_e (-1)^(t.e) F(p,e). A factor with sign (s,h) and
    // shift (d,w) reads (-1)^(s.p + (t XOR h).w) G(p XOR d,t XOR h).
    // Initially only moment zero is live. Compile the moment couplings
    // once. The factor weights and the output are bound only on demand.
    const moments = [], live = [0], present = new Set(live);
    let work = 0n, last, parity;
    for (const f of factors) {
      f.h = f.sign >>> primary;
      f.w = f.shift >>> primary;
      f.sign &= size-1;
      f.shift &= size-1;
      f.grow = !present.has(f.h);
      if (f.grow) {
        const end = live.length;
        for (let i=0; i<end; ++i) {
          const t = live[i] ^ f.h;
          live.push(t);
          present.add(t);
        }
      }
      f.count = live.length;
      work += BigInt(f.count);
    }
    function moment(t) {
      return moments[t] ??= {real:new Float64Array(size),imag:new Float64Array(size)};
    }
    function evaluate(key,meter) {
      if (key === last) { meter?.advance(work); return; }
      last = undefined;
      if (!parity) {
        parity = new Int8Array(size);
        parity[0] = 1;
        for (let p=1; p<size; ++p) parity[p] = -parity[p & (p-1)];
      }
      const seed = moment(0);
      seed.real.fill(1);
      seed.imag.fill(0);
      for (const f of factors) {
        const {x,k,theta,sign,shift,h,w,grow,count} = f;
        const [a,s] = f.weights ??= sincos(theta/2);
        const phase = (k-1+2*signalParity(key & x)) & 3;
        const top = h ? size : 1 << (31-Math.clz32(shift));
        const end = grow ? count/2 : count;
        for (let l=0; l<end; ++l) {
          const t = live[l], other = t ^ h;
          if (!grow && t > other) continue;
          const {real,imag} = moments[t];
          const b = ((phase >> 1) ^ parity32(other & w)) ? -s : s;
          if (!h && !shift) {
            for (let p=0; p<size; ++p) {
              const y = b*parity[p & sign], r = real[p], i = imag[p];
              real[p] = a*r - y*i;
              imag[p] = a*i + y*r;
            }
            continue;
          }
          const {real:R,imag:I} = moment(other);
          if (grow) {
            // The other moment is identically zero before this rotation.
            // Overwrite it even when reusing a previous query's workspace.
            if (phase & 1) {
              for (let p=0; p<size; ++p) {
                const q = p ^ shift, y = b*parity[p & sign], r = real[p], i = imag[p];
                R[q] = -y*i;
                I[q] = y*r;
                real[p] = a*r;
                imag[p] = a*i;
              }
            } else {
              for (let p=0; p<size; ++p) {
                const q = p ^ shift, y = -b*parity[p & sign], r = real[p], i = imag[p];
                R[q] = y*r;
                I[q] = y*i;
                real[p] = a*r;
                imag[p] = a*i;
              }
            }
          } else if (phase & 1) {
            for (let lo=0; lo<size; lo+=2*top) for (let p=lo; p<lo+top; ++p) {
              const q = p ^ shift, y = b*parity[p & sign];
              const r = real[p], i = imag[p], u = R[q], v = I[q];
              real[p] = a*r - y*v;
              imag[p] = a*i + y*u;
              R[q] = a*u - y*i;
              I[q] = a*v + y*r;
            }
          } else {
            for (let lo=0; lo<size; lo+=2*top) for (let p=lo; p<lo+top; ++p) {
              const q = p ^ shift, y = b*parity[p & sign];
              const r = real[p], i = imag[p], u = R[q], v = I[q];
              real[p] = a*r + y*u;
              imag[p] = a*i + y*v;
              R[q] = a*u - y*r;
              I[q] = a*v - y*i;
            }
          }
        }
        meter?.advance(BigInt(count));
      }
      last = key;
    }
    function value(u,meter) {
      const {key,code} = reduce(u);
      evaluate(key,meter);
      const scale = signalParity(u & translations) ? phaseNeg(half) : half;
      const j = code & (size-1), e = code >>> primary;
      // Invert only the requested character. Compensate cancellation
      // between moments without discarding small terms.
      let re = 0, im = 0, cr = 0, ci = 0;
      for (const t of live) {
        const z = parity32(e & t) ? -1 : 1, m = moments[t];
        const r = z*m.real[j] - cr, i = z*m.imag[j] - ci;
        const a = re+r, b = im+i;
        cr = (a-re)-r;
        ci = (b-im)-i;
        re = a;
        im = b;
      }
      return phaseMul(scale,phaseScalar(re,im));
    }
    function candidates(k,word) {
      // Some products have fewer shift directions than requested results.
      // Each class has positive mass, so at most k classes are needed.
      const free = domain & ~pivots, heap = [];
      let key = 0n;
      do {
        evaluate(key);
        const {real,imag} = moments[0];
        for (let i=0; i<size; ++i) {
          const p = real[i]*real[i] + imag[i]*imag[i];
          if (!p || (heap.length === k && p < heap[0][0])) continue;
          let u = key;
          for (let j=i; j; j &= j-1) u ^= axes[31-Math.clz32(j & -j)];
          for (const [q,test] of dependent) if (signalParity(u & test)) u |= q;
          heapPush(heap,[p,-word(u)]);
          if (heap.length > k) heapPop(heap);
        }
        key = (key-free) & free;
      } while (heap.length < k && key);
      return heap.map(([p,neg]) => [Math.log2(p)/2,-neg]).sort(rowOrder);
    }
    return {work,value,changed,corrections,projected,error,candidates,complete:axes.length === bitCount(domain),
      group:u => reduce(u).key};
  }

  const PAIR_SEARCH_BITS = 12;

  // Moving a Pauli rotation back through commuting factors does not
  // change the product. At its new position only the span of earlier X
  // labels is reachable, so Z masks agreeing on that span are equivalent.
  // A combined quarter turn belongs to the Clifford reference. Rebuild it
  // after a pass that removed rotations, retaining the global phase.
  function pairMerge(bits,source,start) {
    let {plan,offset,turns} = source;
    let ref = signalReference(bits,plan,start), ops = signalRotations(bits,plan,ref);
    const initial = {ref,ops};
    for (;;) {
      const angles = ops.map(op => op.theta);
      function visible(mask,end) {
        if (mask) for (let i=0; i<end; ++i) {
          if (angles[i] && signalParity(mask & ops[i].x)) return true;
        }
        return false;
      }
      let changed = false;
      for (let j=0; j<ops.length; ++j) {
        const f = ops[j];
        if (!f.x && !visible(f.z,j)) {
          offset += (f.k & 2 ? 1 : -1)*f.theta/2;
          angles[j] = 0;
          changed = true;
          continue;
        }
        for (let i=j-1; i>=0; --i) {
          if (!angles[i]) continue;
          const g = ops[i];
          if (signalParity((f.x & g.z) ^ (f.z & g.x))) break;
          if (f.x !== g.x || ((f.k ^ g.k) & 1) || visible(f.z ^ g.z,i)) continue;
          angles[i] += ((f.k ^ g.k) & 2) ? -angles[j] : angles[j];
          angles[j] = 0;
          changed = true;
          break;
        }
      }
      if (!changed) return {ref,ops,plan,turns,offset,initial};
      const next = [];
      let i = 0;
      for (const op of plan) {
        if (op[0] !== "r") { next.push(op); continue; }
        const theta = angles[i++];
        if (!theta) continue;
        const k = Math.round(theta/(Math.PI/2)), rest = theta - k*(Math.PI/2);
        if (k & 3) next.push(["s",op[1],k & 3]);
        turns -= 2*k;
        if (rest) next.push(["r",op[1],rest]);
      }
      plan = next;
      ref = signalReference(bits,plan,start);
      ops = signalRotations(bits,plan,ref);
    }
  }

  function symbolicPairBlock(wires,gates,start) {
    const masks = wires.map(bit), bits = wires.map((_,i) => bit(i));
    function localWord(x) {
      let y = 0n;
      for (let i=0; i<masks.length; ++i) if (x & masks[i]) y |= bits[i];
      return y;
    }
    function externalWord(y) {
      let x = 0n;
      for (const i of phaseIndices(y)) x |= masks[i];
      return x;
    }

    // Reuse the gate algebra to express every transformation relative to
    // the block's Clifford basis. A residual gate is a pair of coefficients
    // (identity, Pauli shift), with a sign controlled by earlier shifts.
    // Keep the original reference for the fast candidate search. Only the
    // amplitude product uses the simplified rotations in that mode.
    const {plan,turns,offset,ref,ops,initial} = pairMerge(bits,signalGates(gates),localWord(start));
    const rank = ref.pivots.size, angle = turns + ref.turns;
    let base;
    function referenceValue() {
      const [c,s] = sincos(offset + (angle & 3)*Math.PI/8);
      const scale = (rank & 1) ? Math.SQRT1_2 : 1;
      return timesI(phaseScalar(c*scale,s*scale,-Math.floor(rank/2)),angle >> 2);
    }
    const sites = ops.length ? pairSites(bits.length,plan) : [];
    const nodes = ops.map(({x,k,theta},i) => ({
      p:bit(i),site:sites[i],neighbors:0n,sign:x & ref.support,target:0n,k,theta
    }));
    const columns = phaseColumns(ops,"x");
    for (let i=0; i<nodes.length; ++i) {
      const prev = columns.project(ops[i].z) & (nodes[i].p-1n);
      nodes[i].neighbors |= prev;
      for (const j of phaseIndices(prev)) nodes[j].neighbors |= nodes[i].p;
    }

    // Nonpivot output bits constrain the XOR of the selected shifts.
    // Row-reduce once, carrying the address tests as symbolic right sides.
    const rows = new Map(), checks = [], dependent = [];
    let translations = 0n;
    for (const q of bits) {
      if (ref.support & q) continue;
      let row = columns.columns.get(q) || 0n, target = q;
      for (const [p,r] of rows) if (row & p) { row ^= r.row; target ^= r.target; }
      if (!row) { checks.push(target); dependent.push([q,target]); continue; }
      translations |= q;
      const p = lowBit(row);
      for (const r of rows.values()) if (r.row & p) { r.row ^= row; r.target ^= target; }
      rows.set(p,{row,target});
    }
    // Substitute s_p = parity(row without p) XOR parity(target & address).
    // A quadratic sign becomes cross-edges, a diagonal sign and a test.
    // Keep the two possible parity coefficients on p itself.
    for (const [p,{row,target}] of rows) {
      const node = nodes[indexOfBit(p)], rest = row ^ p, adj = node.neighbors;
      for (const j of phaseIndices(adj)) {
        const other = nodes[j];
        other.sign ^= target;
        other.neighbors ^= p | (rest & ~other.p);
        if (rest & other.p) other.k ^= 2;
      }
      for (const j of phaseIndices(rest)) nodes[j].neighbors ^= p | (adj & ~nodes[j].p);
      node.target = target;
      node.neighbors = rest;
    }
    const factors = [];
    const space = pairWorkspace(initial.ops.length + bitCount(translations));
    const outputBits = bitCount(ref.support | translations);
    // Prefer a narrow substitution when many addresses share a projection.
    // If they do not, let the pending signs use that same workspace.
    const maxRank = outputBits > space.capacity ? space.capacity :
      outputBits <= space.shared ? Math.max(0,outputBits-4) : space.shared;
    let coefficient;
    function operator(resolve=false) {
      return pairCoefficientExpression(ops,ref.support,translations,dependent,space,resolve);
    }
    for (const mask of connectedMasks(nodes.map(v => v.p | v.neighbors))) {
      const factor = pairTransform([...phaseIndices(mask)].map(i => nodes[i]),maxRank);
      if (!factor) { coefficient = operator(true); break; }
      factors.push(factor);
    }
    const search = coefficient ? !!coefficient.corrections || !coefficient.complete :
      linearBasis(factors.flatMap(f => f.tests)).length > PAIR_SEARCH_BITS;
    let selector;
    function work() {
      if (coefficient) return coefficient.work;
      return factors.reduce((sum,factor) => sum + factor.work(),0n);
    }
    function value(x,meter) {
      const {coords,t,k} = ref.shift(localWord(x) ^ ref.word);
      for (const check of checks) if (signalParity(t & check)) return czero;
      base ??= referenceValue();
      let z = timesI(base,k);
      if (coefficient) return phaseMul(z,coefficient.value(coords | (t & translations),meter));
      for (const factor of factors) {
        z = phaseMul(z,factor.value(coords | t,meter));
        if (z === czero) break;
      }
      return z;
    }
    function candidates(k,estimate) {
      if (estimate && initial.ops.length) {
        return estimatedPairCandidates(wires.length,initial.ref,initial.ops,k)
          .map(([p,x]) => [p,externalWord(x)]);
      }
      if (coefficient || search) {
        // Rank within the primary projection. Resolving a chosen address
        // always uses the amplitude product, including its coupled moments.
        selector ??= coefficient && !coefficient.corrections ? coefficient : operator();
        return selector.candidates(k,u => {
          let x = ref.word ^ (u & ~ref.support);
          for (const p of _bits(u & ref.support)) x ^= ref.pivots.get(p).x;
          return externalWord(x);
        });
      }
      const dirs = Array.from(ref.pivots.values(), g => ({u:g.pivot,x:g.x}));
      for (const t of linearBasis(ops.map(op => op.x & ~ref.support))) dirs.push({u:t,x:t});
      return pairCandidates(ref.word,dirs,factors,k).map(([p,x]) => [p,externalWord(x)]);
    }
    function group(x) {
      if (!coefficient || coefficient.complete) return 0n;
      const {coords,t} = ref.shift(localWord(x) ^ ref.word);
      return externalWord(coefficient.group(coords | (t & translations)));
    }
    return {value,candidates,work,group,search,changed:coefficient?.changed || 0,
      corrections:coefficient?.corrections || 0,projected:coefficient?.projected || 0,
      error:coefficient?.changed ? coefficient.error || Infinity : 0};
  }

  // Search in the block's own coordinates. Nonpivot bits select a translation
  // and pivot bits select signs. The default uses a separate, coarse polynomial.
  function estimatedPairCandidates(n,ref,ops,k) {
    const terms = sparseRotationTerms(ops,{rescale:true});
    const {support,pivots} = ref;
    const active = ops.reduce((mask,op) => mask | op.x,0n);
    function score(u) {
      const coords = u & support, t = u ^ coords;
      let re = 0, im = 0;
      for (const [label,[a,b]] of terms) {
        if ((label & ~support) !== t) continue;
        const sign = signalParity(label & coords) ? -1 : 1;
        re += sign*a;
        im += sign*b;
      }
      return re*re + im*im;
    }
    function extend(st,q,b) {
      const p = bit(q), pivot = support & p;
      if (!(active & p)) return pivot || !b ? st : null;
      const next = new Map();
      for (const [label,[a,c]] of st.terms) {
        if (!pivot && Boolean(label & p) !== Boolean(b)) continue;
        const key = label & ~p, sign = pivot && b && (label & p) ? -1 : 1;
        const v = next.get(key);
        if (v) { v[0] += sign*a; v[1] += sign*c; }
        else next.set(key,[sign*a,sign*c]);
      }
      // Distinct remaining labels are orthogonal, so their squared magnitudes
      // give the prefix mass up to a factor common to this whole beam level.
      let mass = 0;
      for (const [a,c] of next.values()) mass += a*a + c*c;
      if (mass > 0) return {terms:next,logM:Math.log(mass)};
    }
    let ranked;
    if (n <= 8) ranked = smallCandidatePeaks(n,k,score);
    else {
      const beam = marginalBeam(n,k,{word:0n,terms,logM:0},extend);
      const zero = ref.shift(ref.word);
      const seeds = [0n,zero.coords | zero.t,...beam];
      // A single coordinate can change either occupation of a Bosonic pair.
      const moves = [..._bits(active), ...excitationPairs(n,active,null,(i,j) => {
        const mask = bit(i) | bit(j);
        return ops.reduce((w,op) => (op.x & mask) === mask ? w + op.theta**2 : w,0);
      })];
      ranked = refineCandidatePeaks(n,k,seeds,moves,score);
    }
    return ranked.map(([p,u]) => {
      let x = ref.word ^ (u & ~support);
      for (const m of _bits(u & support)) x ^= pivots.get(m).x;
      return [Math.log2(p)/2,x];
    });
  }

  // Recover locality even when neighboring wires have distant indices.
  function pairSites(n,plan) {
    const adj = Array.from({length:n},() => new Set()), sites = [];
    for (const [op,a,b] of plan) {
      if (op === "r") sites.push(a);
      if (op === "cx") { adj[a].add(b); adj[b].add(a); }
    }
    const degree = (a,b) => adj[a].size-adj[b].size;
    const rank = new Map(), queue = [];
    function visit(q) {
      if (rank.has(q)) return;
      rank.set(q,rank.size);
      queue.push(q);
    }
    let head = 0;
    for (const start of [...adj.keys()].sort(degree)) {
      visit(start);
      while (head < queue.length) {
        for (const q of [...adj[queue[head++]]].sort(degree)) visit(q);
      }
    }
    return sites.map(q => ({q,rank:rank.get(q)}));
  }

  // After substitution the quadratic signs are symmetric. Only build a
  // substitution plan if its pending signs fit the linear workspace.
  function pairOrder(nodes,maxRank) {
    const mask = nodes.reduce((m,v) => m | v.p,0n);
    const orders = [nodes];
    for (const key of ["rank","q"]) {
      const order = nodes.slice().sort((a,b) => a.site[key]-b.site[key]);
      if (!orders.some(other => other.every((v,i) => v === order[i]))) orders.push(order);
    }
    // Moving v across the cut removes its column and adds its row.
    // The column costs one dimension exactly when its unit vector is
    // in the span. The row is free if it reduces to zero modulo that bit.
    // Choose between nearby variables without evaluating any coefficients.
    let best, cost = Infinity;
    function schedule(seed,refine) {
      const order = seed.slice();
      let pending = mask, basis = new Map(), work = 0, peak = 0;
      function reduce(row) {
        while (row) {
          const pivot = basis.get(lowBit(row));
          if (!pivot) break;
          row ^= pivot;
        }
        return row;
      }
      for (let i=0; i<order.length; ++i) {
        if (refine) {
          let pick = i, change = 2;
          for (let j=i; j<Math.min(i+3*maxRank,order.length); ++j) {
            const {p,neighbors} = order[j], row = neighbors & pending;
            const lost = !reduce(p);
            const added = !!reduce(row) && (lost || !!reduce(row ^ p));
            const delta = Number(added)-Number(lost);
            if (delta < change) { change = delta; pick = j; }
            if (change === -1) break;
          }
          if (pick !== i) order.splice(i,0,order.splice(pick,1)[0]);
        }
        const v = order[i];
        pending ^= v.p;
        const prev = basis;
        basis = new Map();
        function add(x) {
          const row = reduce(x & pending);
          if (row) basis.set(lowBit(row),row);
        }
        for (const row of prev.values()) add(row);
        add(v.neighbors);
        // A forward ordering can briefly exceed the workspace and still
        // give a useful seed for the reverse pass. No values are allocated.
        if (basis.size > maxRank + 5) return;
        peak = Math.max(peak,basis.size);
        work += 2**basis.size;
      }
      if (peak <= maxRank && work < cost) { best = order; cost = work; }
      return order;
    }
    const retry = [];
    for (const order of orders) {
      schedule(order,false);
      if (maxRank > 1) {
        const forward = schedule(order,true);
        const reverse = forward && schedule(forward.slice().reverse(),true);
        if (reverse) retry.push(reverse);
      }
    }
    // A second sweep can free a pivot that became redundant on the way
    // back. Only retry if no substitution fits the original workspace.
    if (!best) for (const reverse of retry) {
      const forward = schedule(reverse.slice().reverse(),true);
      if (forward) schedule(forward.slice().reverse(),true);
    }
    return best;
  }

  // Bind the two address parities only at readout. Target constraints
  // with neighbors contribute the two coefficients of a parity test.
  function pairWeights({theta,k,sign,target,neighbors}) {
    const [c,s] = sincos(theta/2);
    const a = complex(c,0), b = timesI(complex(s,0),k-1);
    const weights = [], half = complex(0.5,0);
    for (const z of sign ? [b,phaseNeg(b)] : [b]) {
      if (!target) weights.push([a,z]);
      else if (!neighbors) weights.push([a,czero],[z,czero]);
      else {
        const plus = phaseMul(half,phaseAdd(a,z));
        const minus = phaseMul(half,phaseAdd(a,z,-1));
        weights.push([plus,minus],[plus,phaseNeg(minus)]);
      }
    }
    return u => weights[(signalParity(sign & u) << (target ? 1 : 0)) | signalParity(target & u)];
  }

  // Keep the sum as a product of symbolic pairs. A leaf contributes
  // a+b or a-b to its neighbor. Two vertices with the same external
  // neighbors are seen only through their XOR, so combine their weights.
  function pairExpression(nodes,maxRank) {
    const folds = [];
    const live = new Map(nodes.map(({p,site,neighbors},i) => [p,{p,site,neighbors,i}]));
    let mask = nodes.reduce((m,v) => m | v.p,0n);
    function fold(a,b,kind) {
      folds.push({i:a.i,j:b.i,kind});
      live.delete(b.p);
      mask ^= b.p;
    }
    let before;
    do {
      before = live.size;
      for (const v of live.values()) {
        const adj = v.neighbors & mask;
        if (adj && adj === lowBit(adj)) fold(live.get(adj),v,"leaf");
      }
      for (const joined of [false,true]) {
        const same = new Map();
        for (const v of live.values()) {
          const key = (v.neighbors & mask) | (joined ? v.p : 0n);
          if (same.has(key)) fold(same.get(key),v,joined ? "joined" : "equal");
          else same.set(key,v);
        }
      }
    } while (live.size < before);
    for (const v of live.values()) v.neighbors &= mask;

    const order = pairOrder([...live.values()],maxRank);
    if (!order) return null;

    // An independent sign on the remaining variables is one coordinate.
    // Removing the current variable loses at most one coordinate. Adding
    // its neighbor test gains at most one. Keep the other labels stable
    // so each transition can mix pairs of values in place.
    const steps = [], basis = [];
    let work = 0n, peak = 1;
    for (const v of order) {
      mask ^= v.p;
      const rows = [];
      function reduce(row,code) {
        for (const r of rows) if (row & r.p) { row ^= r.row; code ^= r.code; }
        return {row,code};
      }
      const size = 2**basis.length;
      work += BigInt(size);
      let sign = 0, lost = 0;
      for (let j=0; j<basis.length; ++j) {
        if (basis[j] & v.p) sign |= 1<<j;
        basis[j] &= mask;
        const {row,code} = reduce(basis[j],1<<j);
        if (row) rows.push({row,code,p:lowBit(row)});
        else lost = code;
      }
      const flip = v.neighbors & mask;
      const {row,code} = reduce(flip,0);
      let move = code;
      const pos = 31-Math.clz32(lost);
      if (row) {
        if (lost) basis[pos] ^= flip;
        else basis.push(flip);
      } else if (lost) {
        // Swap the lost coordinate with the highest bit before contraction.
        const p = 1<<pos, top = size/2;
        if (move & p) move ^= lost;
        if (p !== top) {
          if (move & top) move ^= top | p;
          sign = (sign & ~p) | ((sign & top) ? p : 0);
          basis[pos] = basis[basis.length-1];
        }
        basis.pop();
      }
      const next = 2**basis.length;
      steps.push({i:v.i,size,sign,lost,move,gain:!!row,next});
      peak = Math.max(peak,next);
    }

    let real, imag, reads;
    function evaluate(u,meter) {
      reads ??= nodes.map(pairWeights);
      const weights = reads.map(read => read(u));
      for (const {i,j,kind} of folds) {
        const [a,b] = weights[i], [c,d] = weights[j];
        if (kind === "leaf") {
          weights[i] = [phaseMul(a,phaseAdd(c,d)),phaseMul(b,phaseAdd(c,d,-1))];
        } else {
          weights[i] = [phaseAdd(phaseMul(a,c),phaseMul(b,d),kind === "joined" ? -1 : 1),
            phaseAdd(phaseMul(a,d),phaseMul(b,c))];
        }
      }
      real ??= new Float64Array(peak);
      imag ??= new Float64Array(peak);
      real[0] = 1;
      imag[0] = 0;
      let exponent = 0, count = 0;
      for (const {i,size,sign,lost,move,gain,next} of steps) {
        const [a,b] = weights[i];
        if (a === czero && b === czero) return czero;
        const e = Math.max(a === czero ? -Infinity : a.exponent || 0,
          b === czero ? -Infinity : b.exponent || 0);
        const ca = a === czero ? 0 : 2**((a.exponent || 0)-e);
        const cb = b === czero ? 0 : 2**((b.exponent || 0)-e);
        let ar = ca*a.real, ai = ca*a.imag, br = cb*b.real, bi = cb*b.imag;
        exponent += e;
        // Folded weights may span many orders of magnitude. Factor out a
        // common power of two so no rescaling is needed inside the loops.
        const mag = Math.max(Math.abs(ar),Math.abs(ai),Math.abs(br),Math.abs(bi));
        if (!mag) return czero;
        if (mag < 0.25 || mag > 2) {
          const exp = Math.floor(Math.log2(mag)), scale = 2**exp;
          ar /= scale; ai /= scale; br /= scale; bi /= scale;
          exponent += exp;
        }
        if (gain && !lost) {
          for (let p=0; p<size; ++p) {
            const x = real[p], y = imag[p], z = parity32(sign & p) ? -1 : 1;
            real[p+size] = z*(br*x-bi*y);
            imag[p+size] = z*(bi*x+br*y);
            real[p] = ar*x-ai*y;
            imag[p] = ar*y+ai*x;
          }
        } else if (gain) {
          const top = 1 << (31-Math.clz32(lost));
          // The two old labels agree on all other signs. Use their sum
          // and signed difference as values of the new coordinate.
          for (let lo=0; lo<size; lo+=2*top) for (let p=lo; p<lo+top; ++p) {
            const q = p ^ lost, z = parity32(sign & p) ? -1 : 1;
            const x = real[p], y = imag[p], r = real[q], s = imag[q];
            real[p] = ar*(x+r)-ai*(y+s);
            imag[p] = ai*(x+r)+ar*(y+s);
            real[q] = z*(br*(x-r)-bi*(y-s));
            imag[q] = z*(bi*(x-r)+br*(y-s));
          }
        } else if (lost) {
          const high = 1 << (31-Math.clz32(lost)), half = size/2;
          if (high !== half) {
            for (let lo=high; lo<half; lo+=2*high) for (let p=lo; p<lo+high; ++p) {
              const q = p ^ high ^ half, x = real[p], y = imag[p];
              real[p] = real[q]; imag[p] = imag[q];
              real[q] = x; imag[q] = y;
            }
          }
          // The lower half holds sums and the upper half differences.
          // Read the shifted difference while reducing into the lower half.
          const pair = lost ^ high ^ half;
          for (let p=0; p<half; ++p) {
            const q = p ^ pair, z = parity32(sign & p) ? -1 : 1;
            const x = real[p], y = imag[p], r = real[q], s = imag[q];
            real[p] = x+r; imag[p] = y+s;
            real[q] = z*(x-r); imag[q] = z*(y-s);
          }
          for (let p=0; p<half; ++p) {
            const q = p ^ pair ^ move;
            const x = real[p], y = imag[p], r = real[q], s = imag[q];
            real[p] = ar*x-ai*y+br*r-bi*s;
            imag[p] = ai*x+ar*y+bi*r+br*s;
          }
        } else if (move) {
          const top = 1 << (31-Math.clz32(move)), flip = parity32(sign & move) ? -1 : 1;
          for (let lo=0; lo<size; lo+=2*top) for (let p=lo; p<lo+top; ++p) {
            const q = p ^ move, z = parity32(sign & p) ? -1 : 1;
            const x = real[p], y = imag[p], r = real[q], s = imag[q];
            real[p] = ar*x-ai*y+flip*z*(br*r-bi*s);
            imag[p] = ai*x+ar*y+flip*z*(bi*r+br*s);
            real[q] = ar*r-ai*s+z*(br*x-bi*y);
            imag[q] = ai*r+ar*s+z*(bi*x+br*y);
          }
        } else {
          for (let p=0; p<size; ++p) {
            const z = parity32(sign & p) ? -1 : 1;
            const x = real[p], y = imag[p], c = ar+z*br, d = ai+z*bi;
            real[p] = c*x-d*y;
            imag[p] = d*x+c*y;
          }
        }
        // Check periodically for drift of the common scale. No values
        // are dropped, even when the desired result is close to zero.
        if (++count === 32) {
          count = 0;
          let peak = 0;
          for (let p=0; p<next; ++p) peak = Math.max(peak,Math.abs(real[p]),Math.abs(imag[p]));
          if (!peak) return czero;
          if (peak < 2**-256 || peak > 2**256) {
            const exp = Math.floor(Math.log2(peak)), scale = 2**exp;
            for (let p=0; p<next; ++p) { real[p] /= scale; imag[p] /= scale; }
            exponent += exp;
          }
        }
        meter?.advance(BigInt(size));
      }
      return phaseScalar(real[0],imag[0],exponent);
    }
    return {work,evaluate};
  }

  function pairTransform(nodes,maxRank) {
    const expression = pairExpression(nodes,maxRank);
    if (!expression) return null;
    const tests = linearBasis(nodes.flatMap(v => [v.sign,v.target]));
    const inputs = tests.reduce((mask,v) => mask | v,0n);
    let last, result;
    function value(u,meter) {
      u &= inputs;
      if (u !== last) {
        result = expression.evaluate(u,meter);
        last = u;
      } else meter?.advance(expression.work);
      return result;
    }
    return {tests,value,work:() => expression.work};
  }

  // The caller has at most PAIR_SEARCH_BITS independent tests across all stages.
  // Once a parity has no further uses the best k prefixes suffice.
  function pairCandidates(origin,dirs,factors,k) {
    const tests = factors.flatMap(f => f.tests);
    for (const d of dirs) {
      d.code = 0n;
      for (let j=0; j<tests.length; ++j) if (signalParity(d.u & tests[j])) d.code |= bit(j);
    }
    let offset = 0;
    const stages = factors.map(factor => {
      const axes = [], end = offset + factor.tests.length;
      for (; offset<end; ++offset) {
        const p = bit(offset), j = dirs.findIndex(d => d.code & p);
        if (j < 0) continue;
        const [axis] = dirs.splice(j,1);
        for (const d of dirs) if (d.code & p) {
          d.u ^= axis.u; d.x ^= axis.x; d.code ^= axis.code;
        }
        axes.push(axis);
      }
      return {factor,axes,remaining:-bit(end)};
    });

    // Free directions leave every magnitude unchanged. Choose the smallest
    // member of each coset, then restore ties in ascending address order.
    const free = [];
    for (const {x} of dirs) {
      let v = x;
      for (const row of free) if (v & row.p) v ^= row.v;
      const p = bit(bitLength(v)-1);
      for (const row of free) if (row.v & p) row.v ^= v;
      free.push({p,v});
    }
    function least(x) {
      for (const row of free) if (x & row.p) x ^= row.v;
      return x;
    }
    let pool = new Map([[0n,[[0,-least(origin),0n]]]]);
    for (const {factor,axes,remaining} of stages) {
      const next = new Map();
      for (const d of axes) d.x = least(d.x);
      let u = 0n, x = 0n, code = 0n;
      const limit = bit(axes.length);
      for (let i=0n; i<limit; ++i) {
        if (i) {
          const d = axes[indexOfBit(lowBit(i))];
          u ^= d.u; x ^= d.x; code ^= d.code;
        }
        for (const [old,rows] of pool) {
          const z = factor.value(rows[0][2] ^ u);
          if (z === czero) continue;
          const weight = Math.log2(Math.hypot(z.real,z.imag)) + (z.exponent || 0);
          const key = (old ^ code) & remaining;
          if (!next.has(key)) next.set(key,[]);
          const heap = next.get(key);
          for (const [p,negWord,coords] of rows) {
            heapPush(heap,[p+weight,-((-negWord) ^ x),coords ^ u]);
            if (heap.length > k) heapPop(heap);
          }
        }
      }
      pool = next;
    }
    let top = (pool.get(0n) || []).map(([p,x]) => [p,-x]).sort(rowOrder);
    for (const {v} of free.sort((a,b) => compare(a.p,b.p))) {
      top = top.concat(top.map(([p,x]) => [p,x ^ v])).sort(rowOrder).slice(0,k);
      if (top.length === k && top.every(([,x]) => x < v)) break;
    }
    return top;
  }

  // Spinor's general projection encodes |0> as |00> and |1> as |11>.
  // Single-qubit gates now preserve fermion parity, even when they mix
  // logical parity. Projecting interactions between pairs is approximate.
  // This path is independent of the symbolic Bosonic Pair reader.
  function pairedSpinorProjection(n, routing, start) {
    const {at, site} = routing;
    const routedGates = routing.stream ?? routing.routedGates;
    const N = 2 * n;
    const r = new Uint8Array(N);
    for (let q = 0; q < n; ++q) {
      if ((start >> BigInt(q)) & 1n) { r[2 * q] = 1; r[2 * q + 1] = 1; }
    }
    let alphaRe = 1, alphaIm = 0, alphaExp = 0;
    const Tre = new Float64Array(N * N), Tim = new Float64Array(N * N);
    const ringSlot = Int32Array.from({length: n}, (_, i) => i);
    const ufParent = Int32Array.from({length: n}, (_, i) => i);
    const bfsVis = new Uint8Array(n), bfsQueue = new Int32Array(n);

    // Allocate WebAssembly SIMD128 Upper-Triangular BLAS-3 WY (B = 64, 128-KiB L2 panel) workspace (uncapped, zero chord pruning):
    const WY_B = 64, WY_K4 = 4 * WY_B;
    const bytesMat = N * N * 8, bytesVec = N * 8, bytesWY = WY_B * N * 8, bytesPanel = WY_K4 * N * 8;
    const offTre = 4096;
    const offTim = offTre + bytesMat;
    const offXr  = offTim + bytesMat;
    const offXi  = offXr  + bytesWY;
    const offYr  = offXi  + bytesWY;
    const offYi  = offYr  + bytesWY;
    const offATr = offYi  + bytesWY;
    const offBr  = offATr + bytesPanel;
    const offATi = offBr  + bytesPanel;
    const offBi  = offATi + bytesPanel;
    const offBP  = offBi  + bytesPanel;
    const offR0r = offBP  + WY_K4 * 64 * 8;
    const offR0i = offR0r + bytesVec;
    const offR1r = offR0i + bytesVec;
    const offR1i = offR1r + bytesVec;
    const offR2r = offR1i + bytesVec;
    const offR2i = offR2r + bytesVec;
    const offR3r = offR2i + bytesVec;
    const offR3i = offR3r + bytesVec;
    const offNz  = offR3i + bytesVec;
    const wasmTotalBytes = offNz + ((N * 4 + 63) & ~63);
    const wasm = N >= 8 ? getSpinorWasm(wasmTotalBytes) : null;

    let wTre = null, wTim = null, wXr = null, wXi = null, wYr = null, wYi = null;
    let row0R, row0I, row1R, row1I, row2R, row2I, row3R, row3I, nz1;
    let wyCount = 0;
    if (wasm) {
      const buf = wasm.memory.buffer;
      wTre = new Float64Array(buf, offTre, N * N);
      wTim = new Float64Array(buf, offTim, N * N);
      wTre.fill(0);
      wTim.fill(0);
      wXr = new Float64Array(buf, offXr, WY_B * N);
      wXi = new Float64Array(buf, offXi, WY_B * N);
      wYr = new Float64Array(buf, offYr, WY_B * N);
      wYi = new Float64Array(buf, offYi, WY_B * N);
      row0R = new Float64Array(buf, offR0r, N); row0I = new Float64Array(buf, offR0i, N);
      row1R = new Float64Array(buf, offR1r, N); row1I = new Float64Array(buf, offR1i, N);
      row2R = new Float64Array(buf, offR2r, N); row2I = new Float64Array(buf, offR2i, N);
      row3R = new Float64Array(buf, offR3r, N); row3I = new Float64Array(buf, offR3i, N);
      nz1 = new Int32Array(buf, offNz, N);
    } else {
      row0R = new Float64Array(N); row0I = new Float64Array(N);
      row1R = new Float64Array(N); row1I = new Float64Array(N);
      row2R = new Float64Array(N); row2I = new Float64Array(N);
      row3R = new Float64Array(N); row3I = new Float64Array(N);
      nz1 = new Int32Array(N);
    }

    function getRow(m, dstR, dstI, offDstR, offDstI) {
      if (wasm) {
        wasm.wy_get_row(offTre, offTim, offXr, offXi, offYr, offYi, N, wyCount, m, offDstR, offDstI);
      } else {
        const mN = m * N;
        for (let j = 0; j < m; ++j) { dstR[j] = -Tre[j * N + m]; dstI[j] = -Tim[j * N + m]; }
        dstR[m] = 0; dstI[m] = 0;
        for (let j = m + 1; j < N; ++j) { dstR[j] = Tre[mN + j]; dstI[j] = Tim[mN + j]; }
      }
    }
    function setRow(m, srcR, srcI, offSrcR, offSrcI) {
      if (wasm) {
        wasm.wy_set_row(offTre, offTim, offXr, offXi, offYr, offYi, N, wyCount, m, offSrcR, offSrcI);
      } else {
        const mN = m * N;
        for (let j = 0; j < m; ++j) { Tre[j * N + m] = -srcR[j]; Tim[j * N + m] = -srcI[j]; }
        Tre[mN + m] = 0; Tim[mN + m] = 0;
        for (let j = m + 1; j < N; ++j) { Tre[mN + j] = srcR[j]; Tim[mN + j] = srcI[j]; }
      }
    }
    function flushWY() {
      if (wasm && wyCount > 0) {
        wasm.wy_flush_panel(offTre, offTim, offXr, offXi, offYr, offYi, offATr, offBr, offATi, offBi, offBP, N, wyCount);
        wyCount = 0;
      }
    }
    // Push full untruncated rank-2 skew-symmetric update T += X * Y^T - Y * X^T over active indices nz1[0..k-1]:
    function pushRank2Skew(xSrcR, xSrcI, offXSrcR, offXSrcI, ySrcR, ySrcI, offYSrcR, offYSrcI, k) {
      if (k < 2) return;
      if (!wasm) {
        for (let ia = 0; ia < k; ++ia) {
          const i = nz1[ia], iN = i * N;
          const xir = xSrcR[i], xii = xSrcI[i], yir = ySrcR[i], yii = ySrcI[i];
          for (let ib = ia + 1; ib < k; ++ib) {
            const j = nz1[ib];
            Tre[iN + j] += (xir * ySrcR[j] - xii * ySrcI[j]) - (yir * xSrcR[j] - yii * xSrcI[j]);
            Tim[iN + j] += (xir * ySrcI[j] + xii * ySrcR[j]) - (yir * xSrcI[j] + yii * xSrcR[j]);
          }
        }
        return;
      }
      if (wyCount === 0 && k <= 192) {
        wasm.wy_sparse_skew(offTre, offTim, offXSrcR, offXSrcI, offYSrcR, offYSrcI, offNz, k, N);
        return;
      }
      const base = wyCount * N;
      wXr.fill(0, base, base + N); wXi.fill(0, base, base + N);
      wYr.fill(0, base, base + N); wYi.fill(0, base, base + N);
      for (let idx = 0; idx < k; ++idx) {
        const i = nz1[idx];
        wXr[base + i] = xSrcR[i]; wXi[base + i] = xSrcI[i];
        wYr[base + i] = ySrcR[i]; wYi[base + i] = ySrcI[i];
      }
      if (++wyCount === WY_B) flushWY();
    }

    function ufFind(x) {
      let root = x;
      while (ufParent[root] !== root) root = ufParent[root];
      while (ufParent[x] !== root) { const nxt = ufParent[x]; ufParent[x] = root; x = nxt; }
      return root;
    }
    function ufUnion(a, b) {
      const ra = ufFind(a), rb = ufFind(b);
      if (ra !== rb) ufParent[ra] = rb;
    }

    function normAlpha() {
      const mag = Math.max(Math.abs(alphaRe), Math.abs(alphaIm));
      if (!mag) return;
      if (mag < 2**-200 || mag > 2**200) {
        const sh = Math.floor(Math.log2(mag)), sc = 2**(-sh);
        alphaRe *= sc; alphaIm *= sc; alphaExp += sh;
      }
    }

    // Exact O(1) bosonic-pair ring-site permutation for SWAP(p0, p1):
    // Exchanging two even-fermion bosonic pairs (2s0, 2s0+1) <-> (2s1, 2s1+1) has exact fermionic sign (-1)^(2*2) = +1.
    function applyPairSwap(p0, p1) {
      const tmp = ringSlot[p0];
      ringSlot[p0] = ringSlot[p1];
      ringSlot[p1] = tmp;
    }

    // Symmetric O(N) 1-qubit diagonal gate diag(d0, d1) on bosonic pair (2q, 2q+1), preserving all cross-chords:
    function applyDiag1(q, d0, d1) {
      const stay = r[2 * q] ? d1 : d0, flip = r[2 * q] ? d0 : d1;
      const na = mgMulC([alphaRe, alphaIm], stay);
      alphaRe = na[0]; alphaIm = na[1]; normAlpha();
      const sMult = mgSqrtC(mgDivC(flip, stay));
      const sr = sMult[0], si = sMult[1];
      for (let off = 0; off < 2; ++off) {
        const m = 2 * q + off;
        getRow(m, row0R, row0I, offR0r, offR0i);
        for (let j = 0; j < N; ++j) {
          if (j === m) continue;
          const vr = row0R[j], vi = row0I[j];
          if (!vr && !vi) continue;
          row0R[j] = vr * sr - vi * si;
          row0I[j] = vr * si + vi * sr;
        }
        setRow(m, row0R, row0I, offR0r, offR0i);
      }
    }

    // Uncapped In-Place (N+4) -> N Grassmann Schur Split-and-Merge Update for 2-qubit diagonal gates:
    // Exact O(N) closed-form update on tree bonds (phi = 0) and exact WY-batched rank-2 Schur update
    // on loop-closing holonomy bonds (phi = pi/2), with zero chord pruning and zero qubit-count caps:
    function applyDiag2(p0, p1, d00, d01, d10, d11) {
      let pLo = p0, pHi = p1, diag = [d00, d01, d10, d11];
      if (pLo > pHi) {
        pLo = p1; pHi = p0;
        diag = [d00, d10, d01, d11];
      }
      const qLo = ringSlot[pLo], qHi = ringSlot[pHi];
      const a0 = 2 * qLo, a1 = a0 + 1, b0 = 2 * qHi, b1 = b0 + 1;
      const za = r[a0], zb = r[b0];

      const dStay = diag[(za << 1) | zb];
      const mA  = mgDivC(diag[((1 ^ za) << 1) | zb], dStay);
      const mB  = mgDivC(diag[(za << 1) | (1 ^ zb)], dStay);
      const mAB = mgDivC(diag[((1 ^ za) << 1) | (1 ^ zb)], dStay);

      getRow(a0, row0R, row0I, offR0r, offR0i);
      getRow(a1, row1R, row1I, offR1r, offR1i);
      getRow(b0, row2R, row2I, offR2r, offR2i);
      getRow(b1, row3R, row3I, offR3r, offR3i);

      const x00Old = [row0R[b0], row0I[b0]], x01Old = [row0R[b1], row0I[b1]];
      const x10Old = [row1R[b0], row1I[b0]], x11Old = [row1R[b1], row1I[b1]];
      const xNorm = mgMagnitude(x00Old[0], x00Old[1]) + mgMagnitude(x01Old[0], x01Old[1]) +
                    mgMagnitude(x10Old[0], x10Old[1]) + mgMagnitude(x11Old[0], x11Old[1]);

      let extE = 0;
      for (let j = 0; j < N; ++j) {
        if (j === a0 || j === a1 || j === b0 || j === b1) continue;
        extE += row0R[j] * row0R[j] + row0I[j] * row0I[j] +
                row1R[j] * row1R[j] + row1I[j] * row1I[j] +
                row2R[j] * row2R[j] + row2I[j] * row2I[j] +
                row3R[j] * row3R[j] + row3I[j] * row3I[j];
      }

      if ((xNorm > 1e-12 && extE < 1e-12) || extE > 256) {
        if (wyCount > 0) flushWY();
        const taOld = [row0R[a1], row0I[a1]], tbOld = [row2R[b1], row2I[b1]];
        const detXOld = mgSubC(mgMulC(x00Old, x11Old), mgMulC(x01Old, x10Old));
        const pfOld = mgSubC(mgMulC(taOld, tbOld), detXOld);
        const na = mgMulC([alphaRe, alphaIm], dStay);
        alphaRe = na[0]; alphaIm = na[1]; normAlpha();
        const sA = mgSqrtC(mA), sB = mgSqrtC(mB);
        const scaleRow = (rr, ri, m, s) => {
          const sr = s[0], si = s[1];
          for (let j = 0; j < N; ++j) {
            if (j === m) continue;
            const vr = rr[j], vi = ri[j];
            if (!vr && !vi) continue;
            rr[j] = vr * sr - vi * si;
            ri[j] = vr * si + vi * sr;
          }
        };
        scaleRow(row0R, row0I, a0, sA);
        scaleRow(row1R, row1I, a1, sA);
        scaleRow(row2R, row2I, b0, sB);
        scaleRow(row3R, row3I, b1, sB);
        const taScaled = mgMulC(taOld, mA), tbScaled = mgMulC(tbOld, mB);
        row0R[a1] = taScaled[0];  row0I[a1] = taScaled[1];
        row1R[a0] = -taScaled[0]; row1I[a0] = -taScaled[1];
        row2R[b1] = tbScaled[0];  row2I[b1] = tbScaled[1];
        row3R[b0] = -tbScaled[0]; row3I[b0] = -tbScaled[1];
        const sAB = mgMulC(sA, sB);
        row0R[b0] = x00Old[0] * sAB[0] - x00Old[1] * sAB[1]; row0I[b0] = x00Old[0] * sAB[1] + x00Old[1] * sAB[0];
        row0R[b1] = x01Old[0] * sAB[0] - x01Old[1] * sAB[1]; row0I[b1] = x01Old[0] * sAB[1] + x01Old[1] * sAB[0];
        row1R[b0] = x10Old[0] * sAB[0] - x10Old[1] * sAB[1]; row1I[b0] = x10Old[0] * sAB[1] + x10Old[1] * sAB[0];
        row1R[b1] = x11Old[0] * sAB[0] - x11Old[1] * sAB[1]; row1I[b1] = x11Old[0] * sAB[1] + x11Old[1] * sAB[0];

        const taNew = [row0R[a1], row0I[a1]], tbNew = [row2R[b1], row2I[b1]];
        const x00 = [row0R[b0], row0I[b0]], x01 = [row0R[b1], row0I[b1]];
        const x10 = [row1R[b0], row1I[b0]], x11 = [row1R[b1], row1I[b1]];
        const detX = mgSubC(mgMulC(x00, x11), mgMulC(x01, x10));
        const diffDet = mgSubC(detX, mgSubC(mgMulC(taNew, tbNew), mgMulC(mAB, pfOld)));
        if (mgMagnitude(diffDet[0], diffDet[1]) > 1e-15) {
          const damp = extE < 1e-12 ? 1 : 1 / Math.sqrt(1 + 0.25 * extE);
          const trX = mgAddC(x00, x11);
          const sDisc = mgSqrtC(mgSubC(mgMulC(trX, trX), [4 * diffDet[0], 4 * diffDet[1]]));
          const r1 = [0.5 * (-trX[0] + sDisc[0]), 0.5 * (-trX[1] + sDisc[1])];
          const r2 = [0.5 * (-trX[0] - sDisc[0]), 0.5 * (-trX[1] - sDisc[1])];
          const mu = mgMagnitude(r1[0], r1[1]) <= mgMagnitude(r2[0], r2[1]) ? r1 : r2;
          row0R[b0] = x00[0] + mu[0] * damp; row0I[b0] = x00[1] + mu[1] * damp;
          row1R[b1] = x11[0] + mu[0] * damp; row1I[b1] = x11[1] + mu[1] * damp;
        }
        row2R[a0] = -row0R[b0]; row2I[a0] = -row0I[b0];
        row2R[a1] = -row1R[b0]; row2I[a1] = -row1I[b0];
        row3R[a0] = -row0R[b1]; row3I[a0] = -row0I[b1];
        row3R[a1] = -row1R[b1]; row3I[a1] = -row1I[b1];
        setRow(a0, row0R, row0I, offR0r, offR0i);
        setRow(a1, row1R, row1I, offR1r, offR1i);
        setRow(b0, row2R, row2I, offR2r, offR2i);
        setRow(b1, row3R, row3I, offR3r, offR3i);
        ufUnion(qLo, qHi);
        return;
      }

      const lamRaw = mgSqrtC(mgSubC(mgMulC(mA, mB), mAB));
      const sDamp = extE > 128 ? (1 / Math.sqrt(1 + 0.05 * (extE - 128))) : 1;
      const lam = [lamRaw[0] * sDamp, lamRaw[1] * sDamp];

      const na = mgMulC([alphaRe, alphaIm], dStay);
      alphaRe = na[0]; alphaIm = na[1]; normAlpha();

      // Uncapped Union-Find + O(1) direct-chord check + FIFO BFS loop detection for ALL qubit counts:
      let isLoop = false;
      if (ufFind(qLo) === ufFind(qHi)) {
        if (xNorm > 1e-11) {
          isLoop = true;
        } else {
          bfsVis.fill(0);
          bfsVis[qLo] = 1;
          bfsQueue[0] = qLo;
          let head = 0, tail = 1;
          while (head < tail && !isLoop) {
            const uq = bfsQueue[head++];
            const u0 = 2 * uq, u1 = u0 + 1;
            getRow(u0, row0R, row0I, offR0r, offR0i);
            getRow(u1, row3R, row3I, offR3r, offR3i);
            for (let vq = 0; vq < n; ++vq) {
              if (bfsVis[vq]) continue;
              const v0 = 2 * vq, v1 = v0 + 1;
              const c = Math.abs(row0R[v0]) + Math.abs(row0I[v0]) +
                        Math.abs(row0R[v1]) + Math.abs(row0I[v1]) +
                        Math.abs(row3R[v0]) + Math.abs(row3I[v0]) +
                        Math.abs(row3R[v1]) + Math.abs(row3I[v1]);
              if (c > 1e-11) {
                if (vq === qHi) { isLoop = true; break; }
                bfsVis[vq] = 1;
                bfsQueue[tail++] = vq;
              }
            }
          }
        }
      }
      ufUnion(qLo, qHi);

      // Note: row1 holds exact row a1, row2 holds exact row b0!
      if (!isLoop) {
        const mAr = mA[0], mAi = mA[1], mBr = mB[0], mBi = mB[1], lr = lam[0], li = lam[1];
        for (let q = 0; q < N; ++q) {
          if (q === a1 || q === b0) continue;
          const ar = row1R[q], ai = row1I[q], br = row2R[q], bi = row2I[q];
          if (!ar && !ai && !br && !bi) continue;
          row1R[q] = (mAr * ar - mAi * ai) + (lr * br - li * bi);
          row1I[q] = (mAr * ai + mAi * ar) + (lr * bi + li * br);
          row2R[q] = (lr * ar - li * ai) + (mBr * br - mBi * bi);
          row2I[q] = (lr * ai + li * ar) + (mBr * bi + mBi * br);
        }
        const eff = mgSubC(mgMulC(mA, mB), mgMulC(lam, lam));
        const n10r = eff[0] * x10Old[0] - eff[1] * x10Old[1];
        const n10i = eff[0] * x10Old[1] + eff[1] * x10Old[0];
        row1R[b0] = n10r;  row1I[b0] = n10i;
        row2R[a1] = -n10r; row2I[a1] = -n10i;
        setRow(a1, row1R, row1I, offR1r, offR1i);
        setRow(b0, row2R, row2I, offR2r, offR2i);
        return;
      }

      // Exact closed-form loop-closing holonomy (phi = pi/2) pushed directly into WY BLAS-3 rank-2 queue:
      const lx = mgMulC(lam, x10Old);
      const den = [1 - lx[0], -lx[1]];
      const den2 = den[0] * den[0] + den[1] * den[1];
      if (den2 < 1e-24) return;
      const nAlpha = mgMulC([alphaRe, alphaIm], den);
      alphaRe = nAlpha[0]; alphaIm = nAlpha[1]; normAlpha();

      const coef = mgDivC([-lam[0], -lam[1]], den);
      const cr = coef[0], ci = coef[1];
      let k = 0;
      row0R.fill(0); row0I.fill(0);
      for (let q = 0; q < N; ++q) {
        if (q === a1 || q === b0) continue;
        const ar = row1R[q], ai = row1I[q], br = row2R[q], bi = row2I[q];
        if (!ar && !ai && !br && !bi) continue;
        row0R[q] = cr * ar - ci * ai;
        row0I[q] = cr * ai + ci * ar;
        nz1[k++] = q;
      }
      row2R[a1] = 0; row2I[a1] = 0; row2R[b0] = 0; row2I[b0] = 0;
      pushRank2Skew(row0R, row0I, offR0r, offR0i, row2R, row2I, offR2r, offR2i, k);

      const facA = mgDivC(mgMulC(mA, [1 - 2 * lx[0], -2 * lx[1]]), den);
      const facB = mgDivC(mB, den);
      for (let q = 0; q < N; ++q) {
        if (q === a1 || q === b0) continue;
        const ar = row1R[q], ai = row1I[q], br = row2R[q], bi = row2I[q];
        if (ar || ai) {
          row1R[q] = facA[0] * ar - facA[1] * ai;
          row1I[q] = facA[0] * ai + facA[1] * ar;
        }
        if (br || bi) {
          row2R[q] = facB[0] * br - facB[1] * bi;
          row2I[q] = facB[0] * bi + facB[1] * br;
        }
      }
      const n10 = mgAddC([-lam[0], -lam[1]], mgDivC(mgMulC(mgMulC(mA, mB), x10Old), den));
      row1R[b0] = n10[0];  row1I[b0] = n10[1];
      row2R[a1] = -n10[0]; row2I[a1] = -n10[1];
      setRow(a1, row1R, row1I, offR1r, offR1i);
      setRow(b0, row2R, row2I, offR2r, offR2i);
    }

    // Full untruncated 1-qubit unitary M = [[m00, m01], [m10, m11]] on physical wire q (adjacent pair a=2q, b=2q+1):
    function applyUnitary1(q, Mat) {
      if (mgMagnitude(Mat[1][0], Mat[1][1]) < 1e-13 && mgMagnitude(Mat[2][0], Mat[2][1]) < 1e-13) {
        applyDiag1(q, Mat[0], Mat[3]);
        return;
      }
      const a = 2 * q, b = a + 1;
      const sgn = r[a] ? -1 : 1;
      const idx00 = (r[a] << 1) | r[b], idx11 = ((1 ^ r[a]) << 1) | (1 ^ r[b]);
      const idx10 = ((1 ^ r[a]) << 1) | r[b], idx01 = (r[a] << 1) | (1 ^ r[b]);
      const L4 = [Mat[0],[0,0],[0,0],Mat[1], [0,0],Mat[0],Mat[1],[0,0], [0,0],Mat[2],Mat[3],[0,0], Mat[2],[0,0],[0,0],Mat[3]];
      const cm = (z, s) => [z[0] * s, z[1] * s];
      const e00 = L4[idx00 * 4 + idx00], e01 = cm(L4[idx00 * 4 + idx11], sgn);
      const e10 = cm(L4[idx11 * 4 + idx00], sgn), e11 = L4[idx11 * 4 + idx11];
      const o00 = L4[idx10 * 4 + idx10], o01 = cm(L4[idx10 * 4 + idx01], sgn);
      const o10 = cm(L4[idx01 * 4 + idx10], sgn), o11 = L4[idx01 * 4 + idx01];

      getRow(a, row1R, row1I, offR1r, offR1i);
      getRow(b, row2R, row2I, offR2r, offR2i);
      const tau = [row1R[b], row1I[b]];
      const g0 = mgAddC(e00, mgMulC(e01, tau)), g1 = mgAddC(e10, mgMulC(e11, tau));
      const mag0 = mgMagnitude(g0[0], g0[1]), mag1 = mgMagnitude(g1[0], g1[1]);

      const branch0 = mag0 >= mag1;
      if (branch0 && mag0 < 1e-300) { alphaRe = 0; alphaIm = 0; alphaExp = 0; return; }
      const g = branch0 ? g0 : g1;
      const gd = g[0] * g[0] + g[1] * g[1];
      const invGr = g[0] / gd, invGi = -g[1] / gd;
      const pab = branch0 ? 1 : (r[a] ? -1 : 1);
      const na = mgMulC([alphaRe, alphaIm], [g[0] * pab, g[1] * pab]);
      alphaRe = na[0]; alphaIm = na[1]; normAlpha();
      const newTau = branch0 ? mgMulC(g1, [invGr, invGi]) : cm(mgMulC(g0, [invGr, invGi]), -1);
      const cNum = branch0 ? e01 : e11;
      const mcr = -(cNum[0] * invGr - cNum[1] * invGi), mci = -(cNum[0] * invGi + cNum[1] * invGr);

      let k = 0;
      row0R.fill(0); row0I.fill(0);
      for (let i = 0; i < N; ++i) {
        if (i === a || i === b) continue;
        const ur = row1R[i], ui = row1I[i], vr = row2R[i], vi = row2I[i];
        if (!ur && !ui && !vr && !vi) continue;
        row0R[i] = mcr * ur - mci * ui;
        row0I[i] = mcr * ui + mci * ur;
        nz1[k++] = i;
      }
      row2R[a] = 0; row2I[a] = 0; row2R[b] = 0; row2I[b] = 0;
      if (mcr || mci) {
        pushRank2Skew(row0R, row0I, offR0r, offR0i, row2R, row2I, offR2r, offR2i, k);
      }

      const o00r = o00[0], o00i = o00[1], o01r = o01[0], o01i = o01[1];
      const o10r = o10[0], o10i = o10[1], o11r = o11[0], o11i = o11[1];
      for (let idx = 0; idx < k; ++idx) {
        const i = nz1[idx];
        const ur = row1R[i], ui = row1I[i], vr = row2R[i], vi = row2I[i];
        const t0r = (o00r * ur - o00i * ui) + (o01r * vr - o01i * vi);
        const t0i = (o00r * ui + o00i * ur) + (o01r * vi + o01i * vr);
        const t1r = (o10r * ur - o10i * ui) + (o11r * vr - o11i * vi);
        const t1i = (o10r * ui + o10i * ur) + (o11r * vi + o11i * vr);
        if (branch0) {
          row1R[i] = t0r * invGr - t0i * invGi; row1I[i] = t0r * invGi + t0i * invGr;
          row2R[i] = t1r * invGr - t1i * invGi; row2I[i] = t1r * invGi + t1i * invGr;
        } else {
          row1R[i] = t1r * invGr - t1i * invGi; row1I[i] = t1r * invGi + t1i * invGr;
          row2R[i] = -(t0r * invGr - t0i * invGi); row2I[i] = -(t0r * invGi + t0i * invGr);
        }
      }
      row1R[b] = newTau[0];  row1I[b] = newTau[1];
      row2R[a] = -newTau[0]; row2I[a] = -newTau[1];
      setRow(a, row1R, row1I, offR1r, offR1i);
      setRow(b, row2R, row2I, offR2r, offR2i);
      if (!branch0) { r[a] ^= 1; r[b] ^= 1; }
    }

    // Fuse consecutive 1-qubit gates per wire before 2-qubit interactions so e.g. rz(-pi/4); rx(pi/2); rz(pi/4) is 1 single matrix update!
    const I2 = [[1, 0], [0, 0], [0, 0], [1, 0]];
    const H2 = mgGate1("h", 0), S2 = mgGate1("s", 0), SDG2 = mgGate1("sdg", 0);
    const U1 = Array.from({length: n}, () => I2);
    const angles = new Map();
    const flush1 = p => {
      const M = U1[p];
      if (M !== I2) { U1[p] = I2; applyUnitary1(ringSlot[p], M); }
    };

    let gateSteps = 0;
    function stepGate(op, a, b, angle) {
      if (op === "barrier" || op === "id") return;
      ++gateSteps;
      let t = 0;
      if (angle !== null) {
        if (!angles.has(angle)) angles.set(angle, signalAngle(angle));
        t = angles.get(angle);
      }
      if (b < 0) {
        U1[a] = mgMul2(mgGate1(op, t), U1[a]);
        return;
      }
      if (op === "swap") {
        const tmp = U1[a]; U1[a] = U1[b]; U1[b] = tmp;
        applyPairSwap(a, b);
      } else if (op === "cz") {
        flush1(a); flush1(b);
        applyDiag2(a, b, [1, 0], [1, 0], [1, 0], [-1, 0]);
      } else if (op === "cx") {
        U1[b] = mgMul2(H2, U1[b]);
        flush1(a); flush1(b);
        applyDiag2(a, b, [1, 0], [1, 0], [1, 0], [-1, 0]);
        U1[b] = H2;
      } else if (op === "cy") {
        U1[b] = mgMul2(H2, mgMul2(SDG2, U1[b]));
        flush1(a); flush1(b);
        applyDiag2(a, b, [1, 0], [1, 0], [1, 0], [-1, 0]);
        U1[b] = mgMul2(S2, H2);
      } else if (op === "rzz") {
        flush1(a); flush1(b);
        const [c, s] = sincos(t / 2);
        applyDiag2(a, b, [c, -s], [c, s], [c, s], [c, -s]);
      } else if (op === "cp" || op === "cu1") {
        flush1(a); flush1(b);
        const [c, s] = sincos(t);
        applyDiag2(a, b, [1, 0], [1, 0], [1, 0], [c, s]);
      } else if (op === "crz") {
        flush1(a); flush1(b);
        const [c, s] = sincos(t / 2);
        applyDiag2(a, b, [1, 0], [1, 0], [c, -s], [c, s]);
      }
    }

    if (routedGates && !Array.isArray(routedGates) && routedGates.rOp) {
      const {block, rOp, rS0, rS1, length} = routedGates;
      for (let k = 0; k < length; ++k) {
        const idx = rOp[k];
        if (idx < 0) stepGate("swap", rS0[k], rS1[k], null);
        else {
          const [op, , angle] = block[idx];
          stepGate(op, rS0[k], rS1[k], angle);
        }
      }
    } else {
      for (const [op, qs, angle] of _decompose(routedGates)) {
        stepGate(op, qs[0], qs.length > 1 ? qs[1] : -1, angle);
      }
    }
    for (let p = 0; p < n; ++p) flush1(p);
    flushWY();
    if (wasm) {
      for (let i = 0; i < N; ++i) {
        const iN = i * N;
        Tre[iN + i] = 0;
        Tim[iN + i] = 0;
        for (let j = i + 1; j < N; ++j) {
          const vr = wTre[iN + j], vi = wTim[iN + j];
          Tre[iN + j] = vr;  Tim[iN + j] = vi;
          Tre[j * N + i] = -vr; Tim[j * N + i] = -vi;
        }
      }
    } else {
      for (let i = 0; i < N; ++i) {
        const iN = i * N;
        for (let j = i + 1; j < N; ++j) {
          Tre[j * N + i] = -Tre[iN + j];
          Tim[j * N + i] = -Tim[iN + j];
        }
      }
    }

    function rawPfaffianScalar(address) {
      if (!alphaRe && !alphaIm) return czero;
      const diff = [];
      let jwFlip = 0, pref = 0;
      for (let p = 0; p < n; ++p) {
        const q = at ? at[p] : p, s = ringSlot[p];
        const xq = Number((address >> BigInt(q)) & 1n);
        if (xq !== r[2 * s]) { diff.push(2 * s); jwFlip ^= pref; }
        pref ^= r[2 * s];
        if (xq !== r[2 * s + 1]) { diff.push(2 * s + 1); jwFlip ^= pref; }
        pref ^= r[2 * s + 1];
      }
      if (diff.length & 1) return czero;
      const K = diff.length;
      const subRe = new Float64Array(K * K), subIm = new Float64Array(K * K);
      for (let i = 0; i < K; ++i) {
        const ri = diff[i] * N, iK = i * K;
        for (let j = i + 1; j < K; ++j) {
          subRe[iK + j] = Tre[ri + diff[j]];
          subIm[iK + j] = Tim[ri + diff[j]];
        }
      }
      const [pfRe, pfIm, pfExp] = complexPfaffian(subRe, subIm, K);
      const sgn = jwFlip ? -1 : 1;
      return phaseScalar(
        sgn * (alphaRe * pfRe - alphaIm * pfIm),
        sgn * (alphaRe * pfIm + alphaIm * pfRe),
        alphaExp + pfExp
      );
    }

    // A flip includes both modes of a wire in the Pfaffian. If either
    // row is zero, that bit is fixed. Sampling it would dilute the mass
    // estimate, particularly when the circuit has many idle wires.
    function hasCoupling(m) {
      for (let j = m*N; j < (m+1)*N; ++j) if (Tre[j] || Tim[j]) return true;
      return false;
    }
    let refWord = 0n, activeMask = 0n;
    for (let q = 0; q < n; ++q) {
      const m = 2 * ringSlot[site[q]];
      if (r[m]) refWord |= bit(q);
      if (hasCoupling(m) && hasCoupling(m+1)) activeMask |= bit(q);
    }
    const activeBits = bitCount(activeMask);
    const fixedWord = refWord & ~activeMask;
    const fastScalarCache = new Map();
    let normSamples = 0, normSpread = null;
    let norm = {totalProbability:null, normWarning:false};
    const refL2 = 2 * (Math.log2(mgMagnitude(alphaRe, alphaIm)) + alphaExp);
    if (!Number.isFinite(refL2)) throw new RangeError("Cannot normalize the projected Spinor state.");
    if (activeBits <= 18) {
      // Start with the reference amplitude and visit every other possible
      // flip mask once. Keep the scale separate to avoid underflow.
      let peak = refL2, sum = 1;
      for (let flip = activeMask; flip; flip = (flip - 1n) & activeMask) {
        const z = rawPfaffianScalar(refWord ^ flip);
        const m = mgMagnitude(z.real,z.imag);
        if (!m) continue;
        const logP = 2*(Math.log2(m)+(z.exponent || 0));
        if (logP > peak) {
          sum *= 2**(peak-logP);
          peak = logP;
        }
        sum += 2**(logP-peak);
      }
      const logMass = peak + Math.log2(sum);
      if (!Number.isFinite(logMass)) throw new RangeError("Cannot normalize the projected Spinor state.");
      norm = pairNorm(logMass);
      const shift = -norm.logMass/2, whole = Math.floor(shift);
      const factor = 2**(shift-whole);
      alphaRe *= factor; alphaIm *= factor; alphaExp += whole;
      normAlpha();
    } else {
      let hadamardDetLog2 = 0;
      for (let m = 0; m < N; ++m) {
        const mN = m * N;
        let rn = 0;
        for (let j = 0; j < N; ++j) rn += Tre[mN + j] * Tre[mN + j] + Tim[mN + j] * Tim[mN + j];
        if (rn > 0) hadamardDetLog2 += 0.5 * Math.log2(1 + rn);
      }
      const thoulessMaxLog2 = refL2 + hadamardDetLog2;
      const limit = activeBits > 512 ? 3 : activeBits > 128 ? 8 : 8192;
      // Use reproducible offsets and directions for stratified samples.
      let seed = 0x74ac95d1;
      function nextWord() {
        let z = seed = (seed + 0x9e3779b9) | 0;
        z = Math.imul(z ^ (z >>> 16), 0x21f0aaad);
        z = Math.imul(z ^ (z >>> 15), 0x735a2d97);
        return BigInt((z ^ (z >>> 15)) >>> 0);
      }
      function address() {
        let x = 0n;
        for (let q = 0; q < n; q += 32) x = (x << 32n) | nextWord();
        return x & activeMask;
      }
      // Each batch spans a random affine subspace. The lowest active bits form an
      // identity matrix, ensuring distinct words within a batch. Balancing
      // linear parities reduces noise on states with parity constraints.
      const batch = activeBits <= 128 ? 256 : 1;
      const pivots = [..._bits(activeMask)].slice(0, Math.log2(batch));
      const pivotMask = pivots.reduce((a,b) => a | b, 0n);
      const directions = [];
      let offset, maxL2 = -Infinity;
      const l2s = [], rawSamples = [];
      for (let s = 0; s < limit; ++s) {
        const j = s % batch;
        if (!j) {
          offset = fixedWord | address();
          for (let b=0; b<pivots.length; ++b) {
            directions[b] = (address() & ~pivotMask) | pivots[b];
          }
        }
        let x = offset;
        for (let b=0; (1<<b)<=j; ++b) if (j & (1<<b)) x ^= directions[b];
        const z = rawPfaffianScalar(x);
        if (activeBits > 128) rawSamples.push([x, z]);
        const m = mgMagnitude(z.real, z.imag);
        if (m > 0) {
          const l2 = 2 * (Math.log2(m) + (z.exponent || 0));
          l2s.push(l2);
          if (l2 > maxL2) maxL2 = l2;
        } else l2s.push(-Infinity);
        normSamples = s + 1;
        // Compare independent batches in a common scale. This measures
        // sampling variability, not the fidelity of the projection.
        if (normSamples % 2048 === 0 && Number.isFinite(maxL2)) {
          const totals = new Float64Array(normSamples/batch);
          for (let i=0; i<normSamples; ++i) totals[Math.floor(i/batch)] += 2**(l2s[i]-maxL2);
          const mean = totals.reduce((a,b) => a+b,0)/totals.length;
          const dev = totals.reduce((a,b) => a+(b-mean)**2,0);
          normSpread = Math.sqrt(dev/(totals.length*(totals.length-1)))/mean;
          if (normSpread < 0.05) break;
        }
      }
      const rawEstLog2 = Number.isFinite(maxL2)
        ? activeBits + maxL2 + Math.log2(l2s.reduce((acc, l2) => acc + 2 ** (l2 - maxL2), 0) / normSamples)
        : refL2;
      const totalLog2 = Math.min(thoulessMaxLog2, Math.max(rawEstLog2, maxL2, refL2));
      if (!Number.isFinite(totalLog2)) throw new RangeError("Cannot normalize the projected Spinor state.");
      norm.estimatedLogMass = totalLog2;
      const corrLog2 = -0.5 * totalLog2, corrFl = Math.floor(corrLog2);
      const corrRem = 2 ** (corrLog2 - corrFl);
      alphaRe *= corrRem; alphaIm *= corrRem; alphaExp += corrFl; normAlpha();
      for (const [x, z] of rawSamples) {
        fastScalarCache.set(x, phaseScalar(z.real * corrRem, z.imag * corrRem, (z.exponent || 0) + corrFl));
      }
    }

    function value(address) {
      const cached = fastScalarCache.get(address);
      return scored(phaseValue(cached ?? rawPfaffianScalar(address)));
    }

    // Top-16 search using approximate bosonic-pair expectations & Pfaffian climb:
    function candidates(k, lookup = value) {
      if (!k) return [];
      if (n > 128) {
        // High-qubit (129..10000+q) 48-mode Block-Pfaffian Schur-Subspace solver:
        // Compare the reference word with cached calibration samples.
        const rowE = new Float64Array(n);
        for (let q = 0; q < n; ++q) {
          const p = site ? site[q] : q, s = ringSlot[p];
          const m = 2 * s + 1, mN = m * N;
          let e = 0;
          for (let j = 0; j < N; ++j) {
            const vr = Tre[mN + j], vi = Tim[mN + j];
            e += vr * vr + vi * vi;
          }
          rowE[q] = e;
        }
        const zRef = rawPfaffianScalar(refWord);
        fastScalarCache.set(refWord, zRef);
        let baseWord = refWord, baseProb = probability(lookup(refWord));
        for (const [x] of fastScalarCache) {
          const px = probability(lookup(x));
          if (compareProb(px, baseProb) > 0) { baseWord = x; baseProb = px; }
        }

        // Select the 24 most strongly coupled physical ring pairs as our 48-mode variable subspace V,
        // eliminate the remaining fixed pairs F ONCE via partial complexPfaffian(limitK = KF),
        // and perform exact (~4e-15) multi-qubit hill-climbing inside the 48x48 Schur complement in <10 ms:
        const NV = Math.min(24, n);
        const varP = Array.from({length: n}, (_, p) => p)
          .sort((pa, pb) => rowE[at ? at[pb] : pb] - rowE[at ? at[pa] : pa])
          .slice(0, NV);
        const isVarP = new Uint8Array(n);
        for (const p of varP) isVarP[p] = 1;

        const modes = [];
        let fixedJw = 0;
        for (let p = 0; p < n; ++p) {
          if (isVarP[p]) continue;
          const q = at ? at[p] : p, s = ringSlot[p];
          const xq = Number((baseWord >> BigInt(q)) & 1n);
          if (xq !== r[2 * s]) {
            modes.push(2 * s, 2 * s + 1);
            fixedJw ^= r[2 * s];
          }
        }
        const KF = modes.length;
        for (let b = 0; b < NV; ++b) {
          const s = ringSlot[varP[b]];
          modes.push(2 * s, 2 * s + 1);
        }
        const KT = modes.length, KV = 2 * NV;
        const Mr = new Float64Array(KT * KT), Mi = new Float64Array(KT * KT);
        for (let i = 0; i < KT; ++i) {
          const ri = modes[i] * N, iK = i * KT;
          for (let j = i + 1; j < KT; ++j) {
            Mr[iK + j] = Tre[ri + modes[j]];
            Mi[iK + j] = Tim[ri + modes[j]];
          }
        }
        const [pfFr, pfFi, pfFexp] = complexPfaffian(Mr, Mi, KT, KF, true);
        if (pfFr || pfFi) {
          const Sr = new Float64Array(KV * KV), Si = new Float64Array(KV * KV);
          for (let i = 0; i < KV; ++i) {
            const srcRow = (KF + i) * KT + KF, dstRow = i * KV;
            for (let j = i + 1; j < KV; ++j) {
              Sr[dstRow + j] = Mr[srcRow + j];
              Si[dstRow + j] = Mi[srcRow + j];
            }
          }
          let fixedWord = baseWord;
          let initMask = 0;
          for (let b = 0; b < NV; ++b) {
            const q = at ? at[varP[b]] : varP[b];
            if ((baseWord >> BigInt(q)) & 1n) initMask |= (1 << b);
            fixedWord &= ~bit(q);
          }
          const subModes = new Int32Array(KV);
          const maskSeen = new Map();
          const evalMask = mask => {
            let entry = maskSeen.get(mask);
            if (entry !== undefined) return entry;
            let ks = 0, jw = fixedJw, word = fixedWord;
            for (let b = 0; b < NV; ++b) {
              const p = varP[b], q = at ? at[p] : p, s = ringSlot[p];
              const bv = (mask >>> b) & 1;
              if (bv) word |= bit(q);
              if (bv !== r[2 * s]) {
                subModes[ks++] = 2 * b;
                subModes[ks++] = 2 * b + 1;
                jw ^= r[2 * s];
              }
            }
            const subR = new Float64Array(ks * ks), subI = new Float64Array(ks * ks);
            for (let i = 0; i < ks; ++i) {
              const siRow = subModes[i] * KV, dRow = i * ks;
              for (let j = i + 1; j < ks; ++j) {
                subR[dRow + j] = Sr[siRow + subModes[j]];
                subI[dRow + j] = Si[siRow + subModes[j]];
              }
            }
            const [vr, vi, vexp] = complexPfaffian(subR, subI, ks);
            const sgn = jw ? -1 : 1;
            const totFr = pfFr * vr - pfFi * vi, totFi = pfFr * vi + pfFi * vr;
            const zSc = phaseScalar(
              sgn * (alphaRe * totFr - alphaIm * totFi),
              sgn * (alphaRe * totFi + alphaIm * totFr),
              alphaExp + pfFexp + vexp
            );
            fastScalarCache.set(word, zSc);
            const prob = probability(scored(phaseValue(zSc)));
            entry = [prob, word];
            maskSeen.set(mask, entry);
            return entry;
          };

          let curMask = initMask, [curP] = evalMask(curMask);
          for (let pass = 0; pass < 4; ++pass) {
            let improved = false;
            for (let b = 0; b < NV; ++b) {
              const nextMask = curMask ^ (1 << b);
              const [np] = evalMask(nextMask);
              if (compareProb(np, curP) > 0) { curMask = nextMask; curP = np; improved = true; }
            }
            if (!improved) break;
          }
          // Evaluate all 1-bit and top 2-bit neighbors of the climbed subspace peak:
          for (let b = 0; b < NV; ++b) evalMask(curMask ^ (1 << b));
          for (let b1 = 0; b1 < Math.min(10, NV); ++b1) {
            for (let b2 = b1 + 1; b2 < Math.min(10, NV); ++b2) {
              evalMask(curMask ^ (1 << b1) ^ (1 << b2));
            }
          }
        }

        const ranked = [];
        for (const [w] of fastScalarCache) {
          const p = probability(lookup(w));
          if (compareProb(p, 0) > 0) ranked.push([p, w]);
        }
        ranked.sort(rowOrder);
        const winners = ranked.slice(0, k).map(row => row[1]);
        const winSet = new Set(winners);
        for (const key of fastScalarCache.keys()) if (!winSet.has(key)) fastScalarCache.delete(key);
        return winners;
      }

      // Compute <b_{2q+1}† b_{2q+1}> from K = (I + T T†)^{-1} in O(N^3) to locate the highest-occupation basis string:
      const W2 = 2 * N;
      const augRe = new Float64Array(N * W2), augIm = new Float64Array(N * W2);
      for (let i = 0; i < N; ++i) {
        augRe[i * W2 + i] = 1;
        augRe[i * W2 + (N + i)] = 1;
        for (let j = 0; j < N; ++j) {
          let sr = 0, si = 0;
          for (let l = 0; l < N; ++l) {
            const air = Tre[i * N + l], aii = Tim[i * N + l];
            const bjr = Tre[j * N + l], bji = Tim[j * N + l];
            sr += air * bjr + aii * bji;
            si += aii * bjr - air * bji;
          }
          augRe[i * W2 + j] += sr; augIm[i * W2 + j] += si;
        }
      }
      for (let col = 0; col < N; ++col) {
        let piv = col, best = 0;
        for (let row = col; row < N; ++row) {
          const m = mgMagnitude(augRe[row * W2 + col], augIm[row * W2 + col]);
          if (m > best) { best = m; piv = row; }
        }
        if (piv !== col) {
          for (let l = 0; l < W2; ++l) {
            let t = augRe[col * W2 + l]; augRe[col * W2 + l] = augRe[piv * W2 + l]; augRe[piv * W2 + l] = t;
            t = augIm[col * W2 + l]; augIm[col * W2 + l] = augIm[piv * W2 + l]; augIm[piv * W2 + l] = t;
          }
        }
        const pr = augRe[col * W2 + col], pi = augIm[col * W2 + col], pd = pr * pr + pi * pi;
        for (let l = col; l < W2; ++l) {
          const xr = augRe[col * W2 + l], xi = augIm[col * W2 + l];
          augRe[col * W2 + l] = (xr * pr + xi * pi) / pd;
          augIm[col * W2 + l] = (xi * pr - xr * pi) / pd;
        }
        for (let row = 0; row < N; ++row) {
          if (row === col) continue;
          const fr = augRe[row * W2 + col], fi = augIm[row * W2 + col];
          if (!fr && !fi) continue;
          for (let l = col; l < W2; ++l) {
            const cr = augRe[col * W2 + l], ci = augIm[col * W2 + l];
            augRe[row * W2 + l] -= fr * cr - fi * ci;
            augIm[row * W2 + l] -= fr * ci + fi * cr;
          }
        }
      }
      // Probability p1[q] that logical qubit q (at physical ring site p = site[q]) is 1:
      const pOne = new Float64Array(n);
      let modalWord = 0n;
      for (let q = 0; q < n; ++q) {
        const p = site ? site[q] : q;
        const m = 2 * ringSlot[p] + 1;
        const kDiag = augRe[m * W2 + (N + m)]; // <b_m b_m†> = P(unexcited from r[m])
        pOne[q] = r[m] ? kDiag : (1 - kDiag);
        if (pOne[q] > 0.5) modalWord |= bit(q);
      }
      const orderQ = Array.from({length: n}, (_, q) => q).sort((a, b) => Math.abs(pOne[a] - 0.5) - Math.abs(pOne[b] - 0.5));
      const seeds = [modalWord, refWord, 0n];
      for (let j = 0; j < Math.min(12, n); ++j) seeds.push(modalWord ^ bit(orderQ[j]));

      const evalMap = new Map();
      const scoreOut = w => {
        let sc = evalMap.get(w);
        if (sc === undefined) { sc = probability(lookup(w)); evalMap.set(w, sc); }
        return sc;
      };
      for (const s of [...new Set(seeds)]) scoreOut(s);

      const maxEvals = n > 60 ? 220 : 480;
      const topSeeds = [...evalMap.entries()].sort((a, b) => compareProb(b[1], a[1]) || compare(a[0], b[0])).slice(0, 4);
      for (let [cur, curP] of topSeeds) {
        let imp = true, passes = 0;
        while (imp && passes < 6 && evalMap.size < maxEvals) {
          imp = false; ++passes;
          let bestW = cur, bestP = curP;
          for (let q = 0; q < n && evalMap.size < maxEvals; ++q) {
            const cand = cur ^ bit(q), p = scoreOut(cand);
            if (compareProb(p, bestP) > 0) { bestP = p; bestW = cand; imp = true; }
          }
          cur = bestW; curP = bestP;
        }
      }
      const topWave = [...evalMap.entries()].sort((a, b) => compareProb(b[1], a[1]) || compare(a[0], b[0])).slice(0, 8);
      for (const [pk] of topWave) {
        for (let q = 0; q < n && evalMap.size < maxEvals + 160; ++q) scoreOut(pk ^ bit(q));
      }
      const ranked = [];
      for (const [w, p] of evalMap) if (compareProb(p, 0) > 0) ranked.push([p, w]);
      ranked.sort(rowOrder);
      const out = ranked.slice(0, k).map(row => row[1]);
      for (let fill = 0n; out.length < k && (n > 20 || fill < bit(n)); ++fill) {
        const cand = modalWord ^ fill;
        if (!out.includes(cand) && compareProb(probability(lookup(cand)), 0) > 0) out.push(cand);
        if (fill > 256n) break;
      }
      const last = bit(n) - 1n;
      if (out.length < k && !out.includes(last)) out.push(last);
      return out;
    }

    const workEst = BigInt(gateSteps) * BigInt(N);
    const phaseInfo = Object.freeze({
      mode: "pfaffian", backend:"spinor-paired", normSamples, normSpread, rotations: gateSteps, fixed: n-activeBits, core: N, depth: 0,
      liveRank: 0, work: String(workEst), tableFree: true, pfaffian: gateSteps,
    });
    const summary = Object.freeze({
      method: "signal", closed: true, rank: n, active: 0, required: 0, maxBits: null,
      phase: phaseInfo, pfaffian: gateSteps, independent: 1, weighted: 0,
      rotations: gateSteps, omitted: 0, estimated: true, errorBound: null, ...norm,
    });
    return {summary, value, candidates};
  }

  // A qubit SWAP permutes tensor factors, without the |11> sign of a
  // fermionic exchange. Follow the actual gates in order and move SWAPs
  // to the output boundary, including any SWAPs written by the user.
  function spinorWiring(n, gates) {
    const at = Array.from({length:n}, (_, i) => i), moved = [];
    for (const [op, qs, angle] of gates) {
      if (op === "swap") {
        const [a,b] = qs;
        [at[a],at[b]] = [at[b],at[a]];
      } else {
        moved.push([op, qs.map(p => at[p]), angle]);
      }
    }
    return {gates:moved, at};
  }

  // Bit p of the returned word comes from bit order[p] of the input.
  function spinorPermute(x, order) {
    let out = 0n;
    for (let p = 0; p < order.length; ++p) if (x & bit(order[p])) out |= bit(p);
    return out;
  }

  function spinorOutput(program, at) {
    if (at.every((q,p) => p === q)) return program;
    const site = new Array(at.length);
    at.forEach((q,p) => { site[q] = p; });
    const external = x => spinorPermute(x, at);
    return {
      summary: program.summary,
      value: (x,progress) => program.value(spinorPermute(x, site),progress),
      candidates(k, lookup) {
        const score = lookup && (x => lookup(external(x)));
        return program.candidates(k, score).map(external);
      },
    };
  }

  // A path or a cycle can be a nearest-neighbor matchgate circuit in a
  // different wire order. Choose that order before constructing the spinor.
  function matchgateWireOrder(n, gates) {
    const adj = Array.from({length:n}, () => []);
    for (const [, [a,b]] of gates) {
      if (b === undefined || adj[a].includes(b)) continue;
      if (adj[a].length === 2 || adj[b].length === 2) return null;
      adj[a].push(b);
      adj[b].push(a);
    }
    const used = new Uint8Array(n), order = [];
    // Start paths at an endpoint. Any vertex works for a cycle.
    for (const degree of [1,2,0]) {
      for (let i = 0; i < n; ++i) {
        if (used[i] || adj[i].length !== degree) continue;
        let q = i;
        while (q !== undefined) {
          used[q] = 1;
          order.push(q);
          q = adj[q].find(j => !used[j]);
        }
      }
    }
    return order;
  }

  function matchgateSummary(state, n, rotations, count, bonds, swaps = 0, projected = 0, extra = {}) {
    // A two-mode update touches at most a square matrix. A diagonal
    // update or an adjacent mode exchange touches only rows and columns.
    const modes = state.summary.rank;
    const m = BigInt(modes);
    const work = m * (m*m*BigInt(projected) + m*BigInt(bonds) + BigInt(count-bonds));
    const phase = Object.freeze({...state.summary.phase,backend:"matchgate-routing",
      rotations,pfaffian:count,steps:count,bonds,swaps,projected,modes,work:String(work),...extra});
    return Object.freeze({...state.summary,phase,rank:n,rotations,pfaffian:count,
      estimated:projected>0,errorBound:projected ? null : 0});
  }

  // Each output depends on the union of its operands' input cones.
  // Prefer an order that brings in fewer fresh wires before each pin.
  function matchgateReadoutOrder(n,ops) {
    const cones = Array.from({length:n},(_,q) => bit(q));
    for (const [,qs] of ops) if (qs.length===2) {
      const [a,b] = qs;
      cones[a] = cones[b] = cones[a] | cones[b];
    }
    const order = [], remaining = new Set(cones.keys());
    let seen = 0n;
    while (remaining.size) {
      let choice, best = n+1;
      for (const q of remaining) {
        const cost = bitCount(cones[q] & ~seen);
        if (cost < best) { choice = q; best = cost; }
        if (!cost) break;
      }
      seen |= cones[choice];
      order.push(choice);
      remaining.delete(choice);
    }
    // Scheduling choices never commute operations on the same wire.
    const core = [], previous = [], last = new Int32Array(n).fill(-1);
    const done = new Uint8Array(ops.length), live = new Set(), sizes = [];
    ops.forEach(([,qs],i) => {
      previous.push(qs.map(q => last[q]));
      for (const q of qs) last[q] = i;
    });
    let peakLive = 0;
    for (const q of order) {
      const stack = [last[q]], begin = core.length;
      while (stack.length) {
        const i = stack.at(-1);
        if (i<0 || done[i]) { stack.pop(); continue; }
        const j = previous[i].find(j => j>=0 && !done[j]);
        if (j !== undefined) { stack.push(j); continue; }
        stack.pop();
        done[i] = 1;
        core.push(ops[i]);
        for (const x of ops[i][1]) live.add(x);
      }
      live.add(q);
      core.push(["pin",[q]]);
      peakLive = Math.max(peakLive,live.size);
      for (let k=begin; k<core.length; ++k) sizes.push(live.size);
      live.delete(q);
    }
    // A two-mode rotation can require the next even order. Four is
    // closed while at most five physical modes (including parity) are
    // live. Only retain those moments if a pin will absorb them before
    // the next wider block starts.
    const closed = new Uint8Array(core.length);
    let canClose = true;
    for (let i=core.length-1; i>=0; --i) {
      canClose = sizes[i] <= 3 || (sizes[i] === 4 && canClose);
      closed[i] = Number(canClose);
    }
    return {core,closed,peakLive};
  }

  function routeMatchgates(circuit, useMoments, original) {
    const {n,gates} = circuit;
    const readout = factorReadout(n,gates);
    const schedule = matchgateReadoutOrder(n,readout.core);
    const prefix = {};
    const run = (x,progress) => routedSpinor(circuit,readout,schedule,prefix,x,progress);
    // The first unresolved phase depends on the routing, before any
    // covariance is needed. A direct address never needs the prefix beam.
    if (useMoments && routedSpinor(circuit,readout,schedule,{},0n,null,true)) {
      let proposals;
      // The oracle supplies addresses from a single unpinned pass.
      const propose = k => (proposals ??= run(null)).prefixes(k);
      return spinorMomentMatrix(circuit,readout,schedule,propose,original);
    }
    const first = run(0n);
    if (!first.summary.estimated && !first.summary.phase.quartets) {
      const gaussian = run(null);
      if (!gaussian.summary.estimated) return gaussian;
    }
    return conditionalSpinorReadout(first.summary,readout,
      (x,progress) => run(x,progress).value(x,progress), visit => run(visit).value);
  }

  // A pin can change the next rotation. Follow the heavier child and
  // save sibling prefixes in log probability. Each pass completes one
  // distinct address, with no tree of saved states.
  function conditionalSpinorReadout(summary,readout,resolve,observe) {
    const resolved = new Map();
    function value(x,progress) {
      return resolved.get(x) ?? resolve(x,progress);
    }
    function candidates(k) {
      resolved.clear();
      const ranked = [], pending = [{depth:0,word:0n,log:0}];
      while (pending.length && ranked.length<k) {
        let best = 0;
        for (let i=1; i<pending.length; ++i) if (pending[i].log>pending[best].log) best=i;
        const [seed] = pending.splice(best,1);
        let {word,log} = seed;
        let depth = 0;
        const amplitude = observe((q,distribution) => {
          const mask = bit(q);
          if (++depth<=seed.depth) return Number(Boolean(word & mask));
          const p = distribution(), v = Number(p>0.5);
          const other = v ? 1-p : p;
          if (other>0) pending.push({depth,word:v ? word : word|mask,log:log+Math.log(other)});
          log += Math.log1p(-other);
          if (v) word |= mask;
          return v;
        });
        const x = readout.external(word), z = amplitude(x);
        resolved.set(x,z);
        ranked.push([probability(z),x]);
      }
      return ranked.sort(rowOrder).map(row => row[1]);
    }
    return {summary,value,candidates};
  }

  function spinorEighth(turns) {
    const h = Math.SQRT1_2;
    return [[1, 0], [h, h], [0, 1], [-h, h], [-1, 0], [-h, -h], [0, -1], [h, -h]][turns & 7];
  }

  // Factor the state as G times a polynomial of quasiparticle creators.
  // The Gaussian frame G changes by quarter turns of pairs of Majoranas.
  // Track G^dagger gamma_i G as sign[i] gamma_axes[i]. Left turns are
  // physical gates and right turns change the quasiparticle coordinates.
  function spinorMomentFrame({n, gates, start}, readout, schedule, balanced = false) {
    const N = n + 1, M = 2 * N, pi = Math.PI, quarter = pi / 4;
    const order = schedule.core.filter(([op]) => op === "pin").map(([, q]) => q);
    const site = new Int32Array(n);
    order.forEach((q, i) => site[q] = i);
    const axes = Int32Array.from({length: M}, (_, i) => i), sign = new Int8Array(M).fill(1);
    const left = [], right = [], ops = [];
    let scalar0 = [1, 0], eighth = 0, bonds = 0;
    function phase(t) {
      if (Math.abs(t) < 4 * pi && t % quarter === 0)
        eighth += t / quarter;
      else
        scalar0 = mgMulC(scalar0, sincos(t));
    }
    function rotate(a, b, t, fromBack = false) {
      if (!t) return;
      const s = Math.sign(t);
      if (fromBack) {
        right.push([a, b, s]);
        for (let i = 0; i < M; ++i) {
          if (axes[i] === a) {
            axes[i] = b;
            sign[i] *= s;
          } else if (axes[i] === b) {
            axes[i] = a;
            sign[i] *= -s;
          }
        }
      } else {
        left.push([a, b, s]);
        const v = axes[a], w = sign[a];
        axes[a] = axes[b];
        axes[b] = v;
        sign[a] = s * sign[b];
        sign[b] = -s * w;
      }
      if (Math.abs(t) > 1) rotate(a, b, t - s, fromBack);
    }
    // Conjugate exp(t A) into the frame. The even Majorana product A
    // acts on a form S by i^p (-1)^|mask & S| times S xor flip. Include
    // the signs from preceding creation operators before toggling S.
    function residual(vec, p, t, raw = false, measurement = null) {
      if (!t) return;
      let flip = 0n, mask = 0n;
      for (let k = vec.length - 1; k >= 0; --k) {
        const i = vec[k], j = raw ? i : axes[i], b = bit(j >> 1);
        const z = b - 1n + ((j & 1) ? b : 0n);
        p += (j & 1) + (!raw && sign[i] < 0 ? 2 : 0) + 2 * signalParity(z & flip);
        mask ^= z;
        flip ^= b;
      }
      if (((p + signalParity(flip & mask)) & 1) !== 1) throw new Error("Invalid Majorana rotation");
      ops.push({mask, flip, imag: Boolean(p & 1), angle: p & 2 ? -t : t, ...measurement});
    }
    // Keep multiples of pi/4 in the angle representation throughout
    // compilation. Decomposing a product of already-rounded matrices
    // can turn a Clifford identity into a spurious tiny free direction.
    function axial(q, t) {
      const a = Math.round(t / quarter), v = Math.abs(a) <= 8 ? t : Math.atan2(Math.sin(t), Math.cos(t));
      // Choose the frame around the nearest eighth turn. A tiny
      // change to a T gate should not reorient every later axis.
      // The residual below still uses the full, unrounded angle.
      const half = Math.round(2 * v / quarter) / 2;
      const turn = balanced ? Math.trunc(half) : Math.round(half);
      rotate(2 * q, 2 * q + 1, turn);
      residual([2 * q, 2 * q + 1], 0, v - turn * quarter);
    }
    function diagonal(q, t) {
      phase(t / 2);
      axial(q, -t / 2);
    }
    function ry(q, t) {
      const vec = [2 * q, 2 * n];
      for (let j = q + 1; j < n; ++j) vec.push(2 * j, 2 * j + 1);
      residual(vec, -(n - q - 1), t / 2);
      ++bonds;
    }
    function rx(q, t) {
      axial(q, -quarter);
      ry(q, t);
      axial(q, quarter);
    }
    function hadamard(q) {
      diagonal(q, pi);
      ry(q, pi / 2);
    }
    function local(q, op, t) {
      switch (op) {
        case "z":
          diagonal(q, pi);
          break;
        case "x":
          phase(pi / 2);
          rx(q, pi);
          break;
        case "y":
          phase(pi / 2);
          ry(q, pi);
          break;
        case "h":
          hadamard(q);
          break;
        case "s":
          diagonal(q, pi / 2);
          break;
        case "sdg":
          diagonal(q, -pi / 2);
          break;
        case "t":
          diagonal(q, quarter);
          break;
        case "tdg":
          diagonal(q, -quarter);
          break;
        case "sx":
          phase(quarter);
          rx(q, pi / 2);
          break;
        case "sxdg":
          phase(-quarter);
          rx(q, -pi / 2);
          break;
        case "rx":
          rx(q, t);
          break;
        case "ry":
          ry(q, t);
          break;
        case "rz":
          axial(q, -t / 2);
          break;
        case "p":
        case "u1":
          diagonal(q, t);
          break;
        case "id":
          break;
        default:
          throw new Error("Unsupported Spinor gate " + op);
      }
    }
    // Pair each even axis with its predecessor and compensate by
    // right multiplication with the inverse. This makes the next
    // orbital adjacent to the parity mode throughout readout.
    for (let q = 0; q < n; ++q) {
      residual([2 * q, 2 * n], 0, -quarter);
      rotate(2 * q, 2 * n, 1);
    }
    // The next output is always adjacent to the parity mode in the
    // cycle. One right turn makes its Z diagonal and isolates that mode.
    function project(q) {
      const j = 2 * q + Number((axes[2 * q] >> 1) === q);
      const a = axes[j ^ 1], b = axes[j];
      if (a !== 2 * q + 1 || b !== 2 * n) throw new Error("Inconsistent parity partner at readout");
      const p = ops.length;
      residual([b, a ^ 1], 0, -quarter, true, {pin: q});
      rotate(b, a ^ 1, 1, true);
      ops[p].complement = Number(sign[2 * q] !== sign[2 * q + 1]) ^ (axes[2 * q] & 1);
    }
    for (const [op, sites, param] of schedule.core) {
      if (op === "pin") continue;
      const [a, b] = sites.map(q => site[q]);
      const t = param == null ? 0 : signalAngle(param);
      if (b === undefined) {
        local(a, op, t);
        continue;
      }
      if (op === "cy") diagonal(b, -pi / 2);
      if (op === "cx" || op === "cy") hadamard(b);
      if (op === "crz") diagonal(a, -t / 2);
      if (op === "rzz")
        residual([2 * a, 2 * a + 1, 2 * b, 2 * b + 1], -1, -t / 2);
      else {
        const w = op === "cp" || op === "crz" || op === "cu1" ? t : pi;
        phase(w / 4);
        axial(a, -w / 4);
        axial(b, -w / 4);
        residual([2 * a, 2 * a + 1, 2 * b, 2 * b + 1], -1, w / 4);
      }
      if (op === "cx" || op === "cy") hadamard(b);
      if (op === "cy") diagonal(b, pi / 2);
    }
    for (let j = 0; j < n; ++j) project(j);
    // The signed axes determine G up to a scalar. The Pfaffian of
    // the vacuum transition fixes that scalar, including its sign.
    const inv = new Int32Array(M);
    for (let p = 0; p < M; ++p) inv[axes[p]] = p;
    let vacuum = 0n;
    for (let q = 0; q < N; ++q) {
      if (axes[2 * q + 1] !== (axes[2 * q] ^ 1)) throw new Error("Unpaired output mode");
      if (Number(sign[2 * q] !== sign[2 * q + 1]) ^ (axes[2 * q] & 1)) vacuum |= bit(q);
    }
    const e = Array.from({length: M}, (_, i) => {
      const x = new Float64Array(M);
      x[i] = 1;
      return x;
    });
    const compiled = right.reverse().concat(left).map(([a, b, s]) => {
      const h = Math.SQRT1_2;
      if ((a ^ 1) === b) {
        const i = (a & 1 ? -s : s) * h;
        return ["d1", a >> 1, [h, i], [h, -i]];
      }
      return ["plane", e[a], e[b], h, s * h];
    });
    const bare = spinorFromPlan(
        {n: N, gates, start: 0n}, {compiled, hasInteracting: false, termFlipMask: 0n, matchgateRouting: true},
        null);
    const ref = bare.rawValue(vacuum);
    // Paired output axes make this a unit-modulus Clifford phase.
    // Keep its exact eighth root, including the Pfaffian sign.
    eighth += Math.round(Math.atan2(ref.imag, ref.real) / quarter);
    const scalar = complex(...mgMulC(scalar0, spinorEighth(eighth)));
    // Apply the transformed creators from right to left. The address
    // passed to the caller still uses the original logical wire order.
    function finish(w, z, x) {
      let p = 0, v = vacuum;
      for (let j = N - 1; j >= 0; --j)
        if (w & bit(j)) {
          const i = inv[2 * j], b = bit(i >> 1);
          p += 2 * signalParity(v & (b - 1n)) + (sign[i] < 0 ? 2 : 0);
          if (i & 1) p += v & b ? -1 : 1;
          v ^= b;
        }
      if ((v & (bit(n) - 1n)) !== spinorPermute(x, order))
        throw new Error("Inconsistent Spinor output address");
      return readout.finish(x, phaseMul(scalar, timesI(z, p)));
    }
    const initial = spinorPermute(start, order) | (signalParity(start) ? bit(n) : 0n);
    return {initial, ops, order, finish, bare, bonds, turns: compiled.length};
  }

  // Keep the Clifford part of each rotation as a change of reference
  // for subsequent Majorana products. A state of the form G C |v>
  // still needs the Gaussian phase from G. C transforms the signed
  // product labels, without ever projecting a Clifford rotation.
  function spinorDressing(n, ops, initial, {split = true, balanced = false} = {}) {
    const all = bit(n) - 1n, quarter = Math.PI / 4;
    const clifford = [], pulses = [];
    // Track the conjugates of X and Z once. Appending a Clifford
    // multiplies only the images of generators it anticommutes with.
    // Images must be multiplied in X-then-Z order to preserve i^k.
    const X = Array.from({length: n}, (_, i) => ({x: bit(i), z: 0n, k: 0}));
    const Z = Array.from({length: n}, (_, i) => ({x: 0n, z: bit(i), k: 0}));
    function image(x, z, k) {
      let v = {x: 0n, z: 0n, k};
      for (const b of _bits(x)) v = pauliProduct(v, X[indexOfBit(b)]);
      for (const b of _bits(z)) v = pauliProduct(v, Z[indexOfBit(b)]);
      return v;
    }
    function append(x, z, k) {
      const v = image(x, z, k);
      for (const b of _bits(z)) {
        const j = indexOfBit(b);
        X[j] = pauliProduct(X[j], v);
      }
      for (const b of _bits(x)) {
        const j = indexOfBit(b);
        Z[j] = pauliProduct(Z[j], v);
      }
      clifford.push({x, z, k});
    }
    let pins = 0n, base = 0n, divided = false, cancelled = false;
    for (const step of ops) {
      if (step.pin !== undefined) {
        const q = bit(step.pin);
        if (step.complement) pins |= q;
        if (signalParity(initial & step.mask) ^ Number(step.angle < 0)) base |= q;
        if (step.imag || Math.abs(step.angle) !== quarter || step.mask !== bit(n) - q)
          throw new Error("Invalid fermionic measurement axis");
        continue;
      }
      const x = step.flip & all, z = (step.mask & bit(n) ? ~step.mask : step.mask) & all, k = Number(step.imag);
      const raw = signalParity(initial & z) ? -step.angle : step.angle;
      let theta = Math.abs(raw) <= Math.PI ? raw : Math.atan2(Math.sin(raw), Math.cos(raw));
      let sign = 1;
      if (theta % quarter !== 0) {
        const p = image(x, z, k);
        if (p.k & 2) sign = -1;
        theta *= sign;
        let combined = false;
        // Identical axes on either side of commuting rotations
        // combine before we choose the excitation coordinates.
        for (let j = pulses.length - 1; !balanced && j >= 0; --j) {
          const a = pulses[j];
          if (a.x === p.x && a.z === p.z) {
            combined = Math.abs(a.angle) >= quarter / 4;
            theta += a.angle;
            pulses.splice(j, 1);
            break;
          }
          if (signalParity((p.x & a.z) ^ (p.z & a.x))) break;
        }
        const q =
            split ? Math.trunc(Math.round(2 * theta / quarter) / 2) : 2 * Math.round(theta / (2 * quarter));
        const t = theta - q * quarter;
        if (t && (q & 1)) divided = true;
        if (!t && combined) cancelled = true;
        if (t || combined)
          pulses.push({x: p.x, z: p.z, angle: t, imag: Boolean(p.k & 1), c: Math.cos(t), s: Math.sin(t)});
        theta = sign * q * quarter;
      }
      const q = Math.round(theta / quarter);
      for (let j = 0; j < Math.abs(q); ++j) append(x, z, q < 0 ? k + 2 : k);
    }
    const bra = spinorQuadratic(n, clifford, base);
    if (balanced) return {pulses, bra, pins};
    // Keep cancelled axes for a possible open chart without
    // conjugating the same circuit a second time.
    const directions = cancelled ? pulses.map(p => ({...p})) : null;
    if (cancelled) {
      let j = 0;
      for (const p of pulses)
        if (p.s) pulses[j++] = p;
      pulses.length = j;
    }
    // The order of commuting rotations need not reveal their symmetry.
    // Try a canonical basis of flip masks as well as the time-ordered
    // basis. Neither choice changes the order of the actual rotations.
    const ordered = pulses.map(p => ({...p}));
    const sorted = ordered.slice().sort((a, b) => compare(a.x, b.x));
    const axes = spinorCoordinates(ordered, sorted);
    const symmetric = spinorCollective(axes, ordered, bra);
    if (symmetric) return {pulses: ordered, basis: axes, pins, bra, collective: symmetric};

    const basis = spinorCoordinates(pulses, pulses);
    const collective = spinorCollective(basis, pulses, bra);
    // A nearest Clifford turn may split a commuting layer. Try keeping
    // the odd quarter turns in the pulse when the symmetry test fails.
    // Switch coordinates only after proving a complete representation.
    if (!collective && split && divided) {
      const other = spinorDressing(n, ops, initial, {split: false});
      if (other.collective) return other;
    }
    return {pulses, basis, pins, bra, collective, directions};
  }

  function spinorCoordinates(pulses, steps) {
    const basis = [], columns = new Map();
    for (const g of steps) {
      let v = g.x, w = 0n;
      while (v) {
        const b = v & -v, d = columns.get(b);
        if (d) {
          v ^= d.v;
          w ^= d.w;
          continue;
        }
        const a = bit(basis.length);
        basis.push(g.x);
        columns.set(b, {v, w: w ^ a});
        w = a;
        break;
      }
      g.x = w;
      g.live = basis.length;
    }
    function pack(z) {
      let w = 0n;
      for (let j = 0; j < basis.length; j++)
        if (signalParity(z & basis[j])) w |= bit(j);
      return w;
    }
    for (const g of pulses) g.z = pack(g.z);
    return basis;
  }

  // Fold a Clifford product into the final measurement bra. For
  // v=(occupation,output,1), keep i^Q(v) subject to affine constraints.
  // Its polar form B satisfies Q(v+w)=Q(v)+Q(w)+2 v^T B w (mod 4).
  function spinorQuadratic(n, clifford, base) {
    const high = bit(n + n), checks = [], diag = new Int8Array(2 * n + 1);
    const rows = Array(diag.length).fill(0n);
    function linear(v, k) {
      for (const b of _bits(v)) {
        const j = indexOfBit(b);
        diag[j] += k;
        if (k & 1) rows[j] ^= v;
      }
    }
    function cross(v, w) {
      for (const b of _bits(v)) {
        const j = indexOfBit(b);
        if (b & w) diag[j] += 2;
        rows[j] ^= w;
      }
      for (const b of _bits(w)) rows[indexOfBit(b)] ^= v;
    }
    function at(v) {
      let k = 0, z = 0n;
      for (const b of _bits(v)) {
        const j = indexOfBit(b);
        k += diag[j] + (z & b ? 2 : 0);
        z ^= rows[j];
      }
      return {k: k & 3, z};
    }
    const first = bit(n);
    for (let j = 0; j < n; j++) {
      const a = bit(j);
      cross(a | bit(j + n), first - a | (base & a ? high : 0n));
    }
    let power = -n, turns = 0;
    for (let j = clifford.length - 1; j >= 0; j--) {
      const {x, z, k} = clifford[j], f = at(x);
      const t = (f.k + k) & 3, mask = f.z ^ z;
      const pivot = checks.findIndex(m => signalParity(m & x));
      if (pivot >= 0) {
        // Exactly one member of this pair satisfies the old tests.
        const [b] = checks.splice(pivot, 1);
        for (let l = 0; l < checks.length; l++)
          if (signalParity(checks[l] & x)) checks[l] ^= b;
        linear(b, t);
        cross(b, mask);
        --power;
      } else if (t & 1) {
        const d = t === 1 ? 1 : -1;
        linear(mask, -d);
        turns += d;
      } else {
        const check = mask ^ (t ? high : 0n);
        if (check) checks.push(check);
        ++power;
      }
    }
    function syndrome(v) {
      let d = 0n;
      for (let j = 0; j < checks.length; ++j)
        if (signalParity(checks[j] & v)) d |= bit(j);
      return d;
    }
    const h = power & 1 ? Math.SQRT2 : 1;
    function character(v) {
      const {k, z} = at(v);
      return {k, z, sign: syndrome(v)};
    }
    function read(b) {
      const {k, z, sign} = character(high | (b << BigInt(n)));
      const [u, v] = spinorEighth(turns + 2 * k);
      return {z, sign, scalar: phaseScalar(h * u, h * v, Math.floor(power / 2))};
    }
    return {checks, read, character, height: 2 ** (power / 2)};
  }

  // Use exterior powers up to five indices independently on each
  // side of the matrix. The k-particle and (r-k)-hole tensors describe
  // the same coefficients. They meet when r <= 2d+1.
  const SPINOR_MOMENT_ORDER = 5;
  const SPINOR_LEG = 2 * SPINOR_MOMENT_ORDER + 1;
  // A complete leg is also bounded by the number of operations.
  // 2^(2d+1) <= 4g, so a complete two-leg chart has <= 16g^2
  // complex entries. A larger rank uses the projected chart below.
  function spinorLayout(rank, gates) {
    const split = Math.floor(rank / 2), r = rank - split;
    const d = Math.min(SPINOR_MOMENT_ORDER, Math.floor(Math.log2(2 * Math.max(2, gates)) / 2));
    let degree = Math.min(d, Math.floor(r / 2));
    const closed = r <= 2 * d + 1;
    if (!closed) {
      // Beyond closure, keep whole tensors. Charge each component for
      // the two orbital indices in a plane update, in units of the
      // central tensor at order d. Always retain the single orbitals.
      let cost = (2 * d) ** 2;
      for (let k = 1; k <= d; ++k) cost = cost * (2 * d + 1 - k) / k;
      let terms = r;
      degree = 1;
      while (degree < d) {
        terms = terms * (r - degree) / (degree + 1);
        if (terms * r * r > cost) break;
        ++degree;
      }
    }
    return {rank, split, degree, closed};
  }

  // Generate only the occupied and complementary forms. On complete
  // charts opening an axis only appends labels. Earlier forms therefore
  // occupy a prefix for each count of independent directions.
  function spinorChart(width, degree) {
    const forms = [0n], grades = [0], sizes = [1];
    for (let r = 1; r <= width; ++r) {
      const b = bit(r - 1), add = Array.from({length: r + 1}, () => []);
      for (let i = 0; i < forms.length; ++i) {
        const k = grades[i];
        if (k > degree && r - k > degree) {
          forms[i] |= b;
          grades[i]++;
        } else if (k < degree || r - k - 1 <= degree)
          add[k + 1].push(forms[i] | b);
      }
      for (let k = 1; k <= r; ++k)
        for (const form of add[k]) {
          forms.push(form);
          grades.push(k);
        }
      sizes.push(forms.length);
    }
    return spinorChartIndex(forms, sizes);
  }
  // A sparse coset chart can have hundreds of thousands of sites but
  // only a few hundred pairs for a given displacement. Probe the two
  // words directly, and reuse the same arrays for consecutive turns.
  function spinorSparseIncidence(forms) {
    const n = forms.length, shift = Math.max(1, 31 - Math.ceil(Math.log2(n)));
    const head = new Int32Array(2 ** (32 - shift)), next = new Int32Array(n);
    const lo = new Int32Array(n), hi = new Int32Array(n);
    const from = new Uint32Array(n), to = new Uint32Array(n), signs = new Int8Array(n);
    function hash(x, y) { return (Math.imul(x, 0x9e3779b1) ^ Math.imul(y, 0x85ebca77)) >>> shift; }
    for (let i = 0; i < n; ++i) {
      const v = forms[i];
      lo[i] = Number(v & 0xffffffffn);
      hi[i] = Number(v >> 32n);
      const slot = hash(lo[i], hi[i]);
      next[i] = head[slot];
      head[slot] = i + 1;
    }
    return function incidence(f, z, active, first, stride) {
      const a = Number(f & 0xffffffffn), b = Number(f >> 32n);
      const u = Number(z & 0xffffffffn), v = Number(z >> 32n);
      let count = 0;
      for (let i = 0; i < active; ++i) {
        const x = lo[i] ^ a, y = hi[i] ^ b;
        let j = head[hash(x, y)] - 1;
        while (j >= 0 && (x !== lo[j] || y !== hi[j])) j = next[j] - 1;
        if (j < 0 || first && i > j) continue;
        from[count] = stride * i;
        to[count] = stride * j;
        signs[count++] = parity32((lo[i] & u) ^ (hi[i] & v)) ? -1 : 1;
      }
      return {from, to, signs, count};
    };
  }

  function spinorChartIndex(forms, sizes) {
    const index = new Map(forms.map((x, i) => [x, i]));
    // Each rotation factors as two signed permutations. Pair an
    // excitation at most once and retain only represented endpoints.
    function incidence(f, z, active, first, stride) {
      const from = new Uint32Array(active), to = new Uint32Array(active);
      const signs = new Int8Array(active);
      let count = 0;
      for (let i = 0; i < active; i++) {
        const v = forms[i], j = f ? index.get(v ^ f) : i;
        if (j === undefined || first && i > j) continue;
        from[count] = i * stride;
        to[count] = j * stride;
        signs[count++] = signalParity(v & z) ? -1 : 1;
      }
      return {from, to, signs, count};
    }
    return {forms, sizes, index, incidence};
  }

  // Store a third-order endpoint when different unordered triples
  // of distinct flip labels reach it. This is a point where
  // amplitudes can interfere and then return by a different route.
  function spinorReturns(labels, add) {
    const m = labels.length;
    if (m < 5) return;
    // A linear signature sends equal XORs to the same group. Work
    // on one such group at a time. The two integer halves identify
    // up to 64 axes, with full BigInt comparison for longer masks.
    const bins = 2 ** Math.ceil(Math.log2(m));
    const groups = Array.from({length: bins}, () => []);
    const lo = new Int32Array(m), hi = new Int32Array(m), code = new Int32Array(m);
    let wide = false;
    for (let j = 1; j < m; ++j) {
      let x = labels[j].x, k = 0;
      lo[j] = Number(0xffffffffn & x);
      hi[j] = Number((x >> 32n) & 0xffffffffn);
      if (x >> 64n) wide = true;
      for (const b of _bits(x)) k ^= Math.imul(indexOfBit(b) + 1, 0x9e3779b9);
      code[j] = k >>> (32 - Math.log2(bins));
      for (let i = 1; i < j; ++i) groups[code[i] ^ code[j]].push(i, j);
    }
    let capacity = 0;
    for (let h = 0; h < bins; ++h) {
      let cap = 0;
      for (let k = 3; k < m; ++k) cap += groups[h ^ code[k]].length / 2;
      capacity = Math.max(capacity, cap);
    }
    const shift = Math.max(1, 32 - Math.ceil(Math.log2(capacity + 2)));
    const head = new Int32Array(2 ** (32 - shift)), next = new Int32Array(capacity + 1);
    const u = new Int32Array(capacity + 1), v = new Int32Array(capacity + 1),
          seen = new Uint8Array(capacity + 1);
    const ids = wide ? [] : null;
    for (let h = 0; h < bins; ++h) {
      head.fill(0);
      let size = 0;
      for (let k = 3; k < m; ++k) {
        const list = groups[h ^ code[k]];
        for (let t = 0; t < list.length; t += 2) {
          const i = list[t], j = list[t + 1];
          if (j >= k) break;
          const l = lo[i] ^ lo[j] ^ lo[k], r = hi[i] ^ hi[j] ^ hi[k];
          const slot = (Math.imul(l, 0x9e3779b1) ^ Math.imul(r, 0x85ebca77)) >>> shift;
          let w = head[slot];
          while (w && (u[w] !== l || v[w] !== r || ids && ids[w] !== (labels[i].x ^ labels[j].x ^ labels[k].x)))
            w = next[w];
          if (!w) {
            w = ++size;
            next[w] = head[slot];
            head[slot] = w;
            u[w] = l;
            v[w] = r;
            seen[w] = 0;
            if (ids) ids[w] = labels[i].x ^ labels[j].x ^ labels[k].x;
          } else if (!seen[w]) {
            seen[w] = 1;
            add(i, j, k);
          }
        }
      }
    }
  }

  // Retain the coordinates reached by any two generators as well as
  // the graded matrix. Include all edges between represented labels.
  function spinorPairOrder(L, R, leftSize, rotations, basis, bra, matrix, includeTriples) {
    const left = L.index, right = R.index;
    const generators = Array.from(new Set([0n, ...rotations.map(s => s.x)]));
    const labels = generators.map(x => {
      let y = 0n;
      for (const b of _bits(x)) y ^= basis[indexOfBit(b)];
      return {x, y, ...bra.character(y)};
    });
    const extra = new Set(), a = [], b = [], t3 = [], mask = bit(leftSize) - 1n, cut = BigInt(leftSize);
    const m = labels.length;
    for (let i = 1; i < m; ++i)
      for (let j = 0; j < i; ++j) {
        const x = generators[i] ^ generators[j];
        if (extra.has(x) || left.has(x & mask) && right.has(x >> cut)) continue;
        extra.add(x);
        a.push(i);
        b.push(j);
        t3.push(0);
      }
    const pairSize = a.length;
    if (includeTriples)
      spinorReturns(labels, (i, j, k) => {
        const x = generators[i] ^ generators[j] ^ generators[k];
        if (extra.has(x) || left.has(x & mask) && right.has(x >> cut)) return;
        // spinorReturns visits each distinct shared label once.
        a.push(i);
        b.push(j);
        t3.push(k);
      });
    const size = a.length, index = m <= 65536 ? Uint16Array : Uint32Array;
    const first = index.from(a), second = index.from(b), third = index.from(t3);
    const values = new Float64Array(2 * size);
    const wide = basis.length > 64;
    const keyAt = i => generators[first[i]] ^ generators[second[i]] ^ generators[third[i]];
    extra.clear();
    // Most XORs on a broad register are absent. A linear signature
    // cheaply excludes impossible edges. Confirm every possible hit
    // against the full label, so hash collisions never change a term.
    function signature(x) {
      let v = 0;
      for (; x; x >>= 32n) v ^= Number(x & 0xffffffffn);
      return v;
    }
    function hash(a, b = 0) { return (Math.imul(a, 0x9e3779b1) ^ Math.imul(b, 0x85ebca77)) >>> 0; }
    function filter(keys, key) {
      const shift = Math.max(1, 32 - Math.ceil(Math.log2(1 + keys.length)));
      const table = new Uint32Array(2 ** (32 - shift));
      for (const x of keys) {
        const k = key(x);
        table[k >>> shift] |= 1 << k;
      }
      return k => table[k >>> shift] & (1 << k);
    }
    const lx = Int32Array.from(generators, v => signature(v & mask));
    const hx = Int32Array.from(generators, v => signature(v >> cut));
    const lo = new Int32Array(size), hi = new Int32Array(size), next = new Uint32Array(size);
    const shift = Math.max(1, 32 - Math.ceil(Math.log2(size + 1)));
    const head = new Uint32Array(2 ** (32 - shift)), bitmap = new Uint32Array(head.length);
    for (let j = 0; j < size; ++j) {
      lo[j] = lx[first[j]] ^ lx[second[j]] ^ lx[third[j]];
      hi[j] = hx[first[j]] ^ hx[second[j]] ^ hx[third[j]];
      const k = hash(lo[j], hi[j]), slot = k >>> shift;
      next[j] = head[slot];
      head[slot] = j + 1;
      bitmap[slot] |= 1 << k;
    }
    const hasLeft = filter(L.forms, f => hash(signature(f))),
          hasRight = filter(R.forms, f => hash(signature(f)));
    function locate(a, b, y) {
      const k = hash(a, b), slot = k >>> shift;
      if (!(bitmap[slot] & (1 << k))) return -1;
      let j = head[slot] - 1;
      while (j >= 0 && (lo[j] !== a || hi[j] !== b || wide && keyAt(j) !== y)) j = next[j] - 1;
      return j;
    }
    // Project both sets of labels onto the same small binary space.
    // XOR commutes with this projection. A clear bit excludes both
    // targets before any hash lookup or BigInt operations.
    const slots = new Uint32Array(2 ** Math.min(27, Math.ceil(Math.log2(1 + size + left.size * right.size))));
    const keys = new Uint32Array(size);
    function code(a, b) {
      let x = a ^ b ^ (b << 11) ^ (b >>> 21);
      x ^= x >>> 16;
      x ^= x << 7;
      return (x ^ (x >>> 9)) & (32 * slots.length - 1);
    }
    for (let j = 0; j < size; ++j) {
      const h = keys[j] = code(lo[j], hi[j]);
      slots[h >>> 5] |= 1 << h;
    }
    for (const l of L.forms)
      for (const r of R.forms) {
        const h = code(signature(l), signature(r));
        slots[h >>> 5] |= 1 << h;
      }
    function turn({x, z, c, s, imag}) {
      const signs = Int8Array.from(generators, t => signalParity(t & z) ? -1 : 1);
      if (!x) {
        for (let j = 0; j < size; ++j) {
          const v = signs[first[j]] * signs[second[j]] * signs[third[j]] * s;
          const a = values[2 * j], b = values[2 * j + 1];
          values[2 * j] = c * a - v * b;
          values[2 * j + 1] = c * b + v * a;
        }
        return;
      }
      const u0 = signature(x & mask), v0 = signature(x >> cut), step = code(u0, v0);
      for (let j = 0; j < size; ++j) {
        const hit = keys[j] ^ step;
        if (!(slots[hit >>> 5] & (1 << hit))) continue;
        const u1 = lo[j] ^ u0, v1 = hi[j] ^ v0;
        const k = hash(u1, v1), slot = k >>> shift;
        let h = -1;
        if (bitmap[slot] & (1 << k)) {
          h = head[slot] - 1;
          while (h >= 0 && (lo[h] !== u1 || hi[h] !== v1 || wide && keyAt(h) !== (keyAt(j) ^ x)))
            h = next[h] - 1;
        }
        let row, q;
        if (h >= 0) {
          if (h < j) continue;
          row = values;
          q = 2 * h;
        } else {
          if (!hasLeft(hash(u1)) || !hasRight(hash(v1))) continue;
          const y = keyAt(j) ^ x;
          const a = left.get(y & mask), b = right.get(y >> cut);
          if (a === undefined || b === undefined) continue;
          row = matrix[a];
          q = 2 * b;
        }
        const t = signs[first[j]] * signs[second[j]] * signs[third[j]] * s;
        const p = 2 * j, u = values[p], v = values[p + 1], l = row[q], w = row[q + 1];
        values[p] = c * u - t * (imag ? w : l);
        values[p + 1] = c * v + t * (imag ? l : -w);
        row[q] = c * l + t * (imag ? -v : u);
        row[q + 1] = c * w + t * (imag ? u : v);
      }
    }
    function phase() {
      const cross = labels.map(v => Int8Array.from(labels, w => 2 * signalParity(v.y & w.z)));
      for (let j = 0; j < size; ++j) {
        const a = first[j], b = second[j], c = third[j];
        const p = (labels[a].k + labels[b].k + labels[c].k + cross[a][b] + cross[a][c] + cross[b][c]) & 3;
        const u = values[2 * j], t = values[2 * j + 1], s = p & 2 ? -1 : 1;
        values[2 * j] = s * (p & 1 ? -t : u);
        values[2 * j + 1] = s * (p & 1 ? u : t);
      }
    }
    const tags = Int32Array.from(labels, v => v.tag), checks = labels.some(t => t.sign);
    function evalAt(q) {
      if (!checks && q.sign) return [0, 0];
      const signs = Int8Array.from(labels, t => signalParity(t.y & q.z) ? -1 : 1);
      let re = 0, im = 0;
      for (let j = 0; j < size; ++j) {
        const a = first[j], b = second[j];
        if (checks && (labels[a].sign ^ labels[b].sign ^ labels[third[j]].sign) !== q.sign) continue;
        const h = signs[a] * signs[b] * signs[third[j]];
        const m = values[2 * j], n = values[2 * j + 1];
        const tag = q.tag ^ tags[a] ^ tags[b] ^ tags[third[j]];
        const index = 2 * (tag & bra.mask), d = parity32(tag & (tag >>> bra.turns)) ? -h : h;
        const u = bra.end[index], v = bra.end[index + 1];
        re += d * (m * u - n * v);
        im += d * (m * v + n * u);
      }
      return [re, im];
    }
    const contains = v =>
        locate(signature(v & mask), signature(v >> cut), v) >= 0 || left.has(v & mask) && right.has(v >> cut);
    const possible = (u, v) => {
      const h = hash(u, v);
      return (bitmap[h >>> shift] & (1 << h)) || hasLeft(hash(u)) && hasRight(hash(v));
    };
    function reset() { values.fill(0); }
    return {
      turn,
      phase,
      evalAt,
      size,
      pairSize,
      values,
      contains,
      possible,
      reset,
      low: x => signature(x & mask),
      high: x => signature(x >> cut)
    };
  }

  // Eliminate binary sign equations, carrying the preimage of each
  // pivot and the directions that leave all signs unchanged.
  function spinorSpan(vectors, image) {
    const pivots = new Map(), kernel = [];
    function reduce(v, w) {
      while (v) {
        const p = v & -v, t = pivots.get(p);
        if (!t) break;
        v ^= t.v;
        w ^= t.w;
      }
      return {v, w};
    }
    for (const b of vectors) {
      const t = reduce(image(b), b);
      if (t.v)
        pivots.set(t.v & -t.v, t);
      else
        kernel.push(t.w);
    }
    return {reduce, kernel, rank: pivots.size};
  }

  // K_d(k) is the sum of signs of all weight-d masks against a
  // word of weight k. The coefficients of (1-t)^k (1+t)^(n-k)
  // are integers even when the normalized transform is irrational.
  function spinorWeights(n) {
    const choose = [1n], H = [], K = [], scale = [];
    for (let i = 1; i <= n; ++i) choose[i] = choose[i - 1] * BigInt(n + 1 - i) / BigInt(i);
    for (let k = 0; k <= n; ++k) {
      const h = new Float64Array(n + 1), row = [];
      let v = 1n, w = 0n;
      for (let d = 0; d <= n; ++d) {
        row[d] = v;
        h[d] = (v < 0n ? -1 : 1) * Math.sqrt(ratio(v * v * choose[k], bit(n) * choose[d]));
        const next = (BigInt(n - 2 * k) * v - BigInt(n + 1 - d) * w) / BigInt(d + 1);
        w = v;
        v = next;
      }
      H.push(h);
      K.push(row);
      const power = Math.floor(bitLength(choose[k]) / 2);
      scale.push(phaseScalar(Math.sqrt(ratio(bit(2 * power), choose[k])), 0, -power));
    }
    return {K, H, scale};
  }

  // A common diagonal Clifford D maps every flip x to its Z sign.
  // In that frame D^dagger P D is +/- i X^x or +/- i Z^z. Each
  // commuting layer then has a simple test for interchangeable axes.
  function spinorCollective(basis, pulses, bra) {
    const r = basis.length, B = [];
    if (r < 2) return null;
    let signs = 0n;
    for (const p of pulses)
      if (p.x && !(p.x & (p.x - 1n))) {
        const j = indexOfBit(p.x);
        if (B[j] !== undefined && B[j] !== p.z) return null;
        if (B[j] === undefined && p.angle < 0) signs |= p.x;
        B[j] = p.z;
      }
    for (let j = 0; j < r; ++j)
      for (let i = 0; i < j; ++i)
        if (Boolean(B[j] & bit(i)) !== Boolean(B[i] & bit(j))) return null;
    function at(v) {
      let z = 0n, k = 2 * signalParity(signs & v);
      for (const b of _bits(v)) {
        const a = B[indexOfBit(b)];
        k += (a & b ? 1 : 0) + (z & b ? 2 : 0);
        z ^= a;
      }
      return {z, k: k & 3};
    }
    const layers = [];
    function commutes(layer, mask) {
      for (const m of layer.terms.keys())
        if (signalParity(m & mask)) return false;
      return true;
    }
    for (const p of pulses) {
      const x = Boolean(p.x), {z, k} = at(p.x);
      if (x && z !== p.z) return null;
      const m = p.x || p.z, t = (Number(p.imag) - k) & 2 ? -p.angle : p.angle;
      // Pin scheduling can interleave disjoint gates. Rejoin earlier
      // layers only across opposite-axis rotations that commute.
      let i = layers.length - Number(layers.at(-1)?.x === x);
      while (i >= 2 && commutes(layers[i - 1], m)) i -= 2;
      const {terms} = layers[i] ??= {x, terms: new Map()};
      terms.set(m, (terms.get(m) || 0) + t);
    }
    // Test each transposition on the actual signed coefficients.
    // Matching a representative suffices since swaps generate the
    // symmetric group. An unequal angle separates the affected axes.
    function same(a, b) {
      for (const {terms} of layers)
        for (const [m, t] of terms) {
          if (Boolean(m & a) !== Boolean(m & b) && (terms.get(m ^ a ^ b) || 0) !== t) return false;
        }
      return true;
    }
    const cells = [];
    let remaining = bit(r) - 1n, size = 1;
    while (remaining) {
      const first = remaining & -remaining;
      let mask = first;
      for (const b of _bits(remaining ^ first))
        if (same(first, b)) mask |= b;
      const n = bitCount(mask);
      cells.push({mask, n, stride: size});
      size *= n + 1;
      // Use this representation only when the entire tensor of weight
      // classes fits in quadratic space. Fall through to the graded
      // moments whenever the independent classes proliferate.
      if (size > (r + 1) ** 2) return null;
      remaining ^= mask;
    }
    if (cells.length === r) return null;
    // A pinned output determines the entire excitation. For free
    // outputs, also prove the quadratic bra is invariant up to
    // independent fourth roots of unity on its coordinates.
    const columns = basis.map(b => bra.character(b));
    const {rank, reduce} = spinorSpan(_bits(bit(r) - 1n), b => columns[indexOfBit(b)].sign);
    if (rank && rank !== r) return null;
    const index = word => cells.reduce((a, c) => a + bitCount(word & c.mask) * c.stride, 0);
    const digits = Array.from({length: size}, (_, i) => cells.map(c => Math.floor(i / c.stride) % (c.n + 1)));
    const powers = columns.map((t, j) => t.k + at(bit(j)).k);
    const cross = new Int8Array(size);
    if (!rank) {
      const pairs = new Map();
      for (let j = 1; j < r; ++j)
        for (let i = 0; i < j; ++i) {
          const key = index(bit(i) | bit(j));
          const b = signalParity(columns[j].z & basis[i]) ^ Number(Boolean(B[j] & bit(i)));
          if (pairs.has(key) && pairs.get(key) !== b) return null;
          pairs.set(key, b);
        }
      // A sign common to a pair of cells occurs k_i k_j times.
      // Inside one cell it occurs k_i(k_i-1)/2 times.
      for (let h = 0; h < size; ++h)
        for (const [key, b] of pairs)
          if (b) {
            let s = 1;
            for (let j = 0; j < cells.length; ++j) {
              const d = digits[key][j], k = digits[h][j];
              if (d) s &= d === 2 ? k >> 1 : k;
            }
            cross[h] ^= s;
          }
    }
    for (const c of cells) Object.assign(c, spinorWeights(c.n));
    let values = digits.map((_, i) => [i ? 0 : 1, 0]);
    function transform() {
      for (const {H, n, stride} of cells) {
        values = values.map((_, i) => {
          const k = Math.floor(i / stride) % (n + 1), base = i - k * stride;
          let re = 0, im = 0;
          for (let j = 0; j <= n; ++j) {
            const t = H[k][j], z = values[base + j * stride];
            re += t * z[0];
            im += t * z[1];
          }
          return [re, im];
        });
      }
    }
    // Each signed angle applies once for each mask in its orbit.
    // Use the normalized Hadamard transform for the X layers.
    for (const {x, terms} of layers) {
      const angles = new Map();
      for (const [m, t] of terms)
        if (t) angles.set(digits[index(m)], t);
      if (x) transform();
      for (let h = 0; h < size; ++h) {
        let angle = 0, turns = 0;
        for (const [d, t] of angles) {
          let count = 1;
          for (let i = 0; i < cells.length; ++i) count *= Number(cells[i].K[digits[h][i]][d[i]]);
          if (t % (Math.PI / 8) === 0)
            turns += count * (t / (Math.PI / 8));
          else
            angle += count * t;
        }
        if (turns & 1) angle += Math.PI / 8;
        const u = spinorEighth(turns >> 1);
        values[h] = mgMulC(values[h], angle ? mgMulC(u, sincos(angle)) : u);
      }
      if (x) transform();
    }
    const amps = values.map(([x, y], h) => {
      let z = phaseScalar(x, y);
      for (let i = 0; i < cells.length; ++i) z = phaseMul(z, cells[i].scale[digits[h][i]]);
      return cross[h] ? phaseNeg(z) : z;
    });
    // In each cell the score depends on the weight of the pinned
    // pattern, or on the two counts of -1 and -i linear phases.
    let odd = 0n;
    if (!rank)
      for (let i = 0; i < r; ++i)
        if (powers[i] & 1) odd |= bit(i);
    const masks = cells.flatMap(c => [c.mask & ~odd, c.mask & odd]).filter(Boolean);
    function pattern(q) {
      if (rank) return reduce(q.sign, 0n).w;
      let v = 0n;
      for (let i = 0; i < r; ++i)
        if ((powers[i] + 2 * signalParity(basis[i] & q.z)) & 2) v |= bit(i);
      return v;
    }
    function resolve(q) {
      const {v, w} = reduce(q.sign, 0n);
      if (v) return czero;
      if (rank) {
        let y = 0n;
        for (const b of _bits(w)) y ^= basis[indexOfBit(b)];
        return timesI(amps[index(w)], bra.character(y).k + at(w).k + 2 * signalParity(y & q.z));
      }
      // Multiply the linear factors (1+i^a t) with integer coefficients.
      let z = amps;
      for (const {n, mask} of cells) {
        const re = Array(n + 1).fill(0n), im = re.slice();
        re[0] = 1n;
        let j = 0;
        for (const b of _bits(mask)) {
          const i = indexOfBit(b), a = powers[i] + 2 * signalParity(basis[i] & q.z), s = a & 2 ? -1n : 1n;
          for (let k = ++j; k > 0; --k) {
            re[k] += s * (a & 1 ? -im[k - 1] : re[k - 1]);
            im[k] += s * (a & 1 ? re[k - 1] : im[k - 1]);
          }
        }
        const coef = re.map((x, k) => {
          const h = Math.max(0, Math.max(bitLength(x), bitLength(im[k])) - 52);
          return phaseScalar(ratio(x, bit(h)), ratio(im[k], bit(h)), h);
        });
        const a = [];
        for (let j = 0; j < z.length; j += n + 1) {
          let value = czero;
          for (let k = 0; k <= n; ++k) value = phaseAdd(value, phaseMul(coef[k], z[j + k]));
          a.push(value);
        }
        z = a;
      }
      return z[0];
    }
    return {
      resolve,
      projected: 0,
      momentCount: size,
      symmetric: cells.length === 1,
      momentShape: Object.freeze(cells.map(c => c.n + 1)),
      weights: {masks, pattern},
      coefficientBits: 64,
      work: size * (r + cells.length) * (2 * layers.length + 1)
    };
  }

  // The projected evolution agrees through degree two. A missing cubic
  // monomial must leave the chart on its third pulse, so its final
  // coefficient lies in the orthogonal complement. Contract those
  // terms directly against the Clifford bra and normalize once.
  function spinorCubic(pulses, basis, bra, domain, storageBytes) {
    const terms = pulses.filter(p => p.x && p.s);
    const m = terms.length;
    // The common product of cosines and three tangents give precisely
    // the paths with three sine factors. The common factor cancels
    // against the normalization of the retained coefficients.
    const weights = Float64Array.from(terms, t => t.s / t.c);
    const members = new Map(), runs = new Map();
    const chars = terms.map((p, i) => {
      let y = 0n;
      for (const b of _bits(p.x)) y ^= basis[indexOfBit(b)];
      if (!runs.has(p.x)) runs.set(p.x, []);
      const same = runs.get(p.x);
      same.push(i);
      const {k, z, sign, tag} = bra.character(y);
      if (!members.has(sign)) members.set(sign, []);
      members.get(sign).push(i);
      return {y, k: k + Number(p.imag), z, sign, same, tag};
    });
    const phases = terms.map((p, j) => {
      const t = new Int8Array(j);
      for (let i = 0; i < j; ++i) {
        const b = signalParity(terms[i].x & p.z) ^ signalParity(chars[i].y & chars[j].z);
        t[i] = 2 * b;
      }
      return t;
    });
    // A membership bit is optional. If the cache would be larger
    // than the retained coefficients, recompute the same XOR check
    // during readout. This choice cannot affect a numerical result.
    const pairs = j => j * (j - 1) / 2;
    let bytes = 0;
    for (let k = 0; k < m; k++) bytes += 4 * Math.ceil(pairs(k) / 32);
    const cache = bytes <= storageBytes;
    const entries = [];
    const a0 = Int8Array.from(chars, t => t.k), tags = Int32Array.from(chars, t => t.tag);
    const x = Int32Array.from(terms, t => domain.low(t.x)), y = Int32Array.from(terms, t => domain.high(t.x));
    // Every endpoint with two different triples of masks has
    // already been included by spinorReturns. The only possible
    // interference outside is between occurrences of the same
    // three masks at different times. Sum them before squaring.
    const paired = (i, j) => i < j ? phases[j][i] : phases[i][j];
    function normOf(a, b, c) {
      let re = 0, im = 0;
      for (const i of a)
        for (const j of b)
          for (const k of c) {
            const p = (a0[i] + a0[j] + a0[k] + paired(i, j) + paired(j, k) + paired(i, k)) & 3;
            const w = (p & 2 ? -1 : 1) * weights[i] * weights[j] * weights[k];
            if (p & 1)
              im += w;
            else
              re += w;
          }
      return re * re + im * im;
    }
    function prepare(progress) {
      let norm = 0;
      for (let k = 2; k < m; ++k) {
        if (progress && !(k % 8)) progress((k / m) ** 3);
        const row = cache ? entries[k] = new Uint32Array(Math.ceil(pairs(k) / 32)) : null;
        const c = chars[k].same;
        let subtotal = 0;
        for (let j = 1; j < k; ++j) {
          const l = x[j] ^ x[k], r = y[j] ^ y[k], offset = pairs(j);
          const b = chars[j].same;
          const first = b[0] === j && c[0] === k;
          const repeat = b.length > 1 || c.length > 1;
          const w = weights[j] * weights[k];
          let sum = 0;
          for (let i = 0; i < j; ++i) {
            if (domain.possible(l ^ x[i], r ^ y[i]) && domain.contains(terms[i].x ^ terms[j].x ^ terms[k].x))
              continue;
            const d = offset + i;
            if (row) row[Math.floor(d / 32)] |= 1 << d;
            const a = chars[i].same;
            if (!first || a[0] !== i) continue;
            if (repeat || a.length > 1)
              subtotal += normOf(a, b, c);
            else
              sum += weights[i] * weights[i];
          }
          subtotal += w * w * sum;
        }
        norm += subtotal;
      }
      return norm;
    }
    function correct(q, re, im, progress, scale, base) {
      const v = Float64Array.from(chars, (t, i) => signalParity(t.y & q.z) ? -weights[i] : weights[i]);
      const u = new Float64Array(4), end = bra.end;
      let a = 0, b = 0;
      for (let k = 2; k < m; ++k) {
        if (progress && !(k % 16)) progress((k / m) ** 3);
        const h = chars[k].sign ^ q.sign, row = entries[k];
        for (let j = 1; j < k; ++j) {
          const list = members.get(chars[j].sign ^ h);
          if (!list) continue;
          u.fill(0);
          const offset = pairs(j), cycle = a0[j] + a0[k] + phases[k][j];
          const low = x[j] ^ x[k], high = y[j] ^ y[k], id = tags[j] ^ tags[k] ^ q.tag;
          for (let l = 0; l < list.length && list[l] < j; ++l) {
            const i = list[l];
            const d = offset + i;
            if (row) {
              if (!(row[Math.floor(d / 32)] & (1 << d))) continue;
            } else if (
                domain.possible(low ^ x[i], high ^ y[i]) &&
                domain.contains(terms[i].x ^ terms[j].x ^ terms[k].x))
              continue;
            const phase = (cycle + a0[i] + phases[k][i] + phases[j][i]) & 3;
            const tag = id ^ tags[i], slot = 2 * (tag & bra.mask),
                  w = parity32(tag & (tag >>> bra.turns)) ? -v[i] : v[i];
            u[phase] += w * end[slot];
            u[(phase + 1) & 3] += w * end[slot + 1];
          }
          a += v[j] * v[k] * (u[0] - u[2]);
          b += v[j] * v[k] * (u[1] - u[3]);
        }
      }
      return phaseScalar(scale * (re + base * a), scale * (im + base * b));
    }
    return {prepare, correct, count: m * (m - 1) * (m - 2) / 6, bytes: cache ? bytes : 0};
  }

  // Equal check values partition each chart into affine translates
  // of one kernel. An address selects a character on each translate.
  // Transform rows once and transform a column group only on demand.
  function spinorCharacters(chart, terms, transformable = true) {
    const groups = new Map();
    terms.forEach((t, i) => {
      const v = groups.get(t.sign);
      if (v)
        v.push(i);
      else
        groups.set(t.sign, [i]);
    });
    if (!transformable) return {groups};
    const width = terms.length, zero = groups.get(0n), count = zero.length;
    if (count < 2 || (count & (count - 1))) return {groups};
    for (const js of groups.values()) {
      if (js.length !== count) return {groups};
      js.sort((a, b) => compare(chart.forms[a], chart.forms[b]));
    }
    // In numerical order the kernel directions at powers of two
    // generate all other positions by XOR. Verify this on the labels
    // themselves so a partially occupied chart also remains safe.
    const dirs = [], index = new Uint32Array(width), tmp = new Float64Array(2 * width);
    let p = 0;
    for (const js of groups.values()) {
      for (let bit = 1; bit < count; bit *= 2) {
        const t = chart.forms[zero[bit]];
        for (let j = 0; j < bit; j++)
          if ((chart.forms[js[j]] ^ t) !== chart.forms[js[bit + j]]) return {groups};
      }
      for (const j of js) index[j] = p++;
    }
    for (let k = 1; k < count; k *= 2) dirs.push(terms[zero[k]].y);
    function transform(length) {
      // Each butterfly adds two terms of equal depth.
      for (let d = 1; d < count; d *= 2) {
        for (let start = 0; start < length; start += 2 * d) {
          const end = 2 * (start + d);
          for (let i = 2 * start; i < end; ++i) {
            const a = tmp[i], b = tmp[i + 2 * d];
            tmp[i] = a + b;
            tmp[i + 2 * d] = a - b;
          }
        }
      }
    }
    function encode(row) {
      transform(width);
      row.set(tmp);
    }
    function encodeColumn(matrix, rows, j) {
      for (let i = 0; i < count; i++) {
        const v = matrix[rows[i]];
        tmp[2 * i] = v[2 * j];
        tmp[2 * i + 1] = v[2 * j + 1];
      }
      transform(count);
      for (let i = 0; i < count; i++) {
        const v = matrix[rows[i]];
        v[2 * j] = tmp[2 * i];
        v[2 * j + 1] = tmp[2 * i + 1];
      }
    }
    function column(q) {
      let j = 0;
      for (let k = 0; k < dirs.length; ++k) j += signalParity(q.z & dirs[k]) * 2 ** k;
      return j;
    }
    return {groups, index, tmp, encode, encodeColumn, column};
  }

  // A tag packs one index and at most one sign per pivot in a
  // single 32-bit word. A complete leg always fits. The terminal
  // row can also use the space of a square of padded pulse indices.
  function spinorTagCapacity(bra) { return Math.max(16, 32 - bra.checks.length); }
  function spinorTerminalLimit(bra, n) {
    return Math.min(spinorTagCapacity(bra), 2 * SPINOR_LEG, 2 * Math.floor(Math.log2(n + 1)));
  }

  // Independent signs determine the size of the terminal row.
  // A repeated Pauli direction uses an XOR of the
  // same signs even if there are intervening noncommuting rotations.
  function spinorTerminalPlan(basis, pulses, bra, gates) {
    const n = pulses.length, width = BigInt(basis.length), limit = spinorTerminalLimit(bra, n);
    const cut = Math.max(0, n - limit);
    if (spinorLayout(pulses[cut - 1]?.live || 0, gates).closed)
      return {basis, head: pulses.slice(0, cut), tail: pulses.slice(cut), ordered: pulses};
    const selected = new Uint8Array(n), pivots = new Map();
    // Pull a turn through the remainder only when it commutes with
    // every crossed generator. Prefer full eighth turns to cancellations.
    for (let pass = 0; pass < 2; ++pass) {
      const pending = [];
      for (let i = n - 1; i >= 0; --i) {
        if (selected[i]) continue;
        const step = pulses[i];
        if ((!pass && Math.abs(step.angle) < Math.PI / 16) ||
            pending.some(t => signalParity((t.z & step.x) ^ (t.x & step.z)))) {
          pending.push(step);
          continue;
        }
        let v = step.x | (step.z << width);
        while (v) {
          const u = pivots.get(v & -v);
          if (!u) break;
          v ^= u;
        }
        if (v && pivots.size === limit) {
          pending.push(step);
          continue;
        }
        if (v) pivots.set(v & -v, v);
        selected[i] = 1;
      }
    }
    const head = [], tail = [];
    for (let j = 0; j < n; ++j) (selected[j] ? tail : head).push(pulses[j]);
    const ordered = head.concat(tail);
    // Moving generators to the end may have freed an earlier axis.
    // Recompute coordinates so that the prefix is still a closed span.
    if (ordered.some((t, j) => t !== pulses[j])) {
      const axes = spinorCoordinates(ordered, ordered);
      basis = axes.map(v => {
        let a = 0n;
        for (const b of _bits(v)) a ^= basis[indexOfBit(b)];
        return a;
      });
    }
    return {basis, head, tail, ordered};
  }

  // If another commuting rotation becomes active, its sine term
  // translates the existing measurement row. Retain its original
  // coordinate in the chart, including when its angle vanishes.
  function spinorReadoutShifts(basis, bra, steps) {
    const all = basis.reduce((a, b) => a | b, 0n);
    const space = spinorSpan(_bits(all), v => {
      let z = 0n;
      for (let j = 0; j < basis.length; ++j)
        if (basis[j] & v) z |= bit(j);
      return z;
    });
    const terms = [{y: 0n, z: 0n, tag: 0, k: 0, factor: 1}];
    for (const step of steps) {
      let y = 0n;
      for (const b of _bits(step.x)) y ^= basis[indexOfBit(b)];
      const mark = bra.character(y), z = space.reduce(step.z, 0n).w ^ mark.z;
      const length = terms.length;
      for (let j = 0; j < length; ++j) {
        const t = terms[j];
        const k = t.k + mark.k + Number(step.imag) + 2 * signalParity(z & t.y);
        terms.push({y: y ^ t.y, z: z ^ t.z, tag: mark.tag ^ t.tag, k: k & 3, factor: t.factor * step.s});
        t.factor *= step.c;
      }
    }
    for (const term of terms) {
      const [a, b] = spinorEighth(2 * term.k);
      term.scalar = phaseScalar(term.factor * a, term.factor * b);
    }
    return terms;
  }

  // Carry a terminal group of rotations all the way to the readout,
  // even when a rotated coefficient would leave the retained space.
  // Write the row as i^Q times a function of parity checks and signs.
  // A Pauli permutes these signs by XOR, so a single signed rotation
  // of that function is exact simultaneously at every address.
  function spinorTerminal(basis, pulses, bra) {
    const axes = [], pivots = [];
    const width = BigInt(basis.length), independent = new Map(), operations = [];
    // Coordinates in the column space of the output checks, plus
    // a remainder that none of these rotations can change.
    function syndrome(sign) {
      let code = 0;
      for (const t of pivots) {
        if (sign & t.bit) {
          sign ^= t.mask;
          code ^= t.code;
        }
      }
      return {sign, code};
    }
    for (let j = pulses.length - 1; j >= 0; --j) {
      const step = pulses[j];
      let y = 0n;
      for (const b of _bits(step.x)) y ^= basis[indexOfBit(b)];
      const char = bra.character(y);
      let v = step.x | (step.z << width), signs = 0;
      while (v) {
        const p = v & -v, d = independent.get(p);
        if (!d) {
          const row = syndrome(char.sign);
          const pivot = row.sign ? 1 << pivots.length : 0;
          if (pivot) pivots.push({bit: row.sign & -row.sign, mask: row.sign, code: row.code ^ pivot});
          const label = 1 << axes.length;
          independent.set(p, {v, signs: signs ^ label});
          axes.push({y, step, pivot, check: row.code});
          signs = label;
          break;
        }
        v ^= d.v;
        signs ^= d.signs;
      }
      operations.push({step, char, signs});
    }
    const k = axes.length, n = 2 ** k, mask = n - 1;
    let free = pivots.length;
    for (const a of axes) a.slot = a.pivot ? 0 : 1 << free++;
    const space = spinorSpan(basis.map((_, i) => bit(i)), v => basis[indexOfBit(v)]);
    // If A contains the syndrome columns, translating pulse signs
    // by A^T b multiplies a row with check s by (-1)^(b.s).
    // Eliminate the pivot signs. Only k bits index the row, even
    // when a change of Clifford frame adds or removes a check.
    function tag(c, x, pulse) {
      const {sign, code} = syndrome(c.sign);
      let id = code, b = 0;
      for (const a of axes)
        if (signalParity((a.y & c.z) ^ (pulse && pulse.j > a.step.j ? pulse.z & a.step.x : a.step.z & x))) {
          b |= a.pivot;
          id |= a.slot;
        }
      for (const a of axes)
        if (a.slot && parity32(b & a.check)) id ^= a.slot;
      return {...c, tag: id | (b << k), sign};
    }
    const row = new Float64Array(2 * n);
    let length = 1 << pivots.length;
    row[0] = 1;
    for (const {step, char, signs} of operations) {
      let slot = 0;
      for (let j = 0; j < axes.length; ++j)
        if (signs & (1 << j)) slot ^= axes[j].slot;
      const d = tag(char, step.x).tag, move = d & (length - 1);
      const p = (char.k + Number(step.imag)) & 3;
      const t = ((p >> 1) ^ parity32(d & (d >>> k))) ? -step.s : step.s;
      const neg = slot ^ (d >>> k);
      if (slot >= length) {
        // Before a new independent sign enters, both of its values
        // select the same row. Write the shifted contribution into
        // the unused half and form the two signed combinations.
        for (let h = 0; h < length; ++h) {
          const a = 2 * (h + length), b = 2 * (h ^ move);
          const s = parity32(h & neg) ? -t : t;
          row[a] = s * (p & 1 ? -row[b + 1] : row[b]);
          row[a + 1] = s * (p & 1 ? row[b] : row[b + 1]);
        }
        for (let a = 0; a < 2 * length; ++a) {
          const b = a + 2 * length, u = step.c * row[a], v = row[b];
          row[a] = u + v;
          row[b] = u - v;
        }
        length *= 2;
      } else {
        // A check or a dependent direction acts on disjoint pairs.
        const reverse = parity32(move & neg) ? -1 : 1;
        for (let h = 0; h < length; ++h) {
          const a = 2 * h, b = 2 * (h ^ move);
          if (b < a) continue;
          const s = parity32(h & neg) ? -t : t;
          const x = row[a], y = row[a + 1], u = row[b], v = row[b + 1];
          row[a] = step.c * x + s * (p & 1 ? -v : u);
          row[a + 1] = step.c * y + s * (p & 1 ? u : v);
          if (b !== a) {
            row[b] = step.c * u + reverse * s * (p & 1 ? -y : x);
            row[b + 1] = step.c * v + reverse * s * (p & 1 ? x : y);
          }
        }
      }
    }
    let max = 0;
    for (let i = 0; i < row.length; i += 2) max = Math.max(max, row[i] * row[i] + row[i + 1] * row[i + 1]);
    return {
      checks: bra.checks,
      height: Math.min(1, bra.height * Math.sqrt(max)),
      character: y => tag(bra.character(y), space.reduce(y, 0n).w),
      read: b => tag(bra.read(b), 0n),
      output: q => tag(q, 0n),
      insertion: (t, y) => tag(bra.character(y), t.x, t),
      end: row,
      mask,
      turns: k,
      active: operations.length
    };
  }

  // A weak rotation can open a new axis. Keep the entire span
  // of the stronger rotations on one leg if doing so improves the
  // error bound. The other leg holds cosets of that span. Every
  // strong rotation stays within a coset, and every weak sine
  // factor moves a whole coset to another one. Thus all paths up
  // to the stated weak order are retained, including arbitrarily
  // many strong rotations.
  function spinorStrong(basis, pulses) {
    const rank = basis.length, max = SPINOR_LEG;
    const moved = pulses.map(t => ({...t}));
    const ordered = moved.slice().sort((a, b) => Math.abs(b.angle) - Math.abs(a.angle));
    const axes = spinorCoordinates(moved, ordered);
    const strength = moved.reduce((s, t) => s + Math.abs(t.angle), 0);
    let error = Math.min(1, Math.exp(strength) * strength ** 4 / 24), chosen;
    // A full leg for each distinct weak flip suffices at first
    // order. Include second order when it fits the same space.
    const room = (moved.length + 1) * 2 ** max;
    for (let j = 0; j < ordered.length; ++j) {
      const split = ordered[j].live;
      if (split > max) break;
      if (!split || Math.abs(ordered[j].angle) === Math.abs(ordered[j + 1]?.angle)) continue;
      const cut = BigInt(split), width = 2 ** split;
      let outside = 0;
      const set = new Set([0n]);
      for (const t of moved) {
        const x = t.x >> cut;
        if (x) {
          set.add(x);
          outside += Math.abs(t.angle);
        }
      }
      const growth = Math.exp(outside);
      const take = (order, forms, bound) => {
        if (bound >= error || forms.size * width > room) return;
        chosen = {
          rank,
          split,
          degree: Math.floor(split / 2),
          closed: false,
          order,
          cosets: Array.from(forms),
          bound,
          growth
        };
        error = bound;
      };
      take(1, set, growth * outside ** 2 / 2);
      const bound = growth * outside ** 3 / 6;
      if (bound >= error) continue;
      const forms = Array.from(set);
      outer: for (let k = 2; k < forms.length; ++k) for (let i = 1; i < k; ++i) {
        set.add(forms[i] ^ forms[k]);
        if (set.size * width > room) break outer;
      }
      take(2, set, bound);
    }
    if (!chosen) return;
    const columns = axes.map(v => {
      let a = 0n;
      for (const b of _bits(v)) a ^= basis[indexOfBit(b)];
      return a;
    });
    return {pulses: moved, basis: columns, layout: chosen};
  }

  // A crossing phase is a bilinear form between the two
  // groups. Its rank with the boundary checks determines the
  // number of independent signs needed in the final sum. Search
  // over exchanges of two axes. The original gate order still
  // determines every sign, regardless of the partition.
  function spinorStrongPartition(strong, split, physical, bra, path, keys) {
    const size = strong.length - split;
    let leading = strong.slice(0, split), right = strong.slice(split);
    if (size > 1) {
      const n = strong.length, offset = BigInt(n), high = -1n << offset;
      const checks = [], rows = strong.map((p, i) => {
        const y = physical(p), c = bra.character(y);
        for (const b of _bits(c.sign)) {
          const j = indexOfBit(b);
          checks[j] = (checks[j] || 0n) | keys[i];
        }
        return {y, mark: c.z, bits: c.sign << offset};
      });
      for (let i = 0; i < n; ++i)
        for (let j = 0; j < i; ++j) {
          if (path(strong[i], strong[j]) ^ signalParity(rows[i].y & rows[j].mark)) {
            rows[i].bits |= keys[j];
            rows[j].bits |= keys[i];
          }
        }
      const order = strong.map((_, i) => i), basis = new Map();
      let mask = high | (keys[split] - 1n);
      function cost() {
        basis.clear();
        for (let j = split; j < n + checks.length; ++j) {
          let v = mask & (j < n ? rows[order[j]].bits : checks[j - n] || 0n);
          while (v) {
            const b = v & -v, d = basis.get(b);
            if (!d) {
              basis.set(b, v);
              break;
            }
            v ^= d;
          }
        }
        return basis.size;
      }
      let seed = 1;
      function random() {
        seed = (Math.imul(1664525, seed) + 1013904223) >>> 0;
        return seed / 4294967296;
      }
      let current = cost(), best = current, take = mask;
      const period = 12 * split * size;
      for (let k = 1; k <= 2 * n * split * size && best; k++) {
        const i = Math.floor(random() * split), j = split + Math.floor(random() * size);
        const changed = keys[order[i]] ^ keys[order[j]];
        mask ^= changed;
        [order[i], order[j]] = [order[j], order[i]];
        const value = cost();
        if (value < best) {
          best = value;
          take = mask;
        }
        if (value <= current || random() < n ** (-(value - current) * (1 + 2 * (k % period) / period)))
          current = value;
        else {
          mask ^= changed;
          [order[i], order[j]] = [order[j], order[i]];
        }
      }
      leading = strong.filter((_, i) => take & keys[i]);
      right = strong.filter((_, i) => !(take & keys[i]));
    }
    return {leading, right};
  }

  // Bound the omitted responses before allocating either chart.
  function spinorWeakOrder(weak, coordinates, cols, work) {
    const n = weak.length;
    // Keep second order if the readout and the within-coset overlap
    // sums fit the same polynomial work as a full leg per rotation.
    const pairCost = (1 + n * (n + 1) / 2) * cols;
    function secondOrder() {
      if (pairCost > work) return false;
      const counts = new Map([[0n, 1]]);
      let cost = pairCost;
      function count(v) {
        const m = counts.get(v) || 0;
        counts.set(v, m + 1);
        cost += m;
      }
      for (let j = 0; j < n; ++j) {
        const a = coordinates[j].v;
        count(a);
        for (let i = 0; i < j; ++i) count(a ^ coordinates[i].v);
        if (cost > work) return false;
      }
      return true;
    }
    const order = n > 1 && secondOrder() ? 2 : 1;
    // Group discarded terms by the position of their first omitted
    // sine. The suffix after that sine is unitary. Before it, terms
    // in different cosets of the strong span are orthogonal.
    const masses = new Map();
    let bound = 0, power = 0, kept = 1;
    function include(key, weight) {
      const prev = masses.get(key) || 0;
      masses.set(key, prev + weight);
      power += weight * (2 * prev + weight);
    }
    for (let j = 0; j < n; ++j) {
      const t = weak[j], v = coordinates[j].v;
      bound += kept * Math.abs(t.s) * Math.sqrt(power);
      if (bound >= 1) return;
      kept *= t.c;
      const a = Math.abs(t.s / t.c);
      if (order === 1)
        include(v, a);
      else
        for (let i = 0; i < j; ++i) include(v ^ coordinates[i].v, a * Math.abs(weak[i].s / weak[i].c));
    }
    return {order, bound};
  }

  // Strong choices b have coefficients i^Q(b) times a product of
  // cosines and sines. For a pair of insertions, their overlap is
  // zero outside the same translate of the strong flip space. In
  // that space the difference of Q at b and b+d is linear in b,
  // so the overlap factors into one two-term sum per strong axis.
  function spinorWeakCoefficients(strong, weak, order, coordinates, keys, path, char, cross) {
    const n = weak.length;
    const B = strong.map(
        (p, i) => strong.reduce((v, t, j) => v | ((i === j ? p.imag : path(t, p)) ? keys[j] : 0n), 0n));
    const normTerms = new Map(), responses = [];
    let squared = 0, compensation = 0;
    // Each axis contributes 1, cos(2t), sin(2t), or zero. Tabulate
    // eight axes at a time so every overlap uses a few lookups.
    function products(mask) {
      const rows = [];
      for (let j = 0; j < strong.length; j += 8) {
        const a = new Float64Array(256);
        a[0] = 1;
        for (let k = j; k < Math.min(strong.length, j + 8); ++k) {
          const {c, s} = strong[k], w = mask ? 2 * c * s : c * c - s * s;
          const b = 1 << (k - j);
          for (let i = 0; i < b; ++i) a[i + b] = w * a[i];
        }
        rows.push(a);
      }
      return rows;
    }
    const co = products(false), si = products(true);
    function record(u) {
      const {v, coord, signs, weight, imag} = u;
      responses.push({sign: u.sign, tag: u.tag, mask: u.mask, y: u.y, phase: u.phase, weight});
      // Express all choices in this coset at the same coordinates.
      // Q(b+d) = Q(b)+Q(d)+2 b.Bd. The common Q(b) cancels.
      let h = imag + 2 * signalParity(signs & coord), s = signs;
      for (const b of _bits(coord)) {
        const i = indexOfBit(b);
        h += Number(strong[i].imag) + 2 * signalParity(B[i] & coord & (b - 1n));
        s ^= B[i];
      }
      const key = (v << 1n) | BigInt(h & 1);
      let list = normTerms.get(key);
      if (!list) normTerms.set(key, list = []);
      const x = Number(coord & 0xffffffffn) | 0, y = Number(coord >> 32n) | 0;
      const a = Number(s & 0xffffffffn) | 0, b = Number(s >> 32n) | 0, t = (h & 2) ? -weight : weight;
      let sum = 0;
      for (const p of list) {
        let d = x ^ p.x, e = y ^ p.y, f = a ^ p.a, g = b ^ p.b;
        if ((d & f) | (e & g)) continue;
        let value = parity32((x & f) ^ (y & g)) ? -p.t : p.t;
        for (let i = 0; d | f; ++i, d >>>= 8, f >>>= 8) value *= si[i][d & 255] * co[i][f & 255];
        for (let i = 4; e | g; ++i, e >>>= 8, g >>>= 8) value *= si[i][e & 255] * co[i][g & 255];
        sum += value;
      }
      const diff = t * (t + 2 * sum) - compensation, total = squared + diff;
      compensation = (total - squared) - diff;
      squared = total;
      list.push({x, y, a, b, t});
    }
    record({v: 0n, coord: 0n, signs: 0n, imag: 0, sign: 0n, tag: 0, mask: 0, y: 0n, phase: 0, weight: 1});
    const single = weak.map((t, j) => {
      const u = char(t);
      const signs = strong.reduce((b, p, j) => b | (path(t, p) ? keys[j] : 0n), 0n);
      return {...u, ...coordinates[j], signs, imag: Number(t.imag), weight: t.s / t.c, mask: cross(u)};
    });
    for (let j = 0; j < n; ++j) {
      const a = single[j];
      record(a);
      if (order === 2)
        for (let i = 0; i < j; ++i) {
          const b = single[i], sgn = path(a, b);
          record({
            v: a.v ^ b.v,
            coord: a.coord ^ b.coord,
            signs: a.signs ^ b.signs,
            imag: a.imag + b.imag + 2 * sgn,
            sign: a.sign ^ b.sign,
            tag: a.tag ^ b.tag,
            mask: a.mask ^ b.mask,
            y: a.y ^ b.y,
            phase: a.phase + b.phase + 2 * (sgn ^ signalParity(a.mark & b.y)),
            weight: a.weight * b.weight
          });
        }
    }
    const scale = 1 / Math.sqrt(squared);
    return {responses, scale};
  }

  // A right label contributes a shift in the left table, plus
  // remaining checks. Move its sign-only bits into the row phase.
  // Sum along the kernel by a Walsh transform once. A query then
  // only visits the independent shifts.
  function spinorWeakReadout(left, R, cross, responses, scale) {
    const size = R.length, cols = 2 ** size;
    const mask = left.mask, shift = left.turns;
    const pivots = new Map(), kernel = [];
    for (let j = 0; j < size; ++j) {
      let v = (R[j].sign << 32n) | BigInt(R[j].tag & mask), label = 1 << j;
      while (v) {
        const q = bitLength(v) - 1, prev = pivots.get(q);
        if (!prev) {
          pivots.set(q, {v, label});
          break;
        }
        v ^= prev.v;
        label ^= prev.label;
      }
      if (!v) kernel.push(label);
    }
    const pivot = Array.from(pivots.keys()).sort((a, b) => a - b),
          axes = pivot.map(j => pivots.get(j).label).concat(kernel);
    const rank = pivot.filter(j => j < 32).length, count = 2 ** rank;
    // Give the independent shifts the low bits on both sides. Each
    // final sum then reads one contiguous block from each chart.
    const columns = pivot.slice(0, rank).map(j => Number(pivots.get(j).v));
    for (let j = 0; j < shift; ++j)
      if (!pivots.has(j)) columns.push(1 << j);
    const byPivot = new Int32Array(shift);
    columns.forEach((t, j) => byPivot[31 - Math.clz32(t)] = j);
    function column(x) {
      let value = 0;
      while (x) {
        const i = byPivot[31 - Math.clz32(x)];
        x ^= columns[i];
        value |= 1 << i;
      }
      return value;
    }
    function align(table) {
      if (columns.every((t, i) => t === (1 << i))) return table;
      let x = 0;
      const delta = columns.map(t => x ^= t), out = new Float64Array(table.length);
      x = 0;
      for (let i = 0; i < table.length / 2; ++i) {
        if (i) x ^= delta[31 - Math.clz32(i & -i)];
        out[2 * i] = table[2 * x];
        out[2 * i + 1] = table[2 * x + 1];
      }
      return out;
    }
    let height = left.height;
    function rightRow() {
      const row = new Float64Array(2 * cols);
      row[0] = 1;
      for (let j = 0; j < R.length; ++j) {
        const p = R[j], base = 1 << j, z = cross(p), phase = p.phase;
        height *= Math.abs(p.c) + Math.abs(p.s);
        for (let i = 0; i < base; ++i) {
          const a = 2 * i, b = 2 * (i + base);
          const u = row[a], v = row[a + 1], t = (parity32(i & z) ^ (phase >> 1 & 1)) ? -p.s : p.s;
          row[a] = p.c * u;
          row[a + 1] = p.c * v;
          row[b] = t * (phase & 1 ? -v : u);
          row[b + 1] = t * (phase & 1 ? u : v);
        }
      }
      const table = new Float64Array(2 * cols);
      let x = 0, t = 0;
      const changes = axes.map(f => {
        x ^= f;
        for (let i = 0; i < size; ++i)
          if (f & (1 << i)) t ^= R[i].tag;
        return {x, t};
      });
      x = t = 0;
      for (let i = 0; i < cols; ++i) {
        if (i) {
          const d = changes[31 - Math.clz32(i & -i)];
          x ^= d.x;
          t ^= d.t;
        }
        const s = parity32(t & (t >>> shift)) ? -1 : 1;
        table[2 * i] = s * row[2 * x];
        table[2 * i + 1] = s * row[2 * x + 1];
      }
      for (let h = 2 ** pivot.length; h < cols; h *= 2) {
        for (let i = 0; i < 2 * cols; i += 4 * h)
          for (let k = i; k < i + 2 * h; ++k) {
            const p = table[k], q = table[k + 2 * h];
            table[k] = p + q;
            table[k + 2 * h] = p - q;
          }
      }
      return table;
    }
    const row = rightRow(), end = align(left.end);
    left.end = end;
    function resolve(q, progress) {
      q = left.output(q);
      let re = 0, im = 0, m = 0;
      for (let j = 0; j < R.length; ++j)
        if (signalParity(R[j].y & q.z)) m |= 1 << j;
      for (let k = 0; k < responses.length; ++k) {
        if (progress) progress(k / responses.length);
        const t = responses[k], id = t.tag ^ q.tag;
        let h = (q.sign ^ t.sign) << 32n, neg = t.mask ^ m, at = 0;
        for (let i = pivot.length - 1; i >= rank; --i) {
          if (h & bit(pivot[i])) {
            h ^= pivots.get(pivot[i]).v;
            at |= 1 << i;
          }
        }
        if (h >> 32n) continue;
        const offset = column((id & mask) ^ Number(h));
        for (let j = 0; j < size; ++j) {
          const a = R[j].tag;
          if (parity32(((id >>> shift) & a) ^ ((a >>> shift) & id))) neg ^= 1 << j;
        }
        let target = 0;
        for (let j = 0; j < size; ++j)
          if (parity32(axes[j] & neg)) target |= 1 << j;
        const start = 2 * (at | (target & -(2 ** pivot.length)));
        let r = 0, b = 0;
        for (let a = 0; a < count; a += 128) {
          const stop = Math.min(count, a + 128);
          let u = 0, v = 0;
          for (let i = a; i < stop; ++i) {
            const slot = 2 * (offset ^ i), p = start + 2 * i;
            const sign = parity32(i & target) ? -1 : 1;
            const f = end[slot], g = end[slot + 1], x = sign * row[p], y = sign * row[p + 1];
            u += f * x - g * y;
            v += f * y + g * x;
          }
          r += u;
          b += v;
        }
        const z =
            (signalParity(q.z & t.y) ^ parity32((at & target) ^ (id & (id >>> shift))) ^ (t.phase >> 1 & 1)) ?
            -t.weight :
            t.weight;
        re += z * (t.phase & 1 ? -b : r);
        im += z * (t.phase & 1 ? r : b);
      }
      return phaseScalar(re * scale, im * scale);
    }
    return {
      resolve,
      height,
      rank,
      work: count * responses.length + cols * (1 + kernel.length) + left.end.length
    };
  }

  // A large independent set of strong rotations need not be copied
  // for every weak perturbation. Keep their signed response in two
  // charts. A weak insertion changes their characters and the output
  // checks, preserving its location even between noncommuting turns.
  function spinorWeakResponse(basis, steps, bra, gates) {
    const pulses = steps.filter(t => t.s).map((t, j) => ({...t, j}));
    const strong = pulses.filter(t => Math.abs(t.angle) >= Math.PI / 16);
    const weak = pulses.filter(t => Math.abs(t.angle) < Math.PI / 16);
    const W = weak.reduce((v, t) => v + Math.abs(t.angle), 0);
    // Store at most two signed gate indices per side. Strong
    // directions outside that representation use the ordinary
    // projected moments instead of expanding another binary axis.
    const bits = 2 * Math.min(SPINOR_LEG + 1, Math.floor(Math.log2(2 * gates)));
    const split = Math.min(strong.length, bits, spinorTagCapacity(bra));
    const size = strong.length - split;
    if (!weak.length || !strong.length || size > bits) return;
    const keys = strong.map((t, i) => bit(i));
    const span = spinorSpan(keys, v => strong[indexOfBit(v)].x);
    if (span.rank !== strong.length) return;

    const coordinates = weak.map(t => {
      let v = 0n, coord = 0n, rest = t.x;
      // Keep reducing after each missing pivot. The remainder must
      // identify the same coset for any representative of it.
      while (rest) {
        const r = span.reduce(rest, coord), b = r.v & -r.v;
        coord = r.w;
        v |= b;
        rest = r.v ^ b;
      }
      return {v, coord};
    });

    const cols = 2 ** size, n = weak.length;
    const choice = spinorWeakOrder(weak, coordinates, cols, 2 ** bits);
    if (!choice) return;
    const {order, bound} = choice;
    const path = (a, b) => signalParity(a.j > b.j ? a.z & b.x : b.z & a.x);
    function physical(t) {
      let y = 0n;
      for (const b of _bits(t.x)) y ^= basis[indexOfBit(b)];
      return y;
    }
    const {leading, right} = spinorStrongPartition(strong, split, physical, bra, path, keys);
    const left = spinorTerminal(basis, leading, bra);
    const char = t => {
      const y = physical(t), c = left.insertion(t, y);
      return {...t, y, phase: c.k + Number(t.imag), mark: c.z, sign: c.sign, tag: c.tag};
    };
    const R = right.map(char);
    function cross(p) {
      let bits = 0;
      for (let j = 0; j < R.length; ++j) {
        const t = R[j];
        if (path(t, p) ^ signalParity(t.y & p.mark)) bits |= 1 << j;
      }
      return bits;
    }

    const {responses, scale} =
        spinorWeakCoefficients(strong, weak, order, coordinates, keys, path, char, cross);
    const {resolve, height, rank, work} = spinorWeakReadout(left, R, cross, responses, scale);
    const growth = Math.exp(W);
    const tail = growth * (order === 1 ? W * W / 2 : W * W * W / 6);
    const point = bound ?
        Math.min(2 * bound, tail * Math.min(1, height) + bound * Math.min(1, height * growth / (1 - bound))) :
        0;
    return {
      resolve,
      projected: n > order ? n : 0,
      error: 2 * bound,
      responseOrder: order,
      strongModes: strong.length,
      amplitudeErrorBound: point < 2 ? point : null,
      momentCount: cols + left.end.length / 2,
      coefficientBits: 64,
      responseShape: Object.freeze([left.end.length / 2, cols]),
      responseCount: responses.length,
      momentOrder: order,
      exchangeModes: rank,
      work
    };
  }

  function spinorGraded(basis, pulses, bra, layout, gates) {
    const {rank, split, degree, closed} = layout;
    const L = spinorChart(split, degree);
    const R = layout.cosets ? spinorChartIndex(layout.cosets) : spinorChart(rank - split, degree);
    const rows = L.forms.length, cols = R.forms.length;
    const matrix = [];
    const strength = pulses.reduce((sum, t) => sum + Math.abs(t.angle), 0);
    // The ordinary projection retains the signed pair endpoints.
    // For weak or sparse perturbations also cover third order when
    // its index set fits within the square of the signed gate count.
    const support = layout.support || pulses, m = support.length;
    const includeTriples =
        (strength < 1 || pulses.length < 2 * basis.length) && m * (m - 1) * (m - 2) / 6 <= (2 * gates) ** 2;
    const extra = closed || layout.cosets ?
        null :
        spinorPairOrder(L, R, split, support, basis, bra, matrix, includeTriples);
    const cut = BigInt(split), mask = bit(split) - 1n;
    if (layout.cosets && rank - split <= 64) R.incidence = spinorSparseIncidence(R.forms);
    let projected = 0, total = 0;
    for (const step of pulses) {
      step.rows = closed ? L.sizes[Math.min(step.live, split)] : rows;
      step.cols = closed ? R.sizes[Math.max(0, step.live - split)] : cols;
      step.cost = step.s ? step.rows * step.cols + (extra?.size || 0) : 0;
      total += step.cost;
      if (step.s && !closed && !layout.complete && (layout.cosets ? step.x >> cut : step.x)) ++projected;
    }

    // Each represented pair gets the signed rotation. On an open
    // chart we divide out the common cosine first. An unpaired
    // coordinate then retains exactly its cosine term.
    function turn(step) {
      const {x, z, s, rows, cols} = step;
      const fx = x & mask, fy = x >> cut;
      const outer = L.incidence(fx, z & mask, rows, true, 1);
      const inner = R.incidence(fy, z >> cut, cols, !fx, 2);
      for (let i = 0; i < outer.count; ++i)
        rotatePair(matrix[outer.from[i]], matrix[outer.to[i]], s * outer.signs[i], step, inner);
    }
    function rotatePair(a, b, h, {c, imag, x}, {from, to, signs, count}) {
      if (!x) {
        for (let k = 0; k < count; ++k) {
          const t = h * signs[k], l = a[2 * k], m = a[2 * k + 1];
          a[2 * k] = c * l - t * m;
          a[2 * k + 1] = c * m + t * l;
        }
        return;
      }
      if (imag) {
        for (let k = 0; k < count; ++k) {
          const p = from[k], q = to[k], t = h * signs[k];
          const x = a[p], y = a[p + 1], l = b[q], m = b[q + 1];
          a[p] = c * x - t * m;
          a[p + 1] = c * y + t * l;
          b[q] = c * l - t * y;
          b[q + 1] = c * m + t * x;
        }
      } else {
        for (let k = 0; k < count; ++k) {
          const p = from[k], q = to[k], t = h * signs[k];
          const x = a[p], y = a[p + 1], l = b[q], m = b[q + 1];
          a[p] = c * x - t * l;
          a[p + 1] = c * y - t * m;
          b[q] = c * l + t * x;
          b[q + 1] = c * m + t * y;
        }
      }
    }
    // The first missing product has three or four sines, or more
    // weak sines than the coset order. Since |sin(t)| <= |t|,
    // the exponential series bounds the omitted norm. Normalizing
    // changes the vector by at most the same amount once more.
    // For an individual address, use the largest entry of the
    // readout row or its norm on one complete coset.

    const growth = Math.exp(strength),
          tail = layout.bound ?? (includeTriples ? growth * strength ** 4 / 24 : growth * strength ** 3 / 6);
    const bytes = 2 * rows * cols * Float64Array.BYTES_PER_ELEMENT + 16 * (extra?.size || 0);
    const cubic = extra && includeTriples ? spinorCubic(pulses, basis, bra, extra, bytes) : null;
    const entry = layout.cosets ? Math.min(1, bra.height * Math.sqrt(rows)) : bra.height;
    const amplitudeBound =
        tail < 1 ? tail * (entry + Math.min(1, entry * (layout.growth ?? growth) / (1 - tail))) : Infinity;
    let scale = 1, base = 1;
    function coefficients() { return extra ? [...matrix, extra.values] : matrix; }
    function normSquared() {
      let sum = 0;
      for (const row of coefficients()) {
        for (let start = 0; start < row.length; start += 256) {
          const stop = Math.min(row.length, start + 256);
          let local = 0;
          for (let i = start; i < stop; i++) local += row[i] * row[i];
          sum += local;
        }
      }
      return sum;
    }
    let ready = false, left, right, groups, dual, vertical, converted;
    function prepare(progress) {
      if (ready) return;
      // A progress callback can interrupt preparation. A retry must
      // start at the vacuum even if part of the bank was rotated.
      if (matrix.length) {
        for (const row of matrix) row.fill(0);
        extra?.reset();
      }
      let done = 0;
      const work = total + rows * cols;
      let outside = 0;
      base = 1;
      while (matrix.length < rows) matrix.push(new Float64Array(2 * cols));
      if (cubic) {
        const update = progress;
        outside = cubic.prepare(update && (u => update(u / 2)));
        if (update) progress = u => update((u + 1) / 2);
      }
      matrix[0][0] = 1;
      let counter = 0;
      for (const step of pulses) {
        if (progress) progress(done / work);
        if (!step.s) continue;
        if (layout.single === step) {
          turn({...step, c: 0});
        } else if (!closed && !layout.unitary) {
          const op = {...step, c: 1, s: step.s / step.c};
          turn(op);
          extra?.turn(op);
          // Tangents avoid underflow in long products. Keep both
          // parts in the same units if the coefficients grow large.
          if ((++counter % 128) === 0) {
            const size = normSquared();
            if (size > 2 ** 96) {
              const adjust = 1 / Math.sqrt(size);
              for (const row of coefficients())
                for (let i = 0; i < row.length; i++) row[i] *= adjust;
              base *= adjust;
            }
          }
        } else
          turn(step);
        done += step.cost;
      }
      if (layout.single) matrix[0][0] += layout.single.c;
      if (!closed && !layout.unitary) scale = 1 / Math.sqrt(normSquared() + outside * base * base);
      // Split Q(y+b) into the fixed Q(y), the output Q(b), and two
      // linear characters. Apply Q(y) once for every later address.
      function terms(set, offset) {
        return set.forms.map(form => {
          let y = 0n;
          for (const b of _bits(form)) y ^= basis[offset + indexOfBit(b)];
          return {y, ...bra.character(y)};
        });
      }
      left = terms(L, 0);
      right = terms(R, split);
      const horizontal = spinorCharacters(R, right, !bra.end);
      groups = horizontal.groups;
      dual = horizontal.column && horizontal;
      if (dual && closed && !layout.unitary) {
        vertical = spinorCharacters(L, left);
        if (vertical.column) converted = new Uint8Array(vertical.groups.size * cols);
      }
      const powers = Int8Array.from(right, t => t.k),
            rhs = Uint32Array.from(R.forms, f => Number(f & 0xffffffffn));
      for (let i = 0; i < rows; ++i) {
        if (progress && !(i % 128)) progress((done + i * cols) / work);
        const row = matrix[i], t = left[i];
        let w = 0;
        if (rank - split <= 32)
          for (let k = 0; k < rank - split; ++k)
            if (signalParity(t.z & basis[split + k])) w |= 1 << k;
        for (let j = 0; j < cols; ++j) {
          const x = row[2 * j], y = row[2 * j + 1];
          const g = rank - split > 32 ? signalParity(t.z & right[j].y) : parity32(w & rhs[j]);
          const p = (t.k + powers[j] + g * 2) & 3;
          const a = p & 2 ? -1 : 1;
          const out = dual ? dual.tmp : row, pos = dual ? 2 * dual.index[j] : 2 * j;
          out[pos] = a * (p & 1 ? -y : x);
          out[pos + 1] = a * (p & 1 ? x : y);
        }
        if (dual) dual.encode(row);
      }
      if (extra) extra.phase();
      ready = true;
    }
    function resolve(q, progress) {
      const unit = rows * cols + (cubic?.count || 0);
      const share = ready ? 0 : (total + unit) / (total + 2 * unit);
      const grade = (1 - share) * rows * cols / unit;
      prepare(progress && ((u) => progress(u * share)));
      const signs =
          dual || layout.unitary ? null : Int8Array.from(right, t => signalParity(t.y & q.z) ? -1 : 1);
      const column = dual?.column(q);
      if (converted) {
        // An output selects one column per left parity class. Its
        // transform replaces just those disjoint cells in the chart.
        // Leave every other group untouched until a query uses it.
        const row = vertical.column(q);
        let re = 0, im = 0, offset = 0;
        for (const [sign, ids] of vertical.groups) {
          const start = offset;
          offset += cols;
          const js = groups.get(q.sign ^ sign);
          if (!js) continue;
          const j = dual.index[js[0]] + column;
          if (!converted[start + j]) {
            vertical.encodeColumn(matrix, ids, j);
            converted[start + j] = 1;
          }
          const v = matrix[ids[row]];
          const d = signalParity((left[ids[0]].y ^ right[js[0]].y) & q.z) ? -1 : 1;
          re += d * v[2 * j];
          im += d * v[2 * j + 1];
        }
        return phaseScalar(re, im);
      }
      let [re, im] = extra ? extra.evalAt(q) : [0, 0];
      for (let i = 0; i < rows; i++) {
        if (progress && !(i % 128)) progress(share + grade * i / rows);
        const t = left[i], v = matrix[i], js = groups.get(q.sign ^ t.sign);
        if (!js) continue;
        let l = 0, m = 0, base = t.y;
        if (dual) {
          const first = js[0], j = dual.index[first] + column;
          base ^= right[first].y;
          l = v[2 * j];
          m = v[2 * j + 1];
        } else {
          for (let a = 0; a < js.length; a++) {
            const j = js[a];
            const dir = layout.unitary ? (signalParity(right[j].y & q.z) ? -1 : 1) : signs[j];
            const p = dir * v[2 * j], r = dir * v[2 * j + 1];
            if (bra.end) {
              const tag = q.tag ^ t.tag ^ right[j].tag;
              const d = 2 * (tag & bra.mask), s = parity32(tag & (tag >>> bra.turns)) ? -1 : 1;
              const u = s * bra.end[d], w = s * bra.end[d + 1];
              l += u * p - w * r;
              m += w * p + u * r;
            } else {
              l += p;
              m += r;
            }
          }
        }
        const d = signalParity(base & q.z) ? -1 : 1;
        re += d * l;
        im += d * m;
      }
      if (cubic)
        return cubic.correct(
            q, re, im, progress && (u => progress(share + grade + (1 - share - grade) * u)), scale, base);
      return phaseScalar(scale * re, scale * im);
    }
    function peaks(k, decode) {
      if (!k) return [];
      prepare();
      const best = [];
      let min = 0;
      for (let i = 0; i < rows; ++i) {
        const v = matrix[i];
        for (let j = 0; j < cols; ++j) {
          const score = v[2 * j] ** 2 + v[2 * j + 1] ** 2;
          if (!score || score < min) continue;
          best.push([score, decode(left[i].sign ^ right[j].sign)]);
          if (best.length > 2 * k) {
            best.sort(rowOrder);
            best.length = k;
            min = best.at(-1)[0];
          }
        }
      }
      return best.sort(rowOrder).slice(0, k).map(p => p[1]);
    }
    const error = layout.unitary ? layout.bound : 2 * tail;
    const point = projected ? (layout.unitary ? layout.bound : amplitudeBound) : 0;
    return {
      resolve,
      projected,
      peaks: layout.unitary ? peaks : undefined,
      inversePairs: layout.pairs,
      cancelledPairs: layout.cancelledPairs,
      error,
      amplitudeErrorBound: point >= 0 && point < 2 ? point : null,
      responseOrder: closed || layout.unitary ? undefined : layout.order || (includeTriples ? 3 : 2),
      strongModes: layout.cosets ? split : undefined,
      cubicTerms: cubic?.count,
      cubicCacheBytes: cubic?.bytes,
      momentOrder: layout.cosets ? degree + layout.order : Math.min(degree, Math.floor(split / 2)) + degree,
      momentCount: rows * cols + (extra?.size || 0),
      momentShape: Object.freeze([rows, cols]),
      pairCorrections: extra?.pairSize || 0,
      tripleCorrections: extra ? extra.size - extra.pairSize : 0,
      coefficientBits: 64,
      work: total + 2 * (rows * cols + (extra?.size || 0) + (cubic?.count || 0)) +
          (bra.active || 0) * (bra.end?.length || 0) / 2
    };
  }

  // Match inverse rotations in a common frame. If we keep every
  // unpaired displacement, only the conjugating rotations can leave
  // the chart. Their projected generators are still skew-Hermitian.
  // The inverse therefore undoes exactly the same rotation.
  function spinorBalanced(circuit) {
    const {n, gates, start} = circuit;
    const wiring =
        spinorWiring(n, Array.from(_decompose(gates)).filter(([op]) => op !== "barrier" && op !== "id"));
    const readout = {
      internal: x => x,
      external: x => x,
      finish: (x, z) => scored(phaseValue(z)),
      rotations: wiring.gates.length
    };
    const schedule = {core: wiring.gates.concat(Array.from({length: n}, (_, q) => ["pin", [q]])), peakLive: n};
    const frame = spinorMomentFrame({n, gates: wiring.gates, start}, readout, schedule, true);
    const {bra, pins, pulses: raw} = spinorDressing(n, frame.ops, frame.initial, {balanced: true});
    if (bra.checks.length !== n) return;
    const pending = [[0, raw.length]], single = [], matches = [];
    while (pending.length) {
      const [begin, end] = pending.pop();
      for (let i = begin; i < end; ++i) {
        const p = raw[i];
        let j = end;
        while (--j > i) {
          const q = raw[j];
          if (q.x === p.x && q.z === p.z && p.angle === -q.angle && p.imag === q.imag) break;
        }
        if (j === i)
          single.push(p);
        else {
          matches.push([i, j]);
          pending.push([i + 1, j]);
          i = j;
        }
      }
    }
    if (!matches.length) return;
    const paired = [], discard = new Uint8Array(raw.length);
    // Remove inner pairs first. Only surviving anticommuting terms
    // between an axis and its inverse prevent exact cancellation.
    for (let j = matches.length - 1; j >= 0; --j) {
      const [a, b] = matches[j], p = raw[a];
      let k = a + 1;
      for (; k < b; ++k)
        if (!discard[k] && signalParity((p.x & raw[k].z) ^ (p.z & raw[k].x))) break;
      if (k === b)
        discard[a] = discard[b] = 1;
      else
        paired.push(p, raw[b]);
    }
    const pulses = raw.filter((_, i) => !discard[i]);
    // With the unmatched rotations omitted the product is identity.
    // Restoring them by conjugation preserves each generator's unit
    // norm in both the true and retained space. The triangle inequality
    // then costs at most two sine magnitudes per unmatched rotation.
    const bound = 2 * single.reduce((a, t) => a + Math.abs(t.s), 0);
    const basis = spinorCoordinates(pulses, single.concat(paired));
    const rank = basis.length, split = single.at(-1)?.live || 0;
    const room = (raw.length + 1) * 2 ** SPINOR_LEG;
    let layout = spinorLayout(rank, frame.ops.length);
    if (layout.closed && 2 ** rank <= room) {
      layout.unitary = true;
      layout.complete = true;
      layout.bound = 0;
      for (const step of pulses) step.live = rank;
    } else {
      if (split > SPINOR_LEG || bound >= 2) return;
      const cut = BigInt(split), powers = new Set([0n]);
      for (const a of paired) powers.add(a.x >> cut);
      const forms = Array.from(powers);
      if ((1 + forms.length * (forms.length - 1) / 2) * 2 ** split <= room) {
        for (let k = 2; k < forms.length; ++k)
          for (let j = 1; j < k; ++j) powers.add(forms[j] ^ forms[k]);
      }
      const complete = BigInt(powers.size) === bit(rank - split);
      layout = {
        split,
        degree: Math.floor(split / 2),
        rank,
        cosets: Array.from(powers),
        unitary: true,
        order: 1,
        bound,
        complete,
        single: single.length === 1 ? single[0] : null
      };
    }
    layout.pairs = matches.length;
    layout.cancelledPairs = matches.length - paired.length / 2;
    const z = bra.read(0n).sign;
    const inverse = spinorSpan(_bits(bit(n) - 1n), x => bra.read(x).sign ^ z);
    if (inverse.rank < n) return;
    const fixed = (frame.initial ^ pins) & (bit(n) - 1n);
    const decode = sign => fixed ^ inverse.reduce(sign ^ z, 0n).w;
    const results = spinorGraded(basis, pulses, bra, layout, frame.ops.length);
    const reader = spinorMomentReader(
        {n, frame, readout, schedule, basis, pins, bra, span: basis, count: pulses.length, results, decode});
    return {...reader, outputOrder: wiring.at};
  }

  function spinorMomentMatrix(circuit, readout, schedule, prefixes, original) {
    const {n} = circuit;
    const frame = spinorMomentFrame(circuit, readout, schedule);
    const {initial, ops} = frame;
    const dressed = spinorDressing(n, ops, initial);
    const {collective} = dressed;
    let {pulses, basis, pins, bra} = dressed;
    let layout = spinorLayout(basis.length, ops.length);
    // Postselection can expose a narrower set of independent signs.
    // It is safe only with complete charts. If the reordered chart
    // would also need projection, stay in the forward frame below.
    if (!collective && (!layout.closed || schedule.peakLive < layout.rank)) {
      const response = reorderedSpinorMoments(circuit, schedule, readout, prefixes, layout, frame);
      if (response) return response;
    }
    // Give closed calculations priority. On an open chart, two
    // large rotations that cancel still identify an excitation
    // direction. Retain it in the choice of coordinates so that a
    // tiny perturbation of the cancellation cannot replace other
    // moments. A zero angle performs no arithmetic on the state.
    if (!collective && !layout.closed && dressed.directions) {
      const prefix = pulses.length - spinorTerminalLimit(bra, pulses.length);
      if (!spinorLayout(pulses[prefix - 1]?.live || 0, ops.length).closed) {
        pulses = dressed.directions;
        basis = spinorCoordinates(pulses, pulses);
      }
    }
    const span = basis, count = pulses.filter(t => t.s).length;
    let weak;
    if (!collective && !layout.closed) {
      const input = pulses.map(p => ({...p}));
      const {basis: columns, head, tail, ordered} = spinorTerminalPlan(basis, input, bra, ops.length);
      pulses = head;
      basis = columns.slice(0, pulses.at(-1)?.live || 0);
      layout = spinorLayout(basis.length, ops.length);
      const strong = layout.closed ? null : spinorStrong(basis, pulses);
      if (!layout.closed && !strong) weak = spinorWeakResponse(columns, ordered, bra, ops.length);
      if (weak) {
        basis = columns;
      } else {
        const active = tail.filter(t => t.s);
        const balanced = !layout.closed && !strong && spinorBalanced(original);
        if (balanced) return balanced;
        bra = spinorTerminal(columns, active, bra);
        if (strong)
          ({basis, pulses, layout} = strong);
        else if (!layout.closed) {
          const limit = bit(basis.length);
          layout.support = ordered.filter(t => t.x < limit);
          // A commuting perturbation of a cancellation can be read
          // as a translation of the final row. Keep its original axis
          // in the forward chart even when its sine vanishes.
          const moved = [];
          for (let j = pulses.length - 1; !bra.checks.length && j >= 0 && moved.length < 2; --j) {
            const p = pulses[j];
            if (!p.s || Math.abs(p.angle) >= Math.PI / 16) continue;
            const blocks = t => signalParity((t.x & p.z) ^ (t.z & p.x));
            if (active.some(blocks) || pulses.slice(j + 1).some(blocks)) continue;
            moved.push(p);
            pulses[j] = {...p, s: 0, c: 1, angle: 0};
          }
          if (moved.length) {
            bra.shifts = spinorReadoutShifts(columns, bra, moved);
            bra.active += moved.length;
            bra.height = Math.min(1, bra.height * bra.shifts.reduce((s, t) => s + Math.abs(t.factor), 0));
          }
        }
      }
    }
    const results = collective || weak || spinorGraded(basis, pulses, bra, layout, ops.length);
    return spinorMomentReader({n, frame, readout, schedule, prefixes, basis, pins, bra, span, count, results});
  }
  function spinorMomentReader(
      {n, frame, readout, schedule, prefixes, basis, pins, bra, span, count, results, decode}) {
    const {initial, ops, order, finish, bare, bonds, turns} = frame;
    const all = bit(n) - 1n;
    const {resolve, projected, work, weights, peaks, error: bound, ...details} = results;
    function value(x, progress) {
      const a = readout.internal(x), w = spinorPermute(a, order), p = w ^ pins, b = (initial ^ p) & all;
      const q = bra.read(b), fixed = signalParity(p) ? p | bit(n) : p;
      let result;
      if (bra.shifts) {
        result = czero;
        const n = bra.shifts.length;
        for (let i = 0; i < n; ++i) {
          const t = bra.shifts[i];
          const row = {...q, tag: q.tag ^ t.tag, z: q.z ^ t.z};
          const value = resolve(row, progress && (u => progress((i + u) / n)));
          result = phaseAdd(result, phaseMul(value, t.scalar), signalParity(q.z & t.y) ? -1 : 1);
        }
      } else
        result = resolve(q, progress);
      return finish(fixed, phaseMul(q.scalar, result), a);
    }
    const model = matchgateSummary(bare, n, readout.rotations, turns + ops.length, bonds, 0, projected, {
      peakLive: schedule.peakLive,
      conditioned: true,
      quartets: 0,
      planes: 0,
      momentModes: basis.length,
      residuals: count,
      terminalTurns: bra.active,
      terminalCount: bra.end ? bra.end.length / 2 : undefined,
      terminalShifts: bra.shifts?.length,
      ...details,
      work: String(work * (bra.shifts?.length || 1) + turns * (n + 1) * (n + 1))
    });
    const summary =
        projected ? Object.freeze({...model, errorBound: bound > 0 && bound < 2 ? bound : null}) : model;
    if (peaks) return {summary, value, candidates: k => peaks(k, decode)};
    // Candidate support follows by eliminating the excitation modes
    // from the Clifford bra's affine constraints.
    const high = bit(n), checks = [], pivots = new Map();
    const reference = bit(2 * n) | ((pins ^ (initial & all)) << BigInt(n));
    for (const test of bra.checks) {
      let out = signalParity(reference & test) ? high : 0n;
      for (let i = 0; i < n; ++i)
        if (test & bit(i + n)) out |= bit(order[i]);
      let row = 0n;
      for (let i = 0; i < span.length; ++i)
        if (signalParity(test & span[i])) row |= bit(i);
      while (row) {
        const p = row & -row, v = pivots.get(p);
        if (!v) {
          pivots.set(p, {row, out});
          break;
        }
        row ^= v.row;
        out ^= v.out;
      }
      if (!row && out) checks.push(out);
    }
    function pattern(x) {
      const b = (initial ^ pins ^ spinorPermute(readout.internal(x), order)) & all;
      return weights.pattern(bra.read(b));
    }
    const candidates = spinorMomentCandidates(
        n, checks, count, readout, prefixes, value, weights && {masks: weights.masks, pattern});

    return {summary, value, candidates};
  }

  // A fixed output also admits a different order for the same fermionic
  // moments. On the uncontracted uniform Gaussian state a product of Zs
  // multiplies each configuration by a sign. Distinct products are
  // orthogonal. Only their independent restrictions to later sites need
  // orbital indices. A Hadamard adds a sign between its two endpoints.
  function spinorPhaseGraph({n, start}, schedule) {
    const qturn = Math.PI / 2, high = bit(n), vertices = [], head = Array(n).fill(null);
    const flip = Array.from({length: n}, (_, i) => Number(Boolean(start & bit(i))));
    let turns = 0, power = 0;
    const tests = [], phases = [], checks = [];
    function toggle(row, x) {
      if (row.has(x))
        row.delete(x);
      else
        row.add(x);
    }
    function edge(a, b) {
      toggle(a.adj, b);
      toggle(b.adj, a);
    }
    function phase(q, t) {
      if (flip[q]) {
        turns += t;
        t = -t;
      }
      if (head[q]) head[q].t += t;
    }
    function h(q) {
      const a = {id: vertices.length, t: flip[q] * 2, adj: new Set(), mark: 0n};
      if (head[q]) edge(a, head[q]);
      vertices.push(a);
      head[q] = a;
      flip[q] = 0;
      --power;
    }
    function cz(a, b) {
      if (head[a] && head[b]) edge(head[a], head[b]);
      if (flip[a] && head[b]) head[b].t += 2;
      if (flip[b] && head[a]) head[a].t += 2;
      if (flip[a] && flip[b]) turns += 2;
    }
    function cx(a, b) {
      h(b);
      cz(a, b);
      h(b);
    }
    function rx(q, t) {
      if (t === 1 || t === -1) {
        phase(q, -t);
        h(q);
        phase(q, -t);
      } else {
        h(q);
        phase(q, t);
        turns -= t / 2;
        h(q);
      }
    }
    // Phases use units of pi/2. Keep all output-dependent signs as
    // linear forms, with a separate bit for the constant one.
    for (const [op, [a, b], param] of schedule.core) {
      const angle = param == null ? 0 : signalAngle(param);
      // Rz, controlled rotations and global phases are 4pi-periodic.
      // Reduce first so a large, arbitrary angle cannot round to an
      // integer when it is converted to quarter turns.
      const t = Math.abs(angle) <= 4 * Math.PI ?
          angle / qturn :
          2 * Math.atan2(Math.sin(angle / 2), Math.cos(angle / 2)) / qturn;
      switch (op) {
        case "pin":
          break;
        case "h":
          h(a);
          break;
        case "x":
          flip[a] ^= 1;
          break;
        case "y":
          phase(a, 2);
          flip[a] ^= 1;
          turns++;
          break;
        case "z":
          phase(a, 2);
          break;
        case "t":
          phase(a, 0.5);
          break;
        case "tdg":
          phase(a, -0.5);
          break;
        case "s":
          phase(a, 1);
          break;
        case "sdg":
          phase(a, -1);
          break;
        case "sx":
        case "sxdg": {
          const r = op === "sx" ? 1 : -1;
          rx(a, r);
          turns += r / 2;
          break;
        }
        case "rz":
          turns -= t / 2;
          phase(a, t);
          break;
        case "p":
        case "u1":
          phase(a, t);
          break;
        case "rx":
          rx(a, t);
          break;
        case "ry":
          if (t === 1) {
            phase(a, 2);
            h(a);
          } else if (t === -1) {
            h(a);
            phase(a, 2);
          } else {
            phase(a, -1);
            rx(a, t);
            phase(a, 1);
          }
          break;
        case "cx":
          cx(a, b);
          break;
        case "cy":
          phase(b, -1);
          cx(a, b);
          phase(b, 1);
          break;
        case "cz":
          cz(a, b);
          break;
        case "cp":
        case "cu1":
        case "crz":
          if (op !== "crz") phase(a, t / 2);
          phase(b, t / 2);
          cx(a, b);
          phase(b, -t / 2);
          cx(a, b);
          break;
        case "rzz":
          cx(a, b);
          phase(b, t);
          turns -= t / 2;
          cx(a, b);
          break;
        case "swap":
          [head[a], head[b]] = [head[b], head[a]];
          [flip[a], flip[b]] = [flip[b], flip[a]];
          break;
        default:
          throw new Error("Unsupported Spinor operation " + op);
      }
    }
    function erase(x) {
      x.dead = true;
      for (const y of x.adj) y.adj.delete(x);
    }
    for (let q = 0; q < n; ++q) {
      const x = head[q], word = bit(q) | (flip[q] ? high : 0n);
      if (!x) {
        checks.push(word);
        continue;
      }
      if (x.t) phases.push([word, x.t]);
      if (x.mark) tests.push([word, x.mark]);
      for (const y of x.adj) y.mark ^= word;
      erase(x);
    }
    // Sum a quarter turn or an adjacent pair of binary signs.
    // The only effect on their neighbors is another quadratic sign.
    while (true) {
      let a, b, best = Infinity;
      for (const x of vertices) {
        if (x.dead || x.t % 1 || !x.adj.size) continue;
        const l = x.adj.size;
        if (x.t % 2) {
          const v = l * (l - 3) / 2;
          if (v < best || v === best && x.id < a.id) {
            best = v;
            a = x;
            b = null;
          }
        } else
          for (const y of x.adj) {
            if (y.id <= x.id || y.t % 2) continue;
            const w = y.adj.size, v = (l - 1) * (w - 1) - l - w + 1;
            if (v < best || v === best && (x.id < a.id || x === a && y.id < b.id)) {
              best = v;
              a = x;
              b = y;
            }
          }
      }
      if (!a) break;
      if (!b) {
        const t = (a.t & 3) === 1 ? 1 : -1;
        turns += t / 2;
        power++;
        if (a.mark) phases.push([a.mark, -t]);
        for (const x of a.adj) {
          x.t -= t;
          x.mark ^= a.mark;
          for (const y of a.adj)
            if (x.id < y.id) edge(x, y);
        }
        erase(a);
      } else {
        edge(a, b);
        const p = a.mark ^ ((a.t & 2) ? high : 0n), q = b.mark ^ ((b.t & 2) ? high : 0n);
        power += 2;
        if (p && q) tests.push([p, q]);
        for (const x of a.adj) {
          x.mark ^= q;
          for (const y of b.adj) {
            if (x === y)
              x.t += 2;
            else
              edge(x, y);
          }
        }
        for (const y of b.adj) y.mark ^= p;
        erase(a);
        erase(b);
      }
    }
    // A sign with no remaining neighbors fixes a parity of the output.
    // Keep these tests for both direct queries and candidate selection.
    for (const v of vertices)
      if (!v.dead && !v.adj.size && !(v.t % 2)) {
        const test = v.mark ^ ((v.t & 2) ? high : 0n);
        if (test) checks.push(test);
        power += 2;
        v.dead = true;
      }
    function unit(t) {
      const a = t % 4;
      return Number.isInteger(a) ? [[1, 0], [0, 1], [-1, 0], [0, -1]][a & 3] : sincos(a * qturn);
    }
    const nodes = vertices.filter(v => !v.dead);
    nodes.forEach((v, i) => {
      v.index = i;
      v.bit = bit(i);
      v.u = unit(v.t);
    });
    for (const v of nodes) {
      let others = 0n;
      for (const w of v.adj) others |= w.bit;
      v.mask = others;
    }
    function scalar(x) {
      const word = x | high;
      for (const t of checks)
        if (signalParity(t & word)) return czero;
      let t = turns;
      for (const [mask, angle] of phases)
        if (signalParity(mask & word)) t += angle;
      for (const [u, v] of tests)
        if (signalParity(u & word) && signalParity(v & word)) t += 2;
      const [r, i] = unit(t), s = power & 1 ? Math.SQRT2 : 1;
      return phaseScalar(s * r, s * i, Math.floor(power / 2));
    }
    return {nodes, scalar, high, checks};
  }

  function spinorResponseOrder(nodes) {
    const n = nodes.length, w = Math.ceil(n / 32);
    const edges = new Uint32Array(n * w), rows = new Uint32Array(n * w), v = new Uint32Array(w);
    for (const x of nodes)
      for (const y of x.adj) edges[x.index * w + (y.index >>> 5)] |= 1 << (y.index & 31);
    const live = new Uint32Array(w), used = new Uint32Array(n);
    // The rank of the future sign characters changes by at most one
    // on deleting a column and adding one row. Update only that pivot.
    function profile(order, pos, dir, ranks) {
      used.fill(0);
      live.fill(-1);
      let r = 0;
      for (let i = 0; i < n; i++) {
        const a = dir > 0 ? i - 1 : n - 1 - i;
        const x = order[i ? a + (a >= pos ? 1 : 0) : pos];
        live[x >>> 5] ^= 1 << (x & 31);
        const dep = used[x];
        if (dep) --r;
        for (let k = dep; k >= 0; k--) {
          const q = k ? rows : edges;
          for (let j = 0; j < w; j++) v[j] = q[x * w + j];
          outer: for (let j = 0; j < w; j++) {
            let y;
            while (y = v[j] & live[j]) {
              const p = j * 32 + 31 - Math.clz32(y & -y);
              if (!used[p]) {
                used[p] = 1;
                for (let l = j; l < w; l++) rows[p * w + l] = v[l];
                ++r;
                break outer;
              }
              for (let l = j; l < w; l++) v[l] ^= rows[p * w + l];
            }
          }
        }
        ranks[dir > 0 ? i : n - 1 - i] = r;
      }
    }
    const f = new Int32Array(n), b = new Int32Array(n), cost = new Float64Array(n);
    const order = Array.from(nodes.keys()), trial = order.slice();
    // Vary the trial order deterministically. All signs and weights are
    // transformed exactly, independently of the chosen order.
    let state = 1;
    function random() {
      state = (Math.imul(1664525, state) + 1013904223) >>> 0;
      return state / 4294967296;
    }
    let best, peak = n + 1, score = Infinity, stable = 0;
    const sweeps = 12;
    for (let s = 0; s <= sweeps; s++) {
      if (s) {
        for (let i = n - 1; i > 0; i--) {
          const j = Math.floor(random() * (i + 1));
          [trial[i], trial[j]] = [trial[j], trial[i]];
        }
        for (const vertex of trial) {
          const pos = order.indexOf(vertex);
          profile(order, pos, 1, f);
          profile(order, pos, -1, b);
          // Compute both directions once. Moving this vertex one
          // position changes just the cut it crossed.
          const x0 = Math.max(f[pos], b[pos]);
          let low = 0;
          for (let i = 1; i < n; i++) {
            cost[i] = cost[i - 1] + ((b[i] + 1) ** 3 - (f[i - 1] + 1) ** 3) / (x0 + 1) ** 3;
            if (cost[i] < low) low = cost[i];
          }
          const window = low + 1e-9 + 0.25 * 0.72 ** s * -Math.log(1 - random());
          let next = pos, choices = 0;
          for (let i = 0; i < n; i++)
            if (cost[i] <= window && random() * ++choices < 1) next = i;
          if (pos !== next) {
            order.splice(pos, 1);
            order.splice(next, 0, vertex);
          }
        }
      }
      profile(order, 0, 1, f);
      let width = 0, sum = 0;
      for (const k of f) {
        if (k > width) width = k;
        sum += (k + 1) ** 6;
      }
      stable = width < peak ? 0 : stable + 1;
      if (width < peak || width === peak && sum < score) {
        best = order.slice();
        peak = width;
        score = sum;
      }
      // The reorder is optional. Only run repeated sweeps near a
      // usable width. The forward chart can handle all other cases.
      if (peak <= 1 || peak >= 4 * SPINOR_LEG || stable >= 4) break;
    }
    return {order: best.map(i => nodes[i]), peak};
  }

  // Restrict the independent Majorana sign products to the next cut.
  // At most one column is lost and one added. If both happen, keep
  // the freed axis as the pivot for a two-component basis change.
  function spinorResponseSteps(order) {
    let future = bit(order.length) - 1n;
    const basis = [], steps = [];
    for (const node of order) {
      future ^= node.bit;
      const slots = new Map();
      function reduce(v, u) {
        for (; v;) {
          const p = v & -v, t = slots.get(p);
          if (!t) break;
          v ^= t.v;
          u ^= t.u;
        }
        return {v, u};
      }
      const r = basis.length;
      let drop = 0, z = 0;
      for (let j = 0; j < r; ++j) {
        if (basis[j] & node.bit) z |= 1 << j;
        const item = reduce(basis[j] & future, 1 << j);
        if (item.v)
          slots.set(item.v & -item.v, item);
        else
          drop = item.u;
      }
      const row = node.mask & future, add = reduce(row, 0);
      const step =
          {node, r, z, drop, add: add.u, rise: Boolean(add.v), pivot: drop ? 31 - Math.clz32(drop) : -1};
      if (drop && add.v)
        basis[step.pivot] ^= row;
      else if (drop) {
        const j = step.pivot;
        if (step.add & (1 << j)) step.add ^= drop;
        basis[j] = basis[r - 1];
        basis.pop();
      } else if (add.v)
        basis.push(row);
      steps.push(step);
    }
    return steps;
  }

  // Postselection can change the norm. A reordering is usable here
  // only with complete exterior powers. Otherwise retain the unitary
  // projection of the forward Gaussian frame.
  function reorderedSpinorMoments(circuit, schedule, readout, prefixes, original, frame) {
    const graph = spinorPhaseGraph(circuit, schedule);
    const {order, peak} = spinorResponseOrder(graph.nodes);
    const {closed, degree, split} = spinorLayout(peak, frame.ops.length);
    if (!closed || original.closed && peak >= original.rank) return null;

    const steps = spinorResponseSteps(order);
    // Use the same graded coordinate sets on both sides of the form.
    // Since both charts are complete, opening an axis only appends
    // labels. Shrinking a chart simply reuses its previous prefix.

    function chart(n, stride) {
      const c = spinorChart(n, degree);
      const labels = Uint32Array.from(c.forms, Number), index = new Uint32Array(labels.length);
      labels.forEach((f, i) => index[f] = i * stride);
      const from = new Uint32Array(labels.length), to = new Uint32Array(labels.length),
            signs = new Int8Array(labels.length);
      function map(active, flip, z, zero, one = 0) {
        let count = 0;
        for (let i = 0; i < active; ++i) {
          const f = labels[i];
          if ((f & zero) || (f & one) !== one) continue;
          from[count] = i * stride;
          to[count] = index[f ^ flip];
          signs[count++] = parity32(f & z) ? -1 : 1;
        }
        return {from, to, signs, count};
      }
      return {map, sizes: c.sizes, width: labels.length};
    }
    const lo = chart(split, 2), hi = chart(peak - split, 1);
    const mask = (1 << split) - 1, size = lo.width * hi.width;
    const active = r => lo.sizes[Math.min(r, split)] * hi.sizes[Math.max(0, r - split)];
    const matrix = [];
    function value(x, progress) {
      const address = readout.internal(x), word = address | graph.high;
      const alpha = graph.scalar(address);
      if (alpha === czero) return scored(czero);
      while (matrix.length < hi.width) matrix.push(new Float64Array(2 * lo.width));
      matrix[0][0] = 1;
      matrix[0][1] = 0;
      for (let k = 0; k < steps.length; ++k) {
        if (progress) progress(k / steps.length);
        const {node, r, z, drop, rise, add, pivot} = steps[k];
        const scale = k % 2 ? 0.5 : 1, mark = signalParity(node.mark & word) ? -scale : scale;
        const u = mark * node.u[0], v = mark * node.u[1];
        const ni = hi.sizes[Math.max(0, r - split)], nj = lo.sizes[Math.min(split, r)];
        const sel = drop ? 1 << pivot : rise ? 0 : add & -add, sign = parity32(add & z) ? -1 : 1;
        const flip = drop || (rise ? 1 << r : add);
        const outer = hi.map(ni, flip >>> split, z >>> split, sel >>> split);
        const {from, to, signs, count} = lo.map(nj, flip & mask, z & mask, sel & mask);
        // A lost sign contributes the sum and the phase-weighted
        // difference of its two old components. A new sign occupies
        // the freed axis when the dimension stays the same.
        for (let i = 0; i < outer.count; ++i) {
          const a = matrix[outer.from[i]], b = matrix[outer.to[i]], c = outer.signs[i] * u,
                s = outer.signs[i] * v;
          if (drop) {
            for (let j = 0; j < count; ++j) {
              const p = from[j], q = to[j], t = signs[j];
              const x = a[p], y = a[p + 1], l = b[q], m = b[q + 1];
              a[p] = scale * (x + l);
              a[p + 1] = scale * (y + m);
              b[q] = t * (c * (x - l) - s * (y - m));
              b[q + 1] = t * (c * (y - m) + s * (x - l));
            }
          } else if (rise) {
            for (let j = 0; j < count; ++j) {
              const p = from[j], q = to[j], t = signs[j], x = a[p], y = a[p + 1];
              a[p] = scale * x;
              a[p + 1] = scale * y;
              b[q] = t * (c * x - s * y);
              b[q + 1] = t * (c * y + s * x);
            }
          } else if (add) {
            for (let j = 0; j < count; ++j) {
              const p = from[j], q = to[j], t = signs[j];
              const x = a[p], y = a[p + 1], l = b[q], m = b[q + 1];
              a[p] = scale * x + sign * t * (c * l - s * m);
              a[p + 1] = scale * y + sign * t * (c * m + s * l);
              b[q] = scale * l + t * (c * x - s * y);
              b[q + 1] = scale * m + t * (c * y + s * x);
            }
          } else {
            for (let j = 0; j < count; ++j) {
              const p = 2 * j, x = a[p], y = a[p + 1], t = signs[j];
              a[p] = scale * x + t * (c * x - s * y);
              a[p + 1] = scale * y + t * (c * y + s * x);
            }
          }
        }
        if (drop && !rise) {
          // Fold the differences onto the sums before reassigning the
          // last orbital to the old pivot. Both moves use disjoint slots.
          const d = add ^ drop;
          const row = hi.map(ni, d >>> split, 0, sel >>> split);
          const col = lo.map(nj, d & mask, 0, sel & mask);
          for (let i = 0; i < row.count; ++i) {
            const a = matrix[row.from[i]], b = matrix[row.to[i]];
            for (let j = 0; j < col.count; ++j) {
              const p = col.from[j], q = col.to[j];
              a[p] += b[q];
              a[p + 1] += b[q + 1];
            }
          }
          const last = 1 << (r - 1);
          if (sel === last) continue;
          const move = last ^ sel;
          const urow = hi.map(ni, move >>> split, 0, sel >>> split, last >>> split);
          const ucol = lo.map(nj, move & mask, 0, sel & mask, last & mask);
          for (let i = 0; i < urow.count; ++i) {
            const a = matrix[urow.from[i]], b = matrix[urow.to[i]];
            for (let j = 0; j < ucol.count; ++j) {
              const p = ucol.from[j], q = ucol.to[j];
              b[q] = a[p];
              b[q + 1] = a[p + 1];
            }
          }
        }
      }
      return readout.finish(
          address, phaseMul(alpha, phaseScalar(matrix[0][0], matrix[0][1], Math.floor(steps.length / 2))));
    }
    const count = steps.length, updates = steps.reduce((a, s) => a + active(s.r), 0);
    const model = matchgateSummary(
        frame.bare, circuit.n, readout.rotations, count, frame.bonds, 0, 0,
        {conditioned: true, peakLive: schedule.peakLive});
    const phase = Object.freeze({
      ...model.phase,
      steps: count,
      pfaffian: count,
      projected: 0,
      quartets: 0,
      planes: 0,
      momentModes: peak,
      momentOrder: Math.min(degree, Math.floor(split / 2)) + degree,
      coefficientBits: 64,
      momentShape: Object.freeze([lo.width, hi.width]),
      momentCount: size,
      reordered: true,
      work: String(updates)
    });
    const summary = Object.freeze({...model, phase});
    const candidates =
        spinorMomentCandidates(circuit.n, graph.checks, graph.nodes.length, readout, prefixes, value);
    return {summary, value, candidates};
  }

  // All members of a weight class have equal probability. Score each
  // representative once, then generate only the ties requested by k.
  function spinorWeightCandidates({pattern, masks}, free, satisfy, value) {
    const start = pattern(satisfy(0n));
    const {reduce, rank, kernel} = spinorSpan(free, b => pattern(satisfy(b)) ^ start);
    if (rank !== masks.reduce((a, b) => a + bitCount(b), 0)) return null;
    const map = w => reduce(w ^ start, 0n).w;
    const axes = masks.map(mask => Array.from(_bits(mask)));
    function* words(example = null, i = 0, word = 0n) {
      if (i === axes.length) {
        yield word;
        return;
      }
      const cols = axes[i];
      if (example === null) {
        yield* words(null, i + 1, word);
        for (const b of cols) {
          word |= b;
          yield* words(null, i + 1, word);
        }
      } else {
        const k = bitCount(example & masks[i]);
        for (let u = bit(k) - 1n; u < bit(cols.length); u = nextCombBig(u)) {
          let v = word;
          for (const b of _bits(u)) v |= cols[indexOfBit(b)];
          yield* words(example, i + 1, v);
          if (!u) break;
        }
      }
    }
    return (k, lookup = value) => {
      const groups = [];
      for (const w of words()) {
        const x = satisfy(map(w));
        groups.push([probability(value(x)), x, w]);
      }
      const out = [];
      fill: for (const [p, _, w] of groups.sort(rowOrder)) {
        if (!p) break;
        for (const v of words(w)) {
          const u = map(v);
          for (let l = 0; l < k && BigInt(l) < bit(kernel.length); ++l) {
            let word = u;
            for (const b of _bits(BigInt(l))) word ^= kernel[indexOfBit(b)];
            const x = satisfy(word);
            out.push([probability(lookup(x)), x]);
            if (out.length === k) break fill;
          }
        }
      }
      return out.sort(rowOrder).map(t => t[1]);
    };
  }

  function spinorMomentCandidates(n, checks, active, readout, prefixes, value, weights) {
    const high = bit(n);
    // Solve fixed parities symbolically. This maps the oracle's prefix
    // proposals back to legal addresses without querying any amplitudes.
    const pivots = new Map(), free = [];
    for (let row of checks) {
      for (const [p, test] of pivots)
        if (row & p) row ^= test;
      if (!row) continue;
      const p = row & -row;
      if (p === high) return () => [];
      for (const [k, test] of pivots)
        if (test & p) pivots.set(k, test ^ row);
      pivots.set(p, row);
    }
    for (let j = 0; j < n; j++)
      if (!pivots.has(bit(j))) free.push(bit(j));
    function satisfy(word) {
      for (const [p, test] of pivots)
        if (signalParity(test & (word | high))) word ^= p;
      return readout.external(word);
    }
    if (weights) {
      const ranked = spinorWeightCandidates(weights, free, satisfy, value);
      if (ranked) return ranked;
    }
    return k => {
      const out = new Set();
      if (active)
        for (const x of prefixes(k)) out.add(satisfy(readout.internal(x)));
      // Distinct proposals may coincide after enforcing the checks.
      // Enumerate only the requested number of independent coordinates.
      fill: for (let i = 0; out.size < k && i < k; i++) {
        let word = 0n;
        for (const b of _bits(BigInt(i))) {
          const j = indexOfBit(b);
          if (j >= free.length) break fill;
          word |= free[j];
        }
        out.add(satisfy(word));
      }
      return Array.from(out);
    };
  }

  // Encode x as (x, parity(x)). The extra mode is completely determined
  // by the original qubits. A local rotation acts on two parity blocks.
  function routedSpinor({n,gates,start},readout,schedule,prefix,target,progress,probe=false) {
    const {internal,external,finish,rotations} = readout;
    const {core,closed,peakLive} = schedule;
    const goal = typeof target === "bigint" ? internal(target) : target;
    const encode = x => signalParity(x) ? x | bit(n) : x;
    const at = Array.from({length:n+1},(_,q) => q), site = at.slice();
    const known = Int8Array.from({length:n},(_,q) => Number((start >> BigInt(q)) & 1n));
    // Store each unordered pair just once. No diagonal terms are needed.
    const phase = new Float64Array(n*(n-1)/2);
    const pairSlot = (a,b) => a>b ? a*(a-1)/2+b : b*(b-1)/2+a;
    const pi = Math.PI, zero = [0,0], one = [1,0];
    const H = mgGate1("h"), S = mgGate1("s"), Sd = mgGate1("sdg");
    let swaps = 0, projected = 0, count = 0, bonds = 0, planes = 0;

    // Logical state = diagonal phase * permuted spinor. An fSWAP adds
    // a minus sign on 11. Record its inverse in the same phase ledger as
    // the circuit's controlled phases. Two crossings cancel exactly.
    function addPhase(q,j,angle) {
      const slot = pairSlot(q,j);
      const t = phase[slot] + angle;
      const w = t - 2*pi*Math.floor((t+pi)/(2*pi));
      phase[slot] = w === -pi ? pi : w;
    }
    function unit(t) {
      if (!t) return one;
      if (Math.abs(t) === pi) return [-1,0];
      return sincos(t);
    }
    // Wick's rule gives <product_j exp(i*w_j*x_j)> as one Pfaffian.
    // Each factor is c + d Z, with c=(1+exp(iw))/2, d=(1-exp(iw))/2.
    // Multiplying by the parity of the spectator modes exchanges c and d.
    function moment(q,G,odd) {
      const indices=[], c=[], d=[], W=2*(n+1);
      for(let j=0;j<n-1;++j) {
        const [r,i]=unit(phase[pairSlot(q,at[j])]);
        const sign=odd ? -1 : 1;
        if (r===sign && !i) continue;
        indices.push(2*j,2*j+1);
        c.push([(1+sign*r)/2,sign*i/2]);
        d.push([(1-sign*r)/2,-sign*i/2]);
      }
      const N=indices.length;
      if(!N) return one;
      const R=new Float64Array(N*N), I=new Float64Array(N*N);
      for(let i=0;i<N;++i) {
        const u=i&1 ? one : d[i>>1];
        for(let j=i+1;j<N;++j) {
          const z=j&1 ? u : mgMulC(u,d[j>>1]), g=G[indices[i]*W+indices[j]];
          R[i*N+j]=z[0]*g;
          I[i*N+j]=z[1]*g;
        }
        if(!(i&1)){
          R[i*N+i+1]+=c[i>>1][0];
          I[i*N+i+1]+=c[i>>1][1];
        }
      }
      const [re,im,e]=complexPfaffian(R,I,N,N,true);
      return [re*2**e,im*2**e];
    }
    // For a pending sign string, factor out the diagonal of U. What
    // remains is c I + s Q, Q = gamma(u) gamma(v) product_j Z_j.
    // A rotation on any pair of these Majoranas has overlap
    // c cos(t) + s sin(t) Pf(G without that pair), with orientation.
    // Pivot the other axes first so a single Pfaffian elimination
    // supplies a candidate pair even when the full matrix is singular.
    function plane(q,U,G,quality) {
      const c = Math.hypot(...U[0]), s = Math.hypot(...U[1]);
      if (c<1e-12 || s<1e-12 || quality>1-1e-13) return null;
      const plus=[], minus=[];
      let fixed = 1, parity = 1;
      for (let i=0; i<n-1; ++i) {
        const j=at[i], w=phase[pairSlot(q,j)];
        if (w && Math.abs(w)!==pi) return null;
        if (known[j]<0) (w ? minus : plus).push(2*i,2*i+1);
        else if (known[j]) { parity=-parity; if (w) fixed=-fixed; }
      }
      // The complementary string differs by the conserved total parity.
      const flip = minus.length>plus.length;
      const axes = flip ? plus : minus;
      const d0 = [U[0][0]/c,U[0][1]/c], d1 = [U[3][0]/c,U[3][1]/c];
      const [x,y] = mgDivC(U[1],mgMulC(d0,[s,0]));
      const u = flip ? [y,x] : [-x,y];
      const qa = 2*(n-1), qb = 2*n+Number(flip);
      axes.push(qa,qb);
      const N=axes.length, W=2*(n+1), A=new Float64Array(N*N);
      const order = Array.from({length:N},(_,i) => i);
      for (let i=0; i<N; ++i) for (let j=i+1; j<N; ++j) {
        const a=axes[i], b=axes[j];
        const v = a===qa ? u[0]*G[qa*W+b]+u[1]*G[(qa+1)*W+b] :
          b===qa ? u[0]*G[a*W+qa]+u[1]*G[a*W+qa+1] : G[a*W+b];
        A[i*N+j]=v; A[j*N+i]=-v;
      }
      let pf = flip ? fixed*parity : fixed;
      for (let k=0; k<N-2; k+=2) {
        let p=0,h=0,best=0;
        for(let i=k; i<N; ++i) for(let j=i+1; j<N; ++j) {
          const v=Math.abs(A[order[i]*N+order[j]]);
          if(v>best){best=v;p=i;h=j;}
        }
        if(best<1e-12) return null;
        if(p!==k){[order[k],order[p]]=[order[p],order[k]];pf=-pf;}
        if(h!==k+1){[order[k+1],order[h]]=[order[h],order[k+1]];pf=-pf;}
        const a=order[k]*N, b=order[k+1]*N, pivot=A[a+order[k+1]];
        pf*=pivot;
        for(let i=k+2;i<N;++i) {
          const l=order[i], f=A[a+l]/pivot,g=A[b+l]/pivot;
          for(let j=i+1;j<N;++j) {
            const m=order[j];
            A[l*N+m] -= f*A[b+m]-g*A[a+m];
            A[m*N+l] = -A[l*N+m];
          }
        }
      }
      // C is the oriented cofactor matrix. Apply it via the factored
      // Pfaffian, including a possibly zero last pivot. The largest
      // singular plane gives the largest possible spectator overlap.
      const last=A[order[N-2]*N+order[N-1]];
      function cofactor(vec) {
        const z=vec.slice();
        for(let k=0;k<N-2;k+=2) {
          const a=order[k],b=order[k+1],pivot=A[a*N+b];
          for(let j=k+2;j<N;++j) {
            const l=order[j];
            z[l]+=(A[b*N+l]*z[a]-A[a*N+l]*z[b])/pivot;
          }
        }
        for(let k=0;k<N;k+=2) {
          const a=order[k],b=order[k+1],p=k===N-2 ? pf : pf*last/A[a*N+b];
          const v=z[a];
          z[a]=p*z[b]; z[b]=-p*v;
        }
        for(let k=N-4;k>=0;k-=2) {
          const a=order[k],b=order[k+1],pivot=A[a*N+b];
          for(let j=k+2;j<N;++j) {
            const l=order[j];
            z[a]+=A[b*N+l]*z[l]/pivot; z[b]-=A[a*N+l]*z[l]/pivot;
          }
        }
        return z;
      }
      function direction(v) {
        const out = new Float64Array(W);
        for (let i=0;i<N;++i) out[axes[i]]=v[i];
        out[qa+1]=out[qa]*u[1]; out[qa]*=u[0];
        return out;
      }
      let left, right = new Float64Array(N), overlap=0;
      right[order[N-1]]=1;
      for (let iter=0;iter<8;++iter) {
        left=cofactor(right);
        let size=0;
        for(let i=0;i<N;++i) size+=left[i]*left[i];
        size=Math.sqrt(size);
        if (!(size>1e-14)) return null;
        for(let i=0;i<N;++i) left[i]/=size;
        const prev=overlap;
        overlap=size;
        if (size>=1-1e-14 || size-prev<1e-12 || iter===7) break;
        for(let i=0;i<N;++i) right[i]=-right[i];
        [left,right]=[right,left];
      }
      const norm=Math.hypot(c,s*overlap);
      if(norm<=quality+1e-13) return null;
      return [["plane",direction(left),direction(right),c/norm,s*overlap/norm],["d1",n-1,d0,d1]];
    }
    // Let Z be the pending diagonal on the spectator modes. In sector s
    // the diagonal entries of U have weight Pr(s), the off-diagonal
    // entries have weight E[Z 1_s] and its conjugate. Normalizing gives
    // the matchgate block maximizing the real overlap with this update,
    // subject to keeping det(U) in both sectors.
    function project(q,U,G) {
      const a=2*(n-1), W=2*(n+1);
      const g=(i,j)=>G[(a+i)*W+(a+j)];
      const par = g(0,1)*g(2,3)-g(0,2)*g(1,3)+g(0,3)*g(1,2);
      const u=moment(q,G,false),v=moment(q,G,true);
      let quality = 0;
      function sector(sign) {
        const m=Math.max(0,1+sign*par);
        const r=u[0]+sign*v[0],i=u[1]+sign*v[1];
        const d=Math.hypot(m*U[0][0],m*U[0][1],Math.hypot(r,i)*Math.hypot(...U[1]));
        quality += 0.5*d;
        if (d<1e-12) return U;
        const z=[r/d,i/d],p=[m/d,0];
        return [mgMulC(U[0],p),mgMulC(U[1],z),mgMulC(U[2],[z[0],-z[1]]),mgMulC(U[3],p)];
      }
      const [A,B,C,D]=sector(1), [E,F,H,J]=sector(-1);
      const M=[A,zero,zero,B, zero,E,F,zero, zero,H,J,zero, C,zero,zero,D];
      return plane(q,U,G,quality) ?? [["m2",n-1,n,M]];
    }
    let currentGamma, probabilityOne, saveState, canClose = false, quartets = 0;
    function* local(q,U) {
      if (!U[1][0] && !U[1][1] && !U[2][0] && !U[2][1]) {
        yield ["d1",site[q],U[0],U[3]];
        return;
      }
      while (site[q] < n-1) {
        const p = site[q], j = at[p+1];
        yield ["fswap",p,p+1];
        at[p] = j; at[p+1] = q;
        site[j] = p; site[q] = p+1;
        addPhase(q,j,pi);
        ++swaps;
      }
      const invert = !U[0][0] && !U[0][1] && !U[3][0] && !U[3][1];
      if (goal !== null && canClose) {
        const spectators = [], weights = [];
        let fixed = 0;
        for (let k=0; k<n-1; ++k) {
          const l=at[k], w=phase[pairSlot(q,l)];
          if (known[l]<0) { spectators.push(k); weights.push(w); }
          if (known[l]===1) fixed += w;
        }
        if (spectators.length>=2) {
          ++quartets;
          ++bonds;
          yield ["fourth",spectators,n-1,n,U,fixed,weights];
          known[q] = invert && known[q]>=0 ? known[q]^1 : -1;
          return;
        }
      }
      let fixed = 0, parity = 0, others = 0, nonzero = 0, negative = 0, total = 0;
      for (let j=0; j<n; ++j) {
        if (j === q) continue;
        const slot = pairSlot(q,j), w = phase[slot];
        if (known[q] >= 0 || invert) {
          // A known input or a bit flip can push its entire phase to j.
          if (w && known[q] !== 0) yield ["d1",site[j],one,unit(w)];
          phase[slot] = known[q] < 0 ? -w : 0;
        } else if (known[j] >= 0) {
          parity ^= known[j];
          if (known[j]) fixed += w;
        } else {
          ++others;
          if (w) ++nonzero;
          if (Math.abs(w) === pi) ++negative;
          total += w;
        }
      }
      // q XOR the partner gives the parity of all other wires. Conjugate
      // U in each parity sector by its pending phase. A single unknown
      // neighbor, or a full string of Zs, is determined exactly. Otherwise
      // use both conditional phase moments of the actual state.
      let even = fixed, odd = fixed;
      if (others === 1) odd += total;
      else if (others && negative === others) odd += pi;
      else if (nonzero) {
        if (probe) { yield ["projection"]; return; }
        // Strip an exact output flip before fitting a near-inversion.
        // This keeps the larger matrix element on the diagonal.
        const flip = Math.hypot(...U[1]) > Math.hypot(...U[0])+1e-14;
        const steps = project(q,flip ? [U[2],U[3],U[0],U[1]] : U,currentGamma());
        ++projected;
        if (steps[0][0]==="plane") ++planes;
        ++bonds;
        yield* steps;
        known[q]=-1;
        if (flip) yield* local(q,[zero,one,one,zero]);
        return;
      }
      if (parity) [even,odd] = [odd,even];
      const block = t => {
        const z = unit(t);
        return [mgMulC(U[1],z),mgMulC(U[2],[z[0],-z[1]])];
      };
      const [eb,ec] = block(even), [ob,oc] = block(odd);
      const M = [U[0],zero,zero,eb, zero,U[0],ob,zero,
        zero,oc,U[3],zero, ec,zero,zero,U[3]];
      ++bonds;
      yield ["m2",n-1,n,M];
      known[q] = invert && known[q] >= 0 ? known[q]^1 : -1;
    }
    function* route() {
      // Compose local gates until an interaction actually needs the wire.
      // This keeps independent product rotations exact and avoids routing
      // extra basis changes between consecutive controlled gates.
      const pending = new Array(n);
      function queue(q,U) {
        pending[q] = pending[q] ? mgMul2(U,pending[q]) : U;
      }
      function* flush(q) {
        if (pending[q]) yield* local(q,pending[q]);
        pending[q] = null;
      }
      // All queries start with the same state immediately before the
      // first pin. Keep just that state, independent of circuit depth.
      const resume = goal!==null && prefix.state;
      if (resume) {
        for (let i=0; i<=n; ++i) { at[i]=prefix.at[i]; site[i]=prefix.site[i]; }
        known.set(prefix.known);
        phase.set(prefix.phase);
        for (let i=0; i<n; ++i) pending[i]=prefix.pending[i];
        ({swaps,projected,count,bonds,planes,quartets}=prefix);
      }
      const begin = resume ? prefix.cursor : 0;
      for (let cursor=begin; cursor<core.length; ++cursor) {
        const [op,[a,b],angle] = core[cursor];
        canClose = closed[cursor];
        if (progress && !((cursor-begin)%16)) progress((cursor-begin)/(core.length-begin));
        const t = angle == null ? 0 : signalAngle(angle);
        if (op==="pin") {
          yield* flush(a);
          if (goal!==null) {
            if (!probe && !prefix.state) {
              Object.assign(prefix,{cursor,swaps,projected,count,bonds,planes,quartets,
                at:at.slice(),site:site.slice(),known:known.slice(),phase:phase.slice(),
                pending:pending.slice(),state:saveState()});
            }
            const v = typeof goal === "function" ? goal(a,() => probabilityOne(site[a])) :
              Number(goal >> BigInt(a) & 1n);
            yield ["pin",site[a],v];
            known[a]=v;
          }
          continue;
        }
        if (b === undefined) {
          queue(a,mgGate1(op,t));
          continue;
        }
        if (op === "cy") queue(b,Sd);
        if (op === "cx" || op === "cy") queue(b,H);
        // Local rotations on different wires commute. Move the target
        // first so the control can pass it before the controlled phase.
        yield* flush(b);
        yield* flush(a);
        if (op === "cx" || op === "cy") {
          addPhase(a,b,pi);
          queue(b,H);
          if (op === "cy") queue(b,S);
        } else if (op === "rzz") {
          yield ["d1",site[a],unit(-t/2),unit(t/2)];
          yield ["d1",site[b],one,unit(t)];
          addPhase(a,b,-2*t);
        } else {
          if (op === "crz") yield ["d1",site[a],one,unit(-t/2)];
          addPhase(a,b,op === "cz" ? pi : t);
        }
      }
      for (let q=0; q<n; ++q) yield* flush(q);
    }
    if (probe) {
      for (const [op] of route()) if (op === "projection") return true;
      return false;
    }
    // Feed the spinor directly, without building a list of exchanges.
    const compiled = {
      initial:goal!==null && prefix.state,
      *run(covariance,marginal,snapshot) {
        currentGamma=covariance;
        probabilityOne=marginal;
        saveState=snapshot;
        for (const step of route()) { ++count; yield step; }
      },
      get length() { return count; },
    };
    const state = spinorFromPlan({n:n+1,gates,start:encode(start)},
      {compiled,hasInteracting:false,termFlipMask:0n,matchgateRouting:true},at);
    const mask = bit(n)-1n;
    const summary = matchgateSummary(state,n,rotations,count,bonds,swaps,projected,
      {conditioned:goal!==null,peakLive,quartets,planes});
    function value(address,progress) {
      const x = internal(address);
      let angle = 0;
      for (const b of _bits(x)) {
        const j = indexOfBit(b), row = j*(j-1)/2;
        for (const a of _bits(x & (b-1n))) angle += phase[row+indexOfBit(a)];
      }
      const z = state.rawValue(encode(x),progress);
      return finish(x,phaseMul(z,complex(...unit(angle))));
    }
    function decode(words) {
      return words.filter(w => !signalParity(w)).map(w => external(w & mask));
    }
    return {summary,value,
      candidates:k => decode(state.candidates(k)),
      prefixes:k => decode(state.prefixes(k)).slice(0,k),
    };
  }

  function simplifySpinor(n,gates) {
    return cancelInverses(n, fuseDiagonalGadgets(n, cancelInverses(n, gates)));
  }

  // CX(a,b), a phase on b, and CX(b,a) send (x,y) to (y,x^y).
  // The phase sees x^y in both forms. Use just one controlled gate
  // and let spinorWiring carry the permutation through to readout.
  function simplifyCrossedControls(gates) {
    const out = [], diagonal = new Set(["rz","z","s","sdg","t","tdg","p","u1"]);
    for (let i=0; i<gates.length; ++i) {
      const [op,[a,b]] = gates[i];
      if (op==="cx") {
        let j=i+1;
        while (j<gates.length && diagonal.has(gates[j][0]) && gates[j][1][0]===b) ++j;
        const reverse = gates[j];
        if (reverse?.[0]==="cx" && reverse[1][0]===b && reverse[1][1]===a) {
          out.push(reverse,["swap",[a,b],null]);
          while (++i<j) out.push(gates[i]);
          continue;
        }
      }
      out.push(gates[i]);
    }
    return out;
  }

  function matchgateProgram({n,gates:source,start},folded,requireFull,useMoments=false) {
    function exact(plan,ops,order) {
      const input = order ? spinorPermute(start,order) : start;
      const state = spinorFromPlan({n,gates:ops,start:input},{...plan,matchgateRouting:true},order);
      const bonds = plan.compiled.reduce((total,step) => total + (step[0] === "m2"),0);
      const summary = matchgateSummary(state,n,state.summary.rotations,plan.compiled.length,bonds);
      return {summary,value:state.value,candidates:state.candidates};
    }
    // Folding a known control can hide the first CX in an XX rotation.
    // Check the original bonds before specializing to this basis input.
    for (const ops of source === folded ? [source] : [source,folded]) {
      const gates = simplifySpinor(n,ops);
      const native = compileMatchgateRing(n,gates,false,true);
      if (native) return exact(native,gates,null);
      const crossed = simplifyCrossedControls(gates);
      const wiring = spinorWiring(n,crossed);
      const moved = wiring.gates.length !== crossed.length;
      const logical = {n,gates:moved ? simplifySpinor(n,wiring.gates) : gates,start};
      const order = matchgateWireOrder(n,logical.gates);
      if (order && (moved || order.some((q,p) => p !== q))) {
        const site = new Array(n);
        order.forEach((q,p) => { site[q] = p; });
        const line = logical.gates.map(([op,qs,t]) => [op,qs.map(q => site[q]),t]);
        const plan = compileMatchgateRing(n,line,false,true);
        if (plan) return spinorOutput(exact(plan,line,order),wiring.at);
      }
      if (ops !== folded) continue;
      const routed = routeMatchgates(logical,useMoments,{n,gates:source,start});
      if (requireFull && routed.summary.estimated) {
        throw new RangeError("This routing needs phase estimates. Turn on Allow estimates to run it.");
      }
      return spinorOutput(routed,routed.outputOrder||wiring.at);
    }
  }

  function forcedSpinorProgram(circuit, cutwidthBits = 26, requireFull = false) {
    const {n, start} = circuit;
    let gates = simplifySpinor(n,circuit.gates);
    // Preserve already fused matchgates such as SWAP followed by CZ.
    const direct = pfaffianRingProgram({n, gates, start}, "auto");
    if (direct) return direct;
    if (!gates.some(([op]) => op === "swap")) {
      return spinorContraction(n, gates, start, cutwidthBits, requireFull);
    }
    const wiring = spinorWiring(n, gates);
    gates = simplifySpinor(n,wiring.gates);
    const reduced = pfaffianRingProgram({n, gates, start}, "auto") ||
      spinorContraction(n, gates, start, cutwidthBits, requireFull);
    return spinorOutput(reduced, wiring.at);
  }

  function spinorContraction(n, gates, start, cutwidthBits, requireFull) {
    const order = matchgateWireOrder(n, gates);
    if (order && order.some((q,p) => p !== q)) {
      const site = new Array(n);
      order.forEach((q,p) => { site[q] = p; });
      const line = gates.map(([op, qs, t]) => [op, qs.map(q => site[q]), t]);
      const exact = pfaffianRingProgram({n, gates:line, start:spinorPermute(start,order)}, "auto", {at:order});
      if (exact) return exact;
    }
    const paritySpinor = pfaffianRingProgram({n, gates, start}, "pfaffian", {allowInteracting: true});
    if (paritySpinor) {
      return {
        summary: Object.freeze({...paritySpinor.summary, cutwidthBits}),
        value: paritySpinor.value,
        candidates: paritySpinor.candidates,
      };
    }

    // The dense update uses 32-bit slot arithmetic. Wider plans can
    // still use the Pfaffian reader without allocating a dense table.
    const circuit = {n, gates, start};
    const frontEnd = extractSignalFrontEnd(circuit);
    const policies = cutwidthBits > 0 ? ["pfaffian", cutwidthBits] : ["pfaffian"];
    for (const policy of policies) {
      try {
        const exactSig = prepareSignals(circuit, policy, true, frontEnd);
        if (exactSig.summary.active > 30) continue;
        if (exactSig.summary.omitted === 0) {
          const prog = signalProgram(circuit, policy, true, undefined, exactSig, false);
          const phaseInfo = Object.freeze({
            ...(prog.summary.phase || {}), mode: "pfaffian", backend:"signal", tableFree: policy === "pfaffian", pfaffian: prog.summary.rotations,
          });
          const summary = Object.freeze({
            ...prog.summary, phase: phaseInfo, pfaffian: prog.summary.rotations, cutwidthBits, omitted: 0, estimated: false,
          });
          const highJoint = exactSig.jointWidth >= 15;
          const findCandidates = (k, lookup = prog.value) => {
            if (!highJoint) return prog.candidates(k, lookup);
            if (exactSig.jointWidth >= 20) {
              return signalProgram({n, gates, start}, 14, false).candidates(k);
            }
            const fastSeeds = signalProgram({n, gates, start}, 12, false).candidates(Math.min(32, Math.max(k, 24)));
            const pool = [...new Set([...fastSeeds, 0n, bit(n) - 1n])];
            return pool.map(x => [probability(lookup(x)), x]).sort(rowOrder).slice(0, k).map(r => r[1]);
          };
          return {summary, value: prog.value, candidates: findCandidates};
        }
      } catch (err) {
        if (!(err instanceof RangeError)) throw err;
        // The workspace may be unavailable, or this plan omits rotations.
      }
    }

    // Try a dynamic placement before considering a truncated spinor.
    const dyn = routeRingDynamic(n, gates);
    const routed = pfaffianRingProgram({n, gates: dyn.routedGates, start}, "pfaffian",
      {allowInteracting:true, at:dyn.at, allowEstimate:!requireFull});
    if (routed) {
      return {
        summary: Object.freeze({...routed.summary, cutwidthBits}),
        value: routed.value,
        candidates: routed.candidates,
      };
    }
    if (requireFull) {
      // The parity encoding can still be exact without an interaction sum.
      return matchgateProgram(circuit,gates,true);
    }
    // Try the original placement as routing can destroy adjacency. If the
    // gates still mix parity, reuse the routed stream with two modes per wire.
    const projected = pfaffianRingProgram({n, gates, start}, "pfaffian",
      {allowInteracting:true, allowEstimate:true}) || pairedSpinorProjection(n, dyn, start);
    return {...projected, summary:Object.freeze({...projected.summary, cutwidthBits})};
  }

  // The determinants of the even and odd parity blocks of a matchgate
  // must agree. For arbitrary parity U, write U = exp(i theta ZZ) M.
  // Then M and ZZ M are both matchgates.
  function spinorParityFactor(U) {
    const even = mgSubC(mgMulC(U[0],U[15]), mgMulC(U[3],U[12]));
    const odd = mgSubC(mgMulC(U[5],U[10]), mgMulC(U[6],U[9]));
    const ratio = mgDivC(even,odd);
    const [c,s] = sincos(Math.atan2(ratio[1],ratio[0]) / 4);
    const M = U.map((z,i) => mgMulC([c, (i < 4 || i >= 12) ? -s : s], z));
    return {c,s,M};
  }

  // Keep the cross terms between interactions by coherently summing both
  // branches of each exp(i theta ZZ) = cos(theta) I + i sin(theta) ZZ.
  // Never drop a branch. If this expansion would be expensive, let the
  // caller try the other exact contractions instead.
  function spinorSum(circuit, plan, at) {
    const {n} = circuit;
    const count = plan.compiled.reduce((k, step) => k + (step[0] === "p2"), 0);
    const terms = 2 ** count;
    // Bound resident spinor matrices and the cost of repeated candidate reads.
    if (terms > 64 || terms * (n*n + plan.compiled.length) > 1048576) return null;
    const choices = plan.compiled.map(step => {
      if (step[0] !== "p2") return null;
      const [,a,b,U] = step, {c,s,M} = spinorParityFactor(U);
      const ZZ = M.map((z,i) => i < 4 || i >= 12 ? z : [-z[0], -z[1]]);
      return [
        {gate:["m2",a,b,M], coefficient:complex(c,0)},
        {gate:["m2",a,b,ZZ], coefficient:complex(0,s)},
      ];
    });
    const states = [];
    for (let mask = 0; mask < terms; ++mask) {
      let j = 0, coefficient = complex(1,0);
      const compiled = plan.compiled.map((step,i) => {
        if (!choices[i]) return step;
        const branch = choices[i][(mask >> j++) & 1];
        coefficient = phaseMul(coefficient, branch.coefficient);
        return branch.gate;
      });
      const state = spinorFromPlan(circuit, {...plan, compiled, hasInteracting:false}, at);
      states.push({coefficient, state});
    }
    function value(x,progress) {
      let sum = czero;
      for (let i=0; i<states.length; ++i) {
        const {coefficient,state} = states[i];
        progress?.(i/states.length);
        sum = phaseAdd(sum,phaseMul(coefficient,state.rawValue(x)));
      }
      return scored(phaseValue(sum));
    }
    function candidates(k, lookup = value) {
      // The small-ring search enumerates all words using the supplied lookup.
      if (n <= 8) return states[0].state.candidates(k,lookup);
      const pool = new Set();
      for (const {state} of states) for (const x of state.candidates(k)) pool.add(x);
      return [...pool].map(x => [probability(lookup(x)), x]).sort(rowOrder).slice(0,k).map(row => row[1]);
    }
    const base = states[0].state.summary;
    const phase = Object.freeze({...base.phase, backend:"spinor-sum", terms,
      work:String(BigInt(base.phase.work) * BigInt(terms))});
    return {summary:Object.freeze({...base, phase}), value, candidates};
  }

  function pfaffianRingProgram(circuit, maxBits, {allowInteracting = false, allowEstimate = false, at = null} = {}) {
    if (maxBits !== "auto" && maxBits !== "polynomial" && maxBits !== "phase" && maxBits !== "pfaffian") return null;
    const {n, gates, start} = circuit;
    if (n <= 16 && !allowInteracting) {
      const sg = signalGates(outputSigns(gates).gates);
      if (sg.symbolic) return null;
    }
    const plan = compileMatchgateRing(n, gates, allowInteracting);
    if (!plan) return null;
    if (plan.hasInteracting) {
      const sum = spinorSum(circuit, plan, at);
      if (sum || !allowEstimate) return sum;
    }
    return spinorFromPlan(circuit, plan, at);
  }

  function spinorFromPlan({n,gates,start}, plan, at) {
    const {
      compiled, hasInteracting,
      initAt = null, finalAt = null,
      initFlipMask = 0n, initPhase0 = null, initPhase1 = null,
      termFlipMask, termPhase0, termPhase1,
    } = plan;
    at = finalAt ? (at ? finalAt.map(w => at[w]) : finalAt) : at;
    let alphaRe = 1, alphaIm = 0, alphaExp = 0;
    function normAlpha() {
      const mag = Math.max(Math.abs(alphaRe), Math.abs(alphaIm));
      if (!mag) return;
      if (mag < 2**-200 || mag > 2**200) {
        const sh = Math.floor(Math.log2(mag)), sc = 2**(-sh);
        alphaRe *= sc; alphaIm *= sc; alphaExp += sh;
      }
    }

    if (initFlipMask) {
      for (let q = 0; q < n; ++q) {
        if (!(initFlipMask & bit(q))) continue;
        const ph = ((start >> BigInt(q)) & 1n) ? initPhase1[q] : initPhase0[q];
        const na = mgMulC([alphaRe, alphaIm], ph);
        alphaRe = na[0]; alphaIm = na[1]; normAlpha();
      }
    }
    const effStart = start ^ initFlipMask;
    const r = new Uint8Array(n);
    let totalOnes = 0;
    for (let p = 0; p < n; ++p) {
      const lq = initAt ? initAt[p] : p;
      if ((effStart >> BigInt(lq)) & 1n) { r[p] = 1; ++totalOnes; }
    }
    const parityBit = totalOnes & 1;
    const Tre = new Float64Array(n * n), Tim = new Float64Array(n * n);

    function prefParity(q) {
      let p = 0;
      for (let j = 0; j < q; ++j) p ^= r[j];
      return p;
    }

    const uRe = new Float64Array(n), uIm = new Float64Array(n);
    const vRe = new Float64Array(n), vIm = new Float64Array(n);
    const cm = (z, s) => [z[0] * s, z[1] * s];

    // Local 2-qubit Majorana generators {X_a I_b, Y_a I_b, Z_a X_b, Z_a Y_b} for real SO(4) Spinor conjugation:
    const Z0 = [0, 0], P1 = [1, 0], M1 = [-1, 0], I1 = [0, 1], MI1 = [0, -1];
    const G4 = hasInteracting || compiled.run ? [
      [Z0,Z0,P1,Z0, Z0,Z0,Z0,P1, P1,Z0,Z0,Z0, Z0,P1,Z0,Z0],
      [Z0,Z0,MI1,Z0, Z0,Z0,Z0,MI1, I1,Z0,Z0,Z0, Z0,I1,Z0,Z0],
      [Z0,P1,Z0,Z0, P1,Z0,Z0,Z0, Z0,Z0,Z0,M1, Z0,Z0,M1,Z0],
      [Z0,MI1,Z0,Z0, I1,Z0,Z0,Z0, Z0,Z0,Z0,I1, Z0,Z0,MI1,Z0],
    ] : null;
    const quartics = [];
    const MAX_QUARTICS = 256;

    function makeBogMajoranaVec(coeffsRe, coeffsIm) {
      const wr = new Float64Array(2 * n), wi = new Float64Array(2 * n);
      for (let j = 0; j < n; ++j) {
        const cr = coeffsRe[j], ci = coeffsIm[j];
        if (!cr && !ci) continue;
        wr[2 * j] = 0.5 * cr;
        wi[2 * j] = 0.5 * ci;
        const s = r[j] ? 1 : -1;
        wr[2 * j + 1] = -0.5 * s * ci;
        wi[2 * j + 1] = 0.5 * s * cr;
      }
      return [wr, wi];
    }

    function rotateQuarticsMode1(q, mq) {
      if (!quartics.length) return;
      const s = r[q] ? -1 : 1, i0 = 2 * q, i1 = i0 + 1;
      const mConj = [mq[0], -mq[1]];
      for (let qi = 0; qi < quartics.length; ++qi) {
        const vecs = quartics[qi].vecs;
        for (let k = 0; k < 4; ++k) {
          const wr = vecs[k][0], wi = vecs[k][1];
          const g0r = wr[i0], g0i = wi[i0], g1r = wr[i1], g1i = wi[i1];
          if (!g0r && !g0i && !g1r && !g1i) continue;
          const sr = -s * g1i, si = s * g1r;
          const pn = mgMulC([g0r + sr, g0i + si], mq);
          const hn = mgMulC([g0r - sr, g0i - si], mConj);
          wr[i0] = 0.5 * (pn[0] + hn[0]);
          wi[i0] = 0.5 * (pn[1] + hn[1]);
          wr[i1] = 0.5 * s * (pn[1] - hn[1]);
          wi[i1] = -0.5 * s * (pn[0] - hn[0]);
        }
      }
    }

    // Keep the same covariance between successive projections. A local
    // matchgate acts as a real rotation of the involved Majorana modes.
    let liveGamma = null;
    const values = new Float64Array(4);
    function rotateCovariance(first, width, matrix) {
      const W = 2*n;
      for (let j=0; j<W; ++j) {
        for (let a=0; a<width; ++a) values[a]=liveGamma[(first+a)*W+j];
        for (let a=0; a<width; ++a) {
          let v=0;
          for (let b=0; b<width; ++b) v+=matrix[a*width+b]*values[b];
          liveGamma[(first+a)*W+j]=v;
        }
      }
      for (let j=0; j<W; ++j) {
        const offset=j*W+first;
        for (let a=0; a<width; ++a) values[a]=liveGamma[offset+a];
        for (let a=0; a<width; ++a) {
          let v=0;
          for (let b=0; b<width; ++b) v+=matrix[a*width+b]*values[b];
          liveGamma[offset+a]=v;
        }
      }
    }
    function rotateQuarticsM4(a, b, M4) {
      const M4d = new Array(16);
      for (let ro = 0; ro < 4; ++ro) for (let co = 0; co < 4; ++co) {
        const z = M4[co * 4 + ro];
        M4d[ro * 4 + co] = [z[0], -z[1]];
      }
      const R4 = new Float64Array(16);
      for (let mu = 0; mu < 4; ++mu) {
        const conj = mgMul4(mgMul4(M4, G4[mu]), M4d);
        for (let nu = 0; nu < 4; ++nu) {
          const prod = mgMul4(G4[nu], conj);
          R4[nu * 4 + mu] = 0.25 * (prod[0][0] + prod[5][0] + prod[10][0] + prod[15][0]);
        }
      }
      if (liveGamma) rotateCovariance(2*a,4,R4);
      const c0 = 2 * a, c1 = c0 + 1, c2 = 2 * b, c3 = c2 + 1;
      for (let qi = 0; qi < quartics.length; ++qi) {
        const vecs = quartics[qi].vecs;
        for (let k = 0; k < 4; ++k) {
          const wr = vecs[k][0], wi = vecs[k][1];
          const xr0 = wr[c0], xr1 = wr[c1], xr2 = wr[c2], xr3 = wr[c3];
          const xi0 = wi[c0], xi1 = wi[c1], xi2 = wi[c2], xi3 = wi[c3];
          if (!xr0 && !xr1 && !xr2 && !xr3 && !xi0 && !xi1 && !xi2 && !xi3) continue;
          wr[c0] = R4[0] * xr0 + R4[1] * xr1 + R4[2] * xr2 + R4[3] * xr3;
          wi[c0] = R4[0] * xi0 + R4[1] * xi1 + R4[2] * xi2 + R4[3] * xi3;
          wr[c1] = R4[4] * xr0 + R4[5] * xr1 + R4[6] * xr2 + R4[7] * xr3;
          wi[c1] = R4[4] * xi0 + R4[5] * xi1 + R4[6] * xi2 + R4[7] * xi3;
          wr[c2] = R4[8] * xr0 + R4[9] * xr1 + R4[10] * xr2 + R4[11] * xr3;
          wi[c2] = R4[8] * xi0 + R4[9] * xi1 + R4[10] * xi2 + R4[11] * xi3;
          wr[c3] = R4[12] * xr0 + R4[13] * xr1 + R4[14] * xr2 + R4[15] * xr3;
          wi[c3] = R4[12] * xi0 + R4[13] * xi1 + R4[14] * xi2 + R4[15] * xi3;
        }
      }
    }

    function applyMatchgateStep(a, b, M4) {
      const isWrap = (a === 0 && b === n - 1 && b !== a + 1);
      const sMidEven = isWrap ? (parityBit ^ r[a] ^ r[b]) : 0;
      const sMidOdd  = isWrap ? (sMidEven ^ 1) : 0;
      const sgnEven = ((r[a] ^ sMidEven) & 1) ? -1 : 1;
      const sgnOdd  = ((r[a] ^ sMidOdd) & 1) ? -1 : 1;

      const idx00 = (r[a] << 1) | r[b];
      const idx11 = ((1 ^ r[a]) << 1) | (1 ^ r[b]);
      const idx10 = ((1 ^ r[a]) << 1) | r[b];
      const idx01 = (r[a] << 1) | (1 ^ r[b]);

      const e00 = M4[idx00 * 4 + idx00], e01 = cm(M4[idx00 * 4 + idx11], sgnEven);
      const e10 = cm(M4[idx11 * 4 + idx00], sgnEven), e11 = M4[idx11 * 4 + idx11];
      const o00 = M4[idx10 * 4 + idx10], o01 = cm(M4[idx10 * 4 + idx01], sgnOdd);
      const o10 = cm(M4[idx01 * 4 + idx10], sgnOdd), o11 = M4[idx01 * 4 + idx01];

      const tau = [Tre[a * n + b], Tim[a * n + b]];
      const g0 = mgAddC(e00, mgMulC(e01, tau));
      const g1 = mgAddC(e10, mgMulC(e11, tau));
      const mag0 = Math.hypot(g0[0], g0[1]), mag1 = Math.hypot(g1[0], g1[1]);

      for (let i = 0; i < n; ++i) {
        if (i === a || i === b) continue;
        uRe[i] = Tre[a * n + i]; uIm[i] = Tim[a * n + i];
        vRe[i] = Tre[b * n + i]; vIm[i] = Tim[b * n + i];
      }

      if (mag0 >= mag1) {
        if (mag0 < 1e-300) { alphaRe = 0; alphaIm = 0; alphaExp = 0; return false; }
        const na = mgMulC([alphaRe, alphaIm], g0);
        alphaRe = na[0]; alphaIm = na[1]; normAlpha();
        const newTau = mgDivC(g1, g0), coef = mgDivC(e01, g0);
        if (coef[0] || coef[1]) {
          for (let i = 0; i < n; ++i) {
            if (i === a || i === b || (!uRe[i] && !uIm[i] && !vRe[i] && !vIm[i])) continue;
            const ui = [uRe[i], uIm[i]], vi = [vRe[i], vIm[i]];
            for (let j = i + 1; j < n; ++j) {
              if (j === a || j === b || (!uRe[j] && !uIm[j] && !vRe[j] && !vIm[j])) continue;
              const uj = [uRe[j], uIm[j]], vj = [vRe[j], vIm[j]];
              const dw = mgMulC(coef, mgSubC(mgMulC(ui, vj), mgMulC(vi, uj)));
              Tre[i * n + j] -= dw[0]; Tim[i * n + j] -= dw[1];
              Tre[j * n + i] += dw[0]; Tim[j * n + i] += dw[1];
            }
          }
        }
        for (let i = 0; i < n; ++i) {
          if (i === a || i === b) continue;
          if (!uRe[i] && !uIm[i] && !vRe[i] && !vIm[i]) continue;
          const ui = [uRe[i], uIm[i]], vi = [vRe[i], vIm[i]];
          const nu = mgDivC(mgAddC(mgMulC(o00, ui), mgMulC(o01, vi)), g0);
          const nv = mgDivC(mgAddC(mgMulC(o10, ui), mgMulC(o11, vi)), g0);
          Tre[a * n + i] = nu[0]; Tim[a * n + i] = nu[1];
          Tre[i * n + a] = -nu[0]; Tim[i * n + a] = -nu[1];
          Tre[b * n + i] = nv[0]; Tim[b * n + i] = nv[1];
          Tre[i * n + b] = -nv[0]; Tim[i * n + b] = -nv[1];
        }
        Tre[a * n + b] = newTau[0]; Tim[a * n + b] = newTau[1];
        Tre[b * n + a] = -newTau[0]; Tim[b * n + a] = -newTau[1];
      } else {
        const pab = (prefParity(a) ^ prefParity(b)) ? -1 : 1;
        const na = mgMulC([alphaRe, alphaIm], cm(g1, pab));
        alphaRe = na[0]; alphaIm = na[1]; normAlpha();
        const newTau = cm(mgDivC(g0, g1), -1), coef = mgDivC(e11, g1);
        if (coef[0] || coef[1]) {
          for (let i = 0; i < n; ++i) {
            if (i === a || i === b || (!uRe[i] && !uIm[i] && !vRe[i] && !vIm[i])) continue;
            const ui = [uRe[i], uIm[i]], vi = [vRe[i], vIm[i]];
            for (let j = i + 1; j < n; ++j) {
              if (j === a || j === b || (!uRe[j] && !uIm[j] && !vRe[j] && !vIm[j])) continue;
              const uj = [uRe[j], uIm[j]], vj = [vRe[j], vIm[j]];
              const dw = mgMulC(coef, mgSubC(mgMulC(ui, vj), mgMulC(vi, uj)));
              Tre[i * n + j] -= dw[0]; Tim[i * n + j] -= dw[1];
              Tre[j * n + i] += dw[0]; Tim[j * n + i] += dw[1];
            }
          }
        }
        for (let i = 0; i < n; ++i) {
          if (i === a || i === b) continue;
          if (!uRe[i] && !uIm[i] && !vRe[i] && !vIm[i]) continue;
          const ui = [uRe[i], uIm[i]], vi = [vRe[i], vIm[i]];
          const nu = mgDivC(mgAddC(mgMulC(o10, ui), mgMulC(o11, vi)), g1);
          const nv = cm(mgDivC(mgAddC(mgMulC(o00, ui), mgMulC(o01, vi)), g1), -1);
          Tre[a * n + i] = nu[0]; Tim[a * n + i] = nu[1];
          Tre[i * n + a] = -nu[0]; Tim[i * n + a] = -nu[1];
          Tre[b * n + i] = nv[0]; Tim[b * n + i] = nv[1];
          Tre[i * n + b] = -nv[0]; Tim[i * n + b] = -nv[1];
        }
        Tre[a * n + b] = newTau[0]; Tim[a * n + b] = newTau[1];
        Tre[b * n + a] = -newTau[0]; Tim[b * n + a] = -newTau[1];
        r[a] ^= 1; r[b] ^= 1;
      }
      return true;
    }

    // Normal-order existing 4-Majorana correlations against exp(1/2 b† T b†)|r>, fold all 0-body & 2-body
    // Wick contractions directly back into the single Spinor matrix (alpha, T), and apply Hodge exterior
    // pivoting on (a, b) when a non-Gaussian D_zz(delta) interaction acts:
    const nzF = new Int32Array(n);
    const nzMark = new Uint8Array(n);
    function foldQuarticsIntoSpinor(pivotPair) {
      if (!quartics.length) return [];
      let dAlpha = [0, 0];
      const dTre = new Float64Array(n * n), dTim = new Float64Array(n * n);
      let hasDT = false;
      const nextList = [];

      for (let qi = 0; qi < quartics.length; ++qi) {
        const {weight, vecs} = quartics[qi];
        const H_r = new Array(4), H_i = new Array(4), F_r = new Array(4), F_i = new Array(4);
        nzMark.fill(0);
        let nzLen = 0;
        for (let k = 0; k < 4; ++k) {
          const wr = vecs[k][0], wi = vecs[k][1];
          const fr = new Float64Array(n), fi = new Float64Array(n);
          const hr = new Float64Array(n), hi = new Float64Array(n);
          for (let q = 0; q < n; ++q) {
            const g0r = wr[2 * q], g0i = wi[2 * q], g1r = wr[2 * q + 1], g1i = wi[2 * q + 1];
            if (!g0r && !g0i && !g1r && !g1i) continue;
            const s = r[q] ? -1 : 1;
            const sr = -s * g1i, si = s * g1r;
            fr[q] = g0r + sr; fi[q] = g0i + si;
            hr[q] = g0r - sr; hi[q] = g0i - si;
          }
          for (let j = 0; j < n; ++j) {
            const hjr = hr[j], hji = hi[j];
            if (!hjr && !hji) continue;
            const jn = j * n;
            for (let m = 0; m < n; ++m) {
              const tr = Tre[jn + m], ti = Tim[jn + m];
              if (!tr && !ti) continue;
              fr[m] += hjr * tr - hji * ti;
              fi[m] += hjr * ti + hji * tr;
            }
          }
          for (let m = 0; m < n; ++m) {
            if ((fr[m] || fi[m]) && !nzMark[m]) { nzMark[m] = 1; nzF[nzLen++] = m; }
          }
          H_r[k] = hr; H_i[k] = hi; F_r[k] = fr; F_i[k] = fi;
        }
        nzF.subarray(0, nzLen).sort();

        const cR = new Float64Array(16), cI = new Float64Array(16);
        for (let ia = 0; ia < 4; ++ia) {
          for (let ib = ia + 1; ib < 4; ++ib) {
            let sr = 0, si = 0;
            for (let idx = 0; idx < nzLen; ++idx) {
              const j = nzF[idx];
              const hjr = H_r[ia][j], hji = H_i[ia][j];
              if (!hjr && !hji) continue;
              sr += hjr * F_r[ib][j] - hji * F_i[ib][j];
              si += hjr * F_i[ib][j] + hji * F_r[ib][j];
            }
            cR[ia * 4 + ib] = sr; cI[ia * 4 + ib] = si;
          }
        }
        const c01 = [cR[1], cI[1]], c02 = [cR[2], cI[2]], c03 = [cR[3], cI[3]];
        const c12 = [cR[6], cI[6]], c13 = [cR[7], cI[7]], c23 = [cR[11], cI[11]];
        const pf0 = mgAddC(mgSubC(mgMulC(c01, c23), mgMulC(c02, c13)), mgMulC(c03, c12));
        if (pf0[0] || pf0[1]) dAlpha = mgAddC(dAlpha, mgMulC(weight, pf0));

        const pairs = [[c01, 2, 3], [[-c02[0], -c02[1]], 1, 3], [c03, 1, 2], [c12, 0, 3], [[-c13[0], -c13[1]], 0, 2], [c23, 0, 1]];
        for (let pi = 0; pi < 6; ++pi) {
          const [cw, i1, i2] = pairs[pi];
          const wc = mgMulC(weight, cw);
          if (Math.hypot(wc[0], wc[1]) < 1e-18) continue;
          hasDT = true;
          const f1r = F_r[i1], f1i = F_i[i1], f2r = F_r[i2], f2i = F_i[i2];
          for (let ia = 0; ia < nzLen; ++ia) {
            const p = nzF[ia];
            const a1r = f1r[p], a1i = f1i[p], a2r = f2r[p], a2i = f2i[p];
            if (!a1r && !a1i && !a2r && !a2i) continue;
            for (let ib = ia + 1; ib < nzLen; ++ib) {
              const q = nzF[ib];
              const wr12 = (a1r * f2r[q] - a1i * f2i[q]) - (f1r[q] * a2r - f1i[q] * a2i);
              const wi12 = (a1r * f2i[q] + a1i * f2r[q]) - (f1r[q] * a2i + f1i[q] * a2r);
              if (!wr12 && !wi12) continue;
              const dtr = wc[0] * wr12 - wc[1] * wi12, dti = wc[0] * wi12 + wc[1] * wr12;
              dTre[p * n + q] += dtr; dTim[p * n + q] += dti;
              dTre[q * n + p] -= dtr; dTim[q * n + p] -= dti;
            }
          }
        }

        if (!pivotPair) {
          let qMask = 0n;
          for (let idx = 0; idx < nzLen; ++idx) qMask |= bit(nzF[idx]);
          if (nzLen >= 4) nextList.push({weight, F_r, F_i, qMask});
          continue;
        }

        const {a, b, mA, mB, mAB} = pivotPair;
        let wCur = [weight[0], weight[1]];
        let pivA = -1, bestA = 0;
        for (let k = 0; k < 4; ++k) {
          const m = Math.hypot(F_r[k][a], F_i[k][a]);
          if (m > bestA) { bestA = m; pivA = k; }
        }
        if (bestA > 1e-15 && pivA !== 0) {
          let t = F_r[0]; F_r[0] = F_r[pivA]; F_r[pivA] = t;
          t = F_i[0]; F_i[0] = F_i[pivA]; F_i[pivA] = t;
          wCur = [-wCur[0], -wCur[1]];
        }
        if (bestA > 1e-15) {
          const pa = [F_r[0][a], F_i[0][a]];
          for (let k = 1; k < 4; ++k) {
            const fk = [F_r[k][a], F_i[k][a]];
            if (!fk[0] && !fk[1]) continue;
            const fac = mgDivC(fk, pa);
            for (let idx = 0; idx < nzLen; ++idx) {
              const q = nzF[idx];
              const sub = mgMulC(fac, [F_r[0][q], F_i[0][q]]);
              F_r[k][q] -= sub[0]; F_i[k][q] -= sub[1];
            }
          }
        }
        const colB = bestA > 1e-15 ? 1 : 0;
        let pivB = -1, bestB = 0;
        for (let k = colB; k < 4; ++k) {
          const m = Math.hypot(F_r[k][b], F_i[k][b]);
          if (m > bestB) { bestB = m; pivB = k; }
        }
        if (bestB > 1e-15 && pivB !== colB) {
          let t = F_r[colB]; F_r[colB] = F_r[pivB]; F_r[pivB] = t;
          t = F_i[colB]; F_i[colB] = F_i[pivB]; F_i[pivB] = t;
          wCur = [-wCur[0], -wCur[1]];
        }
        if (bestB > 1e-15) {
          const pb = [F_r[colB][b], F_i[colB][b]];
          for (let k = 0; k < 4; ++k) {
            if (k === colB) continue;
            const fk = [F_r[k][b], F_i[k][b]];
            if (!fk[0] && !fk[1]) continue;
            const fac = mgDivC(fk, pb);
            for (let idx = 0; idx < nzLen; ++idx) {
              const q = nzF[idx];
              const sub = mgMulC(fac, [F_r[colB][q], F_i[colB][q]]);
              F_r[k][q] -= sub[0]; F_i[k][q] -= sub[1];
            }
          }
        }
        const paOld = [F_r[0][a], F_i[0][a]];
        const pbOld = bestA > 1e-15 ? [F_r[1][b], F_i[1][b]] : [0, 0];
        for (let k = 0; k < 4; ++k) {
          const na = mgMulC([F_r[k][a], F_i[k][a]], mA);
          const nb = mgMulC([F_r[k][b], F_i[k][b]], mB);
          F_r[k][a] = na[0]; F_i[k][a] = na[1];
          F_r[k][b] = nb[0]; F_i[k][b] = nb[1];
        }
        let normProd = 1;
        for (let k = 0; k < 4; ++k) {
          let s2 = 0;
          for (let idx = 0; idx < nzLen; ++idx) {
            const q = nzF[idx];
            s2 += F_r[k][q] * F_r[k][q] + F_i[k][q] * F_i[k][q];
          }
          normProd *= Math.sqrt(s2);
        }
        if (Math.hypot(wCur[0], wCur[1]) * normProd > 1e-16) {
          nextList.push({
            weight: wCur,
            vecs: [
              makeBogMajoranaVec(F_r[0], F_i[0]),
              makeBogMajoranaVec(F_r[1], F_i[1]),
              makeBogMajoranaVec(F_r[2], F_i[2]),
              makeBogMajoranaVec(F_r[3], F_i[3]),
            ],
          });
        }
        if (bestA > 1e-15 && bestB > 1e-15 && nextList.length < MAX_QUARTICS) {
          const dmExtra = mgMulC(wCur, mgMulC(mgSubC(mAB, mgMulC(mA, mB)), mgMulC(paOld, pbOld)));
          let n2 = 0, n3 = 0;
          for (let idx = 0; idx < nzLen; ++idx) {
            const q = nzF[idx];
            n2 += F_r[2][q] * F_r[2][q] + F_i[2][q] * F_i[2][q];
            n3 += F_r[3][q] * F_r[3][q] + F_i[3][q] * F_i[3][q];
          }
          if (Math.hypot(dmExtra[0], dmExtra[1]) * Math.sqrt(n2 * n3) > 1e-16) {
            const eaR = new Float64Array(n), eaI = new Float64Array(n); eaR[a] = 1;
            const ebR = new Float64Array(n), ebI = new Float64Array(n); ebR[b] = 1;
            nextList.push({
              weight: dmExtra,
              vecs: [
                makeBogMajoranaVec(eaR, eaI),
                makeBogMajoranaVec(ebR, ebI),
                makeBogMajoranaVec(F_r[2], F_i[2]),
                makeBogMajoranaVec(F_r[3], F_i[3]),
              ],
            });
          }
        }
      }

      const onePlus = [1 + dAlpha[0], dAlpha[1]];
      if (dAlpha[0] || dAlpha[1]) {
        const na = mgMulC([alphaRe, alphaIm], onePlus);
        alphaRe = na[0]; alphaIm = na[1]; normAlpha();
      }
      if (hasDT) {
        for (let idx = 0; idx < n * n; ++idx) {
          if (!dTre[idx] && !dTim[idx]) continue;
          const sc = mgDivC([dTre[idx], dTim[idx]], onePlus);
          Tre[idx] += sc[0]; Tim[idx] += sc[1];
        }
      }
      if (dAlpha[0] || dAlpha[1]) {
        for (let i = 0; i < nextList.length; ++i) nextList[i].weight = mgDivC(nextList[i].weight, onePlus);
      }
      return nextList;
    }

    // For a block that closes at fourth order, retain the independent
    // four-mode correlations until readout brings it back to pairs. The
    // initial fourth moment is Wick's Pfaffian. A phase-controlled update
    // need not satisfy that identity. Ratios include Jordan-Wigner signs.
    let fourth = [];
    function pairRatio(a,b) {
      const idx = Math.min(a,b)*n + Math.max(a,b);
      return cm([Tre[idx],Tim[idx]],prefParity(a)^prefParity(b) ? -1 : 1);
    }
    function setPair(a,b,z) {
      if (a>b) [a,b]=[b,a];
      const s = prefParity(a)^prefParity(b) ? -1 : 1;
      Tre[a*n+b]=s*z[0]; Tim[a*n+b]=s*z[1];
      Tre[b*n+a]=-s*z[0]; Tim[b*n+a]=-s*z[1];
    }
    function minor(mask) {
      if (!mask) return P1;
      const stored = fourth.find(f => f.mask === mask);
      if (stored) return stored.z;
      const [i,j,k,l] = Array.from(_bits(mask),indexOfBit);
      if (k === undefined) return pairRatio(i,j);
      return mgAddC(mgSubC(mgMulC(pairRatio(i,j),pairRatio(k,l)),
        mgMulC(pairRatio(i,k),pairRatio(j,l))),mgMulC(pairRatio(i,l),pairRatio(j,k)));
    }
    // Change the reference only after every old moment has been read.
    function changeChart(axes,pivot,coefficient,keepFourth=true) {
      const base = coefficient(pivot), pairs = [], next = [];
      function ratio(mask) { return mgDivC(coefficient(pivot ^ mask),base); }
      for (let i=0; i<axes.length; ++i) for (let j=0; j<i; ++j) {
        const a=axes[i], b=axes[j], pair=bit(a)|bit(b);
        pairs.push([a,b,ratio(pair)]);
        if (!keepFourth) continue;
        for (let k=0; k<j; ++k) for (let l=0; l<k; ++l) {
          const mask = pair | bit(axes[k]) | bit(axes[l]);
          next.push({mask,z:ratio(mask)});
        }
      }
      [alphaRe,alphaIm] = mgMulC([alphaRe,alphaIm],base);
      normAlpha();
      for (const b of _bits(pivot)) r[indexOfBit(b)] ^= 1;
      for (const [i,j,z] of pairs) setPair(i,j,z);
      fourth = next;
    }
    function applyFourth(spectators,a,b,U,fixed,weights) {
      const flip = bit(a)|bit(b);
      function rotated(mask) {
        const v = r[a] ^ Number(Boolean(mask & bit(a)));
        let t = fixed;
        for (let k=0; k<spectators.length; ++k) {
          const j = spectators[k];
          if (r[j] ^ Number(Boolean(mask & bit(j)))) t += weights[k];
        }
        const z = sincos(v ? -t : t);
        return mgAddC(mgMulC(U[3*v],minor(mask)),mgMulC(U[1+v],mgMulC(z,minor(mask^flip))));
      }
      const pivot = Math.hypot(...rotated(flip)) > Math.hypot(...rotated(0n)) ? flip : 0n;
      changeChart([...spectators,a,b],pivot,rotated);
    }
    function pinFourth(q,v) {
      const b=bit(q);
      if (r[q]===v) {
        fourth = fourth.filter(f => !(f.mask & b));
      } else {
        let support=0n, best=0, pivot=0n;
        for (const f of fourth) {
          support |= f.mask;
          if (!(f.mask & b)) continue;
          const size=Math.hypot(...f.z);
          if (size>best) { best=size; pivot=f.mask; }
        }
        const axes = Array.from(_bits(support & ~b), indexOfBit);
        for (const j of axes) {
          const size=Math.hypot(...pairRatio(q,j));
          if (size>best) { best=size; pivot=b|bit(j); }
        }
        if (!pivot) { alphaRe=alphaIm=0; fourth=[]; return; }
        changeChart(axes,pivot,minor);
      }
      for (let j=0; j<n; ++j) Tre[q*n+j]=Tim[q*n+j]=Tre[j*n+q]=Tim[j*n+q]=0;
    }
    // In the current chart gamma(x) produces one creation vector X.
    // Acting with c + s gamma(x) gamma(y) multiplies the scalar by d
    // and adds (s/d) X wedge Y to the pairing matrix. This is one
    // Gaussian rotation, with no sum over occupied subsets.
    function applyPlane(x,y,c,s) {
      function creation(v) {
        const out=[];
        for(let j=0;j<n;++j) {
          let re=v[2*j], im=r[j] ? -v[2*j+1] : v[2*j+1];
          for(let k=0;k<n;++k) {
            const a=v[2*k], b=r[k] ? v[2*k+1] : -v[2*k+1];
            const i=k*n+j;
            re+=a*Tre[i]-b*Tim[i];
            im+=a*Tim[i]+b*Tre[i];
          }
          out.push([re,im]);
        }
        return out;
      }
      const X=creation(x),Y=creation(y);
      let d=[c,0];
      for(let i=0;i<n;++i) d=mgAddC(d,cm(mgMulC([x[2*i],r[i]?x[2*i+1]:-x[2*i+1]],Y[i]),s));
      function wedge(i,j) {return cm(mgSubC(mgMulC(X[i],Y[j]),mgMulC(X[j],Y[i])),s);}
      let best=0,pivot=0n;
      for(let i=0;i<n;++i) for(let j=i+1;j<n;++j) {
        const v=wedge(i,j), amp=mgAddC(v,mgMulC(d,[Tre[i*n+j],Tim[i*n+j]]));
        const norm=amp[0]**2+amp[1]**2;
        if(norm>best){best=norm;pivot=bit(i)|bit(j);}
      }
      if(pivot && best>64*(d[0]**2+d[1]**2)) {
        // Evaluate the new reference and pair ratios without dividing
        // by a vanishing overlap with the old reference.
        function w(i,j) {return cm(wedge(i,j),prefParity(i)^prefParity(j)?-1:1);}
        function coefficient(mask) {
          if (!mask) return d;
          const [i,j,k,l]=Array.from(_bits(mask),indexOfBit);
          const z=mgMulC(d,minor(mask));
          if (k===undefined) return mgAddC(z,w(i,j));
          function cross(a,b,c,d) {
            return mgAddC(mgMulC(w(a,b),pairRatio(c,d)),mgMulC(pairRatio(a,b),w(c,d)));
          }
          return mgAddC(z,mgAddC(mgSubC(cross(i,j,k,l),cross(i,k,j,l)),cross(i,l,j,k)));
        }
        changeChart(Array.from(r.keys()),pivot,coefficient,false);
      } else {
        [alphaRe,alphaIm]=mgMulC([alphaRe,alphaIm],d);
        normAlpha();
        for(let i=0;i<n;++i) for(let j=i+1;j<n;++j) {
          const [a,b]=mgDivC(wedge(i,j),d);
          Tre[i*n+j]+=a;Tim[i*n+j]+=b;
          Tre[j*n+i]=-Tre[i*n+j];Tim[j*n+i]=-Tim[i*n+j];
        }
      }
      if(liveGamma) {
        const W=2*n;
        for(const step of [1,W]) for(let j=0;j<W;++j) {
          let u=0,v=0;
          const start=step===1 ? j*W : j;
          for(let i=0;i<W;++i) {
            u+=x[i]*liveGamma[start+i*step];
            v+=y[i]*liveGamma[start+i*step];
          }
          const a=2*s*(c*v-s*u), b=-2*s*(c*u+s*v);
          for(let i=0;i<W;++i) liveGamma[start+i*step]+=a*x[i]+b*y[i];
        }
      }
    }
    // Exchange both axes of the pairing matrix. Occupied pairs change
    // sign, including those in the fourth-order term relative to r.
    function exchangeModes(a,b) {
      for (const f of fourth) {
        const i=Number(Boolean(f.mask & bit(a))), j=Number(Boolean(f.mask & bit(b)));
        if (((r[a]^i) & (r[b]^j)) !== (r[a]&r[b])) f.z=cm(f.z,-1);
        if (i!==j) f.mask ^= bit(a)|bit(b);
      }
      if (r[a] && r[b]) { alphaRe = -alphaRe; alphaIm = -alphaIm; }
      const old = r[a]; r[a] = r[b]; r[b] = old;
      const rowA = a*n, rowB = b*n;
      for (let i=0; i<n; ++i) {
        if (i === a || i === b) continue;
        const ar = Tre[rowA+i], ai = Tim[rowA+i];
        const br = Tre[rowB+i], bi = Tim[rowB+i];
        Tre[rowA+i] = br; Tim[rowA+i] = bi;
        Tre[rowB+i] = ar; Tim[rowB+i] = ai;
        Tre[i*n+a] = -br; Tim[i*n+a] = -bi;
        Tre[i*n+b] = -ar; Tim[i*n+b] = -ai;
      }
      Tre[rowA+b] *= -1; Tim[rowA+b] *= -1;
      Tre[rowB+a] *= -1; Tim[rowB+a] *= -1;
    }
    let cachedGamma = null;
    function covariance() { return liveGamma ??= getGamma(); }
    function probabilityOne(q) {
      if (!fourth.length) {
        const z = covariance()[2*q*(2*n)+2*q+1];
        return Math.min(1,Math.max(0,(1-z)/2));
      }
      // In a closed block the scalar, pairs and fourth moments exhaust
      // the norm. Take the ratio before multiplying by the common scale.
      let total = 1, flipped = 0;
      for (let a=0; a<n; ++a) for (let b=0; b<a; ++b) {
        const i = a*n+b, weight = Tre[i]**2 + Tim[i]**2;
        total += weight;
        if (a===q || b===q) flipped += weight;
      }
      for (const f of fourth) {
        const weight = f.z[0]**2 + f.z[1]**2;
        total += weight;
        if (f.mask & bit(q)) flipped += weight;
      }
      return r[q] ? 1-flipped/total : flipped/total;
    }
    function snapshot() {
      return {alphaRe,alphaIm,alphaExp,r:r.slice(),Tre:Tre.slice(),Tim:Tim.slice(),
        fourth:fourth.map(f => ({...f})),gamma:liveGamma?.slice()};
    }
    if (compiled.initial) {
      const state = compiled.initial;
      ({alphaRe,alphaIm,alphaExp}=state);
      r.set(state.r);
      Tre.set(state.Tre);
      Tim.set(state.Tim);
      fourth=state.fourth.map(f => ({...f}));
      liveGamma=state.gamma?.slice();
    }
    const operations = compiled.run ? compiled.run(covariance,probabilityOne,snapshot) : compiled;
    for (const step of operations) {
      if (step[0] === "plane") {
        applyPlane(...step.slice(1));
        continue;
      }
      if (step[0] === "fourth") {
        liveGamma = null;
        applyFourth(...step.slice(1));
        continue;
      }
      if (step[0] === "pin") {
        liveGamma = null;
        const [,q,v]=step;
        if (fourth.some(f => f.mask & bit(q))) {
          pinFourth(q,v);
          continue;
        }
        if (r[q]===v) {
          for(let j=0;j<n;++j) Tre[q*n+j]=Tim[q*n+j]=Tre[j*n+q]=Tim[j*n+q]=0;
        } else {
          let best=0, p=-1;
          for(let j=0;j<n;++j) {
            const m=Math.hypot(Tre[q*n+j],Tim[q*n+j]);
            if(m>best){p=j;best=m;}
          }
          if(p<0){alphaRe=alphaIm=0;continue;}
          // Move a nonzero pivot next to q for the projection, then
          // restore the original order before taking the next step.
          let a=p;
          while (a<q-1){exchangeModes(a,a+1);++a;}
          while (a>q+1){exchangeModes(a-1,a);--a;}
          const M=Array(16).fill(Z0);
          for(let j=0;j<4;++j) if((j>>(q<a?1:0)&1)===v) M[5*j]=P1;
          applyMatchgateStep(Math.min(q,a),Math.max(q,a),M);
          while(a>p){exchangeModes(a-1,a);--a;}
          while(a<p){exchangeModes(a,a+1);++a;}
        }
        continue;
      }
      if (step[0] === "fswap") {
        if (liveGamma) {
          const W = 2*n, a=2*step[1], b=2*step[2];
          for (let k=0; k<2; ++k) {
            const i = a+k, j=b+k;
            for (let p=0; p<W; ++p) {
              const v=liveGamma[i*W+p];
              liveGamma[i*W+p] = liveGamma[j*W+p];
              liveGamma[j*W+p] = v;
            }
            for (let p=0; p<W; ++p) {
              const v=liveGamma[p*W+i];
              liveGamma[p*W+i] = liveGamma[p*W+j];
              liveGamma[p*W+j] = v;
            }
          }
        }
        exchangeModes(step[1],step[2]);
        continue;
      }
      if (step[0] === "d1") {
        const [, q, d0, d1] = step;
        const stay = r[q] ? d1 : d0, flip = r[q] ? d0 : d1;
        const na = mgMulC([alphaRe, alphaIm], stay);
        alphaRe = na[0]; alphaIm = na[1]; normAlpha();
        const mult = mgDivC(flip, stay);
        if (liveGamma) {
          const [c,s]=mgDivC(d1,d0);
          rotateCovariance(2*q,2,[c,-s,s,c]);
        }
        for (const f of fourth) if (f.mask & bit(q)) f.z=mgMulC(f.z,mult);
        rotateQuarticsMode1(q, mult);
        for (let j = 0; j < n; ++j) {
          if (j === q) continue;
          const idx = q * n + j;
          if (!Tre[idx] && !Tim[idx]) continue;
          const nt = mgMulC([Tre[idx], Tim[idx]], mult);
          Tre[idx] = nt[0]; Tim[idx] = nt[1];
          Tre[j * n + q] = -nt[0]; Tim[j * n + q] = -nt[1];
        }
        continue;
      }
      if (step[0] === "m2") {
        const [, a, b, M4] = step;
        if (liveGamma || quartics.length > 0) rotateQuarticsM4(a, b, M4);
        if (!applyMatchgateStep(a, b, M4)) break;
        continue;
      }

      // Universal parity-conserving 2-qubit block ["p2", a, b, U4]: factor U4 = D_zz(delta) * M4
      const [, a, b, U4] = step;
      const {c:c4, s:s4, M:M4} = spinorParityFactor(U4);
      if (quartics.length > 0) rotateQuarticsM4(a, b, M4);
      if (!applyMatchgateStep(a, b, M4)) break;

      if (Math.abs(s4) <= 1e-14) continue;
      const diag = [[c4, s4], [c4, -s4], [c4, -s4], [c4, s4]];
      const dStay = diag[(r[a] << 1) | r[b]];
      const mA  = mgDivC(diag[((1 ^ r[a]) << 1) | r[b]], dStay);
      const mB  = mgDivC(diag[(r[a] << 1) | (1 ^ r[b])], dStay);
      const mAB = mgDivC(diag[((1 ^ r[a]) << 1) | (1 ^ r[b])], dStay);

      // Fast O(1) active-lightcone check: only fold quartics if (a, b) touches T or any quartic vector
      let touchesQ = false;
      if (quartics.length > 0) {
        for (let j = 0; j < n && !touchesQ; ++j) {
          if (Tre[a * n + j] || Tim[a * n + j] || Tre[b * n + j] || Tim[b * n + j]) touchesQ = true;
        }
        for (let qi = 0; qi < quartics.length && !touchesQ; ++qi) {
          const vecs = quartics[qi].vecs;
          for (let k = 0; k < 4; ++k) {
            const wr = vecs[k][0], wi = vecs[k][1];
            if (wr[2 * a] || wi[2 * a] || wr[2 * a + 1] || wi[2 * a + 1] ||
                wr[2 * b] || wi[2 * b] || wr[2 * b + 1] || wi[2 * b + 1]) {
              touchesQ = true;
              break;
            }
          }
        }
        if (touchesQ) {
          const updatedQ = foldQuarticsIntoSpinor({a, b, mA, mB, mAB});
          quartics.length = 0;
          for (let i = 0; i < updatedQ.length; ++i) quartics.push(updatedQ[i]);
        }
      }

      const uOldR = new Float64Array(n), uOldI = new Float64Array(n);
      const vOldR = new Float64Array(n), vOldI = new Float64Array(n);
      let hasU = false, hasV = false;
      for (let j = 0; j < n; ++j) {
        if (j === a || j === b) continue;
        const ur = Tre[a * n + j], ui = Tim[a * n + j];
        const vr = Tre[b * n + j], vi = Tim[b * n + j];
        uOldR[j] = ur; uOldI[j] = ui;
        vOldR[j] = vr; vOldI[j] = vi;
        if (Math.abs(ur) + Math.abs(ui) > 1e-16) hasU = true;
        if (Math.abs(vr) + Math.abs(vi) > 1e-16) hasV = true;
      }
      const na = mgMulC([alphaRe, alphaIm], dStay);
      alphaRe = na[0]; alphaIm = na[1]; normAlpha();
      if (hasU) {
        for (let j = 0; j < n; ++j) {
          if (j === a || j === b || (!uOldR[j] && !uOldI[j])) continue;
          const ua = mgMulC([uOldR[j], uOldI[j]], mA);
          Tre[a * n + j] = ua[0]; Tim[a * n + j] = ua[1];
          Tre[j * n + a] = -ua[0]; Tim[j * n + a] = -ua[1];
        }
      }
      if (hasV) {
        for (let j = 0; j < n; ++j) {
          if (j === a || j === b || (!vOldR[j] && !vOldI[j])) continue;
          const vb = mgMulC([vOldR[j], vOldI[j]], mB);
          Tre[b * n + j] = vb[0]; Tim[b * n + j] = vb[1];
          Tre[j * n + b] = -vb[0]; Tim[j * n + b] = -vb[1];
        }
      }
      if (Tre[a * n + b] || Tim[a * n + b]) {
        const tn = mgMulC([Tre[a * n + b], Tim[a * n + b]], mAB);
        Tre[a * n + b] = tn[0]; Tim[a * n + b] = tn[1];
        Tre[b * n + a] = -tn[0]; Tim[b * n + a] = -tn[1];
      }
      if (hasU && hasV && quartics.length < MAX_QUARTICS) {
        const dm = mgSubC(mgMulC(mA, mB), mAB);
        const eaR = new Float64Array(n), eaI = new Float64Array(n); eaR[a] = 1;
        const ebR = new Float64Array(n), ebI = new Float64Array(n); ebR[b] = 1;
        quartics.push({
          weight: dm,
          vecs: [
            makeBogMajoranaVec(eaR, eaI),
            makeBogMajoranaVec(ebR, ebI),
            makeBogMajoranaVec(uOldR, uOldI),
            makeBogMajoranaVec(vOldR, vOldI),
          ],
        });
      }
    }

    liveGamma = null;
    const pureQ = quartics.length > 0 ? foldQuarticsIntoSpinor(null) : [];

    function addScaledPf(aRe, aIm, aExp, bRe, bIm, bExp) {
      if (!bRe && !bIm) return [aRe, aIm, aExp];
      if (!aRe && !aIm) return [bRe, bIm, bExp];
      const eMax = Math.max(aExp, bExp);
      const da = aExp - eMax, db = bExp - eMax;
      const sa = da < -1020 ? 0 : 2 ** da, sb = db < -1020 ? 0 : 2 ** db;
      let re = aRe * sa + bRe * sb, im = aIm * sa + bIm * sb, exp = eMax;
      const mag = Math.max(Math.abs(re), Math.abs(im));
      if (mag && (mag < 2**-200 || mag > 2**200)) {
        const sh = Math.floor(Math.log2(mag)), sc = 2**(-sh);
        re *= sc; im *= sc; exp += sh;
      }
      return [re, im, exp];
    }

    function logicalToRing(address) {
      if (!at) return address;
      let ringWord = 0n;
      for (let p = 0; p < n; ++p) {
        if ((address >> BigInt(at[p])) & 1n) ringWord |= bit(p);
      }
      return ringWord;
    }

    function ringToLogical(ringWord) {
      if (!at) return ringWord;
      let logicalWord = 0n;
      for (let p = 0; p < n; ++p) {
        if ((ringWord >> BigInt(p)) & 1n) logicalWord |= bit(at[p]);
      }
      return logicalWord;
    }

    function rawValue(address,progress) {
      if (!alphaRe && !alphaIm) return czero;
      const xRingOut = logicalToRing(address);
      const xPre = xRingOut ^ termFlipMask;
      let tPhRe = 1, tPhIm = 0;
      if (termFlipMask) {
        for (let q = 0; q < n; ++q) {
          if (!(termFlipMask & bit(q))) continue;
          const ph = ((xRingOut >> BigInt(q)) & 1n) ? termPhase1[q] : termPhase0[q];
          const np = mgMulC([tPhRe, tPhIm], ph);
          tPhRe = np[0]; tPhIm = np[1];
        }
      }
      const diff = [];
      let diffMask = 0n;
      for (let q = 0; q < n; ++q) {
        const xq = Number((xPre >> BigInt(q)) & 1n);
        if (xq !== r[q]) { diff.push(q); diffMask |= bit(q); }
      }
      if (diff.length & 1) return czero;
      let jwFlip = 0, pref = 0, ptr = 0;
      for (let q = 0; q < n && ptr < diff.length; ++q) {
        if (q === diff[ptr]) { jwFlip ^= pref; ++ptr; }
        pref ^= r[q];
      }
      const K = diff.length;
      const subRe = new Float64Array(K * K), subIm = new Float64Array(K * K);
      for (let i = 0; i < K; ++i) {
        const ri = diff[i] * n, iK = i * K;
        for (let j = i + 1; j < K; ++j) {
          subRe[iK + j] = Tre[ri + diff[j]];
          subIm[iK + j] = Tim[ri + diff[j]];
        }
      }
      let [totRe, totIm, totExp] = complexPfaffian(subRe, subIm, K);
      if (K >= 4 && pureQ.length > 0) {
        const M = K + 4;
        const br = new Float64Array(M * M), bi = new Float64Array(M * M);
        for (let pqIdx = 0; pqIdx < pureQ.length; ++pqIdx) {
          progress?.((pqIdx+1)/(pureQ.length+1));
          const {weight, F_r, F_i, qMask} = pureQ[pqIdx];
          let ov = diffMask & qMask, ovCnt = 0;
          while (ov && ovCnt < 4) { ov &= ov - 1n; ++ovCnt; }
          if (ovCnt < 4) continue;
          br.fill(0); bi.fill(0);
          for (let a = 0; a < 4; ++a) {
            const fra = F_r[a], fia = F_i[a], aM = a * M + 4;
            for (let u = 0; u < K; ++u) {
              const dq = diff[u];
              br[aM + u] = fra[dq];
              bi[aM + u] = fia[dq];
            }
          }
          for (let i = 0; i < K; ++i) {
            const iK = i * K, dst = (4 + i) * M + 4;
            for (let j = i + 1; j < K; ++j) {
              br[dst + j] = subRe[iK + j];
              bi[dst + j] = subIm[iK + j];
            }
          }
          const [qRe, qIm, qExp] = complexPfaffian(br, bi, M, M, true);
          if (qRe || qIm) {
            const wr = weight[0] * qRe - weight[1] * qIm;
            const wi = weight[0] * qIm + weight[1] * qRe;
            [totRe, totIm, totExp] = addScaledPf(totRe, totIm, totExp, wr, wi, qExp);
          }
        }
      }
      if (!totRe && !totIm) return czero;
      const sgn = jwFlip ? -1 : 1;
      const baseRe = sgn * (alphaRe * totRe - alphaIm * totIm);
      const baseIm = sgn * (alphaRe * totIm + alphaIm * totRe);
      const finRe = baseRe * tPhRe - baseIm * tPhIm;
      const finIm = baseRe * tPhIm + baseIm * tPhRe;
      return phaseScalar(finRe, finIm, alphaExp + totExp);
    }
    function value(address,progress) {
      return scored(phaseValue(rawValue(address,progress)));
    }

    // The projected state is alpha (1 + sum w_i Q_i) |T>, where each
    // Q_i creates four orbitals. Wick contractions give its squared norm
    // relative to |T> without enumerating basis states.
    function projectedNorm(Kr, Ki, Tr, Ti) {
      const conjugate = ([x,y]) => [x,-y];
      function apply(R,I,q,a) {
        const re = new Float64Array(n), im = new Float64Array(n);
        for (let j=0; j<n; ++j) {
          const x=q.F_r[a][j], y=q.F_i[a][j];
          if (!x && !y) continue;
          for (let i=0; i<n; ++i) {
            const k=i*n+j;
            re[i]+=R[k]*x-I[k]*y;
            im[i]+=R[k]*y+I[k]*x;
          }
        }
        return [re,im];
      }
      function dot(q,a,[re,im],bra) {
        let x=0,y=0;
        for (let i=0; i<n; ++i) {
          const u=q.F_r[a][i], v=bra ? -q.F_i[a][i] : q.F_i[a][i];
          x+=u*re[i]-v*im[i];
          y+=u*im[i]+v*re[i];
        }
        return [x,y];
      }
      const pf = (R,I,d) => {
        const [x,y,e]=complexPfaffian(R,I,d);
        return [x*2**e,y*2**e];
      };
      // <c c†> = K, <c† c†> = conjugate(K T).
      const negTi=Ti.map(x=>-x);
      const terms=pureQ.map(q=>{
        const R=new Float64Array(16), I=new Float64Array(16), cross=[];
        for (let b=0; b<4; ++b) {
          cross.push(apply(Kr,Ki,q,b));
          const col=apply(Tr,negTi,q,b);
          for (let a=0; a<b; ++a) [R[4*a+b],I[4*a+b]]=dot(q,a,col,false);
        }
        return {q,R,I,cross};
      });
      let norm=1;
      const R=new Float64Array(64), I=new Float64Array(64);
      for (let i=0; i<terms.length; ++i) {
        const left=terms[i];
        norm+=2*mgMulC(left.q.weight,pf(left.R,left.I,4))[0];
        for (let j=0; j<=i; ++j) {
          const right=terms[j];
          // Reversing four bra operators has even parity.
          for (let a=0; a<4; ++a) {
            for (let b=a+1; b<4; ++b) {
              const k=8*a+b, h=4*a+b;
              R[k]=-left.R[h]; I[k]=left.I[h];
              R[k+36]=right.R[h]; I[k+36]=right.I[h];
            }
            for (let b=0; b<4; ++b) {
              const k=8*a+4+b;
              [R[k],I[k]]=dot(left.q,a,right.cross[b],true);
            }
          }
          const w=mgMulC(conjugate(left.q.weight),right.q.weight);
          norm+=(i===j ? 1 : 2)*mgMulC(w,pf(R,I,8))[0];
        }
      }
      return norm;
    }

    function getGamma() {
      if (cachedGamma) return cachedGamma;
      const augRe = new Float64Array(n * 2 * n), augIm = new Float64Array(n * 2 * n);
      const W2 = 2 * n;
      for (let i = 0; i < n; ++i) {
        augRe[i * W2 + i] = 1;
        augRe[i * W2 + (n + i)] = 1;
        for (let j = 0; j < n; ++j) {
          let sr = 0, si = 0;
          for (let k = 0; k < n; ++k) {
            const air = Tre[i * n + k], aii = Tim[i * n + k];
            const bjr = Tre[j * n + k], bji = Tim[j * n + k];
            sr += air * bjr + aii * bji;
            si += aii * bjr - air * bji;
          }
          augRe[i * W2 + j] += sr;
          augIm[i * W2 + j] += si;
        }
      }
      let logDet = 0;
      for (let col = 0; col < n; ++col) {
        let piv = col, best = 0;
        for (let row = col; row < n; ++row) {
          const m = Math.hypot(augRe[row * W2 + col], augIm[row * W2 + col]);
          if (m > best) { best = m; piv = row; }
        }
        logDet += Math.log2(best);
        if (piv !== col) {
          for (let k = 0; k < W2; ++k) {
            let t = augRe[col * W2 + k]; augRe[col * W2 + k] = augRe[piv * W2 + k]; augRe[piv * W2 + k] = t;
            t = augIm[col * W2 + k]; augIm[col * W2 + k] = augIm[piv * W2 + k]; augIm[piv * W2 + k] = t;
          }
        }
        const pr = augRe[col * W2 + col], pi = augIm[col * W2 + col], pd = pr * pr + pi * pi;
        for (let k = col; k < W2; ++k) {
          const xr = augRe[col * W2 + k], xi = augIm[col * W2 + k];
          augRe[col * W2 + k] = (xr * pr + xi * pi) / pd;
          augIm[col * W2 + k] = (xi * pr - xr * pi) / pd;
        }
        for (let row = 0; row < n; ++row) {
          if (row === col) continue;
          const fr = augRe[row * W2 + col], fi = augIm[row * W2 + col];
          if (!fr && !fi) continue;
          for (let k = col; k < W2; ++k) {
            const cr = augRe[col * W2 + k], ci = augIm[col * W2 + k];
            augRe[row * W2 + k] -= fr * cr - fi * ci;
            augIm[row * W2 + k] -= fr * ci + fi * cr;
          }
        }
      }
      const Kre = new Float64Array(n * n), Kim = new Float64Array(n * n);
      for (let i = 0; i < n; ++i) {
        for (let j = 0; j < n; ++j) {
          Kre[i * n + j] = augRe[i * W2 + (n + j)];
          Kim[i * n + j] = augIm[i * W2 + (n + j)];
        }
      }
      const KTre = new Float64Array(n * n), KTim = new Float64Array(n * n);
      for (let i = 0; i < n; ++i) {
        for (let k = 0; k < n; ++k) {
          const kr = Kre[i * n + k], ki = Kim[i * n + k];
          if (!kr && !ki) continue;
          for (let j = 0; j < n; ++j) {
            const tr = Tre[k * n + j], ti = Tim[k * n + j];
            KTre[i * n + j] += kr * tr - ki * ti;
            KTim[i * n + j] += kr * ti + ki * tr;
          }
        }
      }
      if (hasInteracting && !smallProjection) {
        // || |T> ||² = sqrt(det(I + T T†)). Keep alpha's phase.
        const correction = pureQ.length ? projectedNorm(Kre, Kim, KTre, KTim) : 1;
        const logScale = -logDet/4 - Math.log2(correction)/2;
        const magnitude = Math.hypot(alphaRe, alphaIm);
        if (!Number.isFinite(logScale) || !(magnitude > 0) || !Number.isFinite(magnitude)) {
          throw new RangeError("Cannot normalize the projected Spinor state.");
        }
        alphaExp = Math.floor(logScale);
        const scale = 2 ** (logScale - alphaExp);
        alphaRe = alphaRe / magnitude * scale;
        alphaIm = alphaIm / magnitude * scale;
      }
      const Gamma = new Float64Array(W2 * W2);
      for (let p = 0; p < n; ++p) {
        const sp = r[p] ? -1 : 1;
        for (let q = 0; q < n; ++q) {
          const sq = r[q] ? -1 : 1;
          const bbd_r = Kre[p * n + q], bbd_i = Kim[p * n + q];
          const bdb_r = (p === q ? 1 : 0) - Kre[q * n + p], bdb_i = -Kim[q * n + p];
          const bb_r  = -KTre[p * n + q], bb_i  = -KTim[p * n + q];
          const bdbd_r = KTre[p * n + q], bdbd_i = -KTim[p * n + q];
          const c00_im = bb_i + bbd_i + bdb_i + bdbd_i;
          const c01_re = -sq * (bb_r - bbd_r + bdb_r - bdbd_r);
          const c10_re = -sp * (bb_r + bbd_r - bdb_r - bdbd_r);
          const c11_im = -sp * sq * (bb_i - bbd_i - bdb_i + bdbd_i);
          if (2 * p !== 2 * q) Gamma[(2 * p) * W2 + (2 * q)] = c00_im;
          Gamma[(2 * p) * W2 + (2 * q + 1)] = c01_re;
          Gamma[(2 * p + 1) * W2 + (2 * q)] = c10_re;
          if (2 * p + 1 !== 2 * q + 1) Gamma[(2 * p + 1) * W2 + (2 * q + 1)] = c11_im;
        }
      }
      // Routed amplitude queries only need the pairing matrix. Release
      // the covariance workspace when the candidate search finishes.
      if (!plan.matchgateRouting) cachedGamma = Gamma;
      return Gamma;
    }

    // For tiny registers with many quartics, summing all words is cheaper
    // than evaluating every pair of quartic corrections.
    const smallProjection = hasInteracting && n <= 8 && pureQ.length > 2 ** (n-2);
    if (smallProjection) {
      let mass = 0;
      for (let x=0; x<2**n; ++x) mass += normSq(value(BigInt(x)));
      if (!(mass > 0) || !Number.isFinite(mass)) {
        throw new RangeError("Cannot normalize the projected Spinor state.");
      }
      alphaRe /= Math.sqrt(mass);
      alphaIm /= Math.sqrt(mass);
      normAlpha();
    } else if (hasInteracting) getGamma();

    function exactSubsetLogMarginal(Gamma, qubits, bits, mat) {
      const m = qubits.length, M = 2 * m, W2 = 2 * n;
      mat.fill(0,0,M*M);
      for (let k = 0; k < m; ++k) {
        const sk = bits[k] ? -1 : 1;
        const u0 = 2 * qubits[k], u1 = u0 + 1;
        const r0 = 2 * k, r1 = r0 + 1;
        mat[r0 * M + r0] += 0.5;
        mat[r1 * M + r1] += 0.5;
        for (let l = 0; l < m; ++l) {
          const v0 = 2 * qubits[l], v1 = v0 + 1;
          const c0 = 2 * l, c1 = c0 + 1;
          mat[r0 * M + c0] -= 0.5 * sk * Gamma[u1 * W2 + v0];
          mat[r0 * M + c1] -= 0.5 * sk * Gamma[u1 * W2 + v1];
          mat[r1 * M + c0] += 0.5 * sk * Gamma[u0 * W2 + v0];
          mat[r1 * M + c1] += 0.5 * sk * Gamma[u0 * W2 + v1];
        }
      }
      let logDet = 0, sign = 1;
      for (let col = 0; col < M; ++col) {
        let piv = col, best = 0;
        for (let row = col; row < M; ++row) {
          const v = Math.abs(mat[row * M + col]);
          if (v > best) { best = v; piv = row; }
        }
        if (best < 1e-300) return -Infinity;
        if (piv !== col) {
          sign = -sign;
          for (let j = col; j < M; ++j) {
            const t = mat[col * M + j]; mat[col * M + j] = mat[piv * M + j]; mat[piv * M + j] = t;
          }
        }
        const pv = mat[col * M + col];
        if (pv < 0) sign = -sign;
        logDet += Math.log(Math.abs(pv));
        for (let row = col + 1; row < M; ++row) {
          const f = mat[row * M + col] / pv;
          if (!f) continue;
          for (let j = col + 1; j < M; ++j) mat[row * M + j] -= f * mat[col * M + j];
        }
      }
      return sign > 0 ? 0.5 * logDet : -Infinity;
    }

    const rotationsCount = gates.filter(([op]) => op !== "barrier" && op !== "id").length;
    const workEst = BigInt(compiled.length) * BigInt(n * n);
    const phaseInfo = Object.freeze({
      mode: "pfaffian", backend:hasInteracting ? "quartic" : "matchgate", rotations: rotationsCount, fixed: 0, core: n, depth: 0,
      liveRank: 0, work: String(workEst), tableFree: true, pfaffian: rotationsCount,
    });
    const summary = Object.freeze({
      method: "signal", closed: true, rank: n, active: 0, required: 0, maxBits: null,
      phase: phaseInfo, pfaffian: rotationsCount, independent: 1, weighted: 0,
      rotations: rotationsCount, omitted: 0, estimated: hasInteracting, errorBound: hasInteracting ? null : 0,
    });

    // Prefix proposals use only covariance marginals. A routed oracle
    // can supply these addresses before the first amplitude is read.
    function prefixes(k) {
      const Gamma = getGamma(), WIN = Math.min(16,n);
      const scratch = new Float64Array(4*WIN*WIN);
      return marginalBeam(n,k,{word:0n,bits:[],par:0,logM:0},(st,q,b) => {
        if (q === n-1 && (st.par ^ b) !== parityBit) return;
        const qStart = Math.max(0,q-WIN+1), qSub = [];
        for (let j=qStart; j<=q; ++j) qSub.push(j);
        const winBits = st.bits.slice(qStart);
        winBits.push(b);
        const dLog = exactSubsetLogMarginal(Gamma,qSub,winBits,scratch);
        const prevLog = qSub.length > 1 ? exactSubsetLogMarginal(Gamma,qSub.slice(0,-1),winBits.slice(0,-1),scratch) : 0;
        if (dLog > -700 && prevLog > -700) {
          return {bits:[...st.bits,b],par:st.par ^ b,logM:st.logM + (dLog-prevLog)};
        }
      }).map(w => ringToLogical(w ^ termFlipMask));
    }

    function candidates(k, lookup = value) {
      if (!k) return [];
      const score = word => probability(lookup(word));
      function words(ranked) {
        const out = ranked.map(row => row[1]);
        const last = bit(n) - 1n;
        if (!plan.matchgateRouting && out.length < k && !out.includes(last)) out.push(last);
        return out;
      }
      if (!plan.matchgateRouting && n <= 8) return words(smallCandidatePeaks(n,k,score));
      let refWordPre = 0n;
      for (let q = 0; q < n; ++q) if (r[q]) refWordPre |= bit(q);
      const seeds = [...new Set([ringToLogical(refWordPre ^ termFlipMask),...prefixes(k)])].slice(0,16);

      // Build active logical bit list and prioritized 2-bit excitation pairs from T and pureQ:
      let activeSiteMask = 0n;
      for (let i = 0; i < n; ++i) {
        const iN = i * n;
        for (let j = 0; j < n; ++j) {
          if (Math.abs(Tre[iN + j]) + Math.abs(Tim[iN + j]) > 1e-15) { activeSiteMask |= bit(i); break; }
        }
      }
      for (let qi = 0; qi < pureQ.length; ++qi) activeSiteMask |= pureQ[qi].qMask;
      const moves = excitationPairs(n,activeSiteMask,at,(i,j) => Math.hypot(Tre[i*n+j],Tim[i*n+j]));
      return words(refineCandidatePeaks(n,k,seeds,moves,score));
    }

    return {summary, value, rawValue, candidates, prefixes};
  }

  function oracleProgram(circuit, maxBits, requireFull, candidateMode, cutwidthBits = 26, matchgateRouting = false) {
    const {n, gates, start} = circuit;
    const folded = foldBasisControls(n,gates,start);
    if (folded.word !== undefined) return basisProgram(n,folded);
    if (maxBits === "pair") return pairProgram({...circuit,gates:folded.gates},!requireFull);
    if (maxBits === "pfaffian" && matchgateRouting) {
      return matchgateProgram(circuit,folded.gates,requireFull,true);
    }
    const amplification = !start && matchAmplification(n, gates);
    if (amplification) {
      const {n:data, marked, iterations} = amplification;
      const base = oracleProgram(amplification, maxBits, requireFull, candidateMode, cutwidthBits), target = base.value(marked);
      const summary = Object.freeze({...base.summary, method:"amplification", data,
        marked, iterations, ancillas:n-data, errorBound:base.summary.errorBound === null ? null : Math.min(2, (2*iterations+1)*(base.summary.errorBound || 0))});
      const value = x => x >= bit(data) ? phaseResult(NIL,0) :
        scored(groverOutput(x === marked ? target : base.value(x), target, x === marked, iterations));
      return {summary, value, candidates: k => unique([marked, ...base.candidates(k)]).slice(0,k)};
    }
    const grover = groverReader({n, hidden:0}, gates, start);
    if (grover) return {summary:grover.summary, value:grover, candidates:grover.support};
    if (maxBits === "pfaffian") return forcedSpinorProgram({...circuit,gates:folded.gates}, cutwidthBits, requireFull);
    const pfaffian = pfaffianRingProgram(circuit, maxBits);
    if (pfaffian) return pfaffian;
    return signalProgram(circuit, maxBits, requireFull, candidateMode);
  }

  function oracleInput(input, start, maxBits) {
    if (maxBits !== "pair" && maxBits !== "auto" && maxBits !== "polynomial" && maxBits !== "phase" && maxBits !== "pfaffian" &&
        (!Number.isSafeInteger(maxBits) || maxBits < 0)) {
      throw new RangeError("Expected a nonnegative integer Oracle signal bit width");
    }
    let circuit;
    if (typeof input === "string") {
      const [n, gates] = _parse(input);
      if (Number.isSafeInteger(start)) start = BigInt(start);
      if (typeof start !== "bigint" || start < 0n || bitLength(start) > n) {
        throw new Error(`Expected an unsigned ${n}-bit input`);
      }
      circuit = {n, gates, start};
    } else {
      const found = circuits.get(input);
      if (found) circuit = {...found, poly: input};
    }
    if (!circuit) throw new TypeError("The Oracle needs QASM source or a polynomial from compile_qasm");
    return circuit;
  }

  // Export the unreduced rotation sequence, including every omitted row.
  // A sine choice at j flips the modal label by f_j. The sign picked up
  // there depends on all earlier flips. This gives the triangular phase
  // polynomial below without materializing a quadratic matrix.
  function oracleEquation(input, address, {start = 0n, maxBits = "auto", bitAgnostic = false, requireFull = false, matchgateRouting = false} = {}) {
    if (maxBits === "pair" || bitAgnostic || (maxBits === "pfaffian" && matchgateRouting)) maxBits = "phase";
    const circuit = oracleInput(input, start, maxBits);
    const x = checkedAddress(circuit.n, address);
    const {ref, rotations, turns, signs, offset, summary} = prepareSignals(circuit, maxBits,
      (maxBits === "auto" || maxBits === "polynomial") && requireFull);
    const {t,k,coords} = ref.shift(x ^ ref.word);
    const hex = m => "0x" + m.toString(16);
    const reference = {
      word:hex(ref.word), turns:(turns + ref.turns + signs.turns(ref.word)) & 15, offset,
      generators:[...ref.pivots.values()].map(signs.conjugate).map(g =>
        ({pivot:hex(g.pivot), x:hex(g.x), z:hex(g.z), k:g.k})),
    };
    return {
      n:circuit.n, start:String(circuit.start), address:String(x), reference,
      rank:ref.pivots.size, turns:(turns + ref.turns + 4*k + signs.turns(x)) & 15, offset,
      constraintMask:hex((bit(circuit.n)-1n) ^ ref.support), target:hex(t), summary,
      rotations:rotations.map(op => {
        const p = signs.conjugate(op.output);
        return {theta:op.theta, a:hex(p.x), b:hex(p.z), k:p.k,
          f:hex(op.x), g:hex(op.z), l:(op.k - 1 + 2*signalParity(op.x & coords)) & 3,
          kept:!op.omitted};
      }),
    };
  }

  function formatOracleEquation(eq) {
    const {n, start, address, rank, turns, offset, reference, rotations, summary} = eq;
    const m = rotations.length;
    const lines = [
      "Arch | Uncontracted amplitude equation",
      "Qubits = " + n, "Input = " + start, "Address = " + address,
      "Bit 0 is the least significant bit. Angles are in radians. Masks are hexadecimal.",
      "dot(v,w) = popcount(v AND w) mod 2. XOR acts bit by bit. i^2 = -1.",
      "",
      "Fixed-address equation",
      "A(" + address + ") = 2^(-" + rank + "/2) * exp(i * (" + turns + "*pi/8 + (" + offset + "))) *",
      "  SUM over allowed s of i^Q(s) * PRODUCT over j of w_j(s_j)",
      "s has " + m + " binary entries, one for each row j in order.",
      "w_j(0) = cos(theta_j/2), w_j(1) = sin(theta_j/2)",
      "L_0 = 0, L_j = L_(j-1) XOR (s_j * f_j)",
      "Q(s) = SUM_j s_j * (l_j + 2 * dot(g_j, L_(j-1))) mod 4",
      "Allowed means (L_" + m + " AND " + eq.constraintMask + ") = " + eq.target + ".",
      "When the mask is zero all binary choices are allowed.",
      "",
      "Phase after all rotations",
      "For q = 0,1,2,3 let W_q = SUM of PRODUCT_j w_j(s_j) over allowed s with Q(s) = q.",
      "Keep the signs of the sine and cosine weights. Put R = W_0 - W_2 and I = W_1 - W_3.",
      "arg A(" + address + ") = " + turns + "*pi/8 + (" + offset + ") + atan2(I,R) mod 2*pi.",
      "Phase is undefined when R = I = 0. Keep complex amplitudes through any intermediate zeros.",
      "Two partial labels can be added when they agree on the constraint mask and have",
      "equal dot(g_k,L) for every remaining rotation k. Add amplitudes before taking the phase.",
      "",
      "Equivalent amplitude updates",
      "At any output word y start from the Clifford reference below.",
      "P_j = i^k_j X^a_j Z^b_j, with Z acting first.",
      "A_j(y) = cos(theta_j/2) A_(j-1)(y)",
      "       - i^(k_j+1) sin(theta_j/2) (-1)^dot(b_j, y XOR a_j) A_(j-1)(y XOR a_j)",
      "The requested amplitude is A_" + m + "(" + address + ").",
      "",
      "Reference W = " + reference.word,
      "A_0(W) = 2^(-" + rank + "/2) * exp(i * (" + reference.turns + "*pi/8 + (" + offset + ")))",
      "To get A_0(y), start at W and apply each generator whose pivot bit is in (y XOR W).",
      "For each chosen generator, multiply by i^k * (-1)^dot(z,current), then XOR x into current.",
      "If current differs from y at the end, A_0(y) = 0.",
      "pivot\tx\tz\tk",
      ...reference.generators.map(g => [g.pivot,g.x,g.z,g.k].join("\t")),
      "",
      "Residual rotations in application order",
      summary.omitted ? "Use every row for the full equation. For the " + summary.maxBits +
        "-bit Oracle result, skip the " + summary.omitted + " rows with kept = 0 (replace those rotations by identity)." :
        "Use every row. No residual rotation was omitted.",
      "The two-amplitude update uses a, b, k. The fixed-address equation uses f, g, l.",
      "j\ttheta\ta\tb\tk\tf\tg\tl\tkept",
      ...rotations.map((r,j) => [j+1,r.theta,r.a,r.b,r.k,r.f,r.g,r.l,Number(r.kept)].join("\t")),
    ];
    return lines.join("\n");
  }

  // Explicit queries can start with source alone. The simulator can
  // reuse the parsed gates of compile_qasm without reading its factors.
  function oracleReader(input, {start = 0n, maxBits = "pfaffian", cutwidthBits = 26, requireFull = false, bitAgnostic = false, candidateMode, matchgateRouting = false} = {}) {
    if (bitAgnostic) maxBits = "phase";
    if (candidateMode !== undefined && !CANDIDATE_MODES.has(candidateMode)) {
      throw new RangeError("Expected candidateMode to be marginal, prefix or analytic");
    }
    if (!Number.isSafeInteger(cutwidthBits) || cutwidthBits < 0) {
      throw new RangeError("Expected a nonnegative integer cutwidthBits");
    }
    const circuit = oracleInput(input, start, maxBits);
    const {n} = circuit, {summary, value, candidates, evaluationGroup} = oracleProgram(circuit, maxBits, requireFull, candidateMode, cutwidthBits, matchgateRouting);
    const cache = new Map();
    function at(address,progress) {
      const key = Number.isSafeInteger(address) ? BigInt(address) : address;
      if (cache.has(key)) {
        progress?.(1);
        return cache.get(key);
      }
      const x = checkedAddress(n, key), z = value(x,progress);
      const result = summary.estimated ?
        Object.freeze({real:z.real, imag:z.imag, score:probability(z), estimated:true}) : z;
      function toString() {
        if (result.exact) {
          return formatEquation(x, new Cyclotomic(...result.exact.coefficients), [], result.exact, "");
        }
        const text = formatNumber(result.real, 17) + formatNumber(result.imag, 17, true) + "i";
        if (summary.method === "basis") return `A(${x}) = ${text}`;
        if (summary.estimated && summary.phase?.backend === "matchgate-routing") {
          return `A(${x}) ≈ ${text}\nMatchgate routing estimate. Phase approximations: ${summary.phase.projected}.`;
        }
        if (summary.estimated && summary.phase?.mode === "pfaffian") {
          const warning = summary.normWarning ? `\nNorm warning: total probability before rescaling was 2^(${summary.logMass}).` : "";
          return `A(${x}) ≈ ${text}\nSpinor projection estimate.${warning}`;
        }
        if (summary.phase?.backend === "pair-symbolic") {
          return `A(${x}) ≈ ${text}\nBosonic Pair estimate with approximate sign interactions. Phase and magnitude may be inaccurate.`;
        }
        return `A(${x}) ≈ ${text}` + (summary.estimated ?
          `\nEstimate with ${summary.omitted} of ${summary.rotations} residual rotations omitted.` : "");
      }
      const row = Object.freeze({address:x, summary, oneShot:() => result, toString});
      if (cache.size === 16) cache.delete(cache.keys().next().value);
      cache.set(x, row);
      progress?.(1);
      return row;
    }
    const read = x => at(x).oneShot();
    read.n = n;
    read.at = at;
    read.oneShot = read;
    read.score = x => probability(read(x));
    read.summary = summary;
    if (evaluationGroup) read.evaluationGroup = x => evaluationGroup(checkedAddress(n,x));
    read.candidates = (k = 16) => {
      if (!Number.isSafeInteger(k) || k < 0) throw new RangeError("Expected a nonnegative candidate count");
      // Backends that rank by amplitude can reuse the same cached reads.
      return k ? candidates(k, read) : [];
    };
    return read;
  }

  function connectedMasks(masks) {
    const groups = [];
    for (let mask of masks) {
      if (!mask) continue;
      for (let i = groups.length - 1; i >= 0; --i) {
        if (mask & groups[i]) {
          mask |= groups[i];
          groups.splice(i, 1);
        }
      }
      groups.push(mask);
    }
    return groups;
  }

  // Pinning can hide output constraints, including nonlinear ones from
  // Toffolis. In the unpinned equation, independent sign sums multiply.
  // A vanishing local sum proves a zero even if other sums are unresolved.
  function outputCheck(n, program) {
    const hidden = _scope(program.bits);
    const scopes = program.instructions.map(([op, m, a]) => op === "cz" ? m | a : m);
    const groups = connectedMasks(scopes.map(m => m & hidden));
    const tests = program.checks.map(m => [m >> 1n, x => !parity(m & ((x << 1n) | 1n))]);
    for (const group of groups.sort((a, b) => bitCount(a) - bitCount(b))) {
      if (bitCount(group) > 24) break;
      const outputs = (_scope(scopes.filter(m => m & group)) & ~hidden) >> 1n;
      if (!outputs) continue;
      const instructions = program.instructions.filter((_, i) => scopes[i] & group);
      const local = {bits: Array.from(_bits(group)), instructions, checks: []};
      const cache = new Map();
      tests.push([outputs, x => {
        const key = x & outputs;
        if (!cache.has(key)) {
          const state = new PhaseSum({});
          cache.set(key, state.load(local, specializeSigns(n, key)) && state.reduce(null).nonzero());
        }
        return cache.get(key);
      }]);
    }
    if (!tests.length) return null;
    function allows(x, count = tests.length) {
      for (let i = 0; i < count; ++i) if (!tests[i][1](x)) return false;
      return true;
    }
    // Try small changes to the affected outputs, preferring bits the
    // projection left free. Never use this search for explicit queries.
    function repair(x, free) {
      let probes = 128;
      for (let i = 0; i < tests.length; ++i) {
        const [mask, pass] = tests[i];
        if (pass(x)) continue;
        const bits = [..._bits(mask & free), ..._bits(mask & ~free)];
        let found = false;
        for (let a = -1; a < bits.length && !found; ++a) {
          for (let b = a + 1; b < bits.length; ++b) {
            if (!probes--) return null;
            const y = x ^ (bits[a] ?? 0n) ^ bits[b];
            if (allows(y, i + 1)) {
              x = y;
              found = true;
              break;
            }
          }
        }
        if (!found) return null;
      }
      return x;
    }
    return (words, free, pool, k) => {
      const kept = new Set(words.filter(x => allows(x)));
      if (kept.size === words.length) return words;
      // Several repairs may lead to the same word. Work down the ranked
      // pool until we have enough distinct addresses or exhaust the budget.
      const seeds = unique([...words, ...pool.slice(0, 4 * k).map(row => row[2])]);
      for (const x of seeds) {
        if (kept.size >= k) break;
        if (kept.has(x)) continue;
        const y = repair(x, free);
        if (y !== null) kept.add(y);
      }
      return unique([...kept, ...words]).slice(0, k);
    };
  }

  // Lower every kind of Walsh factor once. The equations use signed masks,
  // including controlled rotations and inverted coordinates. No gate replay.
  function phaseProgram(poly, coefficients, options, reductionStats, cut) {
    const instructions = [], deltas = [];
    const scales = [];
    let multiplier = UNIT, global = 0, extraPow2 = 0, extraRoots = 0;
    function turn(mask, k) { if (k) instructions.push(["phase", mask, k]); }
    function cz(a, b) { instructions.push(["cz", a, b]); }
    function weight(mask, a, b) {
      const k = relativeTurn(a, b);
      if (k !== -1) {
        multiplier = multiplier.mul(a);
        turn(mask, k);
      } else if (!a.nonzero() || !b.nonzero()) {
        const invert = !a.nonzero();
        multiplier = multiplier.mul(invert ? b : a);
        deltas.push(mask ^ BigInt(invert));
      } else {
        instructions.push(["weight", mask, a, b]);
      }
    }

    // In a rotation by kπ/4 both transition weights share exp(-ikπ/8).
    // The remaining pair is [1+ω^k, 1-ω^k] (multiply the second by i
    // for RY). Even k gives a projector or a single Clifford phase.
    function rotation(factor, k) {
      const first = factor[0][0], mask = factor[1][1];
      if (isPhase(first)) {
        turn(mask, k & 7);
        ++extraPow2;
        return;
      }
      global -= k;
      if (first.startsWith("cos((") && factor.length === 2) {
        turn(mask ^ 1n, k & 7);
        return;
      }
      const ry = factor.length === 4;
      if (ry) cz(factor[2][1], mask);
      if (k & 1) {
        const phase = UNIT.turn(k);
        weight(mask, UNIT.add(phase), UNIT.sub(phase).turn(ry ? 2 : 0));
      } else if (k & 2) {
        const s = k & 4 ? -1 : 1;
        global += 2 * s;
        turn(mask, ((ry ? 2 : 0) - 2 * s) & 7);
        ++extraRoots;
      } else {
        deltas.push(mask ^ BigInt((k >> 2) & 1));
        if (ry && (k & 4)) global += 4;
        ++extraPow2;
      }
    }

    for (const factor of poly.factors) {
      const first = factor[0][0];
      const info = {};
      const [coeffs, norm] = _coefficients(factor, info);
      coefficients.push(coeffs);
      if (factor.length === 1) {
        if (first === "i") global += 4;
        turn(factor[0][1], 4);
      } else if (factor.length === 2 && first === "1" && factor[1][0] === "1") {
        deltas.push(factor[1][1]);
        ++extraPow2;
      } else if (_cz_masks(factor)) {
        cz(factor[1][1], factor[2][1]);
        ++extraPow2;
      } else if (first === "1" && factor.length === 2 && factor[1][0] === "i") {
        // SX or SX†: (1 + i χ)/2 = ω i^(-b) / √2.
        global += 2;
        turn(factor[1][1], 6);
        ++extraRoots;
      } else if (first === "1" && factor.length === 4 && factor[2][0] === "i") {
        turn(factor[1][1], 2);
        cz(factor[1][1], factor[2][1]);
        ++extraPow2;
      } else if (info.turns !== undefined) {
        rotation(factor, info.turns);
      } else {
        scales.push(norm);
        if (factor.length === 2) {
          // c0+c1*(-1)^x: the two values at x=0,1. Covers SX, RX,
          // RZ, RZZ, CRZ, P and all controlled phase decompositions.
          weight(factor[1][1], Cyclotomic.fromZ(coeffs[0].add(coeffs[1])),
                 Cyclotomic.fromZ(coeffs[0].sub(coeffs[1])));
        } else if (factor.length === 4 && first.startsWith("cos((")) {
          // RY: d = a XOR t. The factor is 2 (-1)^(a d) [p,q][d].
          const d = factor[1][1], a = factor[2][1];
          cz(a, d);
          weight(d, Cyclotomic.fromZ(coeffs[0]), Cyclotomic.fromZ(coeffs[2]));
          ++extraPow2;
        } else {
          throw new Error(`Unrecognized Walsh factor ${poly.format_factor(factor)}`);
        }
      }
    }
    const weighted = scales.length !== 0;
    if (weighted && (global & 1)) {
      multiplier = multiplier.mul(zetaNumerator);
      scales.push(zetaNorm);
    }
    const zeta = !weighted && Boolean(global & 1);
    const denom = weighted ? _multiply_scales(scales) : _ONE;
    const normalization = weighted ? formatNormalization(scales) : "";
    const program = reducePhaseProgram(poly, instructions, deltas);
    const power = poly.power - 2 * (extraPow2 + program.twos) - extraRoots - program.roots;
    const hiddenBits = program.bits;
    const memo = {onContraction: options.onContraction, maxEntries: options.maxEntries ?? 65536,
      memoryBytes: options.memoryBytes ?? 128 * 1024 * 1024, kernel: options.kernel, integer: !weighted || options.integer === true};
    if (cut) {
      // Both signs share this normalization. Keep their numerators in the
      // integer ring through interference, including exact cancellations.
      memo.numeratorOnly = true;
      cut.normalize = z => weighted ? z.amplitude(denom, power) : phaseResult(z, power, zeta);
    }
    if (!Number.isSafeInteger(memo.maxEntries) || memo.maxEntries < 1) {
      throw new RangeError("Expected a positive integer scalar cache size");
    }
    if (!Number.isSafeInteger(memo.memoryBytes) || memo.memoryBytes < 1) {
      throw new RangeError("Expected a positive integer workspace size in bytes");
    }
    const closed = !weighted && hiddenBits.length === 0 && !program.instructions.some(([op]) => op === "weight");
    const hiddenMask = _scope(hiddenBits);
    const odd = program.instructions.filter(([op, , c]) => op === "phase" && (c & 1))
      .map(([, m]) => m & hiddenMask);
    const {rank, diagonalRank, odd: oddCount} = phaseSignature(odd);
    const summary = Object.freeze({
      method: closed ? "gauss" : "phase", rank, diagonalRank, odd: oddCount,
      planes: program.planes, constraints: program.constraints,
      hidden: poly.hidden, pivots: program.pivots, remaining: hiddenBits.length,
      twos: program.twos + extraPow2, roots: program.roots + extraRoots, power, zeta,
      checks: program.checks.length, weighted, closed, ...reductionStats,
    });
    const zero = phaseResult(NIL, 0);
    if (closed) {
      // No hidden sum remains. A score needs only the output checks.
      const accepted = x => program.checks.every(m => !parity(m & ((x << 1n) | 1n)));
      const phases = [];
      function lookup(k) { return phases[k] ??= phaseResult(UNIT.turn(k), power, zeta); }
      function phaseAt(x) {
        if (!accepted(x)) return -1;
        const word = (x << 1n) | 1n;
        let k = global >> 1;
        for (const [op, m, a] of program.instructions) {
          if (parity(m & word)) k += op === "cz" ? 4 * parity(a & word) : a;
        }
        return k & 7;
      }
      function read(x) {
        const k = phaseAt(x);
        return k < 0 ? zero : lookup(k);
      }
      read.contract = x => {
        const k = phaseAt(x);
        return scalarEquation(x, k < 0 ? NIL : UNIT.turn(k), [], summary, denom, normalization, memo,
          cut ? undefined : k < 0 ? zero : lookup(k));
      };
      read.score = x => accepted(x) ? lookup(0).score : 0;
      read.support = k => supportedWords(poly.n, program.checks, k);
      read.summary = summary;
      return read;
    }

    // If the remaining interactions are narrow, compile their elimination
    // order once for every output. Checks from Gauss reduction contain
    // only external bits and can reject an address before any table work.
    const trace = hiddenBits.length && !cut && memo.kernel !== true &&
      tracePlan(program.instructions, hiddenMask, memo);
    function contract(x) {
      if (trace) {
        const word = (x << 1n) | 1n;
        const value = program.checks.some(m => parity(m & word)) ? NIL : trace(word);
        return scalarEquation(x, multiplier.mul(value).turn(global >> 1), [], summary, denom, normalization, memo);
      }
      const specialize = specializeSigns(poly.n, x);
      const state = new PhaseSum(memo);
      const components = [];
      const value = state.load(program, specialize) ? state.reduce(components) : NIL;
      const scale = multiplier.mul(value).turn(global >> 1);
      return scalarEquation(x, scale, components, {...summary, ...state.stats}, denom, normalization, memo);
    }
    const amplitude = x => contract(x).solve();
    amplitude.contract = contract;
    amplitude.outputCheck = () => outputCheck(poly.n, program);
    amplitude.summary = summary;
    return amplitude;
  }

  // A large phase sum can have thousands of different monomials referring
  // to the same few parities. Work in the span of these parities. The two
  // identities here are exact over Z8, so the rewrite needs no trig:
  //  2 xy  = x + y - (x XOR y)
  //  4 xyz = x + y + z - (x XOR y) - (y XOR z) - (x XOR z) + (x XOR y XOR z)
  function parityWeights(p, w) {
    const turns = new Map();
    function add(m, t) { turns.set(m, ((turns.get(m) || 0) + t) & 7); }
    for (const [m, k] of p) {
      const x = m & -m, rest = x ^ m;
      if (!rest) { add(x, k); continue; }
      const y = rest & -rest, z = rest ^ y;
      if (!z) {
        add(x, k / 2); add(y, k / 2); add(m, -k / 2);
      } else {
        add(x, 1); add(y, 1); add(z, 1); add(m, 1);
        add(x | y, -1); add(y | z, -1); add(x | z, -1);
      }
    }
    const result = new Map(w);
    for (const [m, k] of turns) {
      if (!k) continue;
      const [a, b] = result.get(m) || [UNIT, UNIT];
      result.set(m, [a, b.turn(k)]);
    }
    return result;
  }

  // Trace a sign directly when at most five other signs touch its factors.
  // Each message has at most 32 entries, even on a long chain or cycle.
  // Check the entire elimination order first so a wide core falls through
  // to the parity planner without building any coefficient tables.
  function tracePlan(instructions, hidden, {maxEntries, memoryBytes}) {
    const links = new Map();
    const scope = ([op, m, a]) => op === "cz" ? m | a : m;
    for (const op of instructions) {
      const m = scope(op) & hidden;
      if (bitCount(m) > 6) return null;
      for (const u of _bits(m)) links.set(u, (links.get(u) || 0n) | (m ^ u));
    }
    const queue = [...links.keys()].sort((a, b) => compare(b, a)), steps = [];
    for (const u of queue) {
      const mask = links.get(u);
      if (mask === undefined) continue;
      const width = bitCount(mask);
      if (width > 5) continue;
      const size = 2 ** width;
      maxEntries -= size;
      if (maxEntries < 0) return null;
      links.delete(u);
      steps.push({u, mask, size, inputs: [], visible: 0n, bits: 1});
      for (const v of _bits(mask)) {
        links.set(v, (links.get(v) | mask) & ~(u | v));
        queue.push(v);
      }
    }
    if (links.size) return null;

    // Assign each factor to its first consumer. Propagate all external
    // dependencies through the same tree, including both operands of CZ.
    const order = new Map(steps.map(({u}, i) => [u, i]));
    const root = {inputs: [], visible: 0n, bits: 0};
    const free = new Cyclotomic(bit(bitCount(hidden) - steps.length), 0n, 0n, 0n);
    function insert(mask, visible, value, bits) {
      let first = Infinity;
      for (const u of _bits(mask)) first = Math.min(first, order.get(u));
      const dest = steps[first] ?? root;
      dest.inputs.push(value);
      dest.visible |= visible;
      dest.bits += bits;
    }
    const minus = UNIT.turn(4);
    // Bound the size of the four integer coefficients by their L1 norm.
    // Multiplication adds bit bounds and summing two signs adds one bit.
    const bits = z => bitLength(absInt(z.a) + absInt(z.b) + absInt(z.c) + absInt(z.d));
    for (const op of instructions) {
      const [kind, m, a, b] = op;
      const mask = scope(op);
      if (kind === "cz") {
        insert(mask & hidden, mask & ~hidden, x => parity(m & x) && parity(a & x) ? minus : UNIT, 0);
      } else {
        const low = kind === "phase" ? UNIT : a;
        const high = kind === "phase" ? UNIT.turn(a) : b;
        insert(mask & hidden, mask & ~hidden, x => parity(m & x) ? high : low,
          kind === "phase" ? 0 : Math.max(bits(a), bits(b)));
      }
    }
    for (const step of steps) {
      const {mask, visible} = step;
      memoryBytes -= step.size * (128 + 4 * Math.ceil(step.bits / 8));
      if (memoryBytes < 0) return null;
      const table = step.table = new Map();
      insert(mask, visible, x => table.get(x & mask), step.bits);
    }

    let previous;
    return word => {
      const changed = previous === undefined ? -1n : word ^ previous;
      for (const {u, mask, inputs, visible, table} of steps) {
        if (previous !== undefined && !(changed & visible)) continue;
        for (let x = mask; ; x = (x - 1n) & mask) {
          const v = word | x;
          let a = UNIT, b = UNIT;
          for (const value of inputs) {
            a = a.mul(value(v));
            b = b.mul(value(v | u));
          }
          table.set(x, a.add(b));
          if (!x) break;
        }
      }
      previous = word;
      let scalar = free;
      for (const value of root.inputs) scalar = scalar.mul(value(word));
      return scalar;
    };
  }

  // Elementary GF(2) row operations just rename the signs being summed.
  // Reducing a run of nested XORs to successive differences often makes
  // each sign local to only a few weights, even for long CX chains.
  function compactParities(masks) {
    const incidence = new Map();
    for (let i = 0; i < masks.length; ++i) {
      const column = bit(i);
      for (const b of _bits(masks[i])) incidence.set(b, (incidence.get(b) || 0n) | column);
    }
    const rows = Array.from(incidence.keys()).sort(compare).map(b => ({v: incidence.get(b)}));
    for (const r of rows) r.n = bitCount(r.v);
    for (const r of rows.slice().sort((a, b) => b.n - a.n)) {
      if (r.n < 3) continue;
      let partner = null, size = r.n;
      for (const s of rows) {
        if (r === s || s.n >= 2 * r.n || !(r.v & s.v)) continue;
        const n = bitCount(r.v ^ s.v);
        if (n < size || (n === size && partner && s.n > partner.n)) { size = n; partner = s; }
      }
      if (partner) { r.v ^= partner.v; r.n = size; }
    }
    const basis = linearBasis(rows.map(r => r.v));
    const terms = Array(masks.length).fill(0n);
    basis.forEach((vec, i) => {
      for (const x of _bits(vec)) terms[indexOfBit(x)] |= bit(i);
    });
    return {terms, rank: basis.length};
  }

  function linearBasis(rows) {
    const pivots = new Map(), basis = [];
    for (const row of rows) {
      for (let x = row; x;) {
        const p = x & -x, old = pivots.get(p);
        if (old) x ^= old;
        else { pivots.set(p, x); basis.push(row); break; }
      }
    }
    return basis;
  }

  // Deterministic tie breaking and order refinement. The random stream
  // is used only to optimize work, never to sample or truncate a sum.
  function orderRandom(s) {
    return () => {
      s ^= s << 13; s ^= s >>> 17; s ^= s << 5;
      return (s >>> 0) / 4294967296;
    };
  }

  // Price a sequence of Boolean substitutions by counting the sign bits
  // remaining in each cofactor. Use packed adjacency for the inner loop.
  function signOrder(terms, n, random, optimize) {
    const words = (n + 31) >>> 5;
    const graph = new Uint32Array(n * words), work = graph.slice();
    const live = new Uint8Array(n);
    for (const m of terms) {
      const bits = Array.from(_bits(m), indexOfBit);
      for (const i of bits) for (const j of bits) if (i !== j) graph[i * words + (j >>> 5)] |= 1 << j;
    }
    function orderCost(sequence, noise, limit) {
      work.set(graph);
      let cost = 0;
      if (noise >= 0) live.fill(1);
      for (let l = 0; l < n; ++l) {
        if (noise >= 0) {
          let least = Infinity;
          for (let i = 0; i < n; ++i) {
            if (!live[i]) continue;
            let degree = 0;
            for (let w = i * words; w < (i + 1) * words; ++w) degree += pop32(work[w]);
            const weight = degree + random() * noise;
            if (weight < least) { least = weight; sequence[l] = i; }
            if (degree < 2) { sequence[l] = i; break; }
          }
          live[sequence[l]] = 0;
        }
        const j = sequence[l], row = j * words;
        let degree = 0;
        for (let w = 0; w < words; ++w) degree += pop32(work[row + w]);
        cost += 2 ** Math.min(100, degree);
        if (cost >= limit) break;
        for (let w = 0; w < words; ++w) {
          for (let neighbors = work[row + w]; neighbors; neighbors &= neighbors - 1) {
            const i = w * 32 + 31 - Math.clz32(neighbors & -neighbors), dest = i * words;
            for (let k = 0; k < words; ++k) work[dest + k] |= work[row + k];
            work[dest + w] &= ~(1 << i);
            work[dest + (j >>> 5)] &= ~(1 << j);
          }
        }
      }
      return cost;
    }

    const best = new Int32Array(n);
    let bound = orderCost(best, 0, Infinity);
    const trial = best.slice();
    if (bound > 16384) {
      const tries = Math.max(2, Math.min(256, Math.floor(5000000 / (n * n))));
      for (let i = 0; i < tries; ++i) {
        const c = orderCost(trial, 1 + random() * 4, bound);
        if (c < bound) { best.set(trial); bound = c; }
      }
    }
    if (optimize && bound > 262144) {
      const current = best.slice();
      const steps = Math.max(128, Math.min(36000, Math.floor(550000000 / (n * n))));
      let price = bound;
      for (let i = 0; i < steps; ++i) {
        trial.set(current);
        const a = Math.floor(random() * n), b = Math.floor(random() * n), x = trial[a];
        if (random() < .62) {
          if (a < b) trial.copyWithin(a, a + 1, b + 1);
          else trial.copyWithin(b + 1, b, a);
        } else trial[a] = trial[b];
        trial[b] = x;
        const t = .17 * Math.exp(-6 * i / steps);
        const limit = price * Math.max(1e-12, random()) ** -t;
        const c = orderCost(trial, -1, limit);
        if (c < limit) {
          current.set(trial);
          price = c;
          if (c < bound) { best.set(trial); bound = c; }
        }
      }
    }
    return best;
  }

  function substitutionTree(terms, order) {
    const nodes = terms.map((v, i) => ({i, basis: [v], scope: v, l: null, r: null, parent: null}));
    function join(l, r) {
      const x = {i: nodes.length, basis: linearBasis([...l.basis, ...r.basis]),
                 scope: l.scope | r.scope, l, r, parent: null};
      l.parent = r.parent = x;
      nodes.push(x);
      return x;
    }
    let live = nodes.slice();
    for (const index of order) {
      const u = bit(index), here = [], keep = [];
      for (const x of live) (x.scope & u ? here : keep).push(x);
      if (!here.length) continue;
      here.sort((x, y) => bitCount(x.scope) - bitCount(y.scope));
      const node = here.reduce(join);
      node.scope ^= u;
      keep.push(node);
      live = keep;
    }
    live.reduce(join);
    return nodes;
  }


  // A group of parities can affect the rest of the sum only through
  // combinations that both sides can express. Row-reduce the two spans,
  // carrying along the contribution of the first to each dependency.
  function overlap(left, right) {
    const pivots = new Map(), shared = [];
    for (const basis of [left, right]) {
      for (const v of basis) {
        let x = v, y = basis === left ? v : 0n;
        while (x) {
          const p = x & -x, old = pivots.get(p);
          if (!old) { pivots.set(p, [x, y]); break; }
          x ^= old[0];
          y ^= old[1];
        }
        if (!x && y) shared.push(y);
      }
    }
    return shared;
  }

  function priceNode(x) {
    if (!x.l) return 0;
    const a = x.l.basis.length, b = x.r.basis.length, c = x.basis.length;
    x.width = linearBasis([...x.l.basis, ...x.r.basis]).length;
    const d = a + b + c - x.width;
    x.cost = 2 ** Math.min(100, x.width, d);
    return x.cost;
  }

  function borderTree(nodes, count) {
    const root = nodes[nodes.length - 1];
    root.basis = [];
    for (let j = nodes.length - 1; j >= count; --j) {
      const {l, r, basis} = nodes[j];
      const al = overlap(l.basis, linearBasis([...r.basis, ...basis]));
      const ar = overlap(r.basis, linearBasis([...l.basis, ...basis]));
      l.basis = al;
      r.basis = ar;
    }
    let cost = 0;
    for (const node of nodes) cost += priceNode(node);
    return cost;
  }

  // Reassociate adjacent products to shorten the most expensive keys.
  // In a rotation ((a b) c) -> ((a c) b), the only new interface is
  // (a+c) ∩ (b+outside). The two affected ranks determine its dimension.
  function improveTree(nodes, count, random, steps) {
    const m = nodes.length - 1 - count;
    const work = (w, a, b, c) => 2 ** Math.min(100, w, a + b + c - w) +
      .35 * (2 ** Math.min(100, c) + 2 ** Math.min(100, a) + 2 ** Math.min(100, b));
    let total = 0;
    for (const x of nodes) {
      if (x.l) total += x.price = work(x.width, x.l.basis.length, x.r.basis.length, x.basis.length);
    }
    let best = total, saved = null;
    for (let i = 0; i < steps && m > 0; ++i) {
      const x = nodes[count + Math.floor(random() * m)], y = x.parent;
      const a = random() < .5 ? x.l : x.r, b = a === x.l ? x.r : x.l;
      const c = y.l === x ? y.r : y.l;
      const A = a.basis, B = b.basis, C = c.basis, D = y.basis;
      const left = linearBasis([...A, ...C]), right = linearBasis([...B, ...D]);
      const u = left.length, v = right.length;
      const h = u + v - x.width - y.width + x.basis.length;
      const px = work(u, A.length, C.length, h), py = work(v, B.length, D.length, h);
      const change = px + py - x.price - y.price;
      const temperature = .003 * Math.exp(-10 * i / steps);
      if (change > 0 && change >= -Math.log(random()) * total * temperature) continue;
      total += change;
      x.basis = overlap(left, right);
      x.l = a; x.r = c; c.parent = x; x.width = u; x.price = px;
      y.l = x; y.r = b; b.parent = y; y.width = v; y.price = py;
      if (total < best && (i % 40 === 0 || total < .99 * best)) {
        best = total;
        saved = nodes.map(z => [z.l, z.r, z.basis, z.parent]);
      }
    }
    if (saved && best < total) {
      for (const x of nodes) [x.l, x.r, x.basis, x.parent] = saved[x.i];
    }
    let cost = 0;
    for (const x of nodes) cost += priceNode(x);
    return cost;
  }

  function planParity(masks, seed, optimize) {
    const random = orderRandom(seed);
    const {terms, rank} = compactParities(masks);
    const order = signOrder(terms, rank, random, optimize);
    const nodes = substitutionTree(terms, order);
    let cost = borderTree(nodes, masks.length);
    if (optimize && cost > 262144) {
      cost = improveTree(nodes, masks.length, random, 62000);
    }
    const root = nodes[nodes.length - 1];
    return {nodes, root, rank, cost, terms};
  }

  // Coordinates of rows in a basis chosen in encounter order, and a
  // basis of the linear dependencies among them.
  function coordinates(rows) {
    const pivots = new Map(), basis = [], indices = [], kernel = [], images = [];
    for (let i = 0; i < rows.length; ++i) {
      let x = rows[i], y = 0n;
      while (x) {
        const k = x & -x, old = pivots.get(k);
        if (old) { x ^= old[0]; y ^= old[1]; }
        else {
          const flag = bit(basis.length);
          pivots.set(k, [x, flag ^ y]);
          basis.push(rows[i]);
          indices.push(i);
          y = flag;
          break;
        }
      }
      if (!x) {
        let relation = bit(i);
        for (const u of _bits(y)) relation |= bit(indices[indexOfBit(u)]);
        kernel.push(relation);
      }
      images.push(y);
    }
    return {basis, images, kernel};
  }

  function transposeBits(rows, length) {
    const columns = Array(length).fill(0n);
    for (const [i, row] of rows.entries()) {
      for (const u of _bits(row)) columns[indexOfBit(u)] |= bit(i);
    }
    return columns;
  }

  function combinations(masks, basis) {
    return masks.map(m => {
      let v = 0n;
      for (const u of _bits(m)) v ^= basis[indexOfBit(u)];
      return v;
    });
  }

  // Contract the equation over GF(2), before doing any numerical work.
  // A subtree has to expose only the parities available on BOTH sides
  // of its boundary. Choose these as the first coordinates y. Every
  // other coordinate t disappears here by adding its two cofactors.
  // Inline pure products by composing their XOR substitutions. The
  // resulting program has at most rank + 1 scalar definitions, even for
  // thousands of factors. Its root has no inputs.
  function scalarProgram(plan) {
    const functions = [];
    let bound = 0, width = 0;
    function emit(x, root = false) {
      const input = x.basis.length;
      let local, args, axes;
      if (!x.l) {
        local = 1 - input;
        axes = [plan.terms[x.i]];
        args = [{ref: ~x.i, rows: [1n]}];
      } else {
        const {images, basis} = coordinates([...x.basis, ...x.l.basis, ...x.r.basis]);
        axes = basis;
        local = basis.length - input;
        const pivot = input + x.l.basis.length;
        const apply = (child, mapping) => emit(child).map(({ref, rows}) => ({
          ref, rows: combinations(rows, mapping),
        }));
        args = apply(x.l, images.slice(input, pivot)).concat(apply(x.r, images.slice(pivot)));
      }
      if (!local && !root) return args;
      bound += local;
      width = Math.max(width, local + input);
      // Factors independent of the local signs can move outside their sum.
      const fixed = [], varying = [];
      for (const atom of args) {
        (atom.rows.some(m => m >> BigInt(input)) ? varying : fixed).push(atom);
      }
      const ref = functions.length;
      functions.push({input, local, fixed, varying, axes});
      return [{ref, rows: Array.from({length: input}, (_, i) => bit(i))}];
    }
    emit(plan.root, true);
    if (bound !== plan.rank) throw new Error("Invalid parity substitution in scalar equation");
    return {functions, width, masks: plan.terms};
  }

  function contractParities(wm, components, memo) {
    const masks = [...wm.keys()].sort(compare);
    const key = masks.join();
    if (memo.parity?.key !== key) {
      // A shared program contains only substitutions. Each address
      // supplies its own coefficients and gets a separate scalar solve.
      // A pin is a bounded retry. Avoid running the full tree search
      // separately for each branch and address in the Python worker.
      const plan = planParity(masks, 30, !memo.numeratorOnly);
      memo.parity = {key, rank: plan.rank, ...scalarProgram(plan)};
    }
    const {rank} = memo.parity;
    components.push({...memo.parity, weights: masks.map(m => wm.get(m))});
    return rank;
  }

  // A scalar call only has to keep its table until the parent consumes
  // it. Pack the largest live ranges first. When there is space, keep
  // shared tables separate so that Gray-code steps can reuse them.
  function stageLayout(functions, stages, capacity) {
    const slots = stages.map(({input}, i) => ({i, last: i, size: 2 ** input, offset: 0}));
    for (const [i, f] of functions.entries()) {
      for (const {ref} of f.fixed.concat(f.varying)) if (ref >= 0) slots[ref].last = i;
    }
    const order = slots.slice().sort((a, b) => b.size - a.size);
    let total = slots.reduce((s, b) => s + b.size, 0), end = 0;
    const packed = [];
    for (const slot of order) {
      total -= slot.size;
      if (end + slot.size + total <= capacity) {
        slot.offset = end;
      } else {
        for (const other of packed) {
          if (other.offset >= slot.offset + slot.size) break;
          if (other.last >= slot.i && slot.last >= other.i) {
            slot.offset = Math.max(slot.offset, other.offset + other.size);
          }
        }
        if (slot.offset + slot.size > capacity) return null;
        for (const other of packed) {
          if (other.offset >= slot.offset + slot.size) break;
          if (other.offset + other.size > slot.offset) other.shared = slot.shared = true;
        }
      }
      end = Math.max(end, slot.offset + slot.size);
      let at = packed.length;
      while (at && packed[at - 1].offset > slot.offset) --at;
      packed.splice(at, 0, slot);
    }
    for (const {i, offset, shared} of slots) {
      stages[i].offset = offset;
      stages[i].shared = Boolean(shared);
    }
    return end;
  }

  // Specialize the *contracted* functions to a workspace budget. Their
  // axes are shared parities, followed by the coordinates summed locally.
  // Binding one parity b·u=s replaces each incident row m by m XOR b and
  // flips the two leaf coefficients when s=1. Recomputing the local row
  // spaces makes even >64-bit arguments safe before a stage is allocated.
  function narrowEquation({functions, masks, rank}, capacity) {
    let stages = functions.map(({input, axes}) => ({input, axes}));
    const terms = masks.slice(), flips = masks.map(() => 0n);
    let cuts = 0, entries = 0, width = 0, work = 0n;
    for (;;) {
      width = 0;
      let widest = 0;
      for (const {input, axes} of stages) {
        widest = Math.max(widest, input);
        width = Math.max(width, axes.length);
      }
      if (width <= 26 && (entries = stageLayout(functions, stages, capacity))) break;
      // Prefer coordinates that reduce several high-degree calls at once.
      const scores = new Map();
      for (const {input, axes} of stages) {
        const size = 2 ** (input - widest);
        const cost = 2 ** (axes.length - width);
        for (let i = 0; i < axes.length; ++i) {
          const v = axes[i];
          const price = (i < input ? size : 0) + cost * (width > 26 ? 1 : .15);
          scores.set(v, (scores.get(v) || 0) + price);
        }
      }
      let chosen = 0n, best = -1;
      for (const [v, score] of scores) if (score > best) { best = score; chosen = v; }
      if (!chosen) return null;
      const pivot = chosen & -chosen, flag = bit(cuts++);
      const project = m => m & pivot ? m ^ chosen : m;
      for (let i = 0; i < terms.length; ++i) {
        if (terms[i] & pivot) {
          terms[i] ^= chosen;
          flips[i] |= flag;
        }
      }
      stages = stages.map(({input, axes}) => {
        const rows = axes.map(project);
        return {input: linearBasis(rows.slice(0, input)).length, axes: linearBasis(rows)};
      });
    }

    let bound = cuts;
    for (const [j, stage] of stages.entries()) {
      const {axes, input} = stage;
      const fixed = [], varying = [];
      for (const {ref} of [...functions[j].fixed, ...functions[j].varying]) {
        const arg = ref < 0 ? [terms[~ref]] : stages[ref].axes.slice(0, stages[ref].input);
        const {basis, images} = coordinates(axes.concat(arg));
        if (basis.length !== axes.length) throw new Error("Unbound parity in contracted function");
        const rows = images.slice(axes.length);
        (rows.some(m => m >> BigInt(input)) ? varying : fixed).push({ref, rows});
      }
      const local = axes.length - input;
      work += bit(axes.length);
      bound += local;
      Object.assign(stage, {local, fixed, varying});
    }
    if (bound !== rank) throw new Error("Incorrect number of summed parities");
    return {stages, flips, cuts, width, entries, work};
  }

  // One page is reserved by the freestanding compiler for its stack.
  // The dense arena also holds all leaf pairs, operand descriptors and
  // at most three 9-bit XOR lookups per non-root function call.
  const PAGE = 65536;
  let wasm;
  function getKernel() {
    if (wasm === undefined) {
      try { wasm = makeKernel?.() ?? null; }
      catch { wasm = null; } // JavaScript also works where Wasm is disabled.
    }
    return wasm;
  }

  // Recover integer coefficients exactly even when they exceed a machine
  // word. The L1 norm is submultiplicative in Z[ω], and the unnormalised
  // sum has 2^rank terms. A modulus product > 2*bound fixes every sign.
  const moduli = [];
  function ringModuli(weights, rank) {
    const norm = z => absInt(z.a) + absInt(z.b) + absInt(z.c) + absInt(z.d);
    let bound = bit(rank + 1);
    for (const [a, b] of weights) {
      const l = norm(a), r = norm(b);
      bound *= l > r ? l : r;
    }
    let product = 1n, count = 0;
    while (product <= bound) {
      if (count === moduli.length) {
        let p = (moduli.at(-1) ?? (2 ** 30 + 1)) - 2;
        next: for (; ; p -= 2) {
          for (let k = 3; k * k <= p; k += 2) if (p % k === 0) continue next;
          break;
        }
        moduli.push(p);
      }
      product *= BigInt(moduli[count++]);
    }
    return moduli.slice(0, count);
  }

  // Collect products of many binary weights into small functions of the
  // independent parities they use. A 20-bit stage with 60 leaf arguments
  // then needs just a few lookups per term. Reuse the temporary table
  // space immediately after this stage, before starting its successor.
  function groupProducts(plan, spareBytes) {
    const lookup = 12 + 3 * 512 * 4;
    if (spareBytes < lookup + 16) return plan;
    const groups = [];
    for (const f of plan.stages) {
      for (const args of [f.fixed, f.varying]) {
        const bits = f.input + (args === f.varying ? f.local : 0);
        if (bits < 7 || args.length < 3) continue;
        const leaves = args.filter(a => a.ref < 0);
        const size = Math.min(bits - 3, 11);
        for (let j = 0; j + 2 < leaves.length; j += size) {
          const batch = leaves.slice(j, j + size);
          const {basis, images} = coordinates(batch.map(a => a.rows[0]));
          const span = 2 ** basis.length;
          // Independent lookups are built once for each operand group.
          groups.push({f, args, batch, basis, images, span, benefit: (batch.length - 1) * 2 ** bits});
        }
      }
    }
    const assigned = new Map(), used = new Map();
    let peak = 0, extra = 0, work = plan.work;
    for (const g of groups.sort((a, b) => b.benefit - a.benefit)) {
      const offset = used.get(g.f) || 0;
      const newPeak = Math.max(peak, offset + g.span);
      if (16 * newPeak + extra + lookup > spareBytes) continue;
      peak = newPeak;
      extra += lookup;
      g.offset = offset;
      used.set(g.f, offset + g.span);
      assigned.set(g.batch[0], g);
      for (const a of g.batch.slice(1)) assigned.set(a, null);
    }
    if (!assigned.size) return plan;
    const stages = [], mapping = [];
    function remap(args) {
      const result = [];
      for (const arg of args) {
        const g = assigned.get(arg);
        if (g === null) continue;
        if (!g) {
          result.push(arg.ref < 0 ? arg : {ref: mapping[arg.ref], rows: arg.rows});
          continue;
        }
        result.push({ref: stages.length, rows: g.basis});
        stages.push({input: g.basis.length, local: 0, shared: true, varying: [],
          offset: plan.entries + 2 * plan.flips.length + g.offset,
          fixed: g.batch.map(({ref}, j) => ({ref, rows: [g.images[j]]}))});
        work += BigInt(g.span);
      }
      return result;
    }
    for (const f of plan.stages) {
      const fixed = remap(f.fixed), varying = remap(f.varying);
      mapping.push(stages.length);
      stages.push({...f, fixed, varying});
    }
    return {...plan, stages, work, peak, extra: extra + 16 * peak};
  }

  function stageJob(component, memo) {
    if (memo.kernel === false || (component.width < 13 && memo.kernel !== true) || !getKernel()) return null;
    const {weights, functions, rank, key} = component;
    const bytes = Math.min(Math.floor(memo.memoryBytes / PAGE) * PAGE, 512 * 1024 * 1024);
    const scratch = PAGE + weights.length * 32 + (functions.length + weights.length) * 12 +
      (functions.length - 1) * (3 * 512 * 4);
    const capacity = Math.floor((bytes - scratch) / 16);
    if (capacity < functions.length) return null;
    if (memo.narrow?.key !== key) {
      const plan = narrowEquation(component, capacity);
      memo.narrow = {key, shape: plan && groupProducts(plan, bytes - scratch - 16 * plan.entries)};
    }
    const plan = memo.narrow.shape;
    if (!plan) return null;
    const primes = memo.integer ? ringModuli(weights, rank) : [];
    const needed = scratch + 16 * plan.entries + (plan.extra || 0);
    return {...plan, weights, primes, bytes: PAGE * Math.ceil(needed / PAGE)};
  }

  // A row of a multi-bit argument is a linear form over GF(2). Use the
  // kernel's popcount for individual parities and three small XOR
  // lookups for a packed argument. Nothing here indexes an output word.
  function prepareArena(job, kernel) {
    const {entries, weights, stages, bytes} = job;
    const memory = kernel.memory;
    const pages = (bytes - memory.buffer.byteLength) / PAGE;
    if (pages > 0) memory.grow(pages);
    const words = new Uint32Array(memory.buffer);
    let next = PAGE / 4 + 4 * (entries + 2 * weights.length + (job.peak || 0));
    const pointers = [];
    for (const f of stages) {
      const args = f.fixed.concat(f.varying);
      let pos = next;
      pointers.push(4 * pos);
      next += 3 * args.length;
      for (const {ref, rows} of args) {
        words[pos++] = ref < 0 ? entries + 2 * ~ref : stages[ref].offset;
        words[pos++] = Number(rows[0] ?? 0n);
        words[pos++] = rows.length <= 1 ? 0 : next * 4;
        if (rows.length <= 1) continue;
        const columns = transposeBits(rows, 27).map(Number);
        for (let j = 0; j < 27; j += 9) {
          words[next] = 0;
          for (let k = 1; k < 512; ++k) {
            words[next + k] = words[next + (k & (k - 1))] ^ columns[j + 31 - Math.clz32(k & -k)];
          }
          next += 512;
        }
      }
    }
    if (next * 4 > bytes) throw new Error("Invalid scalar workspace layout");
    return pointers;
  }

  function packWeights(weights, prime) {
    const columns = prime ? 4 : 2;
    const data = prime ? new Uint32Array(8 * weights.length) : new Float64Array(4 * weights.length);
    let exponent = 0, offset = 0, carry = 0;
    for (const pair of weights) {
      if (prime) {
        const p = BigInt(prime);
        for (const {a, b, c, d} of pair) {
          for (const v of [a, b, c, d]) data[offset++] = Number(mod(v, p));
        }
      } else {
        // Pull a common binary exponent out of each pair. Carry the
        // fractional part forward so long products stay near unit scale.
        const parts = [];
        let e = -Infinity;
        for (const {a, b, c, d} of pair) {
          for (const [x, y] of [[2n*a, b-d], [2n*c, b+d]]) {
            const part = x || y ? _scaled(x, y) : [0, 0];
            if (part[0]) e = Math.max(e, part[1] + Math.log2(Math.abs(part[0])));
            parts.push(part);
          }
        }
        const power = Number.isFinite(e) ? Math.round(e + carry) : 0;
        if (Number.isFinite(e)) carry += e - power;
        exponent += power - 1;
        for (const [m, shift] of parts) data[offset++] = ldexp(m, shift - power);
      }
    }
    return {data, columns, exponent};
  }

  function binaryScalar(re, im, exponent) {
    const [a, b] = integerRatio(re), [c, d] = integerRatio(im);
    const den = b > d ? b : d;
    return new Cyclotomic(a * (den / b), 0n, c * (den / d), 0n, exponent - indexOfBit(den));
  }

  // Each lane owns disjoint Gray-code intervals. Within an interval a
  // single parity changes per step. Reuse unaffected F values verbatim.
  function executeStages(job, lane, lanes, report) {
    const kernel = getKernel();
    if (!kernel) throw new Error("WebAssembly stage evaluator unavailable");
    const {stages, weights, primes, entries, flips, cuts} = job;
    const pointers = prepareArena(job, kernel);
    const buffer = kernel.memory.buffer;
    const values = primes.length ? new Uint32Array(buffer, PAGE) : new Float64Array(buffer, PAGE);
    const slices = bit(cuts), total = slices * BigInt(primes.length || 1);
    lane = BigInt(lane);
    lanes = BigInt(lanes);
    if (lane < 0n || lane >= lanes) throw new RangeError("Invalid solver lane");
    const start = total * lane / lanes, end = total * (lane + 1n) / lanes;
    const deps = [], shifts = stages.map(() => 0);
    for (const f of stages) {
      let mask = 0n;
      for (const {ref} of f.fixed.concat(f.varying)) mask |= ref < 0 ? flips[~ref] : deps[ref];
      deps.push(mask);
    }
    const root = stages.at(-1).offset;
    const residues = primes.map(() => [0, 0, 0, 0]);
    let sum = NIL, packed, last = -1, previous = -1n, terms = 0n;
    for (let task = start; task < end; ++task) {
      const pass = Number(task >> BigInt(cuts));
      const index = task & (slices - 1n), s = index ^ (index >> 1n);
      const prime = primes[pass];
      if (pass !== last) {
        last = pass;
        packed = packWeights(weights, prime);
        previous = -1n;
      }
      const {data, columns} = packed;
      const changed = previous ^ s;
      for (let i = 0; i < flips.length; ++i) {
        if (previous >= 0n && !(flips[i] & changed)) continue;
        const flip = parity(flips[i] & s);
        const base = (entries + 2 * i) * columns;
        for (let b = 0; b < 2; ++b) {
          const src = (2 * i + (flip ^ b)) * columns;
          for (let j = 0; j < columns; ++j) values[base + b * columns + j] = data[src + j];
        }
      }
      let power = packed.exponent;
      for (const [j, f] of stages.entries()) {
        if (previous < 0n || f.shared || (changed & deps[j])) {
          const args = [PAGE, f.offset, pointers[j], f.fixed.length, f.varying.length, f.input, f.local];
          if (prime) kernel.integer_stage(...args, prime);
          else {
            const peak = kernel.complex_stage(...args);
            if (!Number.isFinite(peak)) throw new Error("A stage exceeded its binary scale");
            let shift = 0;
            if (peak && (peak < 2 ** -64 || peak > 2 ** 64)) {
              shift = binaryExponent(peak);
              const stop = 2 * (f.offset + 2 ** f.input);
              for (let k = 2 * f.offset; k < stop; ++k) values[k] = ldexp(values[k], -shift);
            }
            shifts[j] = shift;
          }
          terms += bit(f.input + f.local);
        }
        power += shifts[j];
      }
      if (prime) {
        for (let k = 0; k < 4; ++k) residues[pass][k] = (residues[pass][k] + values[4 * root + k]) % prime;
      } else {
        sum = sum.add(binaryScalar(values[2 * root], values[2 * root + 1], power));
      }
      previous = s;
      report?.({terms, done: task - start + 1n});
    }
    return {sum, residues};
  }

  function joinStages(job, parts) {
    if (!job.primes.length) {
      return parts.reduce((sum, {sum: {a, b, c, d, exponent}}) =>
        sum.add(new Cyclotomic(a, b, c, d, exponent)), NIL);
    }
    // Incremental Chinese remaindering, followed by signed reconstruction.
    const coefficients = [0n, 0n, 0n, 0n];
    let product = 1n;
    for (const [j, prime] of job.primes.entries()) {
      const p = BigInt(prime);
      let inv = 1n, base = product % p;
      for (let k = p - 2n; k; k >>= 1n) {
        if (k & 1n) inv = inv * base % p;
        base = base * base % p;
      }
      for (let k = 0; k < 4; ++k) {
        const v = parts.reduce((s, part) => s + BigInt(part.residues[j][k]), 0n);
        coefficients[k] += product * mod((v - coefficients[k]) * inv, p);
      }
      product *= p;
    }
    return new Cyclotomic(...coefficients.map(c => c * 2n > product ? c - product : c));
  }

  // Demand-driven evaluation, starting at F_root(0). Only individual
  // scalar values actually requested by a parent can enter this cache.
  // No allocation depends exponentially on a sign count or word width.
  function solveScalar({functions, weights}, progress, maxEntries) {
    const cache = functions.map(() => new Map());
    const limit = Math.floor(maxEntries / functions.length);
    function product(args, word) {
      let result = UNIT;
      for (const {ref, rows} of args) {
        if (ref < 0) {
          result = result.mul(weights[~ref][parity(rows[0] & word)]);
        } else {
          let y = 0n;
          for (let j = 0; j < rows.length; ++j) if (parity(rows[j] & word)) y |= bit(j);
          result = result.mul(call(ref, y));
        }
        if (!result.nonzero()) break;
      }
      return result;
    }
    function call(ref, y) {
      const known = cache[ref].get(y);
      if (known) return known;
      const {input, local, fixed, varying} = functions[ref];
      let value = product(fixed, y);
      if (value.nonzero() && local) {
        let sum = NIL;
        const stride = bit(input), end = bit(input + local);
        for (let v = y; v < end; v += stride) {
          sum = sum.add(product(varying, v));
          progress();
        }
        value = value.mul(sum);
      }
      if (cache[ref].size < limit) cache[ref].set(y, value);
      return value;
    }
    return call(functions.length - 1, 0n);
  }

  function formatNormalization(scales) {
    const powers = new Map();
    for (const {a, b} of scales) {
      if (a === 1n && !b) continue;
      const factor = b ? '(' + a + (b < 0n ? ' - ' : ' + ') + absInt(b) + '*sqrt(2))' : String(a);
      powers.set(factor, 1 + (powers.get(factor) || 0));
    }
    return Array.from(powers, ([s, n]) => s + (n > 1 ? '^' + n : '')).join(' * ');
  }

  function formatScalar({a, b, c, d, exponent}) {
    let s = "";
    const symbols = ["", "ω", "i", "ω³"];
    for (const [j, coefficient] of [a, b, c, d].entries()) {
      if (!coefficient) continue;
      s += coefficient < 0n ? (s ? " - " : "-") : (s ? " + " : "");
      if (!j || absInt(coefficient) !== 1n) s += String(absInt(coefficient)) + (j ? "*" : "");
      s += symbols[j];
    }
    if (!s) return "0";
    return exponent ? "(" + s + ")*2^(" + exponent + ")" : s;
  }

  // Print the very same definitions and coefficients used by solve().
  function formatEquation(address, scale, components, {power, zeta}, normalization) {
    const prefix = "A(" + address + ") = ";
    if (!scale.nonzero()) return prefix + "0";
    const lines = [], pairs = new Map(), definitions = [], roots = [];
    let offset = 0;
    for (const {functions, weights} of components) {
      const names = weights.map(([a, b]) => {
        const key = a.key() + "|" + b.key();
        if (!pairs.has(key)) {
          const name = "W" + pairs.size;
          pairs.set(key, name);
          definitions.push(name + " = [" + formatScalar(a) + ", " + formatScalar(b) + "]");
        }
        return pairs.get(key);
      });
      function factor({ref, rows}) {
        const masks = rows.map(m => "0x" + m.toString(16));
        const arg = rows.length ? "X(v; " + masks.join(",") + ")" : "0";
        return ref < 0 ? names[~ref] + "[" + arg + "]" : "F" + (ref + offset) + "(" + arg + ")";
      }
      for (const [j, {input, local, fixed, varying}] of functions.entries()) {
        const factors = fixed.map(factor);
        if (local) factors.push("Σ[t=0.." + (bit(local) - 1n) + "] (" + varying.map(factor).join(" * ") + ")");
        lines.push("F" + (j + offset) + "(y) = " + factors.join(" * ") +
          "    [v = y + " + bit(input) + "*t, 0 <= y < " + bit(input) + "]");
      }
      offset += functions.length;
      roots.push("F" + (offset - 1) + "(0)");
    }
    if (!scale.equals(UNIT) || !roots.length) roots.unshift("(" + formatScalar(scale) + ")");
    if (zeta) roots.unshift("exp(iπ/8)");
    if (power) roots.unshift("2^(" + (power % 2 ? -power + "/2" : -power / 2) + ")");
    const equation = [prefix + roots.join(" * ") + (normalization ? " / sqrt(D)" : ""),
      "ω = exp(iπ/4)"];
    if (lines.length) equation.push("X(v; m0,...,mk) = Σ[j=0..k] 2^j * parity(v AND mj)",
      "t is local to its sum. In factors outside a sum use v = y.", "", ...lines.reverse(), "", ...definitions);
    if (normalization) equation.push("D = " + normalization);
    return equation.join("\n");
  }

  function scalarEquation(address, scale, components, reduction, denom, normalization, memo, solution) {
    if (!scale.nonzero()) components = [];
    const summary = Object.freeze({
      ...reduction, closed: !components.length,
      signs: components.reduce((n, c) => n + c.rank, 0),
      functions: components.reduce((n, c) => n + c.functions.length, 0),
      width: components.reduce((n, c) => Math.max(n, c.width), 0),
    });
    // Evaluate the cost of the actual schedule without allocating any
    // intermediate tables. A large unsliced sum is already expensive.
    function workEstimate() {
      let terms = 0n;
      for (const c of components) {
        const job = c.width < 40 && stageJob(c, memo);
        if (job) terms += job.work * bit(job.cuts) * BigInt(job.primes.length || 1);
        else for (const f of c.functions) terms += bit(f.input + f.local);
      }
      return terms;
    }
    function normalize(z, floating = false) {
      if (memo.numeratorOnly) return z;
      if (!z.nonzero()) return floating ? czero : phaseResult(NIL, 0);
      if (!reduction.weighted) return phaseResult(z, reduction.power, reduction.zeta);
      return scored(z.amplitude(denom, reduction.power));
    }
    // Finish normalization, exact coefficients and the probability as part
    // of scalar reduction. Even the first oneShot() is now a field read.
    if (summary.closed) solution ??= normalize(scale);
    function* solveParts() {
      let terms = 0;
      const report = () => memo.onContraction?.({address, ...summary, terms});
      function step() {
        if (++terms % 2048 === 0) report();
      }
      let z = scale, floating = false;
      for (const component of components) {
        const job = stageJob(component, memo);
        if (job) {
          const total = bit(job.cuts) * BigInt(job.primes.length || 1);
          const progress = ({terms, done, lanes = 1}) => memo.onContraction?.({
            address, ...summary, terms, done, total, lanes, cuts: job.cuts,
            bytes: job.bytes, stageWidth: job.width, integer: Boolean(job.primes.length),
          });
          const parts = yield {job, progress};
          floating ||= !job.primes.length;
          z = z.mul(joinStages(job, parts));
        } else {
          report();
          z = z.mul(solveScalar(component, step, memo.maxEntries));
          report();
        }
        if (!z.nonzero()) break;
      }
      return solution = normalize(z, floating);
    }
    function solve() {
      if (solution) return solution;
      const it = solveParts();
      let next = it.next();
      while (!next.done) {
        const {job, progress} = next.value;
        progress({terms: 0n, done: 0n});
        next = it.next([executeStages(job, 0, 1, progress)]);
      }
      return next.value;
    }
    async function solveAsync(run) {
      if (solution) return solution;
      const it = solveParts();
      let next = it.next();
      while (!next.done) next = it.next(await run(next.value.job, next.value.progress));
      return next.value;
    }
    const oneShot = () => solution ?? null;
    function grover(iterations = 1) {
      const z = oneShot();
      return {
        expression: groverExpression(address, iterations),
        amplitude: z ? groverStep(z, iterations) : null,
      };
    }
    return Object.freeze({address, summary, solve, solveAsync, oneShot, workEstimate, grover,
      toString: () => formatEquation(address, scale, components, reduction, normalization)});
  }

  class PhaseSum {
    constructor(memo, stats = {independent: 0, conditionalGauss: 0}) {
      this.p = new Map();          // square-free monomial -> coefficient mod 8
      this.w = new Map();          // parity mask -> two cyclotomic weights
      this.rem = new Set();        // unsummed signs
      this.scale = UNIT;
      this.memo = memo;
      this.stats = stats;
    }

    load(program, specialize = m => m) {
      for (const [op, m, a, b] of program.instructions) {
        const mask = specialize(m);
        if (op === "phase") {
          // Expanding a long odd phase creates a term for every triple.
          if ((a & 1) && bitCount(mask & ~1n) > 3) this.weight(mask, UNIT, UNIT.turn(a));
          else this.phase(mask, a);
        } else if (op === "cz") this.cz(mask, specialize(a));
        else this.weight(mask, a, b);
      }
      return this.align(program.bits, program.checks.map(specialize));
    }

    add(m, c) {
      const next = ((this.p.get(m) ?? 0) + c) & 7;
      if (next) this.p.set(m, next);
      else this.p.delete(m);
    }

    phase(mask, c) {
      // Short-circuit vanishing higher terms for multiples of 2 and 4.
      if ((c & 7) === 0) return;
      if (c & 1) {
        for (const [m, k] of xor_to_z8(mask & ~1n, mask & 1n)) this.add(m, c * k);
        return;
      }
      if (mask & 1n) { this.add(0n, c); c = -c; }
      let bits = mask & ~1n;
      while (bits) {
        const b = bits & -bits;
        bits ^= b;
        this.add(b, c);
        if (c & 2) for (const other of _bits(bits)) this.add(b | other, -2 * c);
      }
    }

    cz(a, b) {
      for (const left of _bits(a)) {
        for (const right of _bits(b)) this.add((left | right) & ~1n, 4);
      }
    }

    weight(mask, a, b) {
      if (mask & 1n) { [a, b] = [b, a]; mask ^= 1n; }
      if (!mask) { this.scale = this.scale.mul(a); return; }
      const old = this.w.get(mask);
      if (old) {
        a = old[0].mul(a);
        b = old[1].mul(b);
        this.w.delete(mask);
      }
      if (a.equals(b)) { this.scale = this.scale.mul(a); return; }
      // A relative eighth root can be absorbed into P. Keep longer
      // parities compact when expanding an odd phase would make a cubic.
      const k = relativeTurn(a, b);
      if (k >= 0 && (!(k & 1) || bitCount(mask) === 1)) {
        this.scale = this.scale.mul(a);
        this.phase(mask, k);
      } else this.w.set(mask, [a, b]);
    }

    align(bits, deltas) {
      const pivots = new Map();
      for (let row of deltas) {
        while (row > 1n) {
          const pivot = bit(bitLength(row) - 1);
          if (pivots.has(pivot)) row ^= pivots.get(pivot);
          else { pivots.set(pivot, row); break; }
        }
        if (row === 1n) return false;
      }
      for (const piv of Array.from(pivots.keys()).sort((a, b) => compare(b, a))) {
        this.substitute(piv, pivots.get(piv) ^ piv);
      }
      this.rem = signDifference(bits, pivots);
      return true;
    }

    substitute(piv, sub) {
      const replacement = xor_to_z8(sub & ~1n, sub & 1n);
      for (const [m, c] of Array.from(this.p)) {
        if (!(m & piv)) continue;
        this.p.delete(m);
        for (const [sm, sc] of replacement) this.add((m ^ piv) | sm, c * sc);
      }
      for (const [m, [a, b]] of Array.from(this.w)) {
        if (!(m & piv)) continue;
        this.w.delete(m);
        this.weight(m ^ piv ^ sub, a, b);
      }
      this.rem.delete(piv);
    }

    // Index incidences once per reduction. "linear" is the parity L in
    // 4 u L. The other nonlinear terms need a joint phase step.
    incidences() {
      const index = new Map();
      for (const u of this.rem) index.set(u, {u, links: [], weights: [], linear: 0n, simple: true});
      for (const [m, c] of this.p) {
        if (!m || !(m & (m - 1n))) continue;
        for (const u of _bits(m)) {
          const entry = index.get(u);
          const other = m ^ u;
          entry.links.push([other, c]);
          if (c === 4 && !(other & (other - 1n))) entry.linear ^= other;
          else entry.simple = false;
        }
      }
      for (const m of this.w.keys()) {
        if (m & (m - 1n)) for (const u of _bits(m)) index.get(u).weights.push(m);
      }
      return index;
    }

    // Wid's two-sign Z8 identity. Derive the four relative phases in
    // Z[ω] itself, including zero and unequal-magnitude cases.
    reducePair(index) {
      for (const {u, links, weights} of index.values()) {
        const cu = this.p.get(u) ?? 0;
        if (this.w.has(u) || weights.length || cu & 1 || !links.length ||
            links.some(([m, c]) => (m & (m - 1n)) || (c & 1))) continue;
        const special = links.filter(([, c]) => c === 2 || c === 6);
        if (special.length > 1) continue;
        const [v, ac] = special[0] || links[0];
        const other = index.get(v), cv = this.p.get(v) ?? 0;
        if (this.w.has(v) || other.weights.length || (cv & 1) ||
            (ac === 4 && cv !== 0 && cv !== 4) ||
            other.links.some(([m, c]) => (m & (m - 1n)) || (m !== u && c !== 4))) continue;

        let R = 0n, S = 0n;
        for (const [m] of links) if (m !== v) R ^= m;
        for (const [m] of other.links) if (m !== u) S ^= m;
        const simple = ac === 4 && !(cu & 3) && !(cv & 3);
        const pair = simple ? null : pairPhases(ac, cu, cv);
        if (!simple && !pair) continue;
        for (const m of this.p.keys()) if (m & (u | v)) this.p.delete(m);
        this.rem.delete(u);
        this.rem.delete(v);
        this.scale = this.scale.mul(TWO);
        if (simple) {
          this.cz(R | BigInt(cu >> 2), S | BigInt(cv >> 2));
        } else {
          const {root, p00, p10, p01, p11} = pair;
          if (root) {
            this.scale = this.scale.mul(ROOT2);
          }
          this.add(0n, p00);
          this.phase(R, p10);
          this.phase(S, p01);
          if (p11 === 4) this.cz(R, S);
          else if (p11) {
            for (const [m, c] of xor_to_z8(R, 0n)) {
              for (const [n, d] of xor_to_z8(S, 0n)) this.add(m | n, p11 * c * d);
            }
          }
        }
        return true;
      }
      return false;
    }

    // Select independent vertices in the actual CZ graph. Conditional
    // on all the unselected signs, their traces multiply. No selected
    // vertex occurs in a cubic, a non-Clifford edge, a multi-bit weight
    // or a selected neighbour's L. All traces use the same incidence map.
    reduceIndependent(index) {
      const nodes = [];
      for (const entry of index.values()) {
        if (entry.simple && !entry.weights.length) nodes.push(entry);
      }
      if (nodes.length < 2) return false;
      const key = nodes.map(e => e.u.toString(16) + "/" + e.linear.toString(16)).join();
      if (this.memo.independent?.key !== key) {
        const picks = [], open = new Map(nodes.map(e => [e.u, e]));
        for (const entry of nodes) {
          entry.degree = entry.links.filter(([v]) => open.has(v)).length;
        }
        function remove(v) {
          const e = open.get(v);
          if (!e) return;
          open.delete(v);
          for (const [w] of e.links) if (open.has(w)) --open.get(w).degree;
        }
        while (open.size) {
          let best;
          for (const e of open.values()) {
            if (!best || e.degree < best.degree ||
                (e.degree === best.degree && e.links.length < best.links.length)) best = e;
          }
          picks.push(best.u);
          remove(best.u);
          for (const [v] of best.links) remove(v);
        }
        this.memo.independent = {key, picks};
      }
      const {picks} = this.memo.independent;
      for (const u of picks) {
        const {linear, links} = index.get(u);
        const [a, b] = this.w.get(u) || [UNIT, UNIT];
        const t = b.turn(this.p.get(u) ?? 0);
        this.w.delete(u);
        this.p.delete(u);
        this.rem.delete(u);
        for (const [m] of links) this.p.delete(m | u);
        this.weight(linear, a.add(t), a.sub(t));
      }
      this.stats.independent += picks.length;
      return true;
    }

    // For c u + 4 u L the exact sum is w0 + ω^c w1 (-1)^L.
    // With one more parity A XOR u, it is still a two-entry weight if
    // A=L or L=0. This also eliminates odd phases, with no angle fitting.
    reduceWeighted(index) {
      let chosen = null, score = Infinity;
      for (const entry of index.values()) {
        const {u, simple, linear, weights} = entry;
        if (!simple || weights.length > 1) continue;
        if (weights.length && linear && (weights[0] ^ u) !== linear) continue;
        const cost = weights.length ? 0 : bitCount(linear);
        if (cost < score) { score = cost; chosen = entry; }
      }
      if (!chosen) return false;
      const {u, linear, links, weights} = chosen;
      const [a, b] = this.w.get(u) || [UNIT, UNIT];
      const t = b.turn(this.p.get(u) ?? 0);
      this.w.delete(u);
      this.p.delete(u);
      this.rem.delete(u);
      for (const [m] of links) this.p.delete(m | u);
      if (!weights.length) {
        this.weight(linear, a.add(t), a.sub(t));
      } else {
        const [f, g] = this.w.get(weights[0]);
        this.w.delete(weights[0]);
        const lo = a.mul(f).add(t.mul(g));
        const hi = linear ? a.mul(g).sub(t.mul(f)) : a.mul(g).add(t.mul(f));
        this.weight(weights[0] ^ u, lo, hi);
      }
      return true;
    }

    // Products on disjoint sets of signs separate exactly in the phase
    // sum. Only split a reducible expression when a cofactor is needed.
    independentParts() {
      const groups = connectedMasks([...this.p.keys(), ...this.w.keys()]);
      if (groups.length < 2) return null;
      return groups.map(mask => {
        const part = new PhaseSum(this.memo, this.stats);
        for (const u of this.rem) if (u & mask) part.rem.add(u);
        for (const [m, c] of this.p) if (m & mask) part.p.set(m, c);
        for (const [m, w] of this.w) if (m & mask) part.w.set(m, w);
        return part;
      });
    }

    // Equal pair phases depend on the number of ones alone. Many different
    // assignments then have the same residual polynomial. Collect their
    // coefficients by degree, retaining all the individual linear phases.
    symmetricSum() {
      if (this.p.size < this.rem.size * (this.rem.size - 1) / 2) return null;
      for (const m of this.w.keys()) if (m & (m - 1n)) return null;
      let pair = 0, count = 0;
      for (const [m, c] of this.p) {
        if (!(m & (m - 1n))) continue;
        if (bitCount(m) !== 2 || (pair && pair !== c)) return null;
        pair = c;
        ++count;
      }
      if (count !== this.rem.size * (this.rem.size - 1) / 2) return null;
      const degrees = [UNIT];
      for (const u of this.rem) {
        const [a, b] = this.w.get(u) || [UNIT, UNIT];
        const t = b.turn(this.p.get(u) || 0);
        degrees.push(NIL);
        for (let k = degrees.length - 1; k > 0; --k) {
          degrees[k] = degrees[k].mul(a).add(degrees[k - 1].mul(t));
        }
        degrees[0] = degrees[0].mul(a);
      }
      return degrees.reduce((s, z, k) => s.add(z.turn(pair * k * (k - 1) / 2)), NIL);
    }

    // Cofactors of the same polynomial close the last case. Every term
    // keeps its original coefficient. The number of unbound signs strictly
    // decreases, so there is no eligibility failure or second evaluator.
    contract(components) {
      const prefix = this.scale.turn(this.p.get(0n) ?? 0);
      this.p.delete(0n);
      this.scale = UNIT;
      const symmetric = this.symmetricSum();
      if (symmetric) return prefix.mul(symmetric);
      const parts = this.independentParts();
      if (parts) {
        let value = prefix;
        for (const part of parts) {
          value = value.mul(part.reduce(components));
          if (!value.nonzero()) break;
        }
        return value;
      }

      const weights = parityWeights(this.p, this.w);
      let value = prefix;
      for (const [m, [a, b]] of weights) {
        if (!a.equals(b)) continue;
        value = value.mul(a);
        weights.delete(m);
      }
      // After fixing x and taking local traces, formerly distinct weights
      // can coalesce into a phase or a delta. Test for newly available
      // quadratic directions before committing to any boundary sums.
      if (weights.size) {
        const instructions = [], deltas = [], protectedRows = [];
        let factor = UNIT;
        for (const [m, [a, b]] of weights) {
          if (!a.nonzero() || !b.nonzero()) {
            deltas.push(m ^ BigInt(!a.nonzero()));
            factor = factor.mul(a.nonzero() ? a : b);
          } else {
            const k = relativeTurn(a, b);
            if (k < 0) {
              protectedRows.push(m);
              instructions.push(["weight", m, a, b]);
            } else {
              factor = factor.mul(a);
              instructions.push(["phase", m, k]);
            }
          }
        }
        if (deltas.length || linearBasis(protectedRows).length < this.rem.size) {
          const reduced = reducePhaseProgram({n: 0}, instructions, deltas, _scope(this.rem));
          if (reduced.bits.length < this.rem.size) {
            this.stats.conditionalGauss += this.rem.size - reduced.bits.length;
            const next = new PhaseSum(this.memo, this.stats);
            if (!next.load(reduced)) return NIL;
            const pow = reduced.twos + (reduced.roots >> 1);
            if (reduced.roots & 1) factor = factor.mul(ROOT2);
            return value.mul(factor).mul(new Cyclotomic(bit(pow), 0n, 0n, 0n)).mul(next.reduce(components));
          }
        }
      }
      // Candidate checks need only proven zeros. Leave any remaining
      // boundary sum unevaluated and unplanned in that mode.
      if (components === null) return value;
      // Specialization can also make a formerly wide graph narrow.
      if (weights.size && this.memo.kernel !== true && !this.memo.numeratorOnly) {
        const terms = Array.from(weights, ([m, [a, b]]) => ["weight", m, a, b]);
        const trace = tracePlan(terms, _scope(this.rem), this.memo);
        if (trace) return value.mul(trace(0n));
      }
      const rank = weights.size ? contractParities(weights, components, this.memo) : 0;
      const free = this.rem.size - rank;
      return free ? value.mul(new Cyclotomic(bit(free), 0n, 0n, 0n)) : value;
    }

    reduce(components) {
      if (this.rem.size >= 24 && this.w.size) {
        const parts = this.independentParts();
        if (parts) {
          let value = this.scale.turn(this.p.get(0n) ?? 0);
          let free = this.rem.size;
          for (const part of parts) {
            free -= part.rem.size;
            value = value.mul(part.reduce(components));
            if (!value.nonzero()) return NIL;
          }
          if (free) value = value.mul(new Cyclotomic(bit(free), 0n, 0n, 0n));
          return value;
        }
      }

      reduction: while (this.rem.size) {
        if (!this.scale.nonzero()) return NIL;

        // A zero entry is exactly the same GF(2) constraint as 1+χ(m).
        for (const [m, [a, b]] of this.w) {
          if (a.nonzero() && b.nonzero()) continue;
          this.w.delete(m);
          const pivot = bit(bitLength(m) - 1);
          this.scale = this.scale.mul(a.nonzero() ? a : b);
          this.substitute(pivot, (m ^ pivot) | BigInt(!a.nonzero()));
          continue reduction;
        }

        const index = this.incidences();
        let reduced = false;
        for (const {u, links, weights} of index.values()) {
          if (links.length || weights.length) continue;
          const c = this.p.get(u) ?? 0;
          const pair = this.w.get(u);
          this.p.delete(u);
          this.w.delete(u);
          this.rem.delete(u);
          if (pair || (c & 1)) {
            const [a, b] = pair || [UNIT, UNIT];
            this.scale = this.scale.mul(a.add(b.turn(c)));
          } else if (c === 4) {
            return NIL;
          } else if (!c) {
            this.scale = this.scale.mul(TWO);
          } else {
            this.scale = this.scale.mul(ROOT2);
            this.add(0n, c === 2 ? 1 : 7);
          }
          reduced = true;
        }
        if (reduced || this.reducePair(index)) continue;
        if (this.memo.integer && this.reduceIndependent(index)) continue;
        if (this.reduceWeighted(index)) continue;
        return this.contract(components);
      }
      return this.scale.turn(this.p.get(0n) ?? 0);
    }
  }

  const phasePairs = new Map();
  function pairPhases(ac, cu, cv) {
    const key = (ac << 6) | (cu << 3) | cv;
    if (phasePairs.has(key)) return phasePairs.get(key);
    const phis = [];
    let root;
    for (let r = 0; r <= 1; ++r) {
      for (let s = 0; s <= 1; ++s) {
        const e1 = (4 * r + cu) & 7, e2 = (4 * s + cv) & 7;
        const v = UNIT.add(UNIT.turn(e1)).add(UNIT.turn(e2)).add(UNIT.turn(ac + e1 + e2));
        let k = relativeTurn(TWO, v);
        const hasRoot = k === -1;
        if (hasRoot) k = relativeTurn(TWO.mul(ROOT2), v);
        if (k === -1 || (root !== undefined && root !== hasRoot)) {
          phasePairs.set(key, null);
          return null;
        }
        root = hasRoot;
        phis.push(k);
      }
    }
    const [p00, b, a, d] = phis;
    const pair = {root, p00, p10: (a - p00) & 7, p01: (b - p00) & 7, p11: (d - a - b + p00) & 7};
    phasePairs.set(key, pair);
    return pair;
  }

  function prepareReader(poly, options) {
    const shortcut = shortcuts.get(poly)?.(options);
    const reduction = reductions.get(poly);
    const original = poly;
    if (!shortcut) poly = _fold_signs(foldInverseRotations(reduction?.poly ?? poly));
    const visible = bit(poly.n + 1) - 1n;
    let coefficients = [];
    let evaluate = shortcut ?? phaseProgram(poly, coefficients, options, reduction?.stats);
    // Removing gates can change the projection and even leave a wider
    // residual sum. Prefer the original ordering on ties.
    if (reduction && !evaluate.summary.closed) {
      const base = _fold_signs(foldInverseRotations(original)), decoded = [];
      const other = phaseProgram(base, decoded, options);
      if (other.summary.remaining <= evaluate.summary.remaining) {
        poly = base;
        coefficients = decoded;
        evaluate = other;
      }
    }
    const support = shortcut || (evaluate.support && evaluate.summary.hidden >= 12) ? evaluate.support : null;
    function projection(requested) {
      const {decoded, negative} = decodeFactors(poly, visible, coefficients);
      const {buckets, pinned} = projectHidden(decoded, visible, bondCircuits.has(original));
      const info = projectedCandidates(poly, requested, visible, negative, buckets, pinned,
                                       pinned && evaluate.outputCheck?.());
      const {candidates, enoughTies, k} = info;
      const last = bit(poly.n) - 1n;
      if (!enoughTies && candidates.length < k && !candidates.includes(last)) candidates.push(last);
      return info;
    }
    const project = k => support ? support(k) : fixedWords(projection(k), k);
    return {evaluate, support, projection, project};
  }

  function fixedWords({candidates, periods}, requested) {
    let words = unique(candidates).slice(0, requested);
    for (const shift of periods) {
      if (words.length >= requested) break;
      words = unique(words.concat(words.map(x => x ^ shift))).slice(0, requested);
    }
    return words;
  }

  // Use the same fixed candidate list as the browser, without forming
  // a scalar equation or asking for any of its amplitudes.
  function candidateAddresses(poly) {
    return prepareReader(poly, {}).project(16);
  }

  function top16_direct(poly, requested = 16, onProgress, onReader, options = {}) {
    if (requested <= 0) return [];
    if (!Number.isSafeInteger(requested)) throw new RangeError("Expected an integer candidate count");
    const {evaluate, support, projection} = prepareReader(poly, options);
    const reader = checkedReader(poly, evaluate);
    onReader?.(reader);
    function contractCandidates(words) {
      options.onCandidates?.(words);
      const rows = [];
      onProgress?.(0, words.length);
      const equations = words.map(x => {
        const equation = reader.contract(x);
        options.onEquation?.(equation);
        return equation;
      });
      if (options.equationsOnly) return equations;
      if (options.runStages) {
        return (async () => {
          for (const equation of equations) {
            const x = equation.address;
            options.onAddress?.(x, rows.length, words.length);
            const amp = await equation.solveAsync(options.runStages);
            const row = [probability(amp), x, amp];
            rows.push(row);
            options.onRow?.(row);
            onProgress?.(rows.length, words.length);
          }
          return rows.sort(rowOrder);
        })();
      }
      for (const equation of equations) {
        const x = equation.address;
        options.onAddress?.(x, rows.length, words.length);
        const amp = equation.solve();
        const row = [probability(amp), x, amp];
        rows.push(row);
        options.onRow?.(row);
        onProgress?.(rows.length, words.length);
      }
      return rows.sort(rowOrder);
    }
    // The output support is known exactly. Skip the bounded projection
    // for large closed sums. Retain Wid's small-circuit zero rows.
    if (support) return contractCandidates(support(requested));
    const info = projection(requested);
    const {candidates, alternatives, periods, k} = info;

    // The interactive list is fixed before scoring. Expand any missing
    // periodic partners first and actually evaluate every displayed x.
    // The desktop-compatible API also supports its adaptive search below.
    if (options.fixedCandidates || options.equationsOnly || (!alternatives?.length && !periods.length && candidates.length <= requested)) {
      return contractCandidates(fixedWords(info, requested));
    }
    options.onCandidates?.(candidates.slice(0, requested));
    const total = null;
    onProgress?.(0, total);
    const rows = [], representatives = new Set();
    const words = _ordered_words(candidates, alternatives, periods, rows, k);
    let next = words.next();
    function score() {
      while (!next.done) {
        const first = _representative(next.value, periods);
        if (!representatives.has(first)) {
          const amp = evaluate(next.value);
          representatives.add(first);
          rows.push([probability(amp), first, amp]);
          onProgress?.(rows.length, total);
        }
        next = words.next();
      }
      rows.sort(rowOrder);
      for (const shift of periods) {
        const count = rows.length;
        for (let j = 0; j < count; ++j) {
          const [p, x, amp] = rows[j];
          rows.push([p, x ^ shift, amp]);
        }
        rows.sort(rowOrder);
        if (rows.length > k) rows.length = k;
      }
      return rows.slice(0, requested);
    }
    options.onScorer?.(score);
    return score();
  }

  // Source queries always use the direct Oracle. Keep the older polynomial
  // algebra API for callers that explicitly work with reduced equations.
  function amplitudeReader(poly, options = {}) {
    if (typeof poly === "string" || options.uncontracted || (circuits.has(poly) && !Object.keys(options).length)) return oracleReader(poly, options);
    const {evaluate, project} = prepareReader(poly, options);
    const reader = checkedReader(poly, evaluate);
    reader.candidates = () => project(16);
    return reader;
  }

  // The prototype's first pin is a cut in its own, pre-reduction masks.
  // Exchange it with the first hidden sign and expose it as output bit n.
  // This keeps all remaining signs contiguous and the normalization intact.
  function pinSolver(poly, index) {
    if (!Number.isSafeInteger(index) || index < 0 || index >= poly.hidden) {
      throw new RangeError("Pin outside the source polynomial");
    }
    const first = bit(poly.n + 1), pivot = first << BigInt(index);
    const factors = poly.factors.map(f => f.map(([c, m]) =>
      [c, Boolean(m & first) === Boolean(m & pivot) ? m : m ^ first ^ pivot]));
    const lifted = new OutputPolynomial(poly.n + 1, poly.hidden - 1, poly.power, factors);
    const cut = {};
    const program = phaseProgram(_fold_signs(lifted), [], {kernel:false}, undefined, cut);
    return (address, preferred, forced, budget = 1n << 22n) => {
      const x = checkedAddress(poly.n, address);
      const start = preferred < 0 ? x | bit(poly.n) : x;
      const preferredBranch = program.contract(start);
      budget -= preferredBranch.workEstimate();
      if (budget < 0n) return null;
      if (forced) return cut.normalize(preferredBranch.solve());
      const other = program.contract(start ^ bit(poly.n));
      if (other.workEstimate() > budget) return null;
      return cut.normalize(preferredBranch.solve().add(other.solve()));
    };
  }

  function checkedAddress(n, x) {
    if (Number.isSafeInteger(x)) x = BigInt(x);
    if (typeof x !== "bigint" || x < 0n || bitLength(x) > n) {
      throw new RangeError(`Expected an unsigned ${n}-bit address`);
    }
    return x;
  }

  function checkedReader(poly, evaluate) {
    // Keep one interactive batch per reader. An equation owns its scalar,
    // including a result completed later by solve() or solveAsync().
    const equations = new Map();
    const read = x => {
      const equation = read.contract(x);
      return equation.oneShot() ?? equation.solve();
    };
    read.contract = address => {
      const key = Number.isSafeInteger(address) ? BigInt(address) : address;
      const known = equations.get(key);
      if (known) return known;
      const x = checkedAddress(poly.n, key);
      const equation = evaluate.contract(x);
      if (equations.size === 16) equations.delete(equations.keys().next().value);
      equations.set(x, equation);
      return equation;
    };
    read.oneShot = x => read.contract(x).oneShot();
    read.score = address => {
      const key = Number.isSafeInteger(address) ? BigInt(address) : address;
      const known = equations.get(key)?.oneShot();
      if (known) return probability(known);
      return evaluate.score ? evaluate.score(checkedAddress(poly.n, key)) : probability(read(key));
    };
    read.summary = evaluate.summary;
    return read;
  }

  function parseBasis(text) {
    const s = decimalDigits(String(text || "0").trim());
    const m = /^([+-]?)(0[xX](?:_?[\da-fA-F])+|0[oO](?:_?[0-7])+|0[bB](?:_?[01])+|0(?:_?0)*|[1-9](?:_?\d)*)$/.exec(s);
    if (!m) throw new Error(`invalid literal for int() with base 0: ${repr(String(text))}`);
    return (m[1] === "-" ? -1n : 1n) * BigInt(m[2].replaceAll("_", ""));
  }

  function _listing(ring) {
    const poly = ring.read();
    return poly.first16().map((factor, i) => [String(i + 1), poly.format_factor(factor)]);
  }

  function _position_text(ring) {
    return "Position\tWalsh factor\n" + _listing(ring).map(row => row.join("\t")).join("\n");
  }

  function* _amplitude_rows(ring, candidates, precision = 10) {
    const n = typeof ring === "number" ? ring : ring.read().n;
    for (const [prob, x, amp] of candidates) {
      const number = formatNumber(amp.real, precision) + formatNumber(amp.imag, precision, true) + "i";
      yield [String(x), x.toString(2).padStart(n, "0"), number, formatNumber(prob, precision)];
    }
  }

  function _amplitude_text(ring, candidates) {
    return "Candidate address\tBasis state\tEstimated amplitude\tEstimated probability\n" +
      Array.from(_amplitude_rows(ring, candidates, 17), row => row.join("\t")).join("\n");
  }

  const _EXAMPLE = `OPENQASM 3.0;
include "stdgates.inc";

qubit[5] q;
bit[5] c;

// Prepare and entangle
h q;
cx q[0], q[3];
cz q[1], q[2];
t q[1];

// Recombine
ry(pi/4) q[4];
h q[1];
cx q[1], q[4];

c = measure q;
`;

  return Object.freeze({
    build: 15, automaticTerms: 1n << 34n,
    oracleEquation, formatOracleEquation, oraclePhasePolynomial,
    executeStages, rowOrder, qasmGate, matchAmplification, groverStep, groverQasm, groverExpression,
    usesBondPlan: poly => bondCircuits.has(poly),
    compile_qasm, LayeredRing, OutputPolynomial, top16_direct, candidateAddresses, amplitudeReader, oracleReader, pinSolver, parseBasis,
    _parse, _layers, _decompose, _polynomial, _align, _rotation, _coefficients, _scaled,
    _Z, _z_to_complex, _output_periods, _fold_signs, _listing, _position_text,
    _amplitude_rows, _amplitude_text, _EXAMPLE, formatNumber, probability, compareProbabilityText,
    gates: Object.freeze([..._GATES]),
  });
}

// Load the optional WebAssembly kernel only when the legacy polynomial
// solver asks for it. The direct Oracle also works as a single Node file.
if (typeof module !== "undefined" && module.exports) module.exports = createWidV7(() => require("./kernel.js")());
