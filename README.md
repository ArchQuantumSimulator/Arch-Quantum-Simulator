---
license: apache-2.0
---

# Arch Quantum Simulator · Build 14

https://archquantumsimulator.github.io/Arch-Quantum-Simulator/

Arch can query individual amplitudes without constructing a full state vector. Bosonic Pair evaluates coefficients as factored symbolic expressions. It labels results as estimates when it approximates interactions between signs.

Arch is an offline-capable OpenQASM 2.0 / 3.0 quantum circuit compiler, 1D periodic-ring router, symbolic Walsh–Hadamard polynomial inspector, and direct complex-amplitude Oracle that runs inside a single standalone browser file (**[Arch.html](Arch.html)**), as a static web app (**[index.html](index.html)**), or from Node.js (**[oracle.cjs](oracle.cjs)** / **[widv7.js](widv7.js)**) with zero external npm packages.

**Start here** · [Highlights](#highlights) · [Quick start](#quick-start) · [Signed Bell pair](#signed-bell-pair) · [Controls & modes](#oracle-controls--modes) · [Included circuits & benchmarks](#included-circuits--benchmarks) · [Mathematical architecture](#how-arch-computes-an-amplitude) · [OpenQASM support](#openqasm-support) · [Command line & Node.js API](#command-line) · [Building & testing](#building-and-testing) · [License](#license)

<p align="center"><img src="logo.svg" width="72" alt="Arch Quantum Simulator logo"></p>

*In the [signed Bell pair](examples/bell-minus.qasm), each visible outcome has a 50% probability while the amplitude column preserves the relative minus sign.*

---

## Highlights

- **Bosonic Pair** is the default in the browser. It evaluates symbolic blocks and reuses the resulting expressions across addresses. **Allow estimates** starts on for fast candidate selection.
- **Spinor** uses the Spinor Pfaffian reader. It routes circuits onto a periodic qubit ring and supports these methods.
  1. **Exact $n$-mode Thouless–Pfaffian ring contraction** for 1D periodic-ring matchgate, `fSWAP` ($\mathrm{SWAP}\cdot\mathrm{CZ}$), and $H$-dual transverse-field Ising (TFIM) circuits at 100+ qubits and 20+ cycles (`~10⁻¹⁵` precision).
  2. **RCM-routed coherent history merging & algebraic folding** up to a user-specifiable **`Bits`** cutwidth budget (allocating only the actual $2^{\text{active}}$ buffer required, up to the host JavaScript engine's `Float64Array` ceiling).
  3. **Spinor projection** with one or two modes per qubit when estimates are enabled.
  4. **Matchgate routing** for polynomial-time queries with up to one extra parity mode. The [accuracy checks](benchmarks/matchgate-routing.md) include both roundoff-level matches and large phase errors on deeper circuits.
- **Zero-$2^k$-table lazy $\mathbb{F}_2$ parity (`AND + POPCNT`):** Replaces exponential $2^k$ branch-sign tables across anticommuting Pauli rotations with SWAR 32-bit / BigInt `AND + POPCNT` parities, flat Gray-code bytecode, single-scalar complex ratios, and Heisenberg Pauli-frame conjugation.
- **Three Top-16 readout modes in the CLI and API** for polynomial and bounded-table calculations include **Sequential prefix mass** (default), **Marginalize $u \to z$**, and **Analytic $\mathbb{F}_2$ polarity**.
- **Single-file portability:** `node build.cjs` bundles `index.html`, `arch.css`, `logo.svg`, `fonts/*.woff2`, and all JavaScript workers into a single `Arch.html` file that runs offline directly from `file://`.

---

## Quick start

1. Extract the repository or ZIP to a local folder and open **[Arch.html](Arch.html)** in any modern desktop browser. The footer displays **Build 14**.
2. Arch opens the five-qubit **Interference chain** example with **Bosonic Pair** and **Allow estimates** selected. The globe menu switches between English, Simplified Chinese and Japanese. The page remembers your language when browser storage is available. Switching languages preserves the circuit and any active calculation.
3. Choose **Examples** for another circuit or use the folder button (`Ctrl+O`) to open a local QASM file. You can also drag in a file or paste OpenQASM 2 or 3 into the editor.
4. Choose the **Engine** and **Input state** under **Simulation settings**, then click **Run simulation** (`Ctrl+Enter`).
5. Click an amplitude row or a bar to inspect its basis state, complex amplitude, probability and Walsh sum. The magnifier opens the inspector at a specific address.
6. Choose **Amplitude oracle** in the top bar to query 1 to 16 output addresses directly. You can do this before running a candidate search.

**Hosting the modular web edition.** Serve **[index.html](index.html)** with its sibling scripts `widv7.js`, `circuit.js`, `simulator.js`, `amplitude-oracle.js`, `i18n.js` and `app.js`, plus `arch.css`, `logo.svg` and `fonts/`. Simulations run locally in a Web Worker.

---

### Signed Bell pair

Open [examples/bell-minus.qasm](examples/bell-minus.qasm) with **Basis input** set to `0`, or paste:

```qasm
OPENQASM 3.0;
include "stdgates.inc";

qubit[2] q;
bit[2] c;

h q[0];
cx q[0], q[1];
z q[1];

c = measure q;
```

The Hadamard and `CX` prepare the Bell pair and the final `Z` flips the phase of `|11⟩`:

$$
|\psi\rangle = \frac{|00\rangle - |11\rangle}{\sqrt{2}}.
$$

| Address | Basis state | Exact amplitude | Probability |
| ---: | :---: | ---: | ---: |
| 0 | `00` | $1/\sqrt{2}$ | 50% |
| 1 | `01` | $0$ | 0% |
| 2 | `10` | $0$ | 0% |
| 3 | `11` | $-1/\sqrt{2}$ | 50% |

### Basis inputs and addresses

- **Basis input** selects the computational basis state $|s\rangle$ before the first gate; **address** selects $|x\rangle$ immediately before measurement. For $n$ qubits, both range from $0$ to $2^n - 1$.
- **Qubit 0 is the rightmost (least-significant) bit.** Registers are assigned indices in declaration order starting at 0: `qubit[2] a; qubit b;` formats bits as `b a[1] a[0]`, so `0b101` sets `a[0] = 1` and `b = 1`.
- Decimal (`5`), binary (`0b101`), octal (`0o5`), and hexadecimal (`0x5`) literals are accepted everywhere in the UI and CLI (use `0b` for binary; bare `11` is decimal eleven).

---

## Oracle controls & modes

| Control | Behavior |
| --- | --- |
| **Bosonic Pair** *(default)* | Evaluates symbolic coefficients. **Allow estimates** changes only candidate selection. Turn it on for Spinor’s fast search strategy or off for the block’s own search. Amplitudes with approximate sign interactions carry an estimate label in either case. |
| **Spinor** | Uses periodic-ring Pfaffian contraction or exact signal folding and merging. **Allow estimates** permits a labeled projection when exact contraction is unavailable. |
| **Matchgate routing** | Optional under Spinor. Keeps queries and candidate selection on the Pfaffian path. **Allow estimates** permits phase approximations when the circuit cannot be converted exactly by this route. |
| **Cutwidth (bits)** | Appears under Spinor with Matchgate routing off. Sets the bit budget for exact routed contraction. The default is 26 bits, which can use 1 GiB for active values. |

The browser offers these two engines. The [CLI and Node.js API](#command-line) retain their existing defaults and additional modes.

### Result views

| View | What to inspect |
| --- | --- |
| **Logical** | Source gates placed in causal layers before ring routing. |
| **Routed** | Physical schedule on the 1D periodic qubit ring, including decomposed 3-qubit gates and inserted routing `SWAP`s (**Depth** and **Swaps** report this schedule). |
| **Amplitudes** | Top 16 candidate addresses sorted by probability with bit strings, complex amplitudes, and individual probabilities (never renormalized across the subset). |
| **Positions** | First 16 compiled Walsh factors indexed from 1. |
| **Polynomial** | Full symbolic sum over output signs `z[j]` and internal hidden path signs `u[k]`. |

---

## Included circuits & benchmarks

The **Examples** menu provides seven built-in presets, and **[examples/](examples/)** plus **[equations/100q/](equations/100q/)** provide larger standalone benchmarks:

| File | Qubits | Source gates | Hidden signs | Structure & highlights |
| --- | ---: | ---: | ---: | --- |
| [examples/bell-minus.qasm](examples/bell-minus.qasm) | 2 | 3 | 0 | Signed Bell pair $(|00\rangle - |11\rangle)/\sqrt{2}$ |
| [examples/grid-36.qasm](examples/grid-36.qasm) | 36 | 772 | 198 | 2D grid & diagonal couplings routed onto the 1D ring (`~230 ms` in `Arch.html`) |
| [examples/dense-42.qasm](examples/dense-42.qasm) | 42 | 419 | 210 | Arbitrary decimal `Rx/Ry/Rz` layers, half-register `CZ` jumps & prime-stride `CX` (`~240 ms`) |
| [examples/qaoa-42.qasm](examples/qaoa-42.qasm) | 42 | 6,204 | 126 | Three alternating QAOA cost and mixer layers (`~1.5 s`, `omitted = 0`) |
| [examples/grover-48.qasm](examples/grover-48.qasm) | 48 | 372 | 416 | Verified 32-bit marked word `0xabcdef12` + 16 clean ancillas (`A(2882400018) = 2^(-46) * (-3221225471)`) |
| [examples/stride-48.qasm](examples/stride-48.qasm) | 48 | 2,180 | 624 | 12-cycle prime-stride `Clifford + T` supremacy benchmark (`~500 ms` full 12c; exact SV through Cycle 5 at 25 active bits) |
| [equations/100q/rcs_100q_20c.qasm](equations/100q/rcs_100q_20c.qasm) | 100 | 5,388 | — | 100-qubit, 20-cycle random circuit benchmark (`~4.7 s` full 20c; audited against [amplitudes.tsv](equations/100q/amplitudes.tsv)) |

### Accuracy & complexity regimes

Arch separates **polynomial-time ring execution** (`omitted = 0` at arbitrary qubit counts and cycle depths) from **exact full-sum statevector equivalence**:

- **Machine-precision exact SV (`relL2 ≈ 0` to `3×10⁻¹⁴`):**
  - 1D periodic-ring matchgate, `fSWAP` ($\mathrm{SWAP}\cdot\mathrm{CZ}$), and $H$-dual TFIM circuits (`100+` qubits, `20+` cycles).
  - Verified Grover / amplitude amplification recurrences (`grover-48.qasm`) and adjoint mirror cancellations ($U^\dagger U$).
  - Bosonic Pair when all sign interactions are preserved, including corrected projections.
  - General multi-stride `Clifford + T` circuits whose RCM-routed active cutwidth fits within **Bits** (for example: `8q`–`20q` at full `20` cycles in `16 MiB`, and `48q` `stride-48.qasm` through **Cycle 5** in `25` active bits / `512 MiB`, plus `100q` `rcs_100q_20c.qasm` through **Cycle 4** in `12` active bits).
- **Bosonic Pair** labels results with remaining approximate signs as estimates with either checkbox setting. The [statevector comparison](benchmarks/bosonic-pair-sv/README.md) covers 12 cycles through 28 wires and all 48 wires through cycle 5. Results for the full 48-wire, 12-cycle circuit are estimates.
- **Spinor projection** returns labeled estimates when an exact contraction is unavailable and **Allow estimates** is enabled. If a circuit mixes parity, Spinor can encode each qubit with two fermionic modes. Candidate search and direct queries use the same projected state. The projection can introduce large phase and probability errors, even when all gates are retained.

---

## How Arch computes an amplitude

For basis input $s$ and output address $x$, Arch evaluates $A_s(x) = \langle x | U | s \rangle$ using complementary symbolic, stabilizer-phase, and fermionic spinor representations.

### 1. Factored Walsh–Hadamard polynomial

Each output bit is represented by a sign $z_j = (-1)^{x_j}$ and internal branching choices after wire alignment become $h$ hidden signs $u_k \in \{-1, +1\}$:

$$
A_s(x) = 2^{-p/2} \sum_{u \in \{-1,+1\}^h} \prod_j F_j(z, u), \qquad
C_x = [1]_u \prod_j F_j((-1)^x, u), \qquad
P_s(x) = 2^{2h - p} |C_x|^2,
$$

where $[1]_u$ extracts the constant coefficient after applying $u_k^2 = 1$.

### 2. Stabilizer reference, lazy $\mathbb{F}_2$ parity & RCM-routed coherent merging

The direct Oracle splits axial rotations into a Clifford part and a residual Pauli rotation $R_P(\theta) = \exp(-i\theta P / 2)$ with $P = i^k X^a Z^b$, pushing every residual generator through the suffix Clifford tableau:

$$
A'(x) = \cos(\theta/2)\,A(x) - i^{k+1}\sin(\theta/2)(-1)^{b\cdot(x \oplus a)}\,A(x \oplus a).
$$

- **Zero-$2^k$ sign tables:** Branch parities $g_j \cdot L_{j-1} \pmod 2$ are evaluated lazily via bitwise `AND + POPCNT`, compiled to flat typed-array Gray-code bytecode or baked through the Heisenberg Pauli frame when merged operator counts remain bounded.
- **RCM-routed `jointPhaseFrame`:** Histories at cut $j$ whose prefix XOR difference $v = L \oplus L'$ satisfies $v \wedge T = 0$ and $g_k \cdot v = 0$ for all $k > j$ have identical future continuations and are summed coherently in place. Arch evaluates chronological, wire-partner, and Reverse Cuthill–McKee (RCM) topological schedules on the `CX` coupling graph and selects the minimum active bit width up to **Bits**.

### 3. Periodic-ring Thouless–Pfaffian and symbolic Bosonic Pair blocks

- **$n$-mode periodic-ring Pfaffian (`pfaffianRingProgram`):** Auto-detects 1D nearest-neighbor + wrap-around $(n-1, 0)$ matchgate, `fSWAP`, and $H$-dual TFIM circuits, fuses gates per bond, and evaluates exact amplitudes and prefix marginals from $2n \times 2n$ Majorana covariance determinants in $O(m n^2 + n^3)$ time.
- **Dynamic 1D ring routing (`routeRingDynamic`):** Schedules arbitrary 2-qubit interactions onto nearest-neighbor ring slots without end-of-block `restore()` `SWAP` bursts, tracking live physical ring positions `site[q]` directly to readout.
- **Matchgate routing (`matchgateProgram`)** first checks for native matchgates, including alternate wire orders. It then uses a parity partner to encode logical word $x$ as $(x,\mathrm{parity}(x))$. The pairing matrix and pending controlled phases occupy quadratic space. The route accounts for the extra sign on $|11\rangle$ from each fermionic swap.
  - The reader fixes an output bit as soon as its dependencies are ready. It retains independent fourth moments where a block closes at that order, with up to four live data wires and the parity partner. Elsewhere, a general phase may need a projection. The reader uses conditional phase averages from Pfaffians. For sign strings it also fits a rotation between two linear combinations of Majorana modes and uses it when the local overlap improves.
  - `summary.phase.projected` counts phase projections. A nonzero count marks the result as estimated, with no general error bound. High local overlap does not guarantee accurate final amplitudes. Once a result depends on earlier output bits, candidate search uses the same conditional updates as direct queries. Candidate lists can miss peaks.
  - For $m$ decomposed gates and $n$ wires, one query takes at most $O((m+n)n^3)$ arithmetic operations after scheduling. Phase projections can require cubic work. The current state and saved state before the first output use $O(n^2)$ numeric memory, plus the input and schedule. Routing avoids cutwidth tables and streaming over histories.
- **Two-mode Spinor projection (`pairedSpinorProjection`)** encodes each qubit as $|00\rangle$ or $|11\rangle$ so that single-qubit gates preserve fermion parity. It approximates interactions between pairs and reads amplitudes from Pfaffians. Normalization sums over up to 18 active output bits and uses stratified samples for larger projections. Fixed bits retain their reference values in both cases.
- **Bosonic Pair (`symbolicPairBlocks`)** moves terminal permutations and phases to readout. It combines commuting rotations that agree on reachable inputs, preserving the global phase. The reader binds output signs on demand and never sorts, prunes or renormalizes amplitude coefficients.
  - Compact products use linear substitutions of pending signs. The reader chooses an order from their binary ranks, then mixes pairs of values in place. Other products use Walsh characters. A rotation updates $F(u)$ to $\cos(\theta/2) F(u) + i^{k-1}\sin(\theta/2)(-1)^{x\cdot u} F(u\oplus z)$.
  - When the primary projection loses sign interactions, the reader can restore them by coupling Walsh moments of the residual directions. It inverts the moments only at the requested character. The [benchmark notes](benchmarks/bosonic-pair-sv/README.md) explain the cost. A product can use quadratic workspace in the factor count, up to 4 GiB of complex values. Dense projections can double in size per independent direction within that budget.
  - For wider products the reader prioritizes interactions by rotation strength and preserves each rotation’s own sign so it stays unitary. `summary.phase.approximatedSigns` counts remaining changes. A nonzero count sets `estimated: true`. When available, `summary.errorBound` bounds the state 2-norm error from sign changes, excluding floating-point rounding. A null bound means the reader has no useful guarantee. `read.evaluationGroup(x)` identifies addresses that can reuse the last projected calculation.
  - With `requireFull: false`, the **Allow estimates** search uses Spinor’s prefix search and peak refinement on a separate 256-term approximation. These weights affect candidate selection only. Bosonic Pair does not call the Spinor reader.
  - With `requireFull: true`, the reader ranks compact products with up to 12 independent address parities exhaustively. For larger products it ranks addresses within a set of shifts. Both searches can miss peaks. Direct and selected addresses use the same symbolic amplitude calculation in both settings.

---

## OpenQASM support

Arch parses a flat, gate-based subset of OpenQASM 2.0 and 3.0. Statements end with `;` and support `//` and `/* ... */` comments as well as register broadcasts (such as `h q;`).

| Category | Supported syntax |
| --- | --- |
| Headers & includes | `OPENQASM 2.0;`, `OPENQASM 3.0;`, `include "qelib1.inc";`, `include "stdgates.inc";` |
| Registers | `qreg q[3];`, `creg c[3];`, `qubit[3] q;`, `bit[3] c;`, `qubit a;`, `bit b;` |
| 1-qubit gates | `id`, `h`, `x`, `y`, `z`, `s`, `sdg`, `t`, `tdg`, `sx`, `sxdg` |
| 1-qubit rotations | `rx(θ)`, `ry(θ)`, `rz(θ)`, `p(θ)`, `u1(θ)` |
| 2-qubit gates | `cx`, `cy`, `cz`, `swap`, `cp(θ)`, `cu1(θ)`, `crz(θ)`, `rzz(θ)` |
| 3-qubit gates | `ccx`, `ccz`, `cswap` |
| Directives & readout | `barrier q;`, `measure q -> c;`, `c = measure q;`, `measure q;` |

Keep exact multiples of $\pi$ symbolic (e.g. `rz(-pi/4)`, `cp(3*pi/8)`) when you want exact cyclotomic $\mathbb{Z}[\omega]$ recognition ($\omega = e^{i\pi/4}$).

### Exports & keyboard shortcuts

| Export file | Contents |
| --- | --- |
| `amplitudes.tsv` | Ranked candidate rows with decimal addresses, padded bit strings, complex amplitudes, and probabilities |
| `positions.tsv` | First 16 compiled Walsh factors |
| `polynomial.txt` | Complete symbolic output polynomial |
| `equation-ADDRESS.txt` | Contracted Oracle scalar result and method metadata |
| `phase-ADDRESS.txt` | Clifford reference generators, Pauli masks, angles, and fixed-address phase equation |
| `amplitude-ADDRESS.txt` | Walsh sum specialized to one output address |
| `oracle.tsv` | Direct Oracle query table in display order |

| Shortcut | Action (`⌘` instead of `Ctrl` on macOS) |
| --- | --- |
| `Ctrl+Enter` | Run simulation |
| `Ctrl+O` | Open local `.qasm` file |
| `Ctrl+S` | Download current result view |
| `Ctrl+Shift+S` | Download editor QASM source |
| `Esc` | Close active dialog/menu or stop running simulation |
| `?` | Open simulator guide |

---

## Command line

**[oracle.cjs](oracle.cjs)** runs the exact same engine as the browser worker and requires only Node.js (v18+):

```sh
# Default mode: Spinor Pfaffian (omitted = 0, default cutwidth budget = 26 bits / 1 GiB)
node oracle.cjs examples/bell-minus.qasm 3 0 1 2
node oracle.cjs examples/stride-48.qasm --candidates

# Bosonic Pair with fast candidate selection
node oracle.cjs quantum_supremacy_48q_12c.qasm --max-bits pair --candidates

# Spinor with Matchgate routing
node oracle.cjs quantum_supremacy_48q_12c.qasm --matchgate-routing --plan
node oracle.cjs quantum_supremacy_48q_12c.qasm --matchgate-routing --candidates
node oracle.cjs quantum_supremacy_48q_12c.qasm --matchgate-routing 0 1 2

# Specify a nonnegative cutwidth bit budget for Spinor Pfaffian (0 = table-free)
node oracle.cjs examples/stride-48.qasm --cutwidth-bits 28 --candidates
node oracle.cjs examples/stride-48.qasm --cutwidth-bits 0 0 1 2

# Polynomial Pauli-conjugation mode (--auto) with any of the 3 Top-16 readout modes
node oracle.cjs examples/grover-48.qasm --auto --candidate-mode prefix --candidates
node oracle.cjs examples/dense-42.qasm --auto --candidate-mode marginal --candidates
node oracle.cjs examples/dense-42.qasm --auto --candidate-mode analytic --candidates

# Direct numerical table mode (--max-bits N, any nonnegative integer) & JSON output
node oracle.cjs examples/stride-48.qasm 74288329729728 --max-bits 20 --json

# Export the complete fixed-address phase equation (including all residual rotations)
node oracle.cjs examples/stride-48.qasm 74288329729728 --equation --json > phase.json
```

### Programmatic Node.js API

```js
const fs = require("node:fs");
const wid = require("./widv7.js");

const source = fs.readFileSync("examples/stride-48.qasm", "utf8");

// Spinor Pfaffian with custom cutwidth bit ceiling (omitted === 0)
const spinor = wid.oracleReader(source, {
  start: 0n,
  maxBits: "pfaffian",
  cutwidthBits: 26,
});
const top16 = spinor.candidates(16);
console.log("Top address:", top16[0], "Amplitude:", spinor(top16[0]), "Prob:", spinor.score(top16[0]));

const routed = wid.oracleReader(source, {maxBits: "pfaffian", matchgateRouting: true});
console.log(routed.summary.estimated, routed.summary.phase?.projected, routed(0n));

// Table-free polynomial reader with selectable Top-16 readout ("prefix" | "marginal" | "analytic")
const polyReader = wid.oracleReader(source, {
  maxBits: "auto",
  candidateMode: "prefix",
});
console.log(polyReader.at(0n).toString());
```

### Optional external readout circuit generation

```sh
node oracle.cjs examples/bell-minus.qasm 3 --block > block.qasm
node oracle.cjs examples/bell-minus.qasm 3 --readout > readout.qasm
node oracle.cjs examples/bell-minus.qasm 3 --decode result.json
```

---

## Building and testing

If cloning from Git, ensure Git LFS font assets (`fonts/*.woff2`) are present (`build.cjs` verifies font headers and rejects LFS pointers so `Arch.html` never embeds broken fonts). After any edit to `index.html`, `arch.css`, or the JS modules, rebuild `Arch.html` to keep both editions in byte-for-byte parity:

```sh
node build.cjs
node tests/oracle.cjs
node tests/algebra.cjs
node tests/bench-oracle.cjs
node --test tests/bosonic-pair.cjs
node --test tests/spinor-projection.cjs
node equations/100q/check_oracle.cjs
```

| Suite / tool | Purpose |
| --- | --- |
| `node build.cjs` | Bundles `index.html`, `arch.css`, `logo.svg`, `fonts/*.woff2`, and scripts into standalone `Arch.html` |
| `node tests/oracle.cjs` | Direct Oracle, complex ratios, joint phases, all 3 Top-16 modes, periodic-ring & Spinor Pfaffian, and CLI checks |
| `node tests/algebra.cjs` | Exact phase polynomial, cyclotomic $\mathbb{Z}[\omega]$ reductions, Grover recurrence, and 16-candidate equation checks |
| `node --test tests/bosonic-pair.cjs` | CZ ring, GHZ, independent blocks, Mixed preset, symbolic coefficients, statevector checks and both candidate searches on the 48-qubit circuit |
| `node --test tests/spinor-projection.cjs` | Spinor estimate selection, normalization with idle wires and SWAPs, and 48-qubit candidate and oracle agreement |
| `node tests/matchgate-routing.cjs` | Matchgate signs, conditional probabilities, parity encoding, phase projections and 48-qubit state-vector samples |
| `node --expose-gc benchmarks/matchgate-routing.cjs` | Runtime and memory on the 48-qubit circuit. See [the benchmark](benchmarks/matchgate-routing.md) for reference checks. |
| `node tests/bench-oracle.cjs` | Preparation, 16-address binding, and 1,000,000-read throughput benchmark (8, 155, and 702 qubits) |
| `node equations/100q/check_oracle.cjs` | 100-qubit, 20-cycle audit against archived equations and contracted reference sums |
| `node build-kernel.cjs` | Rebuilds optional WebAssembly algebra kernel (`kernel.js`) from `kernel.cpp` using `clang++` |
| `python3 -B tests/browser.py` | Offline Playwright end-to-end tests across both `index.html` and `Arch.html` |

---

## Troubleshooting

| Symptom | Resolution |
| --- | --- |
| Browser shows blank page or raw HTML | Extract the archive first and open `Arch.html` directly, or serve `index.html` with all sibling assets and `fonts/` reachable. |
| Spinor reports that routing needs phase estimates | Enable **Allow estimates** to permit phase projections. Changing cutwidth has no effect on Matchgate routing. |
| Result shows **Estimate** | Spinor can approximate phases or interactions. In **Bosonic Pair**, some sign interactions are approximate and **Allow estimates** changes only the candidate search. |
| Address or basis input rejected | Check that the value is in $0 \dots 2^n - 1$ and prefix binary strings with `0b` (`0b101`, not `101`). |

---

## License

Arch's original code, documentation, and example circuits are licensed under the **[Apache License, Version 2.0](https://www.apache.org/licenses/LICENSE-2.0)** (`Apache-2.0`).

Bundled third-party assets retain their respective licenses, including the [SIL Open Font License 1.1](fonts/OFL.txt) for Adwaita Sans and Adwaita Mono, and archived prototype notices in [prototype/NOTICE.md](prototype/NOTICE.md).
