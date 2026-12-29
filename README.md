---
license: apache-2.0
---

# Arch Quantum Simulator · Build 12

https://archquantumsimulator.github.io/Arch-Quantum-Simulator/

Arch evaluates the entire $2^n$ state space at once with zero tree/branching, zero MPS, zero tensor contraction, and zero pruning.

Arch is an offline-capable OpenQASM 2.0 / 3.0 quantum circuit compiler, 1D periodic-ring router, symbolic Walsh–Hadamard polynomial inspector, and direct complex-amplitude Oracle that runs inside a single standalone browser file (**[Arch.html](Arch.html)**), as a static web app (**[index.html](index.html)**), or from Node.js (**[oracle.cjs](oracle.cjs)** / **[widv7.js](widv7.js)**) with zero external npm packages.

**Start here** · [Highlights](#highlights) · [Quick start](#quick-start) · [Signed Bell pair](#signed-bell-pair) · [Controls & modes](#oracle-controls--modes) · [Included circuits & benchmarks](#included-circuits--benchmarks) · [Mathematical architecture](#how-arch-computes-an-amplitude) · [OpenQASM support](#openqasm-support) · [Command line & Node.js API](#command-line) · [Building & testing](#building-and-testing) · [License](#license)

<p align="center"><img src="logo.svg" width="72" alt="Arch Quantum Simulator logo"></p>

*In the [signed Bell pair](examples/bell-minus.qasm), each visible outcome has a 50% probability while the amplitude column preserves the relative minus sign.*

---

## Highlights

- **Spinor Pfaffian default Oracle (`omitted = 0`):** Routes arbitrary circuits onto a 1D periodic qubit ring and contracts amplitudes through a tiered exact + spinor pipeline:
  1. **Exact $n$-mode Thouless–Pfaffian ring contraction** for 1D periodic-ring matchgate, `fSWAP` ($\mathrm{SWAP}\cdot\mathrm{CZ}$), and $H$-dual transverse-field Ising (TFIM) circuits at 100+ qubits and 20+ cycles (`~10⁻¹⁵` precision).
  2. **RCM-routed coherent history merging & algebraic folding** up to a user-specifiable **`Bits`** cutwidth budget (allocating only the actual $2^{\text{active}}$ buffer required, up to the host JavaScript engine's `Float64Array` ceiling).
  3. **Dynamic un-restored 1D ring routing + $2n$-mode Bosonic-Pair $(N+4)\to N$ Grassmann Schur Split-and-Merge Pfaffian contraction** with a $\phi = \pi/2$ loop-closing spinor holonomy gauge — keeping all gates (`omitted = 0`), unit physical-subspace norm, and linear runtime scaling out to 100+ qubits and 200+ cycles.
- **Zero-$2^k$-table lazy $\mathbb{F}_2$ parity (`AND + POPCNT`):** Replaces exponential $2^k$ branch-sign tables across anticommuting Pauli rotations with SWAR 32-bit / BigInt `AND + POPCNT` parities, flat Gray-code bytecode, single-scalar complex ratios, and Heisenberg Pauli-frame conjugation.
- **Three polynomial-time Top-16 readout modes** (for polynomial / bounded-table modes): **Sequential prefix mass** (default), **Marginalize $u \to z$**, and **Analytic $\mathbb{F}_2$ polarity**.
- **Single-file portability:** `node build.cjs` bundles `index.html`, `arch.css`, `logo.svg`, `fonts/*.woff2`, and all JavaScript workers into a single ~728 KB `Arch.html` file that runs offline directly from `file://`.

---

## Quick start

1. Extract the repository or ZIP to a local folder and open **[Arch.html](Arch.html)** in any modern desktop browser. The footer displays **Build 12**.
2. Arch runs **Ring interference** on startup with **Spinor Pfaffian** selected by default. Choose **Examples → Bell pair** for a two-qubit check, or **Open QASM** (`Ctrl+O`) to load any `.qasm` file (drag-and-drop onto the window also works).
3. Paste or edit OpenQASM 2.0 / 3.0 in the editor, set **Basis input**, adjust **Oracle mode** or **Bits** if desired, and click **Run simulation** (`Ctrl+Enter`).
4. Click any row in **Amplitudes** (or the target icon above the table) to inspect its basis state, complex amplitude, probability, specialized Walsh sum, and contracted Oracle equation.
5. Click **Oracle** beside the filename to query 1 to 16 explicit output addresses directly in any order without running a candidate search.

**Hosting the modular web edition.** Serve **[index.html](index.html)** from a static web root while keeping the relative paths to `widv7.js`, `circuit.js`, `simulator.js`, `amplitude-oracle.js`, `app.js`, `arch.css`, `logo.svg`, and `fonts/`. No backend, account, or API key is used; all simulation runs locally inside a Web Worker.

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
| **Spinor Pfaffian** *(default)* | Retains every gate (`omitted = 0`). Uses exact $n$-mode periodic-ring Thouless–Pfaffian contraction on matchgate/`fSWAP`/TFIM rings, exact RCM-routed coherent history merging up to **Bits**, and dynamic 1D ring-routed $2n$-mode $(N+4)\to N$ Schur-Pfaffian contraction beyond **Bits**. Disables **Top 16** and **Allow estimates**. |
| **Auto** | Table-free (`0`-bit) polynomial Pauli-frame folding, single-scalar complex ratios, and bounded Heisenberg Pauli baking. Can emit labeled estimates when **Allow estimates** is checked. |
| **Phase (full sum)** | Retains all residual rotations in the binary phase sum without an active-bit cap (can take exponential time on deep non-Clifford cores). |
| **Custom bits / `0..26 bits`** | Direct fast Walsh–Hadamard / coherent joint-phase coefficient tables capped at the specified bit width (`20` bits = 16 MiB, `26` bits = 1 GiB, `28` bits = 4 GiB). |
| **Bits** | User-specifiable nonnegative integer bit budget (`26` by default). Controls the exact routed cutwidth ceiling in **Spinor Pfaffian** mode (set to `0` to force pure 0-table $2n\times 2n$ Schur-Pfaffian) or the table width in **Custom bits** mode. Memory is allocated lazily at $16 \times 2^{\text{active}}$ bytes only when a circuit closes within the budget. |
| **Top 16** | Selects the polynomial-time candidate ranking strategy for `Auto` and table modes: **Sequential prefix mass** (default), **Marginalize $u \to z$**, or **Analytic $\mathbb{F}_2$ polarity**. |
| **Allow estimates** | When checked (in `Auto` or table modes), rotations outside the active basis are replaced by their Clifford part and reported with an explicit omitted count and error bound. Clear to require exact retention of every rotation. |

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

The **Examples** menu provides six built-in presets, and **[examples/](examples/)** plus **[equations/100q/](equations/100q/)** provide larger standalone benchmarks:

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
  - Single-layer closed non-matchgate rings (`C4`–`C10` `CZ`/`Rzz` + `T` + `Rx/Ry`), $n$-qubit GHZ chains, trees, and universal 2-qubit circuits of arbitrary depth via the $(N+4)\to N$ Schur split-and-merge holonomy update.
  - General multi-stride `Clifford + T` circuits whose RCM-routed active cutwidth fits within **Bits** (for example: `8q`–`20q` at full `20` cycles in `16 MiB`, and `48q` `stride-48.qasm` through **Cycle 5** in `25` active bits / `512 MiB`, plus `100q` `rcs_100q_20c.qasm` through **Cycle 4** in `12` active bits).
- **Polynomial-time Schur-Pfaffian closure (beyond the `Bits` / RAM cutwidth ceiling):**
  - When stacked 2D / multi-stride non-matchgate `CZ + T` loops exceed the host's cutwidth bit budget (e.g., `48q` Cycles 6–200+ or `100q` Cycles 5–20+ at default RAM limits), **Spinor Pfaffian** hands off to the dynamic ring-routed $2n \times 2n$ Schur-Pfaffian manifold. It retains all gates (`omitted = 0`), preserves physical-subspace unit normalization ($\sum_x |A(x)|^2 \approx 1$), and scales linearly in cycle count (`~0.5 s` at 20c, `~2.5 s` at 100c on 48q), providing a single-Pfaffian spinor projection rather than the `#P`-hard full-sum statevector (see [equations/100q/accuracy.md](equations/100q/accuracy.md) and [equations/100q/phase.md](equations/100q/phase.md) for full derivations and Cycle 0–20 verification scripts).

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

### 3. Periodic-ring Thouless–Pfaffian & $(N+4)\to N$ Schur Split-and-Merge

- **$n$-mode periodic-ring Pfaffian (`pfaffianRingProgram`):** Auto-detects 1D nearest-neighbor + wrap-around $(n-1, 0)$ matchgate, `fSWAP`, and $H$-dual TFIM circuits, fuses gates per bond, and evaluates exact amplitudes and prefix marginals from $2n \times 2n$ Majorana covariance determinants in $O(m n^2 + n^3)$ time.
- **Dynamic 1D ring routing (`routeRingDynamic`):** Schedules arbitrary 2-qubit interactions onto nearest-neighbor ring slots without end-of-block `restore()` `SWAP` bursts, tracking live physical ring positions `site[q]` directly to readout.
- **$2n$-mode Bosonic-Pair $(N+4)\to N$ Schur Split-and-Merge (`bosonicPairPfaffianProgram`):** Encodes each physical wire $p$ in an adjacent fermion pair $(2p, 2p+1)$ with $|0\rangle_p = |00\rangle$ and $|1\rangle_p = |11\rangle$:
  - Every 1-qubit gate (`H`, `T`, `S`, `SX`, `Rx`, `Ry`, `Rz`) is an exact adjacent matchgate on $(2p, 2p+1)$.
  - Every routing `SWAP` is an exact $O(n)$ pair permutation $(2a, 2a+1) \leftrightarrow (2b, 2b+1)$ with exchange sign $(-1)^{2\times 2} = +1$.
  - Diagonal 2-qubit ring gates (`CZ`, `Rzz`, `CP`, `CRz`, and `CX`/`CY` via Hadamard conjugation) temporarily split the active modes into a pre-allocated $(2n+4)\times(2n+4)$ skew-symmetric workspace, couple the fresh slots with $\lambda = \sqrt{m_A m_B - m_{AB}}$ (switching the $SL(2)$ cross-chord gauge from $\phi = 0$ on tree bonds to $\phi = \pi/2$ on loop-closing bonds), and immediately contract back to $2n \times 2n$ via two sparse $O(n^2)$ Grassmann Schur complements before reading out amplitudes via `complexPfaffian`.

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

# Specify any nonnegative cutwidth bit budget for Spinor Pfaffian (0 = pure 2n×2n Schur-Pfaffian, 28 = 4 GiB, etc.)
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
node equations/100q/check_oracle.cjs
```

| Suite / tool | Purpose |
| --- | --- |
| `node build.cjs` | Bundles `index.html`, `arch.css`, `logo.svg`, `fonts/*.woff2`, and scripts into standalone `Arch.html` |
| `node tests/oracle.cjs` | Direct Oracle, complex ratios, joint phases, all 3 Top-16 modes, periodic-ring & Spinor Pfaffian, and CLI checks |
| `node tests/algebra.cjs` | Exact phase polynomial, cyclotomic $\mathbb{Z}[\omega]$ reductions, Grover recurrence, and 16-candidate equation checks |
| `node tests/bench-oracle.cjs` | Preparation, 16-address binding, and 1,000,000-read throughput benchmark (8, 155, and 702 qubits) |
| `node equations/100q/check_oracle.cjs` | 100-qubit, 20-cycle audit against archived equations and contracted reference sums |
| `node build-kernel.cjs` | Rebuilds optional WebAssembly algebra kernel (`kernel.js`) from `kernel.cpp` using `clang++` |
| `python3 -B tests/browser.py` | Offline Playwright end-to-end tests across both `index.html` and `Arch.html` |

---

## Troubleshooting

| Symptom | Resolution |
| --- | --- |
| Browser shows blank page or raw HTML | Extract the archive first and open `Arch.html` directly, or serve `index.html` with all sibling assets and `fonts/` reachable. |
| Large `Bits` value throws `RangeError` in `Custom bits` mode | Your browser or Node runtime reached its physical `Float64Array` allocation ceiling. Switch **Oracle mode** to **Spinor Pfaffian** (which automatically falls back to the $2n\times 2n$ Schur-Pfaffian engine when a circuit exceeds RAM) or lower **Bits**. |
| Result shows **Estimate** | Only occurs in `Auto` or bounded numeric table modes when **Allow estimates** is checked. Switch to **Spinor Pfaffian** for `omitted = 0`, increase **Bits**, or clear **Allow estimates**. |
| Address or basis input rejected | Check that the value is in $0 \dots 2^n - 1$ and prefix binary strings with `0b` (`0b101`, not `101`). |

---

## License

Arch's original code, documentation, and example circuits are licensed under the **[Apache License, Version 2.0](https://www.apache.org/licenses/LICENSE-2.0)** (`Apache-2.0`).

Bundled third-party assets retain their respective licenses, including the [SIL Open Font License 1.1](fonts/OFL.txt) for Adwaita Sans and Adwaita Mono, and archived prototype notices in [prototype/NOTICE.md](prototype/NOTICE.md).
