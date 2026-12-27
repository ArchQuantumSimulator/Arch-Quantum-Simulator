// Arch's offline worker. The body and the native Wid factory are already
// loaded from local scripts. A Blob also works when index.html is opened
// directly from a file manager, without a web server.
function archSimulator(post) {
  "use strict";
  const engine = createWidV7();
  let ring = null, readAddress = null;
  let started = 0, lastUpdate = 0, active = null;
  // Check the cost before launching any residual solve, including probes.
  // There is no interactive override that can start an unbounded sweep.
  const automaticTerms = 1n << 34n;

  // The browser may not provide SharedArrayBuffer on file://. Each worker
  // gets its own bounded arena and returns just a scalar or four residues.
  const threads = Math.min(4, self.navigator?.hardwareConcurrency || 1);
  const budget = self.navigator?.deviceMemory <= 2 ? 64 : 256;
  const memoryBytes = Math.floor(budget * 1024 ** 2 / threads);
  const pool = [];
  let parallel = threads > 1 && typeof Worker === "function";
  function stageWorker() {
    const code = [archKernel.toString(), createWidV7.toString(),
      "const engine = createWidV7();",
      `self.onmessage = ({data: {job, lane, lanes}}) => {
        let last = 0;
        try {
          const result = engine.executeStages(job, lane, lanes, progress => {
            if (performance.now() - last >= 175) {
              self.postMessage({progress});
              last = performance.now();
            }
          });
          self.postMessage({result});
        } catch (error) { self.postMessage({error: error.message}); }
      };`].join("\n");
    const url = URL.createObjectURL(new Blob([code], {type: "text/javascript"}));
    try { return new Worker(url, {name: "Arch · Equation solver"}); }
    finally { URL.revokeObjectURL(url); }
  }

  async function runStages(job, progress) {
    const total = (1n << BigInt(job.cuts)) * BigInt(job.primes.length || 1);
    const lanes = Math.min(threads, Number(total));
    if (parallel && lanes > 1) {
      try {
        while (pool.length < lanes) pool.push(stageWorker());
        const states = Array.from({length: lanes}, () => ({terms: 0n, done: 0n}));
        progress({terms: 0n, done: 0n, lanes});
        return await Promise.all(states.map((_, lane) => new Promise((resolve, reject) => {
          const worker = pool[lane];
          worker.onerror = event => { event.preventDefault(); reject(new Error(event.message)); };
          worker.onmessage = ({data}) => {
            if (data.error) return reject(new Error(data.error));
            if (data.result) return resolve(data.result);
            states[lane] = data.progress;
            const sum = field => states.reduce((n, s) => n + s[field], 0n);
            progress({terms: sum("terms"), done: sum("done"), lanes});
          };
          worker.postMessage({job, lane, lanes});
        })));
      } catch {
        // Nested workers are optional. Restart on this worker if the
        // browser refuses them, without mixing partial results.
        parallel = false;
        for (const worker of pool.splice(0)) worker.terminate();
      }
    }
    progress({terms: 0n, done: 0n});
    return [engine.executeStages(job, 0, 1, progress)];
  }

  // This placement is only for drawing the source. Pass the physical
  // schedule through unchanged, including empty matching slots.
  function logicalLayout(n, gates) {
    const next = new Array(n).fill(0), result = [];
    let depth = 0;
    for (const [name, sites, angle] of gates) {
      if (name === "barrier") { next.fill(depth); continue; }
      const left = Math.min(...sites), right = Math.max(...sites);
      let layer = 0;
      for (let q = left; q <= right; ++q) layer = Math.max(layer, next[q]);
      for (let q = left; q <= right; ++q) next[q] = layer + 1;
      depth = Math.max(depth, layer + 1);
      result.push([layer, name, sites, angle]);
    }
    return {depth, gates: result.sort((x, y) => x[0] - y[0])};
  }

  function formatted(rows) {
    return {
      short: Array.from(engine._amplitude_rows(ring, rows, 10)),
      full: Array.from(engine._amplitude_rows(ring, rows, 17)),
      values: rows.map(([p, , z]) => [Number(p), Number(z.real), Number(z.imag)]),
      exact: rows.map(([, , z]) => z.exact ?? null),
    };
  }

  function time() { return performance.now() - started; }

  function finish(rows) {
    active = null;
    post({type: "results", elapsed: time(), ...formatted(rows), tsv: engine._amplitude_text(ring, rows)});
  }

  function onContraction(progress) {
    if (!active) return;
    const now = time();
    if (!progress.terms || now - lastUpdate >= 250) {
      post({type: "contraction", elapsed: now, address: active.address, ...progress});
      lastUpdate = now;
    }
  }

  function onEquation(equation, request) {
    post({type: "equation", address: equation.address, summary: equation.summary,
          text: equation.toString(), elapsed: time(), request});
  }

  async function evaluateAll(equations) {
    const rows = [], total = equations.length;
    for (const equation of equations) {
      const address = equation.address;
      let amp = equation.oneShot();
      if (!amp && equation.workEstimate() > automaticTerms) continue;
      active = {address, index: rows.length, total};
      if (!amp) {
        post({type: "contracting", ...active, elapsed: time()});
        amp = await equation.solveAsync(runStages);
      }
      const row = [engine.probability(amp), address, amp];
      rows.push(row);
      post({type: "row", ...active, ...formatted([row]), elapsed: time()});
      active = null;
    }
    if (rows.length < total) post({type: "pending", elapsed: time(), count: total - rows.length});
    else finish(rows.sort(engine.rowOrder));
  }

  async function run({type, source, basis, address, request}) {
    try {
      if (type === "build") {
        started = performance.now();
        lastUpdate = 0;
        readAddress = active = null;
        ring = null;
        const start = engine.parseBasis(basis.trim());
        let logical, routed;
        ring = engine.compile_qasm(source, start, (schedule, gates) => {
          logical = gates;
          routed = schedule;
        }, {optimizeRouting: true});
        const {poly, depth, swaps} = ring;
        const {n, hidden, power, factors} = poly;
        post({
          type: "compiled", terms: factors, stats: {n, depth, swaps, hidden, power, factors: factors.length},
          start: start.toString(2).padStart(n, "0"),
          logical: logicalLayout(n, logical), routed: {depth, gates: routed},
          listing: engine._listing(ring), positions: engine._position_text(ring),
        });
        const equations = engine.top16_direct(poly, 16, null, reader => { readAddress = reader; }, {
          equationsOnly: true, memoryBytes,
          onCandidates: words => post({
            type: "candidates", words, elapsed: time(), reduction: readAddress.summary,
          }),
          onEquation, onContraction,
        });
        await evaluateAll(equations);
      } else if (type === "address" && ring) {
        const x = engine.parseBasis(address.trim());
        readAddress ??= engine.amplitudeReader(ring.read());
        const equation = readAddress.contract(x);
        onEquation(equation, request);
        const immediate = equation.oneShot();
        if (!immediate && equation.workEstimate() > automaticTerms) return;
        const z = immediate ?? await equation.solveAsync(runStages);
        post({type, request, ...formatted([[engine.probability(z), x, z]])});
      }
    } catch (e) {
      active = null;
      post({type: "error", action: type, compiled: Boolean(ring), request, message: e.message || String(e)});
    }
  }
  // Keep successive inspector requests from reusing a busy worker.
  let pending = Promise.resolve();
  return data => { pending = pending.then(() => run(data)); return pending; };
}

function localSimulator(receive) {
  const code = [archKernel.toString(), createWidV7.toString(), archSimulator.toString(),
    "const simulate = archSimulator(value => self.postMessage(value));",
    "self.onmessage = event => simulate(event.data);"].join("\n");
  const url = URL.createObjectURL(new Blob([code], {type: "text/javascript"}));
  const worker = new Worker(url, {name: "Arch · Wid V7"});
  let closed = false;
  worker.onmessage = event => { if (!closed) receive(event.data); };
  worker.onerror = event => {
    if (!closed) receive({type: "error", action: "worker", message: event.message || "Local worker failed to start"});
  };
  return {
    send: data => worker.postMessage(data),
    stop() {
      closed = true;
      worker.terminate();
      URL.revokeObjectURL(url);
    },
  };
}
