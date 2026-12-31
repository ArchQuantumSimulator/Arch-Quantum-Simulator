// Arch's offline worker. The body and the native Wid factory are already
// loaded from local scripts. A Blob also works when index.html is opened
// directly from a file manager, without a web server.
function archSimulator(post) {
  "use strict";
  const engine = createWidV7();
  let reader, started;
  const time = () => performance.now() - started;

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
      short: Array.from(engine._amplitude_rows(reader.n, rows, 10)),
      full: Array.from(engine._amplitude_rows(reader.n, rows, 17)),
      exact: rows.map(([, , z]) => z.exact ?? null),
      summary: reader.summary,
    };
  }

  function evaluate(address, index, total, describe = true) {
    const direct = index === undefined;
    // The reader is synchronous, but the UI can paint messages from this
    // worker while an individual address is still being evaluated.
    let last = -Infinity;
    function progress(fraction) {
      const elapsed = time();
      if (fraction === 1 || elapsed - last < 50) return;
      last = elapsed;
      post({type:"progress", address, index, total, fraction, elapsed});
    }
    progress(null);
    const entry = reader.at(address,progress), z = entry.oneShot();
    const row = [engine.probability(z), address, z];
    post({type:direct ? "address" : "row", address, index, total, ...formatted([row]), elapsed:time()});
    if (describe) post({type:"equation", address, summary:entry.summary, text:entry.toString(), direct});
    return row;
  }

  return function run({type, source, basis, address, addresses, describe, options}) {
    try {
      if (type === "phaseEquation") {
        const eq = engine.oracleEquation(source, address, {...options, start:engine.parseBasis(basis)});
        post({type, address, text:engine.formatOracleEquation(eq)});
      } else if (type === "build") {
        started = performance.now();
        reader = null;
        const start = engine.parseBasis(basis);
        let logical, routed;
        const ring = engine.compile_qasm(source, start, (schedule, gates) => {
          logical = gates;
          routed = schedule;
        }, {optimizeRouting:true});
        const {poly, depth, swaps} = ring;
        const {n, hidden, power, factors} = poly;
        post({
          type:"compiled", terms:factors, stats:{n, depth, swaps, hidden, power, factors:factors.length},
          start:start.toString(2).padStart(n, "0"),
          logical:logicalLayout(n, logical), routed:{depth, gates:routed},
          listing:engine._listing(ring), positions:engine._position_text(ring),
        });
        reader = engine.oracleReader(poly, options);
        const words = reader.candidates();
        post({type:"candidates", words, elapsed:time(), summary:reader.summary});
        const rows = words.map((word,i) => evaluate(word, i, words.length)).sort(engine.rowOrder);
        post({type:"results", elapsed:time(), ...formatted(rows)});
      } else if (type === "addresses") {
        // A query from the editor needs neither a polynomial nor a peak search.
        if (!reader) {
          started = performance.now();
          reader = engine.oracleReader(source, {...options, start:engine.parseBasis(basis)});
        }
        for (const address of addresses) evaluate(BigInt(address), undefined, undefined, describe);
      }
    } catch (e) {
      if (type === "phaseEquation") post({type, error:e.message || String(e)});
      else post({type:"error", action:type, message:e.message || String(e)});
    }
  };
}

function localSimulator(receive) {
  const code = [
    typeof archKernel === "function" ? archKernel.toString() : "",
    createWidV7.toString(),
    archSimulator.toString(),
    "const simulate = archSimulator(value => self.postMessage(value));",
    "self.onmessage = event => simulate(event.data);",
  ].join("\n");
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
