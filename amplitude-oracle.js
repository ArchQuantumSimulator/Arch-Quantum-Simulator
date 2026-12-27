// A circuit owns one Python worker and completed rows.
function oracleCircuit(engine, source, start) {
  const [n, gates] = engine._parse(source);
  if (start < 0n || start >= 1n << BigInt(n)) throw Error("Expected an unsigned " + n + "-bit input");
  const local = {n, start, source};
  // Earlier Arch exports add an inverse circuit and clean reflection ladders.
  // Use their small preparation only if every gate and reversal matches.
  const original = start === 0n && engine.matchAmplification(n, gates);
  if (original) {
    local.source = ["OPENQASM 3.0;", 'include "stdgates.inc";', "qubit[" + original.n + "] q;",
      ...original.gates.flatMap(g => engine.qasmGate(g))].join("\n");
    local.start = original.start;
    local.wrapper = {marked:String(original.marked), width:n, data:original.n, iterations:original.iterations};
  }
  return local;
}

function createAmplitudeOracle(engine, source, start, update) {
  const circuit = oracleCircuit(engine, source, start);
  const rows = new Map();
  let worker = null, ready = false, wanted = [], batch = [];
  const session = {circuit, rows, query, stop, digest:"", error:"", busy:false, paused:false,
    current:null, progress:null};

  function stop() {
    worker?.terminate();
    worker = null;
    ready = false;
    session.busy = false;
    session.paused = true;
    session.current = session.progress = null;
  }

  function launch() {
    session.digest = "";
    const instance = localAmplitudeOracle(circuit, data => {
      if (instance !== worker) return; // A stopped interpreter may still have queued messages.
      if (data.type === "error") {
        session.error = data.message;
        stop();
      } else if (data.type === "verified") session.digest = data.digest;
      else if (data.type === "ready") ready = true;
      else if (data.type === "progress") {
        session.progress = data;
        update(session, true);
        return;
      } else if (data.type === "result") {
        // Preserve the integer numerator across the Python/JSON boundary.
        if (data.exact) {
          const {numerator, power} = data.exact, a = BigInt(numerator);
          data.exact = {coefficients:[a, 0n, 0n, 0n], power, whole:a*a, root:0n, exponent:power, zeta:false};
        }
        rows.set(data.address, data);
        session.current = session.progress = null;
      }
      schedule();
    });
    worker = instance;
  }

  function schedule() {
    // Let the active read finish. Explicit requests go ahead of the rest of
    // the automatic batch. A cached address never needs another dispatch.
    const next = [...wanted, ...batch].find(x => !rows.has(x));
    session.busy = !session.paused && (session.current !== null || next !== undefined);
    try {
      if (session.busy && !worker) launch();
      if (ready && session.current === null && next !== undefined) {
        session.current = next;
        // Publish the previous row and the new active address before issuing
        // the only outstanding read to this interpreter.
        update(session);
        if (session.current === next) worker.postMessage({type:"read", address:next});
        return;
      }
    } catch (error) {
      stop();
      session.error = error.message;
    }
    update(session);
  }

  function query(words, automatic = false) {
    session.paused = false;
    session.error = "";
    if (automatic) batch = words;
    else wanted = words;
    schedule();
  }
  return session;
}
if (typeof module !== "undefined" && module.exports) module.exports = {oracleCircuit};
