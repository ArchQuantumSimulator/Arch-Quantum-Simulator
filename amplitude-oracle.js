// A session owns one gate reader for the current source and input. The
// simulator, inspector and Oracle all see the same completed scalar rows.
function createAmplitudeOracle(engine, source, start, update, receive, options) {
  const rows = new Map(), inflight = new Set();
  let circuit, worker, compiled = false, initialized = false, probe = [], wanted = [];
  const session = {rows, build, query, inspect, exportPhase, stop, error:"", busy:false, paused:false,
    building:false, current:null, summary:null, progress:null,
    get circuit() {
      if (!circuit) {
        const [n] = engine._parse(source);
        if (start < 0n || start >= 1n << BigInt(n)) throw Error("Expected an unsigned " + n + "-bit input");
        circuit = {n, start};
      }
      return circuit;
    }};

  function build() {
    worker = localSimulator(onSimulation);
    session.building = true;
    worker.send({type:"build", source, basis:String(start), options});
    initialized = true;
  }

  function onSimulation(data) {
    if (data.type === "progress") {
      const sameAddress = session.progress?.address === data.address;
      session.progress = data;
      update(session,sameAddress || !session.busy);
      return;
    }
    if (data.summary) session.summary = data.summary;
    if (data.type === "compiled") {
      compiled = true;
      circuit = {n:data.stats.n, start};
    } else if (data.type === "row" || data.type === "address") {
      session.progress = null;
      const x = String(data.address);
      inflight.delete(x);
      rows.set(x, {address:x, short:data.short[0], full:data.full[0], exact:data.exact[0], summary:data.summary});
      if (data.type === "address") return schedule();
    } else if (data.type === "results") {
      session.building = false;
    } else if (data.type === "error") {
      const building = session.building;
      session.error = data.message;
      stop();
      if (building) receive(data);
      if (circuit) update(session);
      return;
    }
    receive(data);
    if (session.busy && (data.type === "results" || data.type === "row")) schedule();
  }

  function stop() {
    worker?.stop();
    worker = null;
    initialized = false;
    inflight.clear();
    session.building = session.busy = false;
    session.paused = true;
    session.current = null;
    session.progress = null;
    probe = wanted = [];
  }

  function schedule() {
    const pending = [...new Set([...probe, ...wanted])].filter(x => !rows.has(x));
    session.current = pending[0] ?? null;
    session.busy = pending.length > 0;
    const addresses = pending.filter(x => !inflight.has(x));
    if (!session.building && addresses.length) {
      try {
        const init = initialized ? {} : {source, basis:String(start), options};
        worker ??= localSimulator(onSimulation);
        for (const x of addresses) inflight.add(x);
        worker.send({type:"addresses", addresses, describe:compiled, ...init});
        initialized = true;
      } catch (error) {
        return onSimulation({type:"error", message:error.message});
      }
    }
    update(session);
  }

  function inspect(address) {
    probe = [address];
    session.paused = false;
    session.error = "";
    schedule();
  }

  function exportPhase(address) {
    try {
      worker ??= localSimulator(onSimulation);
      worker.send({type:"phaseEquation", address, source, basis:String(start), options});
    } catch (error) {
      receive({type:"phaseEquation", error:error.message});
    }
  }

  function query(words) {
    session.paused = false;
    session.error = "";
    wanted = words;
    schedule();
  }
  return session;
}
