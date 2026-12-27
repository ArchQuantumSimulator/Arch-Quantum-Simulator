// A dedicated worker hosts the Python snapshot, including when opened via file://.
function archPythonWorker() {
  "use strict";
  async function unpack(encoded) {
    const raw = atob(encoded);
    const bytes = new Uint8Array(raw.length);
    for (let i = 0; i < raw.length; ++i) bytes[i] = raw.charCodeAt(i);
    const stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream("gzip"));
    return new Uint8Array(await new Response(stream).arrayBuffer());
  }
  async function moduleFrom(bytes) {
    const url = URL.createObjectURL(new Blob([bytes], {type:"text/javascript"}));
    try { return await import(url); }
    finally { URL.revokeObjectURL(url); }
  }
  async function setup(bundle, source, start, wrapper) {
    const files = {};
    await Promise.all(Object.keys(bundle).map(async name => {
      files[name] = await unpack(bundle[name]);
    }));
    // The Pyodide loader requests the two binary files by URL. Answer only
    // those requests from this worker's embedded bytes. Never use the network.
    const indexURL = "https://offline.invalid/";
    self.fetch = async url => {
      if (String(url) === indexURL + "pyodide.asm.wasm")
        return new Response(files["pyodide.asm.wasm"], {headers:{"Content-Type":"application/wasm"}});
      if (String(url) === indexURL + "python_stdlib.zip") return new Response(files["python_stdlib.zip"]);
      throw Error("Offline runtime requested an unknown file " + url);
    };
    const [{loadPyodide}, {default:createPyodideModule}] = await Promise.all(
      ["pyodide.mjs", "pyodide.asm.mjs"].map(name => moduleFrom(files[name])));
    const py = await loadPyodide({indexURL, packageBaseUrl:indexURL, createPyodideModule,
      lockFileContents:new TextDecoder().decode(files["pyodide-lock.json"])});
    for (const name of ["widv7.py", "reader.py", "pin_plan.py"]) py.FS.writeFile(name, files[name]);
    for (const name of Object.keys(files)) delete files[name];
    py.globals.set("arch_qasm", source);
    py.globals.set("arch_basis", start);
    py.globals.set("arch_wrapper", JSON.stringify(wrapper ?? null));
    const digest = py.runPython("import reader, json\nreader.SNAPSHOT");
    self.postMessage({type:"verified", digest});
    py.globals.set("arch_progress", (done, total, pins, step, steps, phase) =>
      self.postMessage({type:"progress", done, total, pins, step, steps, phase}));
    // Run the same equation engine as the simulator in this worker. A cut
    // refers to Python's masks, which may differ from the displayed circuit.
    const engine = createWidV7();
    let poly, pivot, solve;
    py.globals.set("arch_solve", (payload, address, index, preferred, forced) => {
      if (payload) {
        const [n, hidden, power, factors] = JSON.parse(payload);
        poly = new engine.OutputPolynomial(n, hidden, power,
          factors.map(f => f.map(([c, m]) => [c, BigInt(m)])));
        solve = null;
      }
      if (!solve || pivot !== index) {
        solve = engine.pinSolver(poly, index);
        pivot = index;
      }
      const result = solve(BigInt(address), preferred, forced);
      return result ? JSON.stringify([result.real, result.imag].map(z => engine.formatNumber(z, 17))) : "";
    });
    const n = py.runPython("arch_reader = reader.Reader(arch_qasm, arch_basis, json.loads(arch_wrapper), progress=arch_progress, solver=reader.BrowserSolver(arch_solve))\narch_reader.n");
    self.postMessage({type:"ready", n});
    return py;
  }
  let instance;
  self.onmessage = async ({data}) => {
    try {
      if (data.type === "init") {
        instance = await setup(data.bundle, data.source, data.start, data.wrapper);
      } else if (data.type === "read") {
        instance.globals.set("arch_address", data.address);
        const value = instance.runPython("json.dumps(arch_reader.read(arch_address))");
        self.postMessage({type:"result", address:data.address, ...JSON.parse(value)});
      }
    } catch (error) {
      self.postMessage({type:"error", message:error.message || String(error)});
    }
  };
}

function localAmplitudeOracle({source, start, wrapper}, receive) {
  const code = createWidV7.toString() + "\n(" + archPythonWorker.toString() + ")()";
  const url = URL.createObjectURL(new Blob([code], {type:"text/javascript"}));
  let worker;
  try { worker = new Worker(url, {name:"Arch · WidV7 prototype · Python"}); }
  finally { URL.revokeObjectURL(url); }
  worker.onmessage = event => receive(event.data);
  worker.onerror = event => receive({type:"error", message:event.message || "Python worker failed to start."});
  worker.postMessage({type:"init", source, wrapper, start:String(start), bundle:{...archPythonRuntime(), ...archPythonFiles()}});
  return worker;
}
