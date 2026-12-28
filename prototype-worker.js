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
  // The Python planner describes a shared axis by one bit in each input.
  // Work directly on interleaved complex doubles in Pyodide's linear memory.
  function offsets(bits) {
    const out = new Uint32Array(1 << bits.length);
    let size = 1;
    for (const bit of bits) {
      for (let j = 0; j < size; ++j) out[size+j] = out[j] | (bit << 1);
      size *= 2;
    }
    return out;
  }
  function contract(left, right, dest, spec) {
    const [shared, pa, pb] = JSON.parse(spec);
    const ka = offsets(pa.slice(0, shared)), kb = offsets(pb.slice(0, shared));
    const rows = offsets(pa.slice(shared)), cols = offsets(pb.slice(shared));
    const buffers = [];
    try {
      for (const arg of [left, right, dest]) buffers.push(arg.getBuffer("f64"));
      const [a, b, out] = buffers.map(buffer => buffer.data);
      let pos = 0;
      for (let j = 0; j < cols.length; ++j) {
        const y = cols[j];
        for (let i = 0; i < rows.length; ++i) {
          const x = rows[i];
          let re = 0, im = 0;
          for (let k = 0; k < ka.length; ++k) {
            const u = x | ka[k], v = y | kb[k];
            re += a[u]*b[v] - a[u+1]*b[v+1];
            im += a[u]*b[v+1] + a[u+1]*b[v];
          }
          out[pos++] = re;
          out[pos++] = im;
        }
      }
    } finally {
      for (const view of buffers) view.release();
    }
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
    for (const name of ["widv7.py", "reader.py", "pin_plan.py", "path_plan.py", "bond_plan.py"]) py.FS.writeFile(name, files[name]);
    for (const name of Object.keys(files)) delete files[name];
    py.globals.set("arch_qasm", source);
    py.globals.set("arch_basis", start);
    py.globals.set("arch_wrapper", JSON.stringify(wrapper ?? null));
    const digest = py.runPython("import reader, json\nreader.SNAPSHOT");
    self.postMessage({type:"verified", digest});
    py.globals.set("arch_contract", contract);
    py.globals.set("arch_progress", (done, total, part, cuts, stage) =>
      self.postMessage({type:"progress", done, total, part, cuts, stage}));
    const n = py.runPython("arch_reader = reader.Reader(arch_qasm, arch_basis, json.loads(arch_wrapper), progress=arch_progress, bond_kernel=arch_contract)\narch_reader.n");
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
  const code = "(" + archPythonWorker.toString() + ")()";
  const url = URL.createObjectURL(new Blob([code], {type:"text/javascript"}));
  let worker;
  try { worker = new Worker(url, {name:"Arch · WidV7 prototype · Python"}); }
  finally { URL.revokeObjectURL(url); }
  worker.onmessage = event => receive(event.data);
  worker.onerror = event => receive({type:"error", message:event.message || "Python worker failed to start."});
  worker.postMessage({type:"init", source, wrapper, start:String(start), bundle:{...archPythonRuntime(), ...archPythonFiles()}});
  return worker;
}
