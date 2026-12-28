// Package the unmodified Python files and the offline Pyodide distribution.
// To replace the runtime, supply an extracted pyodide@314.0.8 npm directory.
"use strict";
const fs = require("node:fs");
const path = require("node:path");
const zlib = require("node:zlib");
const crypto = require("node:crypto");
const here = name => path.join(__dirname, name);
const pack = bytes => zlib.gzipSync(bytes, {level:9}).toString("base64");

if (process.argv[2]) {
  const pkg = name => fs.readFileSync(path.join(process.argv[2],name));
  const manifest = JSON.parse(pkg("package.json"));
  if (manifest.name !== "pyodide" || manifest.version !== "314.0.8") throw Error("Expected pyodide@314.0.8");
  const runtime = {};
  for (const name of ["pyodide.mjs", "pyodide.asm.mjs", "pyodide.asm.wasm", "python_stdlib.zip", "pyodide-lock.json"]) {
    runtime[name] = pack(pkg(name));
  }
  fs.writeFileSync(here("prototype/runtime.js"),
    "// Pyodide 314.0.8, MPL-2.0. See prototype/NOTICE.md and prototype/MPL-2.0.txt.\n" +
    "function archPythonRuntime() { return " + JSON.stringify(runtime) + "; }\n");
}

const files = {};
for (const name of ["widv7.py", "reader.py", "pin_plan.py", "path_plan.py", "bond_plan.py"]) {
  const source = fs.readFileSync(here("prototype/" + name));
  const digest = crypto.createHash("sha256").update(source).digest("hex");
  if (name === "widv7.py" && digest !== "a2d4cabe6925ace8c514116a58aa722e151f8573bc1c7f76cc0f85b7e2ac6521")
    throw Error("WidV7 prototype snapshot mismatch");
  files[name] = pack(source);
}
fs.writeFileSync(here("prototype/source.js"),
  "// Generated from the Python oracle sources by build-prototype.cjs\n" +
  "function archPythonFiles() { return " + JSON.stringify(files) + "; }\n");
