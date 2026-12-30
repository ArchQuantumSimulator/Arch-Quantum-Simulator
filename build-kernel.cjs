// Optional developer step. The checked-in wrapper lets both browser
// editions load the same kernel offline, including from file://.
"use strict";
const fs = require("node:fs");
const {execFileSync} = require("node:child_process");
const code = execFileSync("clang++", [
  "--target=wasm32", "-std=c++17", "-O3", "-msimd128", "-fno-exceptions", "-fno-rtti",
  "-ffp-contract=off", "-nostdlib", "-Wl,--no-entry", "-Wl,--export-memory",
  "-Wl,--export=complex_stage", "-Wl,--export=integer_stage",
  "-Wl,--export=wy_get_row", "-Wl,--export=wy_set_row",
  "-Wl,--export=wy_sparse_skew", "-Wl,--export=wy_flush_panel",
  "-Wl,--export=spinor_pfaffian", "-Wl,--export=joint_phase_eval", "-Wl,--strip-all",
  "kernel.cpp", "-o", "-",
], {cwd: __dirname});
if (!WebAssembly.validate(code)) throw new Error("Invalid Arch WebAssembly kernel");
fs.writeFileSync(__dirname + "/kernel.js", [
  "// Generated from kernel.cpp by node build-kernel.cjs.",
  "function archKernel() {",
  '  const bytes = Uint8Array.from(atob("' + code.toString("base64") + '"), s => s.charCodeAt(0));',
  "  return new WebAssembly.Instance(new WebAssembly.Module(bytes)).exports;",
  "}",
  'if (typeof module !== "undefined" && module.exports) module.exports = archKernel;',
  ""
].join("\n"));
console.log("Built Arch/kernel.js (" + code.length + " bytes of WebAssembly)");
