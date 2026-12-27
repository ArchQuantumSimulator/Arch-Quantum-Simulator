// Use the same address reader as the browser. The legacy readout export
// remains available explicitly for existing circuit files.
"use strict";
const fs = require("node:fs");
const {spawn} = require("node:child_process");
const {join} = require("node:path");
const engine = require("./widv7.js");
const {oracleCircuit} = require("./amplitude-oracle.js");
const {parseArgs} = require("node:util");

function main() {
  const {values, positionals:[file,...words]} = parseArgs({
    options: {
      candidates:{type:"boolean"}, start:{type:"string", default:"0"},
      block:{type:"boolean"}, run:{type:"boolean"}, decode:{type:"string"},
      readout:{type:"boolean"}, raw:{type:"boolean"}, json:{type:"boolean"},
      help:{type:"boolean", short:"h"},
    },
    allowPositionals:true,
  });
  if (values.help || !file || Boolean(words.length) === Boolean(values.candidates)) {
    console.log("node Arch/oracle.cjs source.qasm ADDRESS...|--candidates [--start INPUT] [--raw] [--json]\n" +
      "Optional readout modes are --readout, --block or --decode readout.json");
    if (!values.help) process.exitCode = 1;
    return;
  }
  if ([values.run,values.readout,values.block,values.decode].filter(Boolean).length > 1) throw new Error("Choose one output mode.");
  const source = fs.readFileSync(file, "utf8");
  const start = engine.parseBasis(values.start);
  const targets = values.candidates ? engine.candidateAddresses(engine.compile_qasm(source,start).poly) : words.map(engine.parseBasis);
  if (!values.readout && !values.block && !values.decode) {
    const circuit = oracleCircuit(engine, source, start);
    const args = ["-B", join(__dirname,"prototype","reader.py"), "-", ...targets.map(String), "--start", String(circuit.start)];
    if (circuit.wrapper) args.push("--wrapper", JSON.stringify(circuit.wrapper));
    if (values.raw) args.push("--raw");
    if (values.json) args.push("--json");
    const child = spawn("python3", args, {stdio:["pipe", "inherit", "inherit"]});
    child.on("error", error => { console.error(error.message); process.exitCode = 1; });
    child.on("close", code => { process.exitCode = code ?? 1; });
    child.stdin.on("error", error => {
      if (error.code !== "EPIPE") { console.error(error.message); process.exitCode = 1; }
    });
    child.stdin.end(circuit.source);
    return;
  }
  if (values.raw || values.json) throw Error("--raw and --json require prototype evaluation.");
  const oracle = require("./readout.cjs")(engine, source, targets, start);
  if (!values.decode) {
    process.stdout.write(values.block ? oracle.blockQasm() : oracle.qasm());
    return;
  }
  const result = oracle.decode(JSON.parse(fs.readFileSync(values.decode, "utf8")));
  console.log("Index\tAddress\tMethod\tReal\tImaginary\tExact amplitude (ζ = exp(iπ/8))\tExact probability\tReadout equation");
  oracle.targets.forEach((x,j) => {
    const z = result.rows[j];
    console.log([j, x, result.kind, z?.real, z?.imag, z?.exactAmplitude, z?.exactProbability, oracle.expression(j)].join("\t"));
  });
}
try { main(); }
catch (error) { console.error(error.message); process.exitCode = 1; }
