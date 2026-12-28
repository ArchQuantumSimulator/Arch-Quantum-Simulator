// The CLI and the offline worker prepare the same reader directly from QASM.
"use strict";
const fs = require("node:fs");
const engine = require("./widv7.js");
const {parseArgs} = require("node:util");

function query(reader, targets, json) {
  const {method, estimated, active, required, maxBits, rank, independent, weighted, rotations, omitted, errorBound} = reader.summary;
  const path = {kind:estimated ? "estimate" : "direct", method, active, required, maxBits, rank, independent,
    weighted, rotations, omitted, errorBound};
  const label = estimated ? `Estimate (${omitted} of ${rotations} residual rotations omitted)` :
    method === "signal" ? "Direct" : method === "grover" ? "Verified Grover" : "Verified amplification";
  if (!json) {
    const headings = estimated ? "Estimated amplitude\tEstimated probability" : "Amplitude\tProbability";
    console.log("Address\tBasis state\t" + headings + "\tPin events\tForced signs\tCorrected signs\tMethod");
  }
  for (const x of targets) {
    const z = reader(x);
    const entries = [[engine.probability(z), x, z]];
    const full = engine._amplitude_rows(reader.n, entries, 17).next().value;
    if (!json) {
      console.log([...full, 0, 0, 0, label].join("\t"));
      continue;
    }
    const row = {
      parts:[z.real, z.imag].map(v => engine.formatNumber(v, 17)),
      short:engine._amplitude_rows(reader.n, entries, 10).next().value, full,
      pins:0, forced:0, conflicts:0, changes:[], estimated:Boolean(estimated), path,
    };
    if (z.exact) {
      const {coefficients, power, zeta} = z.exact;
      row.exact = coefficients.slice(1).some(Boolean) ?
        {coefficients:coefficients.map(String), power} : {numerator:String(coefficients[0]), power};
      if (zeta) row.exact.zeta = true;
    }
    console.log(JSON.stringify(row));
  }
}

async function main() {
  const {values, positionals:[file,...words]} = parseArgs({
    options: {
      candidates:{type:"boolean"}, start:{type:"string", default:"0"},
      block:{type:"boolean"}, run:{type:"boolean"}, decode:{type:"string"},
      readout:{type:"boolean"}, raw:{type:"boolean"}, json:{type:"boolean"},
      equation:{type:"boolean"}, "max-bits":{type:"string"}, "require-full":{type:"boolean"},
      help:{type:"boolean", short:"h"},
    },
    allowPositionals:true,
  });
  if (values.help || !file || Boolean(words.length) === Boolean(values.candidates)) {
    console.log("node oracle.cjs source.qasm ADDRESS...|--candidates [--start INPUT] [--json]\n" +
      "  --equation       Export every phase and mask for one address (also supports --json)\n" +
      "  --max-bits N     Limit each signal table to 2^N complex numbers (default 20)\n" +
      "  --require-full   Stop if any residual rotations would be omitted\n" +
      "Optional readout modes are --readout, --block or --decode readout.json");
    if (!values.help) process.exitCode = 1;
    return;
  }
  if ([values.equation,values.run,values.readout,values.block,values.decode].filter(Boolean).length > 1) throw new Error("Choose one output mode.");
  const source = fs.readFileSync(file, "utf8");
  const start = engine.parseBasis(values.start);
  const readout = values.readout || values.block || values.decode;
  if (readout && (values.raw || values.json)) throw Error("--raw and --json require amplitude evaluation.");
  if (values.raw) console.error("The Oracle now uses source gates directly. For historical pin estimates use prototype/reader.py --raw.");
  const maxBits = values["max-bits"] === undefined ? undefined : Number(values["max-bits"]);
  if (values.equation) {
    if (words.length !== 1) throw new Error("--equation needs one address.");
    const eq = engine.oracleEquation(source, engine.parseBasis(words[0]), {start, maxBits});
    console.log(values.json ? JSON.stringify(eq) : engine.formatOracleEquation(eq));
    return;
  }
  const reader = (!readout || values.candidates) &&
    engine.oracleReader(source, {start, maxBits, requireFull:values["require-full"]});
  const targets = values.candidates ? reader.candidates() : words.map(engine.parseBasis);
  if (!readout) return query(reader, targets, values.json);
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
main().catch(error => { console.error(error.message); process.exitCode = 1; });
