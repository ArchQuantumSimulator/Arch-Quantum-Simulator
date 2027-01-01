// The CLI and the offline worker prepare the same reader directly from QASM.
"use strict";
const fs = require("node:fs");
const engine = require("./widv7.js");
const {parseArgs} = require("node:util");

function query(reader, targets, json) {
  const {method, estimated, active, required, maxBits, rank, independent, weighted, rotations, omitted, errorBound, phase} = reader.summary;
  const path = {kind:estimated ? "estimate" : "direct", method, active, required, maxBits, rank, independent,
    weighted, rotations, omitted, errorBound, phase};
  const label = method === "basis" ? "Deterministic basis state" :
    phase?.backend === "pair-exact" && phase.correctionDirections ? "Bosonic Pair (corrected projection)" :
    phase?.backend === "pair-exact" ? "Bosonic Pair (exact blocks)" :
    phase?.backend === "pair-symbolic" ? "Bosonic Pair (symbolic estimate)" :
    phase?.backend === "matchgate-routing" ? (estimated ? "Matchgate routing estimate" : "Matchgate routing (exact)") :
    estimated && phase?.mode === "pfaffian" ? "Spinor projection estimate" :
    estimated ? `Estimate (${omitted} of ${rotations} residual rotations omitted)` :
    method === "signal" ? (phase ? (phase.mode === "pfaffian" ? "Spinor Pfaffian" : phase.mode === "polynomial" ? "Polynomial" : "Full sum") : "Direct") :
    method === "grover" ? "Verified Grover" : "Verified amplification";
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
      equation:{type:"boolean"}, "max-bits":{type:"string"}, "cutwidth-bits":{type:"string"}, "require-full":{type:"boolean"},
      "bit-agnostic":{type:"boolean"}, pfaffian:{type:"boolean"}, auto:{type:"boolean"}, "candidate-mode":{type:"string"}, plan:{type:"boolean"}, history:{type:"string"},
      "matchgate-routing":{type:"boolean"}, help:{type:"boolean", short:"h"},
    },
    allowPositionals:true,
  });
  if (values.help || !file || (!values.plan && Boolean(words.length) === Boolean(values.candidates))) {
    console.log("node oracle.cjs source.qasm ADDRESS...|--candidates [--start INPUT] [--json]\n" +
      "  --equation       Export every phase and mask for one address (also supports --json)\n" +
      "  --plan           Inspect the phase calculation without summing the branches\n" +
      "  --history MASK   Inspect one full branch sign at one address (bit 0 selects row 1)\n" +
      "  Default          Spinor Pfaffian with normalized projection when needed\n" +
      "  --pfaffian       Force ring-routed Spinor Pfaffian contraction explicitly\n" +
      "  --matchgate-routing  Polynomial Spinor evaluation with labeled phase estimates when needed\n" +
      "  --cutwidth-bits  Active cutwidth bit budget for Spinor Pfaffian (any nonnegative integer, default: 26)\n" +
      "  --auto           Polynomial Pauli conjugation (can return labeled estimates)\n" +
      "  --bit-agnostic   Phase (full sum) retains every rotation and can take exponential time\n" +
      "  --candidate-mode prefix|marginal|analytic polynomial top-16 readout (default: prefix)\n" +
      "  --max-bits N     Request the direct coefficient tables explicitly (any nonnegative integer)\n" +
      "  --max-bits pair  Bosonic Pair symbolic coefficients (approximate signs produce estimates)\n" +
      "  --require-full   For Bosonic Pair, change only the candidate search. Otherwise disallow estimates\n" +
      "Optional readout modes are --readout, --block or --decode readout.json");
    if (!values.help) process.exitCode = 1;
    return;
  }
  if ([values.equation,values.run,values.readout,values.block,values.decode,values.plan,
      values.history !== undefined].filter(Boolean).length > 1) throw new Error("Choose one output mode.");
  const source = fs.readFileSync(file, "utf8");
  const start = engine.parseBasis(values.start);
  const readout = values.readout || values.block || values.decode;
  if (readout && (values.raw || values.json)) throw Error("--raw and --json require amplitude evaluation.");
  if (values.raw) console.error("The Oracle now uses source gates directly. For historical pin estimates use prototype/reader.py --raw.");
  const bitAgnostic = !!values["bit-agnostic"];
  const matchgateRouting = !!values["matchgate-routing"];
  const explicitAuto = !!values.auto;
  const hasMaxBits = values["max-bits"] !== undefined;
  const isEquationMode = Boolean(values.equation || values.plan || values.history !== undefined);
  if ([bitAgnostic, explicitAuto, !!values.pfaffian, hasMaxBits && !values.pfaffian].filter(Boolean).length > 1) {
    throw Error("Choose at most one of --pfaffian, --auto, --bit-agnostic or --max-bits.");
  }
  if (matchgateRouting && (bitAgnostic || explicitAuto || hasMaxBits)) {
    throw Error("--matchgate-routing is a Spinor option. Use it alone or with --pfaffian.");
  }
  const pfaffian = !!values.pfaffian || matchgateRouting;
  const maxBits = pfaffian ? "pfaffian" : explicitAuto ? "auto" : values["max-bits"] === "pair" ? "pair" :
    hasMaxBits ? Number(values["max-bits"]) : isEquationMode ? "auto" : "pfaffian";
  const cutwidthBits = values["cutwidth-bits"] !== undefined ? Number(values["cutwidth-bits"]) :
    (values.pfaffian && hasMaxBits ? Number(values["max-bits"]) : 26);
  const candidateMode = values["candidate-mode"];
  const options = {start, maxBits, cutwidthBits, bitAgnostic, matchgateRouting, requireFull:!!values["require-full"],
    ...(candidateMode !== undefined ? {candidateMode} : {})};
  if (values.plan) {
    if (words.length > 1 || values.candidates) throw Error("--plan takes at most one address.");
    const x = words.length ? engine.parseBasis(words[0]) : 0n;
    const {n, summary} = matchgateRouting ? engine.oracleReader(source, options) : engine.oracleEquation(source, x, options);
    console.log(JSON.stringify({n, ...summary}, null, values.json ? 0 : 2));
    return;
  }
  if (values.history !== undefined) {
    if (words.length !== 1) throw Error("--history needs one address.");
    const eq = engine.oracleEquation(source, engine.parseBasis(words[0]), options);
    const s = engine.parseBasis(values.history);
    const {allowed,q,phase} = engine.oraclePhasePolynomial(eq).at(s);
    console.log(JSON.stringify({address:eq.address, history:String(s), allowed, q, phase,
      turns:allowed ? (eq.turns + 4*phase) & 15 : null, offset:eq.offset}));
    return;
  }
  if (values.equation) {
    if (words.length !== 1) throw new Error("--equation needs one address.");
    const eq = engine.oracleEquation(source, engine.parseBasis(words[0]), options);
    console.log(values.json ? JSON.stringify(eq) : engine.formatOracleEquation(eq));
    return;
  }
  const reader = (!readout || values.candidates) &&
    engine.oracleReader(source, options);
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
