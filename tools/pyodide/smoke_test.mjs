// Smoke test for the Pyodide wheel, run under Node.
//
//   node tools/pyodide/smoke_test.mjs <wheel> [reference.json]
//
// Runs tools/pyodide/reference.py (the calls the Labelizer makes) in Pyodide.
// With reference.json (the same script's output from a native build) the
// accessible volumes must agree exactly and the Monte Carlo distance and
// efficiency within their sampling noise.
//
// Needs the npm `pyodide` package at the version the wheel was built for,
// resolved from PYODIDE_NODE_DIR (default ~/opt/pyodide-node, a directory
// with `npm install pyodide@0.28.0` done in it). numpy comes from the CDN.
import { createRequire } from "node:module";
import { readFileSync } from "node:fs";
import { homedir } from "node:os";
import path from "node:path";
import { fileURLToPath } from "node:url";

const [wheel, refFile] = process.argv.slice(2);
if (!wheel) {
  console.error("usage: node smoke_test.mjs <wheel> [reference.json]");
  process.exit(2);
}
const here = path.dirname(fileURLToPath(import.meta.url));
const nodeDir = process.env.PYODIDE_NODE_DIR || path.join(homedir(), "opt", "pyodide-node");
const require = createRequire(path.join(nodeDir, "package.json"));
const { loadPyodide } = require("pyodide");

const pyodide = await loadPyodide();
await pyodide.loadPackage("numpy");
await pyodide.loadPackage(path.resolve(wheel));
pyodide.FS.writeFile("/reference.py", readFileSync(path.join(here, "reference.py"), "utf8"));
const got = JSON.parse(await pyodide.runPythonAsync(`
import sys, json; sys.path.insert(0, "/")
import reference; json.dumps(reference.run())`));
console.log(`pyodide ${pyodide.version}:`, JSON.stringify(got));
if (!refFile) process.exit(0);

const ref = JSON.parse(readFileSync(refFile, "utf8"));
let ok = true;
const check = (name, pass, detail) => {
  console.log(`${pass ? "[ok]  " : "[FAIL]"} ${name}: ${detail}`);
  ok &&= pass;
};
for (const k of ["av1_points", "av3_points"]) check(k, got[k] === ref[k], `${got[k]} vs ${ref[k]}`);
for (const k of ["av1_sum_w", "av3_sum_w"])
  check(k, Math.abs(got[k] - ref[k]) <= 1e-6 * Math.abs(ref[k]), `${got[k]} vs ${ref[k]}`);
const dxyz = Math.max(...got.av1_mean_xyz.map((v, i) => Math.abs(v - ref.av1_mean_xyz[i])));
check("av1_mean_xyz", dxyz < 1e-4, `max diff ${dxyz.toExponential(2)} A`);
check("mean_distance", Math.abs(got.mean_distance - ref.mean_distance) < 0.2,
      `${got.mean_distance.toFixed(3)} vs ${ref.mean_distance.toFixed(3)} A`);
check("mean_efficiency", Math.abs(got.mean_efficiency - ref.mean_efficiency) < 0.005,
      `${got.mean_efficiency.toFixed(4)} vs ${ref.mean_efficiency.toFixed(4)}`);
process.exit(ok ? 0 : 1);
