// Web parity: run the shipped browser package (docs/py/) under Pyodide
// (Node) over the same corpus as tools/web_parity_expected.py and compare
// the header-check results exactly against CPython. This is also the
// Astropy version-gap check: CPython runs the suite's Astropy (8.0.3),
// Pyodide 0.27.7 carries Astropy 7.0.0.
// Usage: PYODIDE_DIR=/path/to/node_modules/pyodide node tools/web_parity.mjs /tmp/fitspeek-expected.json
import { readFileSync } from "node:fs";
import { pathToFileURL } from "node:url";

const dir = process.env.PYODIDE_DIR;
if (!dir) { console.error("set PYODIDE_DIR to the pyodide npm package dir"); process.exit(2); }
const { loadPyodide } = await import(pathToFileURL(dir + "/pyodide.mjs").href);
const pyodide = await loadPyodide({ indexURL: dir + "/" });
await pyodide.loadPackage("astropy");

pyodide.FS.mkdir("/pkg"); pyodide.FS.mkdir("/pkg/fitspeek");
for (const f of ["__init__.py", "headercheck.py", "report.py"]) {
  pyodide.FS.writeFile("/pkg/fitspeek/" + f, readFileSync("docs/py/fitspeek/" + f, "utf8"));
}
pyodide.runPython("import sys; sys.path.insert(0, '/pkg')");

const expected = JSON.parse(readFileSync(process.argv[2], "utf8"));
let fail = 0;
for (const item of expected) {
  const bytes = new Uint8Array(readFileSync(item.file));
  const base = item.file.split("/").pop();
  pyodide.globals.set("inp", bytes); pyodide.globals.set("fname", base);
  const got = JSON.parse(pyodide.runPython([
    "import json",
    "from fitspeek.headercheck import check_header_bytes",
    "_r = check_header_bytes(bytes(inp.to_py()), fname)",
    "json.dumps(_r)",
  ].join("\n")));
  got.file = item.file;
  if (JSON.stringify(got) !== JSON.stringify(item)) {
    fail++; console.log("MISMATCH " + item.file);
    console.log("  cpython:", JSON.stringify(item));
    console.log("  pyodide:", JSON.stringify(got));
  }
}
console.log(`web parity: ${expected.length - fail}/${expected.length} files match`);
process.exit(fail ? 1 : 0);
