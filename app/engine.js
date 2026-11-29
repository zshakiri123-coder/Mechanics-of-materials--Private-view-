// HydroHub calculation worker: runs the real Python engines (hydrohub package) inside Pyodide.
// Archives are published with a ".wasm" suffix because the viewer serves only web media types;
// the fetch shim below adds the suffix, so Pyodide's own loader (and its sha256 checks) is unchanged.
const _fetch = self.fetch.bind(self);
self.fetch = (u, o) => {
  const s = typeof u === "string" ? u : (u && u.href) || "";
  if (/\.(whl|zip|tar)$/.test(s)) return _fetch(s + ".wasm", o);
  return _fetch(u, o);
};
importScripts("py/pyodide.js");

let py = null, booting = null;
const say = (stage, pct) => postMessage({ progress: { stage, pct } });

async function boot() {
  say("python", 10);
  py = await loadPyodide({ indexURL: new URL("py/", self.location.href).href });
  say("numpy · scipy · sympy", 45);
  await py.loadPackage(["numpy", "scipy", "sympy"], { messageCallback: () => {} });
  say("hydrohub", 85);
  const buf = await (await fetch("hydrohub.zip")).arrayBuffer();
  py.unpackArchive(buf, "zip", { extractDir: "/home/pyodide" });
  py.runPython("import sys; sys.path.insert(0, '/home/pyodide'); import hydrohub.webapi as W");
  say("ready", 100);
}

onmessage = async (e) => {
  const { id, kind, payload } = e.data;
  try {
    if (!booting) booting = boot();
    await booting;
    let out = "{}";
    if (kind === "templates") out = py.runPython("W.templates()");
    else if (kind !== "boot") {
      py.globals.set("_k", kind);
      py.globals.set("_p", JSON.stringify(payload || {}));
      out = py.runPython("W.call(_k, _p)");
    }
    postMessage({ id, ok: true, data: JSON.parse(out) });
  } catch (err) {
    postMessage({ id, ok: false, error: String(err).slice(-900) });
  }
};
