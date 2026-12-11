// Run the script of an interactive page in Node.js with a minimal stand-in for the browser
// (plotly.js is replaced by a recorder), apply a list of view settings, and print what each
// view would draw as JSON. Called by scripts/check_html.py, which compares the output with
// the statistics; not needed to use the pages.
//
//     node scripts/check_html.js PAGE.html '[{"cov": true, "pi": true}, ...]'
"use strict";
const fs = require("fs");
const vm = require("vm");

const [page, viewsJSON] = process.argv.slice(2);
const html = fs.readFileSync(page, "utf8");
const scripts = [...html.matchAll(/<script([^>]*)>([\s\S]*?)<\/script>/g)];
const data = scripts.find(m => m[1].includes('id="data"'))[2];
const app = scripts[scripts.length - 1][2];

function element(id) {
  return {
    id, innerHTML: "", textContent: id === "data" ? data : "", value: "", checked: false, style: {}, dataset: {},
    addEventListener() {}, on() {}, set onchange(f) {}, set onclick(f) {},
    getContext() { return null; }, click() {},
  };
}
const elements = {};
const drawn = [];
const sandbox = {
  console, URLSearchParams, Math, JSON, Object, Array, String, Number, Set,
  document: {
    getElementById: id => (elements[id] = elements[id] || element(id)),
    querySelectorAll: () => [], createElement: () => element("tmp"),
  },
  location: { hash: "" }, history: { replaceState() {} },
  Plotly: { react: (div, traces, layout) => drawn.push({ traces, layout }), restyle() {} },
};
sandbox.window = sandbox;
vm.createContext(sandbox);
vm.runInContext(app, sandbox);

const api = sandbox.NS001;
const out = [];
for (const view of JSON.parse(viewsJSON)) {
  api.set(view);
  const last = drawn[drawn.length - 1];
  out.push({
    view,
    // every plotted point as [x, y], per trace with hover text (the data traces)
    traces: last.traces.filter(t => t.hovertemplate).map(t => ({ xaxis: t.xaxis || "x", x: t.x, y: t.y,
      hover: (t.text || t.hovertext || []).slice(0, 1) })),
    highlight: last.traces.filter(t => !t.hovertemplate && t.hoverinfo === "skip").map(t => t.text || []),
    annotations: (last.layout.annotations || []).map(a => a.text),
    counts: api.panelCounts ? api.panelCounts() : null,
  });
}
console.log(JSON.stringify(out));
