/**
 * DIVE - interface smoke test.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * Boots the built bundle in jsdom against a running backend and drives
 * every view the way a user would: load two runs, walk each analysis
 * section, then switch to the differential comparisons. It exists to catch
 * the failure that unit tests cannot see - a view that throws and leaves
 * the user with a blank page.
 *
 * Requires the backend to be running. WebGL and canvas are unavailable
 * under jsdom, so charts that need them report a drawing failure here;
 * that is expected, and the point is that the surrounding view survives it.
 */
import { JSDOM } from "jsdom";
import fs from "node:fs";

const BUNDLE = process.argv[2] || new URL("../dist-smoke/app.js", import.meta.url).pathname;
const BASE = process.argv[3] || process.env.DIVE_URL || "http://127.0.0.1:8000";
const RUN_A = process.argv[4] || process.env.DIVE_SMOKE_RUN;

if (!RUN_A) {
  console.error(
    "Usage: npm run smoke -- <bundle> <backend-url> <path/to/a/result/folder>\n" +
    "   or: DIVE_SMOKE_RUN=/path/to/run npm run smoke\n\n" +
    "The backend must already be running.",
  );
  process.exit(2);
}

const dom = new JSDOM(
  `<!doctype html><html><head></head><body><div id="root"></div></body></html>`,
  { url: BASE, runScripts: "outside-only", pretendToBeVisual: true },
);
const { window } = dom;
globalThis.window = window;
globalThis.document = window.document;
globalThis.navigator = window.navigator;

window.matchMedia = () => ({ matches: false, addListener() {}, removeListener() {}, addEventListener() {}, removeEventListener() {} });
window.URL.createObjectURL = () => "blob:stub";
// Minimal 2D context: Plotly measures text through canvas, and returning
// null makes it throw in ways a real browser never would.
window.HTMLCanvasElement.prototype.getContext = () => ({
  fillRect() {}, clearRect() {}, getImageData: () => ({ data: [] }),
  putImageData() {}, createImageData: () => [], setTransform() {}, drawImage() {},
  save() {}, restore() {}, beginPath() {}, moveTo() {}, lineTo() {}, closePath() {},
  stroke() {}, fill() {}, translate() {}, scale() {}, rotate() {}, arc() {},
  measureText: () => ({ width: 8 }), transform() {}, rect() {}, clip() {},
  fillText() {}, strokeText() {}, createLinearGradient: () => ({ addColorStop() {} }),
  set fillStyle(_v) {}, get fillStyle() { return "#000"; },
  set strokeStyle(_v) {}, get strokeStyle() { return "#000"; },
  set font(_v) {}, get font() { return "10px sans-serif"; },
  set lineWidth(_v) {}, get lineWidth() { return 1; },
});
// Heatmaps paint through a canvas image; jsdom cannot encode one.
window.HTMLCanvasElement.prototype.toDataURL = () => "data:image/png;base64,";
window.requestAnimationFrame = (cb) => setTimeout(() => cb(Date.now()), 0);
window.cancelAnimationFrame = (id) => clearTimeout(id);
window.fetch = (input, init) =>
  fetch(new URL(typeof input === "string" ? input : input.url, BASE), init);

const errors = [];
window.onerror = (m) => errors.push(String(m));
window.addEventListener("unhandledrejection", (e) => errors.push("unhandled: " + e.reason));
const realError = console.error;
console.error = (...args) => {
  const text = args.map(String).join(" ");
  if (!/not wrapped in act|useLayoutEffect does nothing|Warning: /.test(text)) errors.push(text);
  realError(...args);
};

try {
  window.eval(fs.readFileSync(BUNDLE, "utf8"));
} catch (exc) {
  errors.push("bundle: " + exc.message);
}

const sleep = (ms) => new Promise((r) => setTimeout(r, ms));
const $ = (sel) => window.document.querySelector(sel);
const $$ = (sel) => [...window.document.querySelectorAll(sel)];
const click = (el) => el && el.dispatchEvent(new window.MouseEvent("click", { bubbles: true }));
const findByText = (sel, text) =>
  $$(sel).find((n) => (n.textContent || "").trim().toLowerCase().includes(text.toLowerCase()));

await sleep(1200);
console.log("1. mounted:", $("#root").childElementCount > 0, "| brand:", $(".drawer__title")?.textContent);
const view = (label) => click($(`.rail__btn[aria-label="${label}"]`));

// Load two runs through the app's own workspace flow.
const setPath = (value) => {
  const input = $$("input.input").find((i) => i.placeholder === "/path/to/results");
  const setter = Object.getOwnPropertyDescriptor(window.HTMLInputElement.prototype, "value").set;
  setter.call(input, value);
  input.dispatchEvent(new window.Event("input", { bubbles: true }));
};
setPath(RUN_A.replace(/\/[^/]+$/, ""));
click(findByText("button", "Scan for runs"));
await sleep(2500);
const addButtons = $$("button").filter((b) => b.textContent.trim() === "Add");
console.log("2. runs discovered:", addButtons.length);
click(addButtons[0]); await sleep(900);
const more = $$("button").filter((b) => b.textContent.trim() === "Add");
click(more[0]); await sleep(900);
console.log("3. datasets in drawer:", $$(".drawer .ds").length);

// Single-result view: walk every section.
view("Single result"); await sleep(1500);
for (const section of ["Protection", "Uptake", "Fit quality", "Coverage", "Envelopes"]) {
  click(findByText(".tab", section));
  await sleep(1600);
  const titles = $$(".panel__title").map((n) => n.textContent);
  const plots = $$(".plot").length;
  console.log(`4. ${section}: ${plots} plot(s) — ${titles.slice(0, 3).join(" / ")}`);
}

// Replicate-ensemble view: walk every section (split-half is on demand).
view("Replicate ensemble"); await sleep(4000);
for (const section of ["Summary", "Residues", "Coupling", "Reproducibility", "Reference"]) {
  click(findByText(".tab", section));
  await sleep(2500);
  const titles = $$(".panel__title").map((n) => n.textContent);
  console.log(`4e. ${section}: ${$$(".plot").length} plot(s) — ${titles.slice(0, 3).join(" / ")}`);
}
// Same sections with groups, classes and the medoid taken from every run.
click(findByText(".segmented button", "All runs")); await sleep(4000);
const basisChip = $$(".chip").map((n) => n.textContent).find((t) => t.toLowerCase().includes("groups from"));
console.log("4a. run basis:", basisChip ?? "chip missing");
for (const section of ["Residues", "Coupling", "Summary"]) {
  click(findByText(".tab", section));
  await sleep(3000);
  const titles = $$(".panel__title").map((n) => n.textContent);
  console.log(`4a. ${section} (all runs): ${$$(".plot").length} plot(s), ${$$(".cmap__cell").length} class-map cells — ${titles.slice(0, 3).join(" / ")}`);
}
click($$(".ribbon__cell")[5]); await sleep(1200);
console.log("   inspector:", $(".inspector__residue")?.textContent ?? "not opened");

// Differential view.
const boxes = $$(".drawer .ds input[type=checkbox]");
console.log("   compare checkboxes:", boxes.length, "checked:", boxes.filter((b) => b.checked).length);
boxes.forEach((box) => { if (!box.checked) click(box); });
await sleep(400);
view("Differential"); await sleep(3000);
console.log("5. view kicker:", $(".page-head__kicker")?.textContent, "| heading:", $(".page-head__title")?.textContent);
console.log("   empty state:", $(".empty h3")?.textContent ?? "none");
console.log("   differential panels:", $$(".panel__title").map((n) => n.textContent).join(" / ") || "(none)");
console.log("   notices:", $$(".notice").map((n) => n.textContent.slice(0, 90)).join(" || ") || "(none)");
console.log("   dialog:", Boolean($(".dialog")), "| plots:", $$(".plot").length);

click(findByText(".tab", "Residue protection")); await sleep(3000);
console.log("6. protection panels:", $$(".panel__title").map((n) => n.textContent).join(" / "));
click(findByText(".tab", "All states")); await sleep(2200);
console.log("7. matrix panels:", $$(".panel__title").map((n) => n.textContent).join(" / "));

await sleep(600);
const unique = [...new Set(errors)];
console.log(unique.length ? "\nERRORS:" : "\nno runtime errors");
unique.slice(0, 15).forEach((e) => console.log("  -", e.slice(0, 240)));
process.exit(0);
