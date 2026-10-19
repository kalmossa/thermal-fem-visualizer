// Captures the real interface into public/screens/ for the app-tour scene.
// Start the app first (`py app.py` at the repo root), then:
//
//   npm run capture                 # http://localhost:5000
//   npm run capture -- http://host  # any other instance
//
// Uses the locally installed Chrome or Edge through puppeteer-core.
import { existsSync, mkdirSync } from "node:fs";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";
import puppeteer from "puppeteer-core";

const here = dirname(fileURLToPath(import.meta.url));
const outDir = join(here, "..", "public", "screens");
const url = process.argv[2] ?? "http://localhost:5000";

const browsers = [
  process.env.CHROME_PATH,
  "C:/Program Files/Google/Chrome/Application/chrome.exe",
  "C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe",
  "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
  "/usr/bin/google-chrome",
  "/usr/bin/chromium",
].filter(Boolean);
const executablePath = browsers.find((p) => existsSync(p));
if (!executablePath) throw new Error("no Chrome/Edge found, set CHROME_PATH");

// Each shot: which tab to open, an optional action once it is shown, and the
// element to scroll near the top of the viewport (none = top of the page).
const SHOTS = [
  { name: "simulation", tab: "sim" },
  { name: "materials", tab: "materials", action: "runMaterials()", anchor: "#matChart" },
  {
    name: "profiles",
    tab: "materials",
    action: "setMatMode('profiles', document.getElementById('mode-prof')); runMaterials()",
    anchor: "#mode-prof",
  },
  { name: "twin-rail", tab: "birail" },
  { name: "pcm", tab: "therm", anchor: "#pcm-chart-ts" },
];

const sleep = (ms) => new Promise((r) => setTimeout(r, ms));

mkdirSync(outDir, { recursive: true });
const browser = await puppeteer.launch({
  executablePath,
  headless: true,
  defaultViewport: { width: 1440, height: 900, deviceScaleFactor: 1.5 },
});
const page = await browser.newPage();
await page.goto(url, { waitUntil: "load", timeout: 60000 });
await page.evaluate(() => setLang("en"));
await sleep(2500);

for (const shot of SHOTS) {
  await page.evaluate((t) => showTab(t, document.getElementById(`tab-${t}`)), shot.tab);
  await sleep(2500);
  if (shot.action) {
    await page.evaluate(shot.action);
    await sleep(3000);
  }
  await page.evaluate((sel) => {
    const el = sel && document.querySelector(sel);
    window.scrollTo(0, el ? el.getBoundingClientRect().top + window.scrollY - 140 : 0);
  }, shot.anchor);
  await sleep(800);
  const file = join(outDir, `${shot.name}.png`);
  await page.screenshot({ path: file });
  console.log(`captured ${file}`);
}

await browser.close();
