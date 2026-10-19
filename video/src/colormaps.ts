// Matplotlib colormaps as colour stops, the same ones the README figures use.
type Stops = string[];

const RDYLBU_R: Stops = [
  "#313695", "#4575b4", "#74add1", "#abd9e9", "#e0f3f8",
  "#ffffbf", "#fee090", "#fdae61", "#f46d43", "#d73027", "#a50026",
];
const INFERNO: Stops = [
  "#000004", "#1b0c41", "#4a0c6b", "#781c6d", "#a52c60",
  "#cf4446", "#ed6925", "#fb9b06", "#f7d13d", "#fcffa4",
];
const VIRIDIS: Stops = [
  "#440154", "#482878", "#3e4989", "#31688e", "#26828e",
  "#1f9e89", "#35b779", "#6ece58", "#b5de2b", "#fde725",
];

const hex = (h: string) => [1, 3, 5].map((i) => parseInt(h.slice(i, i + 2), 16));

const sample = (stops: Stops, t: number) => {
  const x = Math.min(1, Math.max(0, t)) * (stops.length - 1);
  const i = Math.min(stops.length - 2, Math.floor(x));
  const f = x - i;
  const a = hex(stops[i]);
  const b = hex(stops[i + 1]);
  const c = a.map((v, k) => Math.round(v + (b[k] - v) * f));
  return `rgb(${c[0]}, ${c[1]}, ${c[2]})`;
};

export type Colormap = (v: number) => string;

// Diverging around zero, like the displacement plot: uplift red, settlement blue.
export const divergingMap = (min: number, max: number): Colormap => (v) =>
  sample(RDYLBU_R, v >= 0 ? 0.5 + 0.5 * (v / max) : 0.5 - 0.5 * (v / min));

export const infernoMap = (min: number, max: number): Colormap => (v) =>
  sample(INFERNO, (v - min) / (max - min));

export const viridisMap = (min: number, max: number): Colormap => (v) =>
  sample(VIRIDIS, (v - min) / (max - min));

export const gradientCss = (name: "rdylbu" | "inferno" | "viridis", dir = "to top") => {
  const stops = name === "rdylbu" ? RDYLBU_R : name === "inferno" ? INFERNO : VIRIDIS;
  return `linear-gradient(${dir}, ${stops.join(", ")})`;
};
