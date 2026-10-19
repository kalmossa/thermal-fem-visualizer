import raw from "./data/fem.json";

// Real solver output (see scripts/extract-data.mjs): default case, 32×14 Q4 mesh,
// p = 300 kN/m, ΔT = +40 °C.
export const fem = raw;

export const NX = raw.mesh.nx;
export const NY = raw.mesh.ny;

// Element fields are ordered e = j·nx + i with j = 0 at the bottom;
// nodal fields n = j·(nx+1) + i.
const uyNodal = raw.fields.uy_nodal_ballast;
export const nodeUy = (i: number, j: number) => uyNodal[j * (NX + 1) + i];

export const elementUy = Array.from({ length: NX * NY }, (_, e) => {
  const i = e % NX;
  const j = Math.floor(e / NX);
  return (nodeUy(i, j) + nodeUy(i + 1, j) + nodeUy(i, j + 1) + nodeUy(i + 1, j + 1)) / 4;
});

export const vonMises = raw.fields.vm_ballast;
export const plastic = raw.fields.evp_ballast;

export const range = (a: number[]) => [Math.min(...a), Math.max(...a)] as const;

// Colour scale and labels use the nodal extremes, +703 / −1430 µm as in the README.
export const uyRange = range(uyNodal);

// Typographic minus and thin-space thousands: −1 430.
export const num = (v: number, digits = 0) =>
  v
    .toLocaleString("en-US", { minimumFractionDigits: digits, maximumFractionDigits: digits })
    .replace(/,/g, " ")
    .replace("-", "−");

// Surface settlement relative to the domain edge: the "mechanical bowl".
export const bowlBallast = raw.uy_ballast.map((v) => v - raw.uy_ballast[0]);
export const bowlConcrete = raw.uy_beton.map((v) => v - raw.uy_beton[0]);
