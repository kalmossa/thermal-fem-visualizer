import { loadFont as loadSans } from "@remotion/google-fonts/DMSans";
import { loadFont as loadMono } from "@remotion/google-fonts/DMMono";

// Same palette as fem_visualizer.html, so the video and the app read as one thing.
export const C = {
  bg: "#060d1a",
  bg2: "#0d1627",
  panel: "rgba(13, 22, 39, 0.82)",
  border: "rgba(96, 165, 250, 0.16)",
  text: "#e2e8f0",
  sub: "#94a3b8",
  muted: "#475569",
  blue: "#3b82f6",
  blue2: "#60a5fa",
  green: "#34d399",
  amber: "#f59e0b",
  purple: "#a78bfa",
  red: "#f87171",
};

export const SANS = loadSans("normal", {
  weights: ["400", "500", "700"],
  subsets: ["latin", "latin-ext"],
}).fontFamily;

export const MONO = loadMono("normal", {
  weights: ["400", "500"],
  subsets: ["latin", "latin-ext"],
}).fontFamily;

export const FPS = 30;
export const WIDTH = 1920;
export const HEIGHT = 1080;

// Spring presets: a soft one for layout, a lively one for things that pop.
export const SMOOTH = { damping: 200 } as const;
export const SNAPPY = { damping: 16, stiffness: 140, mass: 0.7 } as const;
export const BOUNCY = { damping: 11, stiffness: 120, mass: 0.8 } as const;
