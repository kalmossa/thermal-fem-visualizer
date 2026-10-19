import React from "react";
import { AbsoluteFill, interpolate, spring, useCurrentFrame, useVideoConfig } from "remotion";
import { Label, Panel } from "../components/Label";
import { Rise, useSpring, WordReveal } from "../components/Reveal";
import { BOUNCY, C, SANS } from "../theme";

const TILES = [
  { to: 144, digits: 0, suffix: "", label: "tests", detail: "Patch test, analytical solutions, convergence", color: C.green },
  { to: 0.7, digits: 1, suffix: " s", label: "full solve", detail: "Vectorised assembly, 8 Newton iterations", color: C.blue2 },
  { to: 8, digits: 0, suffix: "", label: "materials", detail: "Ballast to steel, ranked on a log scale", color: C.amber },
  { to: 2, digits: 0, suffix: "", label: "languages", detail: "English and French, one click apart", color: C.purple },
];

const Tile: React.FC<(typeof TILES)[number] & { delay: number }> = ({ to, digits, suffix, label, detail, color, delay }) => {
  const frame = useCurrentFrame();
  const { fps } = useVideoConfig();
  const p = useSpring(delay, BOUNCY);
  const count = spring({ frame: frame - delay, fps, config: { damping: 200 }, durationInFrames: 40 });
  return (
    <Panel
      style={{
        width: 380,
        padding: "38px 36px",
        display: "flex",
        flexDirection: "column",
        gap: 10,
        transform: `translateY(${interpolate(p, [0, 1], [90, 0])}px) scale(${interpolate(p, [0, 1], [0.85, 1])})`,
        opacity: interpolate(p, [0, 0.4], [0, 1], { extrapolateRight: "clamp" }),
        background: `linear-gradient(170deg, ${color}18, ${C.panel} 60%)`,
        borderColor: `${color}44`,
      }}
    >
      <div style={{ fontFamily: SANS, fontWeight: 700, fontSize: 96, letterSpacing: "-0.04em", lineHeight: 1, color }}>
        {(to * count).toFixed(digits)}
        <span style={{ fontSize: 56 }}>{suffix}</span>
      </div>
      <Label size={20} color={C.text}>
        {label}
      </Label>
      <div style={{ fontFamily: SANS, fontSize: 24, color: C.sub, lineHeight: 1.35 }}>{detail}</div>
    </Panel>
  );
};

export const Proof: React.FC = () => (
  <AbsoluteFill style={{ alignItems: "center", justifyContent: "center", gap: 70 }}>
    <WordReveal
      text="Plausible isn't correct. So it's tested."
      stagger={3}
      style={{ fontFamily: SANS, fontWeight: 700, fontSize: 84, letterSpacing: "-0.03em", color: C.text }}
      wordStyle={(_, i) => (i >= 3 ? { color: C.green } : undefined)}
    />
    <div style={{ display: "flex", gap: 30 }}>
      {TILES.map((t, k) => (
        <Tile key={t.label} {...t} delay={10 + k * 5} />
      ))}
    </div>
    <Rise delay={36} distance={20}>
      <Label size={20} color={C.sub}>
        CI on Python 3.11 – 3.13 · Flask REST API · Docker-ready · MIT
      </Label>
    </Rise>
  </AbsoluteFill>
);
