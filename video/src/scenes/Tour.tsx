import React from "react";
import { AbsoluteFill, Img, interpolate, spring, staticFile, useCurrentFrame, useVideoConfig } from "remotion";
import { BrowserFrame } from "../components/BrowserFrame";
import { Label } from "../components/Label";
import { Rise, useSpring, WordReveal } from "../components/Reveal";
import { C, MONO, SANS } from "../theme";

// Real captures of the interface (npm run capture).
// `focus` is where the slow zoom heads, as a CSS transform-origin.
const SCREENS = [
  { file: "simulation.png", title: "Live simulation", detail: "Sliders drive the real solver", focus: "62% 48%" },
  { file: "materials.png", title: "Material comparison", detail: "Eight track-bed materials", focus: "50% 42%" },
  { file: "profiles.png", title: "Layered profiles", detail: "Stack layers, compare stacks", focus: "40% 34%" },
  { file: "twin-rail.png", title: "Sleeper bending", detail: "Beam on a Winkler foundation", focus: "62% 46%" },
  { file: "pcm.png", title: "PCM thermal study", detail: "180 simulations, sorted on 4 axes", focus: "30% 30%" },
];

export const TOUR_SEGMENT = 44;
const FRAME_W = 1100;
const SCREEN_H = Math.round(FRAME_W / 1.6);
const ITEM_H = 96;

export const Tour: React.FC = () => {
  const frame = useCurrentFrame();
  const { fps } = useVideoConfig();

  // One spring per screen change; their sum is a springy "current index".
  const steps = SCREENS.slice(1).map((_, k) =>
    spring({ frame: frame - (k + 1) * TOUR_SEGMENT, fps, config: { damping: 18, stiffness: 120, mass: 0.8 } }),
  );
  const pos = steps.reduce((a, b) => a + b, 0);

  const browser = useSpring(4, { damping: 20, stiffness: 90 });

  return (
    <AbsoluteFill style={{ padding: "0 110px", flexDirection: "row", alignItems: "center", gap: 70 }}>
      <div style={{ width: 520, display: "flex", flexDirection: "column", gap: 20 }}>
        <Rise delay={0} distance={16}>
          <Label>Inside the app</Label>
        </Rise>
        {["One page.", "No install."].map((line, k) => (
          <WordReveal
            key={line}
            text={line}
            delay={3 + k * 6}
            stagger={3}
            style={{ fontFamily: SANS, fontWeight: 700, fontSize: 70, letterSpacing: "-0.03em", color: C.text, lineHeight: 1.05 }}
            wordStyle={() => (k === 1 ? { color: C.green } : undefined)}
          />
        ))}

        <div style={{ position: "relative", marginTop: 30 }}>
          <div
            style={{
              position: "absolute",
              left: 0,
              top: pos * ITEM_H + 14,
              width: 4,
              height: ITEM_H - 28,
              borderRadius: 2,
              background: `linear-gradient(${C.blue2}, ${C.green})`,
              boxShadow: `0 0 18px ${C.blue}`,
              opacity: browser,
            }}
          />
          {SCREENS.map((s, k) => {
            const active = Math.max(0, 1 - Math.abs(pos - k));
            return (
              <Rise key={s.file} delay={8 + k * 3} distance={24}>
                <div
                  style={{
                    height: ITEM_H,
                    paddingLeft: 34,
                    display: "flex",
                    flexDirection: "column",
                    justifyContent: "center",
                    gap: 6,
                    transform: `translateX(${active * 10}px)`,
                  }}
                >
                  <div
                    style={{
                      fontFamily: SANS,
                      fontWeight: 700,
                      fontSize: 34,
                      color: C.text,
                      opacity: 0.38 + 0.62 * active,
                    }}
                  >
                    <span style={{ fontFamily: MONO, fontSize: 20, color: C.blue2, marginRight: 16 }}>0{k + 1}</span>
                    {s.title}
                  </div>
                  <div style={{ fontFamily: SANS, fontSize: 24, color: C.sub, opacity: 0.3 + 0.7 * active }}>{s.detail}</div>
                </div>
              </Rise>
            );
          })}
        </div>
      </div>

      <div
        style={{
          transform: `perspective(2200px) translateX(${interpolate(browser, [0, 1], [500, 0])}px) rotateY(${interpolate(browser, [0, 1], [-28, -6])}deg)`,
          opacity: interpolate(browser, [0, 0.3], [0, 1], { extrapolateRight: "clamp" }),
        }}
      >
        <BrowserFrame width={FRAME_W} height={SCREEN_H + 54} url="thermal-fem-visualizer.onrender.com">
          {SCREENS.map((s, k) => {
            const enter = k === 0 ? 1 : steps[k - 1];
            const covered = k < steps.length ? steps[k] : 0;
            const local = frame - k * TOUR_SEGMENT;
            if (local < 0 || covered > 0.999) return null;
            return (
              <AbsoluteFill
                key={s.file}
                style={{
                  transform: `translateY(${(1 - enter) * 100}%) scale(${1 - covered * 0.08})`,
                  opacity: 1 - covered * 0.7,
                  borderRadius: covered * 18,
                  overflow: "hidden",
                  boxShadow: k > 0 ? "0 -30px 60px rgba(0,0,0,0.5)" : undefined,
                }}
              >
                <Img
                  src={staticFile(`screens/${s.file}`)}
                  style={{
                    width: "100%",
                    height: "100%",
                    objectFit: "cover",
                    objectPosition: "top",
                    transform: `scale(${interpolate(local, [0, TOUR_SEGMENT * 1.5], [1.0, 1.2], { extrapolateRight: "clamp" })})`,
                    transformOrigin: s.focus,
                  }}
                />
              </AbsoluteFill>
            );
          })}
        </BrowserFrame>
      </div>
    </AbsoluteFill>
  );
};
