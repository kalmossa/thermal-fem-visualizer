import React from "react";
import { AbsoluteFill, interpolate, useCurrentFrame } from "remotion";
import { Label } from "../components/Label";
import { Rise, useSpring, WordReveal } from "../components/Reveal";
import { BOUNCY, C, MONO, SANS } from "../theme";

const GITHUB =
  "M12 .5C5.73.5.5 5.74.5 12.02c0 5.09 3.29 9.4 7.86 10.93.58.1.79-.25.79-.56v-2c-3.2.7-3.87-1.37-3.87-1.37-.52-1.33-1.28-1.69-1.28-1.69-1.04-.71.08-.7.08-.7 1.16.08 1.77 1.19 1.77 1.19 1.03 1.76 2.7 1.25 3.36.96.1-.75.4-1.25.73-1.54-2.56-.29-5.25-1.28-5.25-5.7 0-1.26.45-2.29 1.19-3.1-.12-.29-.52-1.47.11-3.06 0 0 .97-.31 3.17 1.18a11 11 0 0 1 5.77 0c2.2-1.49 3.17-1.18 3.17-1.18.63 1.59.23 2.77.11 3.06.74.81 1.19 1.84 1.19 3.1 0 4.43-2.7 5.4-5.27 5.69.41.36.78 1.06.78 2.14v3.17c0 .31.21.67.8.56A11.53 11.53 0 0 0 23.5 12.02C23.5 5.74 18.27.5 12 .5Z";

export const Outro: React.FC = () => {
  const frame = useCurrentFrame();
  const pill = useSpring(16, BOUNCY);
  const glow = 0.5 + 0.5 * Math.sin(frame / 7);

  return (
    <AbsoluteFill style={{ alignItems: "center", justifyContent: "center", gap: 52 }}>
      <WordReveal
        text="Try it live."
        stagger={5}
        style={{ fontFamily: SANS, fontWeight: 700, fontSize: 150, letterSpacing: "-0.04em", color: C.text }}
        wordStyle={(_, i) =>
          i === 2
            ? {
                background: `linear-gradient(120deg, ${C.blue2}, ${C.green})`,
                WebkitBackgroundClip: "text",
                backgroundClip: "text",
                color: "transparent",
              }
            : undefined
        }
      />

      <div
        style={{
          display: "flex",
          alignItems: "center",
          gap: 22,
          padding: "26px 44px",
          borderRadius: 999,
          border: `2px solid ${C.green}`,
          background: "rgba(52,211,153,0.08)",
          boxShadow: `0 0 ${30 + 30 * glow}px rgba(52,211,153,${0.18 + 0.17 * glow})`,
          transform: `scale(${interpolate(pill, [0, 1], [0.6, 1])})`,
          opacity: interpolate(pill, [0, 0.3], [0, 1], { extrapolateRight: "clamp" }),
        }}
      >
        <div
          style={{
            width: 0,
            height: 0,
            borderTop: "14px solid transparent",
            borderBottom: "14px solid transparent",
            borderLeft: `22px solid ${C.green}`,
          }}
        />
        <span style={{ fontFamily: MONO, fontWeight: 500, fontSize: 44, color: C.text }}>
          thermal-fem-visualizer.onrender.com
        </span>
      </div>

      <Rise delay={30} distance={24}>
        <div style={{ display: "flex", alignItems: "center", gap: 18 }}>
          <svg width="40" height="40" viewBox="0 0 24 24">
            <path d={GITHUB} fill={C.text} />
          </svg>
          <span style={{ fontFamily: MONO, fontSize: 32, color: C.sub }}>github.com/kalmossa/thermal-fem-visualizer</span>
        </div>
      </Rise>

      <Rise delay={42} distance={16}>
        <Label size={18} color={C.sub} style={{ opacity: 0.7 }}>
          Open source · MIT · Built by Elias Lallouet
        </Label>
      </Rise>
    </AbsoluteFill>
  );
};
