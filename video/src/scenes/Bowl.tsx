import React from "react";
import { evolvePath, getPointAtLength, getLength } from "@remotion/paths";
import { AbsoluteFill, interpolate, spring, useCurrentFrame, useVideoConfig } from "remotion";
import { Label, Panel } from "../components/Label";
import { Rise, useSpring, WordReveal } from "../components/Reveal";
import { bowlBallast, bowlConcrete, fem, num } from "../data";
import { BOUNCY, C, MONO, SANS } from "../theme";

const PW = 900;
const PH = 470;
const Y_TOP = 150;
const Y_BOTTOM = -2300;
const x = (cm: number) => (cm / 80) * PW;
const y = (um: number) => ((Y_TOP - um) / (Y_TOP - Y_BOTTOM)) * PH;

// Catmull-Rom through the nodal values, as cubic Béziers.
const smoothPath = (xs: number[], ys: number[]) => {
  const p = xs.map((v, k) => [x(v), y(ys[k])]);
  let d = `M ${p[0][0]} ${p[0][1]}`;
  for (let k = 0; k < p.length - 1; k++) {
    const p0 = p[Math.max(0, k - 1)];
    const p1 = p[k];
    const p2 = p[k + 1];
    const p3 = p[Math.min(p.length - 1, k + 2)];
    const c1 = [p1[0] + (p2[0] - p0[0]) / 6, p1[1] + (p2[1] - p0[1]) / 6];
    const c2 = [p2[0] - (p3[0] - p1[0]) / 6, p2[1] - (p3[1] - p1[1]) / 6];
    d += ` C ${c1[0]} ${c1[1]}, ${c2[0]} ${c2[1]}, ${p2[0]} ${p2[1]}`;
  }
  return d;
};

const BALLAST = smoothPath(fem.x_cm, bowlBallast);
const CONCRETE = smoothPath(fem.x_cm, bowlConcrete);
const BALLAST_LEN = getLength(BALLAST);

// Frame where the "900×" lands; the soundtrack hits on it.
export const RATIO_AT = 104;

const Stat: React.FC<{ color: string; name: string; value: string; delay: number }> = ({ color, name, value, delay }) => (
  <Rise delay={delay} distance={30}>
    <div style={{ display: "flex", flexDirection: "column", gap: 6 }}>
      <div style={{ display: "flex", alignItems: "center", gap: 12 }}>
        <div style={{ width: 14, height: 14, borderRadius: 7, background: color, boxShadow: `0 0 16px ${color}` }} />
        <Label size={19} color={C.sub}>
          {name}
        </Label>
      </div>
      <div style={{ fontFamily: SANS, fontWeight: 700, fontSize: 82, letterSpacing: "-0.03em", color }}>{value}</div>
    </div>
  </Rise>
);

export const Bowl: React.FC = () => {
  const frame = useCurrentFrame();
  const { fps } = useVideoConfig();

  const concrete = spring({ frame: frame - 14, fps, config: { damping: 200 }, durationInFrames: 30 });
  const ballast = spring({ frame: frame - 26, fps, config: { damping: 200 }, durationInFrames: 62 });
  const ratio = useSpring(RATIO_AT, BOUNCY);

  const ev = evolvePath(ballast, BALLAST);
  const evC = evolvePath(concrete, CONCRETE);
  const head = getPointAtLength(BALLAST, Math.max(0.01, ballast * BALLAST_LEN));

  const s = fem.summary;
  const ballastCount = s.bowl_ballast * spring({ frame: frame - 40, fps, config: { damping: 200 }, durationInFrames: 55 });

  return (
    <AbsoluteFill style={{ padding: "96px 110px", gap: 50 }}>
      <div style={{ display: "flex", flexDirection: "column", gap: 18 }}>
        <Rise delay={0} distance={16}>
          <Label upper={false}>THE RESULT · p = 300 kN/m · ΔT = +40 °C</Label>
        </Rise>
        <WordReveal
          text="Ballast settles. Concrete barely notices."
          delay={4}
          stagger={3}
          style={{ fontFamily: SANS, fontWeight: 700, fontSize: 76, letterSpacing: "-0.03em", color: C.text }}
          wordStyle={(w) => (w === "Ballast" ? { color: C.amber } : w === "Concrete" ? { color: C.green } : undefined)}
        />
      </div>

      <div style={{ display: "flex", gap: 60, alignItems: "flex-start" }}>
        <Rise delay={6} distance={50}>
          <Panel style={{ padding: "30px 40px 26px 30px", display: "flex", flexDirection: "column", gap: 18 }}>
            <Label size={18} upper={false}>
              SURFACE SETTLEMENT RELATIVE TO THE EDGE (µm)
            </Label>
            <svg width={PW + 90} height={PH + 50} style={{ overflow: "visible" }}>
              <g transform="translate(80, 10)">
                <rect x={x(27.5)} y={0} width={x(52.5) - x(27.5)} height={PH} fill="rgba(148,163,184,0.07)" />
                <text x={x(40)} y={y(-900)} textAnchor="middle" fontFamily={MONO} fontSize={16} letterSpacing="0.2em" fill={C.muted}>
                  SLEEPER
                </text>
                {[0, -500, -1000, -1500, -2000].map((v) => (
                  <g key={v}>
                    <line x1={0} x2={PW} y1={y(v)} y2={y(v)} stroke="rgba(148,163,184,0.12)" />
                    <text x={-14} y={y(v) + 6} textAnchor="end" fontFamily={MONO} fontSize={17} fill={C.sub}>
                      {num(v)}
                    </text>
                  </g>
                ))}
                {[0, 20, 40, 60, 80].map((v) => (
                  <text key={v} x={x(v)} y={PH + 34} textAnchor="middle" fontFamily={MONO} fontSize={17} fill={C.sub}>
                    {v} cm
                  </text>
                ))}

                <path d={CONCRETE} fill="none" stroke={C.green} strokeWidth={5} strokeLinecap="round"
                  strokeDasharray={evC.strokeDasharray} strokeDashoffset={evC.strokeDashoffset}
                  style={{ filter: `drop-shadow(0 0 8px ${C.green})` }} />
                <path d={BALLAST} fill="none" stroke={C.amber} strokeWidth={5} strokeLinecap="round"
                  strokeDasharray={ev.strokeDasharray} strokeDashoffset={ev.strokeDashoffset}
                  style={{ filter: `drop-shadow(0 0 10px ${C.amber})` }} />
                {ballast > 0.01 && head && (
                  <circle cx={head.x} cy={head.y} r={9} fill={C.amber} opacity={1 - Math.max(0, (ballast - 0.95) * 20)}
                    style={{ filter: `drop-shadow(0 0 12px ${C.amber})` }} />
                )}
              </g>
            </svg>
          </Panel>
        </Rise>

        <div style={{ display: "flex", flexDirection: "column", gap: 34, paddingTop: 20 }}>
          <Label size={19}>Mechanical bowl</Label>
          <Stat color={C.amber} name="Ballast" value={`${num(ballastCount)} µm`} delay={30} />
          <Stat color={C.green} name="Concrete" value={`${s.bowl_beton.toFixed(2)} µm`} delay={18} />
          <div
            style={{
              marginTop: 6,
              display: "flex",
              alignItems: "baseline",
              gap: 20,
              transform: `scale(${interpolate(ratio, [0, 1], [0.4, 1])})`,
              transformOrigin: "left center",
              opacity: interpolate(ratio, [0, 0.3], [0, 1], { extrapolateRight: "clamp" }),
            }}
          >
            <div
              style={{
                fontFamily: SANS,
                fontWeight: 700,
                fontSize: 150,
                letterSpacing: "-0.05em",
                lineHeight: 1,
                background: `linear-gradient(120deg, ${C.amber}, ${C.red})`,
                WebkitBackgroundClip: "text",
                backgroundClip: "text",
                color: "transparent",
              }}
            >
              {Math.round(s.ratio_bowl / 100) * 100}×
            </div>
            <div style={{ fontFamily: SANS, fontSize: 30, color: C.sub, lineHeight: 1.25 }}>
              deeper
              <br />
              under ballast
            </div>
          </div>
        </div>
      </div>
    </AbsoluteFill>
  );
};
