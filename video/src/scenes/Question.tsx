import React from "react";
import { AbsoluteFill, interpolate } from "remotion";
import { Label, Panel } from "../components/Label";
import { Rise, useSpring, WordReveal } from "../components/Reveal";
import { BOUNCY, C, MONO, SANS } from "../theme";

const BallastIcon: React.FC = () => {
  // Loose crushed stone: a pile of irregular grains.
  const grains = [
    [20, 92, 17], [56, 94, 19], [94, 92, 18], [130, 94, 17],
    [38, 64, 16], [74, 62, 18], [112, 64, 16], [56, 36, 15], [92, 36, 15],
  ];
  return (
    <svg width="150" height="116" viewBox="0 0 150 116">
      {grains.map(([x, y, r], k) => (
        <polygon
          key={k}
          points={[0, 1, 2, 3, 4, 5]
            .map((a) => {
              const ang = (a / 6) * Math.PI * 2 + k;
              const rr = r * (0.82 + 0.18 * Math.sin(k * 3 + a * 2));
              return `${x + rr * Math.cos(ang)},${y + rr * Math.sin(ang)}`;
            })
            .join(" ")}
          fill={C.amber}
          fillOpacity={0.18 + (k % 3) * 0.08}
          stroke={C.amber}
          strokeWidth={2}
          strokeLinejoin="round"
        />
      ))}
    </svg>
  );
};

const SlabIcon: React.FC = () => (
  <svg width="150" height="116" viewBox="0 0 150 116">
    <rect x="8" y="46" width="134" height="40" rx="5" fill={C.green} fillOpacity={0.2} stroke={C.green} strokeWidth={2} />
    {[30, 60, 90, 120].map((x) => (
      <line key={x} x1={x} y1={52} x2={x} y2={80} stroke={C.green} strokeOpacity={0.35} strokeWidth={2} />
    ))}
    <rect x="8" y="92" width="134" height="10" rx="3" fill={C.green} fillOpacity={0.1} />
  </svg>
);

const Card: React.FC<{
  accent: string;
  icon: React.ReactNode;
  title: string;
  kind: string;
  detail: string;
  delay: number;
  from: number;
}> = ({ accent, icon, title, kind, detail, delay, from }) => {
  const p = useSpring(delay, BOUNCY);
  return (
    <Panel
      style={{
        width: 620,
        padding: "44px 48px",
        borderColor: `${accent}55`,
        transform: `translateX(${interpolate(p, [0, 1], [from, 0])}px) rotate(${interpolate(p, [0, 1], [from > 0 ? 4 : -4, 0])}deg)`,
        opacity: interpolate(p, [0, 0.4], [0, 1], { extrapolateRight: "clamp" }),
        display: "flex",
        flexDirection: "column",
        gap: 18,
        background: `linear-gradient(160deg, ${accent}14, ${C.panel} 55%)`,
      }}
    >
      {icon}
      <div style={{ fontFamily: SANS, fontWeight: 700, fontSize: 58, color: C.text, letterSpacing: "-0.02em" }}>{title}</div>
      <Label color={accent} size={20}>
        {kind}
      </Label>
      <div style={{ fontFamily: SANS, fontSize: 30, color: C.sub, lineHeight: 1.35 }}>{detail}</div>
    </Panel>
  );
};

export const Question: React.FC = () => {
  const vs = useSpring(30, BOUNCY);
  return (
    <AbsoluteFill style={{ alignItems: "center", justifyContent: "center", gap: 64 }}>
      <WordReveal
        text="Ballast or concrete?"
        delay={0}
        stagger={5}
        style={{ fontFamily: SANS, fontWeight: 700, fontSize: 104, letterSpacing: "-0.03em", color: C.text }}
        wordStyle={(w) =>
          w === "Ballast" ? { color: C.amber } : w.startsWith("concrete") ? { color: C.green } : undefined
        }
      />

      <div style={{ display: "flex", alignItems: "center", gap: 56 }}>
        <Card
          accent={C.amber}
          icon={<BallastIcon />}
          title="Ballast"
          kind="Elasto-plastic · crushable cap"
          detail="Loose crushed stone. Compacts — part of it for good."
          delay={14}
          from={-700}
        />
        <div
          style={{
            fontFamily: MONO,
            fontSize: 40,
            color: C.sub,
            transform: `scale(${vs})`,
            opacity: vs,
          }}
        >
          vs
        </div>
        <Card
          accent={C.green}
          icon={<SlabIcon />}
          title="Concrete slab"
          kind="Linear elastic"
          detail="200 times stiffer. Barely moves under the load."
          delay={20}
          from={700}
        />
      </div>

      <Rise delay={46} distance={24}>
        <div style={{ fontFamily: SANS, fontSize: 36, color: C.sub }}>
          Under a passing train they behave <span style={{ color: C.text, fontWeight: 700 }}>nothing alike.</span>
        </div>
      </Rise>
    </AbsoluteFill>
  );
};
