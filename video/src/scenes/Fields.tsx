import React from "react";
import { AbsoluteFill, interpolate } from "remotion";
import { Label, Panel } from "../components/Label";
import { MeshField } from "../components/MeshField";
import { Rise, useSpring, WordReveal } from "../components/Reveal";
import { type Colormap, divergingMap, gradientCss, infernoMap, viridisMap } from "../colormaps";
import { elementUy, num, plastic, range, uyRange, vonMises } from "../data";
import { BOUNCY, C, MONO, SANS } from "../theme";

const W = 500;
const H = Math.round(W * 0.4375);

const FieldCard: React.FC<{
  title: string;
  unit: string;
  values: number[];
  color: Colormap;
  gradient: string;
  min: string;
  max: string;
  delay: number;
}> = ({ title, unit, values, color, gradient, min, max, delay }) => {
  const p = useSpring(delay, BOUNCY);
  const sweep = useSpring(delay + 6, { damping: 40, stiffness: 45 });
  return (
    <Panel
      style={{
        padding: "30px 30px 26px",
        display: "flex",
        flexDirection: "column",
        gap: 22,
        transform: `translateY(${interpolate(p, [0, 1], [120, 0])}px) scale(${interpolate(p, [0, 1], [0.9, 1])})`,
        opacity: interpolate(p, [0, 0.4], [0, 1], { extrapolateRight: "clamp" }),
      }}
    >
      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "baseline" }}>
        <Label size={18}>{title}</Label>
        <Label size={18} color={C.muted} upper={false}>
          {unit}
        </Label>
      </div>
      <MeshField width={W} height={H} values={values} color={color} reveal={sweep} lineOpacity={0.12} />
      <div style={{ display: "flex", flexDirection: "column", gap: 10, opacity: sweep }}>
        <div style={{ height: 12, borderRadius: 6, background: gradient }} />
        <div style={{ display: "flex", justifyContent: "space-between", fontFamily: MONO, fontSize: 18, color: C.sub }}>
          <span>{min}</span>
          <span>{max}</span>
        </div>
      </div>
    </Panel>
  );
};

const [uyMin, uyMax] = uyRange;
const [vmMin, vmMax] = range(vonMises);
const [epMin, epMax] = range(plastic);

export const Fields: React.FC = () => (
  <AbsoluteFill style={{ alignItems: "center", justifyContent: "center", gap: 70 }}>
    <div style={{ display: "flex", flexDirection: "column", alignItems: "center", gap: 22 }}>
      <WordReveal
        text="Displacement. Stress. Plasticity."
        stagger={6}
        style={{ fontFamily: SANS, fontWeight: 700, fontSize: 88, letterSpacing: "-0.03em", color: C.text }}
        wordStyle={(_, i) => ({ color: [C.blue2, C.amber, C.green][i] })}
      />
      <Rise delay={14} distance={20}>
        <div style={{ fontFamily: SANS, fontSize: 34, color: C.sub }}>
          Every field read from the solver's Gauss points — nothing interpolated, nothing faked.
        </div>
      </Rise>
    </div>

    <div style={{ display: "flex", gap: 36 }}>
      <FieldCard
        title="Vertical displacement"
        unit="µm"
        values={elementUy}
        color={divergingMap(uyMin, uyMax)}
        gradient={gradientCss("rdylbu", "to right")}
        min={num(uyMin)}
        max={`+${num(uyMax)}`}
        delay={8}
      />
      <FieldCard
        title="Von Mises stress"
        unit="kPa"
        values={vonMises}
        color={infernoMap(vmMin, vmMax)}
        gradient={gradientCss("inferno", "to right")}
        min={`${Math.round(vmMin)}`}
        max={`${Math.round(vmMax)}`}
        delay={14}
      />
      <FieldCard
        title="Plastic strain"
        unit="%"
        values={plastic}
        color={viridisMap(epMin, epMax)}
        gradient={gradientCss("viridis", "to right")}
        min={epMin.toFixed(2)}
        max={epMax.toFixed(2)}
        delay={20}
      />
    </div>
  </AbsoluteFill>
);
