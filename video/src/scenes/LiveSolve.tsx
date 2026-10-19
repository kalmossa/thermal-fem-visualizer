import React from "react";
import { AbsoluteFill, interpolate, spring, useCurrentFrame, useVideoConfig } from "remotion";
import { Label, Panel } from "../components/Label";
import { MeshField } from "../components/MeshField";
import { Rise, useSpring, WordReveal } from "../components/Reveal";
import { divergingMap, gradientCss } from "../colormaps";
import { elementUy, fem, num, NX, NY, nodeUy, uyRange } from "../data";
import { BOUNCY, C, MONO, SANS, SMOOTH } from "../theme";

const [uyMin, uyMax] = uyRange;
// Locked colour scale, as in the app: a heavier load visibly reddens the picture.
const uyColor = divergingMap(uyMin, uyMax);

const MESH_W = 920;
const MESH_H = Math.round((MESH_W * fem.mesh.ly) / fem.mesh.lx);
const EXAGGERATION = 0.05; // px per µm of displacement
export const LOAD_START = 48;

const Slider: React.FC<{ label: string; value: string; fill: number; active?: boolean }> = ({
  label,
  value,
  fill,
  active,
}) => (
  <div style={{ display: "flex", flexDirection: "column", gap: 14 }}>
    <div style={{ display: "flex", justifyContent: "space-between", alignItems: "baseline" }}>
      <Label size={17} color={C.sub} style={{ letterSpacing: "0.14em" }}>
        {label}
      </Label>
      <div style={{ fontFamily: MONO, fontWeight: 500, fontSize: 24, color: active ? C.text : C.sub }}>{value}</div>
    </div>
    <div style={{ position: "relative", height: 6, borderRadius: 3, background: "rgba(226,232,240,0.85)" }}>
      <div
        style={{
          position: "absolute",
          inset: 0,
          width: `${fill * 100}%`,
          borderRadius: 3,
          background: `linear-gradient(90deg, ${C.blue}, ${C.blue2})`,
        }}
      />
      <div
        style={{
          position: "absolute",
          left: `${fill * 100}%`,
          top: 3,
          width: 24,
          height: 24,
          marginLeft: -12,
          marginTop: -12,
          borderRadius: 12,
          background: C.blue,
          boxShadow: active ? `0 0 0 6px rgba(59,130,246,0.25), 0 0 24px ${C.blue}` : "none",
        }}
      />
    </div>
  </div>
);

export const LiveSolve: React.FC = () => {
  const frame = useCurrentFrame();
  const { fps } = useVideoConfig();

  const wire = useSpring(10, { damping: 40, stiffness: 50 });
  const load = spring({ frame: frame - LOAD_START, fps, config: SMOOTH, durationInFrames: 84 });
  const press = useSpring(LOAD_START - 6, BOUNCY);
  const converged = useSpring(LOAD_START + 92, BOUNCY);
  const moving = frame > LOAD_START && load < 0.995;

  const increment = Math.max(1, Math.min(6, Math.ceil(load * 6)));
  const sx = (i: number) => (i / NX) * MESH_W;
  const surfaceY = (i: number) => -nodeUy(i, NY) * EXAGGERATION * load;

  // Load arrows over the sleeper, x = 27.5 to 52.5 cm.
  const arrows = [11, 13, 15, 17, 19, 21];

  return (
    <AbsoluteFill style={{ padding: "96px 110px", gap: 54 }}>
      <div style={{ display: "flex", flexDirection: "column", gap: 18 }}>
        <Rise delay={0} distance={16}>
          <Label>Live simulation</Label>
        </Rise>
        <WordReveal
          text="Move a slider. A real solver runs."
          delay={4}
          stagger={3}
          style={{ fontFamily: SANS, fontWeight: 700, fontSize: 76, letterSpacing: "-0.03em", color: C.text }}
          wordStyle={(w) => (w === "real" ? { color: C.blue2 } : undefined)}
        />
      </div>

      <div style={{ display: "flex", gap: 44, alignItems: "flex-start" }}>
        <Rise delay={8} distance={50}>
          <Panel style={{ width: 520, padding: "34px 36px", display: "flex", flexDirection: "column", gap: 28 }}>
            <Label size={18}>◉ Parameters</Label>
            <Label size={16} color={C.amber}>
              Ballast (crushable cap)
            </Label>
            <Slider label="Young's modulus E" value="150 MPa" fill={0.24} />
            <Label size={16} color={C.purple}>
              Loading
            </Label>
            <Slider label="Pressure p" value={`${Math.round(300 * load)} kN/m`} fill={0.06 + 0.34 * load} active={moving} />
            <Slider label="Temperature ΔT" value={`+${Math.round(40 * load)} °C`} fill={0.1 + 0.52 * load} active={moving} />
            <Slider label="Mesh refinement" value="32 × 14" fill={0.5} />
            <div
              style={{
                marginTop: 6,
                height: 66,
                borderRadius: 12,
                background: `linear-gradient(90deg, ${C.blue}, #2563eb)`,
                display: "flex",
                alignItems: "center",
                justifyContent: "center",
                fontFamily: MONO,
                fontWeight: 500,
                fontSize: 22,
                letterSpacing: "0.16em",
                color: "white",
                transform: `scale(${1 - 0.06 * Math.sin(Math.PI * Math.min(1, press))})`,
                boxShadow: `0 0 ${30 * press}px rgba(59,130,246,0.55)`,
              }}
            >
              ▶ RUN SIMULATION
            </div>
          </Panel>
        </Rise>

        <Rise delay={14} distance={50} style={{ flex: 1 }}>
          <Panel style={{ padding: "30px 36px 28px", display: "flex", flexDirection: "column", gap: 22 }}>
            <div style={{ display: "flex", justifyContent: "space-between" }}>
              <Label size={18} upper={false}>
                Q4 MESH — VERTICAL DISPLACEMENT (µm)
              </Label>
              <Label size={16} color={C.muted}>
                deformation ×40
              </Label>
            </div>

            <div style={{ display: "flex", gap: 26, alignItems: "stretch", paddingTop: 92 }}>
              <div style={{ position: "relative", width: MESH_W, height: MESH_H }}>
                <MeshField
                  width={MESH_W}
                  height={MESH_H}
                  values={elementUy.map((v) => v * load)}
                  color={uyColor}
                  reveal={wire}
                  fillOpacity={interpolate(load, [0, 0.15], [0, 1], { extrapolateRight: "clamp" })}
                  lineOpacity={0.3}
                  nodeDy={(i, j) => nodeUy(i, j) * EXAGGERATION * load}
                />
                {arrows.map((i, k) => {
                  const a = spring({ frame: frame - LOAD_START + 8 - k * 2, fps, config: BOUNCY });
                  return (
                    <svg
                      key={i}
                      width="24"
                      height="70"
                      viewBox="0 0 24 70"
                      style={{
                        position: "absolute",
                        left: sx(i) - 12,
                        top: surfaceY(i) - 78 - interpolate(a, [0, 1], [40, 0]),
                        opacity: a,
                      }}
                    >
                      <line x1="12" y1="0" x2="12" y2="58" stroke={C.green} strokeWidth="3.5" />
                      <polygon points="3,52 21,52 12,68" fill={C.green} />
                    </svg>
                  );
                })}
                {[0, 4, 8, 12, 16, 20, 24, 28, 32].map((i) => (
                  <svg
                    key={i}
                    width="22"
                    height="18"
                    style={{ position: "absolute", left: sx(i) - 11, top: MESH_H + 2, opacity: wire }}
                  >
                    <polygon points="11,1 21,17 1,17" fill="none" stroke={C.amber} strokeWidth="2" />
                  </svg>
                ))}
              </div>

              <div style={{ display: "flex", gap: 12, opacity: interpolate(load, [0, 0.2], [0, 1], { extrapolateRight: "clamp" }) }}>
                <div style={{ width: 16, borderRadius: 4, background: gradientCss("rdylbu", "to top") }} />
                <div
                  style={{
                    display: "flex",
                    flexDirection: "column",
                    justifyContent: "space-between",
                    fontFamily: MONO,
                    fontSize: 17,
                    color: C.sub,
                  }}
                >
                  <span>+{num(uyMax)}</span>
                  <span>0</span>
                  <span>{num(uyMin)}</span>
                </div>
              </div>
            </div>

            <div
              style={{
                marginTop: 24,
                display: "flex",
                alignItems: "center",
                gap: 14,
                fontFamily: MONO,
                fontSize: 21,
                color: converged > 0.02 ? C.green : C.blue2,
                height: 30,
              }}
            >
              {converged > 0.02 ? (
                <span style={{ transform: `scale(${converged})`, transformOrigin: "left center", display: "inline-block" }}>
                  ✓ Converged — 8 Newton iterations per increment · 0.7 s solve
                </span>
              ) : frame > LOAD_START ? (
                <span>● Newton-Raphson — load increment {increment} / 6</span>
              ) : (
                <span style={{ color: C.muted }}>Q4 elements · 2×2 Gauss points · plane strain</span>
              )}
            </div>
          </Panel>
        </Rise>
      </div>
    </AbsoluteFill>
  );
};
