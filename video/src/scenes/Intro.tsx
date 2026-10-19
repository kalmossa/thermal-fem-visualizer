import { AbsoluteFill, interpolate, useCurrentFrame, useVideoConfig } from "remotion";
import { Label } from "../components/Label";
import { MeshField } from "../components/MeshField";
import { Rise, useSpring, WordReveal } from "../components/Reveal";
import { divergingMap } from "../colormaps";
import { elementUy, nodeUy, range } from "../data";
import { BOUNCY, C, SANS, SMOOTH } from "../theme";

const [uyMin, uyMax] = range(elementUy);
const uyColor = divergingMap(uyMin, uyMax);

export const Intro: React.FC = () => {
  const frame = useCurrentFrame();
  const { durationInFrames } = useVideoConfig();
  const line = useSpring(26, SMOOTH);
  const mesh = useSpring(4, { damping: 30, stiffness: 40 });
  const zoom = interpolate(frame, [0, durationInFrames], [1.06, 1]);

  return (
    <AbsoluteFill style={{ alignItems: "center", justifyContent: "center", transform: `scale(${zoom})` }}>
      {/* The real displacement field, huge and faint, as a texture behind the title. */}
      <div
        style={{
          position: "absolute",
          bottom: -250,
          opacity: interpolate(mesh, [0, 1], [0, 0.32]),
          transform: `translateY(${interpolate(mesh, [0, 1], [120, 0])}px) perspective(1200px) rotateX(64deg)`,
          maskImage: "linear-gradient(to bottom, transparent 0%, black 45%, black 70%, transparent 100%)",
        }}
      >
        <MeshField
          width={1700}
          height={744}
          values={elementUy}
          color={uyColor}
          reveal={mesh}
          lineOpacity={0.6}
          nodeDy={(i, j) => nodeUy(i, j) * 0.05 * mesh}
        />
      </div>

      <div style={{ display: "flex", flexDirection: "column", alignItems: "center", gap: 34 }}>
        <Rise delay={2} distance={20}>
          <div
            style={{
              display: "flex",
              alignItems: "center",
              gap: 14,
              padding: "12px 24px",
              borderRadius: 999,
              border: `1px solid ${C.border}`,
              background: "rgba(59,130,246,0.08)",
            }}
          >
            <div style={{ width: 10, height: 10, borderRadius: 5, background: C.green, boxShadow: `0 0 14px ${C.green}` }} />
            <Label size={19} color={C.sub}>
              Open source · Python · Finite elements
            </Label>
          </div>
        </Rise>

        <WordReveal
          text="Thermal FEM Visualizer"
          delay={10}
          stagger={5}
          config={BOUNCY}
          style={{
            fontFamily: SANS,
            fontWeight: 700,
            fontSize: 138,
            letterSpacing: "-0.035em",
            lineHeight: 1,
            color: C.text,
          }}
          wordStyle={(_, i) =>
            i === 1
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
            width: 520,
            height: 3,
            borderRadius: 2,
            background: `linear-gradient(90deg, transparent, ${C.blue}, ${C.green}, transparent)`,
            transform: `scaleX(${line})`,
          }}
        />

        <WordReveal
          text="Thermo-mechanical simulation of railway track beds — in your browser."
          delay={32}
          stagger={2}
          style={{
            fontFamily: SANS,
            fontSize: 40,
            color: C.sub,
            justifyContent: "center",
            maxWidth: 1700,
          }}
        />
      </div>
    </AbsoluteFill>
  );
};
