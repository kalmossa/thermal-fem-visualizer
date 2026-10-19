import { AbsoluteFill, interpolate, useCurrentFrame, useVideoConfig } from "remotion";
import { C } from "../theme";

// One continuous backdrop under every scene: two slow-drifting glows and a
// faint mesh grid, so transitions slide over something that never cuts.
export const Background: React.FC = () => {
  const frame = useCurrentFrame();
  const { durationInFrames } = useVideoConfig();
  const t = frame / durationInFrames;

  const ax = interpolate(t, [0, 1], [18, 34]);
  const ay = interpolate(t, [0, 1], [12, 26]);
  const bx = interpolate(t, [0, 1], [86, 70]);
  const by = interpolate(t, [0, 1], [92, 74]);
  const gridShift = (frame * 0.35) % 80;

  return (
    <AbsoluteFill style={{ backgroundColor: C.bg }}>
      <AbsoluteFill
        style={{
          background: [
            `radial-gradient(1100px 760px at ${ax}% ${ay}%, rgba(59,130,246,0.20), transparent 70%)`,
            `radial-gradient(900px 700px at ${bx}% ${by}%, rgba(52,211,153,0.11), transparent 70%)`,
            `radial-gradient(1400px 900px at 50% 120%, rgba(167,139,250,0.08), transparent 70%)`,
          ].join(", "),
        }}
      />
      <AbsoluteFill
        style={{
          backgroundImage:
            "linear-gradient(rgba(148,163,184,0.055) 1px, transparent 1px), linear-gradient(90deg, rgba(148,163,184,0.055) 1px, transparent 1px)",
          backgroundSize: "80px 80px",
          backgroundPosition: `${gridShift}px ${gridShift}px`,
          maskImage: "radial-gradient(ellipse 75% 70% at 50% 50%, black 30%, transparent 100%)",
        }}
      />
      <AbsoluteFill
        style={{
          background: "radial-gradient(ellipse at center, transparent 55%, rgba(2,6,14,0.75) 100%)",
        }}
      />
    </AbsoluteFill>
  );
};
