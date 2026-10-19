import React from "react";
import { interpolate, spring, useCurrentFrame, useVideoConfig } from "remotion";
import { SMOOTH, SNAPPY } from "../theme";

type SpringConfig = Partial<{ damping: number; stiffness: number; mass: number }>;

// Spring progress from 0 to 1 starting at `delay`.
export const useSpring = (delay = 0, config: SpringConfig = SMOOTH, durationInFrames?: number) => {
  const frame = useCurrentFrame();
  const { fps } = useVideoConfig();
  return spring({ frame: frame - delay, fps, config, durationInFrames });
};

// Words rise from behind a mask, one after the other, with a short blur.
export const WordReveal: React.FC<{
  text: string;
  delay?: number;
  stagger?: number;
  style?: React.CSSProperties;
  wordStyle?: (word: string, index: number) => React.CSSProperties | undefined;
  config?: SpringConfig;
}> = ({ text, delay = 0, stagger = 3, style, wordStyle, config = SNAPPY }) => {
  const frame = useCurrentFrame();
  const { fps } = useVideoConfig();
  const words = text.split(" ");

  return (
    <div style={{ display: "flex", flexWrap: "wrap", columnGap: "0.26em", ...style }}>
      {words.map((word, i) => {
        const p = spring({ frame: frame - delay - i * stagger, fps, config });
        return (
          <span
            key={i}
            style={{ display: "inline-block", overflow: "hidden", paddingBottom: "0.12em", marginBottom: "-0.12em" }}
          >
            <span
              style={{
                display: "inline-block",
                transform: `translateY(${interpolate(p, [0, 1], [105, 0])}%)`,
                opacity: interpolate(p, [0, 0.4], [0, 1], { extrapolateRight: "clamp" }),
                filter: `blur(${interpolate(p, [0, 1], [6, 0])}px)`,
                ...wordStyle?.(word, i),
              }}
            >
              {word}
            </span>
          </span>
        );
      })}
    </div>
  );
};

// A block that springs up into place.
export const Rise: React.FC<{
  delay?: number;
  distance?: number;
  config?: SpringConfig;
  scaleFrom?: number;
  style?: React.CSSProperties;
  children: React.ReactNode;
}> = ({ delay = 0, distance = 40, config = SNAPPY, scaleFrom = 1, style, children }) => {
  const p = useSpring(delay, config);
  return (
    <div
      style={{
        transform: `translateY(${interpolate(p, [0, 1], [distance, 0])}px) scale(${interpolate(p, [0, 1], [scaleFrom, 1])})`,
        opacity: interpolate(p, [0, 0.5], [0, 1], { extrapolateRight: "clamp" }),
        ...style,
      }}
    >
      {children}
    </div>
  );
};
