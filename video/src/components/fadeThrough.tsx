import React from "react";
import { AbsoluteFill, interpolate } from "remotion";
import type { TransitionPresentation, TransitionPresentationComponentProps } from "@remotion/transitions";

type Props = Record<string, never>;

const clamp = { extrapolateLeft: "clamp", extrapolateRight: "clamp" } as const;

// The outgoing scene blurs and recedes before the incoming one appears, so two
// headlines are never on screen at once (a plain cross-fade overlaps them).
const FadeThrough: React.FC<TransitionPresentationComponentProps<Props>> = ({
  children,
  presentationDirection,
  presentationProgress: p,
}) => {
  const style: React.CSSProperties =
    presentationDirection === "exiting"
      ? {
          opacity: interpolate(p, [0, 0.5], [1, 0], clamp),
          transform: `scale(${interpolate(p, [0, 0.5], [1, 0.95], clamp)})`,
          filter: `blur(${interpolate(p, [0, 0.5], [0, 12], clamp)}px)`,
        }
      : {
          opacity: interpolate(p, [0.4, 0.9], [0, 1], clamp),
          transform: `scale(${interpolate(p, [0.4, 1], [1.03, 1], clamp)})`,
        };
  return <AbsoluteFill style={style}>{children}</AbsoluteFill>;
};

export const fadeThrough = (): TransitionPresentation<Props> => ({ component: FadeThrough, props: {} });
