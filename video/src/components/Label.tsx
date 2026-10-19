import React from "react";
import { C, MONO } from "../theme";

// The app's section-title style: small spaced-out mono capitals.
// `upper={false}` keeps units such as µm and kN/m as written: CSS uppercasing
// would turn µ into a Greek capital Mu.
export const Label: React.FC<{
  children: React.ReactNode;
  color?: string;
  size?: number;
  upper?: boolean;
  style?: React.CSSProperties;
}> = ({ children, color = C.blue2, size = 20, upper = true, style }) => (
  <div
    style={{
      fontFamily: MONO,
      fontSize: size,
      letterSpacing: "0.22em",
      textTransform: upper ? "uppercase" : "none",
      color,
      ...style,
    }}
  >
    {children}
  </div>
);

export const Panel: React.FC<{ children: React.ReactNode; style?: React.CSSProperties }> = ({ children, style }) => (
  <div
    style={{
      background: C.panel,
      border: `1px solid ${C.border}`,
      borderRadius: 22,
      boxShadow: "0 30px 80px rgba(0,0,0,0.45), inset 0 1px 0 rgba(255,255,255,0.04)",
      ...style,
    }}
  >
    {children}
  </div>
);
