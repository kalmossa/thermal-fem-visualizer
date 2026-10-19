import React from "react";
import { C, MONO } from "../theme";

export const BrowserFrame: React.FC<{
  width: number;
  height: number;
  url: string;
  children: React.ReactNode;
  style?: React.CSSProperties;
}> = ({ width, height, url, children, style }) => {
  const bar = 54;
  return (
    <div
      style={{
        width,
        height,
        borderRadius: 18,
        overflow: "hidden",
        background: "#0a1222",
        border: "1px solid rgba(148,163,184,0.18)",
        boxShadow: "0 50px 120px rgba(0,0,0,0.6), 0 0 0 1px rgba(255,255,255,0.03), 0 0 90px rgba(59,130,246,0.12)",
        display: "flex",
        flexDirection: "column",
        ...style,
      }}
    >
      <div
        style={{
          height: bar,
          flexShrink: 0,
          display: "flex",
          alignItems: "center",
          gap: 10,
          padding: "0 20px",
          background: "linear-gradient(#111b2e, #0d1627)",
          borderBottom: "1px solid rgba(148,163,184,0.12)",
        }}
      >
        {["#f87171", "#fbbf24", "#34d399"].map((c) => (
          <div key={c} style={{ width: 13, height: 13, borderRadius: 7, background: c, opacity: 0.85 }} />
        ))}
        <div
          style={{
            marginLeft: 24,
            flex: 1,
            maxWidth: 620,
            height: 32,
            borderRadius: 9,
            background: "rgba(6,13,26,0.8)",
            border: "1px solid rgba(148,163,184,0.12)",
            display: "flex",
            alignItems: "center",
            gap: 10,
            padding: "0 14px",
            fontFamily: MONO,
            fontSize: 16,
            color: C.sub,
          }}
        >
          <svg width="14" height="14" viewBox="0 0 24 24" fill="none" stroke={C.green} strokeWidth="2.4">
            <rect x="5" y="11" width="14" height="10" rx="2" />
            <path d="M8 11V7a4 4 0 0 1 8 0v4" />
          </svg>
          {url}
        </div>
      </div>
      <div style={{ position: "relative", flex: 1, overflow: "hidden" }}>{children}</div>
    </div>
  );
};
