import React from "react";
import { NX, NY } from "../data";
import type { Colormap } from "../colormaps";

const clamp01 = (v: number) => Math.min(1, Math.max(0, v));

// The Q4 mesh drawn element by element. Colours come from an element field;
// nodes can be displaced to show the deformed shape.
export const MeshField: React.FC<{
  width: number;
  height: number;
  values: number[];
  color: Colormap;
  // 0 → nothing, 1 → every row shown; rows sweep in from the top surface down.
  reveal?: number;
  fillOpacity?: number;
  lineOpacity?: number;
  // Upward displacement of node (i, j) in pixels.
  nodeDy?: (i: number, j: number) => number;
  style?: React.CSSProperties;
}> = ({ width, height, values, color, reveal = 1, fillOpacity = 1, lineOpacity = 0.35, nodeDy, style }) => {
  const px = (i: number) => (i / NX) * width;
  const py = (i: number, j: number) => height - (j / NY) * height - (nodeDy ? nodeDy(i, j) : 0);

  const cells: React.ReactNode[] = [];
  for (let j = 0; j < NY; j++) {
    const fromTop = NY - 1 - j;
    const rowT = clamp01((reveal * (NY + 5) - fromTop) / 5);
    if (rowT <= 0) continue;
    for (let i = 0; i < NX; i++) {
      const e = j * NX + i;
      const pts = [
        [px(i), py(i, j)],
        [px(i + 1), py(i + 1, j)],
        [px(i + 1), py(i + 1, j + 1)],
        [px(i), py(i, j + 1)],
      ]
        .map((p) => p.map((v) => v.toFixed(1)).join(","))
        .join(" ");
      cells.push(
        <polygon
          key={e}
          points={pts}
          fill={color(values[e])}
          fillOpacity={fillOpacity * rowT}
          stroke={`rgba(226,232,240,${lineOpacity * rowT})`}
          strokeWidth={1}
          strokeLinejoin="round"
        />,
      );
    }
  }

  return (
    <svg width={width} height={height} viewBox={`0 0 ${width} ${height}`} style={{ overflow: "visible", ...style }}>
      {cells}
    </svg>
  );
};
