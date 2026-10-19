import React from "react";
import { Composition } from "remotion";
import { DURATION, Presentation } from "./Presentation";
import { FPS, HEIGHT, WIDTH } from "./theme";

export const RemotionRoot: React.FC = () => (
  <Composition
    id="Presentation"
    component={Presentation}
    durationInFrames={DURATION}
    fps={FPS}
    width={WIDTH}
    height={HEIGHT}
  />
);
