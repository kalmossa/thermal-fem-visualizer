import React from "react";
import { AbsoluteFill, Sequence } from "remotion";
import { springTiming, TransitionSeries } from "@remotion/transitions";
import { slide } from "@remotion/transitions/slide";
import { Background } from "./components/Background";
import { fadeThrough } from "./components/fadeThrough";
import { Bowl } from "./scenes/Bowl";
import { Fields } from "./scenes/Fields";
import { Intro } from "./scenes/Intro";
import { LiveSolve } from "./scenes/LiveSolve";
import { Outro } from "./scenes/Outro";
import { Proof } from "./scenes/Proof";
import { Question } from "./scenes/Question";
import { Tour, TOUR_SEGMENT } from "./scenes/Tour";

const TRANSITION = 18;
const timing = springTiming({ config: { damping: 200 }, durationInFrames: TRANSITION });

// A scene entered through a fade only becomes visible halfway through the
// transition, so its own animations wait that long instead of playing unseen.
const FADE_HOLD = 8;

type Enter = { transition: (key: string) => React.ReactNode; hold: number };
const through: Enter = {
  transition: (key) => <TransitionSeries.Transition key={key} presentation={fadeThrough()} timing={timing} />,
  hold: FADE_HOLD,
};
const slideIn = (direction: "from-right" | "from-bottom"): Enter => ({
  transition: (key) => <TransitionSeries.Transition key={key} presentation={slide({ direction })} timing={timing} />,
  hold: 0,
});

const SCENES: { component: React.FC; duration: number; enter?: Enter }[] = [
  { component: Intro, duration: 110 },
  { component: Question, duration: 124, enter: through },
  { component: LiveSolve, duration: 200, enter: slideIn("from-right") },
  { component: Fields, duration: 128, enter: through },
  { component: Bowl, duration: 180, enter: slideIn("from-bottom") },
  { component: Tour, duration: TOUR_SEGMENT * 4 + 62, enter: slideIn("from-right") },
  { component: Proof, duration: 104, enter: through },
  { component: Outro, duration: 128, enter: through },
];

export const DURATION =
  SCENES.reduce((total, s) => total + s.duration, 0) - (SCENES.length - 1) * TRANSITION;

export const Presentation: React.FC = () => (
  <AbsoluteFill>
    <Background />
    <TransitionSeries>
      {SCENES.flatMap(({ component: Scene, duration, enter }, k) => [
        ...(enter ? [enter.transition(`t${k}`)] : []),
        <TransitionSeries.Sequence key={`s${k}`} durationInFrames={duration}>
          <Sequence from={enter?.hold ?? 0}>
            <Scene />
          </Sequence>
        </TransitionSeries.Sequence>,
      ])}
    </TransitionSeries>
  </AbsoluteFill>
);
