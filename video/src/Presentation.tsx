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
import { Tour } from "./scenes/Tour";
import { Soundtrack } from "./Soundtrack";
import { type Enter, holdOf, type SceneId, TIMELINE, TRANSITION } from "./timeline";

export { DURATION } from "./timeline";

const SCENES: Record<SceneId, React.FC> = {
  intro: Intro,
  question: Question,
  solve: LiveSolve,
  fields: Fields,
  bowl: Bowl,
  tour: Tour,
  proof: Proof,
  outro: Outro,
};

const timing = springTiming({ config: { damping: 200 }, durationInFrames: TRANSITION });

const transition = (enter: Enter, key: string) =>
  enter === "fade" ? (
    <TransitionSeries.Transition key={key} presentation={fadeThrough()} timing={timing} />
  ) : (
    <TransitionSeries.Transition
      key={key}
      presentation={slide({ direction: enter === "slide-right" ? "from-right" : "from-bottom" })}
      timing={timing}
    />
  );

export const Presentation: React.FC = () => (
  <AbsoluteFill>
    <Background />
    <TransitionSeries>
      {TIMELINE.flatMap(({ id, duration, enter }) => {
        const Scene = SCENES[id];
        return [
          ...(enter ? [transition(enter, `t-${id}`)] : []),
          <TransitionSeries.Sequence key={id} durationInFrames={duration}>
            <Sequence from={holdOf(enter)}>
              <Scene />
            </Sequence>
          </TransitionSeries.Sequence>,
        ];
      })}
    </TransitionSeries>
    <Soundtrack />
  </AbsoluteFill>
);
