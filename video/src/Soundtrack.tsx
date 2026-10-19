import React from "react";
import { Audio, interpolate, Sequence, staticFile } from "remotion";
import voice from "./audio/voice.json";
import { RATIO_AT } from "./scenes/Bowl";
import { LOAD_START } from "./scenes/LiveSolve";
import { TOUR_SEGMENT } from "./scenes/Tour";
import { CONTENT_START, DURATION, SCENE_START, type SceneId, TIMELINE } from "./timeline";
import { FPS } from "./theme";

// Voice lines and sound effects, placed on the frames their animations use.
// Files come from scripts/make_voice.py and scripts/make_audio.py.

const at = (scene: SceneId, frame: number) => CONTENT_START[scene] + frame;

type Line = keyof typeof voice;
const VOICE: { line: Line; from: number }[] = [
  { line: "intro", from: at("intro", 13) },
  { line: "question", from: at("question", 4) },
  { line: "solve", from: at("solve", 9) },
  { line: "fields", from: at("fields", 2) },
  { line: "bowl", from: at("bowl", 10) },
  { line: "ratio", from: at("bowl", RATIO_AT + 2) },
  { line: "tour", from: at("tour", 32) },
  { line: "proof", from: at("proof", 6) },
  { line: "outro", from: at("outro", 6) },
];

type Sfx = "whoosh" | "whoosh-soft" | "pop" | "click" | "tick" | "chime" | "shimmer" | "impact" | "riser" | "charge";
const SFX: { sound: Sfx; from: number; volume: number }[] = [
  { sound: "shimmer", from: at("intro", 8), volume: 0.35 },
  ...TIMELINE.slice(1).map(({ id, enter }) =>
    enter === "fade"
      ? { sound: "whoosh-soft" as const, from: SCENE_START[id], volume: 0.32 }
      : { sound: "whoosh" as const, from: SCENE_START[id], volume: 0.4 },
  ),
  { sound: "whoosh-soft", from: at("question", 13), volume: 0.28 },
  { sound: "pop", from: at("question", 32), volume: 0.35 },
  { sound: "click", from: at("solve", LOAD_START - 6), volume: 0.55 },
  { sound: "charge", from: at("solve", LOAD_START), volume: 0.2 },
  { sound: "chime", from: at("solve", LOAD_START + 92), volume: 0.4 },
  ...[8, 14, 20].map((d) => ({ sound: "pop" as const, from: at("fields", d + 3), volume: 0.32 })),
  { sound: "whoosh-soft", from: at("bowl", 26), volume: 0.22 },
  { sound: "riser", from: at("bowl", RATIO_AT - 66), volume: 0.28 },
  { sound: "impact", from: at("bowl", RATIO_AT), volume: 0.6 },
  ...[1, 2, 3, 4].map((k) => ({ sound: "tick" as const, from: at("tour", k * TOUR_SEGMENT), volume: 0.3 })),
  ...[0, 1, 2, 3].map((k) => ({ sound: "pop" as const, from: at("proof", 13 + k * 5), volume: 0.28 })),
  { sound: "shimmer", from: at("outro", 0), volume: 0.3 },
  { sound: "pop", from: at("outro", 19), volume: 0.4 },
];

const MUSIC_VOLUME = 0.3;
const DUCK = 0.55; // music drops by this fraction under the voice
const DUCK_RAMP = 8;

const clamp01 = (v: number) => Math.min(1, Math.max(0, v));

// 1 while a line is spoken, ramping in and out over DUCK_RAMP frames.
const speaking = (f: number) =>
  Math.max(
    0,
    ...VOICE.map(({ line, from }) => {
      const end = from + voice[line] * FPS;
      return Math.min(clamp01((f - from + DUCK_RAMP) / DUCK_RAMP), clamp01((end + DUCK_RAMP - f) / DUCK_RAMP));
    }),
  );

const musicVolume = (f: number) =>
  MUSIC_VOLUME *
  (1 - DUCK * speaking(f)) *
  interpolate(f, [0, 6, DURATION - 30, DURATION], [0, 1, 1, 0], { extrapolateLeft: "clamp", extrapolateRight: "clamp" });

export const Soundtrack: React.FC = () => (
  <>
    <Audio src={staticFile("audio/music.wav")} volume={musicVolume} />
    {VOICE.map(({ line, from }) => (
      <Sequence key={`voice-${line}`} name={`voice: ${line}`} from={from} layout="none">
        <Audio src={staticFile(`audio/voice/${line}.mp3`)} />
      </Sequence>
    ))}
    {SFX.map(({ sound, from, volume }, k) => (
      <Sequence key={`sfx-${k}`} name={`sfx: ${sound}`} from={from} layout="none">
        <Audio src={staticFile(`audio/sfx/${sound}.wav`)} volume={volume} />
      </Sequence>
    ))}
  </>
);
