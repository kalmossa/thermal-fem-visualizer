import { TOUR_SEGMENT } from "./scenes/Tour";

// Scene order and lengths, shared by the picture (Presentation.tsx) and the
// sound (Soundtrack.tsx) so the two cannot drift apart.
export const TRANSITION = 18;

// A scene entered through a fade only becomes visible halfway through the
// transition, so its own animations wait that long instead of playing unseen.
export const FADE_HOLD = 8;

export type SceneId = "intro" | "question" | "solve" | "fields" | "bowl" | "tour" | "proof" | "outro";
export type Enter = "fade" | "slide-right" | "slide-bottom";

export const TIMELINE: { id: SceneId; duration: number; enter?: Enter }[] = [
  { id: "intro", duration: 110 },
  { id: "question", duration: 124, enter: "fade" },
  { id: "solve", duration: 200, enter: "slide-right" },
  { id: "fields", duration: 128, enter: "fade" },
  { id: "bowl", duration: 180, enter: "slide-bottom" },
  { id: "tour", duration: TOUR_SEGMENT * 4 + 62, enter: "slide-right" },
  { id: "proof", duration: 104, enter: "fade" },
  { id: "outro", duration: 128, enter: "fade" },
];

export const holdOf = (enter?: Enter) => (enter === "fade" ? FADE_HOLD : 0);

export const DURATION = TIMELINE.reduce((total, s) => total + s.duration, 0) - (TIMELINE.length - 1) * TRANSITION;

// Frame where each scene's transition begins, and where its own frame 0 falls.
export const SCENE_START = {} as Record<SceneId, number>;
export const CONTENT_START = {} as Record<SceneId, number>;
TIMELINE.reduce((start, s) => {
  SCENE_START[s.id] = start;
  CONTENT_START[s.id] = start + holdOf(s.enter);
  return start + s.duration - TRANSITION;
}, 0);
