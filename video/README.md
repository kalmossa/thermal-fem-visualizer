# Presentation video

The 36-second tour shown at the top of the main README (`docs/demo.mp4`, preview
`docs/demo.gif`), made with [Remotion](https://www.remotion.dev/).

Nothing in it is drawn by hand. The mesh, the three fields and the settlement curves
come from the solver's own results — the offline dataset embedded in
`fem_visualizer.html` — and the app tour uses screenshots of the running interface.

## Sound

- **Voice-over** — nine short lines, Microsoft's neural voice *Andrew* through
  [edge-tts](https://github.com/rany2/edge-tts). The MP3s are committed in
  `public/audio/voice/`, so rendering does not need the network.
- **Sound effects and music** — synthesised from scratch by `scripts/make_audio.py`
  (numpy/scipy): whooshes, pops, a UI click, a success chime, a riser and an impact on
  the "900×", over a 109 BPM pad whose bar lines fall on the scene changes. Nothing to
  license. The WAVs are regenerated before every `dev` and `render`.
- **Mix** — `src/Soundtrack.tsx` places every cue on the frame its animation uses and
  ducks the music under the voice. `MUSIC_VOLUME` there sets the bed level.

| Scene | What it shows |
|---|---|
| Intro | title over the real displacement field |
| Ballast or concrete? | the question the tool answers |
| Live simulation | 32×14 Q4 mesh deforming as load and temperature ramp up |
| Fields | displacement, von Mises stress, plastic strain |
| Result | mechanical bowl, 2133 µm against 2.36 µm |
| Inside the app | simulation, materials, layered profiles, sleeper bending, PCM |
| Tested | 144 tests, 0.7 s solve, 8 materials, EN/FR |
| Outro | live demo URL and repository |

## Commands

```bash
npm install
npm run dev        # Remotion Studio, live preview
npm run render     # out/demo.mp4, 1920×1080, 30 fps, with sound
npm run gif        # out/demo.gif from the MP4, silent preview (needs ffmpeg)
```

Rendering regenerates the effects and the music with `py scripts/make_audio.py`
(Python with numpy and scipy, as for the solver). To change a voice line, edit
`LINES` in `scripts/make_voice.py`, then:

```bash
py -m pip install edge-tts
npm run voice      # new MP3s and their durations in src/audio/voice.json
```

After a solver change, refresh what the video shows:

```bash
npm run data       # re-reads the dataset from ../fem_visualizer.html
npm run capture    # re-captures the interface; start `py app.py` first
```

Then copy `out/demo.mp4` and `out/demo.gif` over the ones in `../docs/`.

## Layout

```
src/timeline.ts        scene order and durations, shared by picture and sound
src/Presentation.tsx   scenes and spring transitions
src/Soundtrack.tsx     voice, effects and music cues, ducking
src/scenes/            one file per scene
src/components/        mesh renderer, word reveal, browser frame, fade-through
src/data/fem.json      solver results (npm run data)
public/screens/        interface screenshots (npm run capture)
public/audio/          voice lines (committed), effects and music (generated)
scripts/               data extraction, captures, voice, audio synthesis
```
