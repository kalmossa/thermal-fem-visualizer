# Presentation video

The 36-second tour shown at the top of the main README (`docs/demo.mp4`, preview
`docs/demo.gif`), made with [Remotion](https://www.remotion.dev/).

Nothing in it is drawn by hand. The mesh, the three fields and the settlement curves
come from the solver's own results — the offline dataset embedded in
`fem_visualizer.html` — and the app tour uses screenshots of the running interface.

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
npm run render     # out/demo.mp4, 1920×1080, 30 fps
npm run gif        # out/demo.gif from the MP4 (needs ffmpeg)
```

After a solver change, refresh what the video shows:

```bash
npm run data       # re-reads the dataset from ../fem_visualizer.html
npm run capture    # re-captures the interface; start `py app.py` first
```

Then copy `out/demo.mp4` and `out/demo.gif` over the ones in `../docs/`.

## Layout

```
src/Presentation.tsx   scene order, durations, spring transitions
src/scenes/            one file per scene
src/components/        mesh renderer, word reveal, browser frame, fade-through
src/data/fem.json      solver results (npm run data)
public/screens/        interface screenshots (npm run capture)
```
