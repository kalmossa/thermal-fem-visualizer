"""Generates the voice-over lines into public/audio/voice/ and their durations
into src/audio/voice.json (the soundtrack uses them to duck the music).

Uses Microsoft's neural voices through edge-tts (network access needed):

    py -m pip install edge-tts
    py scripts/make_voice.py

Where each line plays is decided in src/Soundtrack.tsx, not here.
"""
import asyncio
import json
import subprocess
from pathlib import Path

import edge_tts

VOICE = "en-US-AndrewNeural"

LINES = {
    "intro": "Meet Thermal F.E.M. Visualizer.",
    "question": "Ballast, or concrete?",
    "solve": "Move a slider, and a real finite element solver runs.",
    "fields": "Displacement, stress, plasticity. Straight from the solver.",
    "bowl": "Ballast settles. Concrete barely notices.",
    "ratio": "Nine hundred times deeper.",
    "tour": "Compare materials, stack layers, bend sleepers. All on one page.",
    "proof": "And every bit of it is tested.",
    "outro": "Try it live.",
}

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "public" / "audio" / "voice"
DURATIONS = ROOT / "src" / "audio" / "voice.json"


# Leading/trailing silence trimmed, loudness evened out across lines.
TRIM = (
    "silenceremove=start_periods=1:start_threshold=-45dB,areverse,"
    "silenceremove=start_periods=1:start_threshold=-45dB,areverse,"
    "loudnorm=I=-16:TP=-1.5:LRA=11,aresample=48000"
)


async def synthesize(text: str, path: Path) -> None:
    # The service sometimes drops a request; a short retry is enough.
    for attempt in range(5):
        try:
            await edge_tts.Communicate(text, VOICE, rate="+4%").save(str(path))
            return
        except edge_tts.exceptions.NoAudioReceived:
            await asyncio.sleep(2 + 2 * attempt)
    raise SystemExit(f"no audio for: {text}")


def duration(path: Path) -> float:
    out = subprocess.run(
        ["ffprobe", "-v", "error", "-show_entries", "format=duration", "-of", "csv=p=0", str(path)],
        capture_output=True, text=True, check=True,
    )
    return round(float(out.stdout.strip()), 3)


async def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    DURATIONS.parent.mkdir(parents=True, exist_ok=True)
    durations = {}
    for key, text in LINES.items():
        raw = OUT / f"{key}.raw.mp3"
        path = OUT / f"{key}.mp3"
        await synthesize(text, raw)
        subprocess.run(
            ["ffmpeg", "-v", "error", "-y", "-i", str(raw), "-af", TRIM, "-q:a", "2", str(path)],
            check=True,
        )
        raw.unlink()
        durations[key] = duration(path)
        print(f"{key:9} {durations[key]:5.2f} s  {text}")
    DURATIONS.write_text(json.dumps(durations, indent=2) + "\n", encoding="utf-8")


asyncio.run(main())
