"""Synthesises the sound effects and the music bed into public/audio/.

Everything is generated from numpy, so there is nothing to license:

    py scripts/make_audio.py

The music follows the video's timeline (seconds, from src/Presentation.tsx):
pad alone over the intro and the question, beat from the live simulation on,
a two-bar build that lands on the "900×" reveal at 19.8 s, and a final chord
under the outro. At 109 BPM one bar lasts 2.2 s, which puts the live
simulation (6.6 s) and the reveal (19.8 s) exactly on bar lines.
"""
import wave
from pathlib import Path

import numpy as np
from scipy import signal

SR = 48000
ROOT = Path(__file__).resolve().parent.parent
SFX = ROOT / "public" / "audio" / "sfx"
MUSIC = ROOT / "public" / "audio" / "music.wav"

BAR = 2.2
BEAT = BAR / 4
LENGTH = 36.6
BEAT_IN = 3 * BAR      # 6.6 s, live simulation
HATS_IN = 6 * BAR      # 13.2 s, fields
BUILD = (8 * BAR, 9 * BAR)  # 17.6 to 19.8 s: drums out, then the reveal
BEAT_OUT = 15 * BAR    # 33.0 s, outro

rng = np.random.default_rng(7)


def t(dur):
    return np.arange(int(dur * SR)) / SR


def stereo(x, pan=0.0):
    """Mono to stereo with an equal-power pan in [-1, 1]."""
    a = (pan + 1) * np.pi / 4
    return np.stack([x * np.cos(a), x * np.sin(a)], axis=1)


def normalize(x, peak=0.9):
    return x / (np.max(np.abs(x)) + 1e-12) * peak


def write(path, x):
    x = np.asarray(x, dtype=np.float64)
    if x.ndim == 1:
        x = stereo(x)
    path.parent.mkdir(parents=True, exist_ok=True)
    data = (np.clip(x, -1, 1) * 32767).astype("<i2")
    with wave.open(str(path), "wb") as w:
        w.setnchannels(2)
        w.setsampwidth(2)
        w.setframerate(SR)
        w.writeframes(data.tobytes())
    print(f"{path.relative_to(ROOT)}  {len(x) / SR:.2f} s")


def lowpass(x, f, order=2):
    return signal.sosfilt(signal.butter(order, f, "low", fs=SR, output="sos"), x, axis=0)


def highpass(x, f, order=2):
    return signal.sosfilt(signal.butter(order, f, "high", fs=SR, output="sos"), x, axis=0)


def sweep_band(x, freqs, width=0.5, block=256):
    """Band-pass whose centre follows `freqs` (one value per sample)."""
    out = np.zeros_like(x)
    zi = np.zeros(4)
    for s in range(0, len(x), block):
        f = freqs[min(len(x) - 1, s + block // 2)]
        lo, hi = f * (1 - width / 2), min(f * (1 + width / 2), SR / 2.2)
        b, a = signal.butter(2, [lo, hi], "band", fs=SR)
        out[s:s + block], zi = signal.lfilter(b, a, x[s:s + block], zi=zi)
    return out


def reverb(x, seconds=1.8, wet=0.3):
    """Convolution with a decaying-noise impulse response, decorrelated per channel."""
    n = int(seconds * SR)
    env = np.exp(-np.arange(n) / (0.32 * SR))
    ir = np.stack([lowpass(rng.standard_normal(n) * env, 6000) for _ in range(2)], axis=1)
    ir /= np.sqrt(np.sum(ir**2, axis=0))
    if x.ndim == 1:
        x = stereo(x)
    tail = np.stack([signal.fftconvolve(x[:, c], ir[:, c]) for c in range(2)], axis=1)
    tail = np.vstack([tail, np.zeros((len(x) + n - len(tail), 2))])
    dry = np.vstack([x, np.zeros((n, 2))])
    return dry * (1 - wet) + tail * wet


def midi(m):
    return 440.0 * 2 ** ((m - 69) / 12)


# ---------------------------------------------------------------- effects

def whoosh(dur=0.7, f_lo=350, f_hi=2600, pan_from=0.7, pan_to=-0.7):
    tt = t(dur)
    shape = np.sin(np.pi * tt / dur) ** 1.6
    freqs = f_lo + (f_hi - f_lo) * shape
    x = sweep_band(rng.standard_normal(len(tt)), freqs, width=0.9) * shape
    pan = np.linspace(pan_from, pan_to, len(tt))
    a = (pan + 1) * np.pi / 4
    return normalize(np.stack([x * np.cos(a), x * np.sin(a)], axis=1), 0.8)


def pop():
    tt = t(0.16)
    f = 280 + 620 * np.exp(-tt / 0.018)
    x = np.sin(2 * np.pi * np.cumsum(f) / SR) * np.exp(-tt / 0.045)
    x[: int(0.003 * SR)] += highpass(rng.standard_normal(int(0.003 * SR)), 3000) * 0.4
    return normalize(x, 0.8)


def click():
    tt = t(0.06)
    x = np.sin(2 * np.pi * 2900 * tt) * np.exp(-tt / 0.008)
    x[: int(0.002 * SR)] += highpass(rng.standard_normal(int(0.002 * SR)), 4000)
    return normalize(lowpass(x, 9000), 0.7)


def tick():
    tt = t(0.08)
    x = (np.sin(2 * np.pi * 1760 * tt) + 0.3 * np.sin(2 * np.pi * 3520 * tt)) * np.exp(-tt / 0.018)
    return normalize(x, 0.6)


def bell(freq, dur=1.4, decay=0.45):
    tt = t(dur)
    partials = [(1, 1.0), (2.0, 0.35), (3.01, 0.18), (4.2, 0.08), (5.43, 0.04)]
    return sum(a * np.sin(2 * np.pi * freq * r * tt) * np.exp(-tt * r / decay) for r, a in partials) * (
        1 - np.exp(-tt / 0.002)
    )


def chime():
    # Success arpeggio: A5, C#6, E6.
    out = np.zeros(int(1.6 * SR))
    for k, m in enumerate((81, 85, 88)):
        s = int(k * 0.07 * SR)
        b = bell(midi(m), 1.6 - k * 0.07, 0.5)
        out[s:s + len(b)] += b * (1 - 0.15 * k)
    return normalize(reverb(out, 1.4, 0.25), 0.8)


def shimmer():
    out = np.zeros(int(2.4 * SR))
    for m in (76, 79, 83, 86, 88, 91):  # Cmaj9 high
        s = int(rng.uniform(0, 0.45) * SR)
        b = bell(midi(m), 2.4 - s / SR, 0.7) * rng.uniform(0.5, 1)
        out[s:s + len(b)] += b
    return normalize(reverb(highpass(out, 500), 2.2, 0.45), 0.7)


def impact():
    tt = t(1.8)
    f = 38 + 70 * np.exp(-tt / 0.06)
    body = np.sin(2 * np.pi * np.cumsum(f) / SR) * np.exp(-tt / 0.55)
    noise = lowpass(rng.standard_normal(len(tt)), 900) * np.exp(-tt / 0.09) * 0.5
    x = np.tanh(1.6 * (body + noise))
    return normalize(reverb(x, 2.0, 0.3), 0.9)


def riser(dur=2.2):
    tt = t(dur)
    shape = (tt / dur) ** 2.2
    freqs = 300 * (6000 / 300) ** (tt / dur)
    noise = sweep_band(rng.standard_normal(len(tt)), freqs, width=0.6) * shape
    tone = np.sin(2 * np.pi * np.cumsum(200 * 4 ** (tt / dur)) / SR) * shape * 0.25
    x = noise + tone
    x[-int(0.01 * SR):] *= np.linspace(1, 0, int(0.01 * SR))
    return normalize(stereo(x), 0.7)


def charge(dur=2.9):
    """Rising tone under the load ramp of the live simulation."""
    tt = t(dur)
    f = 110 * 3 ** (tt / dur)
    ph = 2 * np.pi * np.cumsum(f) / SR
    x = sum(np.sin(h * ph) / h for h in range(1, 7))
    x = lowpass(x, 1400) * (0.25 + 0.75 * (tt / dur)) * (1 + 0.15 * np.sin(2 * np.pi * 7 * tt))
    x *= np.minimum(1, tt / 0.15) * np.minimum(1, (dur - tt) / 0.12)
    return normalize(stereo(x), 0.7)


# ------------------------------------------------------------------ music

CHORDS = [  # (start bar, length in bars, root midi, pad notes)
    (0, 2, 45, [57, 60, 64, 67, 71]),   # Am9
    (2, 2, 41, [53, 57, 60, 64, 69]),   # Fmaj7
    (4, 2, 48, [55, 60, 64, 67, 74]),   # Cadd9
    (6, 2, 43, [55, 59, 62, 67, 71]),   # G6
    (8, 2, 45, [57, 60, 64, 67, 71]),   # Am9 (build)
    (10, 2, 41, [53, 57, 60, 64, 69]),  # Fmaj7
    (12, 2, 48, [55, 60, 64, 67, 74]),  # Cadd9
    (14, 1, 43, [55, 59, 62, 67, 71]),  # G6
    (15, 2, 48, [52, 55, 60, 64, 71]),  # Cmaj7, final
]


def pad_tone(freq, dur):
    tt = t(dur)
    out = np.zeros((len(tt), 2))
    for ch, cents in enumerate((-7, 7)):
        for c in (0, cents):
            f = freq * 2 ** (c / 1200)
            ph0 = rng.uniform(0, 2 * np.pi)
            for h in range(1, 9):
                if f * h > 7000:
                    break
                out[:, ch] += np.sin(2 * np.pi * f * h * tt + ph0 * h) / h
    return out


def music():
    n = int(LENGTH * SR)
    pad = np.zeros((n, 2))
    arp = np.zeros((n, 2))
    bass = np.zeros(n)
    kick = np.zeros(n)
    hats = np.zeros(n)

    def place(buf, x, start):
        s = int(start * SR)
        e = min(n, s + len(x))
        if s < n:
            buf[s:e] += x[: e - s]

    def drums_on(time):
        return BEAT_IN <= time < BEAT_OUT and not (BUILD[0] <= time < BUILD[1])

    for bar, bars, root, notes in CHORDS:
        start, dur = bar * BAR, bars * BAR
        last = bar == CHORDS[-1][0]
        ring = dur + (LENGTH - (start + dur) if last else 1.6)
        tt = t(ring)
        env = np.minimum(1, tt / (0.12 if bar else 1.2))
        env *= np.where(tt < dur, 1, np.exp(-(tt - dur) / (0.9 if last else 0.5)))
        for m in notes:
            place(pad, pad_tone(midi(m), ring) * env[:, None] / len(notes), start)

        # Bass: root on every beat once the beat is in, pumping after each kick.
        for k in range(bars * 4):
            time = start + k * BEAT
            if drums_on(time):
                tb = t(BEAT)
                b = np.sin(2 * np.pi * midi(root - 12) * tb) + 0.25 * np.sin(4 * np.pi * midi(root - 12) * tb)
                place(bass, b * (1 - 0.85 * np.exp(-tb / 0.09)) * np.exp(-tb / 0.6), time)

        # Arpeggio: eighth notes over the chord, an octave up.
        order = [0, 2, 4, 3, 1, 3, 2, 4]
        for k in range(bars * 8):
            time = start + k * BEAT / 2
            if time < BEAT_IN or time >= BEAT_OUT:
                continue
            tn = t(0.5)
            f = midi(notes[order[k % 8]] + 12)
            x = (np.sin(2 * np.pi * f * tn) + np.sin(6 * np.pi * f * tn) / 9) * np.exp(-tn / 0.11)
            x *= np.minimum(1, tn / 0.004)
            place(arp, stereo(x, 0.35 if k % 2 else -0.35), time)

    # Kick on the beat, closed hat on the off-beat.
    for k in range(int(LENGTH / BEAT)):
        time = k * BEAT
        if drums_on(time):
            tk = t(0.38)
            f = 46 + 90 * np.exp(-tk / 0.035)
            place(kick, np.sin(2 * np.pi * np.cumsum(f) / SR) * np.exp(-tk / 0.16), time)
        off = time + BEAT / 2
        if HATS_IN <= off < BEAT_OUT - BAR and drums_on(off):
            th = t(0.06)
            place(hats, highpass(rng.standard_normal(len(th)), 7000) * np.exp(-th / 0.014), off)

    # Pad and arpeggio duck a little under the kick.
    side = np.ones(n)
    for k in range(int(LENGTH / BEAT)):
        time = k * BEAT
        if drums_on(time):
            s = int(time * SR)
            tb = t(BEAT)
            e = min(n, s + len(tb))
            side[s:e] = np.minimum(side[s:e], (1 - 0.3 * np.exp(-tb / 0.14))[: e - s])

    # Dotted-eighth ping-pong echo on the arpeggio.
    echo = np.zeros_like(arp)
    d = int(0.75 * BEAT * SR)
    for r in range(1, 6):
        shifted = np.zeros_like(arp)
        shifted[d * r:] = arp[: n - d * r]
        if r % 2:
            shifted = shifted[:, ::-1]
        echo += shifted * 0.38**r
    arp = lowpass(arp + echo, 5000)

    pad = lowpass(pad, 1700) * side[:, None]
    space = reverb(pad * 0.55 + arp * 0.2, 2.2, 0.35)[:n]
    mix = space + stereo(bass) * 0.32 + stereo(kick) * 0.55 + stereo(hats) * 0.06
    mix *= np.minimum(1, t(LENGTH) / 0.8)[:, None]
    return np.tanh(1.2 * normalize(mix, 0.85)) * 0.9


if __name__ == "__main__":
    write(SFX / "whoosh.wav", whoosh())
    write(SFX / "whoosh-soft.wav", whoosh(0.5, 250, 1400, -0.3, 0.3) * 0.8)
    write(SFX / "pop.wav", pop())
    write(SFX / "click.wav", click())
    write(SFX / "tick.wav", tick())
    write(SFX / "chime.wav", chime())
    write(SFX / "shimmer.wav", shimmer())
    write(SFX / "impact.wav", impact())
    write(SFX / "riser.wav", riser())
    write(SFX / "charge.wav", charge())
    write(MUSIC, music())
