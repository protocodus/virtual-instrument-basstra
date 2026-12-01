"""Partials of single bass notes: frequencies, inharmonicity and decay.

For each note (IDMT-SMT-Bass naming: BS_b_EQ_e_FS_NO_<string 1-4>_<fret>.wav)
the partials are found near k f0 sqrt(1 + B k^2) on a long FFT, B fitted from
(f_k / k)^2 = f0^2 + f0^2 B k^2, and each partial's level tracked through a
200 ms Hann STFT (25 ms hop) from 100 ms after the onset until the player's
mute or the noise floor; its decay is the least-squares slope in dB/s.
Writes one JSON record per note.
"""
import json
import sys

import numpy as np
import soundfile as sf

OPEN = [41.2034, 55.0, 73.4162, 97.9989]


def parse(name):
    stem = name.rsplit('/', 1)[-1][:-4].split('_')
    return int(stem[1]), int(stem[3]), int(stem[-2]) - 1, int(stem[-1])


def onset_and_end(x, sr):
    hop = int(0.01 * sr)
    env = np.array([np.sqrt(np.mean(x[i:i + hop] ** 2)) + 1e-12 for i in range(0, len(x) - hop, hop)])
    db = 20 * np.log10(env)
    peak = db.max()
    on = int(np.argmax(db > peak - 20))
    # The mute: the first 10 ms frame after the peak that stands 12 dB under
    # the level 100 ms before it.
    end = len(db)
    for i in range(on + 100, len(db)):
        if db[i] < db[i - 10] - 12:
            end = i - 10
            break
    return on * hop, end * hop


def analyse(path, kmax_hz=5000.0):
    bass, eq, s, fret = parse(path)
    x, sr = sf.read(path)
    if x.ndim > 1:
        x = x.mean(axis=1)
    on, end = onset_and_end(x, sr)
    f_nom = OPEN[s] * 2 ** (fret / 12)
    a, b = on + int(0.1 * sr), min(end, on + int(2.5 * sr))
    seg = x[a:b] * np.hanning(b - a)
    nfft = 1 << 21
    spec = np.abs(np.fft.rfft(seg, nfft))
    freqs = np.fft.rfftfreq(nfft, 1 / sr)
    spec_db = 20 * np.log10(spec + 1e-12)
    floor = np.median(spec_db)

    def peak_near(f, tol):
        lo, hi = np.searchsorted(freqs, [f - tol, f + tol])
        if hi <= lo + 2:
            return None
        i = lo + int(np.argmax(spec[lo:hi]))
        if i <= 0 or i >= len(spec) - 1:
            return None
        y0, y1, y2 = spec_db[i - 1:i + 2]
        d = 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2) if (y0 - 2 * y1 + y2) != 0 else 0.0
        return freqs[i] + d * (freqs[1] - freqs[0]), y1 - floor

    # The file names' frets are not always the fret played: start from the
    # strongest peak within three semitones of the named note.
    lo, hi = np.searchsorted(freqs, [f_nom * 2 ** (-3 / 12), f_nom * 2 ** (3 / 12)])
    f0, B = float(freqs[lo + int(np.argmax(spec[lo:hi]))]), 0.0
    found = {}
    for kmax in (6, 12, 24, 48):
        found = {}
        for k in range(1, kmax + 1):
            guess = k * f0 * np.sqrt(1 + B * k * k)
            if guess > kmax_hz:
                break
            r = peak_near(guess, min(0.25 * f0, 0.01 * guess + 3.0))
            if r and r[1] > 25.0:
                found[k] = r
        ks = np.array(sorted(found))
        if len(ks) < 4:
            break
        fk = np.array([found[k][0] for k in ks])
        A = np.vstack([np.ones(len(ks)), ks.astype(float) ** 2]).T
        y = (fk / ks) ** 2
        w = np.array([found[k][1] for k in ks])
        coef, *_ = np.linalg.lstsq(A * w[:, None], y * w, rcond=None)
        if coef[0] <= 0:
            break
        f0 = float(np.sqrt(coef[0]))
        B = float(max(coef[1] / coef[0], 0.0))

    # Decay of each found partial.
    nw, hop = int(0.2 * sr), int(0.025 * sr)
    win = np.hanning(nw)
    starts = list(range(a, max(a + 1, b - nw), hop))
    nfft2 = 1 << 15
    fr2 = np.fft.rfftfreq(nfft2, 1 / sr)
    frames = np.array([20 * np.log10(np.abs(np.fft.rfft(x[i:i + nw] * win, nfft2)) + 1e-12) for i in starts])
    times = (np.array(starts) + nw / 2 - on) / sr
    noise = np.percentile(frames[:, (fr2 > 20) & (fr2 < 8000)], 20, axis=1)
    partials = []
    for k in sorted(found):
        fk = found[k][0]
        lo, hi = np.searchsorted(fr2, [fk - 0.3 * f0, fk + 0.3 * f0])
        lev = frames[:, lo:hi].max(axis=1)
        ok = lev > noise + 15
        # Keep the run from the start while the partial stands clear.
        n_ok = int(np.argmin(ok)) if not ok.all() else len(ok)
        if n_ok < 8:
            partials.append({'k': k, 'hz': fk, 'level0': float(lev[0]), 'decay': None})
            continue
        t, l = times[:n_ok], lev[:n_ok]
        slope, icept = np.polyfit(t, l, 1)
        resid = float(np.sqrt(np.mean((l - (slope * t + icept)) ** 2)))
        partials.append({'k': k, 'hz': fk, 'level0': float(icept), 'decay': float(slope),
                         'span': float(t[-1] - t[0]), 'resid': resid})
    played = int(round(12 * np.log2(f0 / OPEN[s])))
    return {'file': path.rsplit('/', 1)[-1], 'bass': bass, 'eq': eq, 'string': s, 'fret': played,
            'named_fret': fret,
            'f0': f0, 'nominal': f_nom, 'B': B, 'B_open': B / 2 ** (played / 6),
            'peak': float(np.abs(x).max()), 'seconds': (b - a) / sr, 'partials': partials}


if __name__ == '__main__':
    out = [analyse(p) for p in sys.argv[2:]]
    with open(sys.argv[1], 'w') as fh:
        json.dump(out, fh, indent=0)
