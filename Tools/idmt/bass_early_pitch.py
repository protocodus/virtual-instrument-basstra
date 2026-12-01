"""Early against settled pitch of IDMT-SMT-Bass's plucked notes, read as
BasstraPerformerTests' testAllTonesTuned reads the model: a Hann window's
peak near the fretted note from 0.35 s after the onset for 0.45 s, against
the same peak from 1.2 s for 1.2 s. Prints cents early less settled, by
string and fret, for each bass and EQ, and pooled.
Usage: bass_early_pitch.py <idmt dir>
"""
import glob
import os
import sys

import numpy as np
import soundfile as sf

OPEN = [41.2034, 55.0, 73.4162, 97.9989]


def load(path):
    x, sr = sf.read(path)
    if x.ndim > 1:
        x = x.mean(axis=1)
    return x, sr


def onset(x, sr):
    hop = int(0.001 * sr)
    env = np.array([np.sqrt(np.mean(x[i:i + hop] ** 2)) + 1e-12 for i in range(0, len(x) - hop, hop)])
    db = 20 * np.log10(env)
    return int(np.argmax(db > db.max() - 20)) * hop


def peak_hz(x, sr, start, length, hz):
    a, n = int(start * sr), int(length * sr)
    seg = x[a:a + n]
    if len(seg) < n:
        return None
    w = np.hanning(n)
    t = (a + np.arange(n)) / sr

    def mag(f):
        return abs(np.sum(seg * w * np.exp(-2j * np.pi * f * t)))
    cs = np.linspace(-60, 60, 121)
    m = [mag(hz * 2 ** (c / 1200)) for c in cs]
    c0 = cs[int(np.argmax(m))]
    lo, hi = c0 - 1, c0 + 1
    for _ in range(30):
        u, v = lo + 0.382 * (hi - lo), lo + 0.618 * (hi - lo)
        if mag(hz * 2 ** (u / 1200)) < mag(hz * 2 ** (v / 1200)):
            lo = u
        else:
            hi = v
    return hz * 2 ** (0.5 * (lo + hi) / 1200)


def main():
    root = sys.argv[1]
    rows = []
    for p in sorted(glob.glob(os.path.join(root, 'PS/FS', '*.wav'))):
        s = os.path.basename(p)[:-4].split('_')
        bass, eq, string, fret = int(s[1]), int(s[3]), int(s[6]) - 1, int(s[7])
        x, sr = load(p)
        y = x[onset(x, sr):]
        if not 0 <= string < 4:
            continue
        hz = OPEN[string] * 2 ** (fret / 12)
        late = peak_hz(y, sr, 1.2, 1.2, hz)
        early = peak_hz(y, sr, 0.35, 0.45, hz)
        if late is None or early is None:
            continue
        rows.append((bass, eq, string, fret, 1200 * np.log2(early / late)))
    r = np.array(rows)
    for string in range(4):
        print('string %d, early less settled by fret (median over basses and EQs; per bass):' % string)
        for fret in range(13):
            v = r[(r[:, 2] == string) & (r[:, 3] == fret)]
            if len(v):
                per = ' '.join('%+.1f' % np.median(v[v[:, 0] == b, 4]) for b in (1, 2, 3) if (v[:, 0] == b).any())
                print('  fret %2d: %+.2f  [%s]' % (fret, np.median(v[:, 4]), per))
    print('all notes: median %+.2f, |.| 90%% %.2f, max %.2f' % (np.median(r[:, 4]), np.percentile(abs(r[:, 4]), 90), abs(r[:, 4]).max()))


if __name__ == '__main__':
    main()
