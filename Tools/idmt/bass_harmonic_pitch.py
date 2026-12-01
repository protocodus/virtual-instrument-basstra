"""Pitch of IDMT-SMT-Bass's natural harmonics against the partial number
times the same bass's open string, read as BasstraPerformerTests'
testAllTonesTuned reads the model's harmonics: a Hann window's peak from
0.22 s after the onset for 0.40 s. The open string is the same bass and
EQ's plucked fret 0 (PS/FS), its peak from 1.2 s for 1.2 s. The sounding
partial is the loudest of 2 to 8 (bass_harmonic_fit's choice).
Usage: bass_harmonic_pitch.py <idmt dir>
"""
import glob
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bass_early_pitch import OPEN, load, onset, peak_hz  # noqa: E402
from bass_techniques import level  # noqa: E402


def main():
    root = sys.argv[1]
    opens = {}
    for p in glob.glob(os.path.join(root, 'PS/FS', '*_FS_NO_*_0.wav')):
        s = os.path.basename(p)[:-4].split('_')
        bass, eq, string = int(s[1]), int(s[3]), int(s[6]) - 1
        if 0 <= string < 4:
            x, sr = load(p)
            f = peak_hz(x[onset(x, sr):], sr, 1.2, 1.2, OPEN[string])
            if f is not None:
                opens[(bass, eq, string)] = f
    rows = []
    for p in sorted(glob.glob(os.path.join(root, 'ES/HA', '*.wav'))):
        s = os.path.basename(p)[:-4].split('_')
        bass, eq, string = int(s[1]), int(s[3]), int(s[6]) - 1
        if (bass, eq, string) not in opens:
            continue
        x, sr = load(p)
        if not np.abs(x).max() > 0:
            continue
        y = x[onset(x, sr):]
        f0 = opens[(bass, eq, string)]
        k = max(range(2, 9), key=lambda k: level(y, sr, 0.3, 0.6, k * f0) or -1e9)
        f = peak_hz(y, sr, 0.22, 0.40, k * f0)
        if f is not None:
            rows.append((bass, string, k, 1200 * np.log2(f / (k * f0))))
    r = np.array(rows)
    for k in range(2, 9):
        v = r[r[:, 2] == k]
        if len(v):
            print('partial %d: n=%d, cents over k x open: median %+.2f, 10-90%% %+.2f..%+.2f; by string %s' % (
                k, len(v), np.median(v[:, 3]), *np.percentile(v[:, 3], [10, 90]),
                ' '.join('%d:%+.1f' % (s, np.median(v[v[:, 1] == s, 3])) for s in range(4) if (v[:, 1] == s).any())))


if __name__ == '__main__':
    main()
