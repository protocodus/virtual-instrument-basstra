"""Dead notes of IDMT-SMT-Bass at the low end: each partial 1 to 4 of the
open string, decay in dB/s from its loudest frame over its first 20 dB of
fall (at most 0.3 s), a Hann window of four periods of the fundamental, 5 ms
hops. Usage: bass_dead_low.py <idmt dir> <eq>
"""
import glob
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bass_techniques import OPEN, load, onset, level  # noqa: E402


def decay(x, sr, f, win, fall, stop):
    t, ts, ys = 0.0, [], []
    while t + win <= min(stop, len(x) / sr):
        ts.append(t + win / 2)
        ys.append(level(x, sr, t, win, f))
        t += 0.005
    ts, ys = np.array(ts), np.array(ys)
    peak = int(np.argmax(ys))
    below = ys[peak:] < ys[peak] - fall
    end = peak + int(np.argmax(below)) if below.any() else len(ys)
    if end - peak < 3:
        return None
    return -np.polyfit(ts[peak:end], ys[peak:end], 1)[0]


def main():
    root, eq = sys.argv[1], int(sys.argv[2])
    rows = []
    for p in sorted(glob.glob(os.path.join(root, 'ES/DN', 'BS_*_EQ_%d_*.wav' % eq))):
        s = os.path.basename(p)[:-4].split('_')
        bass, string, pos = int(s[1]), int(s[6]) - 1, int(s[7])
        x, sr = load(p)
        on = onset(x, sr)
        y = x[on:]
        f0 = OPEN[string]
        win = 4.0 / f0
        d = [decay(y, sr, k * f0, win, 20.0, 0.3) for k in (1, 2, 3, 4)]
        rows.append((bass, string, pos, d))
    for k in range(4):
        print('partial %d:' % (k + 1))
        for string in range(4):
            v = [r[3][k] for r in rows if r[1] == string and r[3][k] is not None]
            if v:
                print('  string %d: median %.0f (25-75%% %.0f-%.0f) n=%d' % (string, np.median(v), *np.percentile(v, [25, 75]), len(v)))
        v = [r[3][k] for r in rows if r[3][k] is not None]
        print('  all: median %.0f, 10%% %.0f, 25%% %.0f, 75%% %.0f' % (np.median(v), *np.percentile(v, [10, 25, 75])))


if __name__ == '__main__':
    main()
