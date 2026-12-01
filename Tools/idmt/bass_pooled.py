"""Pooled over IDMT-SMT-Bass's three basses at EQ 1: dead-note octave decay
at 1 and 2 kHz, and the muted style's added fundamental decay, as
bass_techniques.py reads them."""
import glob, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bass_techniques import load, onset, parse, band_decay, fundamental_decay, OPEN

root = sys.argv[1]
dead, mutes = [], []
for bass in (1, 2, 3):
    tag = 'BS_%d_EQ_1_' % bass
    for p in sorted(glob.glob(os.path.join(root, 'ES/DN', tag + '*.wav'))):
        x, sr = load(p)
        on = onset(x, sr)
        y = x[on:on + int(0.15 * sr)]
        dead.append((band_decay(y, sr, 1000.0), band_decay(y, sr, 2000.0)))
    for p in sorted(glob.glob(os.path.join(root, 'PS/MU', tag + '*.wav'))):
        _, _, _, _, s, fret = parse(p)
        q = os.path.join(root, 'PS/FS', tag + 'FS_NO_%d_%d.wav' % (s + 1, fret))
        if not os.path.exists(q):
            continue
        f0 = OPEN[s] * 2 ** (fret / 12)
        x, sr = load(p)
        mu = fundamental_decay(x[onset(x, sr):], sr, f0, 0.0, 0.4, 25.0)
        y, _ = load(q)
        fs = fundamental_decay(y[onset(y, sr):], sr, f0, 0.3, 1.0, None)
        if mu is not None and fs is not None:
            mutes.append((s, fret, mu - fs))
d = np.array(dead)
d = d[(d[:, 0] > 0) & (d[:, 1] > 0)]
print('dead notes n=%d' % len(d))
for k, hz in ((0, 1000), (1, 2000)):
    print('  %d Hz: 10%% %.0f, 25%% %.0f, median %.0f, 90%% %.0f' % (hz, *np.percentile(d[:, k], [10, 25, 50, 90])))
m = np.array(mutes)
print('mutes n=%d: added fundamental decay 10%% %.1f, 25%% %.1f, median %.1f, 75%% %.1f, 90%% %.1f dB/s' % (len(m), *np.percentile(m[:, 2], [10, 25, 50, 75, 90])))
for fret in (0, 5, 12):
    v = m[m[:, 1] == fret, 2]
    print('  fret %d: median %.1f (%.1f-%.1f)' % (fret, np.median(v), v.min(), v.max()))
