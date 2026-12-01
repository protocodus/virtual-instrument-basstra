"""The finger's brush as IDMT-SMT-Bass's finger-style notes (PS/FS, NO,
fretted) are let go: energy from 2 to 8 kHz in the 30 ms from 5 ms before
the release (bass_release_tails' steepest fall), over the same band's in the
100 ms before that and in the file's quietest 50 ms after it (its floor),
and over the whole note's level in those 100 ms, dB.
Usage: bass_release_brush.py <dir> [bass pattern]"""
import glob, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bass_techniques import load, onset, parse


def band(seg, sr, lo=2000.0, hi=8000.0):
    w = np.hanning(len(seg))
    f = np.fft.rfftfreq(len(seg), 1 / sr)
    p = np.abs(np.fft.rfft(seg * w)) ** 2 / np.sum(w * w)
    return 10 * np.log10(np.sum(p[(f >= lo) & (f < hi)]) + 1e-30)


pat = sys.argv[2] if len(sys.argv) > 2 else 'BS_[123]'
rows = []
for p in sorted(glob.glob(os.path.join(sys.argv[1], 'PS/FS', pat + '_EQ_*_FS_NO_*.wav'))):
    b, eq, _, _, s, fret = parse(p)
    if s > 3 or fret == 0:
        continue
    x, sr = load(p)
    on = onset(x, sr)
    w = int(0.004 * sr)
    e = np.convolve(x * x, np.ones(w), 'valid')
    d, step = int(0.02 * sr), int(0.001 * sr)
    idx = np.arange(on + int(0.5 * sr), len(e) - d, step)
    if len(idx) == 0:
        continue
    fall = 10 * np.log10((e[idx] + 1e-20) / (e[idx + d] + 1e-20))
    ok = e[idx] > e[on:on + int(0.2 * sr)].max() * 1e-4
    if not ok.any():
        continue
    r = idx[ok][np.argmax(fall[ok])]
    n30, n100, n50 = int(0.03 * sr), int(0.1 * sr), int(0.05 * sr)
    if r + int(0.1 * sr) > len(x) or r - n100 - int(0.005 * sr) < on:
        continue
    a = r - int(0.005 * sr)
    burst = band(x[a:a + n30], sr) - 10 * np.log10(n30)
    before = band(x[a - n100:a], sr) - 10 * np.log10(n100)
    floor = min(band(x[k:k + n50], sr) - 10 * np.log10(n50) for k in range(r + n30, len(x) - n50, n50 // 2))
    whole = 10 * np.log10(np.mean(x[a - n100:a] ** 2) + 1e-30)
    rows.append((s, burst - before, burst - floor, burst - whole, floor - whole))
r = np.array(rows)
for s in range(4):
    v = r[r[:, 0] == s]
    print('string %d: 2-8 kHz at the release over before %+.1f, over the floor %+.1f, re the note %+.1f (floor re the note %+.1f) dB (n=%d)'
          % (s, np.median(v[:, 1]), np.median(v[:, 2]), np.median(v[:, 3]), np.median(v[:, 4]), len(v)))
print('all: over before %+.1f (25-75%% %+.1f %+.1f), over the floor %+.1f' % (np.median(r[:, 1]), *np.percentile(r[:, 1], [25, 75]), np.median(r[:, 2])))
