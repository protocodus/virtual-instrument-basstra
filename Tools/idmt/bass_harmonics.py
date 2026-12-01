"""IDMT-SMT-Bass harmonics (ES/HA): the files are numbered, not named by fret,
so each one's sounding partial is the strongest of 2 to 8 over the open
string's fundamental, 0.3 to 0.9 s after the onset; prints that partial over
the fundamental, dB, by partial. Usage: bass_harmonics.py <dir> <bass> <eq>"""
import glob, os, sys
import numpy as np, soundfile as sf
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bass_techniques import load, onset, level, parse, OPEN

root, bass, eq = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
rows = []
for p in sorted(glob.glob(os.path.join(root, 'ES/HA', 'BS_%d_EQ_%d_*.wav' % (bass, eq)))):
    _, _, _, _, s, idx = parse(p)
    x, sr = load(p)
    on = onset(x, sr)
    y = x[on:]
    # The open string's own pitch on this bass: the strongest line within
    # a semitone of nominal.
    f0 = OPEN[s]
    cands = np.linspace(f0 * 2 ** (-1 / 12), f0 * 2 ** (1 / 12), 41)
    # refine on the partials' spacing: pick k f0 maxima
    best = None
    for k in range(2, 9):
        fs = cands * k
        lv = [level(y, sr, 0.3, 0.6, f) for f in fs]
        i = int(np.argmax(lv))
        if best is None or lv[i] > best[1]:
            best = (k, lv[i], fs[i] / k)
    k, lk, base = best
    lf = level(y, sr, 0.3, 0.6, base)
    rows.append((s, idx, k, lk - lf))
by = {}
for s, idx, k, d in rows:
    by.setdefault(k, []).append(d)
for k in sorted(by):
    v = np.array(by[k])
    print('partial %d: n=%d median %+.1f dB (min %+.1f, max %+.1f)' % (k, len(v), np.median(v), v.min(), v.max()))
v = np.array([r[3] for r in rows])
print('all: n=%d median %+.1f, 10%% %+.1f, 90%% %+.1f' % (len(v), np.median(v), *np.percentile(v, [10, 90])))
