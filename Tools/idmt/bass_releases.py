"""How fast IDMT-SMT-Bass's finger-style notes stop when the player lets
them go (PS/FS, NO): the steepest fall of the 4 ms energy over 20 ms
(BasstraPerformerTests' testReleaseLift), searched over the note's last
second; by string and fret. Usage: bass_releases.py <dir> <bass> <eq>"""
import glob, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bass_techniques import load, onset, parse

root, bass, eq = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
rows = []
for p in sorted(glob.glob(os.path.join(root, 'PS/FS', 'BS_%d_EQ_%d_FS_NO_*.wav' % (bass, eq)))):
    _, _, _, _, s, fret = parse(p)
    x, sr = load(p)
    on = onset(x, sr)
    w = int(0.004 * sr)
    e = np.convolve(x * x, np.ones(w), 'valid')  # e[i] = energy of x[i:i+w]
    d = int(0.02 * sr)
    step = int(0.001 * sr)
    lo = on + int(0.3 * sr)
    idx = np.arange(lo, len(e) - d, step)
    if len(idx) == 0:
        continue
    fall = 10 * np.log10((e[idx] + 1e-20) / (e[idx + d] + 1e-20))
    # Only where the note still stands within 40 dB of its loudest, so the
    # floor's own flicker is not read as a release.
    peak = e[on:on + int(0.2 * sr)].max()
    ok = e[idx] > peak * 1e-4
    if not ok.any():
        continue
    rows.append((s, fret, fall[ok].max(), (idx[ok][np.argmax(fall[ok])] - on) / sr))
r = np.array(rows)
for s in range(4):
    m = r[r[:, 0] == s]
    print('string %d:' % s, ' '.join('%d:%.0f' % (f, v) for f, v in sorted(zip(m[:, 1], m[:, 2]))))
fr = r[r[:, 1] > 0]
op = r[r[:, 1] == 0]
print('fretted: median %.1f dB (10%% %.1f, 90%% %.1f) n=%d' % (np.median(fr[:, 2]), *np.percentile(fr[:, 2], [10, 90]), len(fr)))
print('open: ', ' '.join('%.1f' % v for v in op[:, 2]))
