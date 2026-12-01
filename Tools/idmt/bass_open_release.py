"""How IDMT-SMT-Bass's open strings stop when the player lets them go
(PS/FS, NO, fret 0): the release is the steepest 20 ms fall of the 4 ms
energy (bass_releases' measure); levels 50 ms windows after it, dB re the
100 ms before it, and the file's floor (its quietest 50 ms after the
release). Usage: bass_open_release.py <idmt dir>"""
import glob, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bass_techniques import load, onset, parse

root = sys.argv[1]
for p in sorted(glob.glob(os.path.join(root, 'PS/FS', 'BS_*_EQ_*_FS_NO_*_0.wav'))):
    b, eq, _, _, s, fret = parse(p)
    x, sr = load(p)
    on = onset(x, sr)
    w = int(0.004 * sr)
    e = np.convolve(x * x, np.ones(w), 'valid')
    d, step = int(0.02 * sr), int(0.001 * sr)
    idx = np.arange(on + int(0.3 * sr), len(e) - d, step)
    fall = 10 * np.log10((e[idx] + 1e-20) / (e[idx + d] + 1e-20))
    ok = e[idx] > e[on:on + int(0.2 * sr)].max() * 1e-4
    r = idx[ok][np.argmax(fall[ok])]
    def lvl(a, n):
        seg = x[a:a + n]
        return 10 * np.log10(np.mean(seg * seg) + 1e-30)
    before = lvl(r - int(0.1 * sr), int(0.1 * sr))
    n = int(0.05 * sr)
    after = [lvl(r + int(t * sr), n) - before for t in (0.0, 0.05, 0.1, 0.2, 0.3, 0.5) if r + int(t * sr) + n <= len(x)]
    floor = min(lvl(a, n) for a in range(r, len(x) - n, n)) - before
    print('bass %d eq %d string %d: fall %.1f, release at %.2f s of %.2f; after:' % (b, eq, s, fall[ok].max(), (r - on) / sr, (len(x) - on) / sr),
          ' '.join('%.0f' % v for v in after), 'floor %.0f' % floor)
