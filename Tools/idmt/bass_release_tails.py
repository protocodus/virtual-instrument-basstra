"""How far IDMT-SMT-Bass's finger-style notes (PS/FS, NO) have fallen 50
and 100 ms after the player lets them go, by string, open and fretted: the
release is the steepest 20 ms fall of the 4 ms energy (bass_releases'
measure) more than 1 s after the onset; levels in 50 ms windows from 50 and
100 ms after it, dB re the 100 ms before it, each held to the file's floor
(its quietest 50 ms after the release) so the noise is not read as the
string. Usage: bass_release_tails.py <idmt dir>"""
import glob, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bass_techniques import load, onset, parse

rows = []
for p in sorted(glob.glob(os.path.join(sys.argv[1], 'PS/FS', 'BS_*_EQ_*_FS_NO_*.wav'))):
    b, eq, _, _, s, fret = parse(p)
    if s > 3:
        continue
    x, sr = load(p)
    on = onset(x, sr)
    w = int(0.004 * sr)
    e = np.convolve(x * x, np.ones(w), 'valid')
    d, step = int(0.02 * sr), int(0.001 * sr)
    idx = np.arange(on + int(1.0 * sr), len(e) - d, step)
    if len(idx) == 0:
        continue
    fall = 10 * np.log10((e[idx] + 1e-20) / (e[idx + d] + 1e-20))
    ok = e[idx] > e[on:on + int(0.2 * sr)].max() * 1e-4
    if not ok.any():
        continue
    r = idx[ok][np.argmax(fall[ok])]
    n = int(0.05 * sr)
    if r + int(0.15 * sr) > len(x):
        continue
    def lvl(a, k):
        seg = x[a:a + k]
        return 10 * np.log10(np.mean(seg * seg) + 1e-30)
    before = lvl(r - int(0.1 * sr), int(0.1 * sr))
    floor = min(lvl(a, n) for a in range(r, len(x) - n, n)) - before
    a50, a100 = lvl(r + n, n) - before, lvl(r + 2 * n, n) - before
    if a50 > -10:
        continue  # no release in the file
    rows.append((s, fret, fall[ok].max(), a50, a100, floor))
r = np.array(rows)
for s in range(4):
    for name, m in (('open', r[:, 1] == 0), ('fretted', r[:, 1] > 0)):
        v = r[(r[:, 0] == s) & m]
        if len(v):
            print('string %d %-7s fall %.1f, 50 ms %.0f, 100 ms %.0f, floor %.0f  n=%d'
                  % (s, name, *np.median(v[:, 2:], axis=0), len(v)))
