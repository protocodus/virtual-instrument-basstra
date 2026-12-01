"""Attack pitch of IDMT-SMT-Bass's plucked and muted notes against the same
note's settled pitch, read as BasstraPerformerTests' testAllTonesTuned reads
the model: a Hann window's peak near the fretted note.
  palm: the muted note (PS/MU) from 8 ms after the onset for 8 periods, at
        least 80 ms;
  open: the plucked note (PS/FS) from 50 ms for 100 ms;
  early: the plucked note from 0.35 s for 0.45 s;
each in cents against the plucked note's peak from 1.2 s for 1.2 s.
Usage: bass_attack_pitch.py <idmt dir>
"""
import glob
import os
import sys

import numpy as np
import soundfile as sf

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bass_early_pitch import OPEN, load, onset, peak_hz  # noqa: E402


def main():
    root = sys.argv[1]
    rows = []
    for p in sorted(glob.glob(os.path.join(root, 'PS/FS', '*.wav'))):
        s = os.path.basename(p)[:-4].split('_')
        bass, eq, string, fret = int(s[1]), int(s[3]), int(s[6]) - 1, int(s[7])
        if not 0 <= string < 4:
            continue
        hz = OPEN[string] * 2 ** (fret / 12)
        x, sr = load(p)
        y = x[onset(x, sr):]
        late = peak_hz(y, sr, 1.2, 1.2, hz)
        if late is None:
            continue
        cents = lambda f: None if f is None else 1200 * np.log2(f / late)
        row = [bass, eq, string, fret, cents(peak_hz(y, sr, 0.05, 0.10, hz)), cents(peak_hz(y, sr, 0.35, 0.45, hz)), None]
        q = os.path.join(root, 'PS/MU', os.path.basename(p).replace('FS_NO', 'MU_NO'))
        if os.path.exists(q):
            m, _ = load(q)
            z = m[onset(m, sr):]
            row[6] = cents(peak_hz(z, sr, 0.008, max(0.08, 8 / hz), hz))
        rows.append(row)
    for k, name in ((4, 'open 50 ms'), (5, 'early 0.35 s'), (6, 'palm 8 ms')):
        v = np.array([(r[2], r[3], r[k]) for r in rows if r[k] is not None])
        a = abs(v[:, 2])
        print('%s: n=%d, |cents| median %.2f, 75%% %.2f, 90%% %.2f, max %.2f' % (name, len(v), np.median(a), *np.percentile(a, [75, 90]), a.max()))
        for string in range(4):
            w = v[v[:, 0] == string]
            print('   string %d: ' % string + ' '.join('%d:%+.1f' % (f, np.median(w[w[:, 1] == f, 2])) for f in range(13) if (w[:, 1] == f).any()))


if __name__ == '__main__':
    main()
