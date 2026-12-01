"""Dead notes, palm mutes and harmonics of IDMT-SMT-Bass, read as the
performer tests read the model.

dead: octave-band decay (BasstraPerformerTests' bandDecay: 10 ms Hann frames
5 ms apart, the band's DFT bins summed, slope over 80 ms from the band's
loudest frame until it falls 30 dB).
mute: the fundamental's decay in the muted note (MU) less its decay in the
same note plucked open (FS NO), dB/s: a Hann window of four periods, 5 ms
hops, least squares from the loudest frame over the first 25 dB of fall
(at most 0.4 s) in the mute; 0.3 to 1.0 s after the onset open.
harm: the sounding partial over the string's fundamental, 0.3 to 0.9 s after
the onset (BasstraPerformerTests' testHarmonics).
Usage: bass_techniques.py <idmt dir> <bass> <eq>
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


def level(x, sr, start, length, f):
    a, n = int(start * sr), int(length * sr)
    seg = x[a:a + n]
    if len(seg) < n or n < 4:
        return None
    w = 0.5 - 0.5 * np.cos(2 * np.pi * (np.arange(n) + 0.5) / n)
    s = np.sum(seg * w * np.exp(-2j * np.pi * f * (a + np.arange(n)) / sr))
    return 20 * np.log10(abs(s) + 1e-30)


def band_decay(x, sr, hz):
    length, hop = 0.010, 0.005
    frames = []
    t = 0.0
    lo = np.ceil(hz / np.sqrt(2) * length) / length
    fs = np.arange(lo, hz * np.sqrt(2), 1 / length)
    while t + length <= len(x) / sr:
        tot = sum(10 ** (level(x, sr, t, length, f) / 10) for f in fs)
        frames.append(10 * np.log10(tot + 1e-30))
        t += hop
    frames = np.array(frames)
    peak = int(np.argmax(frames))
    ts, ys = [], []
    for i in range(peak, min(len(frames), peak + 17)):
        if frames[i] <= frames[peak] - 30:
            break
        ts.append(hop * (i - peak))
        ys.append(frames[i])
    if len(ts) < 3:
        return 0.0
    return -np.polyfit(ts, ys, 1)[0]


def parse(path):
    s = os.path.basename(path)[:-4].split('_')
    return int(s[1]), int(s[3]), s[4], s[5], int(s[6]) - 1, int(s[7])


def fundamental_decay(x, sr, f0, start, stop, fall):
    win = 4.0 / f0
    t, ts, ys = start, [], []
    while t + win <= min(stop, len(x) / sr):
        ts.append(t + win / 2)
        ys.append(level(x, sr, t, win, f0))
        t += 0.005
    ts, ys = np.array(ts), np.array(ys)
    if fall is not None:
        peak = int(np.argmax(ys))
        end = peak + int(np.argmax(ys[peak:] < ys[peak] - fall)) if (ys[peak:] < ys[peak] - fall).any() else len(ys)
        ts, ys = ts[peak:end], ys[peak:end]
    if len(ts) < 3:
        return None
    return -np.polyfit(ts, ys, 1)[0]


def main():
    root, bass, eq = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    tag = 'BS_%d_EQ_%d_' % (bass, eq)
    dead = []
    for p in sorted(glob.glob(os.path.join(root, 'ES/DN', tag + '*.wav'))):
        x, sr = load(p)
        on = onset(x, sr)
        y = x[on:on + int(0.15 * sr)]
        _, _, _, _, s, fret = parse(p)
        dead.append((s, fret, band_decay(y, sr, 500.0), band_decay(y, sr, 1000.0), band_decay(y, sr, 2000.0)))
    if dead:
        d = np.array(dead)
        print('dead notes', len(d), 'octave decay dB/s (min, 10%, median):')
        for k, hz in ((2, 500), (3, 1000), (4, 2000)):
            print('  %d Hz: %.0f %.0f %.0f' % (hz, d[:, k].min(), np.percentile(d[:, k], 10), np.median(d[:, k])))
    mutes = []
    for p in sorted(glob.glob(os.path.join(root, 'PS/MU', tag + '*.wav'))):
        _, _, _, _, s, fret = parse(p)
        q = os.path.join(root, 'PS/FS', tag + 'FS_NO_%d_%d.wav' % (s + 1, fret))
        if not os.path.exists(q):
            continue
        f0 = OPEN[s] * 2 ** (fret / 12)
        x, sr = load(p)
        on = onset(x, sr)
        mu = fundamental_decay(x[on:], sr, f0, 0.0, 0.4, 25.0)
        y, _ = load(q)
        on2 = onset(y, sr)
        fs = fundamental_decay(y[on2:], sr, f0, 0.3, 1.0, None)
        if mu is None or fs is None:
            continue
        mutes.append((s, fret, mu - fs))
    if mutes:
        m = np.array(mutes)
        print('mutes', len(m), 'added fundamental decay dB/s by string (median, 25-75%):')
        for s in range(4):
            v = m[m[:, 0] == s, 2]
            if len(v):
                print('  string %d: %.0f (%.0f-%.0f) n=%d' % (s, np.median(v), *np.percentile(v, [25, 75]), len(v)))
        print('  all: %.0f (%.0f-%.0f)' % (np.median(m[:, 2]), *np.percentile(m[:, 2], [25, 75])))
        for s in range(4):
            print('  string', s, ' '.join('%d:%.0f' % (f, a) for (t, f, a) in mutes if t == s))
    harm = []
    for p in sorted(glob.glob(os.path.join(root, 'ES/HA', tag + '*.wav'))):
        _, _, _, _, s, fret = parse(p)
        x, sr = load(p)
        on = onset(x, sr)
        base = OPEN[s]
        # IDMT's harmonics are natural ones at the named fret's node.
        k = {12: 2, 7: 3, 19: 3, 5: 4, 4: 5, 9: 5, 3: 6}.get(fret)
        if k is None:
            continue
        y = x[on:]
        h = level(y, sr, 0.3, 0.6, k * base)
        f = level(y, sr, 0.3, 0.6, base)
        if h is None or f is None:
            continue
        harm.append((s, fret, k, h - f))
    if harm:
        print('harmonics: partial over fundamental, dB')
        for (s, fret, k, d) in harm:
            print('  string %d fret %d partial %d: %+.1f' % (s, fret, k, d))


if __name__ == '__main__':
    main()
