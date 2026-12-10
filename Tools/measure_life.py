"""How much a bass note moves that no note asks for, on recordings and on
the model, by one protocol: the measure the Life control's default is fitted
to (BasstraPerformer.cpp, skinDragShare; BassString.cpp, skinCornerHz).

  python3 -I Tools/measure_life.py recordings <training-set>
  python3 -I Tools/measure_life.py model <RenderBasstra> <work-dir> [--life X]

<training-set> is the owner's folder holding RickenbackerBass/,
"MDM Jazz Bass v1.0/" and "Low Fat Bass - Clean - Free Edition/", fetched for
analysis and never committed. The model renders the open and fretted notes
28 to 62 at velocities 64 and 90, fingerstyle, each held 4 s, into
<work-dir>, which belongs outside the checkout. Needs NumPy, SciPy and
soundfile.

Each note is taken from its onset (the first 2 ms frame within 30 dB of its
loudest), at 48 kHz:

  noise    between the partials (spectral peaks 6 dB proud, +-0.3 f0 about
           each), the share of 0.8-2 kHz and of 2-4 kHz, dB, in the note's
           first 100 ms and from 50 to 150 ms; notes 38 to 50 only, where
           every set has them, so that the partials stand apart
  crackle  2-6 kHz (4th-order Butterworth) in 1 ms frames from 3 to 300 ms,
           dB less its 21 ms running median, RMS (dB): 9 to 11 dB is a click
           at every period with nothing between them
  hiss     between the partials (+-0.15 f0 about each), 60 Hz-4 kHz, from
           0.3 to 1.0 s, on the partials (dB)
  wobble   partials 1-8 in a 4096-point Hann STFT (10 ms hop) from 0.3 to
           3.0 s, until 35 dB under the partial's start: each one's dB track
           less its straight line, RMS, the median over partials (dB)
  wander   partial 2's frequency (parabolic peak, 16384-point Hann, 20 ms
           hop) from 0.3 to 3.0 s less its straight line, RMS (cents)

Each set prints the median over its notes.
"""
import io
import os
import re
import struct
import subprocess
import sys
import zipfile

import numpy as np
import soundfile as sf
from scipy import signal

SR = 48000
NOTES = [28, 31, 33, 35, 38, 40, 43, 45, 47, 50, 52, 55, 57, 59, 62]
NOISE_NOTES = range(38, 51)


def load(x, sr):
    return signal.resample_poly(x, SR, sr) if sr != SR else x


def from_onset(x):
    hop = int(0.002 * SR)
    n = (len(x) // hop) * hop
    db = 20 * np.log10(np.sqrt(np.mean(x[:n].reshape(-1, hop) ** 2, axis=1)) + 1e-12)
    return x[int(np.argmax(db > db.max() - 30)) * hop:]


def f0_of(note):
    return 440.0 * 2 ** ((note - 69) / 12)


def partial_peaks(spec, freqs, f0, count):
    """Peak bins of partials 1..count, following the string's stretch."""
    peaks, ratio = [], 1.0
    for k in range(1, count + 1):
        target = k * f0 * ratio
        sel = np.where((freqs > target * 0.96) & (freqs < target * 1.04))[0]
        if len(sel) == 0:
            break
        b = sel[np.argmax(spec[sel])]
        peaks.append(b)
        ratio = freqs[b] / (k * f0)
    return peaks


def noise(x, f0, a, b, lo, hi):
    seg = x[int(a * SR):int(b * SR)]
    n = 1 << 17
    p = np.abs(np.fft.rfft(seg * np.hanning(len(seg)), n)) ** 2
    f = np.fft.rfftfreq(n, 1 / SR)
    idx = np.where((f >= lo) & (f <= hi))[0]
    df = f[1] - f[0]
    pk = signal.find_peaks(10 * np.log10(p[idx] + 1e-30), distance=max(1, int(0.6 * f0 / df)), prominence=6)[0]
    near = np.zeros(len(idx), bool)
    w = int(0.3 * f0 / df)
    for k in pk:
        near[max(0, k - w):k + w + 1] = True
    return 10 * np.log10(p[idx][~near].sum() / p[idx].sum() + 1e-12)


CRACKLE_BAND = signal.butter(4, [2000, 6000], btype='band', fs=SR, output='sos')


def crackle(x):
    y = signal.sosfilt(CRACKLE_BAND, x[:int(0.32 * SR)])
    hop = int(0.001 * SR)
    m = len(y) // hop
    e = 20 * np.log10(np.sqrt(np.mean(y[:m * hop].reshape(m, hop) ** 2, axis=1)) + 1e-12)
    return float(np.sqrt(np.mean((e[3:300] - signal.medfilt(e, 21)[3:300]) ** 2)))


def hiss(x, f0):
    seg = x[int(0.3 * SR):int(1.0 * SR)]
    if len(seg) < int(0.6 * SR):
        return np.nan
    p = np.abs(np.fft.rfft(seg * np.hanning(len(seg)))) ** 2
    f = np.fft.rfftfreq(len(seg), 1 / SR)
    band = (f >= 60) & (f <= 4000)
    near = np.zeros_like(band)
    for b in partial_peaks(np.sqrt(p), f, f0, int(4000 / f0)):
        near |= np.abs(f - f[b]) < 0.15 * f0
    return float(10 * np.log10(p[band & ~near].sum() / p[band & near].sum()))


def residual(tt, track):
    return float(np.sqrt(np.mean((track - np.polyval(np.polyfit(tt, track, 1), tt)) ** 2)))


def wobble(x, f0):
    if len(x) < int(1.5 * SR):
        return np.nan
    f, t, z = signal.stft(x, SR, window='hann', nperseg=4096, noverlap=4096 - int(0.01 * SR),
                          boundary=None, padded=False)
    mag = np.abs(z)
    keep = (t >= 0.3) & (t <= 3.0)
    out = []
    for b in partial_peaks(mag[:, keep].mean(axis=1), f, f0, 8):
        tr = 20 * np.log10(mag[max(b - 1, 0):b + 2, :].max(axis=0) + 1e-12)[keep]
        good = tr > tr[:5].mean() - 35
        if good.sum() >= 40:
            out.append(residual(t[keep][good], tr[good]))
    return float(np.median(out)) if out else np.nan


def wander(x, f0):
    if len(x) < int(1.5 * SR):
        return np.nan
    n = 16384
    f, t, z = signal.stft(x, SR, window='hann', nperseg=n, noverlap=n - int(0.02 * SR),
                          boundary=None, padded=False)
    keep = (t >= 0.3) & (t <= 3.0)
    peaks = partial_peaks(np.abs(z)[:, keep].mean(axis=1), f, f0, 2)
    if keep.sum() < 20 or len(peaks) < 2:
        return np.nan
    mag = np.log(np.abs(z) + 1e-12)
    fr = []
    for j in np.where(keep)[0]:
        col = mag[:, j]
        b = peaks[1] - 3 + np.argmax(col[peaks[1] - 3:peaks[1] + 4])
        a, c, e = col[b - 1], col[b], col[b + 1]
        fr.append((b + 0.5 * (a - e) / (a - 2 * c + e)) * (f[1] - f[0]))
    fr = np.array(fr)
    return residual(t[keep], 1200 * np.log2(fr / np.median(fr)))


def measure(x, note):
    x = from_onset(x)
    f0 = f0_of(note)
    row = dict(crackle=crackle(x), hiss=hiss(x, f0), wobble=wobble(x, f0), wander=wander(x, f0))
    if note in NOISE_NOTES:
        row.update(mid=noise(x, f0, 0.0, 0.1, 800, 2000), mid_later=noise(x, f0, 0.05, 0.15, 800, 2000),
                   high=noise(x, f0, 0.0, 0.1, 2000, 4000))
    return row


def report(label, rows):
    def med(k):
        v = [r[k] for r in rows if k in r]
        return np.nanmedian(v) if v else np.nan
    print(f'{label:22s} noise 0.8-2k {med("mid"):6.1f} (50-150 ms {med("mid_later"):6.1f})  2-4k {med("high"):6.1f}'
          f'  crackle {med("crackle"):4.1f}  hiss {med("hiss"):6.1f}  wobble {med("wobble"):4.2f}'
          f'  wander {med("wander"):4.2f}c  n={len(rows)}')


NAMES = ['C', 'C#', 'D', 'D#', 'E', 'F', 'F#', 'G', 'G#', 'A', 'A#', 'B']


def recordings(root):
    folder = os.path.join(root, 'RickenbackerBass', 'SFZ')
    for layer in ('Rick-C', 'Rick-D'):
        text = open(os.path.join(folder, layer + '.sfz')).read()
        rows = []
        for sample, centre in re.findall(r'sample=(.*?)\n.*?pitch_keycenter=(\d+)', text, re.S):
            x, sr = sf.read(os.path.join(folder, sample.strip()), always_2d=True)
            rows.append(measure(load(x[:, 0], sr), int(centre) - 12))  # the neck pickup's channel
        report(layer + ' neck', rows)
    folder = os.path.join(root, 'MDM Jazz Bass v1.0', 'Samples MDMJB Sustain')
    rows = []
    for name in sorted(os.listdir(folder)):
        m = re.match(r'MDMJB Sus ([A-G]#?)(\d) 062\.wav$', name)
        if m:
            x, sr = sf.read(os.path.join(folder, name), always_2d=True)
            rows.append(measure(load(x.mean(1), sr), 12 * (int(m.group(2)) + 1) + NAMES.index(m.group(1))))
    report('MDM 062', rows)
    path = os.path.join(root, 'Low Fat Bass - Clean - Free Edition', 'instruments',
                        'Low Fat Bass - Clean - Free Edition.dslibrary')
    rows = []
    with zipfile.ZipFile(path) as z:
        for name in z.namelist():
            m = re.search(r'/Long Notes Finger/(\d+)_1_0_\d+\.wav$', name)
            if m:
                x, sr = sf.read(io.BytesIO(z.read(name)), always_2d=True)
                rows.append(measure(load(x.mean(1), sr), int(m.group(1)) - 12))
    report('Low Fat long', rows)


def write_midi(path, velocity):
    """Each note on its string (--tab: channel 1 the E), after the fingers' keyswitch."""
    def vlq(n):
        out = [n & 0x7F]
        n >>= 7
        while n:
            out.append((n & 0x7F) | 0x80)
            n >>= 7
        return bytes(reversed(out))
    events = [(0.0, [0x90, 10, 100]), (0.05, [0x80, 10, 0])]
    starts = []
    for i, note in enumerate(NOTES):
        t = 0.5 + 4.5 * i
        string = max(s for s, o in enumerate([28, 33, 38, 43]) if o <= note)
        events += [(t, [0x90 | string, note, velocity]), (t + 4.0, [0x80 | string, note, 0])]
        starts.append(t)
    track = bytearray(vlq(0) + bytes([0xFF, 0x51, 0x03]) + (500000).to_bytes(3, 'big'))
    last = 0
    for t, data in sorted(events, key=lambda e: (e[0], (e[1][0] & 0xF0) != 0x80)):
        tick = int(round(t * 960))
        track += vlq(tick - last) + bytes(data)
        last = tick
    track += vlq(0) + bytes([0xFF, 0x2F, 0x00])
    with open(path, 'wb') as f:
        f.write(b'MThd' + struct.pack('>IHHH', 6, 0, 1, 480) + b'MTrk' + struct.pack('>I', len(track)) + track)
    return starts


def model(renderer, work, extra):
    os.makedirs(work, exist_ok=True)
    for velocity in (64, 90):
        mid = os.path.join(work, f'life-v{velocity}.mid')
        wav = os.path.join(work, f'life-v{velocity}.wav')
        starts = write_midi(mid, velocity)
        subprocess.run([renderer, '--tab', '--tail', '1', *extra, mid, wav], check=True, stdout=subprocess.DEVNULL)
        x, sr = sf.read(wav)
        x = load(x, sr)
        report(f'model v{velocity}', [measure(x[int((t - 0.01) * SR):int((t + 3.99) * SR)], n)
                                      for t, n in zip(starts, NOTES)])


if __name__ == '__main__':
    if len(sys.argv) == 3 and sys.argv[1] == 'recordings':
        recordings(sys.argv[2])
    elif len(sys.argv) >= 4 and sys.argv[1] == 'model':
        model(sys.argv[2], sys.argv[3], sys.argv[4:])
    else:
        sys.exit(__doc__)
