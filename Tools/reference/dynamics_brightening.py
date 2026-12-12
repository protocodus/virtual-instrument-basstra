"""How much brighter a bass gets as it is played harder: recorded velocity
layers against the model's own velocity ladders.

For every note, the first 200 ms from its onset (the first 2 ms frame
within 30 dB of the loudest), or all of a shorter note, are read through one
Hann-windowed FFT into the 35-300 Hz, 800 Hz-2.5 kHz and 2.5-6 kHz bands;
each upper band is taken on the 35-300 Hz band, so a pickup's or a sample
library's level and normalisation drop out. A pair of layers brightens by
the softer layer's band-on-35-300 Hz subtracted from the harder one's, the
mean over the notes both layers hold; the 35-300 Hz band's own growth is
shown beside it (a peak-normalised library's means nothing).

The recordings are read from the owner's training set (never committed):

- the Airwindows Rickenbacker (RickenbackerBass/SFZ: six layers, A softest,
  and three thumb layers; neck pickup left, bridge right; the SFZ key
  centres stand an octave over the pitch),
- MDM's Jazz Bass sustains (layers 062 and 127, peak-normalised; mono sum),
- Low Fat Bass's short finger notes (three layers, 0-41, 42-83, 84-127;
  read from its .dslibrary).

It also reads the open A's shift by BasstraPerformerTests' testRealism050
measure (1.2-3.5 kHz on 35-110 Hz over 0.7 s) from the softest layer to the
hardest.

The model plays 15 notes (E1 to D4, each at its lowest fret) with the
fingers and the thumb at velocities 21, 64, 106 and 127, rendered dry by
RenderBasstra --tab. For the Jazz comparison, read both recorded
layers again on exactly those 15 pitches and render the same finger
ladder through the J's two coils. Layer 062 and MIDI velocity 64 are
the nearest available pair, not a calibration of the player's force.

Usage: python3 -I dynamics_brightening.py <training set> <RenderBasstra> [work dir]
NumPy and soundfile.
"""
import io
import os
import re
import struct
import subprocess
import sys
import tempfile
import zipfile

import numpy as np
import soundfile as sf

BANDS = [(35, 300), (800, 2500), (2500, 6000)]
NOTES = [28, 31, 33, 35, 38, 40, 43, 45, 47, 50, 52, 55, 57, 59, 62]
OPEN = [28, 33, 38, 43]
VELOCITIES = [21, 64, 106, 127]
HOLD, GAP = 1.5, 2.0
KEYSWITCH = {'finger': 10, 'thumb': 11}


def onset(x, sr):
    hop = int(0.002 * sr)
    n = (len(x) // hop) * hop
    db = 20 * np.log10(np.sqrt(np.mean(x[:n].reshape(-1, hop) ** 2, axis=1)) + 1e-12)
    return int(np.argmax(db > db.max() - 30)) * hop


def bands(x, sr, seconds=0.2):
    on = onset(x, sr)
    seg = x[on:on + int(seconds * sr)]
    power = np.abs(np.fft.rfft(seg * np.hanning(len(seg)))) ** 2
    f = np.fft.rfftfreq(len(seg), 1 / sr)
    level = [10 * np.log10(power[(f >= lo) & (f < hi)].sum() + 1e-30) for lo, hi in BANDS]
    return np.array([level[0], level[1] - level[0], level[2] - level[0]])


def brightening(layers, soft, hard):
    """layers: {note: {layer: bands}}; mean over notes of hard - soft."""
    d = [v[hard] - v[soft] for v in layers.values() if soft in v and hard in v]
    return np.mean(d, axis=0), len(d)


def rickenbacker(root, sets, channel):
    folder = os.path.join(root, 'RickenbackerBass', 'SFZ')
    layers = {}
    for name in sets:
        text = open(os.path.join(folder, name + '.sfz')).read()
        for sample, centre in re.findall(r'sample=(.*?)\n.*?pitch_keycenter=(\d+)', text, re.S):
            x, sr = sf.read(os.path.join(folder, sample.strip()), always_2d=True)
            layers.setdefault(int(centre) - 12, {})[name[-1]] = bands(x[:, channel], sr)
    return layers


def mdm(root):
    folder = os.path.join(root, 'MDM Jazz Bass v1.0', 'Samples MDMJB Sustain')
    layers = {}
    for name in sorted(os.listdir(folder)):
        m = re.match(r'MDMJB Sus (\S+) (062|127)\.wav$', name)
        if m:
            x, sr = sf.read(os.path.join(folder, name), always_2d=True)
            layers.setdefault(m.group(1), {})[m.group(2)] = bands(x.mean(axis=1), sr)
    return layers


def low_fat(root):
    path = os.path.join(root, 'Low Fat Bass - Clean - Free Edition', 'instruments',
                        'Low Fat Bass - Clean - Free Edition.dslibrary')
    layers = {}
    with zipfile.ZipFile(path) as z:
        for name in z.namelist():
            m = re.search(r'/Short Notes Finger/(\d+)_1_(\d+)_(\d+)\.wav$', name)
            if m and m.group(2, 3) != ('0', '127'):
                x, sr = sf.read(io.BytesIO(z.read(name)), always_2d=True)
                layers.setdefault(int(m.group(1)), {})[int(m.group(2))] = bands(x.mean(axis=1), sr)
    return layers


def open_a_fizz(x, sr):
    """BasstraPerformerTests' testRealism050 measure: 1.2-3.5 kHz on 35-110 Hz
    over 0.7 s from the onset, one Hann-windowed FFT."""
    on = onset(x, sr)
    seg = x[on:on + int(0.7 * sr)]
    power = np.abs(np.fft.rfft(seg * np.hanning(len(seg)))) ** 2
    f = np.fft.rfftfreq(len(seg), 1 / sr)
    level = [10 * np.log10(power[(f >= lo) & (f < hi)].sum() + 1e-30) for lo, hi in ((35, 110), (1200, 3500))]
    return level[1] - level[0]


def open_a(root):
    """The open A (A1) from softest layer to hardest by that measure."""
    folder = os.path.join(root, 'RickenbackerBass', 'SFZ')
    for channel, pickup in ((0, 'neck'), (1, 'bridge')):
        shift = []
        for name in ('Rick-A', 'Rick-F'):
            text = open(os.path.join(folder, name + '.sfz')).read()
            for sample, centre in re.findall(r'sample=(.*?)\n.*?pitch_keycenter=(\d+)', text, re.S):
                if int(centre) - 12 == 33:
                    x, sr = sf.read(os.path.join(folder, sample.strip()), always_2d=True)
                    shift.append(open_a_fizz(x[:, channel], sr))
        print(f'{"Rickenbacker fingers, " + pickup:32s}    A -> F    open A, 1.2-3.5 kHz on 35-110 Hz over 0.7 s '
              f'{shift[1] - shift[0]:+6.1f}')
    folder = os.path.join(root, 'MDM Jazz Bass v1.0', 'Samples MDMJB Sustain')
    shift = [open_a_fizz(sf.read(os.path.join(folder, f'MDMJB Sus A1 {layer}.wav'), always_2d=True)[0].mean(axis=1),
                         sf.info(os.path.join(folder, f'MDMJB Sus A1 {layer}.wav')).samplerate)
             for layer in ('062', '127')]
    print(f'{"MDM Jazz Bass fingers":32s}  062 -> 127   open A, 1.2-3.5 kHz on 35-110 Hz over 0.7 s '
          f'{shift[1] - shift[0]:+6.1f}')


def write_midi(path, keyswitch):
    """One note at a time, each on its string's channel (RenderBasstra --tab)."""
    def vlq(n):
        out = [n & 0x7F]
        n >>= 7
        while n:
            out.append((n & 0x7F) | 0x80)
            n >>= 7
        return bytes(reversed(out))
    events = [(0.0, [0x90, keyswitch, 100]), (0.05, [0x80, keyswitch, 0])]
    index = []
    t = 0.5
    for v in VELOCITIES:
        for n in NOTES:
            s = max(i for i, o in enumerate(OPEN) if o <= n)
            events += [(t, [0x90 | s, n, v]), (t + HOLD, [0x80 | s, n, 0])]
            index.append((t, n, v))
            t += GAP
    ticks_per_second = 960  # 480 per quarter at 120 bpm
    track = bytearray(vlq(0) + bytes([0xFF, 0x51, 0x03]) + (500000).to_bytes(3, 'big'))
    last = 0
    for t, data in sorted(events, key=lambda e: (e[0], (e[1][0] & 0xF0) != 0x80)):
        tick = int(round(t * ticks_per_second))
        track += vlq(tick - last) + bytes(data)
        last = tick
    track += vlq(0) + bytes([0xFF, 0x2F, 0x00])
    with open(path, 'wb') as f:
        f.write(b'MThd' + struct.pack('>IHHH', 6, 0, 1, 480))
        f.write(b'MTrk' + struct.pack('>I', len(track)) + track)
    return index


def model(renderer, work, style, bass='p'):
    stem = style if bass == 'p' else style + '-' + bass
    mid = os.path.join(work, stem + '.mid')
    wav = os.path.join(work, stem + '.wav')
    index = write_midi(mid, KEYSWITCH[style])
    subprocess.run([renderer, '--bass', bass, '--tab', '--tail', '1', mid, wav],
                   check=True, stdout=subprocess.DEVNULL)
    x, sr = sf.read(wav)
    layers = {}
    for t, n, v in index:
        a = int((t - 0.01) * sr)
        layers.setdefault(n, {})[v] = bands(x[a:a + int(HOLD * sr)], sr)
    return layers


def show(label, layers, soft, hard):
    (low, mid, high), count = brightening(layers, soft, hard)
    print(f'{label:32s} {soft!s:>4} -> {hard!s:<4} 35-300 Hz {low:+6.1f}  '
          f'0.8-2.5 kHz {mid:+6.1f}  2.5-6 kHz {high:+6.1f}  ({count} notes)')


def main():
    root, renderer = sys.argv[1], sys.argv[2]
    work = sys.argv[3] if len(sys.argv) > 3 else tempfile.mkdtemp(prefix='basstra-brightening-')
    main_sets = ['Rick-' + c for c in 'ABCDEF']
    thumb_sets = ['RickThumb-' + c for c in 'ABC']
    for channel, pickup in ((0, 'neck'), (1, 'bridge')):
        show(f'Rickenbacker fingers, {pickup}', rickenbacker(root, main_sets, channel), 'A', 'F')
        thumb = rickenbacker(root, thumb_sets, channel)
        show(f'Rickenbacker thumb, {pickup}', thumb, 'A', 'B')
        show(f'Rickenbacker thumb, {pickup}', thumb, 'B', 'C')
    jazz = mdm(root)
    show('MDM Jazz Bass fingers', jazz, '062', '127')
    lf = low_fat(root)
    show('Low Fat Bass fingers', lf, 0, 42)
    show('Low Fat Bass fingers', lf, 42, 84)
    open_a(root)
    finger = model(renderer, work, 'finger')
    show('Basstra fingers', finger, 21, 127)
    show('Basstra fingers', finger, 21, 64)
    show('Basstra fingers', finger, 64, 127)
    pitch_names = 'C C# D D# E F F# G G# A A# B'.split()
    matched = {n: jazz[pitch_names[n % 12] + str(n // 12 - 1)] for n in NOTES}
    show('MDM Jazz Bass, same pitches', matched, '062', '127')
    show('Basstra J, both coils', model(renderer, work, 'finger', bass='j'), 64, 127)
    thumb = model(renderer, work, 'thumb')
    show('Basstra thumb', thumb, 21, 64)
    show('Basstra thumb', thumb, 64, 127)


if __name__ == '__main__':
    main()
