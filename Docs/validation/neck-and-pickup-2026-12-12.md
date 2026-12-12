# Basstra neck response and pickup dynamics

## Neck and strings

At the third fret of the low E, all five body and neck modes contribute.
`testNeckResponseAtEveryRate` drives that point with one sample of unit
force and measures two seconds of velocity. For a string of impedance
(Z = 2) kg/s, the expected response is `Y / (1 + Z Y)`, where `Y`
sums the five measured or estimated modes at their respective prewarped
frequencies. The test compares the complex response, so the error includes
phase as well as gain.

| String processing rate | Mode | Relative error at 48f6d3a | With the coupled integrators |
| --- | --- | ---: | ---: |
| 48 kHz | 114 Hz | 0.70% | < 0.00001% |
| 192 kHz | 39 Hz | 13.47% | < 0.00001% |
| 384 kHz | 114 Hz | 35.63% | < 0.00001% |

The table reports measured values on the development machine. Across
the full rate and mode sweep the worst measured error was 0.0000087%.
The regression test enforces a 0.001% upper bound on every platform.

The double-precision trapezoidal integrators preserve the resonances,
Q values, signed mode shapes and loading of the original model. They
avoid the cancellation between nearly equal coefficients of the old
single-precision biquads. The comparison tests agreement with that
model. It cannot resolve the unknown motion of a particular bass body
at the saddle.

`testOpenStringRejoinsNeck` checks that the nut bears the same load
after a release, a reset during a release and a lift of a quiet string.
`testLargeBendRelocatesBothRails` checks the waveguide at a sudden
fourfold change of pitch, an extreme control input outside normal playing.
On a shorter loop, the dispersion sections carry their steady velocity
through the jump. This prevents a stored filter state from producing a
large velocity pulse when its coefficient changes.

## Fingerstyle recordings

Run `Tools/reference/dynamics_brightening.py` with the local training
folder and a Release build of `RenderBasstra`. The two modelled basses
play the same 15 pitches from E1 to D4 at 48 kHz, dry. The tool selects
those exact pitches from the MDM Jazz Bass sustain set, whose full 40-note
range puts a different weight on each register.

Each entry below gives the mean increase in upper-band level relative
to 35–300 Hz, from the softer to the harder layer. The window covers
the first 200 ms after onset.

| Bass | Layers or MIDI velocity | 0.8–2.5 kHz | 2.5–6 kHz |
| --- | --- | ---: | ---: |
| Recorded MDM Jazz Bass | 062 to 127 | +14.0 dB | +19.9 dB |
| Basstra J, both coils up | 64 to 127 | +14.8 dB | +17.0 dB |
| Basstra P | 64 to 127 | +12.3 dB | +18.7 dB |

The J tracks the recorded middle band within 0.8 dB. Its upper band
brightens 2.9 dB less. The library normalizes its takes and the layer
numbers do not establish plucking force, pickup heights or hand position.
These figures alone cannot identify which part of the instrument caused
the remaining difference. The pickup geometry, voicing and stroke settings
stay unchanged. A useful next measurement would pair repeated strokes of
known force and position with separate recordings of both coils.
