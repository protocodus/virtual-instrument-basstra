# Hand contact, low E and fret impact

Basstra 3.8.0 compared with 3.7.5 at `92f9875`. Both versions use
ProtocodusDSP 0.35.2. The P and J retain their respective pickups,
string ages and finger voicings. The measurements below are engineering
checks. A listening choice is still open.

## A hand pushing a string

A coil at a point force should read one copy of the outgoing velocity
F/(2Z). Subtracting both copies from the two rails instead left a hole
at the contact. With a wide pad, the waves leaving different parts of
the pad also reached each other. Treating them as reflections changed
the resistance the player felt as the sample rate increased.

The correction sums the overlaps of the contact taps in both directions
for the whole width. The history covers up to 256 samples and runs only
during the push. `testWideContact` checks the wave before either end
can return it against the closed form of the grip spring and the 5 Hz
force blocker. `testPickAtCoil` covers the pickup itself.

The wider sweep used a 1 m/s stroke, 800 N/m grip, a contact at 170 mm
and a tap at 216 mm on E, A and G. Width settings were 0, 2, 5.5, 8 and
12 mm at 44.1, 48, 88.2, 96, 192 and 384 kHz. On E at 192 kHz with
the 12 mm thumb, the largest discrepancy fell from 9.739% to 0.005%
of hand speed. The worst across all 90 cases fell from 9.808% to
0.017%. These figures describe string velocity during the isolated push.

For a separate playing check use four open P strings, velocities 70,
102 and 127, pick settings 0, 0.5 and 1, the 170 mm hand setting,
downstrokes and 1×. Resample to 48 kHz and align each note at 8% of
peak. With 25 ms Hann spectra over the first 80 ms, the median absolute
2.5–6 kHz difference between 48 and 192 kHz falls from 0.14 to 0.08 dB,
the worst from 3.67 to 0.34 dB. The highest octave still varies with
rate, especially at 44.1 kHz.

## Low E stiffness

The low E now has eight first-order allpasses. Other strings keep
four, preserving delay for their live contacts and the measured
short decays on particular frets. The fit still uses the first 15
partials below 4 kHz. `testUpperLowEPartials` measures a 0.05 N open
stroke at 136 mm under a tap at 41 mm. Relative to the stiff string
with B = 0.000078, the 24th partial moves from about 10.6 to 7.7 cents
flat and the 28th from 18.6 to 14.0 cents flat. Higher partials remain
an approximation.

## Slap and pop

The thumb and the nonlinear fret contact excite the moving string.
The local 2050 and 4150 Hz impact modes also used to circulate in that
loop. Their characteristic whistle could outlast a 3.8 ms impact by
hundreds of milliseconds. Model the local response as a short wave
crossing the coil, its inverted saddle reflection and absorption at
the contact. The travel time follows string speed and pickup position.
The coil aperture weights both modes. A cosine taper removes the
remaining 14% of envelope at the old cutoff. `testImpactTravel`
isolates that response on an otherwise silent string at four rates.

The [IDMT-SMT-Bass](https://www.idmt.fraunhofer.de/en/publications/datasets/bass.html)
playing-style set supplies 936 slap-thumb and slap-pluck recordings.
For each of 52 string and fret combinations, use the median of three
instruments and three EQ settings. Compare a P and a J stroke at
velocity 80, 48 kHz, 1× and the default hand position with the matching
technique. Use 50 ms Hann windows at 5 ms intervals and express the
175–425 ms power in 2.5–6 kHz relative to 30–300 Hz. Median absolute
errors in dB follow.

| Hand and voice | 3.7.5 | 3.8.0 |
| --- | ---: | ---: |
| Slap, P | 28.3 | 16.1 |
| Pop, P | 28.7 | 11.6 |
| Slap, J | 38.5 | 20.7 |
| Pop, J | 39.5 | 16.5 |

A separate fourth-order bandpass measurement includes the first
35 ms, relative to 30–300 Hz at 175–425 ms. The median absolute
2.5–6 kHz attack error for a P pop falls from 7.1 to 3.5 dB. For a J
slap it moves from 19.2 to 19.4 dB. There is still excess sustained
treble, especially on J. The corpus does not control for velocity,
setup, string age or pickup blend. It is a comparison of techniques
across instruments. It cannot establish the response of one Fender.
The existing slap contrast, pop attack and ghost-note checks remain
in force.
