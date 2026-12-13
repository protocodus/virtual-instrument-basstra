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

`testFractionalSlip` starts the tip at the force limit and, separately,
one quarter of a sample before it reaches that limit. The spring's
exponential determines the crossing. The string begins to leave the
hand within that same sample. The wrap count also uses the exact
duration, including strokes shorter than a sample.

For a separate playing check use four open P strings, velocities 70,
102 and 127, pick settings 0, 0.5 and 1, the 170 mm hand setting,
downstrokes and 1×. Resample to 48 kHz and align each note at 8% of
peak. With 25 ms Hann spectra over the first 80 ms, the median absolute
2.5–6 kHz difference between 48 and 192 kHz falls from 0.14 to 0.09 dB,
the worst from 3.67 to 0.29 dB. The highest octave still varies with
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

## Low notes at high internal rates

The bridge needs one period of arrivals to separate the standing
deflection from the vibrating string. The former feeds a slow DC
correction. The latter sets the tension rise. At 384 kHz an open A
needs about 6,982 samples of history in addition to the live wave
on the same 8,192-cell rail. A truncated period fed part of the
fundamental into the correction. In the 3.7.5 Rack Init patch,
MIDI 25 at velocity 77 settled about three cents flat at 96 kHz, 4×.

When the rail would be too short, keep the sums of both velocities
and the sum of squared normal velocities over successive groups of
eight arrivals. The window rounds to the nearest group. Every sample
contributes. A slide can cross the boundary in either direction.
The groups take 24 KiB per string. At 96 kHz internal and below the
engine skips recording groups on all four strings.

`testLongBridgeHistory` checks the extended E at −5 and −3 frets
and the open E and A at internal rates from 192 to 384 kHz. A light
0.05 N pluck keeps the pitch rise small. The largest error against
equal temperament at 200–700 ms fell from 0.77 cents with a truncated
window to 0.008 cents. A slide test traverses both kinds of window
and checks a reset mid-group against a fresh note.

For a separate comparison, store each individual arrival in a long
test buffer. Render all four strings at 192 and 384 kHz at frets 0,
3 (−5 instead on the E), 11 and 19 and forces of 0.05, 1.8 and 5 N.
Read a velocity tap 180 mm from the saddle every 1/48,000 second
for 470 ms. Across these 96 strokes, the largest RMS difference
between grouped and individual history was −78.2 dB relative to the
reference. This checks only the choice of history representation.
The audio rails, fret interpolation and pickup sampling run at the
full string rate.

## Body motion and high frets

The string drives the existing loaded neck model. Use its first three
bending responses at fret 19 to estimate normal motion on the body.
The signs follow the nodes of the bending shapes in
[Fleischer, part II, figures 16 and 30](https://www.unibw.de/lrt4/veroeffentlichungen/2000_1_basses-_ii-diagnosis.pdf).
The Action Bass in that report is a Precision copy. The linear motion
from there to a stationary saddle is our estimate. Read the resulting
velocity at each pickup and subtract it from the string's normal
velocity before applying the flux law. This requires three extra
weighted terms per string clock for the whole body, plus the relative
velocity at each coil. There is no second load on the strings.

`testNeckResponseAtEveryRate` checks the complex response of the
coupled strings and the moving support against a frequency-domain
solution. The largest relative discrepancy across six rates from
44.1 to 384 kHz was 0.0000087%. This checks the calculation, leaving
the mount geometry and the difference between the two basses open.

The representative contact used to jump about 50 mm past fret 15
and disappear at 19. It now stays at fret 20 until that fret stops
the string. On high notes, reserve enough delay for the fast pitch
rise and the stretch of a hard stroke. Where the filters take up some
of the last fret space, interpolate from a readable point to the stopped
end. The same lever maps velocity to the contact and force back.

- `testHighFretContact` compares 60 ms from positions a millionth of a
  fret either side of 15, 19 and 20 under a 6 N push. The difference
  energy stays below one millionth of the two signals' combined energy
  on E and G at 44.1, 48 and 192 kHz.
- `testHighSlapAcrossRates` compares the first 40 ms on E at fret 18 and
  G at fret 17, velocities 72 and 120, at the same rates. The largest
  spread in 2.5–6 kHz is 0.86 dB. A trial without enough delay for the
  pitch rise gave 7.92 dB.
- A sweep of 880 strokes per rate used both voices, four strings,
  frets 0, 5, 12, 15 and 19 and eleven velocities between 48 and 127.
  Across 48 and 192 kHz, the median absolute 2.5–6 kHz change over
  the first 74 ms was 0.27 dB for slaps and 0.16 dB for pops.
  The maxima were 3.35 and 0.51 dB. The largest slap discrepancy was
  the P's low E at fret 19, where the crown is close to the stopped end.
  The analysis used 18 ms Hann windows every 3 ms after resampling to
  48 kHz.

## Slap and pop

The pulse of the thumb lasts 6.5 ms. The hook pulls the string away
from the frets, holds the full deflection and lets the string roll off
the fingertip. A normal pop pulls 10% harder than an ordinary stroke
at the same velocity. The hook keeps a smaller effective gap until
the string returns through its rest position. The collision can excite
two local modes during the first period. A miss produces neither.

For each collision, integrate the displacement prevented by the
contact over one cycle at 2050 Hz. The impact reaches half strength at
0.1 mm. Its two modes start with estimated rise times of 100 µs for a
thumb and 35 µs for a hook. The 4150 Hz component decays twice as
fast as the 2050 Hz component. These are voicing estimates. Sending
the modes around the whole string used to leave a whistle hundreds
of milliseconds after the hit. Instead, the short wave crosses the
coil, reflects with inverted sign at the saddle and ends at the fret.
The coil aperture weights both modes. A taper smooths the 3.8 ms end.

`testImpactTravel` subtracts matching strokes with these modes off
and on at four rates. It checks the arrival time, the reflection,
an absent fret, a miss and a second pluck or slap 0.8 ms after the
packet reaches the coil. The two latest impacts can overlap on each string.

Across frets 0–12 on each P string at 48 kHz, the hook reached the
fret on 23 of 52 strokes at velocity 48, 38 at 64, 51 at 80 and all
52 at 96. This is a check on the model's dynamic range. Actual reach
depends on the setup and the player. A finer sweep over velocities
35–127 in steps of two, frets 0, 5 and 12 on the P and J gave a 95th
percentile step of 1.3 dB in the first 52 ms at 2.5–6 kHz. The largest
step was 3.6 dB near the first contact.

## Comparison with recorded basses

The [IDMT-SMT-Bass](https://www.idmt.fraunhofer.de/en/publications/datasets/bass.html)
playing-style set supplies 936 slap-thumb and slap-pluck recordings.
For each of 52 string and fret combinations, use the median of three
instruments and three EQ settings. Compare a P and a J stroke at
velocity 80, 48 kHz, 1× and the default hand position with the matching
technique. Use 50 ms Hann windows at 5 ms intervals and express the
175–425 ms power in 2.5–6 kHz relative to 30–300 Hz. For a separate
attack check, measure fourth-order bandpass outputs over the first
35 ms against the same low band at 175–425 ms. Align to the first
8% of peak. Both columns give median absolute error, in dB.

| Stroke | Attack 3.7.5 → 3.8.0 | Sustain 3.7.5 → 3.8.0 |
| --- | ---: | ---: |
| Slap, P | 8.6 → 5.1 | 28.3 → 8.2 |
| Pop, P | 7.1 → 7.2 | 28.7 → 11.2 |
| Slap, J | 19.2 → 5.2 | 38.5 → 11.6 |
| Pop, J | 17.4 → 3.1 | 39.5 → 12.5 |

The P pop used to be too bright on this measure. It is now too dark
by a similar amount. At velocity 105 its attack error falls from 8.5
to 5.0 dB. The recordings do not identify the playing force, string
age or pickup blend. The sustained upper harmonics still tend to be
too strong, especially on J.

The local MDM Jazz Bass v1.0 collection gives another comparison.
The 216 files cover MIDI 28–63 in two layers each for fingers, slap
and pop. Use the J, automatic fingering and the numbered velocities
on the files. Compare the same two frequency bands within each of
two windows, 0–175 and 175–425 ms, with the Hann analysis above.
Each row covers 36 notes.

| Stroke and velocity | Attack 3.7.5 → 3.8.0 | Sustain 3.7.5 → 3.8.0 |
| --- | ---: | ---: |
| Slap 66 | 23.1 → 10.4 | 33.7 → 10.5 |
| Slap 127 | 24.6 → 6.7 | 35.4 → 8.6 |
| Pop 67 | 26.0 → 5.0 | 35.0 → 9.6 |
| Pop 127 | 25.6 → 3.2 | 32.6 → 8.4 |

Both sets informed the voicing. A weaker hook and a steeper velocity
curve gave 10.1 dB attack error on the IDMT P pop and 4.9 dB on J at
velocity 80. Shifting energy from the lower impact mode into the
higher one weakened the measured midrange crack. The chosen model
keeps the existing slap contrast, pop attack and ghost-note checks.
These comparisons cannot establish the exact tone of one Fender.

## Repeatable audio checks

Run `ctest --test-dir build-dsp -L audio -V` in a Release build.
`Basstra.PlayingAudio` exercises the full performer in 64-frame blocks.
At 48 kHz it strikes each string at frets 0, 5 and 12 with velocity 80,
once for each combination of slap or pop and P or J. Align the first
sample above 8% of peak. Compare 2.5–6 kHz in the first 35 ms with
175–425 ms using a 512-point transform of 10 ms periodic Hann windows
every 5 ms. The two levels use total held power as reference. This
differs from the preceding broadband comparison with the low band.

| Stroke | Attack (dB) | Held (dB) | Treble drop (dB) |
| --- | ---: | ---: | ---: |
| P slap | −7.5 → −21.0 | −22.4 → −42.9 | 14.0 → 18.3 |
| P pop | −6.9 → −22.7 | −16.4 → −36.5 | 9.3 → 15.9 |
| J slap | +3.9 → −11.4 | −12.1 → −38.5 | 14.9 → 26.3 |
| J pop | +3.2 → −14.1 | −7.1 → −33.0 | 10.8 → 21.0 |

Each column gives the median of 12 differences. The drop is computed
per stroke before taking the median. On the same positions, taking the
median of the nine IDMT recordings per position first, the corresponding
drops were 28.6 dB for slap and 24.9 dB for pop. The test asks for a
drop greater than 14 dB, below the fifth percentile of both sets, with
the initial treble between −30 and −4 dB and the held treble below
−30 dB. These limits allow both basses to keep their own tone. All
four combinations failed the held limit on 3.7.5.

At 96 kHz the test plays a finger stroke at velocity 77 on MIDI notes
23, 25, 28 and 33. Use a symmetric Hann window from 210 to 770 ms,
a 131,072-point transform and a parabolic fit to log power at the
fundamental. Require less than half a cent of absolute error and less
than 0.1 cent change from 1× to 4×. The largest change was 0.002 cents
in 3.8.0. The first note alone changed by 2.72 cents in 3.7.5.
