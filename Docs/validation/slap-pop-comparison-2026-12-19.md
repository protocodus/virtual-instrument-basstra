# 2026-12-19 Slap and pop

Engineering comparison pending player review. Compare J direct output
at 48 kHz on MIDI 28, 31, 33, 35, 38, 40, 43, 45, 47, 50, 52 and 55
with the corresponding MDM Jazz Bass slap and pop recordings. At velocity
127 the old model put too much 2.5–6 kHz energy into the first 35 ms
relative to the held signal (167–396 ms). Treat the median across pitches
as a direction for tuning. Pickup positions, strings and hands can differ.

Keep the existing fret force as the trigger. Spread the impact over the
two physical paths to the pickup and let the local mode frequencies fall
as pressure releases. A second trigger could double the attack, so the
return uses the original collision and cannot feed the string loop.
Listen for a low note under the thumb and a shorter pitch kick on the
popped octave. Check muted strokes separately and leave harmonics alone.

## Attack versus held sound

Median 2.5–6 kHz energy over the first 35 ms relative to broadband held
power, in dB. More negative means less upper-mid attack per unit sustain.

| Gesture at velocity 127 | 3.12.2 | 3.12.3 | MDM Jazz Bass |
| --- | ---: | ---: | ---: |
| Slap | −0.2 | −10.3 | −13.7 |
| Pop | −5.4 | −8.2 | −11.2 |

Use fresh performers with the J circuit at 1× and the default controls,
latch 14 or hold 15, and render each key in isolation. Downmix the
reference to mono and resample to 48 kHz. Align each take on the first
sample above 6% of peak magnitude. Use a Hann STFT (384 samples, 48
sample hop, padded to 768), sum the squared spectrum in the band and
multiply by 4/3 for the one-sided Hann power correction. Average the
first 35 frames, then divide by mean square over samples 8000–18999.
Take the median of the per-note dB ratios.

The model still front-loads the click. Over the first 6 ms the slap band
is −3.5 dB versus −18.0 dB recorded. The low end of the recorded thumb
attack is stronger, and the model has less energy above 6 kHz. These
are single takes on different instruments, not perceptual equivalence
tests. The Rack adapter maps Player noise from 0 to 1 onto Life 0.5 to
1, so a light skin contact remains at the bottom of the Rack control.
