# Basstra 3.7.1 release noise

The owner heard the previous short chirps too often and found them too
prominent and artificial. In a repeated-fret test the player added 18
glides and 46 brushes on 64 releases. With Lookahead the hand now uses
the actual move. A gap between repeated notes alone does not call for a
slide. A grazing finger travels under load for only part of the reach.
The earlier light contact remains the reference pressure.

The change follows that feedback and a comparison with short fingered
notes from the supplied Low Fat Bass recordings. At three playing levels
the recorded median burst was 56.5, 52.6 and 46.6 dB below the note.
Quiet playing consistently had softer lifts. Other players in the supplied
sets varied considerably. These readings guide the direction of the
velocity response and do not determine exact contact probabilities.

The Rack adapter rendered Init in a test host at 48 kHz, MIDI 28–55,
velocities 48, 72 and 95, 300 ms per note, with automatic string choice.
For each note we compared the loudest 5 ms RMS at 2–6 kHz near release
to the preceding broadband note. At a threshold 35 dB below that note,
24 of 84 releases exceeded the threshold with the previous Rack pin
(`48f6d3a`) and none with 3.7.1. The median fell from −39.7 to −47.6 dB
and the peak from −14.2 to −37.5 dB. The new layer medians were −49.0,
−48.2 and −45.0 dB. The threshold is a regression check for this phrase.
The player can still ask for pronounced noise with the Release control.

The matched listening examples use the same 13-second phrase and unity
gain. A (Before) is the previous Rack build with `48f6d3a`. B (After)
is the 3.7.1 candidate. These are review examples. No listening verdict
has been recorded for the new pair.
