# Basstra plan (2026-12-01)

The owner agreed this scope on 2026-12-01, from the proposal "Basstra:
proposal for the electric bass" (a Claude Doc shared in the project), taking
every recommendation and then adding a built-in amp, raised the same day to a
high-quality modelled amp, cab, microphones and room shared with Electry.

## What Basstra is

A physically modelled electric bass, Electry's sibling, aiming past IK
Multimedia's MODO BASS 2 where a bass part is heard: the plucking contacts,
the string hitting the frets, muting, and pickups and wiring taken from
published measurements. It forks Electry 2.11.4's six-string engine
(`f39d44e`) and rebuilds it at bass scale; Electry is not changed by this
work.

## Owner decisions

| # | Decision | Chosen |
| --- | --- | --- |
| 1 | Launch lineup | Four basses: P (split coil, 34 in), J (two single coils, 34 in), Active (humbucker and 9 V preamp, 34 in), Short (hollow violin-shaped body, two pickups, 30 in) |
| 2 | Built-in amp | A high-quality amp shared with Electry (owner, 2026-12-01, superseding "ok lets add basic builtin amp"): "HIGH QUALITY amp, circuit-modelled after real popular amps (3 models are enough) and cabs - if we can avoid IR, it is better, we should be able to model amp + room + mics (angle, position, distance, type) for each channel LR"; the room "a nice, cozy, living-room like studio with amazing acoustics" |
| 3 | Front end | Rack-first (standard P4), the code ready for a plug-in |
| 4 | Panel names | Generic: P, J, Active, Short |
| 5 | Panel layout | Electry's layout with a bass on it, within Reason's 9U limit: Pencil Option C's 11U layout with Amp and Cab sections cannot ship, so the amp's controls (amp, cab, microphones, room) take a page of the panel as Electry's do |
| 6 | Repository | `protocodus/virtual-instrument-basstra`, public (owner, 2026-12-01: "make the repo public"); nothing reaches `main` until the owner approves |
| 7 | Effects | None (owner, 2026-12-01: "i do nto want FX - just transparent limiter (as an insurance) + amp + cab sims. no rev, delay, nothing else"): after the amp and cab only a transparent safety limiter; the studio compressor Electry's engine brought goes |
| 8 | Shared DSP | Reuse before writing (owner, 2026-12-01: "the goal is that we do not implement the same things over and over if we already have good quality ones"): whatever `protocodus/dsp-shared-lib` holds that the bass needs (the amp, cab, microphones and room, and any string, pickup, circuit or limiter code moved there from Electry or the Acu family), Basstra builds on rather than keeping a copy |
| 9 | Key range | Only the keys a bass can play sound (owner, 2026-12-01: "basstra does not need to make all keys playing, only those physically possible on the bass"), against the portfolio's every-piano-key rule: MIDI 23 to 63, the five-string's low B to the G's 20th fret; the keys above are silent and those below are keyswitches |

## On every bass

- 4 strings (E A D G) or 5 (B E A D G); Drop D on the 4-string.
- Fretless: the fingertip becomes the stop.
- Flatwound or roundwound, new to old.

## Playing styles

Fingers (index and middle alternating, rest strokes), thumb (with the palm
near the bridge), pick (down or alternate), slap (thumb over the end of the
neck, the string hitting the top frets) and pop (a finger pulls the string up
and lets it snap back). Velocity is force throughout. The plucking position
is continuous from the end of the neck to the bridge.

## MIDI map

Notes sound at concert pitch, from MIDI 28 (open E) or 23 (open B on five
strings; until then the four-string's E slackened to the key) to 63 (the G's
20th fret), and no others (decision 9). Keyswitches sit below, on MIDI 0 to
22:

| MIDI | Reason names | Group | Keys |
| --- | --- | --- | --- |
| 0-9 | C-2 to A-2 | Articulation, latches | Normal, Ghost, Legato, Slide, Harmonic, Bend, Slide in, Vibrato, Half bend, Staccato |
| 10-14 | A#-2 to D-1 | Style, latches | Fingers, Thumb, Pick down, Pick alternate, Slap |
| 15 | D#-1 | Pop, held | Notes played while it is held are popped |
| 16 | E-1 | Damp, held | Both hands stop the strings |
| 17-21 | F-1 to A-1 | String solo, held | B (five strings only), E, A, D, G |

Pitch wheel bends the last played string; mod wheel is the plucking hand's
palm mute; channel pressure is vibrato; sustain pedal lets released notes
ring; MPE channels 2-16 each own a string; Lookahead as Electry.

## Build order

1. **Clean fork.** The renamed six-string engine builds here and passes its
   copied tests unchanged.
2. **The P bass, fingers only.** Bass strings, neck and the split-coil
   circuit; tuning, inharmonicity and decay checked against published
   bass-string data. First listening set.
3. **Fret contact.** The string hitting the frets, then thumb, pick, slap and
   pop on top of it. Listening tests on clank and slap.
4. **The other three basses.** J, Active and Short with their circuits; five
   strings, fretless, flatwound and roundwound.
5. **The bassist's hands.** Fingering on 4 or 5 strings, the keyswitch map,
   styles and controllers; the portfolio's parameter reach, matrix, fuzz and
   CPU tests.
6. **The amp.** Three bass amps circuit-modelled from their published
   schematics, their cabinets, and the studio room with two microphones
   (type, distance, position and angle for each of the left and right
   channels), all modelled rather than convolved, with clean, overdrive and
   distortion channels, also circuit-modelled (owner, 2026-12-01: "amp can
   also have clean and dist channel (clean, overdrive, distortion, also
   circuit-modelled)"). The amp, cab, mic and room core is shared with
   Electry, which leads it, in the owner's shared DSP repository
   `protocodus/dsp-shared-lib` (created 2026-12-01); Basstra takes it from
   there and keeps no copy of its own. Each microphone can be switched off
   and the sound goes mono (owner, 2026-12-01, by way of the panel thread):
   a saved On/Off per microphone, both on by default; with one off, the
   other feeds both outputs. Copying one channel's microphone to the other
   leaves On/Off as it is, and an off microphone's controls stay editable,
   dimmed. Both off is still open (silence is proposed).
   Basstra adds its own three amps and cabs,
   proposed as the Ampeg B-15N with its 1x15, the Ampeg SVT with its 8x10
   and a solid-state Gallien-Krueger 800RB with a 4x10.
7. **The Rack device.** The panel (within 9U, decision 5), patches, the README demos and local
   checks; a `d1` build for the owner to play in Reason.
8. **Release.** An `f1` build, the Shop copy and images, and the website page.

The fret contact is the main technical risk: Electry's string lumps its
losses at the fret end and leaves a struck string free of the frets, so the
collision needs the string's displacement at each fret it can touch and a
contact that only pushes.
