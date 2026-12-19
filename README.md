# Basstra

Basstra is a physically modelled electric bass, the sibling of Electry: its strings, neck, pickups, wiring, amplifier, cabinet, room and player biomechanics are modelled from their physics and measured against recorded basses. It models two electric basses, P (Precision-style, one split coil) and J (Jazz-style, two single coils), with fingerstyle (alternating `i`/`m`, descending raking, floating-thumb muting), thumb, pick (down/alternate), slap, pop, staccato, dead notes, legato/slides, bends, harmonics and 34-inch Simandl left-hand fingering, feeding either a dry DI or a stereo bass amp, speaker cabinet and living-room mic rig (`ProtocodusDSP`). It is DSP only for now, a JUCE-free C++17 engine (`BasstraDSPCxx17`) with its tests and tools; in Reason it plays as the Basstra Rack Extension, which builds this engine from a pinned copy of this repository.

## Audio demos

There are no demos yet: they arrive with the factory presets (Known gaps).

<!-- audio-demos-begin -->
<!-- audio-demos-end -->

## Version history

### 3.12.6 — 2026-12-19 — Harmonics and palm mutes

- Harmonics now tune the sounding partial to its equal-tempered note.
  The calculation includes neck loading and string dispersion and
  stays in effect after the finger lifts.
- Palm mutes account for the force of the stroke and the shorter skin
  contact high up the neck. The one-cent test covers all four strings,
  including the five notes below open E.

### 3.12.5 — 2026-12-19 — Hook depth and hand position

- A light pop catches less of the string before release. Gentle thumb
  strikes and pops can fall below the old impact floor. Firm strokes
  keep their full contact, and muted hits retain their crack.
- The fretting hand accounts for held stops, protects sustained voices
  and can prepare a fretted unison for a quick pull-off or slide.
  Natural harmonic selection uses a lookup of playable intervals.
- Finger rakes follow adjacent strings. Player Noise adds a small shared
  change of attack across a stroke without changing Strum timing.

### 3.12.4 — 2026-12-19 — Intonation across the fretboard

The pluck still raises pitch on the attack. The sustained note compensates
for string stretch and neck response at each fret, including the high
positions on the low E. The tuning test now measures all 89 string
positions from low B through D♯4, with a one-cent limit.

### 3.12.3 — 2026-12-19 — Slap and pop

- A slapped string has more body under the thumb. Its contact point follows
  Pick position and the player's timing changes how long the pad damps it.
- Popped strings release nearer the neck and snap less sharp. The low
  strings carry more of the lower fret resonance.
- The fret sound falls in pitch as the contact unloads. A single inverted
  reflection travels back from the stopping hand or nut. Muted notes absorb
  it. Player noise adds a brief brush against the winding.

### 3.12.2 — 2026-12-18 — Real-time safety, CPU optimization, and ProtocodusDSP 0.105.0

- **P ↔ J circuit crossfade & pickup seeding.** Double-buffered `BasstraEngine` coils across a 4 ms quintic fade with `BassString::displacementAt()` swing seeding so switching between P and J models mid-note stays glitch-free; unified `BassCircuit::sameEffectiveControls` (ignoring unused `bridgeVolume` in P mode) and pre-`prepare()` guards across `BassAmp`, `BassCircuit`, `BasstraEngine`, and `BasstraPerformer`.
- **Performer lookahead, voice assignment, and MPE fixes.** Drains delayed MIDI in arrival batches with `EventKind::prepare` cleanup when turning `lookahead` off; handles queued sustain pedals and 0-length notes in lookahead; releases duplicate `noteOff` on oldest `st.order`; keeps low double-stop bends split across strings and blocks regular chord notes from claiming strings reserved by harmonics; isolates channel-0 pitch-wheel slew from MPE bends and scales `wheelAlpha` across host rates.
- **Waveguide & performer CPU wins.** Coalesces 3× `WaveguideTap<4>` pickup aperture reads into 1× `WaveguideTap<8>` (`LoopTap`, falling back at high sample rates), hoists `historyInvLength`, `stickDecay`, settled `outputGain`, `outputDecibels`/`timingDurationScale` caches, `palmRest`/`palmLog2Ratio` damping caches, and idle `controlUpdateIdle()` coalescing (preserving held fretted vibrato/wobble).
- **Hardening & ProtocodusDSP 0.105.0.** Clamped `BassBridge`/`BassString`/`BasstraEngine` bounds and finite magnitudes, deferred lifted open-join bridge release until drain completion, fixed negative-fret (`B0`–`D♯1`) coil height projection, expanded `DspFuzz` coverage, and pinned `External/ProtocodusDSP` to `0.105.0`.

### 3.12.1 — 2026-12-16 — Release hardening and ProtocodusDSP 0.99.2

- Reset open-string bend and wheel state cleanly when releasing a bent or vibrato fretted note (`leaveString` / `allNotesOff`), and clear stale bridge/glide state on `BasstraEngine::reset()`.
- Hardened `BasstraPerformer`, `BasstraEngine`, and `BassString` pre-`prepare()`, non-finite input, and setter bounds checks, and updated `External/ProtocodusDSP` to `0.99.2`.

### 3.12.0 — 2026-12-14 — Flatwound voicing, bass two-plane beating & low-B stiffness

- **Flatwound string voicing (`BassString::StringType::flatwound`).** Exposes `BasstraControls::stringType` (`roundwound` default, unchanged to the bit, or `flatwound`) modelling ribbon-wrap inter-wrap midrange/treble damping, ~1.5× bending stiffness, and smooth ground-surface wrap-ridge excitation (~16.5 dB quieter scrape/rub; Pakarinen, Penttinen and Bank, JASA 2007).
- **Bass-measured two-plane sustain modulation.** Replaces the Stratocaster's `0.66 mm` `inPlaneShortening` with `1.02 mm` measured via Pate–Le Carrou–Fabre two-component fits on IDMT-SMT-Bass (`PS/FS`, partials 1–4, `n = 114`, median beat `0.54 Hz`, `1.87 s` period), bringing sustain partial beating into IDMT-SMT-Bass's range.
- **Physical slackened low-B stiffness (`MIDI 23–27`).** Scales `stiffnessNow` as `2^(|fret| / 6)` below the nut so slackening tension increases inharmonicity `B` physically rather than dropping it.
- **Midrange-balanced `stringAge` damping.** Worn roundwounds (`stringAge > 0`) now damp `t60EighthHarmonic` and `t60High` alongside `wornWrapLoss` so aging rounds off `300–2500 Hz` as well as `> 2.5 kHz`.

### 3.11.0 — 2026-12-13 — Recording outputs

Optional pre-fader DI, amp and stereo cabinet feeds plus the individual
open-circuit pickup voltages. Disconnected pickups skip the extra
decimation. Uses ProtocodusDSP 0.95.0.

### 3.10.2 — 2026-12-13 — Lower CPU use

- Pick and damper contacts process four adjacent string samples together.
  Both planes keep the same pickup aperture and damping response.
- ProtocodusDSP 0.94.1 reduces work in the tube solver while keeping the
  same circuit, iteration limits and convergence thresholds.

### 3.10.1 — 2026-12-13 — Damping and drive

Damp lifts for the next stroke without releasing old string motion.
Chords of 125 ms or less stop at key-up. Longer gates add grace gradually
up to 120 ms for a connected strum. The sustain pedal still holds notes.
ProtocodusDSP 0.92.0 spreads Overdrive and Distortion across the Gain
control and smooths both ends of speaker fades.

### 3.9.0 — 2026-12-13 — Parallel outputs

Expose ProtocodusDSP 0.90.0's optional DI, amp and cabinet output levels to the Reason wrapper. Existing clients keep the serial signal path by default.

### 3.8.1 — 2026-12-13 — Oversampling after release

A pending quality change could stall playback when the last note faded, even
with the amp and cabinet off. The amp now prepares each supported rate when
the instrument loads. Switching rates clears the old signal and selects
a prepared circuit. This trades extra memory for shorter audio callbacks.

### 3.8.0 — 2026-12-13 — Slap, pop and the low E string

A slap or pop only produces a metallic attack when the string hits
a fret. A second stroke lets the first impact finish travelling to
the pickup. Slides keep the same fret contact high up the neck.
Each pickup senses how the string moves relative to its mount.

Low E keeps more of the stretch between its upper partials. The
lowest notes stay in tune at high oversampling settings. A wide
thumb or slap meets more consistent resistance across sample rates.
Harmonics respect the chosen string and the plucking hand. A held Pop
uses its own finger hook even with a pick or thumb selected. A pick
following a finger leaves the finger's skin noise behind. Only a
finger stroke can start a descending rake.

[Measurements and limitations](Docs/validation/string-contact-2026-12-13.md)

### 3.7.5 — 2026-12-12 — Softer finger contact on the J bass

Fingerstyle notes on the J bass have less high-frequency edge at the
start of the stroke. The difference between soft and hard playing is
still there. The change is in how the finger lets go of the string.

[Measurements and limitations](Docs/validation/fender-2026-12-12.md)

### 3.7.4 — 2026-12-12 — Clearer slides, chords and repeated notes

A slide lands on the displayed fret even if the player changes direction.
A repeated note gets a new stroke. Legato and Slide now play the full
chord, respect Damp and release a following single note on time.
Sliding down to an open string releases its bend at the nut.

Stopping a phrase clears any prepared fret and the preceding chord.
Moving a cabinet microphone or changing capsules during a note now
crossfades the sound. Reversing an amp switch mid-fade is smoother.

### 3.7.3 — 2026-12-12 — Short chords at slow strum speeds

- Releasing a chord now cancels any strokes still on the way when the hand lifts. Previously a slow strum could start another string after release and leave it ringing. The sustain pedal still lets the full chord play.

### 3.7.2 — 2026-12-12 — Smoother cabinet switching

- The cabinet now keeps the dry bass in the mix until bypass finishes. Turning the cabinet on with distant microphones and reversing an amp switch mid-fade also sound smoother. Patch levels and settled tones are unchanged.

### 3.7.1 — 2026-12-12 — Quieter fret changes and releases

- With Lookahead, the fretting hand can brush the string on an actual shift. Releasing a note at the same fret no longer adds a random slide. Without Lookahead, a short glide remains possible on about 7% of eligible lifts at ordinary Life, down from 20%.
- Release noise now sets the strength of incidental shifts too. At zero these contacts are silent. Its squared response for fret chatter gives more room to dial in a subtle lift. Soft playing has less contact, and most fingers lift cleanly at normal Life. Deliberate slides retain their own friction.
- The [measurement log](Docs/validation/release-noise-2026-12-12.md) compares the old and new Rack Init patch.

### 3.7.0 — 2026-12-12 — Neck response, bends and the loaded bass amp

- **Neck.** Five prewarped modes now keep their gain and phase at high rates. At 384 kHz the 114 Hz response under the E string at fret 3 now passes a 0.001% error limit against the loaded analytical model, down from 35.6% error. A released or reset string loads the neck again even if the lift happened in silence. See the [neck and pickup checks](Docs/validation/neck-and-pickup-2026-12-12.md).
- **String motion.** Very large bends move the waveguide split before a read can run out of history. A rapid reversal retargets a moving split. Dispersion changes shed excess stored energy. Malformed gestures and invalid sample rates no longer poison the string.
- **ProtocodusDSP 0.34.0.** SolidPunch reports the loaded speaker voltage after the source resistor, about 0.71 dB lower at 400 Hz into the sealed 8×10. Mic gain, pan and polarity apply once to the room return. Room and spring timing hold through 384 kHz, and changing amp oversampling clears old cabinet histories.

### 3.6.0 — 2026-12-11 — The J, a second bass, and a longer low E

- **Two basses: P and J.** `BassCircuit::Controls::bass` picks the P (the default, unchanged to the bit) or the J, a Jazz-style bass: two single coils square under all four strings, the neck coil 15.5 cm and the bridge coil 6.4 cm from the saddle (the 1960s places, from measured Jazz basses in agschaid's pickup-position-db), Fender's Pure Vintage '62 coils (7.25 kOhm and 3.2 H, 7.5 kOhm and 3.35 H), and the vintage wiring: each coil on its own Volume pot's wiper, one master Tone. `volume` is the neck coil's Volume and the new `bridgeVolume` the bridge coil's; either at 0 silences its coil and leaves the other nearly whole, as a J's player solos a coil.
- **The J's both-coils scoop comes from the physics.** With both up the coils sit in parallel at the jack and partly cancel where the string's shape differs at their two places: finger sustains E1 to D3 put their 7th to 12th harmonics 31.0 dB under the whole at velocity 64 and 25.6 at 106, where the P puts them at 23.6 and 18.5, against 34.2 and 30.4 on the MDM Jazz Bass's recorded sustains. The neck coil alone reads 22.6 and 15.6, the bridge coil alone 16.6 and 11.6. Nothing in the J is fitted to those recordings.
- **About as loud as the P.** Over a groove and a walking line the J reads 1.2 dB under the P with both coils up, its neck coil alone 0.5 dB over and its bridge coil alone 3.0 dB under.
- **The low E's fundamental rings on.** The E string's own fundamental decays in Fleischer's measured 52 s again (12 s since 0.9.0), on both basses. Over each note's whole length on frets 0 to 12 at velocity 80 its fundamental now falls 3.4 dB/s (7.9) and its 2nd partial 6.7 (11.0), inside IDMT-SMT-Bass's three basses (3.6 to 4.5 and 5.0 to 6.6) and near the MDM Jazz Bass (2.4 and 6.6); the two Precisions recorded direct that set 12 s fall about twice as fast. The owner chose it by ear over 12 s and 24 s for a stronger fundamental that doesn't sound boosted (`Docs/decisions.md`). The open E rests 4.02 cents flat (2.67) so it still reads in tune at the ordinary stroke, its late balance against the A reads +2.16 dB (−0.63), and full scale is 4.57 V at the jack (4.32) so ordinary playing still reads −11.0 VU.
### 3.5.1 — 2026-12-10 — Very subtle squeaks and skin noise

- **The moving fingers barely squeak.** A gliding or shifting finger now touches the string with 0.015 N, a twentieth of 3.5.0's 0.3 N, as a hand all but lifted moves on: its squeaks are 26 dB quieter. A released finger now glides in a fifth of the releases at Life's default (a third), a quarter to three quarters of a fret (one to three), a short chirp as it lifts rather than a slide a random way that squeaked apart from the line in a groove. Over 60 notes on the E, A and D at frets 5 to 12, the 12 that glide read a median of 45.0 dB under the note, from 32.6 to 52.5 (19, at 12.6, from 3.7 to 32.2). The squeaks' level per newton (still pinned to the recorded squeaks), the release brush and fretted slides are unchanged. The owner heard 3.5.0's squeaks as too loud and shocking and asked for them very subtle (`Docs/decisions.md`).
- **The fingertip's skin noise, 16 dB down.** Each finger stroke drags the skin at 0.24 % of its force (1.5 %), under both recorded Precision sessions in every band rather than between them.
- **The release chatter check re-pinned.** The fretted releases' loudest 4 ms read a median 40.9 dB under the note at the default Release noise (40.7 on 3.5.0, whose measured neck and skin noise darkened them about 1 dB); the check now asks 35 to 45 dB under in place of 30 to 40, and no release louder than 30 dB under. The chatter itself is unchanged.

### 3.5.0 — 2026-12-10 — The neck as it was measured

- **The neck is Fleischer's measured neck, at its true height.** His 2006 report says every admittance in his bass reports is printed 3.16 times too large. Taken as printed they gave 0.7.0 dead spots three times as deep as the measured copy's own; 0.8.0's stiffer "custom-shop" neck stood at a third of that height, which was the correction, with its second bending moved up to 139 and 172 Hz, which was a guess. The neck is now the bass he measured: the first bending at 39 Hz, standing still at the nut, the second bending's pair at 114 and 141 Hz and the broad floor, each at the printed reading over 3.16. Notes ring longer: of the 52 fundamentals on frets 0 to 12 at velocity 80, 47 decay more than 0.5 dB/s slower and one faster (the G's 3rd fret, 7.7 dB/s against 6.7). The E's fall 5.8 to 9.6 dB/s (8.0 to 11.6), the A's 1.5 to 5.8 (1.9 to 7.9) and the D's 1.6 to 7.2 (1.9 to 10.2). Two seconds after the stroke the A's 5th fret has fallen 9.8 dB (16.2; a recorded Precision's 7.5), the D's 4th 8.1 (15.4; 7.8) and the G's 4th 10.8 (14.4; 7.4). The owner chose it by ear over 3.4.0's neck and over the same neck 1.5 times as stiff (`Docs/decisions.md`).
- **Each string meets the neck where it lies.** The second bending twists as it bends, and Fleischer read it under each string at the nut: the 114 Hz mode stands highest under the E and A strings, the 141 Hz mode under the G. Every string now hears its own side of it, the twist fading toward the body. The dead spot players know on such a neck is where he found it, at the G's 5th to 7th frets, whose fundamentals fall 8.9, 10.1 and 13.4 dB/s (9.9, 11.3 and 13.2), and the open A's octave, under the 114 Hz mode, falls 9.7 dB/s (3.1) where the two recorded Precision sessions' fall 10.6 and 1.5.
- **Tuned again at rest, same −11 VU.** The E rings longer and stretches further at the ordinary stroke, so the open strings rest 2.67, 2.00, 1.58 and 1.79 cents flat (2.34, 2.09, 1.54 and 1.72) and still read in tune once the attack has passed. Notes that ring longer read hotter on Reason's meter, ordinary playing −10.7 VU (−10.9), so full scale is 4.32 V at the jack (was 4.19) and ordinary playing reads −11.0 VU again; the amp is driven against the same full scale and meets the playing as hard as it did.

### 3.4.0 — 2026-12-10 — Life: one control for how much the hands vary

- **Life replaces Player noise.** One control, 0 to 1, for how much the hands move that no note asks for: each stroke's own touch and the fretting hand's landings, rubs and presses. At 0 the bass plays as a machine would, every stroke alike and no press at the attack. Its default, 0.5, is a professional's hands on a well-kept bass, and plays every stroke as 3.3.0 did but for the two noises below. Above it the strokes scatter wider as Player noise widened them from 0 to 1, and their force and place, which Player noise left alone, widen up to twice too, so a lively hand digs in harder now and then and meets the frets more: at Life 1 the frets' share of a fingerstyle groove rises 4 to 5 dB. Player noise p is Life 0.5 + 0.5 p but for that. `BasstraControls::playerNoise` is gone: a front end maps its control to `life`.
- **The fingertip's skin on the string.** Every finger stroke drags the skin over the string as it takes and lets it go, and a thumb stroke 0.7 as much; a pick, a slap and a pop do not. The drag is a noise shaped by a 1 kHz one-pole over a 100 Hz floor, at 1.5 % of the stroke's force at Life's default, in proportion to Life: silent at 0 and twice as much at 1. It is fitted band by band to two recorded Precision sessions (Zenodo 21701071, Eksternal II and Internal). Between the partials, 10 to 25 ms after the onset, its 0.8–1.3, 1.3–2, 2–3 and 3–4.5 kHz stand 79.9, 86.9, 88.3 and 92.9 dB under the note's 40–800 Hz (84.1, 90.8, 97.6 and 108.2 without it), against the sessions' 78.6 and 80.8, 88.6 and 87.7, 92.8 and 89.0, 95.2 and 90.7. From 25 to 200 ms it stays between the two sessions in each band. Chosen by ear over a version flat to 6 kHz (Docs/decisions.md).
- **Fingers moving on the strings squeak.** A released fretted finger sometimes glides on one to three frets before it lifts, as a hand moving to its next place does. A third of the releases glide at Life's default, up to two thirds at Life 1 and none at 0. Release noise sets how hard the finger presses, and there are no glides on open strings, under the palm, on all notes off or on the first release after a reset. The force over each wrap now grows in proportion to the slide's speed, as Pakarinen, Penttinen and Bank measured on wound strings (JASA 2007), where it stopped growing above 0.1 m/s. Its level is pinned to the Rickenbacker training set's seven recorded finger squeaks (4.8 to 9.1 dB under its notes, the loudest 50 ms of 1–6 kHz against a note's first 0.5 s), read as fingers moving at a slide's press, so a glide at a shift's lighter touch stands 6 dB under them. Over 60 notes on the E, A and D at frets 5 to 12, the 19 that glide read a median of 12.4 dB under the note, from 3.2 to 31.7 (testReleaseGlides), where a glide had read 46 to 51 under. That press was chosen by ear over one 6 dB louder (Docs/decisions.md). The Lookahead's shifts squeak alike. The release brush and fretted slides keep their readings: the brush presses 0.056 N (1.2), which holds its 2–8 kHz at the release 47.4 dB under the note (47.6), and a fretted slide 0.014 N.

### 3.3.0 — 2026-12-10 — digging in brightens the note, as recorded basses do

- **A finger digging in lets go as a pick does.** Past velocity 90 the fingertip leaves the string faster than its stiffening alone says, until at velocity 127 it leaves as a medium pick's tip does (0.73 ms at velocity 90 to 0.18 ms, log-linearly in the key's force); at velocity 90 and under nothing changes. Read against the owner's training set (`Tools/reference/dynamics_brightening.py`; 2.5–6 kHz on 35–300 Hz over each note's first 200 ms, the mean over notes): from velocity 64 to 127 the finger brightens 19.0 dB (9.2 before) against MDM's Jazz Bass's 20.0 from its 062 layer to its 127, and from velocity 21 to 127 21.7 dB (11.8) against the Airwindows Rickenbacker's 20.2 and 20.9 (neck and bridge pickups) from its softest layer to its hardest. Its 800 Hz–2.5 kHz brightens 12.5 and 17.7 dB (9.0, 14.3) against MDM's 13.8 and the Rickenbacker's 10.2 and 8.8.
- **The thumb digs in too.** The thumb's broader pad, 2.2 times as slow as the finger's up to velocity 90, leaves from the same firm edge as it digs in: from velocity 64 to 127 its 2.5–6 kHz brightens 15.6 dB (7.6 before) against the Rickenbacker thumb's 17.3 and 19.0 from its middle layer to its hardest, and from 21 to 64 −1.8 dB (unchanged) against −0.9 and 2.9.
- **The hard stroke's ceiling.** BasstraPerformerTests' 0.5.0 check on the open A from velocity 40 to 115 (1.2–3.5 kHz on 35–110 Hz) reads 16.0 dB (8.1 before); its bound now stands at 19.5, the least of the training set's open A from softest layer to hardest (the Rickenbacker 19.5 and 24.6, MDM 33.6), where it stood at 12 against shrill spiking, read from no recording.

### 3.0.3 — 2026-12-08 — ProtocodusDSP v0.26.0 adoption and setter NaN safety

- **Shared DSP primitives (`ProtocodusDSP` v0.26.0 / `2fcb6b8`).** Adopted `QuinticStep`/`QuinticDerivative` and `SettlingGlide` in `BasstraPerformer` (bit-identical), `PolyBlep<double>` in `BassString::rubbing`, and `DesignResonator` in `BassNeck::prepare` (introducing ~1 ULP rounding differences in neck resonator coefficients and wrap-ridge PolyBLEP).
- **Setter & damper impedance sanitization (`BassString`, `BasstraEngine`).** `BassString` (`prepare`, `setTuning`, `setDamper`) and `BasstraEngine` (`prepare`, `setBend`) clamp finite out-of-range inputs and fall back cleanly on `NaN`/`Inf` or non-positive rates, and `BassString::placeDampers` guards against `spec == nullptr` and `!(characteristicImpedance > 0.0)`.
- **Level parity vs. 3.0.2.** `BasstraLevels` remains unchanged at `-11.00 VU` typical (`-2.81 dBFS` peak before the limiter) and `-1.77 VU` loudest (`-0.85 dBFS` peak).

### 3.0.2 — 2026-12-07 — open-join bleed fade and NaN safety

- **Open-join bleed fade (`BassString`).** When a fretted note lifts toward an open string, the saddle-end DC bleed now fades smoothly to zero over the 1.8 ms lift and stays off until the open-join drain completes (moving open-join render tails by up to `-38.1 dBFS` peak, `-52.9 dB` RMS).
- **Control and jack NaN safety.** `BassBridge` (`setBend`, `setPress`), `BassCircuit` (`prepare`, `setControls`, `process`), and `BasstraEngine::setMasterTune` sanitize non-finite inputs, and the oversampling decimator clears non-finite jack samples to silence (`0.0f`) instead of passing poisoned values downstream.
- **Bit-exactness vs. 3.0.1.** `StateSpaceCircuit<4, 1, 1>` (`Double2` arithmetic, differing by up to `2.8e-17` across `44.1–384 kHz`) and removing the `jackToLimiter` rescale round-trip via `LimiterSettings::ceiling` (changing samples by ~1 ULP and eliminating post-division ceiling overshoot; `-138.5 dBFS` combined refactor difference) mean `3.0.2` renders are not bit-identical to `3.0.1`.

### 0.9.0 — 2026-12-04 — a rounder, boomier low end, and a String age control

- **The low E's fundamental dies as a recorded Precision's does.** The E's own fundamental decay is 12 s (was 52, twice Fleischer's whole-signal reading, which follows the slower second partial). On the P-bass benchmark (velocity 80, 48 kHz) the open E's fundamental T60 is 7.5 s (14.9 before; Eksternal II 7.5, PBF 7.2) and its 35–200 Hz falls 6.3 dB from the first 200 ms to 0.6–1.2 s (3.3 before; Eksternal II 9.4); the slackened B0's 35–300 Hz T60 is 9.3 s (21.1). The E's frets 12, 15 and 19 now ring 6.5, 6.1 and 5.0 s (Eksternal II's 12th 5.7); the A, D and G keep their decays, their frets 12 to 20 holding 8.39 s or more (the A's 20th).
- **The neck's broad floor at Fleischer's height, capped at 2.0 ms/kg** (it stood at half): the four 5th frets' 35–200 Hz falls 7.5 dB over the same span (5.5 before), while capping the 3.5 ms/kg dip at frets 6 to 8 keeps zero fundamental dead-spot flags across all 84 frets.
- **Soft strokes pluck nearer the neck, hard ones dig in nearer the bridge.** The fingers and the thumb reach +35 mm past the Pick position control at velocity 58 and below and −15 mm at 122 and above, a straight line in the key's own force between (velocity 80 +19 mm), each note of a chord by its own key; the pick does not move. The open E's fundamental takes −6.5 dB of the first ten partials (−7.3; Eksternal II −7.9), the open strings' 3rd partial stands +0.2 dB on the fundamental (+1.5), and a velocity-40 note's fundamental share stands 2.1 to 2.8 dB over a velocity-115 note's. Over Sound On Sound's low phrase dug in, every band stands within 1.4 dB of the recording (2.1 before).
- **The pad leaves a little slower, 0.78 ms at the ordinary stroke** (0.60), giving back part of the 800 Hz–2.5 kHz the reach brings (testFingersAndPick reads 7.3 dB darker than the pick at 1 kHz, over IDMT-SMT-Bass's 7.1 least bright bass); dead and damped strokes keep their calibrated thump, and the pick's edge click is eased from 0.26 to 0.23 so Sound On Sound's picked outro clears within 2.0 dB across all six bands (benchmark max 1.52 dB, phrase_spectrum 1.92 dB).
- **String age**, a new control from 0, a fresh set (the default, unchanged), to 1, a worn one: the wound strings' wraps lose 400, 250, 80 and 40 dB/s at 2.8 kHz more on the E, A, D and G. At 1 the open E's 800 Hz–5 kHz 60–200 ms into a note stands −38.9 dB of the note (−28.3 fresh) and falls 13.2 dB from its first 60 ms (5.1); the open A's −34.0 and 8.1 (−28.9, 4.2); the D and G change by under 1.1 dB (the D's 3rd and 5th frets 1.2). It reaches ringing notes within a control period, in tune, without a click and free of NaN/subnormals across all values down to machine epsilon, resets bit-identically at worn ages, and agrees across 44.1 to 192 kHz within 0.25 dB in overall level (up to 2.5 kHz and 800 Hz–5 kHz at velocity 80; single low bands spread up to 0.46 dB at velocity 127) and within 0.65 dB at 2.5–6 kHz when worn.
- **The string's loss filter meets its table at every rate.** Its roots are held inside the unit circle by their own size rather than by their ratio, so a decay the table asks for is met within 0.002 dB/s at 44.1 to 192 kHz (a shorter eighth-harmonic decay on the low strings had missed by 4.7 dB at 192 kHz); the shipping table sounds as before.
- **A note let up within the fretting finger's press no longer clicks.** A key up inside the 1.8 ms press of a key down that came just as the last note's lift ran out restarted the lift from the fret, the fingertip's pulp at its whole stiffness, on an end still moving: the G's 5th fret, re-pressed 15 ms after its key up and let up 0.3 ms later, burst −24.3 dB re its note in 1–8 kHz, 6.2 dB over the same re-lift after the press. The lift now goes on from where the last one left the end, and that note reads −30.8 dB; every ordinary note renders as before, bit for bit.
- **Same −11 VU.** The shorter low E and the reach leave typical playing 0.44 dB quieter, so full scale is 4.19 V (was 4.42): ordinary playing reads −11.00 VU (peak −2.81 dBFS) and the loudest −1.77 VU, its peaks −0.85 dBFS, 0.35 dB under the limiter. The open strings are retuned at rest for the ordinary stroke (each within 0.01 cent over 0.4–0.8 s).

### 0.8.0 — 2026-12-04 — a finger that plucks, a round fundamental, no two strokes alike

- **The finger plucks the string rather than striking it.** The finger and the thumb hold the string aside at the whole force of the stroke and let it go, as a finger slow beside the string's own release speed does; until now the finger shoved the string with 0.6 of its force for about a millisecond before letting go, a strike 6 dB an octave brighter than a pluck. On the open E at velocity 80 the fundamental's share of the first ten partials over the first 100 ms moves from −10.3 to −7.5 dB (the Zenodo Precision sessions −8.9 and −9.8), the 7th and 8th partials from −2.1 and +0.2 to −9.0 and −8.1 dB on the fundamental (a pluck there gives −11.4 and −8.4), and 2.5–12 kHz 100–250 ms on falls from −51.9 to −56.7 dB under the body. Read from its first pulse, the attack's crest is 8.4 dB (recordings 6.8 to 9.4; 10.4 struck). Over Sound On Sound's clean Precision DI (low phrase, fingers) the bands stand −5.3, −2.1, −11.3, −23.1, −42.2 and −60.9 dB of the whole from 35 Hz to 16 kHz against the recording's −6.5, −2.1, −8.1, −21.5, −41.0 and −57.8 (struck: −9.3, −1.2, −9.4, −23.2, −37.8, −55.3).
- **A pick without the glass.** A pick's edge skims a bass's thicker wraps at the full depth fitted on a Strat. At one velocity a picked note now stands level with a plucked one (open E −1.0 dB, the A's 5th fret +0.4 by RMS at velocity 80; −3.6 and −2.2 before), its peaks 6 to 8 dB over. On Sound On Sound's picked outro the phrase's six bands stand within 2.0 dB of the recording's, both as the P-bass benchmark reads the whole phrase (2.5–6 kHz 1.6 under, 6–16 kHz 2.0 over) and over its first 12 s (2.0 under, 1.0 over), and its third octaves from 630 Hz to 8 kHz within 3.3 dB. The edge's click (one cycle under a half sine over the release's first two thirds) and its ripple over the wraps both push nothing on average, so they add their 2.5–8 kHz without moving the release's corner: the ripple's mean, left in, had held 2.5–6 kHz 2.9 under, and a click less the mean of its first half only gave it a net push. A palm-braced stroke keeps more of the edge as the palm presses, so palm-muted picking keeps its click.
- **A pad as wide as a fingertip, leaving a little quicker.** The finger presses the string along 8 mm and the thumb along 12, a raised cosine whose first null stays where the wavelength is its width (8.9 kHz on the open E for the finger); read at up to nine points rather than three, it no longer comes back to unity at half that wavelength (the three-point window's lobe at 18 kHz), so above the null the comb stays down; the pad leaves the string in 0.60 ms at the ordinary stroke (1.0 before), which keeps the low phrase's 800 Hz–2.5 kHz bark within 2 dB of Sound On Sound's and the finger 7.3 dB darker than the pick at 1 kHz, as the least bright of IDMT-SMT-Bass's basses is.
- **The frets growl when dug in.** The bass is set up where a whole-force pluck can swing: each string's saddle line at 1.15 of Fender's factory line over the frets, the G's at 1.43, so the open E's fundamental grows 9.0 dB from velocity 40 to 115 and its level 11 dB to velocity 110, holding within 0.3 dB above as the row takes its share. The finger first meets the frets at velocity 110, 105 and 115 (the open E, the A's and the D's 5th frets) and about 122 on the G's 12th, whose 2.5–6 kHz steps 4.7 dB per 8 velocities from 120 to 127 (6.4 at 1.40), and the frets meet the string as a row, pushing harder the further it swings past the first. The "kissed from 75" of the low action is gone: with the true pluck that action choked the level, and bringing the kiss back would need a different row law (Known gaps).
- **Fret buzz is the same at every sample rate.** The string's contact with the frets is solved exactly between samples, at the crown's own place between the string's grid points, and its damping grows with how far the string presses in. The finger's push is solved exactly too, and the finger lets go within the sample its force reaches its limit, so a stroke swings the string alike at every rate. Across 44.1 to 192 kHz the 0.8–2.5 kHz and 2.5–6 kHz bands agree within 0.1 and 0.4 dB at every velocity from 40 to 127 at the benchmark's five places (they differed by up to 7.7 dB). The E and A strings at 192 kHz are no longer under-dispersed.
- **No two strokes alike.** Every stroke after the first takes its own release and fingertip grain (and a pick its own grip and push), and the index and middle fingers are two fingers: the middle lands 6 mm further from the bridge with a softer pad that leaves the string 20 % later and drags less grain off the wraps, and is leaned on a little harder. Eight repeated eighths at velocity 90 on the open E, the open A and the A's 5th fret spread 2.6, 1.7 and 1.5 dB in their 0.8–2.5 kHz share from note to note (0.85 to 1.2 before), the index and middle fingers stand 3.4, 1.7 and 0.8 dB apart there, and their level spreads about 2 dB. The first stroke after a reset still lands exactly where the controls put it, and Player noise widens all of it.
- **A fingertip on round wound strings.** The plucking pad drags its skin over the wraps as it rolls off, a soft grain at 2 to 3 kHz on the E and 6 to 9 kHz on the G that grows faster than the stroke, about as its velocity squared. Its first 15 ms of 2.5–6 kHz rise up to 3 dB and stay about 5 dB under a pick's; the thumb takes a third of it.
- **Fret noise you can hear.** Without the lookahead the fretting finger now lands with the pick, as fast as the stroke is hard, never before the note: on the A's 5th fret it adds 1.3 dB of 2.5–6 kHz at velocity 40 and 1.1 at 80; with it, the press ahead of the note lands as hard as the stroke will be (its 2.5–12 kHz peak −78 dBFS at velocity 40 to −62 at 120 on the A's 5th fret, −51 at every velocity before). A fretted note let go chatters on its fret while the finger lets it up 1.15 mm over the 10 to 30 ms of its lift, its unloading fingertip still holding the string's end, so that the end comes back onto the crown gently: the loudest 4 ms of 1–8 kHz after the key up stand 32.8 to 39.3 dB under the note on the D and G and 38.0 to 42.6 on the A at velocity 80 and 90, frets 3, 5, 7, 9 and 12 (32.1 to 39.6 and 38.1 to 43.3 across every fret from 3 to 12), at 48 and 192 kHz within 0.9 dB of each other (the E's 3rd and the A's, D's and G's 5th frets at velocity 80 within 0.4 at 44.1, 48, 96 and 192 kHz; the G's 5th fret at velocity 80 33.0 to 33.3, 22.6 before; the G's 3rd at 90 35.3 to 35.6, 18.3 before): the string's end goes over to the lifting fingertip in 3 ms, a note re-plucked inside its own lift brings the end back to the fret with the fingertip's pulp and the crown still holding it, their hold fading over 1.8 ms rather than dropped in one sample (the D's 3rd and the G's 5th fret re-plucked 2, 5 and 10 ms after the key up at velocity 70 and 100 stand 1.4 to 6.1 dB over a fresh pluck's first 15 ms of 2.5–12 kHz, 8 to 19 before; a re-lift inside that ramp keeps the pulp stiffness share continuous and the lift monotonic), and a lift that ends with the string still pressed on the crown lets it go over 1.8 ms too (the loudest releases at velocity 100 to 127 now 23.7 to 26.0 dB under the note, 20.9 to 21.8 before), the brush follows its stroke at every rate rather than a control period behind, and the skin's roughness is the same at every rate; an open string's brush stands at the top of IDMT-SMT-Bass's release floor, 56 dB under the note (61 before). Release noise scales both from silent to full. Slides and shifts rub 4 dB harder from an ordinary touch on, and every fretted stroke lands a little sharp, settling within 90 ms.
- **A custom-shop neck without the copy's dead spots.** The neck is a stiffer, well-made quartersawn maple neck in a tight pocket, drawn from Fleischer's measured Action Bass copy rather than copying it: its second bending rises from 114 and 141 Hz to 139 and 172 Hz at a third of the copy's height, the floor stands at half, and both fall away toward the heel. Every string still meets the wood (the copy's dead spots keep 15 to 61 % of its conductance). Across every string and fret, the P-bass benchmark's dead-spot flags (a note's fundamental, 2nd partial, 35–300 Hz or 0.8–2.5 kHz T60 under 0.6 of its string's median) go from 25 to 9, none of them a fundamental: the G's 5th fret holds 8.7 s (4.9), the E's 19th 9.0 s (5.1) and the A's 15th 11.1 s (6.0).
- **Upper frets lose their mids as a real neck takes them.** The neck's third bending, which Fleischer saw near 300 Hz, now stands at 433 Hz under frets 1 to 12, where a neck held tight in its pocket puts it (2.8 times its second bending, as a beam clamped at one end) and where the Zenodo Precision sessions' fretted notes lose their 320–640 Hz partials twice as fast as the open strings. The 3rd partial at the 12th fret decays in 4.0 to 6.0 s (median 4.6 s; recordings 2.2 to 5.5 s), where the D's and G's held 13.0 and 9.5 s. The G's 12th-fret 2nd partial, just under the mode at 392 Hz, keeps 8.2 s (recordings 7.9 and 13.8), and no fundamental on any string or fret loses 1 % of its T60. The G's 14th fret, whose 2nd partial lands on the mode, keeps it 3.4 s.
- **Same −11 VU.** The plucked string runs the jack 0.7 dB hotter than 0.7.0's, so full scale is 4.42 V (was 4.10). Ordinary playing reads −11.0 VU and the loudest −2.0 VU, its peaks 0.9 dB under the limiter; the amp is driven by the jack's volts, and its output is re-read so its Clean channel reads −10.7 VU and its Overdrive stays over −13.

### 0.7.0 — 2026-12-04 — the dry P bass's bark, sustain and buzz back on their sources

- **The finger's bark and wrap are back.** The finger plucks as IDMT-SMT-Bass fitted it, without the contact width, rounder release, softer grip and weaker push 0.5.0 stacked on top. The solid-body warmth shelf, which no measurement named, is gone. The pickup reads the string's swing toward the poles with its fitted across-axis share (0.58, which 0.5.0 had cut to 0.21) through one pole's width (4.95 mm). Against the Zenodo Precision sessions at frets 0, 5 and 12, the 0.8–2.5 kHz band moves from −44.9 to −34.9 dB of the note (recordings −30.0 and −36.5), 2.5–6 kHz from −63.8 to −53.5 (−59.7, −58.5) and the mix-cut ratio from −38.8 to −30.9 dB (−26.4, −33.7).
- **A harder stroke is a brighter one.** The fingertip's pad springs off the string sooner the harder it presses, as fingertip pulp stiffens with force; at the ordinary stroke it is the fit's 1.0 ms. A stroke hard enough to reach the frets buzzes on them through a passive spring-and-dashpot contact, so the clank grows with the stroke rather than switching on.
- **Upper frets sing and sustain.** The wraps' loss is no longer counted twice over the measured top. The open strings' decays are Fleischer's again (52 to 62 s, the G 36), and the neck's conductance is read off his curves again, broad floor included. The G's 19th and 20th frets keep their 2nd and 3rd partials 18 to 33 dB under the fundamental in the first 100 ms, where they had fallen 37 to 54.
- **Buzz where the string runs low.** A fretted string's clearance over the crowns now falls toward the fretting finger, not toward the saddle.
- **Strings even from the pickup alone.** The per-string trims fitted to a Yamaha BB604 are gone: at one stroke the E, D and G stand +1.6, −0.4 and −1.8 dB on the A, within two recorded Precision sessions' span. Slap and pop no longer scrape the wraps as a pick's edge does; the thumb is warm, not dull.
- **Same −11 VU.** With the shelf gone the jack runs 4 dB lower, so full scale is 4.10 V (was 6.60). Ordinary playing reads −11.3 VU and the loudest −1.4 VU, and the amp is driven exactly as hard as before.

### 0.5.0 — 2026-12-02 — acoustic, pickup & bass amp realism overhaul

- **Full, round fundamental & controlled upper harmonics (`BassString`, `BasstraEngine`, `BasstraPerformer`).** Added symmetric magnetic pickup aperture (`BassString::setTapAperture`, 4.5 mm on Precision split coil), distributed pluck contact width (`contactWidthMetres`) and smooth raised-cosine fingertip slip (`fleshShape`) in `BassString` + `BasstraPerformer`, plus a solid-body wood warmth shelf in `BasstraEngine::stepCircuit` and reduced single-coil flux asymmetry (`acrossShare` 0.58 → 0.21). Finger DI matches Yamaha BB604 & IDMT-SMT-Bass within ~1–2 dB in `35–110 Hz`, `110–300 Hz` and `300–1200 Hz` (`15–60 ms` envelope `+2.98 dB`, `H1 T60 ~15.45 s`) without velocity-115 shrill spiking.
- **Natural Pick & fretted sustain.** Enabled roundwound wrap lowpass (`wrapLoss` 9–11 dB/s at 2.8 kHz), softened plectrum corner/wrap scrape, and rebalanced neck Modes 0 & 3 conductance plus `fretFingerLoss` (`1.17 → 1.04`) so Fleischer's four dead spots hold while fretted notes sustain naturally and Pick `3.5–16 kHz` drops ~17 dB down to `-59.7 dB` matching real bass recordings.
- **Progressive fret rattle, `-11 VU` calibration & Electry `#134` fixes.** Softened unilateral fret-crown collision into a progressive cubic Hunt-Crossley curve, cancelled zero-lag `coilPickOverlap` self-injection when plucking directly over a pickup pole, guarded `isJoiningOpen()` plucks during open-join settling, updated `BasstraPerformer::voltsAtFullScale` to `6.60 V` (`-10.77 VU` typical, `-2.99 VU` loudest), and pinned `ProtocodusDSP 0.7.1` (`be28fc4`) with warmer bass cabs and low-mid amp voicing (`BassAmp` gain staging aligned cleanly).

### 0.4.0 — 2026-12-02 — shared ProtocodusDSP amp/cab/room rig, no standalone FX

- **Shared `ProtocodusDSP` amp rig (`BassAmp`).** Replaced the local amp, speaker load, cone radiation, room FDN, dual-mic and halfband code with a thin wrapper over `ProtocodusDSP::rigs::AmpStage` / `AmpRig` (`0.7.0`), keeping `TubeStudio`, `RockStack` and `SolidPunch` heads (`Clean`/`Overdrive`/`Distortion` with sub retention), `Cab115`/`Cab810`/`Cab410` enclosures, dual stereo mics and click-free automation aligned to `-11 VU`.
- **Dry DI & pure amp path (`BassFx` removed).** Deleted `BassFx.{h,cpp}` and `BasstraControls::fx` (compression, chorus and post-EQ removed) so only the shared amp/cabinet/room simulator sits behind the jack, with `outputGain` running strictly post-amp before the limiter.
- **8 kHz fuzz fix & portfolio checks.** Fixed an 8 kHz `DiffuseField::Prepare` corner edge via `ProtocodusDSP 0.7.0` and verified `BasstraDSPCxx17`, `Basstra.BassAmp`, `Basstra.ParameterReach`, `Basstra.ParameterMatrix`, `Basstra.CpuBudget`, `Basstra.DspFuzz` and ASan/UBSan.

### 0.3.0 — 2026-12-02 — bass amp, techniques and release realism

- **Release realism & neck refinement.** Eliminated the fretted-release 2–8 kHz click via smooth lift/damper ramps and an impedance-matched open-join drain in `BassString`; scaled per-string release resistance and lift flesh impedance to IDMT-SMT-Bass targets so D and G decay naturally instead of choking (`~-26/-23 dB` open, `~-29/-26 dB` fretted at 50 ms); added passive unilateral fret-crown rattle/clank on hard plucks, slaps and pops; refined neck 114/141 Hz mode Q and nut/low-fret coupling so Fleischer dead spots hold without excessive detuning.
- **Bass amp, cabinet & room (`BassAmp`).** Built on `ProtocodusDSP`: 3 amp models (`TubeStudio`, `RockStack`, `SolidPunch`) with 2× oversampling, dynamic B+ sag and `LinearCircuit` electro-mechanical speaker load interaction, `Clean`/`Overdrive`/`Distortion` channels with phase-coherent parallel sub retention, 3-band bass tone stack + contour, and 3 bass cabinets (`Cab115`, `Cab810`, `Cab410`) with baffled radiation in `StudioRoom` and dual stereo microphones, cleanly bypassable to bit-exact dry DI (`BasstraPerformer::render(left, right, samples)`).
- **34-inch bass biomechanics & techniques.** Simandl `1-2-4` lower-neck fingering (frets 1–5) smoothly transitioning to `1-2-3-4` higher up with shift cost and muddy high-fret E/A avoidance; alternating `i`/`m` fingerstyle, descending string-crossing raking, and floating-thumb lower-string muting; calibrated `Staccato` (MIDI 9), `Finger` (10), `Thumb` (11), `PickDown`/`PickAlternate` (12–13), `Slap` (14) and momentary `Pop` (15 held).
- **Portfolio tests & CPU budget.** Added `Basstra.ParameterReach` (U11), `Basstra.ParameterMatrix` (`fuzz`), `Basstra.DspFuzz` / `Basstra.DspFuzzReplay`, `Basstra.CpuBudget` (`perf`, keeping DI & worst-case 8×10 dual-mic well under 10% of one core), and ASan/UBSan verification.

### 0.2.2 — 2026-12-01 — the P bass, played with the fingers

- **A bass now, not a guitar.** Electry 2.11.4's six-string engine (`f39d44e`), rebuilt for four roundwound strings (.105 to .045) on a 34 in scale, a bolt-on neck with its measured dead spots, a fixed bridge and a Precision split coil through its passive Volume and Tone. The guitar's strings, pickups and switching are gone; Volume and Tone are the bass's two knobs.
- **Played with the fingers, as IDMT-SMT-Bass's three basses are.** The attack's brightness, dead notes, releases, harmonics and each string's level are read from those recordings (How it works).
- **Idle strings rest under the hands.** Strings not being played no longer ring along through the neck and pull the note a few cents flat. The owner chose this, and could not tell the two apart by ear (`Docs/decisions.md`).
- **Open strings stop when let go.** The plucking hand comes back to rest on a released open string, as a bassist stops one; the low E no longer rings on as a harmonic.
- **Every note in tune.** Every key from the low E to the G's 20th fret plays within 2.5 cents of equal temperament once its attack has passed, and each harmonic within 2 cents of the same partial plucked on its string.
- **Only the bass's own keys sound.** MIDI 28 to 63, the open E to the G's 20th fret, and 23 to 27 on the E slackened to the key; the keys above and below are silent, as the owner asked for a bass. The keyswitches sit on MIDI 0 to 22 (`BasstraPerformer.h`).
- **Electry's playing level.** Ordinary playing reads −11 VU on Reason's channel meter, as Electry's does; it read −17.4. Front ends take 4.57 V at the jack as full scale (`BasstraPerformer::voltsAtFullScale`).

---

## How it works

Basstra and [Electry](https://github.com/protocodus/virtual-instrument-electry#how-it-works) share two components in ProtocodusDSP 0.105.0. `Filters/WaveguideDesign.h` fits the string decay and dispersion filters. `Pickups/MagneticPickup.h` converts motion in two planes to coil voltage. Basstra supplies the bass string measurements, the wider dispersion search range and the P and J pickup geometry. Each string and coil has its own motion history.

- **Strings.** A two-plane digital waveguide per string with stiffness dispersion and tension modulation. Stiffness and loss are read from IDMT-SMT-Bass: the open strings' inharmonicity (B from 7.8e-5 on the E to 3.1e-5 on the G) and each partial's decay, on bass 3, with the top octaves from the other two basses. Fretting stretches the string over the fret's crown under Fender's setup heights. One contact at the last fret represents the whole row. It pushes back in proportion to the square of how far the string presses into it. The model estimates when contact starts and ends within each sample.
- **Neck.** The neck of Fleischer's measured Action Bass, a Precision copy, at its corrected height (his 2006 report: the bass reports print every admittance 3.16 times too large): its first bending (39 Hz), its second bending's pair (114 and 141 Hz), a broad floor and a resonance at 433 Hz, each with a conductance by fret, and the pair by string too, as the neck twists. Every string hears the neck where it is fretted and gives it a share of its sustain. The same bending modes move the pickup mounts. The J's bridge pickup moves less than its neck pickup, and each half of the P follows the body beneath it.
- **Pickup and wiring.** The P is the Precision's split coil, its halves 149 and 124 mm from the saddle as measured on three Precisions, two poles per string, read through a flux law against the string's distance from the poles. The coil (10.5 kOhm, 5.9 H, Fender's), its winding capacitance and loss, and 250 kOhm Volume and Tone pots drive the jack via a matrix-exponential linear-ramp state-space step (`protocodus::dsp::circuits::StateSpaceCircuit<4, 1, 1>`). The J reads each string at two places, its neck and bridge coils (Fender's Pure Vintage '62 Jazz set, 15.5 and 6.4 cm from the saddle), through the vintage two-Volume wiring and one Tone (`StateSpaceCircuit<6, 2, 1>`). Each string's level against the others follows from the set gap, the flux law and the strings' steel alone, within the span of two recorded Precision sessions.
- **The player & amp.** The performer models 34-inch Simandl `1-2-4` to `1-2-3-4` fingering transitions, idle-string and floating-thumb muting, `i`/`m` alternation and descending raking, and a finger and thumb that pluck at the stroke's whole force, and pick, slap, pop and staccato strokes. After the first stroke every stroke has its own touch, index and middle fingers differ, the fingertip drags a grain off the wraps, the fretting hand is heard: landing with the pick, rubbing as it slides and chattering as it lets a note go. Life scales how much all of it varies, from none at 0 through its default to twice as wide at 1. A stereo bass amp, speaker load/cabinet/room rig (`BassAmp`, wrapping `protocodus::dsp::rigs::AmpStage`, `External/ProtocodusDSP` `0.105.0`) sits behind the jack, bypassing bit-exactly to dry DI when off.
- **Output.** The portfolio's shared stereo `OutputStage<2>` after the jack and amp (`outputGain` applied post-amp), configured directly in volts via `LimiterSettings::ceiling` as transparent insurance. The host takes 4.57 V at the jack as full scale, so ordinary playing reads −11 VU on Reason's meter, as Electry's does, and its attacks stay under the limiter.

## Known gaps

- **Playing technique.** A 50 ms preview can anticipate a single
  connected descent of up to two frets on the same channel. Reach costs,
  the 300 ms rake window and the pop's 85% to 100% preload are estimates.
  The added variation at full Player Noise is bounded to 4% in pick
  force, 2% for fingers and 2 mm in pick position. It vanishes at zero.
  The model's initial lift follows string tension and position. It has
  yet to be verified against measured finger travel.

- **Switching oversampling mid-note mutes ringing strings.** Changing
  oversampling re-runs `BasstraEngine::prepare()` and `reset()`, clearing the
  string rails while restoring held fret and bend tuning for the next stroke.
- **The J bass includes a player’s touch.** Choosing J also selects a
  softer finger release for new ordinary finger strokes. The fraction of
  the contact that rolls away and the extra time it takes are estimates
  fitted to two recorded layers. The player’s force and pickup blend
  were not measured. The hardest notes can brighten more rapidly than
  that recording in the 0.8–2.5 kHz range. See the
  [velocity comparison](Docs/validation/fender-2026-12-12.md).
- **P and J only, presets & demos to come.** Future instruments and voices: the Active and Short basses, a 1970s J's bridge coil (about 1 cm nearer the bridge), a true five-string low-B construction (MIDI 17 solo reserved), fretless, factory presets and README audio demos (`audio` tier).
- **The sustain moves less than some recorded basses.** Two-plane beating now follows IDMT-SMT-Bass's `1.02 mm` shortfall (`0.54 Hz`, `1.87 s` period, `n = 114` `k = 1..4` fits), though equal-plane decay ratios and stationary finger/bridge coupling leave high-frequency wobble and micro-wander quieter than some live performances (`Tools/measure_life.py`).
- **The attack is cleaner than a recorded bass's above 4.5 kHz.** Between the partials in a note's first 100 ms, read against the note itself (`Tools/measure_life.py`), the owner's training set (Rick C and D, MDM 062, Low Fat) holds −20 to −24 dB of the note's 0.8–2 kHz and −8 to −22 dB of its 2–4 kHz, and the Zenodo Precision sessions −19 to −21 and −9 to −13; Basstra held −38 to −40 and −25 to −43, and with the fingertip's skin noise −25 to −29 and −21 to −22. Read in absolute bands under the note's 40–800 Hz, the skin noise puts it between the two Precision sessions up to 4.5 kHz and 8 to 12 dB under them above, which may be those recordings' own floor or the strings' stiffness above about 600 Hz (below). Those readings are 3.4.0's fit: since 3.5.1 the skin drags 16 dB under it, under both sessions in every band, at the owner's ask for a very subtle noise.
- **Upper partials on the low strings.** The open E uses eight first-order
  dispersion sections and the other strings use four. Their fit covers the
  first 15 partials below 4 kHz. Above that range the E still falls flat of
  the stiff-string prediction, by about 14 cents at partial 28.
- **Body and frets.** The motion between the last measured point on
  a Precision copy and the saddle is an estimate on both basses.
  Individual high frets and neck relief remain approximate.
- **Slap and pop.** The two falling local modes, their variation with
  register and pickup aperture at peak amplitude, and the loss on a single
  stopped-end return are estimates. So are hand placement, stroke force
  and velocity curves, per-string thump and midrange balance, pitch snap,
  winding drag, thumb damping and timing. A [comparison with a J bass](Docs/validation/slap-pop-comparison-2026-12-19.md)
  constrains the early brightness but does not measure those parameters
  independently. Sustained treble still varies from the [reference basses](Docs/validation/string-contact-2026-12-13.md).
- **Values borrowed from a sibling, the Stratocaster or a Jazz Bass, until a bass measures them:**
  - the pickup's flux law (a Strat single coil's, Novak et al.) and calibrated across-axis share;
  - the coil's winding capacitance and loss (Fender's '62 reissue Jazz coils);
  - the J's: its coils' winding capacitance and loss (Errede's '62 reissue measures, 86 and 76 pF, 0.85 and 0.91 MOhm, taken with Fender's listed inductance), its pots and tone capacitor (the P's), and each coil's reach on a string, the P's half's (the flux law, the gap and the volts per m/s), as nothing measures a J's;
  - the finger's stretch past the fret;
  - the share of each round trip a fretted note loses;
  - the velocity law;
  - how far a bend moves the string over the poles;
  - the palm mute's fit, the slide and bend timing, vibrato, the fretting finger's noises and the scatter of every hand gesture (all fitted on IDMT-SMT-Guitar's Stratocaster);
  - the plucking hand's rest on a released open string (the Strat palm's lightest rest).
- **Estimates, with their reasoning beside the code:**
  - the wraps' size (0.53 to 0.17 mm); the wraps' own lowpass stays off on a fresh roundwound set until a set's top is read string by string, and both `StringType::flatwound` and `String age` (`stringAge > 0`, adding midrange/high damping alongside `wornWrapLoss`) remain estimates voiced against open corpora until measured string by string;
  - the pickup's window along the string beyond its pole's width (the field's fringe);
  - the neck's twist along its length: under each string the second bending's pair is Fleischer's reading at the nut, and its twisting share is taken to fall in a straight line to nothing at the 16th fret, where the body holds the neck; he read the frets on the centre line only;
  - the neck's upper resonance (433 Hz, Q 12, 4.5 ms/kg at frets 1 to 12, falling to 0.07 of that by the 16th, none at the nut): its height is set where the 12th fret's 3rd partial decays as the Zenodo Precisions' do, and its shape along the neck is not known. The third bending Fleischer drew at 295 to 300 Hz is left out: his curves stop at 275 Hz, his nut readings bound it under 0.7 ms/kg there, and at 3.0 ms/kg, about what a beam's modes would give it, the G's 7th fret fell 20 dB in 2 s against 16 without it;
  - the neck is one copy's. The two recorded Precision sessions' second bending stands lower, between 104 and 135 Hz: their G string dies fastest at its 3rd and 4th frets (14 to 26 dB/s) and their open G falls 8 and 17 dB/s, where this neck's G dies fastest at its 7th fret (13.4) and its open G falls 2.6. The copy's D string, which Fleischer heard dead at frets 8 to 11, is not dead here: the conductances he printed do not explain it;
  - the body's own motion: the instrument swinging as a whole on the player (25 to 35 Hz) and the bridge's yielding (0.4 ms/kg at 39 Hz corrected, half a dB/s of the open E alone) are left out, so the saddle is rigid;
  - one contact at fret 20 represents the remaining frets until the finger stops the string there. The force grows with the square of how far the string passes the crown (1.6e6 N/m² on the E, scaled by each string's wave impedance), with Hunt–Crossley damping (1.0 s/m, a restitution of about 0.8 at 0.3 m/s). The setup's saddle heights (1.15 of Fender's line over the frets, the G 1.43) and relief (0.4 mm fretted, 0.5 mm open) are a buzz test's and not a bass's measured; the finger first meets the frets at velocity 105 to 120. The owner's "kissed from 75" is not met: with the true pluck, an action low enough for it chokes the level, and the row's law would need changing, unmeasured. The row comes in steeply wherever it meets the string: on the G's 12th fret its 2.5–6 kHz rises 3.9 dB over 8 velocities on the ladder (5.2 to 5.4 dB in the benchmark sweep's band at 1.43), sitting safely under 6 dB;
  - the fingertip pad's moving mass, held constant as the pad stiffens with force up to velocity 90; past it the pad leaves faster, to a medium pick's tip at velocity 127, read from the training set's velocity layers as a whole, which no recording separates from the frets' and the strings' share; where digging in starts is set to keep the earlier fits at velocity 80 and 90, and the finger's 800 Hz–2.5 kHz brightens 7 to 9 dB more than the Rickenbacker's (`Tools/reference/dynamics_brightening.py`);
  - the thumb's pad, 2.2 times as slow as the finger's, and its force, 0.88 of the finger's at one velocity;
  - the fingertip pad's contact on the string (8 mm, the thumb's 12), from a fingertip's size, and its release time (0.78 ms at the ordinary stroke), set between Sound On Sound's bark and IDMT-SMT-Bass's finger-to-pick contrast; the finger stands 7.3 dB darker than the pick at 1 kHz at the 5th frets, 0.2 dB over the least bright of IDMT-SMT-Bass's basses. The attack's steepest edge reads 1.59, 1.94 and 2.41 of the peak per ms on the open E, A and G against the Zenodo Precisions' 1.6–1.9, 1.9–2.1 and 2.1–2.3 (the E and A inside the recordings' spans, the G 0.1 over);
  - the plucking hand's reach with the key's force (+35 mm at 2.6 N to −15 mm at 6.2 N), voiced within Eksternal II's plucking places (about 150 to 203 mm, read from its partials as an ideal string's) and PBF's open E (about 235 mm). Repeated notes' 800 Hz–2.5 kHz now spread more from note to note at medium velocities, and the medium-velocity low phrase stands 4.3 dB under Sound On Sound's 300–800 Hz;
  - how much the low E's decay varies from bass to bass. Its own 52 s fundamental decay from 3.6.0 puts the loaded string near the Jazz Bass recordings. The two direct Precision sessions decay about twice as fast.
  - a pick's edge on a bass's wraps (three quarters of the Strat's depth, fitted on the attacks of Sound On Sound's picked Precision), and the palm-braced stroke's edge, which no bass recording here measures. Between its attacks that recording holds 2.6 dB more 6–16 kHz and 3 to 4 dB more 2.5–6 kHz than this model: the string's and the pickup's top, not the edge's;
  - the strings' run behind the saddle and the nut;
  - the action at the 1st fret (0.6 mm);
  - the tone capacitor (0.047 uF);
  - the ordinary stroke's force (3.6 N);
  - fretting-hand contact. Velocity approximates overall touch. The recordings do not separate the two hands. The following are playing estimates, with their [release measurements](Docs/validation/release-noise-2026-12-12.md).
    - At ordinary Life a brush or glide may accompany 32% of lifts after the first steady stroke. Without Lookahead, 7% of eligible lifts glide towards a point a quarter to three quarters of a fret away. A brush travels 35–100% of 2.5 mm, scaled down for a quicker lift.
    - With Lookahead the chance of grazing a winding increases by 1.5 percentage points per centimetre of travel up to 20% at ordinary Life. The estimated loaded speed limit is 0.55 m/s, varied between 55% and 100% of that limit for a shift. A 0.015 N reference touch applies to a shift. A live release glide uses half of it and a brush uses 0.056 N as its reference.
    - The pressure draw `p` contributes `2p/(1+p)`, Release noise `x` contributes `x(1+x)`, and Feel can add up to 50% to the touch. At Release noise 0.5 the estimated lift clearance is 2.3 mm for a firm note. It varies inversely with the squared control and relative stroke force, capped at 11.5 mm. Zero disables chatter.
    - A deliberate slide uses 0.0142 N. The pressure assumed for the recorded squeaks was chosen by ear. A band-limited ramp per wrap puts the peaks 8–13 dB above the loudest 50 ms, compared with 7–9 dB in the recordings.
  - a pick's force at one velocity (1.28 times a finger's for level balance), the fretting finger's landing with the pick without lookahead (28% of the action in 6 ms), how hard flesh rubs the wound strings (1.6 times the finger force), and attack pressure (at default Life, 0.3 of what Life 1 adds).
  - the strokes' scatter at Life's default, 0.8.0's voicing: the owner's training set holds one take of each note, so no two strokes of one note set it. The one set of repeated Precision takes that keeps its levels (Zenodo 21701071, session Eksternal II, 10 to 18 takes of each note; sessions Internal and Eksternal I are normalised to their peaks) spreads a note's first 100 ms by about 1.0 dB on frets 5 and 10 where it does not clip and 1.9 dB open; at Life's default Basstra spreads them 1.5 to 1.9 dB and 1.9 to 2.5 (12 and 30 takes, velocity 80). The index and middle fingers' difference gives 0.5 dB of it; the stroke's tilt (which moves every note's first 100 ms by 2.4 to 3.0 dB) and its force add about 1.3 dB each. One player clipping on three of the eight fretted notes does not say which to narrow;
  - each stroke's own touch (a finger's release within about 15 %, a pick's release, grip and push within 10 to 13 %, and its grain within a quarter), the index and middle fingers' split (6 mm, 5 % of force, 20 % of release, the middle's grain 0.7 of the index's) and the fingertip's grain on the wraps (1.3 mm of slip, its depth and growth with force): no bass recording here isolates them.

## Build

```sh
git submodule update --init --recursive
cmake -S . -B build-dsp -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build build-dsp --parallel
ctest --test-dir build-dsp -L unit --output-on-failure
ctest --test-dir build-dsp -L audio --output-on-failure
```

The audio test renders slap and pop on each P and J string and measures
how quickly the attack fades. It also checks the lowest notes at 96 kHz
with 1× and 4× oversampling. It runs from source with no sample library.

`BasstraDSPCxx17` builds the engine as the Rack Extension does (C++17, no exceptions or RTTI, `-fno-builtin`); `-DBASSTRA_ENABLE_SANITIZERS=ON` enables ASan and UBSan, and `-L perf` / `-L fuzz` run the CPU budget and matrix/fuzz suites.

## Licensing

Basstra is source-available under the PolyForm Noncommercial License 1.0.0 with an additional permission for official builds; see [`LICENSE`](LICENSE). Research it builds on is credited in [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md).
