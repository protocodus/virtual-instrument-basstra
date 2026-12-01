# Basstra

Basstra is a physically modelled electric bass, the sibling of Electry: its strings, neck, pickups and wiring are modelled from their physics and measured against recorded basses. Today it is a Precision-style bass played with the fingers; thumb, pick, slap and pop follow. Its engine is Electry's six-string engine, forked from Electry 2.11.4 and rebuilt at bass scale. It is DSP only for now, a JUCE-free C++17 engine with its tools; there is no VST3, AU, CLAP or standalone build yet. In Reason it will play as the Basstra Rack Extension, which builds this engine from a pinned copy of this repository.

## Audio demos

There are no demos yet: they arrive with the factory presets (Known gaps).

<!-- audio-demos-begin -->
<!-- audio-demos-end -->

## Version history

### Unreleased — 0.2.1 — the P bass, played with the fingers

- **A bass now, not a guitar.** Electry 2.11.4's six-string engine (`f39d44e`), rebuilt for four roundwound strings (.105 to .045) on a 34 in scale, a bolt-on neck with its measured dead spots, a fixed bridge and a Precision split coil through its passive Volume and Tone. The guitar's strings, pickups and switching are gone; Volume and Tone are the bass's two knobs.
- **Played with the fingers, as IDMT-SMT-Bass's three basses are.** The attack's brightness, dead notes, releases, harmonics and each string's level are read from those recordings (How it works).
- **Idle strings rest under the hands.** Strings not being played no longer ring along through the neck and pull the note a few cents flat. The owner chose this, and could not tell the two apart by ear (`Docs/decisions.md`).
- **Open strings stop when let go.** The plucking hand comes back to rest on a released open string, as a bassist stops one; the low E no longer rings on as a harmonic.
- **Every note in tune.** Every key from the low E to the G's 20th fret plays within 2.5 cents of equal temperament once its attack has passed, and each harmonic within 2 cents of the same partial plucked on its string.
- **Every piano key sounds, at its own pitch.** A0 to C8 all play: the seven keys under the open E on the E made longer, and those over the G's 20th fret on the G made shorter, within 2 cents. No bass reaches them. The keyswitches moved below A0, onto MIDI 0 to 20 (`BasstraPerformer.h`).
- **Electry's playing level.** Ordinary playing reads −11 VU on Reason's channel meter, as Electry's does; it read −17.4. Front ends take 4.78 V at the jack as full scale (`BasstraPerformer::voltsAtFullScale`).

---

## How it works

The engine is Electry's, rebuilt at bass scale: each block keeps Electry's structure ([Electry's README](https://github.com/protocodus/virtual-instrument-electry#how-it-works)) and takes the bass's own values where a source gives them. Every value is cited beside the code that uses it.

- **Strings.** A two-plane digital waveguide per string with stiffness dispersion and tension modulation. Stiffness and loss are read from IDMT-SMT-Bass: the open strings' inharmonicity (B from 7.8e-5 on the E to 3.1e-5 on the G) and each partial's decay, on bass 3, with the top octaves from the other two basses. Fretting stretches the string over the fret's crown under Fender's setup heights.
- **Neck.** Three modes under the frets (39, 114 and 141 Hz) and a floor, with Fleischer's measured conductances by fret: notes over a dead spot lose their sustain, and every string hears the neck where it is fretted.
- **Pickup and wiring.** The Precision's split coil, its halves 149 and 124 mm from the saddle as measured on three Precisions, two poles per string, read through a flux law against the string's distance from the poles. The coil (10.5 kOhm, 5.9 H, Fender's), its winding capacitance and loss, and 250 kOhm Volume and Tone pots drive the jack. Each string's level against the others matches bass 3's split coil.
- **The player.** The performer plans which string and fret each note takes, as Electry's does. The fingers leave the string over a fingertip's soft pad, 20 mm nearer the neck than a pick would, matching the recordings' finger-against-pick brightness. A dead note is a finger lying on the string, its flesh fitted to the recordings' dead notes. A released note's finger lets the string up off its fret through its own flesh, as the recordings' releases fall. A harmonic is a light touch at the node. The hands rest on the strings they are not playing, and the plucking hand stops a released open string. Every piano key sounds: a key under the open E plays on the E made longer, and a key past the G's 20th fret on the G made shorter, at its own tension; no bass has those notes.
- **Output.** The portfolio's shared output stage after the jack, a transparent limiter as insurance. The host takes 4.78 V at the jack as full scale, so ordinary playing reads −11 VU on Reason's meter, as Electry's does, and its attacks stay under the limiter.

## Known gaps

- **Fingers only, and no amp yet.** The plan, in order: the string hitting the frets; thumb, pick, slap and pop calibrated for the bass (the pick is still Electry's Strat pick); the J, Active and Short basses, five strings, fretless, flatwound and roundwound; the bassist's hands and MIDI map; the built-in amp, cab and room; then the Rack Extension.
- **No presets, demos or portfolio tiers yet.** The factory presets, the README demos (`audio`), the parameter matrix and fuzzing (`fuzz`), the parameter-reach test and the CPU budget (`perf`) come with the presets.
- **The keys past the 20th fret fade toward the top.** They play on a G stopped shorter than the coil's and the plucking fingers' reach (the coil sits 124 mm from the saddle; C8's string is 20 mm long), so from C6 up they sound 12 to 30 dB under the 20th fret's note, unevenly, and C7 to A7 fall 30 dB within 0.07 to 0.13 s. Every one sounds at its pitch. Moving the pluck and the coil in with the string made them quieter still; a stroke that swings the short string as far as the 20th fret's brings them within 10 dB but overdrives the top three keys, so it waits for a look at the shortest strings' ends.
- **A fretted note clicks as it is let go.** When the finger lets the string up, the string joins its open length in one step, and from 2 to 8 kHz the 30 ms around it stand 44 to 47 dB under the note; IDMT-SMT-Bass's releases show nothing there over their floor, 56 to 63 dB under. The join is Electry's waveguide, unchanged here; the fix belongs in Electry first.
- **The finger's one flesh stops the light strings too fast.** A fretted G let go stands 46 dB down 50 ms on, the recordings' 26 (the E and A match); a released open D and G 37 and 35, the recordings' 26 and 23.
- **The neck displaces partials near its modes.** The A's 2nd partial reads 5.7 cents flat under the 114 Hz mode, and the D's octave at its 1st fret 7 cents sharp over the 141 Hz mode. The neck's modes are measured; how far they pull a partial is the model's, not measured on a bass.
- **Values borrowed from a sibling, the Stratocaster or a Jazz Bass, until a bass measures them:**
  - the pickup's flux law (a Strat single coil's, Novak et al.);
  - how much of the string's swing across and along the body the coil hears;
  - the coil's winding capacitance and loss (Fender's '62 reissue Jazz coils);
  - the finger's stretch past the fret;
  - the share of each round trip a fretted note loses;
  - the velocity law;
  - how far a bend moves the string over the poles;
  - the palm mute's fit, the slide and bend timing, vibrato, the fretting finger's noises and the scatter of every hand gesture (all fitted on IDMT-SMT-Guitar's Stratocaster);
  - the plucking hand's rest on a released open string (the Strat palm's lightest rest).
- **Estimates, with their reasoning beside the code:**
  - the wraps' size (0.53 to 0.17 mm);
  - the strings' run behind the saddle and the nut;
  - the action at the 1st fret (0.6 mm);
  - the tone capacitor (0.047 uF);
  - the ordinary stroke's force (3.6 N);
  - the finger's brush as it releases a note (three times the Strat's).
- **Open questions in the strings.** The wraps' own lowpass is left off until the sets' tops are read string by string, and the three basses disagree on how a fretted note's loss grows with its pitch.

## Build

```sh
cmake -S . -B build-dsp -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build build-dsp --parallel 2
ctest --test-dir build-dsp -L unit --output-on-failure
```

`BasstraDSPCxx17` builds the engine as the Rack Extension does (C++17, no exceptions or RTTI, `-fno-builtin`); the default build includes it.

## Licensing

Basstra is source-available under the PolyForm Noncommercial License 1.0.0 with an additional permission for official builds; see [`LICENSE`](LICENSE). Research it builds on is credited in [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md).
