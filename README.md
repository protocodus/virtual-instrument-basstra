# Basstra

Basstra is a physically modelled electric bass, the sibling of Electry: its strings, neck, pickups, wiring, amplifier, cabinet, room and player biomechanics are modelled from their physics and measured against recorded basses. It models a Precision-style electric bass with fingerstyle (alternating `i`/`m`, descending raking, floating-thumb muting), thumb, pick (down/alternate), slap, pop, staccato, dead notes, legato/slides, bends, harmonics and 34-inch Simandl left-hand fingering, feeding either a dry DI or a stereo bass amp, speaker cabinet and living-room mic rig (`ProtocodusDSP`). It is DSP only for now, a JUCE-free C++17 engine (`BasstraDSPCxx17`) with its tests and tools; in Reason it plays as the Basstra Rack Extension, which builds this engine from a pinned copy of this repository.

## Audio demos

There are no demos yet: they arrive with the factory presets (Known gaps).

<!-- audio-demos-begin -->
<!-- audio-demos-end -->

## Version history

### 0.5.0 — acoustic, pickup & bass amp realism overhaul

- **Full, round fundamental & controlled upper harmonics (`BassString`, `BasstraEngine`, `BasstraPerformer`).** Added symmetric magnetic pickup aperture (`BassString::setTapAperture`, 4.5 mm on Precision split coil), distributed pluck contact width (`contactWidthMetres`) and smooth raised-cosine fingertip slip (`fleshShape`) in `BassString` + `BasstraPerformer`, plus a solid-body wood warmth shelf in `BasstraEngine::stepCircuit` and reduced single-coil flux asymmetry (`acrossShare` 0.58 → 0.21). Finger DI matches Yamaha BB604 & IDMT-SMT-Bass within ~1–2 dB in `35–110 Hz`, `110–300 Hz` and `300–1200 Hz` (`15–60 ms` envelope `+2.98 dB`, `H1 T60 ~15.45 s`) without velocity-115 shrill spiking.
- **Natural Pick & fretted sustain.** Enabled roundwound wrap lowpass (`wrapLoss` 9–11 dB/s at 2.8 kHz), softened plectrum corner/wrap scrape, and rebalanced neck Modes 0 & 3 conductance plus `fretFingerLoss` (`1.17 → 1.04`) so Fleischer's four dead spots hold while fretted notes sustain naturally and Pick `3.5–16 kHz` drops ~17 dB down to `-59.7 dB` matching real bass recordings.
- **Progressive fret rattle, `-11 VU` calibration & Electry `#134` fixes.** Softened unilateral fret-crown collision into a progressive cubic Hunt-Crossley curve, cancelled zero-lag `coilPickOverlap` self-injection when plucking directly over a pickup pole, guarded `isJoiningOpen()` plucks during open-join settling, updated `BasstraPerformer::voltsAtFullScale` to `6.60 V` (`-10.77 VU` typical, `-2.99 VU` loudest), and pinned `ProtocodusDSP 0.7.1` (`be28fc4`) with warmer bass cabs and low-mid amp voicing (`BassAmp` gain staging aligned cleanly).

### 0.4.0 — shared ProtocodusDSP amp/cab/room rig, no standalone FX

- **Shared `ProtocodusDSP` amp rig (`BassAmp`).** Replaced the local amp, speaker load, cone radiation, room FDN, dual-mic and halfband code with a thin wrapper over `ProtocodusDSP::rigs::AmpStage` / `AmpRig` (`0.7.0`), keeping `TubeStudio`, `RockStack` and `SolidPunch` heads (`Clean`/`Overdrive`/`Distortion` with sub retention), `Cab115`/`Cab810`/`Cab410` enclosures, dual stereo mics and click-free automation aligned to `-11 VU`.
- **Dry DI & pure amp path (`BassFx` removed).** Deleted `BassFx.{h,cpp}` and `BasstraControls::fx` (compression, chorus and post-EQ removed) so only the shared amp/cabinet/room simulator sits behind the jack, with `outputGain` running strictly post-amp before the limiter.
- **8 kHz fuzz fix & portfolio checks.** Fixed an 8 kHz `DiffuseField::Prepare` corner edge via `ProtocodusDSP 0.7.0` and verified `BasstraDSPCxx17`, `Basstra.BassAmp`, `Basstra.ParameterReach`, `Basstra.ParameterMatrix`, `Basstra.CpuBudget`, `Basstra.DspFuzz` and ASan/UBSan.

### 0.3.0 — bass amp, techniques and release realism

- **Release realism & neck refinement.** Eliminated the fretted-release 2–8 kHz click via smooth lift/damper ramps and an impedance-matched open-join drain in `BassString`; scaled per-string release resistance and lift flesh impedance to IDMT-SMT-Bass targets so D and G decay naturally instead of choking (`~-26/-23 dB` open, `~-29/-26 dB` fretted at 50 ms); added passive unilateral fret-crown rattle/clank on hard plucks, slaps and pops; refined neck 114/141 Hz mode Q and nut/low-fret coupling so Fleischer dead spots hold without excessive detuning.
- **Bass amp, cabinet & room (`BassAmp`).** Built on `ProtocodusDSP`: 3 amp models (`TubeStudio`, `RockStack`, `SolidPunch`) with 2× oversampling, dynamic B+ sag and `LinearCircuit` electro-mechanical speaker load interaction, `Clean`/`Overdrive`/`Distortion` channels with phase-coherent parallel sub retention, 3-band bass tone stack + contour, and 3 bass cabinets (`Cab115`, `Cab810`, `Cab410`) with baffled radiation in `StudioRoom` and dual stereo microphones, cleanly bypassable to bit-exact dry DI (`BasstraPerformer::render(left, right, samples)`).
- **34-inch bass biomechanics & techniques.** Simandl `1-2-4` lower-neck fingering (frets 1–5) smoothly transitioning to `1-2-3-4` higher up with shift cost and muddy high-fret E/A avoidance; alternating `i`/`m` fingerstyle, descending string-crossing raking, and floating-thumb lower-string muting; calibrated `Staccato` (MIDI 9), `Finger` (10), `Thumb` (11), `PickDown`/`PickAlternate` (12–13), `Slap` (14) and momentary `Pop` (15 held).
- **Portfolio tests & CPU budget.** Added `Basstra.ParameterReach` (U11), `Basstra.ParameterMatrix` (`fuzz`), `Basstra.DspFuzz` / `Basstra.DspFuzzReplay`, `Basstra.CpuBudget` (`perf`, keeping DI & worst-case 8×10 dual-mic well under 10% of one core), and ASan/UBSan verification.

### 0.2.2 — the P bass, played with the fingers

- **A bass now, not a guitar.** Electry 2.11.4's six-string engine (`f39d44e`), rebuilt for four roundwound strings (.105 to .045) on a 34 in scale, a bolt-on neck with its measured dead spots, a fixed bridge and a Precision split coil through its passive Volume and Tone. The guitar's strings, pickups and switching are gone; Volume and Tone are the bass's two knobs.
- **Played with the fingers, as IDMT-SMT-Bass's three basses are.** The attack's brightness, dead notes, releases, harmonics and each string's level are read from those recordings (How it works).
- **Idle strings rest under the hands.** Strings not being played no longer ring along through the neck and pull the note a few cents flat. The owner chose this, and could not tell the two apart by ear (`Docs/decisions.md`).
- **Open strings stop when let go.** The plucking hand comes back to rest on a released open string, as a bassist stops one; the low E no longer rings on as a harmonic.
- **Every note in tune.** Every key from the low E to the G's 20th fret plays within 2.5 cents of equal temperament once its attack has passed, and each harmonic within 2 cents of the same partial plucked on its string.
- **Only the bass's own keys sound.** MIDI 28 to 63, the open E to the G's 20th fret, and 23 to 27 on the E slackened to the key; the keys above and below are silent, as the owner asked for a bass. The keyswitches sit on MIDI 0 to 22 (`BasstraPerformer.h`).
- **Electry's playing level.** Ordinary playing reads −11 VU on Reason's channel meter, as Electry's does; it read −17.4. Front ends take 4.78 V at the jack as full scale (`BasstraPerformer::voltsAtFullScale`).

---

## How it works

The engine is Electry's, rebuilt at bass scale: each block keeps Electry's structure ([Electry's README](https://github.com/protocodus/virtual-instrument-electry#how-it-works)) and takes the bass's own values where a source gives them. Every value is cited beside the code that uses it.

- **Strings.** A two-plane digital waveguide per string with stiffness dispersion and tension modulation. Stiffness and loss are read from IDMT-SMT-Bass: the open strings' inharmonicity (B from 7.8e-5 on the E to 3.1e-5 on the G) and each partial's decay, on bass 3, with the top octaves from the other two basses. Fretting stretches the string over the fret's crown under Fender's setup heights.
- **Neck.** Three modes under the frets (39, 114 and 141 Hz) and a floor, with Fleischer's measured conductances by fret: notes over a dead spot lose their sustain, and every string hears the neck where it is fretted.
- **Pickup and wiring.** The Precision's split coil, its halves 149 and 124 mm from the saddle as measured on three Precisions, two poles per string, read through a flux law against the string's distance from the poles. The coil (10.5 kOhm, 5.9 H, Fender's), its winding capacitance and loss, and 250 kOhm Volume and Tone pots drive the jack. Each string's level against the others matches bass 3's split coil.
- **The player & amp.** The performer models 34-inch Simandl `1-2-4` to `1-2-3-4` fingering transitions, idle-string and floating-thumb muting, `i`/`m` alternation and descending raking, and calibrated finger, thumb, pick, slap, pop and staccato strikes. A stereo bass amp, speaker load/cabinet/room rig (`BassAmp`, wrapping `ProtocodusDSP::rigs::AmpStage`) sits behind the jack, bypassing bit-exactly to dry DI when off.
- **Output.** The portfolio's shared stereo `OutputStage<2>` after the jack and amp (`outputGain` applied post-amp), a transparent limiter as insurance. The host takes 6.60 V at the jack as full scale, so ordinary playing reads −11 VU on Reason's meter, as Electry's does, and its attacks stay under the limiter.

## Known gaps

- **P bass only, presets & demos to come.** Future instruments and voices: the J, Active and Short basses, five strings (MIDI 17 solo reserved), fretless, flatwound string sets, factory presets and README audio demos (`audio` tier).
- **Values borrowed from a sibling, the Stratocaster or a Jazz Bass, until a bass measures them:**
  - the pickup's flux law (a Strat single coil's, Novak et al.) and calibrated across-axis share;
  - the coil's winding capacitance and loss (Fender's '62 reissue Jazz coils);
  - the finger's stretch past the fret;
  - the share of each round trip a fretted note loses;
  - the velocity law;
  - how far a bend moves the string over the poles;
  - the palm mute's fit, the slide and bend timing, vibrato, the fretting finger's noises and the scatter of every hand gesture (all fitted on IDMT-SMT-Guitar's Stratocaster);
  - the plucking hand's rest on a released open string (the Strat palm's lightest rest).
- **Estimates, with their reasoning beside the code:**
  - the wraps' size (0.53 to 0.17 mm) and roundwound wrap lowpass (9–11 dB/s at 2.8 kHz);
  - the strings' run behind the saddle and the nut;
  - the action at the 1st fret (0.6 mm);
  - the tone capacitor (0.047 uF);
  - the ordinary stroke's force (3.6 N);
  - the finger's brush as it releases a note (three times the Strat's).

## Build

```sh
git submodule update --init --recursive
cmake -S . -B build-dsp -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build build-dsp --parallel
ctest --test-dir build-dsp -L unit --output-on-failure
```

`BasstraDSPCxx17` builds the engine as the Rack Extension does (C++17, no exceptions or RTTI, `-fno-builtin`); `-DBASSTRA_ENABLE_SANITIZERS=ON` enables ASan and UBSan, and `-L perf` / `-L fuzz` run the CPU budget and matrix/fuzz suites.

## Licensing

Basstra is source-available under the PolyForm Noncommercial License 1.0.0 with an additional permission for official builds; see [`LICENSE`](LICENSE). Research it builds on is credited in [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md).
