# Basstra

Basstra is a physically modelled electric bass, the sibling of Electry: its strings, neck, pickups and wiring are modelled from their physics, played by fingers, thumb, pick, slap and pop. Its engine is Electry's six-string engine, forked from Electry 2.11.4 and being rebuilt at bass scale. It is DSP only for now, a JUCE-free C++17 engine with its tools; there is no VST3, AU, CLAP or standalone build yet. In Reason it will play as the Basstra Rack Extension, which builds this engine from a pinned copy of this repository.

## Audio demos

There are no demos yet: they arrive with the factory presets (Known gaps).

<!-- audio-demos-begin -->
<!-- audio-demos-end -->

## Version history

### Unreleased — 0.1.0 — Electry's six-string engine, forked

The engine, performer and their tests are Electry 2.11.4's six-string engine at `f39d44e`, renamed for Basstra and otherwise unchanged: it still plays Electry's guitars, and its copied tests pass as they do in Electry. The bass replaces them step by step (see Known gaps).

---

## How it works

Until the bass replaces it, the engine works as Electry's six-string engine does: a two-plane waveguide string with stiffness dispersion and measured losses, a neck with two modes under the frets, a fixed or tremolo bridge, measured single coils and passive wiring, and a performer that plans the fretting hand's positions, slides and bends. [Electry's README](https://github.com/protocodus/virtual-instrument-electry#how-it-works) describes each block and its sources.

## Known gaps

- **Still a guitar.** The strings, neck, bridge, pickups and wiring are Electry's guitar's until the bass replaces them. The plan, in order: the P bass played with the fingers; the string hitting the frets; thumb, pick, slap and pop; the J, Active and Short basses, five strings, fretless, flatwound and roundwound; the bassist's hands and MIDI map; a basic built-in amp; then the Rack Extension.
- **No presets, demos or portfolio tiers yet.** The factory presets, the README demos (`audio`), the parameter matrix and fuzzing (`fuzz`), the parameter-reach test and the CPU budget (`perf`) come with the presets.

## Build

```sh
cmake -S . -B build-dsp -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build build-dsp --parallel 2
ctest --test-dir build-dsp -L unit --output-on-failure
```

`BasstraDSPCxx17` builds the engine as the Rack Extension does (C++17, no exceptions or RTTI, `-fno-builtin`); the default build includes it.

## Licensing

Basstra is source-available under the PolyForm Noncommercial License 1.0.0 with an additional permission for official builds; see [`LICENSE`](LICENSE). Research it builds on is credited in [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md).
