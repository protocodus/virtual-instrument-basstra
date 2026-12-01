# IDMT-SMT-Bass analysis

The measurements the bass is calibrated against, read from IDMT-SMT-Bass
(Fraunhofer IDMT, version 1.1, 2011; CC BY-SA 4.0, see
`THIRD_PARTY_NOTICES.md`). The recordings are fetched for analysis and never
committed. Each tool states its measure and usage at its head, and the
source comments that quote a figure name the tool that reads it.

Unpack the corpus outside the checkout so that `PS/` and `ES/` sit in one
folder, and run the tools with `python3 -I` (NumPy and soundfile), passing
that folder. Several take a second folder of the model's own notes rendered
in the corpus's naming (bass number 9), read by the same protocol.

| Tool | Reads |
| --- | --- |
| `bass_techniques.py` | dead-note octave decay, palm-mute added decay, harmonics' level; the shared loaders |
| `bass_partials.py` | partial frequencies, inharmonicity and decay of single notes |
| `bass_dead_low.py` | dead notes' partials 1 to 4 decay |
| `bass_pooled.py` | dead-note and mute figures pooled over the three basses |
| `bass_early_pitch.py`, `bass_attack_pitch.py` | early and attack pitch against the settled pitch |
| `bass_harmonics.py`, `bass_harmonic_pitch.py` | natural harmonics' level and pitch |
| `bass_releases.py` | the steepest fall as a note is let go |
| `bass_open_release.py`, `bass_release_tails.py` | how far open and fretted releases have fallen 50 and 100 ms on |
| `bass_release_brush.py` | 2 to 8 kHz at the release against the note and the floor |
