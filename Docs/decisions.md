# Decisions

The by-ear decision log: what each A–Z listening test decided, what each
letter was, which letter the owner chose and what that choice licensed.
Choices made by ear are recorded as chosen by ear.

Basstra's scope and the owner's product decisions of 2026-12-01 are in
[the plan](plans/basstra-plan-2026-12-01.md).

## 2026-12-01: idle strings rest under the hands

**What was decided.** Whether the strings Basstra is not playing ring
freely, as Electry's guitar leaves them, or rest under the bassist's hands.
Free, they ring through the neck with the note and pull it: B2 on the G's
4th fret read 4.9 cents flat 0.35 to 0.8 s in, and the open G 5.5 cents
flat in its first 90 ms. IDMT-SMT-Bass's B2 reads within 0.1 cents of its
settled pitch over the same span.

**How.** The owner chose "mute idle strings, as bassists do" on a decision
card, from that description, not by ear. A listening set followed for the
check by ear before it ships: A, idle strings free (the shipping engine's
way); B, idle strings resting (`BasstraPerformer::restOnIdleStrings`), the
same engine otherwise, level-matched on whole-file RMS. It was delivered on
2026-12-01 and is not committed.

**Verdict.** Inconclusive by ear: on 2026-12-01 the owner could not tell
A from B ("not sure a or b"). B stays, on the owner's card choice and the
measurement above (B2 4.9 cents flat with the strings free, within 0.8
resting), not on a preference by ear. The set's difference is small by
design: a faint halo 5 to 10 dB under the held notes and a few cents.

## 2026-12-10: digging in brightens the stroke

**What was decided.** Whether a finger or the thumb digging in past velocity
90 should leave the string faster, down to a medium pick tip's release at
velocity 127, so hard strokes brighten as much as the owner's training set
does. 2.5 to 6 kHz on 35 to 300 Hz over each note's first 200 ms
(`Tools/reference/dynamics_brightening.py`) grows 20.0 dB on MDM's Jazz Bass
(layer 062 to 127) and 20.2 and 20.9 dB on the Airwindows Rickenbacker
(softest to hardest layer, neck and bridge), against 9.2 dB here from
velocity 64 to 127 before the change.

**The letters.** A, the shipping 3.2.0: the pad's release goes as
1/sqrt(force) at every velocity, the thumb's 2.2 times slower throughout.
B, 3.3.0: past velocity 90 the release falls log-linearly in the key's force
to 0.18 ms at velocity 127, and the thumb's extra slowness fades as it digs
in. R, the Rickenbacker's neck pickup playing the same notes, for reference
only. Phrases: finger and thumb ladders, two riffs at five velocities and a
groove with ghost notes, the same MIDI for A and B, level-matched on
whole-file RMS (trims between -6.0 and -13.0 dB, listed in the set's
`key.md`). Delivered on 2026-12-10 and not committed.

**Verdict.** B, by ear: on 2026-12-10 the owner wrote "b is ok". The
measurements put B within 1 dB of MDM and 1.5 dB of the Rickenbacker on
2.5 to 6 kHz; the choice by ear licenses shipping B's release law, not the
figures it was built from, which stay sourced beside
`BasstraPerformer::releaseSeconds`. With it, the owner raised the 0.5.0
hard-stroke fizz bound in `Tests/BasstraPerformerTests.cpp` from 12 to
19.5 dB, the least the training set's open A shows, on a decision card.
