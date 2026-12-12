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

## 2026-12-10: the neck as Fleischer measured it

**What was decided.** Which neck the strings rest on. Fleischer's 2006
report says every admittance in his bass reports is printed 3.16 times too
large (`Source/DSP/BassString.cpp`, BassNeck). 0.8.0's "custom-shop" neck
stood at a third of the printed height on a stiffer beam, its second bending
moved up to 139 and 172 Hz. The correction alone settles the height; it does
not say whether the bass should keep 0.8.0's stiffer neck or return to the
neck Fleischer measured, string by string, and the two differ where the
141 Hz mode meets the G string's fundamentals.

**The letters.** A, the shipping engine (`ac30242`, playing as 3.3.0 at its
defaults): 0.8.0's custom-shop neck. B: the measured neck, each printed
conductance over 3.16, the second bending's pair at 114 and 141 Hz, each
string loaded by Fleischer's reading under it at the nut. C: B on a neck 1.5
times as stiff in bending, 0.8.0's estimate, the pair at 140 and 173 Hz and
0.82 as high. R, for reference only: the same notes from a recorded Precision
(Zenodo 21701071, session Eksternal I, each note's longest take). Material:
six single fingerstyle notes at velocity 90 (the E's 7th fret, the A's 5th,
the D's 4th and the G's 4th, 7th and 8th), each cut 2.2 s after its onset,
and a slow line up the neck, the same MIDI for A, B and C. Each group was
matched on whole-file RMS to A (notes: B -1.41, C -1.55, R -3.28 dB; line:
B -1.39, C -1.77 dB), then trimmed together to a -1 dBFS peak; B and C ring
longer, so the match turned them down. Delivered on 2026-12-10 and not
committed.

**Verdict.** B, by ear: on 2026-12-10 the owner chose "B: the measured neck"
on the decision card. Two seconds after the stroke the six notes had fallen
24.4, 16.2, 15.4, 14.4, 15.8 and 17.0 dB in A, 20.1, 9.8, 8.1, 10.8, 13.8 and
13.9 in B and 20.1, 9.4, 9.4, 10.1, 13.2 and 14.3 in C, against 8.2, 7.5,
7.8, 7.4, 9.1 and 12.7 in R. The choice licenses shipping Fleischer's neck in
place of 0.8.0's (3.5.0). It does not make B's estimates measured: the
twist's fall along the neck, the 433 Hz resonance's height and what is left
out (the third bending, the body's own motion) stay listed under README,
Known gaps.

## 2026-12-10: a lively hand digs in harder and meets the frets

**What was decided.** Whether Life above its default should widen each
stroke's force and place too, up to twice the default's width at Life 1,
so that a lively hand now and then digs in harder and nearer the bridge and
meets the frets more. The owner asked for it by ear ("the life in C should
also bring up some fret collisions"); before it, Life above its default
widened the release, grip and push but left force and place at the
default's width, so Life 1 met the frets no more often than the default.

**The letters.** Both play the earlier Life set's groove (fingerstyle
eighths at 100 bpm on the E, A and D, velocities 92 and 80) at Life 1,
level-matched on whole-file RMS (trims A +0.00, B -0.36 dB). A, the Life
draft without the skin drag (`ac30242`): force and place at the default's
width. B (`715603f`): force and place widened up to twice. In the string,
B touched the crowns about as often (E 19 against 21, A 7, D 1) but harder
and longer (A string 65 ms against 41, deepest touch 0.90 m/s against
0.60), and what the crowns add to the groove is 4 to 5 dB louder in every
band from 40 Hz to 12 kHz. Delivered on 2026-12-10 and not committed.

**Verdict.** B, chosen on a decision card on 2026-12-10 after the set was
delivered. It licenses the widening above the default only: Life's default
plays bit for bit as before, and where the default puts the strokes'
scatter stays an estimate (README, Known gaps).

## 2026-12-10: the fingertip's skin noise, fitted to a recorded Precision

**What was decided.** Whether the fingertip's skin noise, which the owner
had heard as "exaggerated but good" at its first fit (`5f8175d`: flat to
6 kHz, 0.05 of the stroke's force, fitted to the training set's share of
each band by `Tools/measure_life.py`), belongs at Life's default once
reshaped and refitted band by band to the Zenodo 21701071 Precision's
sessions Eksternal II and Internal. Measured, the first fit sat at those
sessions' level from 0.8 to 1.3 kHz but 8 to 14 dB over them from 1.3 to
4.5 kHz.

**The letters.** A, the Life branch at its default, no skin noise. B, the
skin noise rolled off above 1 kHz at 0.015 of the stroke's force, between
the two sessions in every band from 0.8 to 4.5 kHz from 10 to 200 ms after
the onset. C, the first fit. R, the Eksternal II Precision's median-level
take of each single note, for reference. The earlier Life set's groove and
four single notes at velocity 90, level-matched on whole-file RMS (trims in
the set's `key.md`). Delivered on 2026-12-10 and not committed.

**Verdict.** B, by ear: on 2026-12-10 the owner wrote "i like b most". The
choice licenses the noise's place at Life's default; its corner and level
are the fit to the two sessions, an estimate sourced beside
`skinCornerHz` and `skinDragShare`. With it the owner asked for fret noise
from the fretting fingers moving along the strings, which the bass makes
only with the Lookahead on.

## 2026-12-10: how loud a finger moving on the strings squeaks

**What was decided.** How hard the finger in the Rickenbacker training
set's seven recorded finger squeaks (Xtras, keys 23 to 34) is taken to
press. Their fingers rest on the strings with no note fretted, and their
loudest 50 ms of 1 to 6 kHz stand 4.8 to 9.1 dB under the set's mid-layer
notes (median 6.1, RMS over a note's first 0.5 s). Until now the bass's rub
was voiced, and a finger gliding on after a release read 46 to 51 dB under
its note. Two changes are common to both candidates:

- The force over each wrap grows in proportion to the slide's speed. This
  follows Pakarinen, Penttinen and Bank (JASA 122(6), EL197-EL202, 2007).
- Its level per newton is pinned to those squeaks.

A released fretted finger now glides on one to three frets in a third of
the releases at Life's default, without the Lookahead. The release brush
keeps its reading under IDMT-SMT-Bass's release floor, at a press refit to
0.056 N.

**The letters.** A is the skin branch as kept (`219a8f7`), with no glides.
B takes the squeaks as fingers moving at a shift's light touch (0.3 N), so
a glide reads their median. C takes them as moving at a slide's press
(0.6 N), so a glide at a shift's touch stands 6 dB under them. The set has
two pieces: the earlier sets' groove (three releases glide) and a walking
line of sixteen fretted quarter notes at 100 bpm (five glide). R is the
Rickenbacker's E2 note followed by six of its squeaks at one gain, for
reference. Every letter is level-matched on whole-file RMS (trims in the
set's `key.md`). Delivered on 2026-12-10 and not committed.

**Verdict.** C, by ear, chosen on a decision card on 2026-12-10. The choice
licenses `ridgeGain` at 2.55 per m/s. With it, over 60 notes on the E, A
and D at frets 5 to 12, the 19 that glide read a median of 12.4 dB under
the note, from 3.2 to 31.7 (testReleaseGlides). How often a finger glides stays an
estimate (README, Known gaps).

A fretted slide drives the speaking string beside its fret. At this level
such a slide squeaked 9 dB over its note, with peaks past full scale, and
no recording here isolates one. Its press is therefore refit (0.014 N) to
keep the slide about where it stood. That refit is an estimate, not part
of the verdict.

## 2026-12-10: the squeaks and the skin noise, very subtle

**What was decided.** How loud the moving fingers' squeaks and the
fingertip's skin noise stand once both were on main. The owner heard them
there as "too loud, shocking" and asked for them to be VERY subtle. Their
levels came from fits (the recorded Rickenbacker squeaks, read as fingers
at a slide's press; the Precision sessions' attacks), each an estimate of
which press or which take a player brings, so a quieter pinning is as
defensible as the fit.

**The letters.** A, main as pushed (`980c8f2`): a gliding or shifting
finger presses at 0.3 N, the skin drags at 0.015 of the stroke's force.
B: the glide and shift at 0.03 N, squeaks 20 dB lower, and the skin at
0.0047, 10 dB lower; nothing else changes. Material: a fingerstyle groove
on the E, A and D at 100 bpm, sixteen detached fretted quarters and eight
held notes with gaps on every string, the same MIDI at Basstra's defaults.
B matched to A on whole-file RMS (+0.05, +0.02 and +0.00 dB), then both
trimmed together to a -1 dBFS peak. The loudest 50 ms of 1 to 6 kHz stood
0.9, 5.6 and 3.7 dB under each file's RMS in A and 17.6, 21.1 and 18.1 in
B, where the notes' own top end sets it. Delivered on 2026-12-10 and not
committed.

**Verdict.** B, then lower: on 2026-12-10 the owner wrote "b but lower to
50%", so both presses are halved again, the glide at 0.015 N (26 dB under
A's squeaks; glides a median 38.4 dB under the note) and the skin at
0.0024 (16 dB under A's). It licenses the lighter glide (`shiftNewtons`)
and skin drag (`skinDragShare`) only. ridgeGain stays pinned to the
recorded squeaks, and the release brush and fretted slides keep their
presses and readings.

## 2026-12-11: the groove's fret noise, a short chirp

**What was decided.** Where the moving fingers' squeaks fall in a groove,
once they were very subtle. The owner heard the 50 % build's groove noise as
"ok" but asked for it to sound more realistic. A third of its releases
glided one to three frets a random way at a slide's pace (50 to 140 ms),
squeaking apart from the line.

**The letters.** A50, the 50 % build (`affb687`). C: a fifth of the
releases glide, a quarter to three quarters of a fret, at the same press,
a chirp as the finger lifts. The same groove and walking line as before,
C matched to A50 on whole-file RMS (+0.00 dB), both trimmed together to a
-1 dBFS peak. Delivered on 2026-12-10 and not committed.

**Verdict.** C, on 2026-12-11 ("go with C for noise"). Over 60 notes the 12
that glide read a median of 45.0 dB under the note (testReleaseGlides,
which now reads a glide as the finger shifting 5 ms after the key up). How
often and how far a finger glides stay estimates (README, Known gaps).

## 2026-12-11: a second bass, the J

**What was decided.** Which second bass Basstra models beside the P, as
Electry has its Strat and Tele. The owner asked for a widely played bass
distinct from the P that can be modelled reliably, coded with letters so no
maker's name reaches the product, and one the training set has samples of.

**The choice.** The J (a Jazz-style bass), on 2026-12-11 ("yes download and
do jazz bas", then "do something we have samples for"): the MDM Jazz Bass in
the owner's training set records one, and its coils, their places and its
wiring are published. Its sound comes from those parts; the MDM samples
check it (README, 3.6.0) and set nothing. A listening set (A the P; B the J,
both coils; C its neck coil; D its bridge coil) went to the owner on
2026-12-11, not committed.

## 2026-12-11: the low E's fundamental, Fleischer's 52 s

**What was decided.** How long the low E's fundamental rings, for the
owner's ask for a more powerful fundamental that does not sound boosted.
Read over each note's whole length (Tools/idmt/bass_partials.py, frets 0 to
12), Basstra's E fundamental fell 7.9 dB/s, where IDMT-SMT-Bass's three
basses fall 3.6 to 4.5 and the MDM Jazz Bass 2.4; the two Precisions
recorded direct that 0.9.0 followed fall about 8. Partials 3 and 4, first
suspected, already decay as fast as the recordings'.

**The letters.** A: shipping, the E string's own fundamental T60 12 s.
B: 52 s, Fleischer's measured Action Bass (Basstra's until 0.9.0),
fundamental 3.4 dB/s. C: 24 s, 5.0 dB/s. Held notes on the E string, a
groove and a walking line, P, matched to A on whole-file RMS (held B
-2.53, C -1.50 dB), trimmed together to -1 dBFS. Not committed.

**Verdict.** B, on 2026-12-11. It licenses the E's 52 s against the two
direct Precisions, with the open E's rest tuning, its balance pin and full
scale re-read for it (README, 3.6.0).

## 2026-12-12 Quieter playing noises

The owner heard the previous short chirps too often and found them too
prominent and artificial. The [release comparison](validation/release-noise-2026-12-12.md)
describes the resulting change. A is the previous Rack build and B is the
3.7.1 candidate. The owner has given no verdict on this pair.
