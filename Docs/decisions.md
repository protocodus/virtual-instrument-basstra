# Decisions

The by-ear decision log: what each A–Z listening test decided, what each
letter was, which letter the owner chose and what that choice licensed.
Choices made by ear are recorded as chosen by ear.

Basstra's scope and the owner's product decisions of 2026-12-01 are in
[the plan](plans/basstra-plan-2026-12-01.md). No listening test has been run
yet.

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
