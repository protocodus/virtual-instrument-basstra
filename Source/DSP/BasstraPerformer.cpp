#include "BasstraPerformer.h"

#include "ProtocodusDSP/Control/Smoother.h"
#include "ProtocodusDSP/Math/Builtins.h"
#include "ProtocodusDSP/Math/FastMath.h"

namespace basstra
{
namespace
{
namespace math = protocodus::dsp::math;
constexpr double pi = math::kPi;
constexpr int openNote[BasstraEngine::stringCount] = {28, 33, 38, 43};

bool inCompass(int note) noexcept
{
    return note >= BasstraPerformer::lowestNote && note <= BasstraPerformer::highestNote;
}

// A key under the compass has one string: the E made longer.
bool stringTakes(int s, int note) noexcept
{
    if (note < BasstraPerformer::lowestNote)
        return s == 0;
    return note >= openNote[s] && note - openNote[s] <= BasstraPerformer::frets;
}
constexpr double scale = BassString::scaleMetres;

// The hand's force on the string, from the lightest stroke that still slips
// off the finger or the pick at 1/20 of full. On Electry's guitar the
// ordinary stroke, velocity 77, is measured by its pitch glide: a string
// swinging harder is stretched further and starts sharper, by what its
// steel, length and tension say (BassString::setTuning), so a recording's
// glide gives its stroke's force. A Strat recorded direct (IDMT-SMT-Guitar
// dataset 1, neck pickup, 74 of its 78 notes) starts 2.1 cents sharp over
// 15 to 60 ms against 0.4 to 0.8 s (median), and this model's ordinary
// stroke of 1.88 N starts 2.1; at least absolute error the recording glides
// 0.95 of the model's (0.65 to 1.05 over 90 % of resamples), a stroke of
// 1.83 N (1.5 to 1.9). It is harder than the 1.4 N a push from nothing
// gave: the share the pick holds at rest (below) leaves the string less to
// swing with. The same Strat's dataset 2, 118 notes of fret runs recorded
// apart, gives a stroke 0.86 times as hard, and the glide grows along the
// neck there as it does here (the G and B 1 to 2 cents low on the neck, 5
// to 9 at frets 15 to 20). The fit took the plate floating; held by the
// stabilizer (BassBridge) the same stroke glides 1.26 times as far (median
// over the 78 notes, the fundamental's peak over 15 to 60 ms against 0.4 to
// 0.8 s: 1.95 cents against 1.55), the hand being the same and the guitar
// stiffer.
//
// Above the lightest share, force grows as (velocity / 127) to the power
// velocityExponent, read on the same glide, which grows with the square of
// the force (within 0.2 cents on this model) and survives a sample library's
// level normalisation. Over the owner's Clean El Guitar library (pianobook,
// four velocity layers, each placed at its zone's middle; 21 notes, MIDI 45
// to 79, glide over 15 to 60 ms against 0.4 to 0.8 s, fitted note by note),
// the downstrokes give 1.89 (1.48 to 2.44 over 90 % of resamples by
// note), the upstrokes 1.01 (0.69 to 1.35), both together 1.57 (1.28 to
// 1.91); the same fit on this model's own renders gives back 0.97. The '62
// Reissue's layers, heard through an amp that hides their glide, span 6.5
// and 9.4 dB, as a linear law at their zones' middles does (7.0 and 9.7),
// which an amp's compression makes a lower bound. Between the linear law
// and the pooled fit the owner chose by ear the curve halfway, 1.275
// (Docs/decisions.md, 2026-11-09), inside the upstrokes' interval and at the
// pooled one's lower edge. The ordinary stroke keeps its measured force, so
// full force is 3.40 N, against 3.0 for the linear law.
//
// The bass keeps that law as a sibling's and sets its own ordinary stroke:
// the swing Electry's 1.878 N leaves under a guitarist's finger (2.5 mm, 20 mm
// past the 109 mm pick on strings of 77 N mean tension) at the bass's default
// plucking place on its strings of 194 N, 3.6 N. The poles stand about as far
// from both strings, so the same swing reaches the coil alike. An estimate
// until a bass's own glide measures it (README, Known gaps).
constexpr double lightestShare = 0.05;
constexpr double velocityExponent = 1.275;
constexpr double ordinaryForce = 3.6;
constexpr int ordinaryVelocity = 77;

// The string leaves the pick in two stages: it slides across the tip's grip
// depth d at its kink velocity F / Z, taking Z d / F, and the tip then springs
// clear in a quarter of its own period, (pi/2) sqrt(m / k); BassString lets
// the force go as the spring's does. The tip is a 0.73 mm celluloid medium
// of about 6 kN/m moving 20 mg, 90 us (the estimate, refitted below). The grip is fitted with the stroke
// below to a Strat recorded direct (IDMT-SMT-Guitar dataset 1, neck pickup,
// 78 picked notes): over each note's first 260 ms, in third octaves 100 Hz
// to 10 kHz level-matched below 1.2 kHz, d = 0.6 mm leaves the model 2.7 dB
// off the recording (median over notes and bands), 0.45 and 0.8 mm 2.9 and
// 3.2, and the 0.084 mm a push from nothing wanted 3.9. Against that push
// and grip every string's 1 to 10 kHz comes nearer (2.2 to 4.1 dB off by
// string, mean over bands, from 3.3 to 6.2); the exception is the wound
// strings' 2.5 to 5 kHz in their first 25 ms, now up to 8 dB short where
// they stood within 5 either way. A tip's stiffness grows with the cube of
// its thickness and its mass in proportion, so a thicker pick springs clear
// sooner.
//
// That fit held the tip at its estimated 20 mg and left the attack itself
// too bright on the plain strings: over each note's first 50 ms, the same
// third octaves above 1.2 kHz stood 4.7, 5.4 and 10.0 dB over the
// recording on the G, B and high E (mean over bands; the whole 260 ms 1.4,
// 0.9 and 3.3), because the grip's slide, Z d / F, is shortest on the
// lightest strings and the tip's spring is too quick to even them. Fitting
// the tip's moving mass with the grip, by the same measure over both
// windows (this protocol reads the old fit 3.46 and 3.69 dB), the minimum
// is flat over 80 to 120 mg and 0.2 to 0.3 mm: 80 mg (181 us) and 0.3 mm,
// its middle, read 3.48 and 3.37 dB, and the plain strings' first 50 ms 1.9,
// 2.7 and 6.5 dB over, every string's whole 260 ms within -2.1 to 2.8.
constexpr double gripDepth = 0.0003;
constexpr double mediumStiffness = 6000.0;
constexpr double mediumTipKilograms = 80e-6;
constexpr double mediumThickness = 0.73e-3;
constexpr double thinThickness = 0.46e-3;
constexpr double heavyThickness = 1.0e-3;

// Before it slips, the pick drives the string at the hand's speed through
// the grip (BassString::contactStiffness), from a share of the slip force
// it already holds with the string at rest under it: the stroke takes the
// string up slowly at first, more slowly than a wave crosses it, and only
// its last part is fast. Two Strats recorded direct show it at the neck
// pickup (IDMT-SMT-Guitar dataset 1, 78 notes, and EGFxSet's clean American
// Stratocaster, CC BY 4.0, 78 notes at frets 0 to 12): the first swing after
// the release is 0.86 and 0.90 of the largest in the 27 ms that follow, the
// push before it 0.58 and 0.44 (medians), and the settled swing's peaks
// either side of rest differ by +1.1 and -0.5 dB. A push from nothing gave
// 0.53, 0.54 and +3.5 dB: its own wave stays in every period and sets it
// lopsided. Holding half, at twice each string's release speed F / 2Z,
// gives 0.71, 0.47 and +1.2 dB, and on EGFxSet's bridge pickup 0.89, 0.46
// and +0.6 against 0.84, 0.30 and +0.6. Holding 0.4 and 0.6 gives +1.5 and
// +0.9 dB with pushes of 0.54 and 0.38; 1.5 and 2.5 times the speed give
// first swings of 0.63 and 0.75, and the attack's third octaves (above)
// 0.2 to 0.3 dB further off.
constexpr double heldShare = 0.5;
constexpr double pushRatio = 2.0;
// A pick at one velocity balanced with a finger. Since the finger plucks at
// its whole force (fingerHeldShare) and the pick still holds half before it
// slips (heldShare, the stroke's shape above), the picked note stood 3.6 dB
// under the finger's by RMS over its first 0.5 s on the open E at velocity
// 80 and 2.2 dB on the A's 5th fret (the Fable 5.2 review: -3.75 and -2.29;
// 0.7.0 had the pick 1.0 dB over), its peaks 2.3 and 4.5 dB over. The hand
// drives the pick's stroke this much harder than the finger's at one
// velocity, a level balance (voiced, an estimate: no recording here plays one
// note both ways at one force): from velocity 40 to 100 the pick then stands
// -1.2 to -0.4 dB from the finger on the open E and -0.2 to +1.1 on the A's
// 5th fret at every rate. At 127, where the finger's swing meets the frets,
// it stands 1.6 to 1.9 dB over, and its open E's peak, 3 dB over full scale
// unlimited, meets the output limiter (1.4 dB over at 1.0).
constexpr double pickForceShare = 1.28;

// A bassist's plucking finger, on the Precision recorded direct. Until
// 0.8.0 it pulled the string through 500 N/m (0.5.0 440), a fingertip's
// pulp under a newton: the pulp is compliant under 1 N and stiffens fast above it
// (Serina, Mote and Rempel, J. Biomech. 30(10), 1997), and fingertip
// contact measures 0.2 to 7.7 N/mm over the places and forces tried, while
// the ordinary stroke here pulls with 3.6 N. At 500 N/m the push before the
// slip took 9 ms on the E, so the first 15 ms after an onset held the push
// and not the release: the Zenodo 21701071 Precisions' crest over those
// 15 ms (peak over RMS, 12 notes, strings 1 to 4 at frets 0, 5 and 12, the
// sessions' medians 8.5 and 10.1 dB) read 7.0 here, the open E 5.8. The
// grip is the whole finger's, pulp and joints in series, and is held at
// one stiffness: the pulp's own stiffening with force is in the pad's
// release (releaseSeconds). Fitted on those notes at the benchmark's
// velocity 80 together with the share of the slip force the finger already
// holds when it settles on the string, which the Strat's pick put at 0.5
// (above): 2 kN/m and 0.4 read a crest of 8.8 dB (open E, A, D 8.6, 9.5,
// 10.1) and an 800 Hz to 2.5 kHz share of -33.3 dB, inside the sessions'
// -36.5 to -30.0; 3 kN/m pushed that share to -27.6, out of the span, and
// 0.5 left the open E at 8.2.
//
// That fit read the crest from the detected onset, which on a recording
// falls in the finger's slow pull: the first pulse comes 8.8, 15.5 and
// 11.2 ms later (open E; Zenodo's Eksternal II and I, and the PBF sample),
// so the quiet pull sets the crest high, and 2 kN/m with 0.4 held met it by
// making the stroke a strike: a 1.1 ms shove of 0.6 F, the push's 2F at the
// string reaching the slip force before any reflection returns (4.8 ms from
// 170 mm on the E), then the release of -F. An impulse is 6 dB an octave
// brighter than a step; the open E's 7th and 8th partials stood -2.1 and
// +0.2 dB on its fundamental over the first 100 ms at velocity 80, where a
// string plucked at 170 mm and read at 149 gives -11.4 and -8.4 and the
// recordings -13.7/-6.6, -22.9/-16.2 and -24.1/-32.9 (the P-bass
// benchmark's Fable 5.2 review, 2026-12-03). A finger moves at 0.2 to
// 0.6 m/s, under the string's own release speed F / 2Z (0.76 m/s on the E
// at 3.6 N): the stroke is quasi-static, and the string stands at the
// whole force when the pad lets it go. Since 0.8.0 the finger and the
// thumb hold it all (fingerHeldShare 1, BassString::pluck's step of -F),
// so the grip, the push and their grains and splits do not reach them (the
// string slips on the stroke's first sample); the index and middle differ,
// and each stroke from the last, in the release and the place instead
// (strokeGrain, fingerSplit). Read from the first pulse, the open E's crest
// at velocity 80 is 8.4 dB against the recordings' 9.0, 9.4 and 6.8, its
// 7th and 8th partials -9.0 and -8.1 dB on the fundamental, and the
// fundamental's share of the first ten partials -7.5 dB (Zenodo -8.9 and
// -9.8, the PBF sample -3.4; -10.3 struck).
constexpr double fingerGripStiffness = 2000.0;
constexpr double fingerHeldShare = 1.0;

// A pick's edge skimming a bass's wraps. Its depth was fitted on a Strat,
// whose wound strings' outer wraps the 0.55 mm bevel crosses two to four
// of; a bass's outer wraps, 0.53 to 0.17 mm, it crosses one to three, half
// to three quarters as many. The scrape is the attack's: Sound On Sound's
// clean Precision DI plays its outro with a pick, and over the P-bass
// benchmark's transcription of it (bench_pbass_dry.py, 2026-12-03), played
// on this model's alternate medium pick, the frames within 30 ms of each
// onset hold 6 to 16 kHz 6.3 dB under the recording's at 0.2 of the Strat's
// depth, 0.4 under at 0.75 and 1.7 over at the Strat's own. At 0.75 the
// phrase's 6 to 16 kHz stands 1.5 dB under the recording's (0.2 left it
// 7.3 under), its 6.3 to 10 kHz third octaves within 2 dB, and each note
// read over 0.7 s from its onset holds 3.5 to 16 kHz 41.2 dB under its own
// 35 Hz to 1.2 kHz (median over the 35 notes; quartiles -44.3 and -40.2),
// inside the recording's own quartiles (-51.4 and -39.3, median -43.2).
// A fifth, read on per-note medians alone, left the phrase's top 7 dB
// dark. What it lacks between the attacks, 2.6 dB of
// 6 to 16 kHz and 3 to 4 dB of 2.5 to 6 kHz, is the string's and the
// pickup's, not the edge's (README, Known gaps).
//
// Part of what filled it was the fretting hand's chatter as each note let
// go (chatterLiftMetres): tamed, it left the phrase's 5 kHz third octave
// 4.3 dB under the recording's (2.1 before) with the pick at the finger's
// level, 4.8 with it balanced (pickForceShare), past the 4.2 the Fable 5.2
// review allows from 630 Hz to 8 kHz; at 0.85 and 0.95 of the Strat's
// depth 4.7 and 4.2. At the Strat's own the span holds within 4.0 dB, and
// with the edge's click and wrap ripple pushing nothing on average
// (BassString's pickEdgeClickDepth, pickWrapDepth) within 3.3, the
// phrase's six bands within 2.0 dB of the recording's (the benchmark's
// 2.5 to 6 kHz 1.6 under, 6 to 16 kHz 2.0 over). Voiced, an estimate.
// Scaled to 1.0 on bass wound strings so pick attacks keep recorded Precision
// >3.5 kHz edge while cable/aperture rolloff tames harsh upper fizz.
constexpr double bassScrapeShare = 1.0;

// No two strokes are alike: the hand lands a little nearer the bridge or
// further from it, and pushes a little harder or softer. On the Strat
// recorded direct (IDMT-SMT-Guitar dataset 1, neck pickup, 78 notes), the
// pick position each note's partials give (their ratio to this model's over
// 20 to 120 ms, against the comb sin(n pi p / L) and a smooth tilt; frets 0
// to 8, where it is unambiguous) spreads 5.9 mm about each string's median
// (robust SD pooled over the strings, 1.5 to 8.9 mm by string), and each
// note's level below 1.2 kHz over 10 to 260 ms, against this model's at one
// stroke from that place, 0.86 dB about a line over the frets (0.5 to 1.4 dB
// by string): a force 10 % either way. Both include whatever else differs
// from note to note, so they bound the hand's own scatter from above; they
// are taken whole. The player picked the low E and A at medians of 91 and 93
// mm from the bridge and the others at 116 to 122.
constexpr double pickScatterMetres = 0.006;

constexpr double forceScatter = 0.10;

// Nor does a stroke touch the string alike twice: the pad leaves it a little
// sooner or later, the grip and the push toward the board vary, and the
// skin meets the wraps differently (BassString.cpp, fleshGrainDepth). Until
// 0.8.0 only the place and the force scattered (above), and eight repeated
// eighths on the open E read 0.85 dB of spread in their 800 Hz to 2.5 kHz
// share (SD over notes 2 to 8, the first 200 ms of each, 120 bpm, velocity
// 90), the owner's "too clean" (2026-12-03). Every stroke after the first
// since a reset now takes its release time, grip and push each times
// exp(s z), z a standard normal draw of its own (the grain stream, so the
// streams above draw as before), and its fingertip grain times exp(0.22 z),
// about a quarter either way; Life narrows every s to none at 0 and widens
// it up to twice at 1.
// No recording isolates these: they are voiced within the release fits
// above (0.85 to 1.3 ms for the pad within 2.3 dB) and the pick fits'
// neighbours (400 to 1600 N/m within 0.5 dB), an estimate (README, Known
// gaps). A finger or thumb holding the whole force has no grip or push to
// vary (fingerHeldShare), so its release carries more of it: 0.15 where
// the pick's grip and push carry 0.13 and 0.12 beside a release of 0.10.
constexpr double releaseGrain = 0.16, gripGrain = 0.18, pushGrain = 0.12, wrapGrain = 0.28;
constexpr double heldReleaseGrain = 0.15;

// Life (BasstraControls::life) scales every scatter above and below from
// none at 0 to its voiced width at its default; above the default the extra
// the Feel control added (player noise, 0.3.0 to 3.3.0: the grain's spread
// up to twice, the pick's grip and release, the fretting hand's landing, rub
// and press) grows as Feel did from 0 to 1. Feel left the stroke's force and
// place at their default's width, so a lively hand never dug in harder or
// further from the bridge than a professional's, and Life 1 met the frets
// no more often than its default: on the groove of the owner's Life set
// (2026-12-10, fingerstyle eighths at velocities 92 and 80) the strings
// touched their crowns 21, 7 and 1 times on the E, A and D at both. Since
// 3.4.0 the force and the place (pickScatterMetres, which Feel had widened
// 1.65 times on the pick only) widen up to twice too: at Life 1 the A
// string's contact time grows 59 % and the frets' share of the groove 4 to
// 5 dB in every band from 40 Hz to 12 kHz (what the crowns' removal takes
// away), and repeated single notes spread 2.4 dB in their first 100 ms
// against the default's 1.6 (Tools' scatter measure, 12 takes of 12
// notes). So Life's default plays every stroke as 3.3.0 did at its default,
// with the skin's drag beside it, and Life 0.5 + 0.5 f as 3.3.0 did at Feel
// f but for a stroke's force and place, which spread up to twice as far. Where the default puts the
// scatter is not fitted: the owner's training set (2026-12-10) holds one
// take of each pitch at each layer, so it shows no two strokes of one note
// to set it against (README, Known gaps).

// The plucking fingertip's skin drags on the string as the stroke takes it
// and as the pad rolls off it: skin on steel sticks and slips at a friction
// coefficient of 0.3 to 1 (Derler and Gerhardt, "Tribology of skin", Tribol.
// Lett. 45, 2012), the pressing force the stroke's own, so the string takes
// a rough force of its own beside the stroke's smooth one, from the
// stroke's start through its release and the pad's follow-through. How
// rough (skinDragShare, the rough force's RMS over the stroke's) and for how
// long after the release (skinFollowSeconds, which stands for the pad's
// follow-through and the next finger's first brush as much as the skin's
// last slips) are fitted, an estimate (README, Known gaps), to the
// Zenodo 21701071 Precision's sessions Eksternal II and Internal (fetched
// for analysis, never committed), with the corner in BassString.cpp
// (skinCornerHz). Each note's partials are cut from its first 400 ms (peaks
// 6 dB proud, +-0.3 f0) and the rest read in bands, dB under the note's
// 40-800 Hz over its first 100 ms, the median over notes 38 to 50 (the
// model's at velocity 80). From 10 to 25 ms the sessions hold -78.6 and
// -80.8 in 0.8-1.3 kHz, -88.6 and -87.7 in 1.3-2, -92.8 and -89.0 in 2-3,
// -95.2 and -90.7 in 3-4.5; Life 0 holds -84.1, -90.8, -97.6 and -108.2,
// and here -79.9, -86.9, -88.3 and -92.9, between the sessions in each band
// from 10 to 200 ms. Above 4.5 kHz it stays 8 to 12 dB under them. The
// first fit (0.05, flat to 6 kHz) took the owner's training set's share of
// each band (Tools/measure_life.py) and stood 8 to 14 dB over the sessions
// from 1.3 to 4.5 kHz; the owner heard it as exaggerated (2026-12-10).
// That fit (0.015) then still read as too loud and shocking in play: the
// owner asked for the noises to be VERY subtle (2026-12-10), and since
// 3.5.1 the skin drags at 0.0024, 16 dB under the fit and under both
// sessions in every band: a candidate 10 dB under it, then half of that
// on the owner's ask, chosen by ear (Docs/decisions.md).
constexpr double skinDragShare = 0.0040;
constexpr double skinFollowSeconds = 0.016;
// Short stochastic plectrum-on-winding contact scrape burst (zero-mean
// 1.1-4.5 kHz bandpass, clears within ~20 ms so sustain stays clean).
constexpr double pickContactShare = 0.135;
constexpr double pickContactFollowSeconds = 0.0065;
// The thumb's broader, softer side drags less hard on the string.
constexpr double thumbSkinShare = 0.7;
// And the plucking fingers alternate (nextPluckFinger), index and middle,
// which are not alike: the middle finger is the longer and reaches 6 mm
// further from the bridge than the index from the same hand, with a softer,
// broader pad that leaves the string later, pushes less toward the board and
// drags less grain off the wraps, and players lean into it a little more.
// Until 0.8.0 the two differed by 2 % in force and 3 % in release only.
// Voiced (owner, 2026-12-03: repeated eighths alternate their timbre), an
// estimate (README, Known gaps): each is half the split either side of the
// hand's own. The grip and push splits no longer reach a finger that holds
// the whole force (fingerHeldShare); the release's split, 0.10 until then,
// is 0.20, the middle finger's pad leaving 20 % later than the index's.
constexpr double fingerSplitMetres = 0.003, fingerSplitForce = 0.05, fingerSplitRelease = 0.20,
                 fingerSplitGrip = 0.10, fingerSplitPush = 0.05, fingerSplitGrain = 0.3;
// The thumb's side drags a third of the fingertip's grain, its skin broader
// and softer; and a pad pressed harder sinks further into the wraps, so the
// grain's depth grows as the force to this power, the ripple with the force
// times that (about the square of the velocity). Voiced, an estimate.
constexpr double thumbGrainShare = 0.35;
constexpr double fleshGrainGrowth = 0.6;

// The palm, fitted to the palm mutes of IDMT-SMT-Guitar's Stratocaster
// (dataset 2: five increasingly heavy mutes at fret 5 on every string, each
// against the same string's unmuted fret-5 note, per-partial decay). A point
// dashpot 20 mm in front of the saddle, working in parallel with the short
// stretch behind it, fits all thirty mutes within 1.8 dB per partial (15 to
// 25 mm within 0.05 dB of that): light, it damps partials as n^2; pressed
// harder than that stretch is stiff, every partial loses the same share each
// period. The lightest rest adds the same decay on every string, R = 12.7/s
// times the string's mass per metre (all six within 30%); the heaviest press
// is the same flesh on every string, 1.7 to 2.2 kg/s on the four whose
// partials last long enough to measure. Pressure blends the two
// geometrically; the player's three middle mutes sat between 0.1 and 0.9 of
// the way, and the blend at 0, 0.15, 0.45, 0.75 and 1 reproduces the thirty
// in this waveguide within 1.6 dB median per partial.
//
// That fit reads the first partials only. A point leaves every partial with
// a node under it free - at 20 mm on a fret-5 string partials 24 and 48, 2.6
// to 7 kHz - and those rang on under the mute: 30 to 130 ms after the
// attack the rendered mutes held their energy above 2 kHz 37 dB under their
// 100 Hz to 1 kHz band, the recording 53 dB under it (median of the thirty,
// and the recording's figure is its noise floor there, so the truth is lower
// still). The heel lies along the string, not at a point: spread over 15 mm
// it leaves nothing above 2 kHz ringing (77 dB under), and moves partials 1
// to 4 by under 2 dB, their fit to the recording no worse (mean error 1.7 dB
// against 2.1 at a point). 6 to 15 mm all silence the band; 15 is a heel.
constexpr double palmMetres = 0.020;
constexpr double palmWidth = 0.015;
constexpr double palmRestPerSecond = 12.7;
constexpr double palmPressedResistance = 2.0;

// Nor does the palm press alike from stroke to stroke. Over the same
// session's 177 muted lick notes, each against its own note picked open
// (dataset 2, middle coil), what the mute takes from the 250 Hz, 500 Hz and
// 1 kHz octaves by 120 to 200 ms spreads 8.1, 13.5 and 13.6 dB from note to
// note (robust SD), the model's at one pressure 4.1, 5.4 and 6.6 dB from the
// pick's own scatter; rendering the licks at pressures 0.5 and 0.75 moves
// those octaves 42, 78 and 85 dB per unit pressure, so the spread left over
// is 0.17, 0.16 and 0.14 of the pressure. Each stroke under Palm mute takes
// the middle of them about the Palm control. It includes whatever else
// differs between muted notes, so it bounds the palm's own scatter from
// above.
constexpr double palmScatter = 0.15;

// A finger lying on the string without pressing it, fitted to the 72 dead
// notes of the same Stratocaster (frets 3, 8 and 14 on every string; decay of
// each octave band 250 Hz to 4 kHz over the first 80 ms). A point cannot
// stop the string fast enough: at its best resistance the 2 and 4 kHz bands
// still ring 4 to 6 times too long (median of the 18 cases), an error of
// 5.9 dB in decay rate (mean of each case's RMS over the bands). Spread along
// 25 mm of string, 2 kg/s in all, it fits within 2.0 dB and the early tilt of
// the spectra within a few dB, with the same 2 kg/s on every string; 20 to
// 40 mm and 1.5 to 3 kg/s score within 0.4 dB of that. It is the palm's
// heaviest press: flesh pressed on a string.
//
// A bassist's finger lies firmer. IDMT-SMT-Bass's dead notes (three basses,
// every string at 13 places, first EQ setting, 156 notes; the same octave
// decays over the first 150 ms, slope over 80 ms from each band's loudest
// frame) fall 326, 366, 405 and 533 dB/s at 250 Hz, 500 Hz, 1 and 2 kHz
// (medians; 4 kHz is at the recordings' noise). The Strat's finger, read the
// same way on this bass's dead notes at frets 0 to 12, falls 144, 197, 266
// and 413: 5.3 dB slow (mean absolute of the medians' ratio). 6 kg/s over 15
// mm falls 263, 310, 360 and 567, 1.2 dB off, and 4 to 8 kg/s over 15 to 20
// mm within 0.5 dB of that; wider, the treble falls too fast, and no
// resistance tried takes the 250 Hz octave past 275 dB/s at 15 mm, the
// string pinned under the finger rather than losing more.
constexpr double fingerResistance = 6.2;
constexpr double fingerWidth = 0.0165;

// Per-string release damping calibrated to IDMT-SMT-Bass release tails
// (open E/A/D/G ~-26/-27/-26/-23 dB, fretted ~-25/-26/-29/-26 dB at 50 ms)
// so D and G decay naturally rather than choking faster than E and A.
double releaseFingerResistance(int s) noexcept
{
    constexpr double perString[BassString::stringCount] = {6.8, 5.2, 1.60, 0.58};
    return perString[s < 0 ? 0 : (s < BassString::stringCount ? s : BassString::stringCount - 1)];
}

// The E's lifting finger was 0.42 until 0.8.0, when the stiffer neck
// (BassString.cpp) stopped draining the 147 Hz third partial of the E's 3rd
// fret as the copy's 141 Hz mode had: that release's steepest 20 ms fell
// 12.9 dB, under IDMT-SMT-Bass's tenth percentile (14.5; 15 to 27 at that
// place). At 0.6 it falls 16.8 (15.2 on the copy's neck) and the E's
// fretted release is 39 dB down 50 ms on (BasstraPerformerTests).
double releaseLiftScale(int s) noexcept
{
    constexpr double perString[BassString::stringCount] = {0.6, 0.14, 0.075, 0.080};
    return perString[s < 0 ? 0 : (s < BassString::stringCount ? s : BassString::stringCount - 1)];
}

// The finger that lets a fretted note go lets the string up off the fret
// before it leaves the string: for a moment the flesh, not the fret, ends
// it, and takes what arrives there, which no finger lying beside a fret can
// (a touch on a point the waves pass leaves at least half of them each
// time). On IDMT-SMT-Guitar's Stratocaster fret runs (dataset 2, 114
// fretted releases over the six strings) a released note's 0.1 to 1 kHz
// band falls 26 to 30 dB in its steepest 20 ms (medians by string). The
// finger beside the fret alone left it falling 16 to 19, 8.4 dB short at
// the median release, and least at the frets over the open string's nodes
// (the 7th, 12th and 19th, 9 to 14 dB). Ending the string with the
// finger's own flesh for 15 ms first, the releases fall 21 to 26 dB, 4.2 dB
// from the recording's at the median (mean 9.7 dB to 5.8); 10 to 30 ms fit
// within 0.7 dB of that and 1 to 4 kg/s within 0.4. A wider finger instead,
// 50 to 160 mm of it, fits no better than 5.7 dB and stops the treble
// strings far faster than the bass. The click at the release (the loudest
// 4 ms of 1 to 8 kHz around it, over the note before) moves from 11.7, 9.2,
// 1.2, -9.2, -0.9 and -1.6 dB to 6.4, 5.6, 0.8, 0.4, -0.1 and -0.2, the
// recording's 18.5, 9.2, 0.1, -4.3, -2.2 and -0.5.
//
// The bass's releases stop alike. IDMT-SMT-Bass's 144 fretted finger-style
// notes, each let go by its player (three basses, frets 1 to 12, first EQ
// setting), fall 14.5, 16.6, 19.1, 22.0 and 25.6 dB in their steepest 20 ms
// (10th, 25th, 50th, 75th and 90th percentiles of the 4 ms energy within 40
// dB of the attack); this model's 48 at frets 1 to 12, held 1 s at the
// ordinary stroke, 14.8, 15.9, 18.0, 19.4 and 23.0. Lifts of 10 to 25 ms
// and 1 to 4 kg/s move them by under 1.3 dB, so the guitar's stand.
constexpr double liftSeconds = 0.015;
// No two releases are alike: each takes its lift and its flesh at random,
// evenly in log, across the ranges that fit the recording's releases within
// 0.7 and 0.4 dB of the best fit above. How a player's releases spread is
// not measured; drawing within the fit is voiced.
constexpr double shortestLiftSeconds = 0.010, longestLiftSeconds = 0.030;
constexpr double softestLift = 1.0, firmestLift = 4.0;
// A steady release lifts with the middle of that flesh, the Strat's finger.
constexpr double steadyLift = 2.0;
// A fingertip lifting along the string catches the windings. The old
// 2.5 mm brush at 0.056 N matched the earlier speed-independent wrap:
// 2 to 8 kHz over 30 ms starting 5 ms before key up, frets 5 and 7 on
// E to G at velocity 80, median 47.4 dB below the note (47.6 before).
// IDMT-SMT-Bass showed no isolated brush above its floor, 56 to 63 dB
// down (Tools/idmt/bass_release_brush.py). Keep that maximum travel and
// reference force, but allow a clean lift, as requested 2026-12-12.
constexpr double releaseBrushMetres = 0.0025;
constexpr double releaseBrushNewtons = 0.056;
// Soft right-hand pad touch when muting a note (scaled by releaseNoise).
constexpr double muteTouchShare = 0.010;
constexpr double muteTouchSeconds = 0.008;
// At ordinary Life a brush or glide on about one in three lifts leaves
// most lifts clear. This is a playing estimate. At Rack Init the mixed
// run in testIncidentalFretNoise brushes 13 times in 36 instead of
// scraping on every release. The first, steady stroke stays reproducible.
constexpr double brushShare = 0.32;
// With the pulp holding the string, 1.15 mm clearance put the loudest
// 4 ms of 1 to 8 kHz on D and G frets 3 to 12 some 33 to 39 dB below
// the note at velocities 80 and 90. Eksternal I (Zenodo 21701071) read
// 47 to 56 dB below, later in the note, a loose bound. Keep that length
// scale and the full control's 0.575 mm. A squared Release noise curve
// gives 2.3 mm for a firm note at 0.5. In testReleaseChatter at 48 kHz,
// the loudest 4 ms of 1 to 8 kHz in the first 60 ms after release now
// read a median 43.0 dB below the note across all four strings at frets
// 3, 5, 7 and 9 (velocity 90, held 0.8 s, steady first stroke).
//
// Use stroke strength as a proxy for the player's overall touch. Low Fat
// Bass Short Notes Finger (28 notes in each velocity layer) has median
// 2 to 6 kHz bursts 56.5, 52.6 and 46.6 dB below the note from soft to
// hard (loudest 5 ms around a 9 dB fall). The old Rack patch reversed
// that trend. A softer brush and more clearance at low velocities restore
// its direction. These readings do not measure pressure on the fret.
constexpr double chatterLiftMetres = 0.00115;

// A harmonic touch has to absorb, not reflect: a rigid point at the node
// splits the string into two halves whose motion turns back into the
// fundamental when the finger lifts (20 dB of it left, measured). The finger
// rests on the node lightly and stays: on IDMT-SMT-Guitar's Stratocaster
// (dataset 2, its natural harmonics at frets 4, 5, 7, 9 and 12 on every
// string, 30 notes, read through the middle coil, whose comb its open notes
// match best), the open fundamental over the sounding partial (50 ms windows
// from the pick to 0.4 s, both floored at -55 dB) sits within a few dB of
// it at first and falls to -45 to -55 dB over 60 to 100 ms, 200 ms at fret
// 4. A dashpot of a quarter of the string's impedance held for 0.2 s follows
// that within 7.0 dB (median over notes and windows), 0.2 to 0.35 of it for
// 0.15 to 0.25 s within 7.5; one matched to the impedance and lifted after
// 40 ms, which leaves the fourth and fifth partials' harmonics a fundamental
// as loud as they are, within 12.3.
//
// On the bass that touch leaves too much of the fundamental under the
// higher partials and too little under the octave. IDMT-SMT-Bass's natural
// harmonics (three basses, 13 on each string, first EQ setting, 145 notes,
// each read as the strongest of partials 2 to 8 of its open string) stand
// 40.0, 47.1, 44.0 and 34.5 dB over the open fundamental at partials 2 to 5,
// 0.3 to 0.9 s after the onset (medians); this model's at partials 2 to 5
// on every string that reaches them, the Strat's touch, 52.3, 47.2, 28.5
// and 12.2, 12.6 dB off (mean absolute of the medians). Three times the
// impedance for 0.1 s reads 46.7, 47.2, 42.5 and 28.6, 3.6 dB off, and 2.5
// to 3 times for 0.1 to 0.125 s within 1.2 dB of that. A bass string's
// period is two to four times a guitar's, so a touch the length of the
// Strat's spans fewer of them: the bassist's finger takes the fundamental
// harder, for less long. The measure swings by several dB between
// neighbouring settings; this is a region, not a point.
// Natural harmonic touch calibrated to ~2.5x string impedance for 90 ms so
// harmonic partials sustain cleanly closer to -3 dB/s while suppressing the
// open fundamental.
constexpr double harmonicTouchShare = 2.5;
constexpr double harmonicTouchSeconds = 0.090;
// Plucking with the fingers. IDMT-SMT-Guitar's Stratocaster plays its licks
// three ways (dataset 2), and 173 notes of 15 licks match note for note
// between the picked and the finger-plucked takes. Against the same note
// picked, read through the middle coil in octave bands over 0-20, 20-60 and
// 60-200 ms, each against its own 125-500 Hz, a plucked note stands 2 dB
// richer at 125 Hz and 3 dB poorer at 1 to 4 kHz (medians), from the first
// 20 ms on. A finger leaving the string as the pick does, at the pick's
// place, leaves those cells 2.0 dB from the recording's (mean absolute);
// leaving it 40 mm further from the bridge, and 1.5 times as slowly as the
// medium pick does at the same force, 0.8 (the neighbours tried, 20 to 60
// mm and 1.25 to 2 times, within 1.6; at the pick's place no release tried
// fits under 1.8). By ear the 1.5 times slower release sounded detuned, as a
// chorus, on the ringing arpeggios of the Alabama demo, and the finger now
// leaves the string as fast as the pick, 20 mm further from the bridge than
// it, the near edge of the places that fit (Docs/decisions.md).
//
// A bassist's finger is far darker than that. IDMT-SMT-Bass plays every
// string at frets 0 to 12 with the fingers and with a pick on each of its
// three basses (first EQ setting, 156 pairs): each note's octave bands, 20 to
// 200 ms after the onset against its own 125-500 Hz, stand 6.2, 14.6, 15.7
// and 15.0 dB brighter picked at 500 Hz, 1, 2 and 4 kHz (medians; bass by
// bass 5 to 11, 7 to 17, 8 to 19 and 9 to 20). The Strat's finger, which
// left the string as fast as the pick, made the bass 3.5, 2.6, -0.8 and 6.5
// brighter picked, 8.0 dB off over 250 Hz to 4 kHz (mean absolute).
// Leaving it over the soft pad of a fingertip, fingerTipSeconds in place of
// the pick's 0.18 ms tip, the same measure reads 5.6, 13.9, 14.7 and 19.2:
// 1.3 dB off, 0.85 to 1.3 ms within 2.3 dB, and with the finger 20 to 60 mm
// further from the bridge than the pick within 0.3 dB of that, so the
// guitar's 20 mm stays. The fit reads the finger against this model's pick,
// fitted on the Strat.
//
// That fit was made with the finger striking the string (fingerHeldShare),
// and the strike's impulse stood in for part of the pad's edge. Plucking
// with the whole force held and the pad left at 1.0 ms, Sound On Sound's
// clean Precision DI (low phrase, the P-bass benchmark's transcription)
// read 800 Hz to 2.5 kHz at -25.9 dB of the whole against the recording's
// -21.5, and the open E's steepest edge at 1.4 of its peak per ms against
// Zenodo 21701071's 1.6 to 1.9 (A 1.9 to 2.1, G 2.1 to 2.3): the
// recordings' pads leave a little quicker. With the whole force held and
// an 8 mm pad (below), 0.55, 0.60, 0.65, 0.70 and 0.80 ms read that phrase's
// 800 Hz to 2.5 kHz at -22.5, -23.1, -23.6, -24.2 and -25.3 dB (within 2 dB
// of the recording to 0.60), and the finger at the 5th fret 6.5, 7.2, 7.8,
// 8.5 and 9.9 dB darker than the pick at 1 kHz (BasstraPerformerTests'
// testFingersAndPick: IDMT-SMT-Bass's least bright bass 7.1, from 0.60);
// the steepest edge does not follow the pad, 2.0 to 2.1, 2.5 to 2.8 and 2.9
// to 3.0 of the peak per ms on the open E, A and G at every one of them. So
// until 0.9.0 the pad left in 0.60 ms at the ordinary stroke, the one time
// both recordings allowed with the fingers at 170 mm.
//
// 0.9.0 moves the fingers with the stroke (fingerReach, below): at an
// ordinary stroke they pluck nearer the neck, off the place where the
// pluck's and the coil's combs leave the E and A least 800 Hz to 2.5 kHz,
// and those strings gain 3 to 5 dB there. A pad leaving in 0.78 ms gives
// about half of it back: with the reach, Sound On Sound's [low] phrase reads
// 800 Hz to 2.5 kHz 1.9 dB under the recording (finger_hard 1.40 dB max across
// all six bands), inside the 2 dB the 0.60 ms pad was chosen to hold, while
// testFingersAndPick reads 7.3 dB darker than the pick at 1 kHz (IDMT-SMT-Bass's
// least bright bass 7.1), and the 1/sqrt(force) law keeps hard strokes quick.
// Finger tip release at 0.80 ms (softened modestly while keeping re-pluck
// lift headroom); velocity-dependent reach remains +35 mm at 2.6 N to -15 mm
// at 6.2 N.
constexpr double fingerOffsetMetres = 0.020;
constexpr double fingerTipSeconds = 0.80e-3;
// Past this velocity's force a finger or the thumb digs in and its pad
// leaves faster than it stiffens (BasstraPerformer::releaseSeconds).
constexpr int digVelocity = 90;
// The thumb strokes a little lighter than the fingers at one velocity.
constexpr double thumbForceShare = 0.88;
// A dead or damped stroke's muted thump was calibrated against
// IDMT-SMT-Bass's dead notes with the pad at 0.60 ms and scaled to 1.0 ms
// (strike): it keeps that, the slower pad being an open or fretted string's.
constexpr double mutedTipSeconds = 0.60e-3;
// Where the plucking fingers and the thumb reach follows the stroke: a hand
// that plays softly plucks nearer the neck, one that digs in nearer the
// bridge. The Pick position control (BasstraControls::pickMetres) sets the
// ordinary place; on top of it the hand reaches fingerReachSoftMetres at
// the force of velocity 58 (2.6 N) or less and fingerReachHardMetres at that
// of velocity 122 (6.2 N) or more, a straight line in the key's own force
// between (velocity 80 +19 mm, 100 +3, 110 -5). Eksternal II's partials put
// its fingers about 150, 166, 186 and 203 mm from the bridge on the E, A, D
// and G and the PBF sample's open E near 235 mm, where the model plucked
// every string at 170 at every force. Read from the key's force, not the
// stroke's scattered one, so the hand's scatter and the fingers' split do
// not move it: a smooth step between two places stepped the open E's 800 Hz
// to 2.5 kHz 7.5 dB between velocities 105 and 110, and the scattered force
// took the open A's index-middle parity there from -1.6 to -5.7 dB; this line
// keeps every velocity ladder under 4.8 dB per 8 velocities (the boom
// study). It raises the open E's fundamental's share 0.8 dB at velocity 80.
// Voiced within those places, an estimate (README, Known gaps).
constexpr double fingerReachSoftMetres = 0.035, fingerReachHardMetres = -0.015;
constexpr double fingerReachSoftNewtons = 2.6, fingerReachHardNewtons = 6.2;
// And the pad is as wide as a fingertip. A point leaves the string with a
// corner every partial hears; a pad presses it along its contact, and
// partials whose wavelength is near that length hear little of it
// (BassString::updatePickTaps, a raised cosine of this width at half
// height). 8 mm, a fingertip's contact on a bass string; the thumb's side,
// broader, 12. A 10 mm finger took the open E's 2.5 to 6 kHz down 5.2 dB
// and its 800 Hz to 2.5 kHz 0.7, the open G's 0.8: round low strings, the
// bark kept (the Fable 5.2 review). The contact's length on the string is
// an estimate from a fingertip's size, not a measurement (README, Known
// gaps).
constexpr double fingerPadMetres = 0.008;
constexpr double thumbPadMetres = 0.012;
// The plucking hand reaches from the bridge to over the end of the neck,
// whose 20th fret stands 272 mm from the saddle.
constexpr double maximumPluckMetres = 0.270;
// The release's yield is read against the plucking place it was fitted at,
// for the guitar its measured pick (Electry's 109 mm): for the bass the
// default plucking place, so the default pluck releases as fitted.
constexpr double yieldReferenceMetres = 0.170;

// A hammer-on or pull-off: the finger strikes or flicks the string inside
// the active speaking length with a pitch-scaled release so chained legatos and
// half-step pull-offs on high frets retain singing fundamental energy instead
// of cancelling at the rigid fret boundary.
constexpr double legatoHammerShare = 0.72;
constexpr double legatoPullOffShare = 0.82;

// The fretting finger's own sounds. Between the notes of IDMT-SMT-Guitar's
// Stratocaster fret runs (dataset 2, every string from fret 0 to 20, picked
// one fret apart, 114 gaps), every gap but one holds one sharp tick before
// the next note, where the finger reaches its fret: 64, 135 and 265 ms
// before the pick (10th, 50th and 90th percentiles). Its loudest sample
// above 1 kHz stands 35, 38, 42, 48, 46 and 52 dB under the next note's
// attack from the low E up (medians), its swing below 2 kHz 42, 42, 46,
// 53, 46 and 50 dB under the note's peak.
//
// The finger takes the string down from its height over the fret
// (BasstraEngine::actionMetres) onto the fret; under it the string's end there
// moves with it and stops on the fret, which is the tick.
constexpr double pressSeconds = 0.035;
// Nor are two landings alike. The ticks before the recorded notes spread by
// 6.2 dB from note to note (the loudest sample above 1 kHz in each gap of
// 30 ms or more against the next note's attack, robust SD about each
// string's median, 120 gaps), and a tick's level goes as the speed it lands
// at, so each finger lands at the fitted speed times exp(0.71 z). The spread
// includes everything else that differs between the gaps, so it bounds the
// hand's from above; it is taken whole.
constexpr double landingScatter = 0.71;
// Without the lookahead nothing can send the finger ahead: it reaches its fret
// with the pick, from a string already on its way down, as a player's hand
// moves with the stroke. It lands from 0.35 of the action in 6 ms, at the
// stroke's moment and never before it, twice as fast as the lookahead's
// press, so its click is a clack inside the attack: 1 to 12 kHz peaks 42 dB
// under the note's peak on the A's 3rd fret at velocity 90 (the iteration-4
// measure, 2026-12-03), at the recorded ticks' median (35 to 52 dB under).
// Half the action in 5 ms read 37 dB under and took velocity 80's 6 to
// 16 kHz up 8 dB against the Zenodo Precisions' (the P-bass benchmark,
// 2026-12-03), a tick louder than a recorded player's landing in the
// attack itself. Until 0.8.0 such a note landed silently. Voiced, an
// estimate (README, Known gaps).
//
// Nor does a finger land at one speed whatever the stroke: a player who
// plucks softly frets softly. At one landing speed for every stroke the
// landing added 5.2 dB of 2.5 to 6 kHz and 10.4 dB of 6 to 16 kHz to the
// A's 5th fret at velocity 40, 1.5 and 4.1 at 80 and -0.5 and 1.2 at 120
// (the Fable 5.2 review, 2026-12-03): the softest notes clicked most. It
// lands at landingStrokeShare of that speed times the stroke's force over
// the ordinary stroke's to landingStrokePower, so the landing's energy grows
// as the stroke's force cubed. On the A's 5th fret the landing then adds
// 1.3, 0.6, 1.1, -0.7 and 0.6 dB of 2.5 to 6 kHz at velocity 40, 65, 80,
// 100 and 120, and 4.6 to 2.4 dB of 6 to 16 kHz, and still nothing sounds
// before the note-on. Voiced, an estimate.
// Fretting-finger landing at 0.28 of the action in 6 ms keeps attack clack
// subtle without losing fret definition.
constexpr double landingTravelShare = 0.28;
constexpr double landingSeconds = 0.006;
constexpr double landingStrokeShare = 0.6;
constexpr double landingStrokePower = 1.5;
// Keep the gliding pressure chosen 2026-12-10 (Docs/decisions.md),
// a twentieth of the old 0.3 N. The earlier full-pressure finger squeak
// was only 3.7 dB below a note at its loudest.
constexpr double shiftNewtons = 0.015;
// In the longest available 25 ms, 0.55 m/s drags 13.75 mm, less than
// the 16.5 mm fingertip (fingerWidth). The rest of the reach is in air.
// A playing estimate, independent of how far apart the two frets are.
constexpr double skimSpeed = 0.55;
// A finger sliding a fretted note at that 0.6 N drives the speaking string beside its
// fret, which takes a rub far better than a string the finger only rests
// on: at the rub's speed law and level pinned to the recorded squeaks
// (ridgeGain, BassString.cpp) a slide from the A's 5th fret to its 10th at
// velocity 90 squeaked 9 dB over its note from 1 to 6 kHz (the loudest
// 50 ms against the note's RMS), its peaks past full scale. No recording
// here isolates a fretted slide, so its press keeps the slide about where
// it stood under the old wrap force: that slide reads 20.6 dB under its note
// (23.5 before) and a slide in to the A's 7th at velocity 90 22.1 over its
// first 400 ms (22.5). An estimate (README, Known gaps).
constexpr double frettedSlideNewtons = 0.0142;
// The short chirp chosen 2026-12-11 (Docs/decisions.md) trailed one
// in five fretted notes. On 2026-12-12 the owner found these too frequent.
// Lookahead now uses only actual changes. In live play keep the short
// gesture on about a third as many lifts, one in fourteen. An estimate.
constexpr double glideShare = 0.07;
// Each glide or slide presses as hard as the landings spread, voiced: no
// recording isolates a rub's level.
constexpr double rubScatter = landingScatter;
// Every string of the bass is round wound, and its wraps catch a gliding
// fingertip from an ordinary touch on, not only as Life rises
// (rubForce): 1.6 times the flesh's force, 4 dB, puts a slide's 1 to 6 kHz
// 22 dB under the note on the A from the 3rd fret to the 7th, from 26 until
// 0.8.0. Voiced, an estimate (README, Known gaps).
constexpr double woundRubShare = 1.6;
// A player lands a fretted note a little harder than it holds it, and the
// string goes a little sharp at the attack as it settles (pressForAttack,
// within 90 ms): at Life's default every stroke after the first carries
// 0.3 of the emphasis Life 1 adds to it, up to 1.5 cents at an ordinary
// stroke; Life 0 none.
// Voiced, an estimate (README, Known gaps).
constexpr double attackPressBaseline = 0.3;
// The hand reaches the fret this long before the pick at the latest: the
// recordings' 10th percentile is 64 ms, but the lookahead leaves 50.
constexpr double pickGapSeconds = 0.010;

// A slide's travel time. On IDMT-SMT-Guitar's Stratocaster (dataset 2, 19
// picked slides up 2 to 7 frets: its slide take, up the G from the 5th fret
// by 2 to 7, and the slides of its licks; pYIN, 1.5 ms hops) the pitch
// crosses from 10 to 90 % of the way in 61, 96, 118, 152, 160 and 196 ms
// over 2 to 7 frets on the G, 49 to 80 ms over 2 in the licks and 26 to 49
// over 1; the line through them (Theil-Sen), over the 0.61 of the travel
// this smooth step takes from 10 to 90 %, is 8 ms and 43 ms a fret.
// Rendered up the G from the 5th fret and read the same way, the slides take
// 55, 81, 107, 139, 164 and 195 ms over 2 to 7 frets and 28 over 1; the 20
// and 30 ms voiced before took 47 to 143, 1.3 to 1.8 times too fast.
constexpr double slideBaseSeconds = 0.008;
constexpr double slideSecondsPerFret = 0.043;
// How soon a stroke must follow the last one to go the other way: Alternate
// alternates through any strumming tempo (a quarter-note strum at 40 bpm is
// 1.5 s), and a hand that has rested longer starts again on a downstroke.
// It was 0.35 s, which made a slow strum's Alternate all downstrokes (owner,
// 2026-11-23). Voiced.
constexpr double alternateWithinSeconds = 2.0;
// A strumming player holds the chord's shape between strokes, so its strings
// ring into the next strum. A sequence lets the keys go a little before it:
// Electry's Slow Strum demo 37 ms (a 0.95-beat note at 80 bpm), a keyboard
// player's chords often more. Longer, and a chord let go on purpose would
// hang on audibly first.
// 120 ms covers the 100 ms gap the owner asked for (2026-11-23) with a
// humanised timing's margin.
constexpr double strumGraceSeconds = 0.120;
// A sixteenth at 120 BPM leaves its rests clear. Lengthen the grace
// continuously with the gate until an eighth gets the full connection.
constexpr double chopSeconds = 0.125;
// Notes struck this close together are one chord's, even when a player or a
// humanise function spreads them (typically 10 to 20 ms).
constexpr double chordWithinSeconds = 0.030;

// Fretting-hand vibrato: a bend rocking up from the note and back, up to a
// quarter tone above it at full channel pressure. On IDMT-SMT-Guitar's Stratocaster
// (dataset 2, the 18 vibrato notes of 0.8 s or more at their own rate over
// 3.5 Hz, from its licks and its vibrato takes on every string; pYIN at 1
// cent, 2.7 ms hops) the hand rocks at 5.5 Hz (median), its swing up from
// the note and back down even (each rise 0.50 of its cycle), 26 cents deep
// (median), its troughs on the note; it starts from the note, its first peak
// 36 ms later than half a cycle after the pick (median of 16 notes over
// 3.5 Hz, timed from each note's own attack, the first 1 ms at 12 dB under
// its loudest; the annotated onsets run 32 ms early at the median, and the
// 68 ms read from them before was late by that); and no two cycles
// are alike: each lasts 9.5 % longer or shorter than the last (cycle to
// cycle, drift removed) and swings 42 % deeper or shallower (median of each
// note's spread). Those spreads include the tracker's own, so they bound
// the hand's from above; they are taken whole.
constexpr double vibratoHz = 5.5;
constexpr double vibratoSemitones = 0.5;
constexpr double vibratoDelaySeconds = 0.036;
constexpr double vibratoPeriodScatter = 0.095;
constexpr double vibratoDepthScatter = 0.40; // log SD of a 42 % spread

// Bend: the finger pushes the string a whole tone up (Half bend: a
// semitone; the licks below bend 0.78 to 1.2 semitones five times and 1.5 to
// 2.0 six, one 2.9), bendDelaySeconds after the pick, along a minimum-jerk path (reach) over
// bendRiseSeconds. On IDMT-SMT-Guitar's Stratocaster (dataset 2, the 12
// bends of its licks 3 to 6 that rise over half a semitone, every take; pYIN
// at 0.01 semitone, 1.5 ms hops, semitones over the struck note, from each
// note's own attack: the first 1 ms at 12 dB under its loudest within 150 ms
// of the annotation, which runs up to 50 ms early) the pitch is 10 % of the
// way up 138 ms after the pick (median; 28 to 93 ms for quick bends, 184 to
// 232 for notes held first), 10 to 90 % in 89 ms (48 to 120, one 287), and
// half way at 0.48 of that (median), as even as minimum jerk's 0.5. Minimum
// jerk crosses 10 to 90 % in 0.506 of its length and 10 % at 0.247 of it:
// 0.175 s, starting 95 ms after the pick. The isolated bends of its bending
// take, 0.3 to 0.6 s, are slower than any played in a lick and are left out.
// Slide in: the finger starts three frets below and glides at the measured
// slide's pace (slideSecondsPerFret) from the pick.
constexpr int bendFrets = 2;
constexpr int slideInFrets = 3;
constexpr double bendDelaySeconds = 0.095;
constexpr double bendRiseSeconds = 0.175;
// The Vibrato key rocks a fretted note as deep as the recorded hand's median,
// unless channel pressure asks for more. Read alike on the 16 vibrato notes
// over 3.5 Hz above and on 15 notes rendered with the key, A3 to C6 (pYIN at
// 0.01 semitone, 2.7 ms hops, smoothed over 13.6 ms; median of each note's
// peaks less its troughs of 6 cents' prominence), the recording swings 30
// cents and 0.26 semitones swung 23, so 0.34.
constexpr double latchedVibratoSemitones = 0.34;

// MPE's default member-channel bend range; a finger bends a string up only,
// and four semitones is as far as a string goes under a finger.
constexpr double memberBendSemitones = 48.0;
constexpr double maximumFingerBend = 4.0;

// The host reads voltsAtFullScale at the jack as full scale (the header has
// the level it sets). The portfolio's look-ahead peak limiter (OutputStage.h)
// holds the output at or under outputCeiling there, with no distortion:
// Electry's owner asked for headroom without clipping (2026-11-23).
// The shared limiter's default ceiling is -1.5 dBFS. Electry's owner asked for
// ordinary playing at -11 VU with the limiter left out of it (2026-11-25),
// which needs the ceiling at -0.5 dBFS: the bass's ordinary fingered notes
// peak 9.6 dB over their reading, at -1.4 dBFS (BasstraLevels). Configuring
// LimiterSettings::ceiling directly in volts avoids pre/post rescaling and
// any 1-ULP post-division overshoot.

// The string's wave impedance at standard tension, kg/s.
double impedance(int s) noexcept
{
    const auto& spec = BassString::construction(s);
    return spec.kilogramsPerMetre * 2.0 * scale * spec.openHz;
}

// Where each finger lands behind its fret (fingerMetres): a third of the way
// to the next fret at the median, as players are taught to press close
// behind it, the share scattered by a factor of exp(0.25 z) and kept within
// 0.15 to 0.6, short of the next fret's buzz. Voiced at the owner's request
// (Docs/decisions.md, 2026-11-07). It moves where the flesh touches the
// string and where it rubs, not the pitch: a player in tune presses each
// note down onto its fret alike (BasstraEngine::fretPressMetres).
constexpr double placeShare = 1.0 / 3.0;
constexpr double placeScatter = 0.25;
constexpr double nearestPlace = 0.15, farthestPlace = 0.6;

// st.fret tracks the moving finger. The string stops at the next
// crown toward the bridge from where the pad actually presses.
double stoppedFret(double fret, double place) noexcept
{
    return math::Ceil(fret - place);
}

// A fingertip presses just behind its fret, `place` of the way to the next
// one toward the nut; an open string is stopped by the hand near fret 3.
// Metres from string s's saddle, as the intonation has set it.
double fingerMetres(const BasstraEngine& guitar, int s, double fret, double place = placeShare) noexcept
{
    const double f = fret < 1.0 ? 3.0 : math::Floor(fret + 0.5);
    const double at = guitar.fretMetres(s, f);
    return at + (guitar.fretMetres(s, f - 1.0) - at) * place;
}

double clamp(double value, double low, double high) noexcept
{
    if (!(value >= low))
        return low;
    return value > high ? high : value;
}

// Calibrated Box-Muller standard normal draw from XorShift32Noise `rng`,
// within 2.5 deviations (matches (state + 0.5) / 2^32 bit-for-bit to preserve
// calibrated scatter/grain/fretHand/wobble/press sequences).
double normalDraw(math::XorShift32Noise& rng) noexcept
{
    const double a = (static_cast<double>(rng.Next()) + 0.5) * 0x1.0p-32;
    const double b = (static_cast<double>(rng.Next()) + 0.5) * 0x1.0p-32;
    return clamp(math::Sqrt(-2.0 * math::Log(a)) * math::Cos(2.0 * pi * b), -2.5, 2.5);
}

// From `low` to `high` evenly in log, at u in [0, 1].
double logBetween(double low, double high, double u) noexcept
{
    return low * math::Pow(high / low, u);
}

// Minimum jerk: where a hand moving from 0 to 1 over u in [0, 1] is, and its
// speed over the mean.
double reach(double u) noexcept { return protocodus::dsp::control::QuinticStep(u); }
double reachSpeed(double u) noexcept { return protocodus::dsp::control::QuinticDerivative(u); }

double harmonicPickAntinode(double length, int partial, double preferredPick) noexcept
{
    if (partial < 2)
        return preferredPick;
    double best = preferredPick;
    double bestDist = 1e9;
    for (int m = 0; m < partial; ++m)
    {
        const double antinode = (m + 0.5) * length / partial;
        if (antinode < 0.025 || antinode > maximumPluckMetres || antinode > 0.85 * length)
            continue;
        const double d = math::Abs(antinode - preferredPick);
        if (d < bestDist)
        {
            bestDist = d;
            best = antinode;
        }
    }
    // Aim for the antinode, but let Position colour the attack even
    // when there is only one reachable peak. Staying within a tenth
    // of a node spacing retains at least 95% of the target mode.
    const double limit = 0.10 * length / partial;
    const double offset = 0.15 * (preferredPick - best);
    best += offset * limit / (limit + math::Abs(offset));
    return clamp(best, 0.025, math::Min(maximumPluckMetres, math::Max(0.025, 0.85 * length)));
}

// Full palm attack offsets relative to the settled pitch in twentieths
// of a cent. Rows run from the low string to the high string. Columns
// start at the nut. Measured from 8 ms after onset over at least 80 ms.
StrokeTuning strokeTuning(int s, double fret, int partial, double pressure, double force) noexcept
{
    static constexpr short palm[][21] = {
        {  -6,   -8,  -11,  -12,  -10,  -10,  -12,  -11,  -10,  -11,  -12,  -11,  -13,  -10,  -11,   -9,   -4,  -14,    5,  -21,  -17},
        {  -9,  -11,  -11,  -10,   -9,   -9,   -8,   -8,   -8,   -8,  -10,  -10,  -10,    1,  -10,   -8,  -10,  -12,  -19,  -21,  -28},
        {  -7,   -8,   -9,  -12,   -9,  -10,  -15,  -12,   -8,   -7,   -6,   -8,   -9,   -9,  -11,  -14,  -16,  -23,  -25,  -28,  -36},
        { -10,  -21,  -16,   17,  -15,   -6,    3,   -2,   -4,   -5,   -7,   -9,  -10,  -11,  -16,  -21,  -23,  -33,  -22,  -32,  -22}
    };
    if (partial == 0 && pressure <= 0.0)
        return {};
    const int position = math::Clamp(static_cast<int>(math::Lround(fret)), 0, 20);
    if (partial >= 2)
        return {1.0, 0.0, partial};
    double cents = 0.05 * palm[s][position];
    if (s == 0 && fret < 0.0)
    {
        static constexpr short extension[] = {   6,    2,   -2,   -3,   -5};
        cents = 0.05 * extension[math::Clamp(static_cast<int>(math::Lround(fret)) + 5, 0, 4)];
        cents += 0.16 + 0.1 * (-fret) * (1.0 - pressure);
    }
    cents -= 0.18 * clamp(force - ordinaryForce, -3.0, 3.0) * clamp((18.0 - fret) / 6.0, 0.0, 1.0)
        * clamp((fret + 5.0) / 5.0, 0.0, 1.0);
    // The hand is in contact at wheel 0.1. From there the wheel
    // controls resistance, without restoring the free attack stretch.
    return {math::Min(10.0 * pressure, 1.0), cents};
}

} // namespace

BasstraPerformer::BasstraPerformer()
    : guitar(std::make_unique<BasstraEngine>())
    , amp(std::make_unique<BassAmp>())
{
}

void BasstraPerformer::prepare(double rate)
{
    // Keep the gesture clock, amp and limiter at the engine's rate.
    // Invalid host rates must never reach the event-to-sample casts.
    rate = math::IsFinite(rate) && rate > 0.0 ? clamp(rate, 8000.0, 384000.0) : 44100.0;
    sampleRate = rate;
    wheelAlpha = sampleRate == 48000.0 ? 0.35 : 1.0 - math::Pow(0.65, 48000.0 / sampleRate);
    // A fingertip takes time to load and unload the string. Two cascaded
    // stages give a continuous S-shaped response to a coarse wheel message.
    const double controlSeconds = static_cast<double>(BasstraEngine::controlPeriod) / sampleRate;
    pullRise = -math::Expm1(-controlSeconds / 0.014);
    pullRelease = -math::Expm1(-controlSeconds / 0.010);
    for (int s = 0; s < BasstraEngine::stringCount; ++s)
    {
        const double rest = palmRestPerSecond * BassString::construction(s).kilogramsPerMetre;
        palmRest[static_cast<size_t>(s)] = rest;
        palmLog2Ratio[static_cast<size_t>(s)] = math::Log2(palmPressedResistance / rest);
    }
    updateTimingScale();
    cachedOutputDecibels = current.outputDecibels;
    const double initGain = current.outputDecibels == 0.0
        ? 1.0
        : math::Pow(10.0, current.outputDecibels / 20.0);
    outputGain.Prepare(sampleRate, 5.0, initGain);
    guitar->prepare(rate);
    amp->prepare(rate);
    protocodus::LimiterSettings limiterSettings = protocodus::kTruePeakLimiter;
    limiterSettings.ceiling = static_cast<float>(BasstraPerformer::voltsAtFullScale * BasstraPerformer::outputCeiling);
    limiter.Prepare(rate, {}, limiterSettings);
    reset();
    setControls(current);
    outputGain.Snap(outputGain.target);
    isPrepared = true;
}

void BasstraPerformer::reset() noexcept
{
    amp->reset();
    limiter.Reset();
    for (int s = 0; s < BasstraEngine::stringCount; ++s)
    {
        guitar->setBend(s, 1.0);
        guitar->setFret(s, 0.0);
        guitar->setDamper(s, 1, 0.0, 0.0);
        strings[static_cast<size_t>(s)] = StringState {};
    }
    // Rebuild loss and dispersion at the open tuning. Resetting first
    // would retain coefficients from the last small vibrato or bend.
    guitar->reset();
    pluckHandResting.fill(false);
    lastPalm.fill(AppliedDamper {});
    channelBend.fill(0.0);
    lastPickedString = -1;
    mainWheelPosition = 0.0;
    wheel = wheelTarget = palmOffset = 0.0;
    vibratoDepth = vibratoTarget = vibratoPhase = 0.0;
    vibratoCycleHz = vibratoRateHz();
    vibratoCycleDepth = 1.0;
    vibratoHold = 0;
    wobble.Seed(wobbleSeed);
    pedal = false;
    damping = false;
    popping = false;
    solo = 0;
    hand = 2.0;
    nextStrokeUp = false;
    nextPluckFinger = 0;
    lastPluckFinger = 0;
    lastPluckString = -1;
    lastStrokeRaked = false;
    tilt.Seed(tiltSeed);
    scatter.Seed(scatterSeed);
    press.Seed(pressSeed);
    fretHand.Seed(fretHandSeed);
    playerHand.Seed(playerHandSeed);
    grain.Seed(grainSeed);
    skin.Seed(skinSeed);
    glideHand.Seed(glideSeed);
    muteHand.Seed(muteSeed);
    strokePick = 0.0;
    steadyStroke = true;
    lastStroke = -1000000;
    chordStart = -1000000;
    chordStrings = 0;
    orderCounter = 0;
    pendingCount = eventCount = 0;
    delayedHead = delayedCount = 0;
    now = 0;
    outputGain.Snap(outputGain.target);
    applyPalm();
}

void BasstraPerformer::setControls(const BasstraControls& controls) noexcept
{
    if (!controls.lookahead)
    {
        int keep = 0;
        for (int i = 0; i < eventCount; ++i)
            if (events[static_cast<size_t>(i)].kind != EventKind::prepare)
                events[static_cast<size_t>(keep++)] = events[static_cast<size_t>(i)];
        eventCount = keep;

        std::int64_t lastTime = 0;
        bool haveTime = false;
        while (delayedCount > 0)
        {
            // Drain queued MIDI in arrival batches so chords keep their grouping.
            const Midi m = delayed[static_cast<size_t>(delayedHead)];
            delayedHead = (delayedHead + 1) % maxMidi;
            --delayedCount;
            if (haveTime && m.time != lastTime && pendingCount > 0)
                startStroke();
            lastTime = m.time;
            haveTime = true;
            dispatch(m);
        }
        if (pendingCount > 0)
            startStroke();
        for (StringState& st : strings)
            if (st.prepared >= 0 && st.note < 0)
                st.preparedDue = now;
        unprepare();
    }
    const bool prevSync = current.timingSync;
    const double prevTiming = current.articulationTiming;
    latency = controls.lookahead ? static_cast<int>(math::Lround(lookaheadSeconds * sampleRate)) : 0;
    current = controls;
    current.circuit.volume = math::IsFinite(controls.circuit.volume)
        ? clamp(controls.circuit.volume, 0.0, 1.0) : 1.0;
    current.circuit.tone = math::IsFinite(controls.circuit.tone)
        ? clamp(controls.circuit.tone, 0.0, 1.0) : 1.0;
    current.circuit.bridgeVolume = math::IsFinite(controls.circuit.bridgeVolume)
        ? clamp(controls.circuit.bridgeVolume, 0.0, 1.0) : 1.0;
    current.circuit.bass = controls.circuit.bass == BassCircuit::Bass::j
        ? BassCircuit::Bass::j : BassCircuit::Bass::p;
    current.pickMetres = math::IsFinite(controls.pickMetres)
        ? clamp(controls.pickMetres, 0.025, maximumPluckMetres) : BasstraControls {}.pickMetres;
    current.pick = math::IsFinite(controls.pick) ? clamp(controls.pick, 0.0, 1.0) : 0.5;
    current.strumSeconds = math::IsFinite(controls.strumSeconds)
        ? clamp(controls.strumSeconds, 0.0, 0.040) : 0.008;
    current.releaseNoise = math::IsFinite(controls.releaseNoise)
        ? clamp(controls.releaseNoise, 0.0, 1.0) : 0.5;
    current.life = math::IsFinite(controls.life)
        ? clamp(controls.life, 0.0, 1.0) : BasstraControls::lifeDefault;
    current.outputDecibels = math::IsFinite(controls.outputDecibels)
        ? clamp(controls.outputDecibels, -24.0, 12.0) : 0.0;
    current.stringAge = math::IsFinite(controls.stringAge)
        ? clamp(controls.stringAge, 0.0, 1.0) : 0.0;
    current.stringType = controls.stringType == BassString::StringType::flatwound
        ? BassString::StringType::flatwound : BassString::StringType::roundwound;
    current.timingSync = controls.timingSync;
    current.articulationTiming = math::IsFinite(controls.articulationTiming)
        ? clamp(controls.articulationTiming, 0.0, 1.0) : 0.5;
    current.oversampling = controls.oversampling >= 4 ? 4 : (controls.oversampling == 2 ? 2 : 1);
    current.amp.oversampling = current.oversampling;
    const int prevOversampling = guitar->oversamplingFactor();
    guitar->setOversampling(current.oversampling);
    guitar->setControls(current.circuit);
    guitar->setStringAge(current.stringAge);
    guitar->setStringType(current.stringType);
    if (isPrepared && guitar->oversamplingFactor() != prevOversampling)
    {
        for (int s = 0; s < BasstraEngine::stringCount; ++s)
        {
            const StringState& st = strings[static_cast<size_t>(s)];
            if (st.fretted && st.fret > 0.0)
            {
                guitar->setFret(s, stoppedFret(st.fret, st.place));
                guitar->setBend(s, st.bend);
            }
            else if (st.fret < 0.0)
            {
                guitar->setFret(s, st.fret);
            }
        }
    }
    amp->setSettings(current.amp);
    current.amp = amp->settings();
    if (current.timingSync != prevSync || current.articulationTiming != prevTiming)
        updateTimingScale();
    if (current.outputDecibels != cachedOutputDecibels)
    {
        cachedOutputDecibels = current.outputDecibels;
        outputGain.SetTarget(math::Pow(10.0, current.outputDecibels / 20.0));
    }
    applyPalm();
}

void BasstraPerformer::setTempoBpm(double bpm) noexcept
{
    const double safe = math::IsFinite(bpm) ? clamp(bpm, 40.0, 240.0) : 120.0;
    if (safe != tempoBpm)
    {
        tempoBpm = safe;
        updateTimingScale();
    }
}

void BasstraPerformer::updateTimingScale() noexcept
{
    if (!current.timingSync)
    {
        cachedTimingScale = math::Pow(2.0, 2.0 * current.articulationTiming - 1.0);
        return;
    }

    static constexpr double beats[5] = {0.125, 0.25, 1.0 / 3.0, 0.5, 1.0};
    const int idx = clamp(static_cast<int>(math::Floor(current.articulationTiming * 4.0 + 0.5)), 0, 4);
    // 1/8 note at 120 BPM = 0.25 s = 1.0x nominal duration scale.
    cachedTimingScale = (240.0 * beats[idx]) / tempoBpm;
}

double BasstraPerformer::slideTimingScale() const noexcept
{
    return clamp(timingDurationScale(), 0.35, 2.2);
}

double BasstraPerformer::bendTimingScale() const noexcept
{
    constexpr double nominalTotal = bendDelaySeconds + bendRiseSeconds;
    const double clampedTotal = clamp(nominalTotal * timingDurationScale(), 0.04, 0.60);
    return clampedTotal / nominalTotal;
}

double BasstraPerformer::vibratoRateHz() const noexcept
{
    const double scale = timingDurationScale();
    return clamp(scale > 1e-6 ? vibratoHz / scale : vibratoHz, 3.5, 8.5);
}

double BasstraPerformer::vibratoDelayScaledSeconds() const noexcept
{
    return vibratoDelaySeconds * clamp(timingDurationScale(), 0.4, 2.0);
}

double BasstraPerformer::effectiveStrumSeconds(double baseSeconds, double velocity) const noexcept
{
    const double scaled = strumTravelSeconds(baseSeconds, velocity) * clamp(timingDurationScale(), 0.40, 2.0);
    return scaled > 0.120 ? 0.120 : scaled;
}

void BasstraPerformer::setMasterTune(double cents) noexcept
{
    const double safe = math::IsFinite(cents) ? clamp(cents, -100.0, 100.0) : 0.0;
    guitar->setMasterTune(math::Pow(2.0, safe / 1200.0));
}

bool BasstraPerformer::hasActiveNotes() const noexcept
{
    if (pendingCount != 0 || eventCount != 0)
        return true;
    for (int s = 0; s < BasstraEngine::stringCount; ++s)
        if (stringNote(s) >= 0 || (guitar && guitar->isSounding(s)))
            return true;
    // Both ends of a short note can still be in lookahead. Ignore
    // keyswitches and controllers so they cannot keep an idle bass busy.
    for (int i = 0; i < delayedCount; ++i)
    {
        const auto& m = delayed[static_cast<size_t>((delayedHead + i) % maxMidi)];
        if (m.kind == MidiKind::noteOn && isPlayableKey(m.note))
            return true;
    }
    return false;
}

int BasstraPerformer::stringNote(int s) const noexcept
{
    return s >= 0 && s < BasstraEngine::stringCount ? strings[static_cast<size_t>(s)].note : -1;
}

int BasstraPerformer::stringFret(int s) const noexcept
{
    if (s < 0 || s >= BasstraEngine::stringCount)
        return 0;
    const StringState& st = strings[static_cast<size_t>(s)];
    return static_cast<int>(stoppedFret(st.fret, st.place));
}

double BasstraPerformer::velocityForce(int velocity) const noexcept
{
    const auto share = [](int vel) {
        const double v = clamp(vel / 127.0, 0.0, 1.0);
        return lightestShare + (1.0 - lightestShare) * math::Pow(v, velocityExponent);
    };
    return ordinaryForce * share(velocity) / share(ordinaryVelocity);
}

double BasstraPerformer::digIn(double force) const noexcept
{
    const double from = velocityForce(digVelocity);
    return clamp(math::Log(force / from) / math::Log(velocityForce(127) / from), 0.0, 1.0);
}

double BasstraPerformer::releaseSeconds(int s, double force, bool muted,
                                        PluckingStyle style, bool isPop, double dig) const noexcept
{
    if (isPop)
        return impedance(s) * (0.30 * gripDepth) / force + 0.10e-3 * math::Sqrt(ordinaryForce / force);
    if (style == PluckingStyle::slap)
        return impedance(s) * (0.70 * gripDepth) / force + 0.34e-3 * math::Sqrt(ordinaryForce / force);
    if (style == PluckingStyle::fingers || style == PluckingStyle::thumb)
    {
        // The pad springs clear as the pick's tip does, in a quarter of its
        // own period, which goes as one over the root of its stiffness, and
        // fingertip pulp stiffens about in proportion to the force on it
        // (its force grows exponentially with its compression: Serina, Mote
        // and Rempel, J. Biomech. 30(10), 1997; Pawluk and Howe, J. Biomech.
        // Eng. 121(2), 1999). So the pad's time goes as one over the root of
        // the force, held to fingerTipSeconds at the ordinary stroke the fit
        // read: a soft stroke leaves the string rounder, a hard one with
        // more snap. That the pad's moving mass stays put is an estimate
        // (README, Known gaps).
        //
        // Past velocity 90 (dig) the pad leaves faster than its stiffening
        // says, until at velocity 127's force (6.5 N) it leaves as a medium
        // pick's tip does (181 us, mediumTipKilograms), log-linearly in the
        // key's force between: from 0.73 ms at velocity 90 as the force to
        // the -3.4. A finger digging in presses its pulp onto the bone and
        // the nail, and the string springs off a firm edge, as off a pick.
        // The stroke's own force still scales it as the stiffening does, so
        // the hand's scatter and the fingers' split reach it as before.
        // Read from the training set's velocity layers
        // (Tools/reference/dynamics_brightening.py: 2.5 to 6 kHz on 35 to
        // 300 Hz over the first 200 ms, the mean over notes): from layer 062
        // to 127 MDM's Jazz Bass brightens 20.0 dB, and from velocity 64 to
        // 127 this pad 19.0, the 1/sqrt(force) pad 9.2; from its softest
        // layer to its hardest the Airwindows Rickenbacker brightens 20.2
        // and 20.9 dB on its neck and bridge pickups, and from velocity 21
        // to 127 this pad 21.7 (11.8). Its 800 Hz to 2.5 kHz brightens 12.5
        // and 17.7 dB (9.0 and 14.3) against MDM's 13.8 and the
        // Rickenbacker's 10.2 and 8.8, more than the Rickenbacker's, which
        // nothing here separates from its 2.5 to 6 kHz. Low Fat Bass's short
        // finger notes brighten 7.8 dB from their softest layer to their
        // hardest, a gentler player. The training set cannot place where
        // digging in starts (MDM's two layers straddle any velocity, the
        // Rickenbacker's six are not mapped to velocities): it starts past
        // velocity 90 so that the strokes earlier fits read, at velocity 80
        // and 90, sound as they did.
        const double slide = impedance(s) * gripDepth / force;
        if (muted)
            return slide + mutedTipSeconds * math::Sqrt(ordinaryForce / force);
        const double pad = fingerTipSeconds * math::Sqrt(ordinaryForce / force);
        if (dig > 0.0)
        {
            const double pickTip = 0.5 * pi * math::Sqrt(mediumTipKilograms / mediumStiffness);
            const double hardest = fingerTipSeconds * math::Sqrt(ordinaryForce / velocityForce(127));
            return slide + pad * math::Pow(pickTip / hardest, dig);
        }
        return slide + pad;
    }
    const double thickness = thinThickness + (heavyThickness - thinThickness) * current.pick;
    const double ratio = thickness / mediumThickness;
    const double stiffness = mediumStiffness * ratio * ratio * ratio;
    const double tip = 0.5 * pi * math::Sqrt(mediumTipKilograms * ratio / stiffness);
    // A thinner, more flexible pick yields deeper along the string before
    // slipping off; at the medium reference gauge (pick = 0.5, ratio = 1)
    // this equals the calibrated gripDepth.
    return impedance(s) * (gripDepth / ratio) / force + tip;
}

// The mod wheel lowers the palm onto the strings across all play modes: off at
// 0, touching with the measured lightest palm rest at 0.1, and pressing harder
// up to the heaviest measured palm mute at 1.0.
void BasstraPerformer::applyPalm() noexcept
{
    for (int s = 0; s < BasstraEngine::stringCount; ++s)
        placePluckingHand(s);
}

void BasstraPerformer::placePluckingHand(int s) noexcept
{
    const size_t idx = static_cast<size_t>(s);
    const double rest = palmRest[idx];
    if (!(rest > 0.0))
        return;
    double m = palmMetres;
    double r = 0.0;
    double w = palmWidth;
    if (wheel <= 0.0)
    {
        if (pluckHandResting[idx])
        {
            m = current.pickMetres;
            r = rest;
            w = fingerWidth;
        }
    }
    else
    {
        const double engage = math::Min(wheel / 0.1, 1.0);
        const double pressure = clamp((wheel - 0.1) / 0.9 + palmOffset, 0.0, 1.0);
        r = engage * rest * math::Exp2(pressure * palmLog2Ratio[idx]);
    }
    const AppliedDamper next {m, r, w};
    if (next == lastPalm[idx])
        return;
    lastPalm[idx] = next;
    guitar->setDamper(s, 0, m, r, w);
}

void BasstraPerformer::liftPluckingHand(int s) noexcept
{
    if (!pluckHandResting[static_cast<size_t>(s)])
        return;
    pluckHandResting[static_cast<size_t>(s)] = false;
    placePluckingHand(s);
}

bool BasstraPerformer::queue(const Midi& m) noexcept
{
    if (latency == 0)
        return false;
    if (delayedCount == maxMidi)
    {
        // Full: the oldest plays now rather than be lost.
        const Midi oldest = delayed[static_cast<size_t>(delayedHead)];
        delayedHead = (delayedHead + 1) % maxMidi;
        --delayedCount;
        dispatch(oldest);
    }
    delayed[static_cast<size_t>((delayedHead + delayedCount) % maxMidi)] = m;
    ++delayedCount;
    return true;
}

void BasstraPerformer::dispatch(const Midi& m) noexcept
{
    switch (m.kind)
    {
    case MidiKind::noteOn: playNoteOn(m.channel, m.note, m.velocity, m.string); break;
    case MidiKind::noteOff: playNoteOff(m.channel, m.note); break;
    case MidiKind::bend: playPitchBend(m.channel, m.value); break;
    case MidiKind::wheel:
        wheelTarget = m.value;
        wheel = now == 0 ? m.value : wheel + wheelAlpha * (wheelTarget - wheel);
        applyPalm();
        break;
    case MidiKind::pressure:
        vibratoTarget = m.value;
        vibratoDepth = now == 0 ? m.value : vibratoDepth + wheelAlpha * (vibratoTarget - vibratoDepth);
        break;
    case MidiKind::pedal: playSustain(m.value > 0.5); break;
    }
}

void BasstraPerformer::noteOn(int channel, int note, int velocity, int stringIndex) noexcept
{
    if (velocity <= 0)
    {
        noteOff(channel, note);
        return;
    }
    Midi m;
    m.time = now + latency;
    m.kind = MidiKind::noteOn;
    m.channel = channel & 15;
    m.note = note;
    m.velocity = velocity;
    m.string = stringIndex;
    if (!queue(m))
    {
        playNoteOn(channel, note, velocity, stringIndex);
        return;
    }
    if (note >= lowestNote && note <= highestNote)
    {
        bool alreadyPrepared = false;
        for (int i = 0; i < eventCount; ++i)
        {
            const Event& existing = events[static_cast<size_t>(i)];
            if (existing.time == now && existing.kind == EventKind::prepare && existing.due == m.time)
            {
                alreadyPrepared = true;
                break;
            }
        }
        if (!alreadyPrepared)
        {
            // The hand reads ahead: it goes to the notes as soon as it can.
            Event e;
            e.time = now;
            e.kind = EventKind::prepare;
            e.due = m.time;
            schedule(e);
        }
    }
}

void BasstraPerformer::playNoteOn(int channel, int note, int velocity, int stringIndex) noexcept
{
    if (note >= firstArticulationKey && note < firstArticulationKey + articulationCount)
    {
        latched = static_cast<Articulation>(note - firstArticulationKey);
        applyPalm();
        return;
    }
    if (note == fingerKey)
    {
        pluckStyle = PluckingStyle::fingers;
        fingers = true;
        return;
    }
    if (note == thumbKey)
    {
        pluckStyle = PluckingStyle::thumb;
        fingers = true;
        return;
    }
    if (note == pickDownKey || note == pickAlternateKey)
    {
        strokes = note == pickDownKey ? Stroke::down : Stroke::alternate;
        pluckStyle = note == pickDownKey ? PluckingStyle::pickDown : PluckingStyle::pickAlternate;
        fingers = false;
        return;
    }
    if (note == slapKey)
    {
        pluckStyle = PluckingStyle::slap;
        fingers = false;
        return;
    }
    if (note == popKey)
    {
        popping = true;
        return;
    }
    if (note == dampKey)
    {
        dampStrings(true);
        return;
    }
    if (note >= firstSoloKey && note < soloKeyEnd)
    {
        solo |= static_cast<std::uint8_t>(1u << (note - firstSoloKey));
        return;
    }
    if (!isPlayableKey(note) || pendingCount >= maxPending)
        return;
    pending[static_cast<size_t>(pendingCount++)] = {note, channel & 15, velocity, stringIndex};
}

void BasstraPerformer::noteOff(int channel, int note) noexcept
{
    Midi m;
    m.time = now + latency;
    m.kind = MidiKind::noteOff;
    m.channel = channel & 15;
    m.note = note;
    if (!queue(m))
        playNoteOff(channel, note);
}

void BasstraPerformer::playNoteOff(int channel, int note) noexcept
{
    if (note == popKey)
    {
        popping = false;
        return;
    }
    if (note == dampKey)
    {
        dampStrings(false);
        return;
    }
    // A solo lasts while its key is held.
    if (note >= firstSoloKey && note < soloKeyEnd)
    {
        solo &= static_cast<std::uint8_t>(~(1u << (note - firstSoloKey)));
        return;
    }
    channel &= 15;
    for (int i = 0; i < pendingCount; ++i)
        if (pending[static_cast<size_t>(i)].note == note
            && pending[static_cast<size_t>(i)].channel == channel)
        {
            for (int j = i + 1; j < pendingCount; ++j)
                pending[static_cast<size_t>(j - 1)] = pending[static_cast<size_t>(j)];
            --pendingCount;
            return;
        }
    int best = -1;
    for (int s = 0; s < BasstraEngine::stringCount; ++s)
    {
        const StringState& st = strings[static_cast<size_t>(s)];
        if (st.note != note || st.channel != channel || !st.keyDown)
            continue;
        if (best < 0 || st.order < strings[static_cast<size_t>(best)].order)
            best = s;
    }
    if (best < 0)
        return;
    {
        StringState& st = strings[static_cast<size_t>(best)];
        st.keyDown = false;
        if (pedal)
            st.sustained = true;
        else if (st.chord)
        {
            // Time from the key, not the staggered pick. A short chop
            // releases the whole shape together, including queued strings.
            const double held = static_cast<double>(now - st.keyDownAt) / sampleRate;
            const double grace = clamp(held - chopSeconds, 0.0, strumGraceSeconds);
            st.strumHeld = true;
            Event letGo;
            letGo.time = now + static_cast<std::int64_t>(grace * sampleRate);
            letGo.kind = EventKind::letGo;
            letGo.string = best;
            schedule(letGo);
        }
        else if (!strikeQueued(best))
        {
            cancelEvents(best, EventKind::staccatoRelease);
            release(best);
        }
    }
}

void BasstraPerformer::stopRub(int s) noexcept
{
    StringState& st = strings[static_cast<size_t>(s)];
    if (st.releasing || st.shifting || st.slide)
    {
        const double at = st.releasing ? st.releaseAt
            : (st.shifting ? st.shiftTo : fingerMetres(*guitar, s, st.fret, st.place));
        guitar->rub(s, at, 0.0, 0.0);
        st.releasing = false;
        st.shifting = false;
        st.slide = false;
    }
}

void BasstraPerformer::release(int s, bool handMoves) noexcept
{
    StringState& st = strings[static_cast<size_t>(s)];
    // A slow strum can take 3 x 120 ms to reach the G. Once the hand
    // lets the shape go, no key remains to stop a later strike.
    cancelEvents(s, EventKind::strike);
    cancelEvents(s, EventKind::slapBounce);
    cancelEvents(s, EventKind::liftTouch);
    cancelEvents(s, EventKind::leaveString);
    // The fretting finger lets go of the fret but stays on the string.
    const double rest = st.fret, place = st.place;
    const double stopped = stoppedFret(rest, place);
    const double at = fingerMetres(*guitar, s, stopped, place);
    // With lookahead a shift follows an actual fret change. Only in
    // live play do we have to guess whether a finger will glide on.
    const double glideDraw = glideHand.Unit(), glideFrets = 0.25 + 0.5 * glideHand.Unit();
    const double direction = glideHand.Unit();
    const bool glideDown = direction < 0.5;
    const bool gliding = !current.lookahead && handMoves && !steadyStroke && rest >= 1.0 && !damping
        && st.prepared < 0 && current.releaseNoise > 0.0 && glideDraw < glideShare * (lifeShare() + feel());
    const double glideTo = (glideDown && rest - glideFrets >= 1.0) || rest + glideFrets > 20.0
        ? rest - glideFrets : rest + glideFrets;
    const auto glideLength = static_cast<std::int64_t>(
        (slideBaseSeconds + slideSecondsPerFret * glideFrets) * slideTimingScale() * sampleRate);
    stopRub(s);
    const double relRes = stopped != 0.0 ? 0.25 * releaseFingerResistance(s) : releaseFingerResistance(s);
    guitar->setDamper(s, 1, at, relRes, fingerWidth);
    const double lift = steadyStroke
        ? liftSeconds
        : lifeDraw(liftSeconds, logBetween(shortestLiftSeconds, longestLiftSeconds, fretHand.Unit()));
    if (stopped != 0.0)
    {
        const double zScale = releaseLiftScale(s);
        const double flesh = (steadyStroke
            ? steadyLift
            : lifeDraw(steadyLift, logBetween(softestLift, firmestLift, fretHand.Unit()))) * zScale;
        // Higher clearance reduces crown contact. Bound the lift even
        // for settings extremely close to zero (11.5 mm is well clear).
        const double contact = current.releaseNoise * current.releaseNoise * st.strokeShare;
        const double chatter = contact > 0.0 && !damping
            ? chatterLiftMetres * 0.5 / math::Max(contact, 0.05) : 0.0;
        guitar->liftFromFret(s, flesh, chatter, lift);
        Event leave;
        leave.time = now + math::Max(static_cast<std::int64_t>(lift * sampleRate), gliding ? glideLength : 0);
        leave.kind = EventKind::leaveString;
        leave.string = s;
        schedule(leave);
    }
    // Draw the hand pressure even on a silent lift so every later
    // stroke keeps the same scatter at any Release noise setting.
    const double touch = !damping ? lightTouch(st.strokeShare) : 0.0;
    // The same draw chooses at most one gesture. Life 0 and the first
    // release keep the steady brush. From Life 0.5 up, the lowest 32 %
    // may catch, first as a glide if eligible, otherwise as a brush.
    const double variation = steadyStroke ? 0.0 : lifeShare();
    const bool brushing = !gliding && glideDraw < 1.0 - variation * (1.0 - brushShare);
    const double noise = brushing ? releaseBrushNewtons * touch : 0.0;
    // Estimate a graze at 35 to 100 % of the former travel, about two
    // to five wraps on the E (0.53 mm). Cap the mean speed at that of
    // the steady 15 ms lift even on a faster release.
    const double travel = releaseBrushMetres * (1.0 - variation * 0.65 * direction)
        * math::Min(1.0, lift / liftSeconds);
    const auto brushLength = static_cast<std::int64_t>(lift * sampleRate);
    if (noise > 0.0 && brushLength > 0)
    {
        // Each ramp of the string's rub runs a control period and aims at the
        // speed due at its end (controlUpdate), so the brush follows its
        // stroke at every rate rather than a control period behind it.
        const double u0 = math::Min(0.5, static_cast<double>(BasstraEngine::controlPeriod)
                                             / static_cast<double>(brushLength));
        const double v0 = travel * sampleRate / static_cast<double>(brushLength)
            * 6.0 * u0 * (1.0 - u0);
        guitar->rub(s, at, v0, noise);
    }
    // The finger lets the string go still bent, as a player mutes a bend or
    // a vibrato where it is: dropping it here retuned the ringing string by
    // up to a whole tone in one step, a click and a downward swoop at every
    // release of a bent note. leaveString() and allNotesOff() reset bend to
    // 1.0 once the finger leaves or the string clears.
    const double bent = st.bend;
    const std::uint64_t order = st.order;
    const int prepared = st.prepared;
    const std::int64_t preparedDue = st.preparedDue;
    st = StringState {};
    st.bend = bent;
    st.order = order;
    st.released = true;
    // The string loses its sustain during the lift, even if the contact
    // is silent. A later slide needs another stroke to carry it.
    st.releaseStart = now;
    st.releaseLength = brushLength;
    st.restFret = rest;
    st.place = place;
    st.prepared = prepared;
    st.preparedDue = preparedDue;
    // An open string has no fret to let go, and the fretting hand's finger
    // alone, lying where it would behind the 3rd fret (fingerMetres), sits on
    // the low E's 7th-partial node, a seventh of the string: the E rang on
    // there as a harmonic at 288 Hz, falling 52 dB a second. A bassist stops
    // an open string with the plucking hand too, its fingertip coming back to
    // rest where it plucks, as lightly as the lightest measured palm rest.
    // IDMT-SMT-Bass's open strings let go (8, 8, 7 and 8 releases on E, A, D
    // and G over its three basses and EQ settings) stand a median 26, 27, 26
    // and 23 dB down in the 50 ms from 50 ms after their steepest fall, re the
    // 100 ms before it (fretted releases 25, 26, 29 and 26;
    // Tools/idmt/bass_release_tails.py). Here, from 10 ms after the key up,
    // the E and A now stand 26 and 27 down (the finger alone 20 and 21), and
    // the 288 Hz harmonic 53 dB lower 0.3 s on. The D and G, 32 and 28 down
    // with the finger alone, go to 37 and 35: the finger's one flesh for every
    // string stops the light strings faster than recorded (README, Known
    // gaps).
    if (stopped == 0.0 && !damping)
    {
        pluckHandResting[static_cast<size_t>(s)] = true;
        placePluckingHand(s);
    }
    const std::uint32_t muteSeedWord = muteHand.Next();
    if (!damping && touch > 0.0)
    {
        // Soft low-mid pad settling onto the string to stop it (stronger on
        // open strings where the plucking hand does all the muting).
        const double openBoost = stopped == 0.0 ? 1.35 : 0.85;
        guitar->muteTouch(s, muteTouchShare * ordinaryForce * touch * openBoost,
                          muteTouchSeconds, muteSeedWord);
    }
    if (gliding && glideLength > 0)
    {
        st.shifting = true;
        // The trailing edge of the pad has already lost most of its
        // pressure. A short timing division cannot make it drag faster.
        st.rubNewtons = 0.5 * shiftNewtons * touch;
        // glideTo only gives a direction and distance. The last stopped
        // fret stays restFret for a subsequent pull-off or hammer.
        st.shiftFrom = at - 0.5 * fingerWidth;
        const double distance = fingerMetres(*guitar, s, glideTo, place) - at;
        const double limit = skimSpeed * glideLength / sampleRate;
        st.shiftTo = st.shiftFrom + clamp(distance, -limit, limit);
        st.shiftStart = now;
        st.shiftLength = glideLength;
    }
    if (noise > 0.0 && brushLength > 0)
    {
        st.releasing = true;
        st.releaseAt = at;
        st.brushTravel = travel;
        st.rubNewtons = noise;
    }
    // The hand that lets a note go lies across the free strings with it, and
    // on the bass stays there through the strokes that follow
    // (restOnIdleStrings). On IDMT-SMT-Guitar's Stratocaster fret runs
    // (dataset 2: frets 0 to 20 on every string, 126 releases with the other
    // five strings free), the other strings' own lines, 291 that stood 10 dB
    // over the noise before a release, fall a median 17 dB at it, into the
    // noise (32 stay 6 dB over it), and the open strings a note drives in
    // tune (unisons, octaves, fifths) are left 56 to 69 dB under its
    // strongest line (medians by string). Free, they were left here 29 to 41
    // dB under it, still ringing; under the hand, 58 dB and more, below the
    // recording's noise 77 to 85 dB down. The flesh is the finger's, where
    // the finger lies. On the Strat the strings rang free from the next
    // stroke, as that recording's own lines do in each note.
    for (int t = 0; t < BasstraEngine::stringCount; ++t)
    {
        StringState& free = strings[static_cast<size_t>(t)];
        if (free.note >= 0 || free.released || free.handResting)
            continue;
        guitar->setDamper(t, 1, fingerMetres(*guitar, t, rest, place), fingerResistance, fingerWidth);
        free.handResting = true;
    }
}

// A bassist keeps the strings it is not playing quiet: the plucking thumb
// rests on those below, the fretting hand's spare fingers lie across those
// above (owner, 2026-12-01, chosen over free strings; an A/B listening test
// comes before it ships). Free, they ring through the neck with the note:
// B2 on the G's 4th fret read 4.9 cents flat 0.35 to 0.8 s in, trading
// with the open E's third partial, and the open G read 5.5 cents flat in
// its first 90 ms through the A. IDMT-SMT-Bass's B2 on the G and on the
// D's 9th fret reads within 0.1 cents of its settled pitch over the same
// span (medians of its three basses), and after the release nothing rings
// over the recording's noise. Each idle string takes the flesh of a
// released note's finger (release) where the fretting hand is, from the
// first stroke on; a string holding a note, let go or about to be struck
// keeps its own.
void BasstraPerformer::restOnIdleStrings(int struck) noexcept
{
    const bool floatingThumb = pluckStyle == PluckingStyle::fingers || pluckStyle == PluckingStyle::slap;
    for (int t = 0; t < BasstraEngine::stringCount; ++t)
    {
        StringState& idle = strings[static_cast<size_t>(t)];
        if (t == struck || idle.note >= 0 || idle.released || strikeQueued(t))
            continue;
        if (!idle.handResting)
        {
            guitar->setDamper(t, 1, fingerMetres(*guitar, t, hand), fingerResistance, fingerWidth);
            idle.handResting = true;
        }
        // Floating-thumb right-hand muting rests on lower idle strings near
        // the pluck point to suppress sympathetic low-string boom.
        if (floatingThumb && t < struck && !pluckHandResting[static_cast<size_t>(t)])
        {
            pluckHandResting[static_cast<size_t>(t)] = true;
            placePluckingHand(t);
        }
    }
}

// The fretting hand laid flat across the strings where it is: the flesh of a
// released note's finger (release, above) on every string, which lets go of
// its fret. It stays while the key is held, so strokes under it are muted.
void BasstraPerformer::dampStrings(bool down) noexcept
{
    damping = down;
    // Key-up admits new strokes. The notes we stopped have no pending
    // release left, so keep each contact until its own string is played.
    if (!down)
        return;
    chordStart = -1000000;
    chordStrings = 0;
    orderCounter = 0;
    for (int s = 0; s < BasstraEngine::stringCount; ++s)
    {
        StringState& st = strings[static_cast<size_t>(s)];
        // Damp drops the whole shape, including strings not yet struck.
        cancelEvents(s, EventKind::staccatoRelease);
        cancelEvents(s, EventKind::letGo);
        cancelEvents(s, EventKind::strike);
        cancelEvents(s, EventKind::slapBounce);
        cancelEvents(s, EventKind::liftTouch);
        cancelEvents(s, EventKind::leaveString);
        cancelEvents(s, EventKind::shift);
        cancelEvents(s, EventKind::press);
        stopRub(s);
        guitar->setDamper(s, 1, fingerMetres(*guitar, s, hand), fingerResistance, fingerWidth);
        if (st.fret != 0.0)
            guitar->setFret(s, 0.0);
        // Bent strings stay bent under the hand. The damped line ends
        // here, even while the last motion dies away.
        const double bent = st.bend;
        st = StringState {};
        st.bend = bent;
        st.handResting = true;
    }
}

// A pick leaves the string at a tilt that changes from stroke to stroke, so
// the string's swing along the top sets off with its swing toward the poles
// or against it, and its partials' beats start at their sum or at their
// difference. On the Strat recorded direct (IDMT-SMT-Guitar, neck pickup, 78
// notes, one stroke each), the two decaying components fitted to each of the
// first six partials' envelopes over 2 s (295 fits where a pair beats one
// decay by 0.3 dB), taken back to the onset, start at their sum (cos of
// their phase over 0.5) in 30 % and at their difference (under -0.5) in
// 38 %, every string both ways. The same fit puts 73 % and 12 % on renders
// whose strokes all set the planes off together and 9 % and 72 % on renders
// whose strokes all set them apart. With every stroke alike every note beat
// alike: the 450 to 1400 Hz partials of the plain strings dipped together a
// second in and then held, where the recorded ones decline steadily. Half
// the 78 notes each way brings their early balance at 1.3 to 3.2 kHz to 2.8
// to 4.0 dB from the recording's, from 4.1 to 5.9.
bool BasstraPerformer::nextTiltOpposed() noexcept
{
    // A perfect hand (Life 0) tilts every stroke as it tilts the first.
    if (current.life == 0.0)
        return false;
    // xorshift32; its top bit is even enough from stroke to stroke, and from
    // this seed the first stroke after a reset sets the planes off together.
    return (tilt.Next() >> 31) != 0;
}

// A standard normal draw for the hand's scatter, within 2.5 deviations; the
// first stroke after a reset lands exactly where the controls put the hand, so
// a single note measures the controls.
double BasstraPerformer::nextScatter() noexcept
{
    return steadyStroke ? 0.0 : (lifeShare() + feel()) * normalDraw(scatter);
}

double BasstraPerformer::lifeDraw(double steady, double drawn) const noexcept
{
    // Log-linearly, so that the draws' spread narrows evenly as Life falls
    // and every draw is the steady value at 0.
    return steady * math::Pow(drawn / steady, lifeShare());
}

double BasstraPerformer::strokeForce(int velocity) noexcept
{
    // Keep natural human dynamic variation while flooring downward force dips
    // so an unlucky draw never drops a bass fundamental out of the mix.
    const double delta = forceScatter * nextScatter();
    const double bounded = clamp(delta, -0.11, 0.14);
    return velocityForce(velocity) * math::Exp(bounded);
}

void BasstraPerformer::pitchBend(int channel, double position) noexcept
{
    const double safe = math::IsFinite(position) ? clamp(position, -1.0, 1.0) : 0.0;
    Midi m;
    m.time = now + latency;
    m.kind = MidiKind::bend;
    m.channel = channel & 15;
    m.value = safe;
    if (!queue(m))
        playPitchBend(channel, safe);
}

void BasstraPerformer::playPitchBend(int channel, double position) noexcept
{
    channel &= 15;
    position = clamp(position, -1.0, 1.0);
    if (channel == 0)
        mainWheelPosition = position;
    else
        channelBend[static_cast<size_t>(channel)]
            = clamp(position * memberBendSemitones, 0.0, maximumFingerBend);
}

void BasstraPerformer::modWheel(double position) noexcept
{
    Midi m;
    m.time = now + latency;
    m.kind = MidiKind::wheel;
    m.value = clamp(position, 0.0, 1.0);
    if (!queue(m))
        dispatch(m);
}

void BasstraPerformer::channelPressure(double position) noexcept
{
    Midi m;
    m.time = now + latency;
    m.kind = MidiKind::pressure;
    m.value = clamp(position, 0.0, 1.0) * vibratoSemitones;
    if (!queue(m))
        dispatch(m);
}

void BasstraPerformer::sustain(bool down) noexcept
{
    Midi m;
    m.time = now + latency;
    m.kind = MidiKind::pedal;
    m.value = down ? 1.0 : 0.0;
    if (!queue(m))
        playSustain(down);
}

void BasstraPerformer::playSustain(bool down) noexcept
{
    pedal = down;
    if (down)
        return;
    for (int s = 0; s < BasstraEngine::stringCount; ++s)
        if (strings[static_cast<size_t>(s)].sustained)
            release(s);
}

void BasstraPerformer::allNotesOff() noexcept
{
    pendingCount = 0;
    eventCount = 0;
    delayedHead = delayedCount = 0;
    pedal = false;
    damping = false;
    popping = false;
    solo = 0;
    // Keep the latched style and the natural release, but end the
    // stroke. An immediate restart cannot rake, strum or slide from it.
    nextStrokeUp = false;
    lastPluckString = -1;
    lastPickedString = -1;
    chordStart = -1000000;
    chordStrings = 0;
    orderCounter = 0;
    for (int s = 0; s < BasstraEngine::stringCount; ++s)
    {
        StringState& st = strings[static_cast<size_t>(s)];
        st.order = 0;
        st.prepared = -1;
        // Lookahead can have pressed the fret before the pick arrives.
        if (st.note >= 0 || st.fretted)
            release(s, false);
        else
        {
            stopRub(s);
            if (st.bend != 1.0 || st.wheelPull != 0.0 || st.wheelMotion != 0.0)
            {
                st.bend = 1.0;
                st.wheelPull = st.wheelMotion = 0.0;
                guitar->setBend(s, 1.0);
            }
            guitar->setFret(s, 0.0); // a lift under way, its end dropped above
        }
    }
}

void BasstraPerformer::schedule(const Event& e) noexcept
{
    if (eventCount >= maxEvents)
        return;
    int i = eventCount++;
    while (i > 0 && events[static_cast<size_t>(i - 1)].time > e.time)
    {
        events[static_cast<size_t>(i)] = events[static_cast<size_t>(i - 1)];
        --i;
    }
    events[static_cast<size_t>(i)] = e;
}

void BasstraPerformer::cancelEvents(int stringIndex, EventKind kind) noexcept
{
    int keep = 0;
    for (int i = 0; i < eventCount; ++i)
        if (events[static_cast<size_t>(i)].string != stringIndex
            || events[static_cast<size_t>(i)].kind != kind)
            events[static_cast<size_t>(keep++)] = events[static_cast<size_t>(i)];
    eventCount = keep;
}

bool BasstraPerformer::strikeQueued(int stringIndex) const noexcept
{
    for (int i = 0; i < eventCount; ++i)
        if (events[static_cast<size_t>(i)].string == stringIndex
            && events[static_cast<size_t>(i)].kind == EventKind::strike)
            return true;
    return false;
}

bool BasstraPerformer::playOnSoundingString(const Pending& p, int& pluckedSlideString) noexcept
{
    // Under the flat hand a note is a muted stroke. A chord needs a
    // string for each note, not several moves along a single line.
    if (damping || pendingCount > 1)
        return false;
    // The line continues on the string it is ringing on.
    const bool requestedString = p.string >= 0 && p.string < BasstraEngine::stringCount
        && p.note >= openNote[p.string] && p.note - openNote[p.string] <= frets;
    // The latest line among `mask`'s strings, -1 none.
    const auto latestLine = [&](unsigned mask) {
        int line = -1;
        std::uint64_t latest = 0;
        for (int k = 0; k < BasstraEngine::stringCount; ++k)
        {
            // A tab's explicit playable string is the same constraint as in
            // assign(). An older line on another string cannot steal that note.
            if ((requestedString && k != p.string) || ((mask >> k) & 1u) == 0)
                continue;
            const StringState& st = strings[static_cast<size_t>(k)];
            // Sympathetic motion can make a string sound before a queued strum
            // has struck its owned note. That note cannot yet start a legato
            // line: fall back to picking the new note instead.
            // A key past the compass is no place for a line to move from.
            const double at = st.note < 0 && st.released ? st.restFret : st.fret;
            if (st.order > latest && at >= 0.0 && at <= frets && !strikeQueued(k)
                && guitar->isSounding(k))
            {
                latest = st.order;
                line = k;
            }
        }
        return line;
    };
    const auto reaches = [&](int k) {
        return k >= 0 && p.note >= openNote[k] && p.note - openNote[k] <= frets;
    };
    // A soloed string's line takes the note first, if it reaches it.
    int s = solo != 0 ? latestLine(solo) : -1;
    if (!reaches(s))
        s = latestLine((1u << BasstraEngine::stringCount) - 1u);
    if (!reaches(s))
        return false;
    const int fret = p.note - openNote[s];

    StringState& st = strings[static_cast<size_t>(s)];
    // A key let go before this note, even in the same frame as a sequencer's
    // back-to-back notes, has already run release(): the finger came up off
    // its fret and st.fret reads 0. It still rests where it was (restFret),
    // and that is where the hammer, pull-off or slide starts. Reading 0 here
    // slid every such note up from the nut and took every pull-off for a
    // hammer-on from the open string.
    const bool lifted = st.note < 0 && st.released;
    const double from = lifted ? st.restFret : st.fret;
    if (from == fret)
        return false; // A repeated pitch needs a new stroke.
    // Residual motion can keep isSounding true long after a finger has
    // muted the note. A slide carries only what still rings. Pluck at
    // the previous fret and travel from there in either direction.
    if (latched == Articulation::slide && lifted && now - st.releaseStart >= st.releaseLength)
    {
        if (stoppedFret(from, st.place) > 0.0)
            pluckedSlideString = s;
        return false;
    }
    cancelEvents(s, EventKind::letGo);
    cancelEvents(s, EventKind::staccatoRelease);
    cancelEvents(s, EventKind::slapBounce);
    cancelEvents(s, EventKind::liftTouch);
    cancelEvents(s, EventKind::leaveString);
    cancelEvents(s, EventKind::shift);
    cancelEvents(s, EventKind::press);
    stopRub(s);
    restOnIdleStrings(s);
    st.chord = false; // The single note ends at key-up, even after a strum.
    st.strumHeld = false;
    st.released = false;
    st.handResting = false;
    guitar->setDamper(s, 1, 0.0, 0.0);
    liftPluckingHand(s);
    if (st.bend != 1.0 || st.wheelPull != 0.0 || st.wheelMotion != 0.0)
    {
        st.bend = 1.0;
        st.wheelPull = st.wheelMotion = 0.0;
        guitar->setBend(s, 1.0);
    }
    st.bendSemitones = 0.0; // the finger lets the bend down as it moves on
    // A pull-off has its own stroke even when the previous key was
    // released first and the old finger pressure has already cleared.
    const double nominalForce = velocityForce(p.velocity);
    st.strokeShare = math::Min(1.0, nominalForce / ordinaryForce);
    if (latched == Articulation::legato)
    {
        if (fret > from)
            guitar->press(s, fret, BasstraEngine::actionMetres(fret), 0.5 * pressSeconds,
                          handScale(landingScatter));
        else
            guitar->setFret(s, fret);
        if (fret > 0)
            startVibrato();
        // Distribute the hammer-on impact / pull-off lateral flick into the
        // speaking length (rather than right beside the rigid fret node) and
        // scale finger release inversely with pitch so chained legatos and
        // half-step pull-offs on high frets keep clear fundamental sustain.
        const double place = nextPlace();
        const bool pullOff = fret < from;
        const double speaking = guitar->fretMetres(s, fret);
        double at = 0.0;
        if (!pullOff)
        {
            at = clamp(speaking * (1.0 - 0.16 * (0.85 + 0.30 * place)),
                       0.015, math::Max(0.015, speaking - 0.012));
        }
        else
        {
            const double oldAt = guitar->fretMetres(s, math::Max(from, 1.0));
            at = clamp(math::Min(oldAt, speaking * 0.84),
                       0.015, math::Max(0.015, speaking - 0.012));
            const double noise = !damping
                ? 0.65 * releaseBrushNewtons * lightTouch(st.strokeShare)
                : 0.0;
            const auto brushLength = static_cast<std::int64_t>(0.008 * sampleRate);
            if (noise > 0.0 && brushLength > 0)
            {
                st.releasing = true;
                st.releaseAt = oldAt;
                st.brushTravel = releaseBrushMetres;
                st.releaseStart = now;
                st.releaseLength = brushLength;
                st.rubNewtons = noise;
            }
        }
        const double f0 = math::Max(guitar->fundamentalHz(s), 60.0);
        const double rel = clamp((pullOff ? 0.24 : 0.20) / f0,
                                 pullOff ? 0.00040 : 0.00032,
                                 pullOff ? 0.0015 : 0.0012);
        const double force = (pullOff ? legatoPullOffShare : legatoHammerShare) * nominalForce;
        guitar->pluck(s, nextStrokeUp ? -force : force, at, rel, 0.0, pullOff);
        st.place = place;
        st.slide = false;
    }
    else
    {
        // A lift can interrupt another slide. The finger resumes at its
        // fractional position, but the string must sound the actual fret
        // even if the new slide never crosses another crown.
        if (lifted)
            guitar->setFret(s, stoppedFret(from, st.place));
        st.slide = true;
        st.rubNewtons = rubForce(s, frettedSlideNewtons);
        st.slideFrom = from;
        st.slideTo = fret;
        st.slideStart = now;
        st.slideLength = static_cast<std::int64_t>(
            (slideBaseSeconds + slideSecondsPerFret * math::Abs(fret - from)) * slideTimingScale() * sampleRate);
    }
    cancelEvents(s, EventKind::strike);
    st.note = p.note;
    st.channel = p.channel;
    st.keyDown = true;
    st.sustained = false;
    if (p.channel == 0)
        lastPickedString = fret > 0 ? s : -1;
    const double endFret = latched == Articulation::legato ? fret : from;
    st.fret = endFret;
    st.fretted = stoppedFret(endFret, st.place) > 0.0;
    st.struckAt = now;
    st.extraPressMetres = 0.0;
    guitar->setExtraFretPress(s, 0.0);
    if (fret > 0 && feel() > 0.0 && latched == Articulation::legato)
        pressForAttack(s, nominalForce);
    st.order = ++orderCounter;
    if (fret > 0)
        hand = fret;
    return true;
}

// Keep the attack with the stroke, including across a queued strum.
// A momentary pop uses its own finger hook whatever hand is latched.
// Harmonics still alternate fingers, but require a deliberate new touch.
void BasstraPerformer::setPluckingHand(Event& e, bool allowRake) noexcept
{
    e.style = pluckStyle;
    e.steady = steadyStroke;
    e.pop = popping;
    if (e.style == PluckingStyle::fingers && !e.pop)
    {
        e.raked = allowRake && !steadyStroke && e.string + 1 == lastPluckString;
        if (e.raked)
            e.finger = lastPluckFinger;
        else
        {
            e.finger = steadyStroke ? 0 : nextPluckFinger;
            lastPluckFinger = e.finger;
            nextPluckFinger = static_cast<std::uint8_t>(e.finger ^ 1u);
        }
    }
    lastStrokeRaked = e.raked;
    // Only a rest stroke leaves a finger on the next lower string.
    lastPluckString = e.style == PluckingStyle::fingers && !e.pop ? e.string : -1;
}

bool BasstraPerformer::prepareHarmonic(const Pending& p, double force, Event& e) noexcept
{
    // A natural harmonic, the lowest partial that gives the note, else the
    // octave harmonic over a fretted note, touched at half its length.
    // The lowest partial of string s that gives the note, 0 none.
    const auto partialOn = [&](int s) {
        // Nearest MIDI offsets of partials 2..6, rounded from
        // 12 log2(k). All are within the former 0.3 semitone tolerance.
        // This lookup selects a string only. The actual node sets pitch.
        constexpr int interval[] = {12, 19, 24, 28, 31};
        if (!strings[static_cast<size_t>(s)].keyDown)
            for (int k = 2; k <= 6; ++k)
                if (openNote[s] + interval[k - 2] == p.note)
                    return k;
        return 0;
    };
    int string = -1, partial = 0;
    double fret = 0.0;
    // A string asked for, as a tab names it, plays it if it can.
    if (p.string >= 0 && p.string < BasstraEngine::stringCount
        && !strings[static_cast<size_t>(p.string)].keyDown)
    {
        partial = partialOn(p.string);
        const int stopped = p.note - 12 - openNote[p.string];
        if (partial > 0)
            string = p.string;
        else if (stopped >= 1 && stopped <= frets)
        {
            string = p.string;
            partial = 2;
            fret = stopped;
        }
    }
    // The soloed strings first, then all of them. Untabbed playing prefers
    // 12-TET-compatible natural harmonics (2, 3, 4, 6) and artificial octave
    // harmonics over the 5th partial (-13.7 cents flat of equal temperament).
    for (const unsigned mask : {static_cast<unsigned>(solo), (1u << BasstraEngine::stringCount) - 1u})
    {
        for (const int k : {2, 3, 4, 6})
            for (int s = 0; s < BasstraEngine::stringCount && string < 0; ++s)
                if (((mask >> s) & 1u) != 0 && partialOn(s) == k)
                {
                    string = s;
                    partial = k;
                }
        if (string < 0)
            for (int s = BasstraEngine::stringCount - 1; s >= 0 && string < 0; --s)
            {
                const int f = p.note - 12 - openNote[s];
                if (((mask >> s) & 1u) != 0 && f >= 1 && f <= frets
                    && !strings[static_cast<size_t>(s)].keyDown)
                {
                    string = s;
                    partial = 2;
                    fret = f;
                }
            }
        if (string < 0)
            for (int s = 0; s < BasstraEngine::stringCount && string < 0; ++s)
                if (((mask >> s) & 1u) != 0 && partialOn(s) == 5)
                {
                    string = s;
                    partial = 5;
                }
    }
    if (string < 0)
        return false;

    cancelEvents(string, EventKind::strike);
    cancelEvents(string, EventKind::letGo);
    cancelEvents(string, EventKind::staccatoRelease);
    cancelEvents(string, EventKind::slapBounce);
    cancelEvents(string, EventKind::liftTouch);
    cancelEvents(string, EventKind::leaveString);
    cancelEvents(string, EventKind::shift);
    cancelEvents(string, EventKind::press);
    e.kind = EventKind::strike;
    e.string = string;
    e.fret = fret;
    e.force = force;
    e.nominalForce = velocityForce(p.velocity);
    e.harmonicPartial = partial;
    setPluckingHand(e, false);
    // The node nearest the nut, where a player touches.
    e.touchMetres = guitar->fretMetres(string, fret) * (partial - 1) / partial;
    e.touchResistance = harmonicTouchShare * impedance(string);
    e.pickOffset = strokePick;

    stopRub(string);
    StringState& st = strings[static_cast<size_t>(string)];
    st = StringState {};
    st.note = p.note;
    st.channel = p.channel;
    st.keyDown = true;
    st.keyDownAt = now;
    st.fret = fret;
    st.fretted = fret > 0.0;
    st.order = ++orderCounter;
    return true;
}

// A short descending pull-off or slide cannot start on an open string.
// At strike time the existing lookahead queue can reveal that continuation.
// Read only the next gesture, never consume it or add delay. Bound the work
// to 32 messages even under dense controller automation.
bool BasstraPerformer::descendingOrnament(const Pending& lead, Articulation initial, int start) const noexcept
{
    if (!current.lookahead || lead.string >= 0)
        return false;
    bool connected = initial == Articulation::legato || initial == Articulation::slide;
    if (!connected && initial != Articulation::sustain)
        return false;
    bool openCandidate = false;
    for (int pitch : openNote)
        openCandidate = openCandidate || lead.note == pitch;
    if (!openCandidate)
        return false;
    std::int64_t next = -1, lift = -1;
    int target = -1;
    for (int i = start; i < delayedCount; ++i)
    {
        const auto& m = delayed[static_cast<size_t>((delayedHead + i) % maxMidi)];
        if (next >= 0 && m.time > next)
            break;
        if (i - start >= 32)
            return false;
        if (m.kind == MidiKind::noteOff && m.note == lead.note && m.channel == lead.channel)
            lift = m.time;
        if (m.kind == MidiKind::noteOff && target >= 0 && m.note == target && m.channel == lead.channel)
            return false;
        if (m.kind != MidiKind::noteOn)
            continue;
        if (m.note == dampKey || (m.note >= firstSoloKey && m.note < soloKeyEnd))
            return false;
        if (m.note >= firstArticulationKey && m.note < firstArticulationKey + articulationCount)
        {
            const auto style = static_cast<Articulation>(m.note - firstArticulationKey);
            connected = style == Articulation::legato || style == Articulation::slide;
        }
        else if (m.note >= lowestKey)
        {
            if (next >= 0 || m.channel != lead.channel || m.string >= 0 || m.note == lead.note)
                return false; // another line, a chord or explicit tablature
            next = m.time;
            target = m.note;
        }
    }
    // Only anticipate a move within one low-position hand span.
    return connected && (lift < 0 || lift >= next) && target >= lowestNote && target < lead.note && lead.note - target <= 2;
}

void BasstraPerformer::assign(const Pending* notes, int count,
                              const std::array<bool, BasstraEngine::stringCount>& held,
                              std::uint8_t soloMask,
                              std::uint8_t forbiddenMask, Articulation style,
                              std::array<int, BasstraEngine::stringCount>& stringFor, int afterLead) const noexcept
{
    // A solo outweighs every preference of the hand's below (their sum over
    // six notes stays under 350), so a note leaves the soloed strings only
    // when none of them can take it: out of their range, or each taken by
    // another note of the same chord. A soloed string an earlier key holds
    // is re-fretted, as a player moves a line along its string, though a
    // free soloed string comes first. Leaving a note out must still cost
    // more than leaving the solo.
    const double offSolo = soloMask != 0 ? 400.0 : 0.0;
    const double leftOut = 100.0 + offSolo;
    constexpr double preparedBonus = 10.0;
    // A note the hand has gone ahead for: any other place, left out
    // included, costs preparedBonus more.
    const auto preparedSomewhere = [this](int note) {
        for (const StringState& st : strings)
            if (st.prepared == note)
                return true;
        return false;
    };
    const auto preparedElsewhere = [&](int s, int note) {
        return strings[static_cast<size_t>(s)].prepared != note && preparedSomewhere(note);
    };
    // Every way of putting the notes on distinct strings, lowest note first,
    // scored as a hand would find it: frets inside a four-fret span around
    // the hand, open strings in the low positions, no held string taken, low
    // notes on low strings.
    std::array<int, BasstraEngine::stringCount> trial {};
    // At most one note per string.
    const int placed = count < BasstraEngine::stringCount ? count : BasstraEngine::stringCount;
    double best = 1e300;
    bool used[BasstraEngine::stringCount] {};
    for (int s = 0; s < BasstraEngine::stringCount; ++s)
        used[s] = ((forbiddenMask >> s) & 1u) != 0;
    const bool stopOpen = placed == 1 && soloMask == 0 && !damping
        && descendingOrnament(notes[0], style, afterLead);
    // When just one automatic note joins a held shape, preserve it
    // wherever a free string can take the new note. Explicit string
    // choices, repeats and a full hand keep their usual rules.
    bool preserveHeld = false;
    if (placed == 1 && soloMask == 0 && notes[0].string < 0)
    {
        for (int s = 0; s < BasstraEngine::stringCount; ++s)
            if (!used[s] && !held[static_cast<size_t>(s)] && stringTakes(s, notes[0].note))
                preserveHeld = true;
    }
    const auto noteCost = [&](int s, int fret, const Pending& p) {
        const int note = p.note;
        // A held string is another key's, unless it is this key's own: a key
        // struck again while held plays its string again, as the hand
        // restrikes its shape, rather than doubling the note on a free string
        // (a G shape's open D, struck again, took the A's 5th fret).
        const StringState& on = strings[static_cast<size_t>(s)];
        const bool ownKey = on.note == note && on.channel == p.channel;
        double c = held[static_cast<size_t>(s)] && !ownKey ? 20.0 : 0.0;
        if (((soloMask >> s) & 1u) == 0)
            c += offSolo;
        if (!inCompass(note))
            return c; // no shape of the hand's reaches it
        // A string asked for, if it can play the note, outweighs every
        // preference of the hand's.
        if (p.string >= 0 && p.string < BasstraEngine::stringCount && p.string != s
            && note >= openNote[p.string] && note - openNote[p.string] <= frets)
            c += 1000.0;
        // Where the hand has already gone for this note: every other place
        // costs more. A charge, not a credit at the prepared string: the
        // search prunes on partial cost, which is a bound only while no
        // later note can lower it (a credit let it drop the prepared shape
        // for one a stretch away, C3 at the low E's 8th fret).
        if (preparedElsewhere(s, note))
            c += preparedBonus;
        // A fretted unison within reach beats the open string for a
        // descending ornament. Keep it cheaper to leave a held string alone.
        if (stopOpen && fret == 0)
            c += 9.0;
        // Vibrato rocks a stopped note. Prefer a fretted unison
        // when available, below the cost of a string override.
        if (style == Articulation::vibrato && placed == 1 && fret == 0)
            c += 18.0;
        // 34"-scale Simandl 1-2-4 fingering on lower frets (1..5 -> 3-fret span)
        // transitioning smoothly to 1-2-3-4 one-finger-per-fret (4-fret span)
        // above fret 6, with anchor shift cost and muddy high-fret low-string avoidance.
        if (fret == 0)
            return c + (hand <= 5.0 ? 0.0 : 3.2);
        const double reach = hand <= 5.0 ? 2.0 : (hand >= 7.0 ? 3.0 : 2.0 + 0.5 * (hand - 5.0));
        const double low = hand <= 5.0 ? math::Max(1.0, hand - 1.0) : hand;
        const double high = low + reach;
        const double shiftOut = (fret < low ? low - fret : 0.0) + (fret > high ? fret - high : 0.0);
        c += shiftOut + 0.20 * math::Abs(static_cast<double>(fret) - hand);
        // Avoid thick muddy high-fret notes on E/A unless position-motivated.
        if (s == 0 && fret > 7 && hand < 6.0)
            c += 2.8 * (fret - 7);
        else if (s == 1 && fret > 10 && hand < 8.0)
            c += 1.6 * (fret - 10);
        return c + 0.05 * fret;
    };
    const auto search = [&](const auto& self, int i, double cost) -> void {
        if (cost >= best)
            return;
        // The constant bound is what lets GCC see trial is never overrun
        // through the inlined recursion (-Warray-bounds).
        if (i >= placed || i >= BasstraEngine::stringCount)
        {
            int lowest = frets + 1, highest = 0;
            double extra = 0.0;
            for (int a = 0; a < placed; ++a)
            {
                if (trial[static_cast<size_t>(a)] < 0)
                    continue;
                const int f = notes[a].note - openNote[trial[static_cast<size_t>(a)]];
                if (f > 0 && f <= frets)
                {
                    lowest = f < lowest ? f : lowest;
                    highest = f > highest ? f : highest;
                }
                for (int b = a + 1; b < placed; ++b)
                    if (trial[static_cast<size_t>(b)] >= 0
                        && trial[static_cast<size_t>(b)] < trial[static_cast<size_t>(a)])
                        extra += 2.0;
            }
            const auto stretch = [](int low, int high) {
                // Three stops below seventh position, four above it.
                return 3.0 * math::Max(0, high - low - (low >= 7 ? 3 : 2));
            };
            const double newStretch = stretch(lowest, highest);
            // A held double stop still occupies the hand when a third
            // note arrives. Ignore released, replaced and open strings.
            for (int s = 0; s < BasstraEngine::stringCount; ++s)
            {
                const auto& st = strings[static_cast<size_t>(s)];
                if (used[s] || !held[static_cast<size_t>(s)] || !st.fretted || st.note < 0)
                    continue;
                const int f = static_cast<int>(math::Lround(st.fret));
                if (f > 0 && f <= frets)
                {
                    lowest = math::Min(lowest, f);
                    highest = math::Max(highest, f);
                }
            }
            // A new fingering may shift the hand. It must not be cheaper
            // to cut a held string just to reduce that reach. Limit the
            // additional preference to two frets of stretch.
            extra += math::Min(newStretch + 6.0, stretch(lowest, highest));
            if (cost + extra < best)
            {
                best = cost + extra;
                stringFor = trial;
            }
            return;
        }
        // Left out, if no string can take it.
        trial[static_cast<size_t>(i)] = -1;
        self(self, i + 1, cost + leftOut + (preparedSomewhere(notes[i].note) ? preparedBonus : 0.0));
        for (int s = 0; s < BasstraEngine::stringCount; ++s)
        {
            const int fret = notes[i].note - openNote[s];
            if (used[s] || !stringTakes(s, notes[i].note))
                continue;
            const auto& st = strings[static_cast<size_t>(s)];
            if (preserveHeld && held[static_cast<size_t>(s)]
                && (st.note != notes[i].note || st.channel != notes[i].channel))
                continue;
            used[s] = true;
            trial[static_cast<size_t>(i)] = s;
            self(self, i + 1, cost + noteCost(s, fret, notes[i]));
            used[s] = false;
        }
    };
    stringFor.fill(-1);
    search(search, 0, 0.0);
}

// A harder stroke is a faster hand, and the pick crosses the strings sooner:
// travel goes as one over the velocity, the Strum setting being the travel
// at the ordinary stroke (velocity 77). Asked for by the owner (2026-11-23);
// the law is ours. Below half the ordinary velocity the hand slows no
// further, so a soft strum is at most twice the setting.
double BasstraPerformer::strumTravelSeconds(double strumSeconds, double velocity) noexcept
{
    return strumSeconds * ordinaryVelocity / math::Max(velocity, 0.5 * ordinaryVelocity);
}

void BasstraPerformer::startStroke() noexcept
{
    // Sort what arrived together, lowest first.
    for (int i = 1; i < pendingCount; ++i)
        for (int j = i; j > 0 && pending[static_cast<size_t>(j - 1)].note
                                     > pending[static_cast<size_t>(j)].note;
             --j)
        {
            const Pending t = pending[static_cast<size_t>(j)];
            pending[static_cast<size_t>(j)] = pending[static_cast<size_t>(j - 1)];
            pending[static_cast<size_t>(j - 1)] = t;
        }

    const bool alternate = now - lastStroke
        < static_cast<std::int64_t>(alternateWithinSeconds * sampleRate);
    // Estimate one eighth note at 120 BPM with 50 ms for a laid-back
    // stroke. After a longer gap there is time to reset the finger.
    const bool rakingWindow = now - lastStroke < static_cast<std::int64_t>(0.30 * sampleRate);
    steadyStroke = lastStroke < 0;
    const double position = nextScatter();
    strokePick = clamp(pickScatterMetres * position, -0.009, 0.012);
    const bool isPick = pluckStyle == PluckingStyle::pickDown || pluckStyle == PluckingStyle::pickAlternate;
    const bool palmDown = math::Max(wheel, wheelTarget) > 0.0;
    palmOffset = palmDown && !steadyStroke ? lifeShare() * palmScatter * normalDraw(press) : 0.0;
    if (palmDown)
        applyPalm();
    // The stroke keys are the pick's: the fingers pluck a chord from its
    // lowest string up whatever stroke was latched before them (owner,
    // 2026-11-25).
    const bool strokeUp = isPick && !popping && strokes == Stroke::alternate && alternate && nextStrokeUp;
    nextStrokeUp = !strokeUp;
    lastStroke = now;
    const double sign = strokeUp ? -1.0 : 1.0;

    // A bend or a slide in is struck below the note, where the hand starts;
    // it goes up to the note after the pick.
    const int below = latched == Articulation::bend ? bendFrets
        : latched == Articulation::halfBend            ? 1
        : latched == Articulation::slideIn             ? slideInFrets
                                                       : 0;
    Pending notes[BasstraEngine::stringCount];
    int wanted[BasstraEngine::stringCount] {};
    int pluckedSlideString = -1;
    // Reserve the touched strings first, then time the whole stroke
    // together, including ordinary notes below the harmonic range.
    Event harmonics[BasstraEngine::stringCount];
    int harmonicCount = 0;
    double velocity = 0.0;
    int count = 0;
    for (int i = 0; i < pendingCount; ++i)
    {
        const Pending& p = pending[static_cast<size_t>(i)];
        if ((latched == Articulation::legato || latched == Articulation::slide)
            && playOnSoundingString(p, pluckedSlideString))
            continue;
        if (latched == Articulation::harmonic && harmonicCount < BasstraEngine::stringCount
            && prepareHarmonic(p, sign * strokeForce(p.velocity), harmonics[harmonicCount]))
        {
            velocity += p.velocity;
            ++harmonicCount;
            continue;
        }
        if (count < BasstraEngine::stringCount)
        {
            wanted[count] = p.note;
            notes[count] = p;
            if (pluckedSlideString >= 0)
                notes[count].string = pluckedSlideString;
            ++count;
        }
    }
    pendingCount = 0;
    if (count == 0 && harmonicCount == 0)
        return;
    // Only a single-note bend/slide-in should shift the pitch considered by assign(),
    // so low double-stops do not collapse onto the E string before voice assignment.
    if (count == 1 && below > 0 && inCompass(notes[0].note) && notes[0].note - below >= lowestNote)
        notes[0].note -= below;
    for (int i = 0; i < count; ++i)
        velocity += notes[i].velocity;
    const double travel = effectiveStrumSeconds(current.strumSeconds, velocity / (count + harmonicCount));

    std::array<int, BasstraEngine::stringCount> stringFor {};
    std::array<bool, BasstraEngine::stringCount> held {};
    for (int s = 0; s < BasstraEngine::stringCount; ++s)
        held[static_cast<size_t>(s)] = strings[static_cast<size_t>(s)].keyDown;
    std::uint8_t harmonicMask = 0;
    for (int i = 0; i < harmonicCount; ++i)
        harmonicMask |= static_cast<std::uint8_t>(1u << harmonics[i].string);
    if (count > 0)
        assign(notes, count, held, solo, harmonicMask, latched, stringFor);
    int first = BasstraEngine::stringCount, last = -1;
    for (int i = 0; i < count; ++i)
        if (stringFor[static_cast<size_t>(i)] >= 0)
        {
            first = stringFor[static_cast<size_t>(i)] < first ? stringFor[static_cast<size_t>(i)] : first;
            last = stringFor[static_cast<size_t>(i)] > last ? stringFor[static_cast<size_t>(i)] : last;
        }

    for (int i = 0; i < harmonicCount; ++i)
    {
        first = math::Min(first, harmonics[i].string);
        last = math::Max(last, harmonics[i].string);
    }
    for (int i = 0; i < harmonicCount; ++i)
    {
        Event& e = harmonics[i];
        const int crossed = strokeUp ? last - e.string : e.string - first;
        e.time = now + math::RoundToInt64(crossed * travel * sampleRate);
        schedule(e);
        // The finger lifts relative to the actual strike, even on a
        // wide voicing where the pick takes longer than the touch.
        Event lift;
        lift.time = e.time + static_cast<std::int64_t>(harmonicTouchSeconds * sampleRate);
        lift.kind = EventKind::liftTouch;
        lift.string = e.string;
        schedule(lift);
    }

    int activeCount = harmonicCount;
    for (int i = 0; i < count; ++i)
        if (stringFor[static_cast<size_t>(i)] >= 0)
            ++activeCount;

    double lowestFret = frets + 1.0;
    for (int i = 0; i < count; ++i)
    {
        const int s = stringFor[static_cast<size_t>(i)];
        if (s < 0)
            continue;
        // From a fret, never the open string: a bend needs a finger on the
        // string and a slide one to glide. So a note the shift put on an
        // open string comes up from its first fret instead.
        const int target = wanted[i] - openNote[s];
        StringState& st = strings[static_cast<size_t>(s)];
        const int shiftWanted = (inCompass(wanted[i]) && wanted[i] - below >= lowestNote) ? below : 0;
        const int rise = s == pluckedSlideString
            ? target - static_cast<int>(stoppedFret(st.restFret, st.place))
            : math::Min(shiftWanted, math::Max(target - 1, 0));
        const int fret = target - rise;
        if (fret > frets && inCompass(wanted[i]))
            continue;
        const bool dead = latched == Articulation::deadNote;
        // A finger the hand sent ahead is on its fret already.
        const bool pressed = st.prepared == notes[i].note && st.fretted && st.fret == fret;
        const double place = pressed ? st.place : nextPlace();
        // The pick crosses every string between, muted ones included; across a
        // multi-string chord strum the wrist imparts slightly more momentum to
        // the leading strings of the stroke than the trailing ones.
        const int crossed = strokeUp ? last - s : s - first;
        const int span = math::Max(last - first, 1);
        const double strumArc = !steadyStroke && count >= 3
            ? 1.0 + 0.04 * (1.0 - 2.0 * static_cast<double>(crossed) / static_cast<double>(span))
            : 1.0;

        Event e;
        // A single pick lands at the MIDI frame. On a chord, only the chosen
        // strum speed, the stroke's velocity and the strings crossed offset
        // each pick.
        e.time = now + math::RoundToInt64(crossed * travel * sampleRate);
        e.kind = EventKind::strike;
        e.string = s;
        e.fret = dead ? 0.0 : fret;
        e.nominalForce = velocityForce(notes[i].velocity);
        // Keep a single hand motion across the strings. A fuller
        // stroke loads the first contact slightly more than the last.
        // Estimate +/-4% at full Player Noise, half that for fingers.
        // feel() maps only the Rack knob's range. No extra random draw.
        const double sweep = count > 1 ? 2.0 * static_cast<double>(crossed) / span - 1.0 : 0.0;
        const double wrist = !steadyStroke && !dead && !damping && !popping && pluckStyle != PluckingStyle::slap
            ? feel() * clamp(0.5 * position, -1.0, 1.0) : 0.0;
        const double load = (isPick ? 0.032 : 0.016) * wrist * (1.0 - 0.25 * sweep);
        e.force = sign * strumArc * strokeForce(notes[i].velocity) * (1.0 + load);
        e.touchMetres = dead ? fingerMetres(*guitar, s, fret, place) : 0.0;
        e.touchResistance = dead ? fingerResistance : 0.0;
        // The fitted finger, 16.5 mm of it (fingerWidth); 0.5.0 laid 1.5 times
        // that on the string, past the 15 to 20 mm that fit IDMT-SMT-Bass,
        // where the treble falls too fast.
        e.touchWidth = dead ? fingerWidth : 0.0;
        // Estimate a 4 mm total drift across a full pick sweep.
        e.pickOffset = isPick ? clamp(strokePick + 0.002 * wrist * sweep, -0.009, 0.012) : strokePick;
        e.slideFrets = latched == Articulation::slideIn || s == pluckedSlideString ? rise : 0.0;
        e.bendSemitones
            = latched == Articulation::bend || latched == Articulation::halfBend ? rise : 0.0;
        setPluckingHand(e, activeCount == 1 && rakingWindow);
        e.staccato = latched == Articulation::staccato;
        // Without the lookahead the fretting finger reaches its fret with
        // the pick, unless it was sent ahead or already holds that fret.
        e.landing = !dead && fret > 0 && !pressed && !(st.fretted && st.keyDown && st.fret == fret);
        // A later note can take a string before a slow strum reaches it.
        // The old strike must not retune or excite the new note's string.
        cancelEvents(s, EventKind::strike);
        schedule(e);

        stopRub(s);
        cancelEvents(s, EventKind::slapBounce);
        cancelEvents(s, EventKind::liftTouch);
        cancelEvents(s, EventKind::letGo);
        cancelEvents(s, EventKind::staccatoRelease);
        cancelEvents(s, EventKind::leaveString);
        cancelEvents(s, EventKind::shift);
        cancelEvents(s, EventKind::press);
        st = StringState {};
        st.place = place;
        st.note = wanted[i];
        st.keyDownAt = now;
        st.channel = notes[i].channel;
        st.keyDown = true;
        st.fret = e.fret;
        st.fretted = !dead && fret > 0;
        st.order = ++orderCounter;
        if (fret > 0 && fret < lowestFret)
            lowestFret = fret;
    }
    // Which strings this stroke's chord has struck so far.
    if (now - chordStart > static_cast<std::int64_t>(chordWithinSeconds * sampleRate))
    {
        chordStart = now;
        chordStrings = 0;
    }
    for (int i = 0; i < count; ++i)
        if (stringFor[static_cast<size_t>(i)] >= 0)
            chordStrings |= static_cast<std::uint8_t>(1u << stringFor[static_cast<size_t>(i)]);
    for (int i = 0; i < harmonicCount; ++i)
        chordStrings |= static_cast<std::uint8_t>(1u << harmonics[i].string);
    const bool chord = (chordStrings & (chordStrings - 1)) != 0; // two strings or more
    for (int s = 0; s < BasstraEngine::stringCount; ++s)
        if ((chordStrings >> s) & 1u)
            strings[static_cast<size_t>(s)].chord = chord;
    // The next shape takes the hand from the strings it held for the strum,
    // once the rest of its chord has had the time to arrive and take theirs.
    for (int s = 0; s < BasstraEngine::stringCount; ++s)
        if (strings[static_cast<size_t>(s)].strumHeld)
        {
            cancelEvents(s, EventKind::letGo);
            Event letGo;
            letGo.time = now + static_cast<std::int64_t>(chordWithinSeconds * sampleRate);
            letGo.kind = EventKind::letGo;
            letGo.string = s;
            schedule(letGo);
        }
    // The hand settles where the shape's lowest fretted note sits within the
    // Simandl / upper-neck reach.
    const double reach = hand <= 5.0 ? 2.0 : (hand >= 7.0 ? 3.0 : 2.0 + 0.5 * (hand - 5.0));
    const double low = hand <= 5.0 ? math::Max(1.0, hand - 1.0) : hand;
    if (lowestFret <= frets && (lowestFret < low || lowestFret > low + reach))
        hand = lowestFret;
    unprepare();
}

// A finger the hand sent ahead to a note that went to another string lets
// that string go as a played note's finger does.
void BasstraPerformer::unprepare() noexcept
{
    for (int s = 0; s < BasstraEngine::stringCount; ++s)
    {
        StringState& st = strings[static_cast<size_t>(s)];
        if (st.prepared < 0 || st.note >= 0 || st.preparedDue > now)
            continue;
        st.prepared = -1;
        cancelEvents(s, EventKind::shift);
        cancelEvents(s, EventKind::press);
        if (st.shifting)
            guitar->rub(s, st.shiftTo, 0.0, 0.0);
        st.shifting = false;
        if (st.fretted)
            release(s);
    }
}

// The fretting hand reads the notes due at `due` and goes to them: on each
// string a note will take, a finger glides along it from where it rests,
// if it rests there, and presses the string to its fret, as early as the
// lookahead lets it and after the key holding the string lets go, and a
// little before the pick (the timings above).
void BasstraPerformer::prepareNotes(std::int64_t due) noexcept
{
    // The articulation and the damping hand as they will stand then.
    Articulation style = latched;
    bool damped = damping;
    bool sust = pedal;
    std::uint8_t soloMask = solo;
    Pending notes[BasstraEngine::stringCount];
    int count = 0;
    std::array<bool, BasstraEngine::stringCount> held {};
    std::array<std::int64_t, BasstraEngine::stringCount> freeAt {};
    freeAt.fill(-1);
    for (int s = 0; s < BasstraEngine::stringCount; ++s)
        held[static_cast<size_t>(s)] = strings[static_cast<size_t>(s)].keyDown;
    int afterLead = 0;
    for (; afterLead < delayedCount; ++afterLead)
    {
        Midi& m = delayed[static_cast<size_t>((delayedHead + afterLead) % maxMidi)];
        if (m.time > due)
            break;
        if (m.kind == MidiKind::noteOn)
        {
            if (m.note >= firstArticulationKey && m.note < firstArticulationKey + articulationCount)
                style = static_cast<Articulation>(m.note - firstArticulationKey);
            else if (m.note == dampKey)
                damped = true;
            else if (m.note >= firstSoloKey && m.note < soloKeyEnd)
                soloMask |= static_cast<std::uint8_t>(1u << (m.note - firstSoloKey));
            else if (m.time == due && !m.prepared && m.note >= lowestNote && m.note <= highestNote
                     && count < BasstraEngine::stringCount)
            {
                m.prepared = true;
                notes[count++] = {m.note, m.channel, m.velocity, m.string};
            }
        }
        else if (m.kind == MidiKind::pedal)
        {
            sust = m.value > 0.5;
        }
        else if (m.kind == MidiKind::noteOff)
        {
            if (m.note == dampKey)
                damped = false;
            else if (m.note >= firstSoloKey && m.note < soloKeyEnd)
                soloMask &= static_cast<std::uint8_t>(~(1u << (m.note - firstSoloKey)));
            bool canceledZeroLength = false;
            if (m.time == due)
            {
                for (int j = 0; j < count; ++j)
                    if (notes[j].note == m.note && notes[j].channel == m.channel)
                    {
                        for (int k = j + 1; k < count; ++k)
                            notes[k - 1] = notes[k];
                        --count;
                        canceledZeroLength = true;
                        break;
                    }
            }
            if (canceledZeroLength)
                continue;
            int oldest = -1;
            for (int s = 0; s < BasstraEngine::stringCount; ++s)
            {
                const StringState& st = strings[static_cast<size_t>(s)];
                if (st.keyDown && st.note == m.note && st.channel == m.channel && held[static_cast<size_t>(s)])
                    if (oldest < 0 || st.order < strings[static_cast<size_t>(oldest)].order)
                        oldest = s;
            }
            if (oldest >= 0 && !sust)
            {
                held[static_cast<size_t>(oldest)] = false;
                freeAt[static_cast<size_t>(oldest)] = m.time;
            }
        }
    }
    const bool fretting = style == Articulation::sustain || style == Articulation::vibrato
        || style == Articulation::staccato;
    if (count == 0 || !fretting || damped)
        return;

    // Sort what arrived together, lowest first, matching startStroke().
    for (int i = 1; i < count; ++i)
        for (int j = i; j > 0 && notes[j - 1].note > notes[j].note; --j)
        {
            const Pending t = notes[j];
            notes[j] = notes[j - 1];
            notes[j - 1] = t;
        }

    std::array<int, BasstraEngine::stringCount> stringFor {};
    assign(notes, count, held, soloMask, 0, style, stringFor, afterLead);
    const auto fullPress = static_cast<std::int64_t>(pressSeconds * sampleRate);
    const auto minPress = static_cast<std::int64_t>(0.015 * sampleRate);
    const auto minShift = static_cast<std::int64_t>(0.008 * sampleRate);
    const std::int64_t latest = due - static_cast<std::int64_t>(pickGapSeconds * sampleRate);
    const bool steady = steadyStroke && lastStroke < 0;
    for (int i = 0; i < count; ++i)
    {
        const int s = stringFor[static_cast<size_t>(i)];
        if (s < 0)
            continue;
        StringState& st = strings[static_cast<size_t>(s)];
        const int fret = notes[i].note - openNote[s];
        if (fret <= 0 || held[static_cast<size_t>(s)] || st.prepared >= 0)
            continue;
        const std::int64_t start = now > freeAt[static_cast<size_t>(s)] ? now : freeAt[static_cast<size_t>(s)];
        const std::int64_t available = latest - start;
        if (available < minPress)
            continue;
        st.prepared = notes[i].note;
        st.preparedDue = due;
        const double place = steady ? placeShare : nextPlace();
        const double force = velocityForce(notes[i].velocity);
        std::int64_t pressLen = available < fullPress ? available : fullPress;
        std::int64_t shiftLen = 0;
        // A finger already on the string, or about to be, at another fret.
        const bool resting = st.released || st.keyDown;
        const double from = st.keyDown ? st.fret : st.restFret;
        if (resting && from > 0.0 && from != fret)
        {
            const double frets = math::Abs(fret - from);
            const auto glide = static_cast<std::int64_t>(
                (slideBaseSeconds + slideSecondsPerFret * frets) * slideTimingScale() * sampleRate);
            const std::int64_t maxShift = available - minPress;
            const std::int64_t desiredShift = glide < maxShift ? glide : maxShift;
            if (desiredShift >= minShift)
            {
                shiftLen = desiredShift;
                const std::int64_t remPress = available - shiftLen;
                pressLen = remPress < fullPress ? remPress : fullPress;
                Event e;
                e.time = start;
                e.kind = EventKind::shift;
                e.string = s;
                e.from = fingerMetres(*guitar, s, from, st.place) - 0.5 * fingerWidth;
                e.to = fingerMetres(*guitar, s, fret, place) - 0.5 * fingerWidth;
                e.length = shiftLen;
                e.force = force;
                schedule(e);
            }
        }
        Event p;
        p.time = start + shiftLen;
        p.kind = EventKind::press;
        p.string = s;
        p.fret = fret;
        p.place = place;
        p.length = pressLen;
        // The finger frets as hard as the hand will pluck (landingStrokeShare):
        // the velocity's force, without the stroke's own scatter, whose draw
        // the stroke makes when it comes. Until 0.8.0 the fret press ahead of a
        // note landed alike at every velocity (51.3 dB under full scale at
        // velocity 40 and 120 on the A's 5th fret).
        p.force = force;
        p.steady = steady;
        schedule(p);
    }
}

void BasstraPerformer::runEvent(const Event& e) noexcept
{
    const int s = e.string;
    StringState& st = strings[static_cast<size_t>(s)];
    if (e.kind == EventKind::staccatoRelease)
    {
        if (!st.keyDown || st.struckAt < 0)
            return;
        st.keyDown = false;
        if (pedal)
            st.sustained = true;
        else
            release(s);
        return;
    }
    if (e.kind == EventKind::letGo)
    {
        if (!st.strumHeld)
            return;
        st.strumHeld = false;
        if (pedal)
            st.sustained = true;
        else
            release(s);
        return;
    }
    if (e.kind == EventKind::leaveString)
    {
        // Unless the hand has fretted or struck it since.
        if (!st.fretted && st.struckAt < 0)
        {
            if (e.touchResistance > 0.0)
            {
                const double settleRes = math::Max(1.5, releaseFingerResistance(s));
                const double stopped = stoppedFret(st.restFret, st.place);
                guitar->setDamper(s, 1, fingerMetres(*guitar, s, stopped, st.place), settleRes, fingerWidth);
            }
            else
            {
                if (st.bend != 1.0 || st.wheelPull != 0.0 || st.wheelMotion != 0.0)
                {
                    st.bend = 1.0;
                    st.wheelPull = st.wheelMotion = 0.0;
                    guitar->setBend(s, 1.0);
                }
                guitar->setFret(s, 0.0);
                Event settle;
                settle.time = now + static_cast<std::int64_t>(0.14 * sampleRate);
                settle.kind = EventKind::leaveString;
                settle.string = s;
                settle.touchResistance = 1.0;
                schedule(settle);
            }
        }
        return;
    }
    if (e.kind == EventKind::slapBounce)
    {
        if (!st.handResting)
            guitar->setDamper(s, 1, e.touchMetres, e.touchResistance, e.touchWidth);
        return;
    }
    if (e.kind == EventKind::liftTouch)
    {
        if (!st.handResting)
            guitar->setDamper(s, 1, 0.0, 0.0);
        return;
    }
    if (e.kind == EventKind::prepare)
    {
        prepareNotes(e.due);
        return;
    }
    if (e.kind == EventKind::shift || e.kind == EventKind::press)
    {
        // Unless the note went elsewhere, or a key took the string first.
        if (st.prepared < 0 || st.keyDown)
            return;
        if (e.kind == EventKind::shift)
        {
            stopRub(s);
            // A nearby fret is usually taken by another finger. At
            // normal Life estimate a 6 % chance across 40 mm, up to
            // the former one-in-five chance across a hand span. Vary
            // the skim between about half and all of the speed limit.
            const double touch = lightTouch(math::Min(1.0, e.force / ordinaryForce));
            const double distance = math::Abs(e.to - e.from);
            const double chance = math::Min(0.20, distance * 1.5) * (lifeShare() + feel());
            const double draw = glideHand.Unit();
            const double speed = skimSpeed * (0.55 + 0.45 * glideHand.Unit());
            // Only friction depends on contact. The separate press
            // event still reaches the requested fret at the same time.
            if (touch > 0.0 && draw < chance)
            {
                const double limit = speed * e.length / sampleRate;
                st.shifting = true;
                st.rubNewtons = shiftNewtons * touch;
                st.shiftFrom = e.from;
                st.shiftTo = e.from + clamp(e.to - e.from, -limit, limit);
                st.shiftStart = now;
                st.shiftLength = e.length;
            }
        }
        else
        {
            cancelEvents(s, EventKind::leaveString);
            cancelEvents(s, EventKind::slapBounce);
            cancelEvents(s, EventKind::liftTouch);
            stopRub(s);
            // The fingertip leaves the speaking length for the fret.
            guitar->setDamper(s, 1, 0.0, 0.0);
            const double dur = e.length > 0 ? static_cast<double>(e.length) / sampleRate : pressSeconds;
            const double stroke = e.force > 0.0
                ? landingStrokeShare * math::Pow(e.force / ordinaryForce, landingStrokePower)
                : 1.0;
            const double landingScale
                = (dur / pressSeconds)
                * (e.steady ? 1.0 : handScale(landingScatter) * (1.0 + 0.5 * feel())) * stroke;
            guitar->press(s, e.fret, BasstraEngine::actionMetres(e.fret), dur, landingScale);
            st.fret = e.fret;
            st.place = e.place;
            st.fretted = true;
            st.released = false;
        }
        return;
    }
    cancelEvents(s, EventKind::leaveString);
    cancelEvents(s, EventKind::shift);
    cancelEvents(s, EventKind::press);
    stopRub(s);
    if (damping || e.touchWidth > 0.0 || e.touchResistance == 0.0)
    {
        cancelEvents(s, EventKind::slapBounce);
        cancelEvents(s, EventKind::liftTouch);
    }
    const double speaking = guitar->fretMetres(s, e.fret);
    double pickAt = current.pickMetres + e.pickOffset;
    const bool naturalHarmonic = !damping && e.harmonicPartial >= 2;
    const bool deadOrDamp = damping || e.touchWidth > 0.0;
    liftPluckingHand(s);
    if (damping)
    {
        // A stroke under the damping hand, which stays.
        guitar->setDamper(s, 1, fingerMetres(*guitar, s, e.fret), fingerResistance, fingerWidth);
        guitar->liftFromFret(s, 0.0);
        guitar->setFret(s, 0.0);
        st.fretted = false;
        st.handResting = true;
    }
    else
    {
        restOnIdleStrings(s);
        if (e.fret == 0.0)
            guitar->liftFromFret(s, 0.0);
        guitar->setFret(s, e.fret);
        if (e.fret > 0.0)
            startVibrato();
        guitar->setDamper(s, 1, e.touchMetres, e.touchResistance, e.touchWidth);
        if (e.landing && e.fret > 0.0 && e.touchResistance == 0.0 && e.touchWidth == 0.0)
            guitar->press(s, e.fret, landingTravelShare * BasstraEngine::actionMetres(e.fret), landingSeconds,
                          handScale(landingScatter) * (1.0 + 0.5 * feel())
                              * landingStrokeShare * math::Pow(math::Abs(e.force) / ordinaryForce, landingStrokePower));
    }
    st.struckAt = now;
    if (st.channel == 0)
        lastPickedString = st.fretted ? s : -1;
    guitar->setBend(s, st.bend);
    const bool isPop = e.pop;
    const bool isPick = !isPop && (e.style == PluckingStyle::pickDown || e.style == PluckingStyle::pickAlternate);
    const bool isThumb = e.style == PluckingStyle::thumb && !isPop;
    const bool isSlap = e.style == PluckingStyle::slap && !isPop;
    // This stroke's own touch, after the first since a reset (strokeGrain),
    // and which finger plucks (fingerSplit).
    double zRelease = 0.0, zGrip = 0.0, zPush = 0.0, zGrain = 0.0, zTilt = 0.0;
    if (!e.steady)
    {
        const double spread = lifeShare() + feel();
        zRelease = spread * normalDraw(grain);
        zGrip = spread * normalDraw(grain);
        zPush = spread * normalDraw(grain);
        zGrain = spread * normalDraw(grain);
        zTilt = spread * normalDraw(grain);
    }
    const bool fingerStroke = !e.steady && e.style == PluckingStyle::fingers && !deadOrDamp && !isPop;
    const double fingerSide = fingerStroke ? (e.finger == 1 ? 1.0 : -1.0) : 0.0;
    double effectiveForce = e.force;
    if (naturalHarmonic)
        // High harmonics (p >= 3) take 1.65x so their touch-damped early
        // tension sag stays within 2 cents of the full-swing open pluck
        // at 0.22-0.40 s (BasstraPerformerTests::testAllTonesTuned).
        effectiveForce *= (e.harmonicPartial <= 2 ? 1.40 : 1.65);
    else if (deadOrDamp && isPick)
        effectiveForce *= 1.45;
    if (isThumb && !deadOrDamp)
        effectiveForce *= thumbForceShare;
    else if (isSlap)
        effectiveForce = math::Abs(effectiveForce) * (deadOrDamp ? 1.05 : 0.78);
    else if (e.raked && !deadOrDamp)
        effectiveForce *= 0.98;
    else if (fingerStroke)
        effectiveForce *= 1.0 + fingerSplitForce * fingerSide;
    if (isPop)
        // The finger hooks under the string. Allow slightly more
        // travel than an ordinary pluck before it slips off the tip.
        effectiveForce = -math::Abs(effectiveForce) * (deadOrDamp ? 1.05 : 1.10);
    if (isPick && !deadOrDamp && !naturalHarmonic)
        effectiveForce *= pickForceShare;
    if (e.staccato && !deadOrDamp)
        effectiveForce *= 1.06;
    const double force = math::Abs(effectiveForce);
    st.strokeShare = math::Min(1.0, force / ordinaryForce);
    // An upstroke catches the string from the treble side at a slightly steeper
    // wrist angle, striking 2.5 mm nearer the bridge with a slightly crisper
    // release than a downstroke.
    // The event owns its stroke direction, including the first stroke and
    // a string reached after another stroke has already been scheduled.
    const bool upstroke = effectiveForce < 0.0;
    if (naturalHarmonic)
        pickAt = harmonicPickAntinode(speaking, e.harmonicPartial,
                                      !isPick ? pickAt : pickAt - fingerOffsetMetres);
    else
    {
        if (isPick)
            pickAt -= upstroke ? fingerOffsetMetres + 0.0025 : fingerOffsetMetres;
        // Estimated hand positions at 135 mm Pick: thumb 240 mm from
        // bridge, hooked finger 213 mm. Track part of the player's travel,
        // varying by 5/3 mm per tilt unit. Keep clear of the stopping hand.
        else if (isSlap)
            pickAt = math::Min(0.61 * speaking, 0.213 + 0.20 * pickAt + 0.005 * zTilt);
        else if (isPop)
            pickAt = math::Min(0.52 * speaking, 0.171 + 0.31 * pickAt + 0.003 * zTilt);
        else if (e.raked)
            pickAt += 0.004;
        if (!isPick && !isSlap && !isPop)
        {
            // The fingers' and the thumb's reach, by the key's force
            // (fingerReachSoftMetres).
            const double nominal = e.nominalForce > 0.0 ? e.nominalForce : math::Abs(e.force);
            const double u = clamp((nominal - fingerReachSoftNewtons)
                                       / (fingerReachHardNewtons - fingerReachSoftNewtons), 0.0, 1.0);
            pickAt += fingerReachSoftMetres + (fingerReachHardMetres - fingerReachSoftMetres) * u;
        }
        pickAt += fingerSplitMetres * fingerSide;
        // Past the board the speaking length can end before the pick: it keeps
        // to the bridge's side of the middle, as a player's would; on high
        // frets keep the strike safely inside the speaking length.
        if (e.fret > frets)
            pickAt = clamp(pickAt, 0.012, math::Max(0.012, 0.45 * speaking));
        else
            pickAt = clamp(pickAt, 0.025, math::Min(maximumPluckMetres, 0.85 * speaking));
    }
    // Near the bridge saddle the string's transverse boundary stiffness is
    // higher so the pick slips off more crisply; over the neck it yields longer.
    const double boundaryYield = math::Pow(clamp(pickAt / yieldReferenceMetres, 0.35, 2.2), 0.22);
    // How hard the hand digs in is read from the key's force, as the reach
    // is, the thumb's lighter; a natural harmonic's force stands for its
    // touch, not a harder stroke.
    const double keyForce = e.nominalForce > 0.0 ? e.nominalForce : math::Abs(e.force);
    const double dig = deadOrDamp || naturalHarmonic ? 0.0 : digIn(isThumb ? thumbForceShare * keyForce : keyForce);
    double relSeconds = boundaryYield * (upstroke && isPick ? 0.88 : 1.0)
        * releaseSeconds(s, force, deadOrDamp && !isPick && !isSlap && !isPop, e.style, isPop, dig);
    if (isThumb && !naturalHarmonic)
        // The thumb's broader, softer pad leaves 2.2 times as slowly as the
        // finger's up to velocity 90; digging in, it leaves from the same
        // firm edge (releaseSeconds), its share falling log-linearly with
        // how hard it digs in, to 1.3 at velocity 127 (the thumb's force
        // there is 0.88 of the finger's). The Airwindows Rickenbacker's
        // thumb (Tools/reference/dynamics_brightening.py) brightens 2.5 to
        // 6 kHz on 35 to 300 Hz by -0.9 dB from its softest layer to its
        // middle and 17.3 from its middle to its hardest (neck pickup;
        // bridge 2.9 and 19.0); this thumb by -1.8 from velocity 21 to 64
        // and 15.6 from 64 to 127, where a constant 2.2 gave 7.6 (800 Hz to
        // 2.5 kHz from the middle up: 12.7 and 12.3, 16.7, 6.0). The 2.2 is
        // an estimate (README, Known gaps).
        relSeconds *= math::Pow(2.20, 1.0 - dig);
    else if (isSlap && !naturalHarmonic)
        relSeconds *= 0.48;
    else if (e.raked && !naturalHarmonic)
        relSeconds *= 1.12;
    else if (fingerStroke && !naturalHarmonic)
        relSeconds *= 1.0 + fingerSplitRelease * fingerSide;
    if (deadOrDamp && !isPick && !isSlap && !isPop)
        // Dead/damped strokes keep the muted 1.0 ms thump rather than
        // snapping an 8 mm taut pad into a slack muted string.
        relSeconds *= 1.0e-3 / mutedTipSeconds;
    // The finger and the thumb hold the string at the whole force before they
    // let it go (fingerHeldShare) when fretted/open; muted dead/damp notes
    // stay percussive (0.5) as calibrated to IDMT-SMT-Bass dead-note decays.
    const bool plainFinger = !isPick && !isThumb && !isSlap && !isPop;
    const bool holdsAll = (plainFinger || isThumb) && !deadOrDamp;
    relSeconds *= math::Exp((holdsAll ? heldReleaseGrain : releaseGrain) * zRelease);
    if (feel() > 0.0 && isPick)
    {
        // The edge can catch or slip sooner as the pick rotates in the grip.
        // This varies the existing physical contact, including on an open string.
        relSeconds *= 1.0 + 0.22 * feel() * (2.0 * playerHand.Unit() - 1.0);
    }
    if (current.life > 0.0 && (feel() > 0.0 || !e.steady) && st.fretted && e.touchResistance == 0.0 && !damping)
        pressForAttack(s, force);
    // The J voice pairs this bass with a softer finger roll. More of
    // the pad peels away gradually (BassString's raised cosine), taking
    // longer to clear the string. The firm edge still takes over as the
    // player digs in (digIn clamps to [0, 1]). This empirical touch for
    // new strokes on the J is independent of its two pickup volumes.
    // See Docs/validation/fender-2026-12-12.md for the MDM comparison.
    const double fingerRoll = plainFinger && !deadOrDamp && !naturalHarmonic
        && current.circuit.bass == BassCircuit::Bass::j ? 1.0 - dig * dig : 0.0;
    relSeconds *= 1.0 + 0.35 * fingerRoll;
    if (isPick && wheel > 0.0)
    {
        // A braced picking hand releases the pick over a longer effective contact.
        // Fit to the first 48 ms of Clean El. Guitar palm mutes with the palm's
        // pitch shift compensated: at full pressure add 0.30 of the struck
        // string's period (3.6 ms at E2, 0.91 ms at E4). Taper the extra
        // duration toward a light touch; the heel's separately measured damping
        // stays on the string, including when the wheel moves after this stroke.
        relSeconds += 0.30 * wheel * wheel / guitar->fundamentalHz(s);
    }
    // The flesh's give: the plucking finger's grip (fingerGripStiffness),
    // its pad's release (fingerTipSeconds); the thumb's broader pad softer,
    // the slapping thumb's bone and the popping finger's hook far harder.
    double contactStiffness = isPick
        ? BassString::contactStiffness * (0.65 + 0.70 * current.pick)
        : fingerGripStiffness;
    const double wrapScrapeScale = isPick
        ? (bassScrapeShare + (1.0 - bassScrapeShare) * wheel * wheel)
            * (0.18 + 1.05 * current.pick) * (1.0 - 0.65 * wheel * wheel)
            * math::Pow(clamp(force / ordinaryForce, 0.35, 2.2), 0.35)
            * (upstroke ? 1.15 : 1.0)
            * math::Exp(wrapGrain * zGrain)
        : 0.0;
    double contactWidth = 0.0;
    double fleshShape = 0.0;
    if (isPick)
    {
        contactWidth = 0.002;
        fleshShape = 0.12;
    }
    else if (plainFinger && !deadOrDamp)
    {
        contactWidth = fingerPadMetres;
        if (current.circuit.bass == BassCircuit::Bass::j)
            fleshShape = 0.55 * fingerRoll;
        else if (!naturalHarmonic && !e.steady && current.life > 0.0)
            fleshShape = clamp((0.03 + 0.03 * fingerSide + 0.03 * zRelease)
                               * (1.0 - dig * dig) * (lifeShare() + 0.5 * feel()), 0.0, 0.10);
    }
    else if (isThumb && !deadOrDamp)
        contactWidth = thumbPadMetres;
    else if (isSlap)
        contactWidth = deadOrDamp ? 0.004 : 0.0055;
    else if (isPop)
    {
        contactWidth = 0.0025;
        fleshShape = 0.55;
    }
    if (isThumb && !deadOrDamp)
        contactStiffness = 280.0;
    else if (isSlap)
        contactStiffness = deadOrDamp ? 4200.0 : 5200.0;
    if (isPop)
        contactStiffness = deadOrDamp ? 6200.0 : 8200.0;
    contactStiffness *= (1.0 - fingerSplitGrip * fingerSide) * math::Exp(gripGrain * zGrip);
    // The fingertip's skin on the wraps (BassString.cpp, fleshGrainDepth):
    // the finger's, and lightly the thumb's broader, softer side, growing
    // faster than the force as the pad presses into the wraps, and its
    // own on each stroke.
    const double fleshGrain = (plainFinger ? 1.0 : (isThumb && !deadOrDamp ? thumbGrainShare : 0.0))
        * math::Pow(force / ordinaryForce, fleshGrainGrowth)
        * (1.0 - fingerSplitGrain * math::Max(fingerSide, 0.0)) * math::Exp(wrapGrain * zGrain);
    const double pushScale = isSlap ? 2.1 : 1.0;
    const double push = pushScale * pushRatio * (1.0 - fingerSplitPush * fingerSide) * math::Exp(pushGrain * zPush);
    double effectiveHeld = holdsAll ? fingerHeldShare : heldShare;
    BassString::SlapPopParams slapPop {};
    if ((isSlap || isPop) && !naturalHarmonic)
    {
        // The extra stiffness lasts only while a thumb or a hook
        // drives the string into the frets. A steel-hard point here
        // overstates sustained treble. Keep the row's progressive
        // contact with a short, firmer response (see validation).
        // Do not give a brushed live note a quarter-strength impact.
        // Dead strokes retain their short, percussive floor.
        const double velScale = clamp(force / ordinaryForce, deadOrDamp ? 0.25 : 0.0, 2.2);
        // Let the existing hand variation change the strike and release, too.
        // Estimates tuned against attack/held ratios on a J bass. Vary
        // impact by 8% per tilt unit, bounded to +/-25%. Increase thump
        // 0.12 per thinner string to compensate its lower moving mass.
        // Compress the live thumb click (velocity exponent 0.80) while
        // keeping a firmer, mid-rich dead stroke. Allow about 2 dB loss
        // on the first end reflection. A damper absorbs it completely.
        const double edge = clamp(1.0 + 0.080 * zTilt, 0.75, 1.25);
        const double stringThumpLift = 1.26 + 0.12 * static_cast<double>(s);
        slapPop.reboundShare = deadOrDamp ? 0.0 : 0.78;
        if (isSlap)
        {
            effectiveHeld = 0.0;
            slapPop.technique = BassString::PluckTechnique::slap;
            slapPop.topPlaneScale = 0.18;
            slapPop.fretImpactStiffness = deadOrDamp ? 2.0e7 : 3.6e7;
            slapPop.fretImpactDecaySeconds = 0.014;
            slapPop.fretClearanceScale = deadOrDamp ? 0.50 : 0.22;
            slapPop.slapThumpImpulse = (deadOrDamp ? 10.5 : 26.0) * stringThumpLift * math::Pow(velScale, 1.05);
            slapPop.slapClackImpulse = (deadOrDamp ? 6.8 : 5.2) * math::Pow(velScale, 0.80) * edge;
            slapPop.slapClackMidShare = 0.19;
            slapPop.attackPitchSnapCents = deadOrDamp ? 0.0 : 24.0 * clamp(velScale, 0.0, 1.5);
            slapPop.attackPitchSnapDecaySeconds = 0.018;
        }
        else
        {
            // Estimate a full hook near velocity 100. A light catch
            // also leaves more of the normal action above the fret.
            const double u = math::Min(1.0, velScale / 1.50);
            const double engagement = u * u * (3.0 - 2.0 * u);
            // The hook rolls off earlier on a soft pop. In BassString
            // the held force sets the initial height via restingDeflection
            // at the actual pick point, speaking length and tension. A
            // shallow catch preloads about 85 percent (estimate). The
            // remaining motion comes from the same stroke, not extra gain.
            effectiveHeld = deadOrDamp ? fingerHeldShare : 1.0 - 0.15 * (1.0 - engagement);
            slapPop.technique = BassString::PluckTechnique::pop;
            slapPop.topPlaneScale = 0.28;
            slapPop.fretImpactStiffness = deadOrDamp ? 2.6e7 : 4.6e7;
            slapPop.fretImpactDecaySeconds = 0.016;
            slapPop.fretClearanceScale = deadOrDamp ? 0.45 : 0.24 + 0.32 * (1.0 - engagement);
            slapPop.slapThumpImpulse = 0.0;
            // The nonlinear part comes from how far the actual
            // collision pushes back (BassString). Keep the drive linear.
            slapPop.slapClackImpulse = 7.4 * velScale * edge;
            // A thicker winding spreads the contact over a wider patch.
            // Weight the low crown mode more on E and A than on D and G.
            slapPop.slapClackMidShare = 0.38 + 0.08 * (3 - s);
            slapPop.attackPitchSnapCents = deadOrDamp ? 0.0 : 21.0 * clamp(velScale, 0.0, 1.6);
            slapPop.attackPitchSnapDecaySeconds = 0.022;
        }
    }
    const bool opposed = nextTiltOpposed();
    if (!e.steady && !isSlap && !isPop && !deadOrDamp && current.life > 0.0)
        slapPop.topPlaneScale = opposed
            ? clamp(0.42 + 0.12 * zTilt, 0.25, 0.58)
            : clamp(0.88 + 0.15 * zTilt, 0.65, 1.08);
    // The fingertip's and the thumb's skin dragging on the string
    // (skinDragShare), each stroke its own; other strokes have their own contact below.
    const std::uint32_t skinSeedWord = skin.Next();
    double skinNewtons = 0.0;
    double followSeconds = skinFollowSeconds;
    if ((plainFinger || isThumb) && !isSlap && !isPop)
    {
        const double skinGrain = !e.steady ? clamp(math::Exp(0.32 * zGrain), 0.55, 1.80) : 1.0;
        const double skinPressure = math::Pow(clamp(force / ordinaryForce, 0.35, 1.8), 0.55);
        skinNewtons = current.life / BasstraControls::lifeDefault * skinDragShare
            * (isThumb ? thumbSkinShare : 1.0) * skinGrain * skinPressure * force;
    }
    else if (isPick && !naturalHarmonic && current.life > 0.0)
    {
        const double lifeScale = 0.5 + current.life; // 1.0 at lifeDefault (0.5), 1.5 at 1.0
        skinNewtons = lifeScale * pickContactShare * wrapScrapeScale * force;
        followSeconds = pickContactFollowSeconds;
    }
    else if ((isSlap || isPop) && !naturalHarmonic && current.life > 0.0)
    {
        // The pad brushes the winding during rebound. The short hooked
        // release ends earlier than the thumb. Use the same force path as
        // the fingertips, so the string, pickup and hand all colour it.
        // Estimate 3.6/5.3% of stroke force at full Life for 3.5/6.5 ms,
        // with 16% grain variation, bounded to keep the rub secondary.
        const double rub = clamp(1.0 + 0.16 * zGrain, 0.55, 1.50);
        skinNewtons = current.life * rub * force * (isPop ? 0.036 : 0.053);
        followSeconds = isPop ? 0.0035 : 0.0065;
    }
    // The palm shortens the skin drag on high frets. Otherwise
    // the noise drives the broad, short-lived resonance off centre.
    if (!naturalHarmonic && !deadOrDamp)
        skinNewtons *= 1.0 - wheelTarget * clamp((e.fret - 12.0) / 6.0, 0.0, 1.0);
    guitar->pluck(s, effectiveForce, pickAt, relSeconds,
                  push * force / (2.0 * impedance(s)), opposed,
                  effectiveHeld,
                  contactStiffness, wrapScrapeScale, contactWidth, fleshShape, fleshGrain, slapPop,
                  skinNewtons, followSeconds, skinSeedWord,
                  strokeTuning(s, e.fret, naturalHarmonic ? e.harmonicPartial : 0,
                               deadOrDamp ? 0.0 : wheelTarget, force));
    if (isSlap && !deadOrDamp && !naturalHarmonic)
    {
        // As the 6.5 ms thumb pulse subsides, the pad rests on
        // the string for about 12 ms. Heavier landings vary the contact.
        // Estimates around the original 4.5 ms landing. Keep contact
        // within 8..16 ms, resistance near 3/4 of string impedance
        // (0.42..1.10) so it damps the attack without choking the note.
        Event bounce;
        const double landing = clamp(0.0045 + 0.00035 * zPush, 0.0036, 0.0054);
        bounce.time = now + static_cast<std::int64_t>(landing * sampleRate);
        bounce.kind = EventKind::slapBounce;
        bounce.string = s;
        bounce.touchMetres = pickAt;
        bounce.touchResistance = clamp(0.73 + 0.15 * zGrip, 0.42, 1.10) * impedance(s);
        bounce.touchWidth = 0.016;
        schedule(bounce);
        Event lift;
        const double dwell = clamp(0.012 + 0.0014 * zRelease, 0.008, 0.016);
        lift.time = bounce.time + static_cast<std::int64_t>(dwell * sampleRate);
        lift.kind = EventKind::liftTouch;
        lift.string = s;
        schedule(lift);
    }
    if (e.staccato && st.keyDown && !st.sustained)
    {
        const double holdSec = clamp(0.14 - 0.04 * (force / (2.0 * ordinaryForce)), 0.065, 0.14);
        Event sr;
        sr.time = now + static_cast<std::int64_t>(holdSec * sampleRate);
        sr.kind = EventKind::staccatoRelease;
        sr.string = s;
        cancelEvents(s, EventKind::staccatoRelease);
        schedule(sr);
    }
    if (e.slideFrets != 0.0 && !damping)
    {
        st.slide = true;
        st.rubNewtons = rubForce(s, frettedSlideNewtons);
        st.slideFrom = e.fret;
        st.slideTo = e.fret + e.slideFrets;
        st.slideStart = now;
        st.slideLength = static_cast<std::int64_t>(
            (slideBaseSeconds + slideSecondsPerFret * math::Abs(e.slideFrets)) * slideTimingScale() * sampleRate);
    }
    if (e.bendSemitones > 0.0 && !damping)
    {
        const double bendScale = bendTimingScale();
        st.bendSemitones = e.bendSemitones;
        st.bendStart = now + static_cast<std::int64_t>(bendDelaySeconds * bendScale * sampleRate);
        st.bendLength = static_cast<std::int64_t>(bendRiseSeconds * bendScale * sampleRate);
    }
    if (!st.keyDown && !st.sustained && !st.strumHeld && st.note >= 0)
        release(s);
}

void BasstraPerformer::pressForAttack(int s, double force) noexcept
{
    // A more emphatic landing pulls extra length down behind the fret.
    // Its axial stiffness sets the pitch rise separately on each string.
    auto& st = strings[static_cast<size_t>(s)];
    const double grip = 0.6 + 0.4 * playerHand.Unit();
    st.extraPressMetres = math::Max(0.0, 1.0 - 10.0 * wheelTarget)
        * 12e-6 * (lifeShare() * attackPressBaseline + feel()) * grip
        * clamp(force / ordinaryForce, 0.0, 1.4);
    guitar->setExtraFretPress(s, st.extraPressMetres);
}

// Incidental contact has much less load than a deliberate fretted slide.
// All four strings are wound (BassString::construction). Map the one
// landing pressure draw p to 2p/(1+p), unity at the reference pressure
// and bounded below twice that. A grazing pad slips away. Give Feel the
// same 50 % extra range as the press landing. Release noise x scales
// the force by x(1+x), keeping full at twice reference but reducing
// the ordinary brush by 2.5 dB. See the release readings above.
double BasstraPerformer::lightTouch(double strokeShare) noexcept
{
    const double pressure = handScale(rubScatter);
    return woundRubShare * (2.0 * pressure / (1.0 + pressure)) * (1.0 + 0.5 * feel())
        * strokeShare * current.releaseNoise * (1.0 + current.releaseNoise);
}

double BasstraPerformer::rubForce(int s, double newtons) noexcept
{
    // Wraps catch the moving fingertip more strongly than the bare treble
    // strings, from a player's ordinary touch on (woundRubShare).
    const bool wound = BassString::construction(s).wound;
    const double baseline = newtons * handScale(rubScatter) * (wound ? woundRubShare : 1.0);
    const double friction = wound ? 3.0 : 0.65;
    return baseline * (1.0 + friction * feel());
}

double BasstraPerformer::nextPlace() noexcept
{
    return steadyStroke ? placeShare
                        : clamp(placeShare * math::Exp(lifeShare() * placeScatter * normalDraw(fretHand)),
                                nearestPlace, farthestPlace);
}

double BasstraPerformer::handScale(double logSpread) noexcept
{
    return steadyStroke ? 1.0 : math::Exp(lifeShare() * logSpread * normalDraw(fretHand));
}

// A newly fretted note: the hand rocks from it afresh, after the pick. Any
// fretted string already mid-rock eases back to its fret over pressSeconds
// rather than snapping down in a single control step.
void BasstraPerformer::startVibrato() noexcept
{
    const double currentRock = vibratoCycleDepth * (0.5 - 0.5 * math::Cos(vibratoPhase));
    if (currentRock > 0.0)
        for (StringState& st : strings)
            if (st.fretted && st.struckAt >= 0)
            {
                st.vibratoFrom = currentRock;
                st.vibratoSettleStart = now;
            }
    vibratoPhase = 0.0;
    vibratoHold = static_cast<std::int64_t>(vibratoDelayScaledSeconds() * sampleRate);
    vibratoCycleHz = vibratoRateHz() * math::Exp(-lifeShare() * vibratoPeriodScatter * normalDraw(wobble));
    vibratoCycleDepth = math::Exp(lifeShare() * vibratoDepthScatter * normalDraw(wobble));
}

bool BasstraPerformer::controlUpdateIdle() const noexcept
{
    if (wheel != wheelTarget || vibratoDepth != vibratoTarget || vibratoHold > 0)
        return false;
    const double vib = latched == Articulation::vibrato && vibratoDepth < latchedVibratoSemitones
        ? latchedVibratoSemitones
        : vibratoDepth;
    if (vib > 0.0)
        return false;
    for (int s = 0; s < BasstraEngine::stringCount; ++s)
    {
        const StringState& st = strings[static_cast<size_t>(s)];
        if (st.slide || st.extraPressMetres > 0.0 || st.shifting || st.releasing
            || (st.note >= 0 && st.fretted))
            return false;
    }
    return true;
}

void BasstraPerformer::controlUpdate() noexcept
{
    if (wheel != wheelTarget)
    {
        wheel = protocodus::dsp::control::SettlingGlide(wheel, wheelTarget, wheelAlpha, 1e-4);
        applyPalm();
    }
    if (vibratoDepth != vibratoTarget)
        vibratoDepth = protocodus::dsp::control::SettlingGlide(vibratoDepth, vibratoTarget, wheelAlpha, 1e-4);
    // Each cycle starts on the note, so a new cycle's rate and depth join
    // the last without a step.
    if (vibratoHold > 0)
        vibratoHold -= BasstraEngine::controlPeriod;
    else
    {
        vibratoPhase += 2.0 * pi * vibratoCycleHz * BasstraEngine::controlPeriod / sampleRate;
        if (vibratoPhase > 2.0 * pi)
        {
            vibratoPhase -= 2.0 * pi;
            vibratoCycleHz = vibratoRateHz() * math::Exp(-lifeShare() * vibratoPeriodScatter * normalDraw(wobble));
            vibratoCycleDepth = math::Exp(lifeShare() * vibratoDepthScatter * normalDraw(wobble));
        }
    }
    double rock = 0.0;
    bool haveRock = false;
    const auto settleLength = static_cast<std::int64_t>(pressSeconds * sampleRate);
    for (int s = 0; s < BasstraEngine::stringCount; ++s)
    {
        StringState& st = strings[static_cast<size_t>(s)];
        if (st.slide)
        {
            // The finger glides; the frets under it stop the string, each in
            // turn as the fingertip, its place behind the one it stops
            // (fingerMetres), crosses the one before. So a slide steps
            // through every fret between, as a fretted glissando does.
            const double place = st.place;
            const double before = stoppedFret(st.fret, place);
            const double u = st.slideLength > 0
                ? static_cast<double>(now - st.slideStart) / static_cast<double>(st.slideLength)
                : 1.0;
            if (u >= 1.0)
            {
                st.fret = st.slideTo;
                st.slide = false;
            }
            else
                st.fret = st.slideFrom + (st.slideTo - st.slideFrom) * u * u * (3.0 - 2.0 * u);
            const double nextFret = stoppedFret(st.fret, place);
            if (nextFret != before)
            {
                if (nextFret > 0.0)
                {
                    st.fretted = true;
                    guitar->press(s, nextFret, 0.12 * BasstraEngine::actionMetres(nextFret),
                                  0.25 * pressSeconds, 0.5);
                }
                else
                {
                    // The bend ends when the finger clears the first
                    // fret. On a slow slide from fret five this can
                    // precede the end of the gesture by over 80 ms.
                    st.fretted = false;
                    if (st.bend != 1.0 || st.wheelPull != 0.0 || st.wheelMotion != 0.0)
                    {
                        st.bend = 1.0;
                        st.wheelPull = st.wheelMotion = 0.0;
                        guitar->setBend(s, 1.0);
                    }
                    guitar->setFret(s, nextFret);
                }
            }
            // The pressing finger rubs along the string as it goes.
            const double travel
                = math::Abs(guitar->fretMetres(s, st.slideTo) - guitar->fretMetres(s, st.slideFrom));
            const double speed = st.slide && st.slideLength > 0
                ? travel * sampleRate / st.slideLength * 6.0 * u * (1.0 - u)
                : 0.0;
            guitar->rub(s, guitar->fretMetres(s, st.fret), speed, st.rubNewtons);
        }
        if (st.extraPressMetres > 0.0)
        {
            // Let the initial squeeze settle within 90 ms of the pick. The
            // underlying fretted tuning already includes the normal static force.
            const double u = clamp(static_cast<double>(now - st.struckAt) / (0.090 * sampleRate), 0.0, 1.0);
            guitar->setExtraFretPress(s, st.extraPressMetres * (1.0 - reach(u)));
            if (u >= 1.0)
                st.extraPressMetres = 0.0;
        }
        if (st.shifting)
        {
            const double u = st.shiftLength > 0
                ? static_cast<double>(now - st.shiftStart) / static_cast<double>(st.shiftLength)
                : 1.0;
            if (u >= 1.0)
            {
                guitar->rub(s, st.shiftTo, 0.0, 0.0);
                st.shifting = false;
            }
            else
            {
                const double travel = st.shiftTo - st.shiftFrom;
                guitar->rub(s, st.shiftFrom + travel * reach(u),
                            math::Abs(travel) * sampleRate / st.shiftLength * reachSpeed(u),
                            st.rubNewtons);
            }
        }
        if (st.releasing)
        {
            const double u = st.releaseLength > 0
                ? static_cast<double>(now - st.releaseStart) / static_cast<double>(st.releaseLength)
                : 1.0;
            if (u >= 1.0)
            {
                guitar->rub(s, st.releaseAt, 0.0, 0.0);
                st.releasing = false;
            }
            else
            {
                // The string ramps its rub to what is asked over the coming
                // control period: ask for the speed due at its end. Asking
                // for the speed due now left the brush a control period
                // behind its stroke, 0.67 ms at 48 kHz and 0.17 at 192: late
                // in the stroke, where its speed falls fastest, the E's 3rd
                // fret's brush (velocity 80 held 0.6 s, Release noise 0.5)
                // still ran 30 % faster at 48 kHz than at 192, and its
                // loudest 4 ms of 1 to 8 kHz after the key up read 1.4 dB
                // louder.
                const double ahead = math::Min(1.0, u + static_cast<double>(BasstraEngine::controlPeriod)
                                                        / static_cast<double>(st.releaseLength));
                guitar->rub(s, st.releaseAt,
                            st.brushTravel * sampleRate / st.releaseLength * 6.0 * ahead * (1.0 - ahead),
                            st.rubNewtons);
            }
        }
        if (st.note < 0 || !st.fretted)
            continue;
        double pushed = 0.0;
        if (st.bendSemitones > 0.0)
            pushed = st.bendSemitones
                * (st.bendLength > 0
                       ? reach(clamp(static_cast<double>(now - st.bendStart)
                                         / static_cast<double>(st.bendLength), 0.0, 1.0))
                       : 1.0);
        const double depth = latched == Articulation::vibrato && vibratoDepth < latchedVibratoSemitones
            ? latchedVibratoSemitones
            : vibratoDepth;
        double stringRock = 0.0;
        if (st.vibratoFrom > 0.0)
        {
            if (settleLength > 0 && now - st.vibratoSettleStart < settleLength)
                stringRock = st.vibratoFrom
                    * (1.0 - reach(static_cast<double>(now - st.vibratoSettleStart)
                                   / static_cast<double>(settleLength)));
            else
                st.vibratoFrom = 0.0;
        }
        if (depth != 0.0 && st.vibratoFrom == 0.0)
        {
            if (!haveRock)
            {
                rock = vibratoPhase != 0.0
                    ? vibratoCycleDepth * (0.5 - 0.5 * math::Cos(vibratoPhase))
                    : 0.0;
                haveRock = true;
            }
            stringRock = rock;
        }
        double playerPull = 0.0;
        if (st.channel == 0)
        {
            const double targetPull = lastPickedString == s
                ? 2.0 * math::Max(mainWheelPosition, 0.0)
                : 0.0;
            const double rate = targetPull > st.wheelMotion ? pullRise : pullRelease;
            st.wheelMotion += rate * (targetPull - st.wheelMotion);
            st.wheelPull += rate * (st.wheelMotion - st.wheelPull);
            if (math::Abs(st.wheelPull - targetPull) < 1.0e-5
                && math::Abs(st.wheelMotion - targetPull) < 1.0e-5)
                st.wheelPull = st.wheelMotion = targetPull;
            playerPull = st.wheelPull;
        }
        else
        {
            playerPull = channelBend[static_cast<size_t>(st.channel)];
        }
        const double semitones = playerPull + pushed + depth * stringRock;
        const double ratio = semitones == 0.0 ? 1.0 : math::Exp2(semitones * (1.0 / 12.0));
        if (ratio != st.bend)
        {
            guitar->setBend(s, ratio);
            st.bend = ratio;
        }
    }
}

void BasstraPerformer::render(float* left, float* right, int samples, Taps taps) noexcept
{
    if (!left || !right || samples <= 0)
        return;
    if (!isPrepared)
    {
        for (int i = 0; i < samples; ++i)
        {
            left[i] = 0.0f;
            right[i] = 0.0f;
            taps.rig.Bypass(i, 0.0, 0.0);
            taps.stringMic.Write(i, 0.0, 0.0);
            for (auto& p : taps.pickups)
                p.Write(i, 0.0, 0.0);
        }
        return;
    }
    if (pendingCount > 0)
        startStroke();
    constexpr int kMaxChunk = 256;
    auto stepGain = [&]() noexcept -> float {
        if (outputGain.current != outputGain.target)
        {
            outputGain.Next();
            if (outputGain.Settled(1.0e-6))
                outputGain.Snap(outputGain.target);
        }
        return static_cast<float>(outputGain.current);
    };
    int outerDone = 0;
    while (outerDone < samples)
    {
        const int blockSamples = math::Min(samples - outerDone, kMaxChunk);
        float dry[kMaxChunk];
        int blockDone = 0;
        while (blockDone < blockSamples)
        {
            if (now % BasstraEngine::controlPeriod == 0 && !controlUpdateIdle())
                controlUpdate();
            if (delayedCount > 0 && delayed[static_cast<size_t>(delayedHead)].time <= now)
            {
                while (delayedCount > 0 && delayed[static_cast<size_t>(delayedHead)].time <= now)
                {
                    const Midi m = delayed[static_cast<size_t>(delayedHead)];
                    delayedHead = (delayedHead + 1) % maxMidi;
                    --delayedCount;
                    dispatch(m);
                }
                if (pendingCount > 0)
                    startStroke();
                else
                    unprepare();
            }
            while (eventCount > 0 && events[0].time <= now)
            {
                const Event e = events[0];
                for (int i = 1; i < eventCount; ++i)
                    events[static_cast<size_t>(i - 1)] = events[static_cast<size_t>(i)];
                --eventCount;
                runEvent(e);
            }
            std::int64_t chunk = blockSamples - blockDone;
            if (eventCount > 0 || delayedCount > 0 || !controlUpdateIdle())
            {
                const std::int64_t toControl = BasstraEngine::controlPeriod - now % BasstraEngine::controlPeriod;
                chunk = chunk < toControl ? chunk : toControl;
                if (eventCount > 0 && events[0].time - now < chunk)
                    chunk = events[0].time - now;
                if (delayedCount > 0 && delayed[static_cast<size_t>(delayedHead)].time - now < chunk)
                    chunk = delayed[static_cast<size_t>(delayedHead)].time - now;
            }
            const int n = static_cast<int>(chunk);
            guitar->process(dry + blockDone, n, taps.Offset(outerDone + blockDone).Coils<2>(false, true));
            blockDone += n;
            now += chunk;
        }
        float* outL = left + outerDone;
        float* outR = right + outerDone;
        const auto part = taps.Offset(outerDone);
        part.MirrorCoils(blockSamples);
        amp->process(dry, outL, outR, blockSamples, part.rig);
        if (outputGain.current != outputGain.target)
        {
            for (int i = 0; i < blockSamples; ++i)
            {
                const float outGain = stepGain();
                std::array<float, 2> frame {outL[i] * outGain, outR[i] * outGain};
                limiter.Process(frame);
                outL[i] = frame[0];
                outR[i] = frame[1];
            }
        }
        else if (outputGain.current == 1.0)
        {
            for (int i = 0; i < blockSamples; ++i)
            {
                std::array<float, 2> frame {outL[i], outR[i]};
                limiter.Process(frame);
                outL[i] = frame[0];
                outR[i] = frame[1];
            }
        }
        else
        {
            const float outGain = static_cast<float>(outputGain.current);
            for (int i = 0; i < blockSamples; ++i)
            {
                std::array<float, 2> frame {outL[i] * outGain, outR[i] * outGain};
                limiter.Process(frame);
                outL[i] = frame[0];
                outR[i] = frame[1];
            }
        }
        outerDone += blockSamples;
    }
}

void BasstraPerformer::render(float* out, int samples) noexcept
{
    if (!out || samples <= 0)
        return;
    constexpr int kMaxChunk = 256;
    float tmpL[kMaxChunk];
    float tmpR[kMaxChunk];
    int done = 0;
    while (done < samples)
    {
        const int n = math::Min(samples - done, kMaxChunk);
        render(tmpL, tmpR, n);
        for (int i = 0; i < n; ++i)
            out[done + i] = 0.5f * (tmpL[i] + tmpR[i]);
        done += n;
    }
}

} // namespace basstra
