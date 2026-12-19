#include "BassString.h"

#include "ProtocodusDSP/Filters/DelayLine.h"
#include "ProtocodusDSP/Filters/WaveguideDesign.h"
#include "ProtocodusDSP/Math/Builtins.h"
#include "ProtocodusDSP/Math/FastMath.h"
#include "ProtocodusDSP/Math/Simd.h"

#include <climits>

#if defined(__GNUC__) || defined(__clang__)
#define BASSTRA_FORCE_INLINE __attribute__((always_inline)) inline
#else
#define BASSTRA_FORCE_INLINE inline
#endif

namespace basstra
{
namespace
{
namespace math = protocodus::dsp::math;
namespace filters = protocodus::dsp::filters;

// Barrier-free 2-lane float vector (alignof == 4) from ProtocodusDSP,
// avoiding KeepFloat2Width inline-asm barriers (~13% CPU regression in
// BassString's sample loop) while keeping SSE/NEON alignment safe on x86_64.
using Float2 = math::Float2Fast;
static_assert(sizeof(Float2) == 8 && alignof(Float2) == 4, "Float2 ABI");
using Float4 = math::Float4;
static_assert(sizeof(Float4) == 16 && alignof(Float4) == 4, "Float4 ABI");

constexpr double pi = math::kPi;
// Young's modulus of the strings' steel.
constexpr double steelModulus = 207e9;

// D'Addario's EXL165 long-scale set (.045 .065 .085 .105, nickel-plated
// steel round wound), the gauges of Fender's own 7250M. Masses come from the
// tensions D'Addario publishes for it at 34 in (G2 42.5, D2 48.4, A1 45.3
// and E1 38.1 lb): mu = T / (2 L f)^2.
//
// Stiffness: B of the open string, read on IDMT-SMT-Bass's bass 3 (Abesser
// et al., Fraunhofer IDMT; fingerstyle notes at frets 0 to 12 on every
// string, through its three pickup settings, 156 notes): each note's partials
// up to 5 kHz on one long FFT, f_k = k f sqrt(1 + B k^2) fitted by least
// squares weighted by level, and B taken back to the open string by the
// speaking length squared; medians 7.8e-5, 5.45e-5, 4.08e-5 and 3.08e-5.
// The dataset's other two basses give 1.19e-4 and 8.5e-5 on the E and
// 3.0e-5 and 2.2e-5 on the G. B = pi^3 E d^4 / (64 T L^2) puts the steel that
// bends at 0.022, 0.0211, 0.0199 and 0.018 in, the cores BassBridge stretches.
//
// Decay: the fundamental's is the string's own, without the neck, which adds
// its share at each fret (BassNeck). Fleischer measured a Precision copy's
// open strings (the Action Bass, "Dead Spots of Electric Basses II",
// Beitraege zur Vibro- und Psychoakustik 1/00, Fig. 45: T30 of the whole
// signal 26, 30, 31 and 18 s on the E, A, D and G), here as twice that. The
// eighth harmonic's is bass 3's: every partial of its notes at frets 0 to 12
// through its three pickup settings, its decay from 100 ms to the player's
// mute or the noise, pooled by third-octave band with the per-second law
// below, D (a + (1 - a) r), and D read in the band of the open string's
// eighth partial (353 to 706 Hz): 9.1, 8.3, 8.7 and 9.5 dB/s. Above 1.4 kHz
// bass 3 reads 1 to 4 dB/s, its hum's harmonics standing over the strings'
// partials; the dataset's other two basses, read the same way, lose 35, 31,
// 22, 27 and 15 dB/s around 2.24 kHz on their A, D and G, and their median,
// 27 dB/s, holds every string's top here (60 / 27 = 2.2 s). Those are
// whole wound strings' decays, the wraps' rubbing on the core included, so
// the wraps' own lowpass (wrapLoss) stays off until the sets' tops are read
// string by string (README, Known gaps). 0.5.0 set it to 9 to 11 dB/s at
// 2.8 kHz on top of that measured top, counting the wraps twice, shortened
// the top to 2.0 s and lengthened the fundamentals past Fleischer's; 0.7.0
// restored the measured values.
//
// Wraps: a round wound bass string has a hexagonal core, one inner wrap and
// the outer wrap a finger slides over. Taking both wraps alike, the outer
// one is a quarter of the gauge less the core above: 0.53, 0.41, 0.29 and
// 0.17 mm, an estimate (README, Known gaps). A finger sliding at 0.5 m/s
// rides over them at 0.9 to 2.9 kHz.
//
// The low E's fundamental is Fleischer's twice-T30 again since 3.6.0, by
// ear (Docs/decisions.md, 2026-12-11): read over each note's whole length
// (Tools/idmt/bass_partials.py, frets 0 to 12), IDMT-SMT-Bass's three
// basses lose their E's fundamental at 4.5, 3.6 and 4.1 dB/s and the MDM
// Jazz Bass's sustains at 2.4, where 12 s gave 7.9 and 52 s gives 3.4 (the
// 2nd partial 6.7, theirs 5.0 to 6.6). The two Precisions recorded direct
// below fall about twice as fast; the owner chose the longer E over them
// and over 24 s. What follows is why 0.9.0 to 3.5.1 held 12 s. A whole signal's
// decay time follows its slowest partial, and on the E that is not the
// fundamental: the PBF Precision sample's open E loses its fundamental at
// 8.3 dB/s while its second partial falls 1.6 dB/s, and two Precisions
// recorded direct put the open E's fundamental at 7.2 s (PBF) and 7.5 s
// (Zenodo 21701071 Eksternal II, median of 6 takes) T60, its E string 5.7 to
// 8.9 s from the nut to the 12th fret (the P-bass benchmark's boom study,
// 2026-12-04). Until 0.9.0 the E took 52 s here and its open fundamental
// rang 14.9 s on the benchmark, twice either recording's, the low band
// barely falling (35 to 200 Hz, its first 200 ms over 0.6 to 1.2 s: 3.3 dB
// against Eksternal II's 9.4). 12 s, with the neck's share on top, gives
// the open E 7.5 s and the low band 6.3 dB; the E's frets 12 to 19 then
// ring 5.0 to 6.5 s, as Eksternal II's 12th does (5.7 s). The A, D and G keep
// Fleischer's: their fundamentals already sit inside the recordings' span
// (A 30 s against 22 and 34, D 33 against 12 and 29, G 22 against 3.3 and
// 17).
//
// String age (setStringAge, 0 fresh to 1 worn) adds the wraps' lowpass of
// a worn set, wornWrapLoss at wrapHz, on top of the fresh table (1.5, 0.5,
// 0.25, 0.15 dB/s fresh wrap friction loss; worn adds 400, 250, 80 and
// 40 dB/s on the E, A, D and G, thick strings dulling first). At the worn
// end the E's and A's 800 Hz to 5 kHz over 60 to 200 ms falls toward
// Eksternal II's worn E and A, whose top is gone 150 ms into a note, and
// away from Sound On Sound's fresh clean Precision DI, which the fresh
// default keeps: on the P-bass benchmark's open E at velocity 80 it reads
// -28.3 dB of the note fresh and -38.9 worn (the open A -28.9 and -34.0;
// Eksternal II's E and A about -42 to -45). Voiced to those two recordings,
// an estimate (README, Known gaps).
constexpr BassString::Construction strings[BassString::stringCount] = {
    {41.2034447, 3.3465e-2, 7.80e-5, 52.0, 6.6, 2240.0, 2.2, 1.5,  true, 0.53e-3, 400.0},  // E1 .105
    {55.0000000, 2.2329e-2, 5.45e-5, 60.0, 7.2, 2240.0, 2.2, 0.5,  true, 0.41e-3, 250.0},  // A1 .085
    {73.4161920, 1.3390e-2, 4.08e-5, 62.0, 6.9, 2240.0, 2.2, 0.25, true, 0.29e-3, 80.0},   // D2 .065
    {97.9988590, 6.5982e-3, 3.08e-5, 36.0, 6.3, 2240.0, 2.2, 0.15, true, 0.17e-3, 40.0},   // G2 .045
};

// Flatwound ribbon-wrap string voicing estimates (README, Known gaps):
// face-to-face ribbon contact adds inter-wrap damping from ~300 Hz upward,
// interlocking ribbon wraps raise bending stiffness (~1.5x round wire),
// and ground flat outer surfaces cut wrap-ridge excitation by ~16.5 dB
// (Pakarinen, Penttinen and Bank, JASA 122(6), 2007).
constexpr double flatwoundStiffnessScale = 1.5;
constexpr double flatwoundFundamentalT60Scale = 0.92;
constexpr double flatwoundEighthT60Scale = 0.36;
constexpr double flatwoundHighT60Scale = 0.34;
constexpr double flatwoundRidgeScale = 0.15;
constexpr double flatwoundWrapLoss[BassString::stringCount] = {75.0, 52.0, 32.0, 20.0};

// A finger rubbing along a string (BassString::rub). The force over each
// wrap grows in proportion to the slide's speed: the squeak of a finger slid
// along a wound string has an RMS amplitude linear in the sliding speed, as
// its harmonics' frequency is (Pakarinen, Penttinen and Bank, "Analysis of
// handling noises on wound strings", JASA 122(6), EL197-EL202, 2007).
// ridgeGain is that force's share of the pressing force per m/s. It is set
// against the Rickenbacker training set's seven recorded finger squeaks
// (Xtras, keys 23 to 34): their loudest 50 ms from 1 to 6 kHz stand 4.8 to
// 9.1 dB under its mid layer's notes (median 6.1, RMS over a note's first
// 0.5 s). Their fingers rest on the strings, no note fretted (their 50 to
// 500 Hz stands 11 to 18 dB under the whole). Taken as moving at a slide's
// press, 0.6 N, a release glide at a shift's touch (shiftNewtons in
// BasstraPerformer.cpp) on the E, A and D at frets 5 and 12, velocity 80,
// reads 10.9 to 13.6 dB under its note there (median 12.0); at the old
// share, 0.04 of the force above 0.1 m/s, it read 46 to 51 dB under. Which
// press the recordings were played with is chosen by ear (Docs/decisions.md).
// Since 3.5.1 the glide presses at a twentieth of that touch, 26 dB lower
// (shiftNewtons).
// The skin's roughness, low-passed at 2 kHz, rises to its share over
// ridgeSpeed; voiced in BasstraPerformer.
constexpr double ridgeGain = 2.55;
constexpr double ridgeSpeed = 0.1;
constexpr float roughness = 0.02f;
// Fixed clock for skin drag noise so one stroke drags the same noise across
// host sample rates (matching oscillators::StringRub::kTextureRate).
constexpr double roughClockRate = protocodus::dsp::oscillators::StringRub::kTextureRate;
// A pressing finger meets its fret at this share of the speed a rigid
// quarter-cosine stroke would: fitted in BasstraPerformer so the ticks sit at
// the recordings' level.
constexpr double landingShare = 0.55;
// When a pick slips off a wound string, its bevelled edge (~0.55 mm) skims
// across two to four wrap ridges (0.15-0.35 mm pitch) during the release,
// adding a zero-mean wrap-ridge ripple to the release slope that restores the
// 2.5 to 5 kHz plectrum edge on wound strings (BasstraPerformer.cpp). Plain
// strings get a subtle high-frequency plectrum edge snap across the same
// slip window so single-coil strumming, dead notes and palm-muted attacks keep
// crisp celluloid attack bite without altering DC or fundamental energy.
// The ripple is taken zero-mean under its swell (startRelease) and the
// edge's click, one cycle under a half sine over the release's first 0.65,
// is zero-mean by its shape. Until 0.8.0's iteration 7 the click was taken
// less 2/3 as well, the mean of its first half only: a net push of -0.42 of
// its depth against the stroke that quickened the release's corner, and
// with it (0.14 deep over the first half, the ripple 0.22) the clean
// Precision DI's picked outro stood 1.6 dB under the recording's at 2.5 to
// 6 kHz. Zero-mean at that depth it stood 3.2 under (with the press that
// no longer drops the lifting fingertip's springs, BassString::
// setFingerEnd). A deeper, longer click and a shallower ripple bring the
// phrase's six bands within 2.0 dB of the recording's both as the P-bass
// benchmark reads them (2.5 to 6 kHz 1.6 under, 6 to 16 kHz 2.0 over; 2.8
// and 1.9 at the old depths) and over its first 12 s (2.0 under, 1.0 over),
// and its third octaves from 630 Hz to 8 kHz within 3.3 dB. 0.9.0 eased
// it from 0.26 to 0.23: the outro's six bands stand within 2.0 dB of the
// recording's as the benchmark reads them (2.5 to 6 kHz 1.52 under, 6 to 16
// kHz 1.52 over; phrase_spectrum 1.92 at most). Voiced, an estimate.
// Calibrated for electric bass wound strings so plectrum edge click and wrap
// scrape keep crisp definition without excess >1.2 kHz / >3.5 kHz hash.
constexpr double pickBevelMetres = 0.00055;
constexpr double pickWrapDepth = 0.15;
constexpr double pickPlainScrapeDepth = 0.12;
constexpr double pickEdgeClickDepth = 0.25;
constexpr double pickEdgeClickSpan = 0.65;
constexpr double pickScrapeRefSeconds = 0.00075;
// A plucking fingertip on a round wound string. The pad leaves the string
// rolling off it (BasstraPerformer's fingerTipSeconds) and its skin drags
// along the string as it goes, the finger crossing the strings at a slant:
// over about 1.3 mm, an estimate (README, Known gaps), it crosses 2.5 wraps
// of the E's outer wrap to 7.6 of the G's (0.53 to 0.17 mm), a ripple at
// 2 to 3 kHz on the E and 6 to 9 kHz on the G over the pad's 0.85 to 1.2 ms.
// Its depth against the stroke's force is voiced: at 0.012 at an ordinary
// stroke, scaled by BasstraPerformer, the finger's 2.5 to 6 kHz in its first
// 15 ms rises up to 3 dB (the A's 5th fret at velocity 90: -40.7 to -37.9 dB
// of the whole) and stays 4.7 dB under a picked note's there; at 0.04 it
// stood over the pick's (the iteration-4 measure, 2026-12-03). Commit 2
// scales this depth to 0.006 to keep subtle finger wrap grain while
// avoiding excess >2 kHz fizz.
// The skin's own stick and slip (BassString::pluck's skinNewtons): white
// noise through one pole at skinCornerHz, the fingertip's pulp smoothing
// the slips. Fitted with BasstraPerformer's skinDragShare to the recorded
// Precision's attack between its partials, an estimate: a corner at 6 kHz
// left 1.3 to 4.5 kHz 8 to 14 dB over the recordings' where 0.8 to 1.3 kHz
// stood at theirs, and at 1 kHz every band from 0.8 to 4.5 kHz falls
// between the two sessions'.
constexpr double skinCornerHz = 1000.0;
// Stick and slip push the string no way on average, so the noise's own slow
// drift under skinFloorHz is taken off.
constexpr double skinFloorHz = 100.0;
// Plectrum-on-string contact scrape noise band (calibrated against
// IDMT-SMT-Bass PS/PK between-partial attack energy in 1.5-4 kHz).
constexpr double pickNoiseCornerHz = 1950.0;
constexpr double pickNoiseFloorHz = 1200.0;
// Warm low-mid pad touch band when a fingertip settles onto a ringing string to mute it.
constexpr double muteNoiseCornerHz = 750.0;
constexpr double muteNoiseFloorHz = 90.0;
constexpr double fleshSlipMetres = 0.0013;
constexpr double fleshGrainDepth = 0.006;
// The fingertip that lets a fretted string up (setFingerEnd, leave) is not
// only flesh to rub against: its pulp, pressed onto the string, holds the
// end where the finger is, a spring of stiffness that falls with the load
// the finger takes off it. Pulp under the few newtons a bassist frets with
// is several N/mm stiff, its force rising about exponentially with its
// indentation so that its stiffness follows its load; 8 N/mm at the key
// up, unloading in a straight line to nothing at the lift's end, is voiced
// within that (an estimate, README Known gaps): 6 and 10 N/mm move the
// loudest and quietest of the A, D and G's releases by under 1 dB.
constexpr double liftPulpStiffness = 8000.0;
// The end goes from the fret's hold to the lifting fingertip's over
// fretLeaveSeconds, as the pad rolls its load off the fret. Over 1.8 ms
// (liftRampSamples, still the press's and the open string's join) the
// string's own 1 to 8 kHz at the end broke free at once: the G's 5th fret at
// velocity 80 held 0.6 s (Release noise 0.5) stood 30.0 to 30.4 dB under its
// note in the loudest 4 ms after the key up, 2 ms in, at the edge of the 30
// to 40 the Fable 5.2 review asked. Over 3 ms it stands 33.0 to 33.3 under
// at 44.1 to 192 kHz; the releases whose loudest 4 ms is the brush's, 10 to
// 14 ms in, are unmoved. Voiced, an estimate (README, Known gaps).
constexpr double fretLeaveSeconds = 0.003;
// The fingertip rests on the string a few millimetres behind the fret it
// leaves. An end pushed past the crown bends that length over it against
// the tension, T / l (190 N over 5 mm, 38 kN/m on the G): the crown takes
// the end within about 30 microseconds rather than in one sample, so the
// end's velocity never steps. 3 to 8 mm read alike.
constexpr double crownToFingertip = 0.005;

double clamp(double value, double low, double high) noexcept
{
    if (!(value >= low))
        return low;
    return value > high ? high : value;
}

double sanitizeClamped(double value, double low, double high, double fallback) noexcept
{
    return math::IsFinite(value) ? math::Clamp(value, low, high) : fallback;
}

// A rise in tension shortens the bridge-to-fret delay. Both the
// pitch calculation and the last usable contact need these bounds.
constexpr double maxStretchShare = 0.06;
constexpr double maxSnapShare = 0.04;

double sanitizeSampleRate(double rate) noexcept
{
    if (!math::IsFinite(rate) || rate <= 0.0)
        return 44100.0;
    return math::Clamp(rate, 8000.0, 384000.0);
}

} // namespace

// The pickup hears each partial as a pair beating a fraction of a hertz
// apart, as Pate, Le Carrou and Fabre found on a solid body ("Predicting the
// decay time of solid body electric guitar tones", JASA 135(5), 2014): the
// string's two planes of swing reflect at slightly different frequencies, the
// pickup hears mostly the one toward its poles, and an ordinary stroke drives
// both. On IDMT-SMT-Bass (PS/FS, three basses, EQ 1, frets 0, 3, 5, 7, 10 and
// 12), fitting two decaying sinusoids to partials 1 to 4 over 2 s (114 fits
// improving single-exponential decay by more than 0.3 dB) yields a median beat
// frequency of 0.54 Hz (1.87 s period), delta-f/f = 1.74e-3, and an implied
// shortfall of 1.02 mm (0.50 to 1.66 mm IQR), replacing the Stratocaster's
// 0.66 mm. The heard plane is the longer one, the saddle and the fret giving
// more toward the poles than along the top (Smith, "Physical Audio Signal
// Processing", on yielding terminations).
const double BassString::inPlaneShortening = 0.00102;

// Not all of a string's loss goes at its ends. A round trip loses the
// terminations' share whatever its length, but the wire's own friction and
// the air's act for as long as the trip takes, which a fret or a bend
// shortens. The Strat recorded direct (IDMT-SMT-Guitar, neck pickup) shows
// both: across frets 0 to 12, each partial's decay grows with the fretted
// pitch r = 2^(fret/12) as d = D (a + (1 - a) r), with D free for each
// string and third-octave band (93 bands, 1529 partials 250 Hz to 9 kHz,
// least absolute log error). The wound strings put a = 0.64 per second
// (0.46 to 0.72, 90 % over bands resampled), their wraps rubbing on the
// core along the whole length; the plain strings 0.36 (0.30 to 0.46). Every
// octave from 250 Hz to 11 kHz alone gives 0.35 to 0.62. The same law on
// IDMT-SMT-Bass's bass 3 (the strings' table above) gives 0.68, 0.75, 0.85
// and 0.70 on the E, A, D and G, its other two basses anything from 0 to
// 0.65 string by string; the guitar's wound strings' share stands as a
// sibling's until the basses agree (README, Known gaps). The open strings
// keep their table; a fretted note loses that share of each trip in
// proportion to the trip's time.
const double BassString::woundPerSecondShare = 0.64;
const double BassString::plainPerSecondShare = 0.36;

// A fretted string loses more than that law gives, from the first fret on:
// the finger behind the fret takes what crosses it, which the nut's slot,
// with only the free length to the tuner beyond it, gives back. Read on the
// same recording against this model (band decays over 0.1 to 0.8 s of each
// note, 250 Hz to 4 kHz in octaves, the model rendered note for note with
// the same pickup), the open strings decay with the recording's (median
// residual -0.9 to +1.9 dB/s by band) and every fretted group too slowly
// (frets 1-3, 4-6, 7-9, 10-12: -0.7 to -4.1 dB/s); taken against each
// string's own open note, the recording's fretted notes lose 1.11, 1.17,
// 1.17 and 1.30 times what the model's do over 500 Hz to 4 kHz (medians over
// strings and octaves by fret group, string by string 0.85 to 1.7). The
// Strat read through its middle coil (dataset2, the fret runs) agrees in
// direction on four of six strings. A Precision loses less there. The
// Zenodo 21701071 dataset's two sessions lose their 800 Hz to 2.5 kHz band
// 0.36 and 0.25 octaves faster in T60 at the 12th fret than at the open
// string and the 5th (medians over the four strings); with the per-second
// share above, the law puts the guitar's 1.17 near 0.5 and 1.04 near 0.4,
// and this model at 1.04 reads 0.25 (the P-bass benchmark,
// bench_pbass_dry.py, 2026-12-03, frets 0, 5 and 12 on every string). Each
// fretted trip's loss takes 1.04; the open strings keep theirs.
const double BassString::fretFingerLoss = 1.04;

// The instrument is not rigid under the fret. Fleischer drove a Precision
// copy's neck at each fret square to the fingerboard and read its conductance
// from 25 to 275 Hz (the Action Bass, 86 cm scale, 20 frets, the neck screwed
// on: "Dead Spots of Electric Basses I", Beitraege zur Vibro- und
// Psychoakustik 2/99, Fig. 43, the nut and frets 1 to 12; Part II, 1/00,
// Fig. 30, to fret 19, along the fingerboard's centre line between the A and
// D strings), then at the nut and at the bridge under each string (Part II,
// Fig. 27), and drew the shapes the instrument moves in, held by a player
// (Part II, Fig. 16). They are resonances of the whole instrument, body and
// neck, and their height follows the fret:
//  - The first bending at 39 Hz (Q about 5): most at frets 6 to 9, a node at
//    the nut (Fig. 16; Fig. 27's nut curves have no peak there, only the
//    skirt of the instrument swinging on the player below 35 Hz, which is
//    what Fig. 43 reads as 2 ms/kg at the nut).
//  - The second bending, which the neck's twist splits in two: a sharp one
//    at 114 Hz (Q about 18) and a broad one at 141 Hz (Q about 12), each
//    strongest from the nut to the 5th fret, with a node near the 10th and
//    11th fret and the other sign from there to the body, 2.5 to 4 ms/kg as
//    printed. At the nut Fig. 27 reads the first 15.5, 19, 7.5 and 3.5 ms/kg
//    under the E, A, D and G strings and the second 2, 4.5, 8 and 16 ("for
//    the E1 and A1 strings the conductance maximum occurs at about 115 Hz,
//    for the D2 string at 115 Hz as well as 140 Hz and for the G2 string at
//    about 140 Hz"): one twists the E's side down with the bend, the other
//    the G's.
//  - A broad floor under them, centred at 100 Hz at Q 0.5.
// Each row below is a mode's peak conductance at the nut and frets 1 to 19
// as the reports print it (Fig. 43 to the 12th fret, Fig. 30 above it); the
// 20th fret takes the 19th's.
//
// Every value those reports print is 3.16 times too large. Fleischer found
// in 2004 that the mass compensation unit he had measured with attenuated
// the force signal by 10 dB, and says so of both bass reports by name
// ("Korpusschwingungen einer Elektrogitarre", Beitraege 1/06, p. 16: all
// admittances measured before 18.03.2004 are a factor 3.16 too large). The
// frequencies and shapes stand; the neck takes the printed readings divided
// by reportedTooLarge. Until 3.5.0 Basstra took them as printed: 0.7.0's
// neck made dead spots 3.16 times as deep as the copy's own, and 0.8.0, which
// judged them too deep by ear and by the P-bass benchmark, replaced the copy
// by a stiffer "custom-shop" neck whose second bending stood at 0.32 of the
// printed height, which is the correction, and moved it to 139 and 172 Hz at
// 0.6 of its Q with a heel held at 0.07, which were estimates. 3.5.0 returns
// to the instrument Fleischer measured, corrected.
//
// The body is in these modes and has no port of its own. At the bridge Fig.
// 27 prints 1.3 ms/kg at the first bending and 0.4 or less above 60 Hz under
// every string ("apart from the first mode the instrument does hardly move
// at the bridge"), 0.4 and 0.1 ms/kg corrected. A saddle yielding by that
// would take 0.5 dB/s of the open E's fundamental, which loses 5 to 8, and
// under 0.1 of any note above the E's 3rd fret, so the saddle stays rigid
// (BassString::arrive); Electry's vibrato block measured out the same way.
// The instrument swinging as a whole on the player (Fig. 27, 25 to 35 Hz)
// lies under every string and depends on the player, and is left out.
//
// The twist is why the strings differ. Under string s at fret f the second
// bending's two move by the bend on the centre line, which follows the
// printed row from its height at the nut and changes sign at the node, plus
// the twist: at the nut what Fig. 27 reads under that string less the four
// strings' mean (in amplitude, the root of the conductance), falling in
// proportion to the distance from the nut to nothing at the neck's joint,
// the 16th fret, where the body holds it. Only the nut's twist is measured;
// its fall along the neck is an estimate (README, Known gaps). At the nut
// the neck then reads what Fig. 27 does under each string, and at the frets
// the strings play it meets Part II's readings (Figs. 69 to 72, corrected):
// the E at the 7th fret 1.3 ms/kg at 61.5 Hz, the A at the 5th 0.6 at
// 73.5 Hz and far more at its 147 Hz second partial, the D at the 4th 0.6 at
// 92.5 Hz, the G at the 3rd 2.8 at 116.5 Hz, all four under 0.16 at the 12th
// (BassStringTests). At the nut the G's side takes the 141 Hz mode 2.4
// times as hard as the centre line and the E's side three tenths as hard,
// so the G's 6th and 7th frets, 139 and 147 Hz, are the dead spot bass
// players know on such a neck; the 114 Hz mode is the E's and A's, whose
// second partials meet it (the open A's, 110 Hz).
//
// Two recorded Precisions agree with it in kind (Zenodo 21701071, sessions
// Eksternal I and II, 18 takes of every note on frets 0 to 12, each partial's
// decay fitted from 0.15 s after the stroke to the mute, medians): the G
// string's fundamental loses 14 to 26 dB/s at its 3rd and 4th frets in both
// (117 and 123 Hz) against 3 to 4 from the 7th fret up, the D's 37 at its
// 6th in one (104 Hz), and the A's second partial 15 to 24 at its 1st to 4th
// frets (117 to 139 Hz), while the E and A fundamentals show nothing there.
// The end conductance the deepest of those ask of the neck, rate / (17.37 Z
// f0), is 9 to 12 ms/kg on the G and D strings' side: the corrected second
// bending with its twist, 6.4 ms/kg under the G at the 4th fret, on necks
// whose pair stands lower than the copy's, between 104 and 135 Hz. Their E
// strings' fundamentals lose 1.5 to 4 and 4.6 to 8 dB/s at frets 1 to 11;
// Basstra's lost 8.2 to 11.6 on the neck as printed and lose 6.5 to 9.6 on
// the corrected one (velocity 80, the same fit).
//
// The third bending is left out. Fleischer drew its shape at 295 to 300 Hz
// (Fig. 16: an antinode at the nut, a node between the 2nd and 3rd frets,
// most at the 7th, a node past the 13th), but his conductance curves stop at
// 275 Hz, and what is known of its height disagrees. A beam's bending modes
// share their modal mass, so from the second bending's two it would stand
// near 2.5 ms/kg at Q 12, and session I's partials at 275 to 294 Hz lose
// what 2 to 4 ms/kg takes at the nut and at frets 5 to 10; yet Fig. 27's nut
// curves, which rise by no more than 0.5 ms/kg as printed toward 275 Hz,
// bound it under 0.7 there at that Q. At 3.0 ms/kg it took the octave of
// every note whose fundamental the 141 Hz mode takes, and the G's 7th fret
// fell 20 dB in its first 2 s against 16 without it, where the Action Bass
// keeps that note 11.5 s to -30 dB against 14.5 for its liveliest (Part II,
// Fig. 45). README, Known gaps.
//
// Above them stands a resonance the same sessions put near 433 Hz. Their
// fretted notes lose their 320 to 640 Hz partials 2.0 and 1.9 times as fast
// at frets 10 to 12 as at the open string (medians over strings), a loss per
// reflection at the fret, as a note an octave up meets its fret twice as
// often (the strings alone gave 1.05), and their 12th fret's 3rd partials
// decay in 2.2 to 5.5 s; yet the G's 12th fret keeps its 2nd partial,
// 392 Hz, 7.9 and 13.8 s, so it stands above that: at 367 Hz and Q 3 that
// partial decayed in 3.3 s (9.7 without the mode). Fleischer saw a fourth
// shape at 412 to 500 Hz on his other basses (Part I); 0.8.0 placed this
// one at 433 Hz as its stiffer neck's third bending. Its Q is the broader
// second bending's (12), and its height is fitted, not read: at 4.5 ms/kg
// the 12th fret's 3rd partials decay in 4.0 to 6.0 s (median 4.6; the D's
// 5.1, from 13.0 without the mode), the G's 12th-fret 2nd partial in 8.2 s
// and its 10th's in 9.6 (the P-bass benchmark, 2026-12-03, velocity 80,
// every fret). The open strings' own table already holds what the nut takes
// in that band (BassString's construction; their 320 to 640 Hz partials lose
// 8.8 dB/s against the sessions' 5.9 and 7.0), so it is not added at the
// nut, and from the 12th fret to the 16th it falls to 0.07 (upperHeelShare,
// fitted with it). Its shape along the neck is not known and stands with
// one sign.
//
// The strings share all of it (BassNeck): each pushes on the modes at its
// own fret, or the nut if open, and what one moves them by reaches the
// others at theirs, with the sign the shapes give. Only the swing toward the
// poles, the direction the neck was measured in, sees it.
const std::array<BassNeck::Resonance, BassNeck::modeCount> BassNeck::resonances {{
    {39.0, 5.0},
    {114.0, 18.0},
    {141.0, 12.0},
    {100.0, 0.5},
    {433.0, 12.0},
}};

namespace
{
constexpr int measuredFrets = 20; // the nut and frets 1 to 19
// Fleischer 2006, as above: the bass reports' admittances over the true ones.
constexpr double reportedTooLarge = 3.16;
// s/kg as printed, on the centre line by fret: the first bending, the second
// bending's two and the floor, read off Fleischer's curves as above. 0.5.0
// replaced these with values no figure gives: it moved the floor to 72 Hz at
// Q 1.3 and peaked it at the 7th fret, cut the first bending at frets 6 to 9
// to a third, and halved the second bending's pair from the 13th fret up;
// 0.7.0 restored the reading. The first bending's nut read 0.002 until 3.5.0
// (the node, above).
constexpr double printedConductance[4][measuredFrets] = {
    {0.0, 0.002, 0.005, 0.008, 0.011, 0.014, 0.016, 0.017, 0.017, 0.016,
     0.013, 0.011, 0.0085, 0.008, 0.007, 0.0065, 0.006, 0.005, 0.0045, 0.004},
    {0.0060, 0.0060, 0.0060, 0.0081, 0.006, 0.004, 0.002, 0.001, 0.0, 0.0,
     0.0, 0.0, 0.0, 0.0025, 0.0035, 0.0038, 0.0033, 0.003, 0.003, 0.0032},
    {0.0065, 0.0070, 0.0078, 0.0113, 0.0124, 0.0118, 0.007, 0.004, 0.0043, 0.001,
     0.0, 0.0, 0.0, 0.001, 0.0018, 0.0029, 0.003, 0.0028, 0.0027, 0.0025},
    {0.0002, 0.0015, 0.0015, 0.0015, 0.002, 0.002, 0.0035, 0.0035, 0.0035, 0.0015,
     0.0003, 0.0003, 0.0003, 0.0003, 0.0003, 0.0003, 0.0003, 0.0003, 0.0003, 0.0003},
};
// s/kg as printed, the second bending's two at the nut under the E, A, D and
// G strings (Part II, Fig. 27, each curve's peak).
constexpr double printedAtNut[2][BassNeck::stringSlots] = {
    {0.0155, 0.0190, 0.0075, 0.0035},
    {0.0020, 0.0045, 0.0080, 0.0160},
};
// The fret past which each of the two moves against the nut (Fig. 16: the
// nodes of the 115 and 142 Hz shapes, inside the frets the rows read 0 at).
constexpr double secondBendingNode[2] = {10.0, 11.0};
// Where the body takes hold of the neck and its twist ends.
constexpr double jointFret = 16.0;
constexpr double upperSiemens = 0.0045; // s/kg, frets 1 to 12
constexpr double upperHeelShare = 0.07;

double readRow(const double* row, double fret) noexcept
{
    if (!(fret > 0.0))
        return row[0];
    if (fret >= measuredFrets - 1)
        return row[measuredFrets - 1];
    const int below = static_cast<int>(fret);
    const double t = fret - below;
    return row[below] + t * (row[below + 1] - row[below]);
}

// How far along the string a fret lies, as a share of the scale.
double fromNut(double fret) noexcept
{
    return fret > 0.0 ? 1.0 - math::Pow(2.0, -fret / 12.0) : 0.0;
}
} // namespace

double BassNeck::shape(int mode, int string, double fret) noexcept
{
    mode = mode < 0 ? 0 : (mode >= modeCount ? modeCount - 1 : mode);
    string = string < 0 ? 0 : (string >= stringSlots ? stringSlots - 1 : string);
    switch (mode)
    {
    case 0:
    case 3:
        return math::Sqrt(readRow(printedConductance[mode], fret) / reportedTooLarge);
    case 1:
    case 2:
    {
        const double* atNut = printedAtNut[mode - 1];
        double centre = 0.0;
        for (int s = 0; s < stringSlots; ++s)
            centre += math::Sqrt(atNut[s]) / stringSlots;
        const double* row = printedConductance[mode];
        const double bend = centre * math::Sqrt(readRow(row, fret) / row[0]);
        const double twist = (math::Sqrt(atNut[string]) - centre)
            * math::Max(0.0, 1.0 - fromNut(fret) / fromNut(jointFret));
        return ((fret > secondBendingNode[mode - 1] ? -bend : bend) + twist) / math::Sqrt(reportedTooLarge);
    }
    default:
    {
        if (!(fret > 0.0))
            return 0.0;
        // From the nut to the 1st fret, a glide passes between them; from
        // the 12th to the 16th it falls straight to its share at the heel.
        const double share = fret < 1.0 ? fret
            : (fret <= 12.0 ? 1.0
                            : (fret >= 16.0 ? upperHeelShare
                                            : 1.0 + (upperHeelShare - 1.0) * (fret - 12.0) / 4.0));
        return math::Sqrt(upperSiemens * share);
    }
    }
}

double BassNeck::conductance(int mode, int string, double fret) noexcept
{
    const double at = shape(mode, string, fret);
    return at * at;
}

const BassString::Construction& BassString::construction(int stringIndex) noexcept
{
    return strings[stringIndex < 0 ? 0
                                   : (stringIndex >= stringCount ? stringCount - 1
                                                                 : stringIndex)];
}

double BassString::allpassPhaseDelay(double omega, double a) noexcept
{
    double s = 0.0, c = 0.0;
    math::SinCos(omega, s, c);
    return allpassPhaseDelay(omega, s, c, a);
}

double BassString::allpassPhaseDelay(double omega, double s, double c, double a) noexcept
{
    return filters::WaveguideAllpassDelay(omega, s, c, a);
}

double BassString::lossPhaseDelay(double omega, double zero, double pole) noexcept
{
    double s = 0.0, c = 0.0;
    math::SinCos(omega, s, c);
    return lossPhaseDelay(omega, s, c, zero, pole);
}

double BassString::lossPhaseDelay(double omega, double s, double c,
                                  double zero, double pole) noexcept
{
    return filters::WaveguideLossDelay(omega, s, c, zero, pole);
}

math::Complex BassString::wrapResponse(double omega) const noexcept
{
    double s = 0.0, c = 0.0;
    math::SinCos(omega, s, c);
    return wrapResponse(s, c);
}

math::Complex BassString::wrapResponse(double s, double c) const noexcept
{
    return filters::WaveguideWrapResponse(s, c, loss.wrapPole);
}

BassString::Tap BassString::tapAt(double position) noexcept
{
    return Tap::Lagrange3(position);
}

BassString::LoopTap BassString::pickupTapAt(double position, double halfApertureSamples,
                                            double maxPosition) noexcept
{
    // Symmetric three-point pole-piece aperture over base..base+7. With base = base0 - 3,
    // any delta in [0, 1.99] keeps all three 4-tap Lagrange3 stencils within base..base+7.
    const double pos = clamp(position, 1.0, maxPosition);
    const int base0 = math::FloorToInt(pos);
    LoopTap out;
    out.base = base0 - 3;
    for (int i = 0; i < 8; ++i)
        out.weight[i] = 0.0f;

    const double roomLow = pos - 1.0;
    const double roomHigh = maxPosition - pos;
    const double maxDelta = roomLow < roomHigh ? roomLow : roomHigh;
    const double delta = math::Min(halfApertureSamples, maxDelta);
    if (delta > 1.99)
    {
        out.wide = true;
        out.center = Tap::Lagrange3(pos);
        out.near = Tap::Lagrange3(pos - delta);
        out.far = Tap::Lagrange3(pos + delta);
        return out;
    }

    if (delta <= 0.25)
    {
        const Tap c = Tap::Lagrange3(pos);
        const int shift = c.base - out.base;
        for (int i = 0; i < 4; ++i)
            out.weight[shift + i] = c.weight[i];
        return out;
    }

    const Tap center = Tap::Lagrange3(pos);
    const Tap minus = Tap::Lagrange3(pos - delta);
    const Tap plus = Tap::Lagrange3(pos + delta);
    double acc[8] {};
    const int cShift = center.base - out.base;
    const int mShift = minus.base - out.base;
    const int pShift = plus.base - out.base;
    for (int i = 0; i < 4; ++i)
    {
        acc[cShift + i] += 0.50 * static_cast<double>(center.weight[i]);
        acc[mShift + i] += 0.25 * static_cast<double>(minus.weight[i]);
        acc[pShift + i] += 0.25 * static_cast<double>(plus.weight[i]);
    }
    for (int i = 0; i < 8; ++i)
        out.weight[i] = static_cast<float>(acc[i]);
    return out;
}

void BassString::prepare(double rate, int stringIndex, int updateSamples) noexcept
{
    sampleRate = sanitizeSampleRate(rate);
    sustainStep = intonated ? 1.0 / (0.18 * sampleRate) : 0.0;
    rampSamples = updateSamples < 1 ? 1 : updateSamples;
    spec = &construction(stringIndex);
    // At the longest supported extension (an octave down) the rail
    // would need a half period in front of the bridge and one behind.
    collectGroups = 3.0 * sampleRate > (railSize - 2 * leftOffset - controlPeriod) * spec->openHz;
    // The E packs the most partials below the pickup resonance, and
    // has the stiffest core. Keep the shorter dispersion line on the
    // other strings to leave room for their contacts on the live rail.
    neckSlot = math::Clamp(stringIndex, 0, stringCount - 1);
    sectionCount = neckSlot == 0 ? dispersionSections : 4;
    const double openFactor = 2.0 * scaleMetres * spec->openHz;
    const double openTension = spec->kilogramsPerMetre * openFactor * openFactor;
    stretchStiffness = 2.0 * scaleMetres * math::Sqrt(steelModulus * openTension * spec->stiffness / pi);

    designedLossShare = -1.0;

    ownNeck.prepare(sampleRate);

    // 5 Hz, over two octaves under the lowest note, the E slackened to B0
    // (30.9 Hz, BasstraPerformer's keys under the E).
    blockCoefficient = math::Exp(-2.0 * pi * 5.0 / sampleRate);
    // The saddle's 0 Hz bleed (arrive): its low-pass corner, and the bleed per
    // sample of the period that damps the loop critically.
    constexpr double dcHz = 3.5;
    dcPole = static_cast<float>(1.0 - math::Exp(-2.0 * pi * dcHz / sampleRate));
    dcBleed = static_cast<float>(0.25 * 2.0 * pi * dcHz / sampleRate);
    rubOsc.Prepare(sampleRate);
    liftRampSamples = math::Max(1, static_cast<int>(math::Lround(0.0018 * sampleRate)));
    fretLeaveRampSamples = math::Max(1, static_cast<int>(math::Lround(fretLeaveSeconds * sampleRate)));
    damperRampSamples = math::Max(1, static_cast<int>(math::Lround(0.0018 * sampleRate)));
    chatterLeak = 1.0 - 2.0 * pi * 5.0 / sampleRate;
    chatterInvRate = 1.0 / sampleRate;
    // The skin's noise is drawn and shaped on the roughness's clock
    // (roughClockRate), and the shaped noise read between its draws at the
    // string's rate, so that one stroke drags the same noise at every host
    // rate: shaped at the string's own rate, its power per hertz under the
    // corner moved with that rate, 3 dB from a 48 kHz host to a 192 kHz one.
    // Through the lowpass, white noise of unit variance keeps c / (2 - c) of
    // it; skinUnit restores it to one, and the uniform draw's 1/3.
    fingerSkinPole = static_cast<float>(1.0 - math::Exp(-2.0 * pi * skinCornerHz / roughClockRate));
    fingerSkinFloorPole = static_cast<float>(1.0 - math::Exp(-2.0 * pi * skinFloorHz / roughClockRate));
    fingerSkinUnit = static_cast<float>(math::Sqrt(3.0 * (2.0 - fingerSkinPole) / fingerSkinPole));
    pickSkinPole = static_cast<float>(1.0 - math::Exp(-2.0 * pi * pickNoiseCornerHz / roughClockRate));
    pickSkinFloorPole = static_cast<float>(1.0 - math::Exp(-2.0 * pi * pickNoiseFloorHz / roughClockRate));
    pickSkinUnit = static_cast<float>(math::Sqrt(3.0 * (2.0 - pickSkinPole) / pickSkinPole));
    muteSkinPole = static_cast<float>(1.0 - math::Exp(-2.0 * pi * muteNoiseCornerHz / roughClockRate));
    muteSkinFloorPole = static_cast<float>(1.0 - math::Exp(-2.0 * pi * muteNoiseFloorHz / roughClockRate));
    muteSkinUnit = static_cast<float>(math::Sqrt(3.0 * (2.0 - muteSkinPole) / muteSkinPole));
    skinPole = fingerSkinPole;
    skinSecondPole = 1.0f;
    skinFloorPole = fingerSkinFloorPole;
    skinUnit = fingerSkinUnit;
    skinStep = roughClockRate / sampleRate;

    tuned = false;
    designedStiffness = -1.0;
    reset();
    setTuning(0.0, 1.0);
}

void BassString::settle() noexcept
{
    attackPartial = 0;
    attackMix = attackRatio = attackOffset = 0.0;
    sustainMix = 0.0;
    attackLeft = 0;
    // What a rung-down string still holds sits 200 dB under a pluck, yet left
    // in place it moves the next stroke's float rounding, and the bass's long
    // loops carry that: a change of one part in 10^7 in a stroke reads about
    // 100 dB under its note within 0.3 s, ten times the guitar's. So does
    // the stretch's measuring grid: a string woken by the neck counts it from
    // its first sample, as a fresh one does.
    stretch = stretchStep = 0.0;
    historySquares = 0.0;
    stretchCountdown = recountCountdown = historyLength = 0;
    historyInvLength = 0.0f;
    groupedHistory = false;
    if (collectGroups)
    {
        groupHead = groupSamples = 0;
        pendingGroup = {};
        bridgeGroups.fill({});
    }
    fretFilter4.Reset();
    fretFilter8.Reset();
    for (Plane* plane : {&poles, &top})
    {
        plane->dcMean = 0.0f;
        plane->historySum = 0.0;
        plane->right.fill(0.0f);
        plane->left.fill(0.0f);
    }
    ownNeck.reset();
    arrivingAtNeck = 0.0f;
    injected.fill(0.0f);
    fretObstacle.Reset();
    obstaclePluckDisp = 0.0;
    slapImpactEnv = 0.0;
    slapImpactDecay = 0.0;
    slapFretStiffnessBoost = 0.0;
    slapFretClearanceScale = 1.0;
    slapThumpRemaining = slapThumpLength = 0;
    slapThumpAmplitude = 0.0;
    impactWindow = 0;
    returningPop = false;
    clack.remaining = previousClack.remaining = 0;
    pitchSnapOffset = pitchSnapDecay = 0.0;
    skinEnvelope = skinLow = skinLow2 = skinFloor = skinDraw = skinDrawNext = 0.0f;
    skinHold = 0;
    skinClock = 0.0;
}

void BassString::reset() noexcept
{
    settle();
    fretTap = {};
    write = 0;
    force = forceStart = forceEnd = 0.0;
    releaseLength = releasePosition = 0;
    releaseLead = 0.0;
    stickRemaining = 0;
    stickRelease = 0.0;
    activeContactStiffness = contactStiffness;
    activeWrapScrape = 1.0;
    activeFleshShape = 0.0;
    pickWidthMetres = 0.0;
    usePickAperture = false;
    pickSpreadCount = 0;
    coilPickOverlap.fill(0.0f);
    readingFormer = false;
    formerPickOverlap.fill(0.0f);
    formerPoles.fill(0.0f);
    formerTop.fill(0.0f);
    forceHeld = blockedForce = 0.0;
    topBlockedForce = pendingTopForce = 0.0;
    topDrive = 1.0f;
    lifted = false;
    openJoinPending = false;
    openJoinWaitRemaining = 0;
    openJoinFadeRemaining = 0;
    openJoinDrainRemaining = 0;
    fingerEnd = 0.0f;
    fingerReflection.Snap(-1.0f);
    for (Damper& d : dampers)
        d.SetTarget(d.targetAbsorption, 0);
    fingerActive = false;
    rubRamp.Snap(0.0f);
    rubNewtons = 0.0f;
    rubOsc.Reset(rubNoiseSeed);
    pressPosition = pressLength = 0;
    chattering = false;
    chatterDisp = chatterLift = chatterLiftStep = chatterVelocity = chatterCrownHold = 0.0;
    chatterRemaining = 0;
    chatterPulpStart = 1.0;
    pressLine = 0.0;
    // Re-place rails and filter design freshly after clearing motion so reset()
    // at any stringAge matches a fresh instance bit-for-bit.
    if (tuned)
    {
        const double safeTension = (tunedTension > 0.0 && math::IsFinite(tunedTension)) ? tunedTension : 1.0;
        tuned = false;
        designedLossShare = -1.0;
        designedStiffness = -1.0;
        setTuning(fret, safeTension);
    }
}

bool BassString::acceptsSeconds(double seconds, double rate) noexcept
{
    return math::IsFinite(seconds) && seconds >= 0.0 && rate > 0.0 && math::IsFinite(rate)
        && math::Ceil(seconds * rate) < static_cast<double>(INT_MAX);
}

void BassString::setFingerEnd(double kilogramsPerSecond, double chatterMetres,
                              double chatterSeconds) noexcept
{
    if (spec == nullptr || !(samplesPerMetre > 0.0) || !(characteristicImpedance > 0.0)
        || !math::IsFinite(kilogramsPerSecond) || !math::IsFinite(chatterMetres)
        || !acceptsSeconds(chatterSeconds, sampleRate))
        return;
    const double z = characteristicImpedance;
    const bool wasChattering = chattering;
    const int prevRemaining = chatterRemaining, prevLength = chatterLength;
    const double prevPulpStart = chatterPulpStart;
    const bool wasLifted = lifted;
    lifted = kilogramsPerSecond > 0.0;
    const bool immediate = !tuned || (!isDriven() && historySquares <= 1e-15);
    // A press still bringing a free end back to its fret (fingerReflection
    // ramping to -1, the end's mobility not yet nothing) with no chatter
    // running: the last lift had run out before the key went down.
    const bool pressRamping = !wasChattering && !immediate && !fingerReflection.Settled()
        && fingerReflection.target == -1.0f;
    if (lifted)
    {
        // Without a chatter height (Release noise 0) the flesh alone ends
        // the string, as the IDMT-SMT-Bass release tails were fitted
        // (BasstraPerformer's releaseFingerResistance): holding it with the
        // pulp there too took the G's 5th fret's 50 ms tail from 36.3 to
        // 42.5 dB under its note, further from the recordings' 26.
        chattering = chatterMetres > 0.0 && chatterSeconds > 0.0;
        chatterRemaining = chattering ? math::Max(1, static_cast<int>(math::Ceil(chatterSeconds * sampleRate))) : 0;
        chatterLength = math::Max(1, chatterRemaining);
        if (chattering && wasChattering && !immediate)
        {
            // Lifted again while the end still swings on the springs (a
            // press that cut the last lift short is still ramping back):
            // the end goes on from where it is, let up monotonically, with
            // the pulp's stiffness share continuous (non-increasing) so no
            // spring restarts or gains energy about a displaced end.
            chatterPulpStart = (prevRemaining > 0 && prevLength > 0)
                ? prevPulpStart * static_cast<double>(prevRemaining) / prevLength
                : 0.0;
            chatterLiftStep = math::Max(0.0, chatterMetres - chatterLift) / chatterRemaining;
        }
        else if (chattering && pressRamping)
        {
            // Lifted again inside a press that began after the last lift had
            // run out: the end is not yet the fret's and moves at (1 + r)
            // times what arrives, held by neither spring. It goes on so: the
            // pulp, unloaded at the last lift's end and not reloaded by a
            // press still ramping (as above), stays at nothing, and the lift
            // goes on from the height the last one left (the press keeps it),
            // never lowered, with the end at the finger's rest. Starting a
            // fresh lift there instead, the pulp at its whole stiffness and
            // the lift from the fret, put both springs on an end moving 0.6
            // m/s toward the board: the crown caught it in the first sample
            // and its velocity fell to a sixth within 0.1 ms. The G's 5th fret
            // held 0.4 s, re-pressed 15 ms after its key up as its 15 ms lift
            // ran out and let up 0.3 ms later, stood -24.3 dB re its note in
            // 1 to 8 kHz, 6.2 dB over the same re-lift once the press is
            // done (BasstraPerformerTests' testRepluckInsideLift). Whether
            // the lift has run out at the key-down is the string's phase:
            // with the neck's broad floor at half (0.8.0) the end was still
            // on the crown there and the branch above took it.
            chatterPulpStart = 0.0;
            chatterDisp = chatterVelocity = 0.0;
            chatterLiftStep = math::Max(0.0, chatterMetres - chatterLift) / chatterRemaining;
        }
        else
        {
            chatterPulpStart = 1.0;
            chatterDisp = chatterLift = chatterVelocity = 0.0;
            chatterLiftStep = chattering ? chatterMetres / chatterRemaining : 0.0;
        }
    }
    else
    {
        // A press that cuts the lift short (BasstraEngine::setFret) brings
        // the end back to the fret over liftRampSamples. The pulp and the
        // crown hold it meanwhile as they did (leave()), their hold fading
        // with the end's mobility, (1 + r) / 2Z, to nothing as r returns to
        // -1; the lift stops where it is. Dropping them at the key-down, as
        // until 0.8.0's iteration 7, stepped what leaves the end by F / (Z +
        // R), up to 1.4 m/s on the G's 5th fret re-plucked 2 ms after its key
        // up: the second note's first 15 ms of 2.5 to 12 kHz stood 8 to 19 dB
        // over a fresh pluck's (the D's 3rd and the G's 5th, 2 to 10 ms
        // gaps, velocities 70 and 100).
        chattering = wasChattering && !immediate;
        chatterLiftStep = 0.0;
        if (!chattering)
        {
            // A press on an end the last lift let up keeps how far it was let
            // up, for a lift inside this press's ramp (above); only that
            // reads it, a fresh lift starting from the fret. A key-down can
            // reach here twice (BasstraEngine::press restates the fret), the
            // second time with the ramp already running.
            chatterPulpStart = 1.0;
            chatterDisp = chatterVelocity = 0.0;
            if (!wasLifted && !pressRamping)
                chatterLift = 0.0;
            chatterRemaining = 0;
        }
    }
    // T = Z c, c = sampleRate / samplesPerMetre.
    chatterCrownStiffness = z * sampleRate / samplesPerMetre / crownToFingertip;
    if (!lifted)
    {
        openJoinPending = false;
        openJoinWaitRemaining = 0;
        openJoinFadeRemaining = 0;
        openJoinDrainRemaining = 0;
    }
    fingerEnd = lifted ? static_cast<float>((kilogramsPerSecond - z) / (kilogramsPerSecond + z)) : 0.0f;
    const float nextTarget = lifted ? -fingerEnd : -1.0f;
    if (!tuned || (!isDriven() && historySquares <= 1e-15))
    {
        fingerReflection.Snap(nextTarget);
    }
    else if (nextTarget != fingerReflection.target)
    {
        fingerReflection.AimNext(nextTarget, lifted ? fretLeaveRampSamples : liftRampSamples);
    }
    placeOnOwnNeck();
}

void BassString::beginOpenJoin(double tensionRatio) noexcept
{
    openJoinPending = true;
    openJoinTensionRatio = tensionRatio;
    const bool hasDamper = dampers[1].targetAbsorption > 0.0f;
    openJoinWaitRemaining = hasDamper ? math::Max(1, static_cast<int>(math::Lround(0.080 * sampleRate))) : 0;
    if (openJoinWaitRemaining == 0)
    {
        fingerReflection.AimNext(0.0f, liftRampSamples);
        openJoinFadeRemaining = liftRampSamples;
        openJoinDrainRemaining = liftRampSamples + static_cast<int>(math::Ceil(split.Total())) + 16;
    }
    else
    {
        openJoinFadeRemaining = 0;
        openJoinDrainRemaining = 0;
    }
}

void BassString::stepOpenJoin() noexcept
{
    if (openJoinWaitRemaining > 0)
    {
        --openJoinWaitRemaining;
        const double threshold = 1e-10 * static_cast<double>(math::Max(1, historyLength));
        if (dampers[1].targetAbsorption == 0.0f || historySquares <= threshold || openJoinWaitRemaining == 0)
        {
            openJoinWaitRemaining = 0;
            fingerReflection.AimNext(0.0f, liftRampSamples);
            openJoinFadeRemaining = liftRampSamples;
            openJoinDrainRemaining = liftRampSamples + static_cast<int>(math::Ceil(split.Total())) + 16;
        }
        return;
    }
    if (openJoinFadeRemaining > 0)
        --openJoinFadeRemaining;
    if (openJoinDrainRemaining > 0 && --openJoinDrainRemaining == 0)
        finishOpenJoin();
}

void BassString::finishOpenJoin() noexcept
{
    const double ratio = openJoinTensionRatio;
    openJoinPending = false;
    openJoinWaitRemaining = 0;
    openJoinFadeRemaining = 0;
    openJoinDrainRemaining = 0;
    lifted = false;
    chattering = false;
    fingerEnd = 0.0f;
    fingerReflection.Snap(-1.0f);
    if (!isDriven())
        settle();
    setTuning(0.0, ratio, false);
}

void BassString::setFretObstacle(double metresFromBridge, double clearanceMetres,
                                 double stiffnessNewtonsPerSquareMetre,
                                 double huntCrossleySecondsPerMetre) noexcept
{
    obstacleMetres = sanitizeClamped(metresFromBridge, 0.0, 2.0, 0.0);
    obstacleClearance = math::IsFinite(clearanceMetres) && clearanceMetres > 0.0 ? clearanceMetres : 0.0;
    // The row's push is each string's own: a lighter string, of smaller
    // wave impedance, meets it in proportion more softly, so that every
    // string's touch relaxes in the same time (crownRowStiffness).
    const double impedanceShare = spec
        ? (spec->kilogramsPerMetre * spec->openHz) / (strings[0].kilogramsPerMetre * strings[0].openHz)
        : 1.0;
    const double rawStiffness = math::IsFinite(stiffnessNewtonsPerSquareMetre) && stiffnessNewtonsPerSquareMetre > 0.0
        ? stiffnessNewtonsPerSquareMetre : crownRowStiffness;
    obstacleStiffness = rawStiffness * impedanceShare;
    obstacleHuntCrossley = math::IsFinite(huntCrossleySecondsPerMetre) && huntCrossleySecondsPerMetre >= 0.0
        ? huntCrossleySecondsPerMetre : crownHuntCrossley;
    if (tuned)
        placeObstacle();
}

void BassString::placeObstacle() noexcept
{
    // The crown stands at its fret, between two of the rails' points
    // (process).
    const double where = positionSamples(obstacleMetres);
    // A hard stroke can move the fret read by more than an entire
    // fret space. Keep the force on the live side of both rails even
    // during the initial pitch snap and the tension rise. The four
    // points of clearance (three for the end read and one neighbour
    // for the contact) span the same time above the 44.1 kHz clock.
    const double half = 0.5 * split.TargetTotal();
    const double right = math::Min(split.Total() - split.Left(), split.TargetTotal() - split.TargetLeft());
    const double strain = fundamental > 0.0 ? maxStretchShare * sampleRate / fundamental : 0.0;
    const double snap = maxSnapShare * math::Max(half, 10.0);
    const double motion = math::Max(stretch, strain) + math::Max(pitchSnapOffset, snap);
    const double limit = math::Min(lastUsablePosition() - 1.0,
        math::Min(half, right) - motion - 4.0 * math::Max(1.0, sampleRate / 44100.0));
    const double at = clamp(where, 1.0, math::Max(1.0, limit));
    obstaclePosition = math::FloorToInt(at);
    obstacleFraction = at - obstaclePosition;
    obstacleRead = where != at && samplesPerMetre > 0.0 ? at / samplesPerMetre : obstacleMetres;
    const double speaking = fretMetres(fret);
    obstacleLineShare = speaking > 0.0 ? clamp(obstacleRead / speaking, 0.0, 1.0) : 0.0;
    obstacleLever = where > at && speaking > obstacleRead
        ? clamp((speaking - obstacleMetres) / (speaking - obstacleRead), 0.0, 1.0) : 1.0;
    if (obstacleClearance > 0.0 && speaking > obstacleMetres && obstacleLever > 0.0)
    {
        // At the crown the swing is the lever times that on the
        // readable rail. Express the contact in rail coordinates.
        obstacleGap = obstacleClearance / obstacleLever;
        const bool needPrepare = !fretObstacle.Enabled()
            || obstaclePreparedRate != sampleRate;
        const bool needUpdate = needPrepare
            || obstaclePreparedGap != obstacleGap
            || obstaclePreparedStiffness != obstacleStiffness
            || obstaclePreparedHuntCrossley != obstacleHuntCrossley
            || obstaclePreparedLever != obstacleLever
            || obstaclePreparedImpedance != characteristicImpedance;
        if (needUpdate)
        {
            const double l = obstacleLever;
            protocodus::dsp::physics::UnilateralFretObstacle::Setup setup {};
            setup.sampleRate = sampleRate;
            setup.characteristicImpedance = characteristicImpedance;
            setup.clearanceMeters = obstacleGap;
            setup.stiffness = obstacleStiffness * l * l * l;
            setup.huntCrossley = obstacleHuntCrossley * l;
            setup.grazeMeters = crownGrazeMetres / l;
            setup.leakHz = 5.0;
            if (needPrepare)
                fretObstacle.Prepare(setup);
            else
                fretObstacle.UpdateParameters(setup);
            obstaclePreparedGap = obstacleGap;
            obstaclePreparedStiffness = obstacleStiffness;
            obstaclePreparedHuntCrossley = obstacleHuntCrossley;
            obstaclePreparedLever = obstacleLever;
            obstaclePreparedImpedance = characteristicImpedance;
            obstaclePreparedRate = sampleRate;
        }
    }
    else
    {
        // Never retain an old collision or a slap boost across a
        // passage above the last fret, even when sliding back down.
        if (fretObstacle.Enabled())
            fretObstacle.Prepare({});
        else
            fretObstacle.Reset();
        obstacleGap = obstaclePluckDisp = pressLine = 0.0;
        obstaclePreparedGap = 0.0;
        slapImpactEnv = 0.0;
        impactWindow = 0;
        returningPop = false;
    }
}

void BassString::setStringAge(double newAge) noexcept
{
    age = math::IsFinite(newAge) ? clamp(newAge, 0.0, 1.0) : 0.0;
}

void BassString::setStringType(StringType type) noexcept
{
    activeStringType = type == StringType::flatwound ? StringType::flatwound : StringType::roundwound;
}

double BassString::lossDecibelsPerTrip(double hz) const noexcept
{
    if (!tuned || !(sampleRate > 0.0) || !math::IsFinite(hz) || hz < 0.0)
        return 0.0;
    const double w = 2.0 * pi * hz / sampleRate;
    const math::Complex z1 = math::ExpI(-w);
    const math::Complex h = static_cast<double>(loss.gain) * (1.0 + static_cast<double>(loss.zero) * z1)
        / (1.0 + static_cast<double>(loss.pole) * z1);
    const double mag = math::Abs(h);
    return mag > 0.0 ? -20.0 * math::Log10(mag) : 0.0;
}

double BassString::wrapDecibelsPerTrip(double hz) const noexcept
{
    if (!tuned || !(sampleRate > 0.0) || !math::IsFinite(hz) || hz < 0.0)
        return 0.0;
    const double mag = math::Abs(wrapResponse(2.0 * pi * hz / sampleRate));
    return mag > 0.0 ? -20.0 * math::Log10(mag) : 0.0;
}

void BassString::designLoss(double share) noexcept
{
    designedLossShare = share;
    designedStringAge = age;
    designedStringType = activeStringType;
    const double effectiveAge = age > 1e-12 ? age : 0.0;
    const bool isFlatwound = activeStringType == StringType::flatwound;
    const int idx = spec ? clamp(neckSlot, 0, stringCount - 1) : 0;
    const double t60Fund = isFlatwound
        ? spec->t60Fundamental * flatwoundFundamentalT60Scale
        : spec->t60Fundamental;
    const double t60Eighth = isFlatwound
        ? (spec->t60EighthHarmonic * flatwoundEighthT60Scale) / (1.0 + wornEighthDampingGain * effectiveAge)
        : (effectiveAge > 0.0
               ? spec->t60EighthHarmonic / (1.0 + wornEighthDampingGain * effectiveAge)
               : spec->t60EighthHarmonic);
    const double t60High = isFlatwound
        ? (spec->t60High * flatwoundHighT60Scale) / (1.0 + wornHighDampingGain * effectiveAge)
        : (effectiveAge > 0.0
               ? spec->t60High / (1.0 + wornHighDampingGain * effectiveAge)
               : spec->t60High);
    const double wrapLoss = isFlatwound
        ? flatwoundWrapLoss[idx] + effectiveAge * spec->wornWrapLoss
        : (effectiveAge > 0.0 ? spec->wrapLoss + effectiveAge * spec->wornWrapLoss : spec->wrapLoss);
    // The bass decay targets above already include the losses of a wound
    // string. Age adds the extra high-frequency loss of worn wraps, and
    // flatwound ribbon wraps add midrange/high inter-wrap damping.
    // Limit the root itself. Clipping the ratio to 0.9999 would put shelf
    // corners below about 430 Hz out of reach at a 192 kHz string rate.
    const filters::WaveguideLossTargets targets {
        spec->openHz, t60Fund, t60Eighth, spec->highHz,
        t60High, wrapHz, wrapLoss
    };
    loss = filters::DesignWaveguideLoss(targets, share, sampleRate,
                                        filters::WaveguideRootLimit::Root);
}

void BassString::designDispersion(double stiffnessNow, double f0) noexcept
{
    designedStiffness = stiffnessNow;
    // The search reaches -0.995: at a 192 kHz string rate the E's and the
    // A's best coefficients lie past the -0.95 it stopped at until 0.7.0,
    // which left their partials 9.4 cents off where 88.2 and 96 kHz hold
    // 8.27, and changed how their swing's peaks meet a fret's crown (2 to 4
    // dB at 2.5 to 6 kHz). Every rate under that finds its optimum inside.
    allpassCoefficient = filters::FitWaveguideDispersion<-995>(
        sampleRate, f0, stiffnessNow, loss, sectionCount);
}

double BassString::positionSamples(double metres) const noexcept
{
    return metres * samplesPerMetre;
}

void BassString::setIntonation(double openMetres, double saddleSetbackMetres) noexcept
{
    intonated = true;
    intonedOpen = (math::IsFinite(openMetres) && openMetres > 0.0)
        ? clamp(openMetres, 0.1, 2.0)
        : scaleMetres;
    saddleSetback = math::IsFinite(saddleSetbackMetres)
        ? clamp(saddleSetbackMetres, -0.2, 0.2)
        : 0.0;
    tunedTension = -1.0;
}

double BassString::fretMetres(double fret) const noexcept
{
    if (fret > 0.0)
        return scaleMetres * math::Pow(2.0, -fret / 12.0) + saddleSetback;
    // Below the nut the open string's own length scales with the key, at its
    // own tension: the keys under the E, notes no four-string bass has.
    return fret < 0.0 ? intonedOpen * math::Pow(2.0, -fret / 12.0) : intonedOpen;
}

void BassString::setTuning(double newFret, double tensionRatio, bool glide) noexcept
{
    if (spec == nullptr)
        return;
    newFret = sanitizeClamped(newFret, -12.0, 36.0, 0.0);
    tensionRatio = sanitizeClamped(tensionRatio, 0.1, 16.0, 1.0);
    // BasstraEngine restates every string's tuning whenever the bridge moves,
    // which a bend on any one string does each control period. Asked again
    // for what it last set, once its ramp has finished and its rails stand
    // where that call left them, a full pass would only recompute the same
    // values, restart a ramp of zero steps and place the same taps: skip it.
    if (tuned && !glide && newFret == fret && tensionRatio == tunedTension
        && split.SettledAt(tunedLeftLength) && !openJoinPending
        && designedStringAge == age && designedStringType == activeStringType)
        return;
    if (openJoinPending)
    {
        if (newFret == 0.0 && !glide)
        {
            openJoinTensionRatio = tensionRatio;
            return;
        }
        openJoinPending = false;
        openJoinWaitRemaining = 0;
        openJoinFadeRemaining = 0;
        openJoinDrainRemaining = 0;
    }
    else if (newFret == 0.0 && !glide && tuned && fret > 0.0 && lifted)
    {
        if (isDriven() || historySquares > 1e-15)
        {
            beginOpenJoin(tensionRatio);
            return;
        }
        // A quiet string has no wave to drain. Give it back to the nut
        // now, just as finishOpenJoin does after a sounding note.
        setFingerEnd(0.0);
    }
    tunedTension = tensionRatio;
    const bool fretMoved = newFret != fret;
    fret = newFret;
    const double speaking = fretMetres(fret);
    const double openNow = spec->openHz * restPitch * math::Sqrt(tensionRatio);
    fundamental = openNow * intonedOpen / speaking;

    // Sustain correction in twentieths of a cent, low to high string,
    // open through fret 20. Measured at the output with each string solo,
    // velocity 77, 48 kHz, 350–800 ms after the stroke. With the attack
    // stretch faded out, subtract the residual error against A4 = 440.
    // Interpolate on slides. The master tune, bends and vibrato scale the
    // entire period, including this correction.
    constexpr int last = 20;
    static constexpr signed char offset[stringCount][last + 1] = {
        { 71,  65,  71,  72,  72,  72,  71,  71,  70,  72,  73,  72,  73,  72,  72,  72,  72,  70,  67,  76,  80},
        { 34,  27,  31,  32,  32,  31,  30,  30,  30,  32,  34,  33,  34,  29,  34,  34,  32,  37,  42,  46,  51},
        { 24,  21,  23,  24,  24,  23,  23,  22,  23,  25,  26,  27,  28,  29,  30,  33,  35,  40,  43,  46,  49},
        { 30,  25,  26,  26,  27,  26,  19,  26,  29,  31,  33,  35,  36,  38,  41,  45,  48,  51,  50,  48,  41}
    };
    const double position = math::Clamp(fret, 0.0, static_cast<double>(last));
    const int first = math::Min(static_cast<int>(position), last - 1);
    const auto& row = offset[neckSlot];
    const double cents = 0.05 * (row[first] + (row[first + 1] - row[first]) * (position - first));
    // Linearizing 1 - 2^(-cents/1200) costs under 0.005 cents at 4 cents.
    constexpr double logTwoOver1200 = 0.0005776226504666211;
    sustainStretch = (sampleRate / fundamental) * (logTwoOver1200 * cents);
    attackOffset = (sampleRate / fundamental) * attackRatio;

    const double waveSpeed = 2.0 * intonedOpen * openNow;
    samplesPerMetre = sampleRate / waveSpeed;
    characteristicImpedance = spec->kilogramsPerMetre * waveSpeed;
    if (characteristicImpedance > 0.0)
        stickDecay = math::Exp(-activeContactStiffness / (sampleRate * 2.0 * characteristicImpedance));
    topShortfall = 2.0 * inPlaneShortening * samplesPerMetre;
    placeOnOwnNeck();

    // A string swinging with energy E is stretched along its speaking length
    // L, on average by E / T of slope squared, so its tension rises by
    // EA E / (2 L T) and its pitch by EA E / (4 L T^2). EA is the steel's
    // that bends it: B = pi^3 E d^4 / (64 T L^2) gives EA = 2 L sqrt(E T B
    // / pi) at the open string's standard tension, 51 kN for the E's core
    // and 34 kN for the G's. The pitch rises; the loop shortens.
    //
    // The fixed bridge (BassBridge) gives none of the stretch back: the
    // tension rises by k = EA / L per metre of it.
    // Friction at the saddle and the nut keeps the stretch on the speaking
    // length, as the time the glide takes is short.
    {
        const double tensionNow = spec->kilogramsPerMetre * waveSpeed * waveSpeed;
        stretchSamplesPerJoule
            = stretchStiffness / speaking / (4.0 * tensionNow * tensionNow) * sampleRate / fundamental;
    }

    // A round trip of a shorter or tighter string takes less time, so it
    // loses less of the share that goes per second (BassString.cpp).
    const double perSecond = spec->wound ? woundPerSecondShare : plainPerSecondShare;
    const double share = (perSecond * spec->openHz / fundamental + 1.0 - perSecond)
        * (fret > 0.0 ? fretFingerLoss : 1.0);
    // A new string age redesigns the wraps' lowpass, whose phase the
    // dispersion's fit and the loop's delay below take out, so the string
    // stays in tune; a sounding string's delay ramps there as a bend's does.
    const bool aged = designedStringAge != age || designedStringType != activeStringType;
    if (designedLossShare < 0.0 || math::Abs(share - designedLossShare) > 1e-3 || aged)
        designLoss(share);

    // Above the nut, speaking length shrinks at fixed tension so B ~ 1/L^2 = 2^(fret / 6).
    // Below the nut (keys 23-27 on the E slackened at 34 in scale), tension drops
    // as 2^(fret / 6), so B = pi^3 E d^4 / (64 T L^2) grows as 2^(-fret / 6).
    const double baseStiffness = activeStringType == StringType::flatwound
        ? spec->stiffness * flatwoundStiffnessScale
        : spec->stiffness;
    const double stiffnessNow = (fret == 0.0 ? baseStiffness : baseStiffness * math::Pow(2.0, math::Abs(fret) / 6.0))
        / tensionRatio;
    constexpr double refit = 0.02;
    if (designedStiffness < 0.0
        || math::Abs(stiffnessNow / designedStiffness - 1.0) > refit || aged)
    {
        const float previous = allpassCoefficient;
        designDispersion(stiffnessNow, fundamental);
        if (tuned)
        {
            if (sectionCount > 4)
                fretFilter8.Refit(previous, allpassCoefficient, refit);
            else
                fretFilter4.Refit(previous, allpassCoefficient, refit);
        }
    }

    const double w0 = 2.0 * pi * fundamental / sampleRate;
    neckDelay = neckPhaseDelay(w0);
    const double filterDelay = fretPhaseDelay(w0) + neckDelay;
    baseLoopDelay = sampleRate / fundamental - filterDelay;
    double total = split.Bound(baseLoopDelay);
    damperDelay = 0.0;
    if (dampers[0].resistance > 0.0)
    {
        const double provisionalUsable = static_cast<double>(static_cast<int>(0.5 * total)) - 3.0;
        placeDampers(provisionalUsable);
        damperDelay = damperPhaseDelay(w0);
        total = split.Bound(baseLoopDelay - damperDelay);
    }
    const int halfWhole = static_cast<int>(0.5 * total);

    // A large pitch jump can shorten the round trip faster than the
    // left rail can walk (one cell per sample). If the right rail would
    // run out of history for its eight taps, move the split as on a
    // refret. The converse jump must also fit on the right rail.
    const bool relocate = split.NeedsRelocation(total, stretch, topShortfall, neckDelay);
    const bool sounding = isDriven() || historySquares > 1e-15;
    if (!tuned || relocate || (fretMoved && !glide) || (!glide && !sounding))
    {
        // Stop the string at the new fret now. Waves beyond a shorter
        // string are trapped behind the finger; a longer string has nothing
        // on its new length yet, and the right-going wave beyond the old fret
        // was already reflected there.
        if (tuned)
        {
            const int oldLeft = split.Left();
            const double oldRead = split.Total() - oldLeft;
            const double newRead = total - halfWhole;
            if (sounding && (halfWhole > oldLeft || newRead > oldRead))
            {
                const int maxTaper = math::Max(1, static_cast<int>(math::Lround(0.002 * sampleRate)));
                const int nLeft = math::Min(oldLeft - 1, maxTaper);
                if (halfWhole > oldLeft && nLeft > 1)
                {
                    for (int k = 0; k < nLeft; ++k)
                    {
                        const float g = static_cast<float>(0.5 * (1.0 + math::Cos(pi * (k + 1) / nLeft)));
                        const int pos = oldLeft - nLeft + 1 + k;
                        const size_t idx = static_cast<size_t>((write + leftOffset + pos) & railMask);
                        poles.left[idx] *= g;
                        top.left[idx] *= g;
                    }
                }
                const int oldReadInt = static_cast<int>(oldRead);
                const int nRight = math::Min(oldReadInt - 1, maxTaper);
                if (newRead > oldRead && nRight > 1)
                {
                    for (int k = 0; k < nRight; ++k)
                    {
                        const float g = static_cast<float>(0.5 * (1.0 + math::Cos(pi * (k + 1) / nRight)));
                        const int pos = oldReadInt - nRight + 1 + k;
                        const size_t idx = static_cast<size_t>((write - pos) & railMask);
                        poles.right[idx] *= g;
                        top.right[idx] *= g;
                    }
                }
            }
            if (halfWhole < oldLeft)
                clearLeft(halfWhole, oldLeft + 3);
            else
                clearLeft(oldLeft, halfWhole + 3);
            if (newRead > oldRead)
                clearRight(static_cast<int>(oldRead),
                           static_cast<int>(newRead) + 5);
        }
        split.Snap(total);
        tuned = true;
        setTaps(tapMetres);
        placeDampers();
        tunedLeftLength = split.Left();
        return;
    }

    split.Aim(total, rampSamples, glide);
    setTaps(tapMetres);
    placeDampers();
    // The skip above needs the rails where this call placed the taps: a
    // left rail still walking to its target has not arrived there yet.
    tunedLeftLength = split.StableLeft();
}

double BassString::lastUsablePosition() const noexcept
{
    return math::Max(1.0, split.LastTap());
}

void BassString::updatePickTaps(bool pushing) noexcept
{
    const double usable = math::Max(1.0, lastUsablePosition());
    const double center = clamp(positionSamples(pickMetres), 1.0, usable);
    pick = Tap::Lagrange3(center);
    // A contact of some width presses the string along a raised cosine whose
    // width at half height is the contact's, so it reaches a width either
    // side of its middle. Until 0.8.0 it was read at three points, its middle
    // and half a width either side (1/4, 1/2, 1/4): that is the same raised
    // cosine sampled at three, which nulls where the wavelength is the width
    // but comes back to unity at half of it, and on the low E an 8 mm pad
    // left a notch at 9 kHz and a lobe at 18 (the P-bass benchmark's Fable 5.2
    // review, 2026-12-03). Sampled at n points inside it, (k + 1) / (n + 1) of
    // the way across, it keeps the continuous window's first n - 1 nulls
    // and comes back only where the wavelength is the points' spacing. n is
    // the least odd number from 5 whose spacing is within two of the
    // string's samples, so that image lies at or past the string's Nyquist,
    // and at most 9, where it lies past 29 kHz on the low E for a 12 mm
    // thumb (44 kHz for an 8 mm fingertip). A contact under half a sample
    // wide at half height is a point, as before.
    const double half = positionSamples(pickWidthMetres);
    const double span = math::Min(half, math::Min(center - 1.0, usable - center));
    usePickAperture = span > 0.5;
    pickSpreadCount = 0;
    if (usePickAperture)
    {
        int n = 5;
        while (n < maxPickSpread && 2.0 * span / (n + 1) > 2.0)
            n += 2;
        double sum = 0.0;
        for (int k = 0; k < n; ++k)
        {
            const double u = (k + 1.0) / (n + 1.0);
            pickSpread[static_cast<size_t>(k)] = Tap::Lagrange3(clamp(center + (2.0 * u - 1.0) * span, 1.0, usable));
            const double w = 0.5 * (1.0 - math::Cos(2.0 * pi * u));
            pickSpreadWeight[static_cast<size_t>(k)] = static_cast<float>(w);
            sum += w;
        }
        for (int k = 0; k < n; ++k)
            pickSpreadWeight[static_cast<size_t>(k)] = static_cast<float>(pickSpreadWeight[static_cast<size_t>(k)] / sum);
        pickSpreadCount = n;
    }
    // A wave injected at j reaches the centre read at i after
    // |i - j| samples. Include both directions: the two correlations
    // need not be equal for a fractional, distributed contact. Three
    // samples only cover a point. Missing the outer part of a pad
    // makes the spring feel its own push as a reflected wave.
    pickTail = 0;
    const int sources = usePickAperture ? pickSpreadCount : 1;
    for (int k = 0; pushing && k < sources; ++k)
    {
        const size_t index = static_cast<size_t>(k);
        const Tap& source = usePickAperture ? pickSpread[index] : pick;
        const double share = usePickAperture ? pickSpreadWeight[index] : 1.0;
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
            {
                const int offset = pick.base + i - source.base - j;
                const int lag = offset < 0 ? -offset : offset;
                if (lag == 0 || lag > contactHistory)
                    continue;
                while (pickTail < lag)
                    pickOverlap[static_cast<size_t>(pickTail++)] = 0.0;
                pickOverlap[static_cast<size_t>(lag - 1)] += share * (pick.weight[i] * source.weight[j]);
            }
    }
    // Each rail gets F/(2Z). At coincident points the pickup reads
    // both outgoing waves. Subtract just one copy so the local velocity
    // is F/(2Z), as on either side. Dropping both copies left a hole
    // in the wavefront and a spurious step in integrated displacement.
    // Average over the actual pad and pole widths.
    const auto pickAtTap = [&](const auto& dst) {
        auto tapCorrelationFrom = [&](const Tap& src) -> double {
            const int shift = dst.base - src.base;
            double sum = 0.0;
            constexpr int dstWidth = static_cast<int>(sizeof(dst.weight) / sizeof(dst.weight[0]));
            for (int i = 0; i < dstWidth; ++i)
            {
                const int j = i + shift;
                if (j >= 0 && j < 4)
                    sum += dst.weight[i] * src.weight[j];
            }
            return sum;
        };
        if (!usePickAperture)
            return tapCorrelationFrom(pick);
        double sum = 0.0;
        for (int k = 0; k < pickSpreadCount; ++k)
        {
            const size_t index = static_cast<size_t>(k);
            sum += pickSpreadWeight[index] * tapCorrelationFrom(pickSpread[index]);
        }
        return sum;
    };
    const auto coilOverlap = [&](const LoopTap& tap) {
        if (tap.wide)
            return static_cast<float>(0.50 * pickAtTap(tap.center)
                + 0.25 * (pickAtTap(tap.near) + pickAtTap(tap.far)));
        const auto& wideTap = static_cast<const filters::WaveguideTap<8>&>(tap);
        return static_cast<float>(pickAtTap(wideTap));
    };
    for (int k = 0; k < tapCount; ++k)
    {
        const size_t idx = static_cast<size_t>(k);
        coilPickOverlap[idx] = coilOverlap(taps[idx]);
    }
    if (readingFormer)
    {
        for (int k = 0; k < tapCount; ++k)
        {
            const size_t idx = static_cast<size_t>(k);
            formerPickOverlap[idx] = coilOverlap(formerTaps[idx]);
        }
    }
}

void BassString::setActiveTaps(int count) noexcept
{
    activeTaps = count < 1 ? 1 : (count > tapCount ? tapCount : count);
}

void BassString::setTapAperture(double apertureMetres) noexcept
{
    tapApertureMetres = (math::IsFinite(apertureMetres) && apertureMetres > 0.0) ? apertureMetres : 0.0;
    if (tuned)
        setTaps(tapMetres);
}

void BassString::setFormerTaps(const std::array<double, tapCount>& metresFromBridge, int count) noexcept
{
    formerTapMetres = metresFromBridge;
    formerActiveTaps = count < 1 ? 1 : (count > tapCount ? tapCount : count);
    readingFormer = true;
    if (tuned)
        setTaps(tapMetres);
}

void BassString::setTaps(const std::array<double, tapCount>& metresFromBridge) noexcept
{
    tapMetres = metresFromBridge;
    const double usable = math::Max(1.0, lastUsablePosition());
    const double half = 0.5 * positionSamples(tapApertureMetres);
    // The lumped end filters consume some propagation delay. At the highest
    // frets the neck coil can lie beyond the stored rail even while it is
    // physically before the fret. Keep the read inside the live string;
    // correcting that spatial approximation needs distributed filter phase,
    // not an unchecked read or arbitrary rescaling of every physical port.
    // See Docs/validation/strat-model-audit-2026-11-09.md.
    for (int k = 0; k < tapCount; ++k)
        taps[static_cast<size_t>(k)] = pickupTapAt(
            positionSamples(tapMetres[static_cast<size_t>(k)]), half, usable);
    if (readingFormer)
    {
        for (int k = 0; k < tapCount; ++k)
            formerTaps[static_cast<size_t>(k)] = pickupTapAt(
                positionSamples(formerTapMetres[static_cast<size_t>(k)]), half, usable);
    }
    updatePickTaps(stickRemaining > 0);
    fingerTap = tapAt(clamp(positionSamples(fingerMetres), 1.0, usable));
    placeObstacle();
}

void BassString::setDamper(int damper, double metresFromBridge, double kilogramsPerSecond,
                            double widthMetres) noexcept
{
    if (damper < 0 || damper >= damperCount)
        return;
    Damper& d = dampers[static_cast<size_t>(damper)];
    d.metres = sanitizeClamped(metresFromBridge, 0.0, 2.0, 0.0);
    d.resistance = sanitizeClamped(kilogramsPerSecond, 0.0, 1.0e6, 0.0);
    d.width = sanitizeClamped(widthMetres, 0.0, 1.0, 0.0);
    placeDampers();
    if (damper == 0 && tuned)
        updateDamperTuning();
}

double BassString::damperPhaseDelay(double omega) const noexcept
{
    return dampers[0].PhaseDelay(omega, dampers[0].targetAbsorption);
}

void BassString::updateDamperTuning() noexcept
{
    const double w0 = 2.0 * pi * fundamental / sampleRate;
    const double nextDelay = damperPhaseDelay(w0);
    if (nextDelay == damperDelay)
        return;
    damperDelay = nextDelay;
    const double total = split.Bound(baseLoopDelay - damperDelay);
    const int halfWhole = static_cast<int>(0.5 * total);
    if (!isDriven() && historySquares <= 1e-15)
    {
        const int oldLeft = split.Left();
        if (halfWhole < oldLeft)
            clearLeft(halfWhole, oldLeft + 3);
        else if (halfWhole > oldLeft)
            clearLeft(oldLeft, halfWhole + 3);
        const double oldRead = split.Total() - oldLeft;
        const double newRead = total - halfWhole;
        if (newRead > oldRead)
            clearRight(static_cast<int>(oldRead),
                       static_cast<int>(newRead) + 5);
        split.Snap(total);
        setTaps(tapMetres);
        placeDampers();
        tunedLeftLength = split.Left();
        return;
    }
    split.Aim(total, rampSamples, false);
    setTaps(tapMetres);
    placeDampers();
    tunedLeftLength = split.StableLeft();
}

void BassString::placeDampers() noexcept
{
    placeDampers(lastUsablePosition());
}

void BassString::placeDampers(double lastUsable) noexcept
{
    if (spec == nullptr || !(characteristicImpedance > 0.0))
        return;
    const bool sounding = tuned && (isDriven() || historySquares > 1e-15);
    for (Damper& d : dampers)
    {
        const float nextTarget = d.Place(samplesPerMetre, lastUsable, characteristicImpedance,
                                         fundamental, sampleRate);
        if (!sounding)
            d.SetTarget(nextTarget, 0);
        else if (nextTarget != d.targetAbsorption)
            d.SetTarget(nextTarget, damperRampSamples);
    }
}

void BassString::recordArrivals(float normal, float lateral) noexcept
{
    pendingGroup.normal += normal;
    pendingGroup.lateral += lateral;
    pendingGroup.squares += normal * normal;
    if (++groupSamples < groupSize)
        return;

    if (groupedHistory)
    {
        const int oldest = (groupHead - historyLength / groupSize) & (groupCount - 1);
        const auto& out = bridgeGroups[static_cast<size_t>(oldest)];
        poles.historySum += static_cast<double>(pendingGroup.normal) - out.normal;
        top.historySum += static_cast<double>(pendingGroup.lateral) - out.lateral;
        historySquares += static_cast<double>(pendingGroup.squares) - out.squares;
    }
    bridgeGroups[static_cast<size_t>(groupHead)] = pendingGroup;
    groupHead = (groupHead + 1) & (groupCount - 1);
    groupSamples = 0;
    pendingGroup = {};
}

void BassString::resizeGroupedHistory(int requested) noexcept
{
    // Round only the window length. Both waveguides and the fractional
    // delay that sets pitch continue to run at the full string clock.
    const int groups = math::Clamp((requested + groupSize / 2) / groupSize, 1, groupCount);
    const auto prior = [this](int age) -> const BridgeGroup& {
        return bridgeGroups[static_cast<size_t>((groupHead - age) & (groupCount - 1))];
    };
    int count = historyLength / groupSize;
    while (count < groups)
    {
        const auto& g = prior(++count);
        poles.historySum += g.normal;
        top.historySum += g.lateral;
        historySquares += g.squares;
    }
    while (count > groups)
    {
        const auto& g = prior(count--);
        poles.historySum -= g.normal;
        top.historySum -= g.lateral;
        historySquares -= g.squares;
    }
    historyLength = groups * groupSize;
}

void BassString::measureStretch() noexcept
{
    stretchCountdown = controlPeriod - 1;
    // Each sample of each rail holds Z v^2 / rate of the string's energy,
    // and one period of what arrived at the bridge is all of it; the
    // arrivals stay behind the bridge on the left rail, untouched since.
    // (Summing the two rails instead misses what is inside the fret end's
    // filters, dips once a period, and the loop, shortened in step, pumps the
    // string louder.) The rails also hold the deflection the pick's held
    // force sets up, which the force's DC blocker lets go over some 0.1 s:
    // standing still, it arrives as a constant, the history's mean, and is no
    // part of the swing. Counted, it would start a hard pick sharper by half
    // again and more.
    if (spec == nullptr || !(fundamental > 0.0) || !(characteristicImpedance > 0.0) || !(sampleRate > 0.0))
        return;
    const int requested = static_cast<int>(math::Lround(sampleRate / fundamental - stretch));
    const int available = railSize - split.Left() - 2 * leftOffset;
    // A partial cycle reads part of the fundamental as DC and makes
    // the tension depend on the phase of the wave. Rebuild the window
    // on either transition, including when a slide crosses the limit.
    // The left end can walk one cell per sample. Leave room until
    // the next check and a further control period before switching back.
    const int margin = groupedHistory ? 2 * controlPeriod : controlPeriod;
    const bool needGroups = collectGroups && requested > available - margin;
    if (needGroups != groupedHistory)
    {
        groupedHistory = needGroups;
        recountCountdown = 0;
    }
    if (recountCountdown-- == 0)
    {
        // Now and then from scratch, so the sums' rounding cannot build up.
        recountCountdown = 63;
        poles.historySum = top.historySum = historySquares = 0.0;
        historyLength = 0;
    }
    if (groupedHistory)
        resizeGroupedHistory(requested);
    else
    {
        const int period = math::Min(requested, available);
        const auto arrival = [this](const Plane& plane, int age) {
            return static_cast<double>(
                plane.left[static_cast<size_t>((write + leftOffset - age) & railMask)]);
        };
        for (; historyLength < period; ++historyLength)
        {
            const double v = arrival(poles, historyLength + 1);
            poles.historySum += v;
            top.historySum += arrival(top, historyLength + 1);
            historySquares += v * v;
        }
        for (; historyLength > period; --historyLength)
        {
            const double v = arrival(poles, historyLength);
            poles.historySum -= v;
            top.historySum -= arrival(top, historyLength);
            historySquares -= v * v;
        }
    }
    historyInvLength = historyLength > 0 ? 1.0f / static_cast<float>(historyLength) : 0.0f;
    const double variance = historyLength > 0
        ? math::Max(0.0, historySquares - poles.historySum * poles.historySum * static_cast<double>(historyInvLength))
        : 0.0;
    const double energy = characteristicImpedance / sampleRate * variance;
    // A semitone at most, far past any pick: the loop must stay inside its rails.
    const double target = math::Min(stretchSamplesPerJoule * energy, maxStretchShare * sampleRate / fundamental);
    if (math::Abs(target - stretch) < 1e-12)
    {
        stretch = target;
        stretchStep = 0.0;
    }
    else
    {
        stretchStep = (target - stretch) / controlPeriod;
    }
}

void BassString::clearLeft(int fromPosition, int toPosition) noexcept
{
    for (Plane* plane : {&poles, &top})
        for (int s = fromPosition + 1; s <= toPosition; ++s)
            plane->left[static_cast<size_t>((write + leftOffset + s) & railMask)] = 0.0f;
}

void BassString::clearRight(int fromPosition, int toPosition) noexcept
{
    for (Plane* plane : {&poles, &top})
        for (int s = fromPosition + 1; s <= toPosition; ++s)
            plane->right[static_cast<size_t>((write - s) & railMask)] = 0.0f;
}

bool BassString::acceptsPluck(double forceNewtons, double metresFromBridge, double releaseSeconds,
                              double strokeMetresPerSecond, double heldShare, double contactStiffnessNewtonsPerMetre,
                              double wrapScrapeScale, double contactWidthMetres, double fleshShape, double fleshGrainScale,
                              const SlapPopParams& slapPop, double skinNewtons, double skinFollowSeconds) const noexcept
{
    if (spec == nullptr || !(characteristicImpedance > 0.0) || !(sampleRate > 0.0))
        return false;
    for (double value : {forceNewtons, metresFromBridge, releaseSeconds, strokeMetresPerSecond,
                         heldShare, contactStiffnessNewtonsPerMetre, wrapScrapeScale, contactWidthMetres,
                         fleshShape, fleshGrainScale, skinNewtons, skinFollowSeconds, slapPop.topPlaneScale,
                         slapPop.fretImpactStiffness, slapPop.fretImpactDecaySeconds, slapPop.fretClearanceScale,
                         slapPop.slapThumpImpulse, slapPop.slapClackImpulse, slapPop.slapClackMidShare,
                         slapPop.attackPitchSnapCents, slapPop.attackPitchSnapDecaySeconds, slapPop.reboundShare})
        if (!math::IsFinite(value))
            return false;
    // The skin hold counter includes the sample after the release.
    if (!(releaseSeconds >= 0.0) || !(skinFollowSeconds >= 0.0)
        || !(slapPop.fretImpactDecaySeconds >= 0.0)
        || !(slapPop.attackPitchSnapDecaySeconds >= 0.0))
        return false;
    return math::Ceil(releaseSeconds * sampleRate) < INT_MAX
        && math::Ceil(skinFollowSeconds * sampleRate) < INT_MAX;
}

namespace
{
constexpr double thumbPulseSeconds = 0.0065;
constexpr double clackDuration = 0.0038;
constexpr double clackDecay = 0.00085;
constexpr double clackMidHz = 2050.0;
constexpr double clackHighHz = 4150.0;
// Estimate an initial frequency above nominal at contact
// (+21%), falling to -17% as pressure releases over the 3.8 ms packet.
// Integrating the linear sweep halves the slope in the phase.
constexpr double onsetRatio = 1.21;
constexpr double sweepDepth = 0.38;
}

void BassString::armImpact(const SlapPopParams& stroke) noexcept
{
    // A new stroke replaces the pending gesture. Any wave that has
    // already left the crown keeps travelling. A light pop can miss
    // the board altogether.
    impactWindow = 0;
    returningPop = false;
    if (!(obstacleGap > 0.0 && fundamental > 0.0) || stroke.technique == PluckTechnique::standard)
        return;

    impactWindow = static_cast<int>(math::Ceil(math::Min(sampleRate / fundamental, 2.0 * railSize)));
    returningPop = stroke.technique == PluckTechnique::pop;
    const double velocity = math::Max(0.0, stroke.slapClackImpulse) / (2.0 * characteristicImpedance);
    const double mid = clamp(stroke.slapClackMidShare, 0.0, 1.0);
    // Finite contact softens the higher mode more. Estimate the
    // effective rise time at 100 us for a thumb and 35 us for the hook.
    const double rise = returningPop ? 0.000035 : 0.00010;
    const auto response = [rise](double hz) {
        const double w = 2.0 * pi * hz * rise;
        return 1.0 / math::Sqrt(1.0 + w * w);
    };
    armedRebound = clamp(stroke.reboundShare, 0.0, 1.0);
    armedMid = velocity * mid * response(clackMidHz);
    armedHigh = velocity * (1.0 - mid) * response(clackHighHz);
}

void BassString::startClack(double touch) noexcept
{
    // The nonlinear crown already drives the sounding string. The
    // two short impact modes represent the local deformation during
    // the collision. Feeding those into the loop as well gave a
    // fretted note a persistent whistle at both mode frequencies.
    // Propagate the two directions separately, outside the feedback loop.
    // The branch heading for the fretting hand inverts there, then
    // crosses the same pickup and bridge as the direct branch.
    impactWindow = 0;
    returningPop = false;
    const double length = fretMetres(fret);
    // Keep an impact already in flight if the next stroke arrives
    // within its first few milliseconds. Two packets bound the work
    // even for MIDI bursts faster than a player could strike.
    if (clack.remaining > 0)
        previousClack = clack;
    clack.hit = clamp(obstacleMetres, 0.0, length);
    clack.travel = samplesPerMetre / sampleRate;
    clack.time = -touch;
    clackDepth = clack.scale = 0.0;
    clack.returnDelay = 2.0 * (length - clack.hit) * clack.travel;
    clack.returnGain = armedRebound;
    const double end = touch + clackDuration + (clack.hit + length) * clack.travel
        + (clack.returnGain > 0.0 ? clack.returnDelay : 0.0);
    clack.remaining = static_cast<int>(math::Ceil(end * sampleRate));

    // The centre of the aperture reads half of each mode, the
    // flanks a quarter each, as for the travelling string waves.
    const auto aperture = [&](double hz) {
        return hz < 0.5 * sampleRate
            ? 0.5 + 0.5 * math::Cos(pi * hz * tapApertureMetres * clack.travel) : 0.0;
    };
    // A slide across the final fret space leaves progressively
    // less string to hit this crown. A stopped end cannot strike it.
    constexpr double fretStep = 0.0594630943592953; // 2^(1/12) - 1
    const double space = (clack.hit - saddleSetback) * fretStep;
    const double reach = space > 0.0 ? math::Min(1.0, (length - clack.hit) / space) : 1.0;
    // Estimate a small register dependence of the crown modes. At A2,
    // a half-metre string is near nominal. Across a half-metre change
    // allow 5.5% for the changing fret spacing plus 6% per 110 Hz for
    // string stiffness. Bound the shift to -15% through +12%.
    clack.pitch = clamp(0.985 + 0.11 * (0.50 - length) + 0.06 * (fundamental / 110.0 - 1.0), 0.85, 1.12);
    // Evaluate the aperture at each mode's envelope maximum. The high
    // mode decays twice as fast. No trigonometry per sample for the taps.
    const double midRatio = onsetRatio - sweepDepth * clackDecay / clackDuration;
    const double highRatio = onsetRatio - sweepDepth * 0.5 * clackDecay / clackDuration;
    clack.mid = armedMid * reach * aperture(clackMidHz * clack.pitch * midRatio);
    clack.high = armedHigh * reach * aperture(clackHighHz * clack.pitch * highRatio);
}

double BassString::ImpactWave::packet(double seconds) const noexcept
{
    if (seconds <= 0.0 || seconds >= clackDuration)
        return 0.0;
    const double tau = seconds / clackDecay;
    const double decay = math::Exp(-tau);
    constexpr double e = 2.718281828459045;
    double env = scale * tau * (e * decay);
    // At 3.8 ms the envelope is still 14% of its peak. Release
    // smoothly during the last decay time instead of cutting it.
    if (seconds > clackDuration - clackDecay)
        env *= 0.5 - 0.5 * math::Cos(pi * (clackDuration - seconds) / clackDecay);
    // A hard contact unloads quickly. Integrate a falling mode frequency
    // over the packet rather than ringing the same two pitches on every fret.
    const double phase = pitch * seconds * (onsetRatio - 0.5 * sweepDepth * seconds / clackDuration);
    return env * (mid * math::Sin(2.0 * pi * clackMidHz * phase)
                + 2.0 * decay * high * math::Sin(2.0 * pi * clackHighHz * phase + 0.45));
}

void BassString::readClack(ImpactWave& wave, std::array<float, tapCount>& towardPoles) const noexcept
{
    wave.time += 1.0 / sampleRate;
    --wave.remaining;
    for (int k = 0; k < activeTaps; ++k)
    {
        const size_t i = static_cast<size_t>(k);
        const double x = tapMetres[i];
        const double direct = wave.time - math::Abs(wave.hit - x) * wave.travel;
        const double reflected = wave.time - (wave.hit + x) * wave.travel;
        double motion = wave.packet(direct) - wave.packet(reflected);
        if (wave.returnGain > 0.0 && wave.time > wave.returnDelay + (wave.hit - x) * wave.travel)
        {
            // Path from the impact to the stopped end, then back to x.
            // Unlike the direct path this stays valid for x beyond the hit.
            const double back = wave.time - wave.returnDelay - (wave.hit - x) * wave.travel;
            motion -= wave.returnGain * (wave.packet(back) - wave.packet(reflected - wave.returnDelay));
        }
        towardPoles[i] += static_cast<float>(motion);
    }
}

void BassString::pluck(double forceNewtons, double metresFromBridge,
                        double releaseSeconds, double strokeMetresPerSecond,
                        bool opposedPlanes, double heldShare,
                        double contactStiffnessNewtonsPerMetre,
                        double wrapScrapeScale,
                        double contactWidthMetres,
                        double fleshShape,
                        double fleshGrainScale,
                        const SlapPopParams& slapPop,
                        double skinNewtons,
                        double skinFollowSeconds,
                        std::uint32_t skinSeed,
                        StrokeTuning tuning) noexcept
{
    if (!acceptsPluck(forceNewtons, metresFromBridge, releaseSeconds, strokeMetresPerSecond,
                      heldShare, contactStiffnessNewtonsPerMetre, wrapScrapeScale, contactWidthMetres,
                      fleshShape, fleshGrainScale, slapPop, skinNewtons, skinFollowSeconds))
        return;
    forceNewtons = clamp(forceNewtons, -1000.0, 1000.0);
    heldShare = clamp(heldShare, -10.0, 10.0);
    strokeMetresPerSecond = clamp(strokeMetresPerSecond, -100.0, 100.0);
    metresFromBridge = clamp(metresFromBridge, 0.0, scaleMetres);
    skinNewtons = skinNewtons > 0.0 ? math::Min(skinNewtons, 1000.0) : 0.0;
    SlapPopParams clampedSlap = slapPop;
    clampedSlap.slapThumpImpulse = clamp(slapPop.slapThumpImpulse, 0.0, 1000.0);
    clampedSlap.slapClackImpulse = clamp(slapPop.slapClackImpulse, 0.0, 1000.0);
    if (skinNewtons > 0.0)
    {
        // From the stroke's start through its release at full level, then
        // fading as the pad follows through past the string.
        if (wrapScrapeScale > 0.0)
        {
            skinPole = pickSkinPole;
            skinSecondPole = pickSkinPole;
            skinFloorPole = pickSkinFloorPole;
            skinUnit = pickSkinUnit;
            const double flatScale = activeStringType == StringType::flatwound ? 0.55 : 1.0;
            skinVelocity = static_cast<float>(skinNewtons * flatScale / (2.0 * characteristicImpedance));
        }
        else
        {
            skinPole = fingerSkinPole;
            skinSecondPole = 1.0f;
            skinFloorPole = fingerSkinFloorPole;
            skinUnit = fingerSkinUnit;
            skinVelocity = static_cast<float>(skinNewtons / (2.0 * characteristicImpedance));
        }
        skinEnvelope = 1.0f;
        skinHold = static_cast<int>(math::Max(0.0, releaseSeconds) * sampleRate) + 1;
        skinFade = static_cast<float>(math::Exp(-1.0 / (math::Max(skinFollowSeconds, 1e-4) * sampleRate)));
        skinNoise = skinSeed != 0u ? skinSeed : 1u;
        skinLow = skinLow2 = skinFloor = 0.0f;
        skinClock = 0.0;
        skinDraw = 0.0f;
        skinDrawNext = shapedSkinDraw();
    }
    else
    {
        // The rough force belongs to the old fingertip at its old
        // position. A pick, slap or pop must not carry it along.
        skinEnvelope = 0.0f;
        skinHold = 0;
    }
    if (openJoinPending)
        finishOpenJoin();
    activeContactStiffness = contactStiffnessNewtonsPerMetre > 0.0
        ? math::Min(contactStiffnessNewtonsPerMetre, 1e8)
        : contactStiffness;
    stickDecay = math::Exp(-activeContactStiffness / (sampleRate * 2.0 * characteristicImpedance));
    const double surfaceScale = activeStringType == StringType::flatwound ? flatwoundRidgeScale : 1.0;
    activeWrapScrape = wrapScrapeScale > 0.0 ? wrapScrapeScale : 0.0;
    pickWidthMetres = contactWidthMetres > 0.0 ? contactWidthMetres : 0.0;
    activeFleshShape = clamp(fleshShape, 0.0, 1.0);
    activeFleshGrain = fleshGrainScale > 0.0 ? fleshGrainScale * surfaceScale : 0.0;
    // A release or a contact still running completes first; re-centre the
    // reference on forceEnd so heldShare offsets do not accumulate across
    // strokes while keeping (force - forceHeld) continuous.
    pendingTopForce += topDrive * (forceEnd - force);
    forceHeld -= forceEnd;
    force = forceEnd = 0.0;
    if (slapPop.technique == PluckTechnique::standard && slapPop.topPlaneScale == 1.0)
    {
        topDrive = opposedPlanes ? -1.0f : 1.0f;
    }
    else
    {
        const float topMag = static_cast<float>(clamp(slapPop.topPlaneScale, 0.0, 1.6));
        topDrive = opposedPlanes ? -topMag : topMag;
    }
    if (obstacleGap > 0.0 && slapPop.technique != PluckTechnique::standard
        && (slapPop.fretImpactStiffness > 0.0 || slapPop.fretClearanceScale < 1.0)
        && slapPop.fretImpactDecaySeconds > 0.0)
    {
        const double impedanceShare = spec
            ? (spec->kilogramsPerMetre * spec->openHz) / (strings[0].kilogramsPerMetre * strings[0].openHz)
            : 1.0;
        slapImpactEnv = 1.0;
        slapImpactDecay = math::Exp(-1.0 / (slapPop.fretImpactDecaySeconds * sampleRate));
        slapFretStiffnessBoost = math::Max(0.0, slapPop.fretImpactStiffness) * impedanceShare;
        slapFretClearanceScale = clamp(slapPop.fretClearanceScale, 0.05, 1.0);
    }
    else
    {
        slapImpactEnv = 0.0;
        slapImpactDecay = 0.0;
        slapFretStiffnessBoost = 0.0;
        slapFretClearanceScale = 1.0;
    }
    if (clampedSlap.technique == PluckTechnique::slap && clampedSlap.slapThumpImpulse > 0.0)
    {
        slapThumpLength = math::Max(1, static_cast<int>(math::Ceil(thumbPulseSeconds * sampleRate)));
        slapThumpRemaining = slapThumpLength;
        slapThumpAmplitude = clampedSlap.slapThumpImpulse / (2.0 * characteristicImpedance);
    }
    else
    {
        slapThumpRemaining = slapThumpLength = 0;
        slapThumpAmplitude = 0.0;
    }
    armImpact(clampedSlap);
    if (slapPop.technique != PluckTechnique::standard && slapPop.attackPitchSnapCents > 0.0
        && slapPop.attackPitchSnapDecaySeconds > 0.0)
    {
        const double ratio = math::Pow(2.0, -clamp(slapPop.attackPitchSnapCents, 0.0, 80.0) / 1200.0);
        const double maxSafe = maxSnapShare * math::Max(split.Total() - split.Left(), 10.0);
        pitchSnapOffset = math::Min(split.Total() * (1.0 - ratio), maxSafe);
        pitchSnapDecay = math::Exp(-1.0 / (slapPop.attackPitchSnapDecaySeconds * sampleRate));
    }
    else
    {
        pitchSnapOffset = 0.0;
        pitchSnapDecay = 0.0;
    }
    const bool pointTouch = dampers[1].resistance > 0.0 && dampers[1].width == 0.0;
    attackMix = intonated ? sanitizeClamped(tuning.amount, 0.0, 1.0, 0.0) : 0.0;
    const double correction = sanitizeClamped(tuning.cents, -20.0, 20.0, 0.0);
    attackRatio = correction * 0.0005776226504666211;
    attackPartial = tuning.partial >= 2 && tuning.partial <= 10 ? tuning.partial : 0;
    if (intonated && attackPartial != 0)
    {
        // Fit exactly k cycles of the requested tempered overtone in a
        // round trip. Dispersion and neck loading must be evaluated at
        // the overtone itself. Keep the ratio after the finger lifts,
        // so subsequent changes to tuning and bends still scale it.
        constexpr int interval[] = {12, 19, 24, 28, 31, 34, 36, 38, 40};
        const double hz = spec->openHz * sanitizeClamped(tuning.reference, 0.5, 2.0, 1.0)
            * math::Exp2((fret + interval[attackPartial - 2]) / 12.0);
        if (hz < 0.5 * sampleRate)
        {
            const double w = 2.0 * pi * hz / sampleRate;
            const double roundTrip = sampleRate * attackPartial / hz - fretPhaseDelay(w) - neckPhaseDelay(w);
            const double difference = baseLoopDelay - sustainStretch - roundTrip;
            attackRatio += math::Clamp(difference * fundamental / sampleRate, -0.05, 0.05);
        }
    }
    attackOffset = (sampleRate / fundamental) * attackRatio;
    attackLeft = pointTouch ? -1 : static_cast<int>((0.10 + 0.18 * attackMix) * sampleRate);
    // The stretch is measured on a grid counted from the latest pluck, so a
    // string played again after silence sounds as a new one does.
    stretchCountdown = recountCountdown = 0;
    stickRemaining = 0;
    pickMetres = metresFromBridge;
    contactAge = 0;
    updatePickTaps(strokeMetresPerSecond > 0.0 && forceNewtons != 0.0);
    if (fretObstacle.Enabled())
    {
        const double held = strokeMetresPerSecond > 0.0 ? heldShare * forceNewtons : forceNewtons;
        obstaclePluckDisp += restingDeflection(held, obstacleRead);
    }
    if (strokeMetresPerSecond > 0.0 && forceNewtons != 0.0)
    {
        // At most 30 ms, should the string run from the pick.
        stickRemaining = static_cast<int>(0.030 * sampleRate) + 1;
        // The held share is a deflected rest, kept as the stroke without a
        // push keeps its whole force: nothing is sent for it now, and the
        // release lets it go with the rest.
        contact = heldShare * forceNewtons;
        stickSpeed = forceNewtons > 0.0 ? strokeMetresPerSecond : -strokeMetresPerSecond;
        stickLimit = forceNewtons;
        stickBase = force - contact;
        stickRelease = releaseSeconds;
        forceStart = forceEnd = force;
        releasePosition = releaseLength = 0;
        return;
    }
    // Held at the force from the start: relative to that deflected rest the
    // release is a step of -F, which a point on a string meets with
    // impedance 2Z, sending -F / 2Z both ways.
    stickRelease = 0.0;
    startRelease(force, force - forceNewtons, releaseSeconds);
}

void BassString::muteTouch(double touchNewtons, double decaySeconds, std::uint32_t seed) noexcept
{
    if (spec == nullptr || !tuned || !(characteristicImpedance > 0.0) || !(sampleRate > 0.0)
        || !math::IsFinite(touchNewtons) || !math::IsFinite(decaySeconds)
        || touchNewtons <= 0.0 || decaySeconds <= 0.0)
        return;
    touchNewtons = math::Min(touchNewtons, 1000.0);
    skinPole = muteSkinPole;
    skinSecondPole = muteSkinPole;
    skinFloorPole = muteSkinFloorPole;
    skinUnit = muteSkinUnit;
    skinVelocity = static_cast<float>(touchNewtons / (2.0 * characteristicImpedance));
    skinEnvelope = 1.0f;
    skinHold = 1;
    skinFade = static_cast<float>(math::Exp(-1.0 / (math::Max(decaySeconds, 1e-4) * sampleRate)));
    skinNoise = seed != 0u ? seed : 1u;
    skinLow = skinLow2 = skinFloor = 0.0f;
    skinClock = 0.0;
    skinDraw = 0.0f;
    skinDrawNext = shapedSkinDraw();
}

double BassString::restingDeflection(double forceNewtons, double atMetres) const noexcept
{
    if (spec == nullptr || !(samplesPerMetre > 0.0) || !(characteristicImpedance > 0.0)
        || !math::IsFinite(forceNewtons) || !math::IsFinite(atMetres))
        return 0.0;
    forceNewtons = clamp(forceNewtons, -1000.0, 1000.0);
    atMetres = clamp(atMetres, 0.0, scaleMetres);
    // A taut string under a point force stands as two straight lines from
    // its ends, y(x) = F x (L - p) / (T L) on the bridge side of the force
    // at p and F p (L - x) / (T L) beyond it.
    const double speaking = fretMetres(fret);
    const double near = math::Min(pickMetres, atMetres);
    const double far = math::Min(math::Max(pickMetres, atMetres), speaking);
    const double tensionNow = characteristicImpedance / samplesPerMetre * sampleRate;
    return (speaking > 0.0 && tensionNow > 0.0)
        ? forceNewtons * near * (speaking - far) / (tensionNow * speaking)
        : 0.0;
}

void BassString::displacementAt(double metresFromBridge, double& polesDisplacement,
                                double& topDisplacement) const noexcept
{
    polesDisplacement = 0.0;
    topDisplacement = 0.0;
    if (!tuned || !(samplesPerMetre > 0.0) || !math::IsFinite(metresFromBridge) || metresFromBridge <= 0.0)
        return;
    const int leftLen = split.Left();
    if (leftLen <= 0)
        return;
    const double pos = clamp(positionSamples(metresFromBridge), 0.0, static_cast<double>(leftLen));
    const int whole = static_cast<int>(pos);
    const double frac = pos - static_cast<double>(whole);
    int r = (write - 1) & railMask;
    int l = (write - 1 + leftOffset) & railMask;
    double pSum = 0.0, tSum = 0.0;
    for (int j = 0; j < whole; ++j)
    {
        pSum += static_cast<double>(poles.left[static_cast<size_t>(l)])
              - static_cast<double>(poles.right[static_cast<size_t>(r)]);
        tSum += static_cast<double>(top.left[static_cast<size_t>(l)])
              - static_cast<double>(top.right[static_cast<size_t>(r)]);
        r = (r - 1) & railMask;
        l = (l + 1) & railMask;
    }
    if (frac > 0.0 && whole <= leftLen)
    {
        pSum += frac * (static_cast<double>(poles.left[static_cast<size_t>(l)])
                      - static_cast<double>(poles.right[static_cast<size_t>(r)]));
        tSum += frac * (static_cast<double>(top.left[static_cast<size_t>(l)])
                      - static_cast<double>(top.right[static_cast<size_t>(r)]));
    }
    polesDisplacement = pSum / sampleRate;
    topDisplacement = tSum / sampleRate;
}

void BassString::startRelease(double from, double to, double seconds) noexcept
{
    forceStart = from;
    forceEnd = to;
    const double samples = seconds * sampleRate;
    releaseLength = samples > 1.0 ? static_cast<int>(math::Ceil(samples)) : 1;
    releaseRate = 1.0 / math::Max(samples, 1e-12);
    releasePosition = 0;
    releaseLead = 0.0;
    // The edge's ripple over the wraps it skims, sin(pi u) sin(2 pi w u^2)
    // over w wraps, is not zero-mean over the one to seven wraps a bass's
    // bevel crosses: its mean under the swell is 0.36 of the swell's on the
    // E's 1.04 wraps, 0.12 on the G's 3.2. That mean is a push the edge does
    // not give: it slowed the release's corner, and the clean Precision
    // DI's picked outro (bench_pbass_dry.py, 2026-12-03) lost 2.5 to 3.2
    // kHz as the ripple deepened (its 3.2 kHz third octave 1.2 dB under the
    // recording without the ripple, 2.9 under 0.22 deep). Taken out,
    // the ripple adds its 4 to 8 kHz and leaves the corner as it was.
    releaseWraps = 0.0;
    releaseWrapMean = 0.0;
    if (stickRelease > 0.0 && activeWrapScrape > 0.0 && spec != nullptr && spec->wrapMetres > 0.0)
    {
        const double palmStretch = clamp(stickRelease / pickScrapeRefSeconds, 1.0, 3.5);
        releaseWraps = (pickBevelMetres / spec->wrapMetres) * palmStretch;
        constexpr int points = 64;
        double ripple = 0.0, swell = 0.0;
        for (int i = 0; i < points; ++i)
        {
            const double u = (i + 0.5) / points;
            const double s = math::Sin(pi * u);
            ripple += s * math::Sin(2.0 * pi * releaseWraps * u * u);
            swell += s;
        }
        releaseWrapMean = ripple / swell;
    }
}

void BassString::rub(double metresFromBridge, double speed, double newtons) noexcept
{
    if (spec == nullptr || !tuned
        || !math::IsFinite(metresFromBridge) || !math::IsFinite(speed) || !math::IsFinite(newtons))
        return;
    metresFromBridge = clamp(metresFromBridge, 0.0, scaleMetres);
    speed = clamp(speed, -100.0, 100.0);
    newtons = clamp(newtons, -1000.0, 1000.0);
    if (speed == 0.0 && !isRubbing())
        return;
    if (speed != 0.0)
    {
        if (!fingerActive || rubRamp.value == 0.0f)
        {
            fingerMetres = metresFromBridge;
            fingerTap = Tap::Lagrange3(clamp(positionSamples(fingerMetres), 1.0, lastUsablePosition()));
        }
        else if (math::Abs(metresFromBridge - fingerMetres) * samplesPerMetre >= 0.5)
        {
            fingerMetres = metresFromBridge;
            fingerTap = Tap::Lagrange3(clamp(positionSamples(fingerMetres), 1.0, lastUsablePosition()));
        }
    }
    rubRamp.AimNext(static_cast<float>(math::Abs(speed)), rampSamples);
    rubNewtons = static_cast<float>(newtons);
    fingerActive = true;
}

void BassString::press(double depthMetres, double seconds, double landingScale) noexcept
{
    if (spec == nullptr || !tuned
        || !math::IsFinite(depthMetres) || !math::IsFinite(landingScale)
        || !acceptsSeconds(seconds, sampleRate))
        return;
    pressDepth = clamp(depthMetres, -0.05, 0.05);
    // Up to twice the rigid stroke's speed the path still runs one way,
    // starting slower and landing faster: a finger driven into the fret.
    pressLanding = math::Min(landingShare * math::Max(0.0, landingScale), 2.0);
    pressPosition = 0;
    pressLength = math::Max(1, static_cast<int>(math::Ceil(seconds * sampleRate)));
}

float BassString::fingerForce() noexcept
{
    float f = 0.0f;
    if (rubRamp.Next() > 0.0f)
        f += rubbing();
    else
        rubRamp.Snap(0.0f);
    fingerActive = rubRamp.value > 0.0f;
    return f;
}

float BassString::rubbing() noexcept
{
    // The flesh rides over each wrap in turn and adds skin roughness on a
    // fixed 96 kHz clock via ProtocodusDSP's StringRub.
    const float speed = rubRamp.value;
    const double texRough = activeStringType == StringType::flatwound
        ? 0.075 : static_cast<double>(roughness);
    const double textureGain = texRough * speed / (speed + ridgeSpeed);
    const double surfaceScale = activeStringType == StringType::flatwound ? flatwoundRidgeScale : 1.0;
    return rubNewtons * rubOsc.Process(speed, spec->wrapMetres, ridgeGain * surfaceScale * speed, textureGain);
}

double BassString::fretPhaseDelay(double w) const noexcept
{
    double sn = 0.0, cs = 0.0;
    math::SinCos(w, sn, cs);
    return sectionCount > 4
        ? filters::WaveguideFret<dispersionSections, filters::WrapBypass::Track>::PhaseDelay(
              w, sn, cs, loss, allpassCoefficient)
        : filters::WaveguideFret<4, filters::WrapBypass::Track>::PhaseDelay(
              w, sn, cs, loss, allpassCoefficient);
}

double BassString::neckPhaseDelay(double omega) const noexcept
{
    double conductances[BassNeck::modeCount] {};
    for (int k = 0; k < BassNeck::modeCount; ++k)
        conductances[k] = BassNeck::conductance(k, neckSlot, fret);
    return protocodus::dsp::modal::NeckPhaseDelay(
        omega, sampleRate, characteristicImpedance,
        BassNeck::resonances.data(), conductances, BassNeck::modeCount);
}

void BassNeck::prepare(double sampleRate) noexcept
{
    sampleRate = sanitizeSampleRate(sampleRate);
    // Past the joint there is no twist. The unlocated broad floor
    // and the upper resonance have no measured body shape.
    for (size_t k = 0; k < bodyShapes.size(); ++k)
        bodyShapes[k] = shape(static_cast<int>(k), 0, bodyFret);
    admittance.Prepare(sampleRate, resonances);
    placed.fill(false);
}

void BassNeck::reset() noexcept
{
    admittance.Reset();
}

void BassNeck::place(int slot, double fret, double z) noexcept
{
    if (slot < 0 || slot >= stringSlots)
        return;
    const size_t s = static_cast<size_t>(slot);
    const float load = static_cast<float>(z > 0.0 ? z : 0.0);
    if (placed[s] && fretAt[s] == fret && lastImpedance[s] == load)
        return;
    fretAt[s] = fret;
    lastImpedance[s] = load;
    placed[s] = true;
    protocodus::dsp::modal::FretboardAdmittance<modeCount, stringSlots>::PortVector shapes {};
    for (int k = 0; k < modeCount; ++k)
        shapes[static_cast<size_t>(k)] = static_cast<float>(shape(k, slot, fret));
    admittance.SetStringPort(s, shapes, load);
}

float BassNeck::move(const float (&push)[stringSlots], float (&velocity)[stringSlots]) noexcept
{
    admittance.Move(push, velocity);
    double body = 0.0;
    for (size_t k = 0; k < bodyShapes.size(); ++k)
        body += bodyShapes[k] * admittance.ModeVelocity(static_cast<std::ptrdiff_t>(k));
    return static_cast<float>(body);
}

void BassString::placeOnOwnNeck() noexcept
{
    ownNeck.place(neckSlot, fret, lifted ? 0.0 : characteristicImpedance);
}

void BassString::process(std::array<float, tapCount>& towardPoles,
                          std::array<float, tapCount>& alongTop) noexcept
{
    const float z = static_cast<float>(characteristicImpedance);
    const float y = arrive();
    float push[BassNeck::stringSlots] {};
    float velocity[BassNeck::stringSlots] {};
    if (onFret())
        push[neckSlot] = 2.0f * z * y;
    ownNeck.move(push, velocity);
    leave(onFret() ? velocity[neckSlot] : 0.0f, towardPoles, alongTop);
}

float BassString::arrive() noexcept
{
    // The window of arrivals at the bridge moves on a sample: one a sample
    // old is final, as nothing behind the bridge is written.
    const size_t newest = static_cast<size_t>((write + leftOffset - 1) & railMask);
    if (collectGroups)
        recordArrivals(poles.left[newest], top.left[newest]);
    if (!groupedHistory)
    {
        const size_t oldest = static_cast<size_t>((write + leftOffset - 1 - historyLength) & railMask);
        const float in = poles.left[newest];
        const float out = poles.left[oldest];
        poles.historySum += static_cast<double>(in) - out;
        historySquares += static_cast<double>(in) * in - static_cast<double>(out) * out;
        top.historySum += static_cast<double>(top.left[newest]) - top.left[oldest];
    }

    // Bridge: a rigid saddle reflects the arriving wave inverted, bleeding
    // the low-passed period mean at 3.5 Hz to damp the standing 0 Hz slope.
    // Fade the saddle DC bleed to zero over Basstra's 1.8 ms lift ramp and hold
    // it off until finishOpenJoin() settles, avoiding a step when rejoining open.
    const float openJoinFade = !openJoinPending ? 1.0f
        : (openJoinWaitRemaining > 0 ? 1.0f
                                     : static_cast<float>(openJoinFadeRemaining) / static_cast<float>(liftRampSamples));
    const float meanBleed = openJoinFade * dcBleed * static_cast<float>(historyLength);
    const float invLength = historyInvLength;
    {
        const Float2 mean = Float2::Of(static_cast<float>(poles.historySum),
                                       static_cast<float>(top.historySum))
            * Float2::Splat(invLength);
        const Float2 dc = Float2::Of(poles.dcMean, top.dcMean);
        const Float2 nextDc = dc + Float2::Splat(dcPole) * (mean - dc);
        poles.dcMean = nextDc[0];
        top.dcMean = nextDc[1];
        const size_t rw = static_cast<size_t>(write & railMask);
        const size_t lw = static_cast<size_t>((write + leftOffset) & railMask);
        const Float2 refl = Float2::Of(-poles.left[lw], -top.left[lw])
            + Float2::Splat(meanBleed) * nextDc;
        poles.right[rw] = refl[0];
        top.right[rw] = refl[1];
    }

    // Fret end.
    split.Advance();
    if (stretchCountdown-- == 0)
        measureStretch();
    stretch += stretchStep;
    if (pitchSnapOffset > 0.0)
    {
        pitchSnapOffset *= pitchSnapDecay;
        if (pitchSnapOffset < 1e-6)
            pitchSnapOffset = 0.0;
    }
    // Both planes share the string's tension, and so its stretch.
    // Free strokes retain the attack stretch. Short muted strokes use
    // the palm calibration before easing into sustain. A touched note
    // keeps the chosen partial in tune throughout its decay.
    if (attackLeft != 0)
    {
        if (attackLeft > 0) --attackLeft;
        sustainMix = math::Max(0.0, sustainMix - 18.0 * sustainStep);
    }
    else
        sustainMix = math::Min(1.0, sustainMix + sustainStep);
    const double attack = stretch + attackMix * (sustainStretch + attackOffset - stretch);
    const double playingStretch = attack + sustainMix * (sustainStretch - attack);
    const double readAt = split.Total() - playingStretch - pitchSnapOffset - split.Left();
    const double topAt = readAt - topShortfall + neckDelay;
    const Float2 atFret = fretTap.Read(poles.right, top.right, write, readAt, topAt);
    const Float2 y = sectionCount > 4
        ? fretFilter8.Process(atFret, loss, allpassCoefficient)
        : fretFilter4.Process(atFret, loss, allpassCoefficient);
    const float reflection = fingerReflection.Next();
    const bool wasJoining = openJoinPending;
    if (openJoinPending)
        stepOpenJoin();
    if (wasJoining && !openJoinPending)
        return 0.0f;
    split.Reflect(top.left, write, reflection * y[1]);
    // A crown collision depends on local displacement and actual clearance,
    // not a travelling wave's velocity at the termination. In particular
    // there is no following crown above the guitar's last fret. Leave the
    // bare string symmetric until a positioned, passive contact is supplied;
    // the former one-sided velocity clip invented a collision without one.
    arrivingAtNeck = y[0];
    return arrivingAtNeck;
}

void BassString::leave(float neckVelocity, std::array<float, tapCount>& towardPoles,
                        std::array<float, tapCount>& alongTop) noexcept
{
    const double forceBefore = force;
    float fretMotion = 0.0f;
    if (pressPosition < pressLength)
    {
        // The string's end at the fret goes down with the finger and stops
        // on the fret at pressLanding of a quarter-cosine's full speed, the
        // fingertip's flesh having taken the rest: a blend of a stroke that
        // lands at full speed, sin(pi u / 2), and one that lands at rest,
        // sin(pi u), each covering the height h.
        ++pressPosition;
        const double u = static_cast<double>(pressPosition) / pressLength;
        fretMotion = static_cast<float>(
            pressDepth * 0.5 * pi * sampleRate / pressLength
            * (pressLanding * math::Sin(0.5 * pi * u) + (1.0 - pressLanding) * math::Sin(pi * u)));
    }
    const float neckShare = onFret() ? -fingerReflection.value : 0.0f;
    float endOut = fingerReflection.value * arrivingAtNeck;
    if (chattering)
    {
        // The lifting finger lets the string up off its fret over the lift
        // (setFingerEnd). Until it is clear, three things hold the end:
        // the flesh's resistance R (with the string's Z, the end moves at
        // (1 + r) times what arrives, r = (Z - R) / (Z + R)); the
        // fingertip's pulp, a spring about where the finger is
        // (liftPulpStiffness), unloading to nothing over the lift; and,
        // once the end swings toward the board by more than it has been
        // let up, the fret's crown, which takes it through the few
        // millimetres of string between the crown and the fingertip
        // (crownToFingertip). x is how far the end has swung toward the
        // board, L how far it has been let up:
        //
        //   dx/dt = (1 + r) a - kp x / (Z + R) - kc (x - L)+ / (Z + R),
        //
        // with a what arrives, (1 + r) / 2Z = 1 / (Z + R). Each sample
        // solves it for the end's velocity now by the trapezoidal rule (a
        // wave digital spring), on whichever side of the crown that puts the
        // end, or with the end resting on the crown when neither side holds.
        // The end's velocity never steps, and the springs are integrated
        // without delay: holding what arrives over the sample instead, and
        // sending the sample's mean velocity, lags the springs half a sample,
        // a negative resistance of k dt / 2 (0.09 kg/s at 44.1 kHz against
        // the G's 0.16 of flesh), and the E's 3rd fret read 1.3 dB louder at
        // 44.1 kHz than at 192. All three are passive: the pulp's spring
        // gives back no more than it took and loses its stored energy as it
        // unloads.
        //
        // Until 0.8.0 only the flesh held the end, and the fret stopped it
        // rigidly for the sample it touched. On the G the lifting flesh
        // (0.16 kg/s, BasstraPerformer's releaseLiftScale) leaves the end
        // nearly free, r = +0.75 on Z = 1.12 kg/s: the end swung 1.5 mm
        // either side and, whatever it was let up (0.15 to 3 mm), came back
        // onto the fret at up to 1.2 m/s, a step of that size in what leaves
        // the end. The G's 3rd fret at velocity 90 stood 18.3 dB under its
        // note in the loudest 4 ms of 1 to 8 kHz after the key up, the 5th
        // at velocity 80 22.6 (the Fable 5.2 review asked 30 to 40). Stopping
        // the end exactly where it meets the fret within the sample took the
        // A's 5th fret from 28.5 to 33.3 dB under and left the G at 18.6 to
        // 32.0; a yielding crown alone (T / l, l 2 to 15 mm) moved the G by
        // under 3.5 dB. The unloading pulp bounds the swing: held by it, the
        // D's and G's releases at frets 3, 5, 7, 9 and 12 (velocity 80 held
        // 0.6 s and 90 held 0.8 s, Release noise 0.5) read 32.8 to 39.3 dB
        // under their notes at 48 and 192 kHz (32.1 to 39.6 across all frets
        // 3 to 12; the 5th frets at 44.1 and 96 too), the A's 38.0 to 42.6
        // (38.1 to 43.3 across 3 to 12; its quietest do not chatter: they are
        // brush's and the flesh's alone) and the E's 3rd fret 44.8 to 44.9,
        // with the end let go over fretLeaveSeconds.
        const double half = 0.5 * chatterInvRate;
        const double mobility = (1.0 + static_cast<double>(fingerReflection.value))
            / (2.0 * characteristicImpedance);
        const double free = (1.0 + static_cast<double>(fingerReflection.value)) * static_cast<double>(arrivingAtNeck);
        const double pulp = liftPulpStiffness * mobility * chatterPulpStart
            * static_cast<double>(math::Max(0, chatterRemaining)) / chatterLength;
        const double crown = chatterCrownStiffness * mobility;
        const double lift = chatterLift;
        // x now = base + half v now (the trapezoidal rule).
        const double base = (chatterDisp > lift ? chatterDisp : chatterDisp * chatterLeak)
            + half * chatterVelocity;
        double v = (free - pulp * base) / (1.0 + pulp * half);
        double x = base + half * v;
        if (x > lift)
        {
            v = (free - pulp * base - crown * (base - lift)) / (1.0 + (pulp + crown) * half);
            x = base + half * v;
            if (x < lift)
            {
                // Pressed against the crown by less than it would push back:
                // it rests on it.
                x = lift;
                v = (lift - base) / half;
            }
            else if (chatterRemaining <= 0 && lifted)
            {
                // The lift is over with the end still on the crown: the
                // fingertip yields rather than hold it there, the crown
                // pushing with no more than it held at the lift's end, that
                // falling to nothing over liftRampSamples. Where the crown
                // would push harder the end goes on with the yielding force
                // and the lift follows it (a slider, which only dissipates).
                // Dropping it in one sample, as until 0.8.0's iteration 7,
                // stepped what left the end by up to 1.5 N / (Z + R); holding
                // it as a spring instead caught ends that met the crown in
                // the lift's last samples (the G's 5th fret at velocity 110,
                // 0.6 m/s): a fresh collision 6.5 dB over the step.
                const double cap = chatterCrownHold
                    * math::Max(0.0, 1.0 + static_cast<double>(chatterRemaining) / liftRampSamples);
                if (chatterCrownStiffness * (x - lift) > cap)
                {
                    v = (free - pulp * base - mobility * cap) / (1.0 + pulp * half);
                    x = base + half * v;
                    chatterLift = x - cap / chatterCrownStiffness;
                }
            }
        }
        endOut = static_cast<float>(v) - arrivingAtNeck;
        chatterDisp = x;
        chatterVelocity = v;
        if (!lifted)
        {
            // Pressed again (setFingerEnd): held until the end is the
            // fret's, mobility 0, where what leaves it is -a either way.
            if (fingerReflection.Settled())
                chattering = false;
        }
        else
        {
            // The pulp is unloaded at the lift's end; an end still pressed
            // on the crown then is let go of as above, the lift still
            // rising, until it is clear or the crown's yielding force is
            // nothing (it dropped its force in one sample until 0.8.0's
            // iteration 7: the G's 3rd fret at velocity 127, 1.5 N).
            if (--chatterRemaining == 0)
                chatterCrownHold = chatterCrownStiffness * math::Max(0.0, x - lift);
            chatterLift = math::Max(chatterLift, lift) + chatterLiftStep;
            if (chatterRemaining <= 0 && (x <= lift || chatterRemaining < -liftRampSamples))
                chattering = false;
        }
    }
    split.Reflect(poles.left, write, neckShare * (neckVelocity + fretMotion) + endOut);

    bool sampleRelease = false;
    if (stickRemaining > 0)
    {
        // Only waves from outside this contact drive the spring.
        double self = 0.0;
        const int past = math::Min(pickTail, contactAge);
        for (int i = 0; i < past; ++i)
            self += pickOverlap[static_cast<size_t>(i)]
                  * injected[static_cast<size_t>((contactAge - i - 1) & contactMask)];
        const double arriving = pick.ReadRight(poles.right, write)
            + pick.ReadLeft(poles.left, write + leftOffset) - self;
        // The hand reaches the string through a spring, its grip and the
        // pick's bend: f' = k (v - arriving - f / 2Z), solved exactly over
        // the sample with the arriving waves held, f relaxing toward 2Z (v -
        // arriving) at the rate k / 2Z. The string takes f less what the DC
        // blocker below holds back, so the spring is told how far the string
        // really moved.
        //
        // The tip slips the moment within the sample its force reaches the
        // limit, and its release has run from then (releaseLead). Until
        // 0.8.0 the spring was stepped by backward Euler and the release
        // began at the sample's end, half a sample late on average: each a
        // first-order error in the sample's length, which left a dug-in
        // finger's swing 0.4 % wider at a 96 kHz string rate than at 192 or
        // 384 (the G at the 12th fret, under the 20th fret's crown), where
        // the two together now agree within 0.01 %. The crown 2 mm off
        // takes that 0.4 % as half a MIDI velocity of buzz
        // (BasstraPerformerTests' testCrownOnsetAcrossRates).
        const double g = activeContactStiffness / sampleRate;
        const double twoZ = 2.0 * characteristicImpedance;
        const double heldBack = forceHeld - blockCoefficient * blockedForce - stickBase;
        const double settled = twoZ * (stickSpeed - arriving) + heldBack;
        const double contactBefore = contact;
        contact = settled + (contact - settled) * stickDecay;
        const double minContact = -stickBase;
        if ((contact - minContact) * stickLimit < 0.0)
            contact = minContact; // the string is moving ahead of the pick
        force = stickBase + contact;
        const bool slips = math::Abs(contact) >= math::Abs(stickLimit);
        if (slips || --stickRemaining == 0)
        {
            stickRemaining = 0;
            force = stickBase + (slips ? stickLimit : contact);
            startRelease(force, stickBase, stickRelease);
            // Solve the same exponential for the crossing. A pad
            // starting at its limit has already spent the whole sample
            // peeling off. In either case read the release here, or
            // a short stroke sits at peak force for an extra sample.
            if (slips && contactBefore == stickLimit)
            {
                releasePosition = 1;
                sampleRelease = true;
            }
            else if (slips && settled != stickLimit)
            {
                const double ratio = (contactBefore - settled) / (stickLimit - settled);
                if (ratio > 1.0)
                    releaseLead = clamp(1.0 - (twoZ / g) * math::Log(ratio), 0.0, 1.0);
                sampleRelease = releaseLead > 0.0 && stickRelease > 0.0;
            }
        }
    }
    else if (releasePosition < releaseLength)
    {
        ++releasePosition;
        sampleRelease = true;
    }
    if (sampleRelease)
    {
        // The bent tip lets go as a spring does from rest: its force falls
        // as the cosine of a quarter period and reaches nothing at full
        // speed, so the string leaves it at a corner, and that corner is
        // the attack's top octave. A Strat recorded direct (IDMT-SMT-Guitar
        // dataset 1, neck pickup, 78 notes, the first 50 ms, rendered at
        // 88.2 kHz) holds 2 to 5 kHz within 2.0 dB of this law and of a
        // raised cosine over the whole release alike, each with its own
        // fitted time (BasstraPerformer); the raised cosine, smooth at both
        // ends, then leaves 10 to 16 kHz 7 to 16 dB under the recording,
        // this one 1 to 6. Over 10 to 260 ms the recording's B and high E
        // hold 16 kHz 63 to 65 dB under their strongest band, this law 64
        // to 65, the raised cosine 79; the '62 reference and a clean
        // electric library hold 71 to 79.
        const double u = clamp((releasePosition + releaseLead) * releaseRate, 0.0, 1.0);
        const double pickCurve = 1.0 - math::Cos(0.5 * pi * u);
        const double fleshCurve = 0.5 * (1.0 - math::Cos(pi * u));
        double shape = (1.0 - activeFleshShape) * pickCurve + activeFleshShape * fleshCurve;
        if (stickRelease > 0.0 && activeWrapScrape > 0.0)
        {
            // Keep the plectrum edge snap and wound wrap-ridge scrape in the
            // physical 2.5–5.5 kHz band with constant transient energy when
            // palm-bracing stretches a wound-string release past ~0.75 ms,
            // while staying proportional to u on unmuted and plain-string strokes.
            const double palmStretch = spec->wrapMetres > 0.0
                ? clamp(stickRelease / pickScrapeRefSeconds, 1.0, 3.5)
                : 1.0;
            const double clickEnd = pickEdgeClickSpan / palmStretch;
            const double stretchGain = math::Sqrt(palmStretch);
            const double clickScale = activeStringType == StringType::flatwound ? 0.82 : 1.0;
            const double ridgeScale = activeStringType == StringType::flatwound ? flatwoundRidgeScale : 1.0;
            if (u < clickEnd)
            {
                const double uc = u / clickEnd;
                // sin(2 pi uc) sin(pi uc) integrates to nothing over the
                // click's span, uc 0 to 1: it pushes nothing on average, as
                // the wraps' ripple less its mean below.
                shape += activeWrapScrape * clickScale * pickEdgeClickDepth * stretchGain
                    * math::Sin(2.0 * pi * uc) * math::Sin(pi * uc);
            }
            if (spec->wrapMetres > 0.0)
            {
                // releaseWraps and its mean, from startRelease.
                shape += activeWrapScrape * ridgeScale * pickWrapDepth * stretchGain * math::Sin(pi * u)
                    * (math::Sin(2.0 * pi * releaseWraps * u * u) - releaseWrapMean);
            }
            else
            {
                shape += activeWrapScrape * pickPlainScrapeDepth * math::Sin(pi * u) * math::Sin(2.0 * pi * 3.0 * u);
            }
        }
        if (stickRelease > 0.0 && activeFleshGrain > 0.0 && spec->wrapMetres > 0.0)
        {
            // A fingertip rolling off a round wound string drags its skin
            // over the wraps it lies across as it goes (fleshSlipMetres),
            // each catching the pad a little: a rounder, darker ripple
            // than the pick's edge (pickWrapDepth), swelling and fading
            // with the pad's release and zero at both its ends.
            const double ridges = fleshSlipMetres / spec->wrapMetres;
            const double swell = math::Sin(pi * u);
            shape += activeFleshGrain * fleshGrainDepth * swell * swell * math::Sin(2.0 * pi * ridges * u);
        }
        force = forceStart + (forceEnd - forceStart) * shape;
    }
    // One-pole DC blocker on the force.
    blockedForce = force - forceHeld + blockCoefficient * blockedForce;
    // Linearity of the blocker: sum each oriented stroke's force changes,
    // then filter them. Turning a new pick cannot reverse the old pick's
    // stored tail, especially when a soft repick follows a hard stroke.
    topBlockedForce = pendingTopForce + topDrive * (force - forceBefore)
        + blockCoefficient * topBlockedForce;
    pendingTopForce = 0.0;
    forceHeld = force;
    if (math::Abs(blockedForce) < 1e-9)
        blockedForce = 0.0;
    if (math::Abs(topBlockedForce) < 1e-9)
        topBlockedForce = 0.0;
    const float v = blockedForce != 0.0
        ? static_cast<float>(blockedForce / (2.0 * characteristicImpedance))
        : 0.0f;
    float thumpVel = 0.0f;
    if (slapThumpRemaining > 0)
    {
        const double u = static_cast<double>(slapThumpLength - slapThumpRemaining + 1)
            / (thumbPulseSeconds * sampleRate);
        if (u < 1.0)
            thumpVel = static_cast<float>(slapThumpAmplitude * math::Sin(pi * u));
        --slapThumpRemaining;
    }
    float polesInject = thumpVel != 0.0f ? v + thumpVel : v;
    float topVelocity = topBlockedForce != 0.0
        ? static_cast<float>(topBlockedForce / (2.0 * characteristicImpedance))
        : 0.0f;
    if (stickRemaining > 0)
    {
        injected[static_cast<size_t>(contactAge & contactMask)] = v;
        ++contactAge;
    }
    if (skinEnvelope > 0.0f)
    {
        // The skin's rough force, half each way as the stroke's own, in the
        // stroke's planes; outside the stroke's own record (injected), as
        // it is no push the stick should feel.
        skinClock += skinStep;
        while (skinClock >= 1.0)
        {
            skinClock -= 1.0;
            skinDraw = skinDrawNext;
            skinDrawNext = shapedSkinDraw();
        }
        const float shaped = skinDraw + static_cast<float>(skinClock) * (skinDrawNext - skinDraw);
        const float rough = skinVelocity * skinEnvelope * skinUnit * shaped;
        polesInject += rough;
        topVelocity += topDrive * rough;
        if (skinHold > 0)
            --skinHold;
        else if ((skinEnvelope *= skinFade) < 1e-4f)
            skinEnvelope = 0.0f;
    }
    // The stroke drives both planes as hard, the top in its own sense;
    // BasstraEngine weighs what the pickup hears of each.
    auto injectPick = [&](Plane& plane, float val) noexcept {
        if (!usePickAperture)
        {
            pick.Inject(plane.right, plane.left, write, write + leftOffset, val);
            return;
        }
        for (int k = 0; k < pickSpreadCount; ++k)
            pickSpread[static_cast<size_t>(k)].Inject(
                plane.right, plane.left, write, write + leftOffset,
                pickSpreadWeight[static_cast<size_t>(k)] * val);
    };
    if (polesInject != 0.0f)
        injectPick(poles, polesInject);
    if (topVelocity != 0.0f)
        injectPick(top, topVelocity);
    if (fingerActive)
    {
        // The finger presses mostly toward the poles and stirs a smaller share
        // along the top as it slides across the wraps and skin. This contact
        // has a fixed direction of its own; the picking hand's latest tilt
        // cannot turn the fretting hand's ongoing force.
        const float u = static_cast<float>(fingerForce() / (2.0 * characteristicImpedance));
        if (u != 0.0f)
        {
            fingerTap.Inject(poles.right, poles.left, write, write + leftOffset, u);
            fingerTap.Inject(top.right, top.left, write, write + leftOffset, 0.35f * u);
        }
    }

    if (fretObstacle.Enabled())
    {
        // The waves arriving at the crown give the string's free velocity
        // there, v, and UnilateralFretObstacle integrates displacement and
        // solves the passive Hunt-Crossley contact in rail coordinates.
        const size_t r = static_cast<size_t>((write - obstaclePosition) & railMask);
        const size_t l = static_cast<size_t>((write + leftOffset + obstaclePosition) & railMask);
        const size_t r1 = static_cast<size_t>((write - obstaclePosition - 1) & railMask);
        const size_t l1 = static_cast<size_t>((write + leftOffset + obstaclePosition + 1) & railMask);
        const double w1 = obstacleFraction, w0 = 1.0 - w1;
        const double v = w0 * static_cast<double>(poles.right[r] + poles.left[l])
            + w1 * static_cast<double>(poles.right[r1] + poles.left[l1])
            - 2.0 * w0 * w1 * fretObstacle.Echo();
        const double dt = fretObstacle.SamplePeriod();
        const double leak = fretObstacle.LeakCoefficient();
        // A pressing finger takes the string's end down onto its fret
        // (press): the string then rests on the line from that crown to the
        // saddle, which the clearance is measured from, so what its travel
        // moves the crown's point is not a swing toward the frets.
        pressLine = pressLine * leak + static_cast<double>(fretMotion) * dt * obstacleLineShare;
        if (impactWindow > 0)
        {
            // The hook pulls away from the board. Start the collision
            // decay when the string crosses its rest line on the way
            // back, or the effective gap opens before a low E returns.
            --impactWindow;
            if (fretObstacle.Displacement() + obstaclePluckDisp >= pressLine || impactWindow == 0)
                returningPop = false;
        }
        obstaclePluckDisp *= leak;
        // A held palm or touch constrains motion toward the board.
        // Leave the fret clear on these strokes, including a hard low
        // B. A slap or pop supplies its own impact clearance below.
        double clearanceScale = 1.0 + 8.0 * attackMix;
        double stiffnessBoost = 0.0;
        if (slapImpactEnv > 0.0)
        {
            clearanceScale = math::Max(0.05, 1.0 + (slapFretClearanceScale - 1.0) * slapImpactEnv);
            const double l3 = obstacleLever * obstacleLever * obstacleLever;
            stiffnessBoost = slapFretStiffnessBoost * slapImpactEnv * l3;
            if (!returningPop)
                slapImpactEnv *= slapImpactDecay;
            if (slapImpactEnv < 1e-6)
            {
                slapImpactEnv = 0.0;
                slapFretStiffnessBoost = 0.0;
                slapFretClearanceScale = 1.0;
            }
        }
        const bool wasInContact = fretObstacle.InContact();
        const float dv = static_cast<float>(
            fretObstacle.Step(v, clearanceScale, stiffnessBoost, pressLine - obstaclePluckDisp));
        if (dv != 0.0f)
        {
            if (impactWindow > 0 && (armedMid > 0.0 || armedHigh > 0.0))
                startClack(wasInContact ? 0.0 : fretObstacle.LastTouchSeconds());
            if (clack.remaining > 0 && clack.time < 1.0 / clackMidHz)
            {
                // Impulse divided by 2Z is the displacement the fret
                // prevented. Use a fixed nominal cycle as the force window,
                // independent of the pitch of the emitted packet.
                // This is shorter than its flight to either pickup.
                // A grazing touch excites a proportionally weaker packet.
                const double span = math::Min(dt, 1.0 / clackMidHz - clack.time);
                clackDepth -= obstacleLever * dv * span;
                // Half response at 0.1 mm, an estimate checked over
                // the soft-to-hard pop sweep (Docs/validation).
                clack.scale = clackDepth / (clackDepth + 0.0001);
            }
            const float near = static_cast<float>(w0) * dv, far = static_cast<float>(w1) * dv;
            poles.right[r] += near;
            poles.left[l] += near;
            poles.right[r1] += far;
            poles.left[l1] += far;
        }
    }

    if (dampers[0].absorption != 0.0f || dampers[1].absorption != 0.0f
        || dampers[0].absorptionRamp > 0 || dampers[1].absorptionRamp > 0)
    {
        for (Damper& d : dampers)
        {
            d.Advance();
            d.Scatter(write, write + leftOffset, poles.right, poles.left, top.right, top.left);
        }
    }

    readCoils(taps, coilPickOverlap, activeTaps, polesInject, topVelocity, towardPoles, alongTop);
    if (clack.remaining > 0)
        readClack(clack, towardPoles);
    if (previousClack.remaining > 0)
        readClack(previousClack, towardPoles);
    if (readingFormer)
        readCoils(formerTaps, formerPickOverlap, formerActiveTaps, polesInject, topVelocity, formerPoles, formerTop);
    write = (write + 1) & railMask;
}

BASSTRA_FORCE_INLINE void BassString::readPickupPair(const LoopTap& tap, float& towardPoles,
                                                      float& alongTop) const noexcept
{
    if (tap.wide)
    {
        const auto sample = [&](const Tap& t) {
            const int r = (write - t.base) & railMask;
            const int l = (write + leftOffset + t.base) & railMask;
            const Float2 w0 = Float2::Splat(t.weight[0]);
            const Float2 w1 = Float2::Splat(t.weight[1]);
            if (r >= 3 && l <= railMask - 3)
            {
                const float* const pr = poles.right.data() + r;
                const float* const tr = top.right.data() + r;
                const float* const pl = poles.left.data() + l;
                const float* const tl = top.left.data() + l;
                const auto right = [&](int i) { return Float2::Of(pr[-i], tr[-i]); };
                const auto left = [&](int i) { return Float2::Of(pl[i], tl[i]); };
                Float2 y = math::MulAdd(w1 * right(1), w0, right(0));
                Float2 z = math::MulAdd(w1 * left(1), w0, left(0));
                for (int i = 2; i < 4; ++i)
                {
                    const Float2 weight = Float2::Splat(t.weight[i]);
                    y = math::MulAdd(y, weight, right(i));
                    z = math::MulAdd(z, weight, left(i));
                }
                return y + z;
            }
            const auto right = [&](int i) {
                const size_t j = static_cast<size_t>((r - i) & railMask);
                return Float2::Of(poles.right[j], top.right[j]);
            };
            const auto left = [&](int i) {
                const size_t j = static_cast<size_t>((l + i) & railMask);
                return Float2::Of(poles.left[j], top.left[j]);
            };
            Float2 y = math::MulAdd(w1 * right(1), w0, right(0));
            Float2 z = math::MulAdd(w1 * left(1), w0, left(0));
            for (int i = 2; i < 4; ++i)
            {
                const Float2 weight = Float2::Splat(t.weight[i]);
                y = math::MulAdd(y, weight, right(i));
                z = math::MulAdd(z, weight, left(i));
            }
            return y + z;
        };
        const Float2 total = Float2::Splat(0.5f) * sample(tap.center)
            + Float2::Splat(0.25f) * (sample(tap.near) + sample(tap.far));
        towardPoles = total[0];
        alongTop = total[1];
        return;
    }
    const auto total = tap.ReadPair(write, write + leftOffset,
                                    poles.right, poles.left, top.right, top.left);
    towardPoles = total[0];
    alongTop = total[1];
}

BASSTRA_FORCE_INLINE void BassString::readCoils(const std::array<LoopTap, tapCount>& set,
                                                 const std::array<float, tapCount>& overlaps,
                                                 int count, float polesInject, float topVelocity,
                                                 std::array<float, tapCount>& towardPoles,
                                                 std::array<float, tapCount>& alongTop) const noexcept
{
    for (int k = 0; k < count; ++k)
    {
        const size_t idx = static_cast<size_t>(k);
        readPickupPair(set[idx], towardPoles[idx], alongTop[idx]);
        const float overlap = overlaps[idx];
        if (overlap != 0.0f)
        {
            towardPoles[idx] -= overlap * polesInject;
            alongTop[idx] -= overlap * topVelocity;
        }
    }
}

} // namespace basstra
