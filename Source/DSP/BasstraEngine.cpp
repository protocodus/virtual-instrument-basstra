#include "BasstraEngine.h"

#include "ProtocodusDSP/Math/Builtins.h"
#include "ProtocodusDSP/Math/FastMath.h"

#include <array>
#include <climits>

namespace basstra
{
namespace
{
namespace math = protocodus::dsp::math;
constexpr double pi = math::kPi;

double sanitizeClamped(double value, double low, double high, double fallback) noexcept
{
    return math::IsFinite(value) ? math::Clamp(value, low, high) : fallback;
}

double sanitizeSampleRate(double rate) noexcept
{
    if (!math::IsFinite(rate) || rate <= 0.0)
        return 44100.0;
    return math::Clamp(rate, 8000.0, 384000.0);
}

// The split coil's halves, centred under their strings at their distances
// from the saddle: the E and A half 149 mm and the D and G half 124 mm. On
// three Fender Precisions (a 1972, a 2011 Road Worn and a Cowpoke, measured
// from the middle of the 12th fret by bassic.de's members: agschaid's
// pickup-position-db) the halves sit 28.0 to 28.4 cm and 30.7 to 31.1 cm
// from it, which on 34 in (43.18 cm from the 12th fret to the bridge) is
// 14.8 to 15.2 and 12.1 to 12.5 cm.
constexpr double bassHalfMetres = 0.149;
constexpr double trebleHalfMetres = 0.124;
// The J's coils, centred under every string at their distance from the
// saddle (the coils lie square to the strings): the same database's Jazz
// basses put the neck coil 27.7 to 28.0 cm and the bridge coil 36.6 to
// 36.8 cm from the 12th fret (a Fender Japan '62 reissue 27.7 and 36.8, a
// 34 in build to it 28.0 and 36.6), and TalkBass's measure of a '62
// reissue puts the bridge coil's poles 14.5 in (36.8 cm) from it: on 34 in,
// 15.5 and 6.4 cm from the saddle, the 1960s bridge place (the 1970s moved
// it about 1 cm nearer the bridge).
constexpr double jNeckMetres = 0.155;
constexpr double jBridgeMetres = 0.064;

// Pole-to-string gap, Fender's for its vintage-style Precision: 8/64 in on
// the bass side and 6/64 in on the treble side, measured from the bottom of
// the outer strings to the top of the poles with each held at the last fret
// (Fender's bass setup guide, "Pickup Height Adjustment"), and taken as one
// gap per string between them. Held at any lower fret, or open, the string
// runs higher over the coil (BasstraEngine::updateCoilGeometry).
constexpr double gapSetFret = 20.0;
constexpr double gapBassMetres = 8.0 / 64.0 * 0.0254;
constexpr double gapTrebleMetres = 6.0 / 64.0 * 0.0254;

// Sensitivity against the gap: the slope of the flux law Novak et al. fitted
// to a measured Seymour Duncan SSL-5 Strat single coil ("Experimental study
// of guitar pickup nonlinearity", DAFx-18, Eq. 6: equivalent length
// 12.98 mm, radius 2.77 mm). The flux falls off with the distance from the
// string to the poles, so the coil reads the string's velocity times this
// slope at the string's own distance: closer than the gap it reads more,
// farther less, and a big swing comes out uneven, which is the single
// coil's bark. They measured it with the string resting 3 to 10 mm off the
// pole and swinging at 60 to 400 Hz. The Precision's halves carry two poles
// per string of the same 0.195 in Alnico rod; the Strat coil's law stands for
// them as a sibling's (README, Known gaps).
double fluxSlope(double gap) noexcept
{
    constexpr double length = 0.01298, radius = 0.00277;
    const auto term = [](double x) {
        const double base = radius * radius + x * x;
        return (x * x + 3.0 * radius * radius) / (3.0 * base * math::Cbrt(base));
    };
    return term(gap + length) - term(gap);
}

// The string's induced magnetic moment, and so the flux it carries through
// the coil as it moves, grows with the steel in its cross-section; that is
// its mass per length for these nickel-plated steel strings, counting the
// wraps as solid. For the same swing the E then gives 14 dB more than the G.
//
// The absolute coupling depends on the magnet and the turns, which nothing
// here measures, and only the level at the jack depends on it: 1.04 V per m/s
// under the E keeps typical playing aligned at -11.0 VU after cable/aperture
// calibration, not a pickup specification.
constexpr double lowEVoltsPerMetrePerSecond = 1.04;

// Every pole reads its string alike. The balance between the strings is the
// pickup's set gap (Fender's 8/64 in on the bass side, 6/64 on the treble),
// the flux law at that gap and the steel each string carries, with the
// string's own swing for a stroke; no per-string trim stands on top. Until
// 0.6.0 one did, fitted to IDMT-SMT-Bass's bass 3, a Yamaha BB604 whose
// Precision-style coil is not a Precision's and which the P-bass benchmark
// rejects. A Precision recorded direct cannot pin one either: the Zenodo
// 21701071 Precision dataset's two sessions, read as that fit read its bass
// (level below 1.2 kHz 0.5 to 0.75 s after each onset, median over frets 0
// to 12), put the D and G 5.4 and 6.2 dB under the A in one and 0.6 and
// 1.7 dB over it in the other, the player's hand and not the pickup. The
// strings stand within those two sessions' span (BasstraPerformerTests'
// testPoleBalance).

double gapMetres(int stringIndex) noexcept
{
    const double across = stringIndex / static_cast<double>(BassString::stringCount - 1);
    return gapBassMetres + (gapTrebleMetres - gapBassMetres) * across;
}

double steelCoupling(int stringIndex) noexcept
{
    return lowEVoltsPerMetrePerSecond
        * BassString::construction(stringIndex).kilogramsPerMetre
        / BassString::construction(0).kilogramsPerMetre;
}

// How much of the string's swing crosses the coil. A pick moves the string
// mostly along the body, which a pole under it hardly reads, so this share
// of it moves toward the poles. It is fitted to the flux law's own mark on
// a Strat recorded direct (IDMT-SMT-Guitar dataset 1, neck pickup, at the
// 1.88 N its pitch glide gives the ordinary stroke: BasstraPerformer).
// The neck coil sits a quarter of the way along an open string and halfway
// along one stopped at the 12th fret, so a linear coil leaves out the open
// strings' 4th partial and the 12th-fret notes' 2nd; the recording has them
// 21 dB under the 2nd partial and 17 dB under the fundamental and the 3rd,
// on all six strings, where a linear coil leaves 42 and 30. 0.5 brings each
// within 1.1 dB on average over its six notes, in the first 40 ms and at
// 200 ms, and +0.1 dB over all four; 0.4 leaves them 1.9 dB short. It was
// 0.268 while the stroke pushed the string from nothing: with the share the
// pick now holds at rest (BasstraPerformer) that leaves them 5.4 dB short.
// The string rests above the set gap below the last fret (1.8 mm over the
// neck coil open, 1.0 at the 12th: BasstraEngine::updateCoilGeometry), where
// the flux law bends less; 0.58 reads the four marks as 0.5 did with every
// string at the set gap, each within 0.4 dB and their mean within 0.05 (one
// partial picker, Hann windows at 0 and 180 ms, read on model and
// recording alike). A string swinging along the body over a round pole
// also gives second-order flux; the share stands for that too. Which way a
// stroke leans is not measured: a downstroke (positive force) leans toward
// the poles here. The bass takes the guitar's share as a sibling's until a
// bass recorded direct sets its own (README, Known gaps). 0.5.0 lowered it to
// 0.21 without a measurement, under the 0.4 that already leaves the marks
// 1.9 dB short; 0.7.0 restored the fitted 0.58.
constexpr double acrossShare = 0.55;

// The coil reads the string over the effective magnetic field aperture of
// the staggered split-coil pole pair (~6.6 mm along the string, widened from
// the bare 0.195 in rod diameter), read as a raised-cosine window
// (BassString::setTapAperture), smoothing excess >1.2 kHz / >3.5 kHz hash.
constexpr double pickupApertureMetres = 0.26 * 0.0254;

// What the coil hears of the string's swing along the top, against its swing
// toward the poles, the stroke driving both as hard (BassString): the pole
// hears the string's drift sideways much less than its swing toward it (Pate
// et al., JASA 135(5), 2014, on a P-90), and the stroke drives that drift
// more. Fitted to the same Strat recorded direct (IDMT-SMT-Guitar, neck
// pickup, all 78 notes rendered at one stroke, which the beating does not
// depend on) on every partial to 6.5 kHz, read two ways. Over each note's
// first 2 s a partial's level strays from a straight decay 0.88 dB on the
// fundamentals, 0.85 on the 2nd partials and 1.39 on the 3rd to 6th, and
// 1.07, 1.43 and 1.20 dB under 1 kHz, at 1-2 and at 2-4 kHz (medians). From
// 0.15 to 1.6 s after the onset (until it falls within 8 dB of the
// recording's noise, the model read over the same span), its envelope,
// detrended as a quadratic and band-passed to 0.7-15 Hz, beats 0.85 dB at
// 0.5-1 kHz, 1.01 at 1-2, 0.84 at 2-4 and 0.84 at 4-6.5 (RMS, medians), at no
// common rate. 0.15 strays 0.77, 0.91, 1.13, 0.98, 1.29 and 1.50 dB and beats
// 0.82, 1.18, 1.32 and 1.14 dB, a mean |ln| error of 0.18 over the ten; 0.13
// and 0.17 score 0.20 and 0.19. 0.2, fitted to the fundamentals alone, scores
// 0.29: its upper partials beat 1.48 to 1.61 dB at 1.3e-3 of their frequency,
// 4 to 6 Hz high up, a shimmer the recording does not have. No one share
// follows both readings, and above 2 kHz the model still beats more than the
// recording. A share falling as one pole above 1 kHz fits closer (0.16) but
// uncovers the poles plane's top octave, which the top plane's otherwise
// masks: it then decays 1.5 dB apart at 44.1 and 192 kHz (Electry.StratEngine, in Electry).
// Whether a pair starts at its sum or its difference is the stroke's tilt
// (BasstraPerformer). A sibling's, as acrossShare.
constexpr float inPlaneHeard = 0.13f;

// How low the bass is set up over its frets. Fender's factory setup for its
// basses (the bass setup guide: 6/64 in over the 17th fret, a relief of
// 0.012 in) is the action's line (BasstraEngine::actionMetres), which the
// intonation and the fretting finger's landing keep. Set so, the strings met
// no fret at any velocity but the G's 12th fret at 126 and 127 (the P-bass
// benchmark's crown probe, 2026-12-03): a bass that never buzzed, the
// owner's "too clean". A player who digs in has it set lower by ear: a
// luthier lowers each saddle until that string, played at the player's
// attack, first meets the frets, the buzz test. Here each string's saddle
// line stands at setupShare of the factory line's height over the crown
// that stands for the frets past the finger, the neck's relief over it at
// 0.4 mm past a fretted note (Fender's 0.3 mm and a little, the next frets
// sitting nearer the bow's middle) and 0.5 mm over an open string, whose
// swing is the widest: at 0.3 mm the open E and A's fundamental band grew
// only 5.9 and 6.0 dB from velocity 40 to 115 as the row took its energy,
// at 0.5 8.3 on the A (BasstraPerformerTests' testRealism050 asks 7.5).
//
// Until 0.8.0 the finger struck the string and held only 0.4 of its force
// (BasstraPerformer's fingerHeldShare), so it never swung as far as the
// force says (2.9 mm at the finger under 3.6 N on the low E), and the bass
// was set at 0.42 to 0.58 of the factory line to make it touch at velocity
// 63 to 89 (the owner's direction, 2026-12-03: clean to 65, kissed from 75).
// Plucking at its whole force on that action the string choked: the open E
// at 0.8 of the force read -23.5, -23.5 and -23.4 dBFS at velocity 75, 85 and
// 95 as the row took 2.8 to 4.1 dB (the Fable 5.2 review). At 1.15 of the
// factory line the open E's fundamental band grows 9.0 dB from velocity 40
// to 115 (at 1.0, 7.0: no lower without a new row law), and the finger
// first changes 800 Hz to 2.5 kHz or 2.5 to 6 kHz by 1 dB at velocity 110,
// 105 and 115 (open E, A's and D's 5th frets). The kiss from 75 is not kept;
// the row would need a stiffer, less lossy law to bring it back without
// choking the level, which nothing here measures. The G's lighter,
// faster-driven swing meets its 12th fret's crown hardest, and at 1.15 its
// 2.5 to 6 kHz there stepped 7.8 dB in 8 velocities as the row came in. Its
// share of the note's first second (the P-bass benchmark's sample-rate
// sweep's reading, velocity 80 to 127 at 48 kHz) rises at most 6.7, 7.0,
// 6.5, 5.6 and 2.5 dB over 8 velocities with the G's line at 1.15, 1.30,
// 1.38, 1.40 and 1.45 of the factory line: the row comes in at its own
// steepness wherever it meets the string, and only lands under 6 dB when
// the string meets it late. At 1.40 the 12th fret first meets it at velocity
// 120 and the band still grows 4.5 dB from 112 to 127 over 0.3 s
// (BasstraPerformerTests' testCrownOnsetAcrossRates asks 2); at 1.45 only
// 1.6. A gentler onset would need the row's law changed, not its height.
//
// With the finger plucking at its whole force (BasstraPerformer's
// fingerHeldShare), 1.40 let the G's 12th fret's 2.5 to 6 kHz step 6.40 dB
// from velocity 120 to 127 (per 8, band-passed over 0.5 s at 48 kHz, the
// Fable 5.2 review's ladder) and its share of the first second rise 5.95 dB
// over 8 velocities at 192 kHz. At 1.43 they read 4.71 and 4.27 (1.45: 3.40
// and 2.97, 1.48: 1.60 and 1.12, the crown all but gone), and velocity 127
// still brings 2.02 dB of crown over 112 at every rate (1.45: 1.33).
// The shares are a buzz test's, an estimate (README, Known gaps).
constexpr double setupShare[BassString::stringCount] = {1.15, 1.15, 1.15, 1.43};
constexpr double openReliefMetres = 0.0005;
constexpr double frettedReliefMetres = 0.0004;

// The flux law is tabulated over the string's distance from the poles,
// 0 to 12.8 mm, finely enough that interpolating it errs by under 1e-4.
constexpr double fluxStepMetres = 0.00005;

// The displacement under each coil is the integral of the string's velocity
// there, forgetting its drift at 5 Hz, below the slackest string's
// fundamental (31 Hz, the B0 key under the E): 1.3% and 9 degrees off there,
// 0.7% and 7 degrees at the open E.
constexpr double swingLeakHz = 5.0;

// A string's loop reads its fret end between samples, and that read loses
// the top octave on every round trip: at 44.1 kHz the seventh-order Lagrange
// costs the high E 27, 94, 253 and 568 dB/s at 10, 12, 14 and 16 kHz, over
// its own 28 to 30, and less or more from note to note as the read point
// falls. At 88.2 kHz it costs under 7. On a Strat recorded direct
// (IDMT-SMT-Guitar dataset 1, neck pickup, the 39 notes on the plain
// strings) 12 to 16 kHz over 80 to 250 ms stands 68 dB under the notes'
// 150 to 1200 Hz in their first 10 ms; the strings at 44.1 kHz left it 98
// under, at 88.2 kHz 66. The circuit, fed the coils' EMF as straight lines
// between samples (BassCircuit), loses 1.5 to 3.9 dB at 10 to 16 kHz to
// those lines at 44.1 kHz and under 1 at 88.2. So under this rate the
// strings and the circuit run at twice the host's.
// The halfband lowpass back to the host's rate: a Kaiser-windowed sinc,
// flat within 0.003 dB to 19 kHz at a 44.1 kHz host (0.3 dB at 20 kHz) and
// 68 dB down from 25.1 kHz, where anything it lets through folds back above
// 19 kHz. 2x delays the jack by 16 samples (15.5 rounded up); 4x adds the
// second 8-pair halfband for 19 host samples total latency.
constexpr double halfbandBeta = 6.76;

int resolveOversampling(int requested, double hostRate) noexcept
{
    const int clean = requested >= 4 ? 4 : (requested == 2 ? 2 : 1);
    if (clean >= 4 && hostRate <= 96000.0)
        return 4;
    if (clean >= 2 && hostRate <= 192000.0)
        return 2;
    return 1;
}

template<int Pairs>
void designKaiserDecimator(protocodus::dsp::oversampling::KaiserHalfband2xN<Pairs, float, 1>& dec, double beta) noexcept
{
    const double centre = 2.0 * Pairs - 1.0;
    const double i0Beta = math::BesselI0(beta);
    double sum = 0.0;
    std::array<double, Pairs> outerToInner {};
    for (int j = 0; j < Pairs; ++j)
    {
        const double n = 2.0 * j + 1.0;
        const double r = n / centre;
        const double tap = ((j & 1) != 0 ? -1.0 : 1.0) / (pi * n)
            * math::BesselI0(beta * math::Sqrt(1.0 - r * r)) / i0Beta;
        outerToInner[static_cast<size_t>(Pairs - 1 - j)] = tap;
        sum += tap;
    }
    for (double& tap : outerToInner)
        tap *= 0.25 / sum;
    dec.LoadOuterToInnerTaps(outerToInner, 0.5);
    dec.SetQuietBypass(true, 0.0);
}

// Precomputed exact action geometry constants (matching math::Pow / math::Hypot
// in actionMetres and actionStretchMetres to 0 ULP, with zero static-init guards).
constexpr double actionFromNut1 = 0x1.8d11422ea2c46p-5;
constexpr double actionFromNut17 = 0x1.148a04e32f282p-1;
constexpr double actionNutMetres = 0x1.bd018a633a6eap-12;
constexpr double actionSaddleMetres = 0x1.d1bb2d29d7a3ep-9;
constexpr double actionBaseHypotMetres = 0x1.ba2a85a91747bp-1;

} // namespace

double BasstraEngine::coilMetres(int stringIndex) noexcept
{
    return stringIndex < 2 ? bassHalfMetres : trebleHalfMetres;
}

double BasstraEngine::coilMetres(int stringIndex, int coil, BassCircuit::Bass bass) noexcept
{
    if (bass == BassCircuit::Bass::j)
        return coil == 1 ? jBridgeMetres : jNeckMetres;
    return coilMetres(stringIndex);
}

void BasstraEngine::placeCoils() noexcept
{
    const BassCircuit::Bass bass = circuit.controls().bass;
    activeCoils = coilsOf(bass);
    for (int s = 0; s < stringCount; ++s)
    {
        BassString& string = strings[static_cast<size_t>(s)];
        std::array<double, coilCount> at {};
        for (int c = 0; c < coilCount; ++c)
            at[static_cast<size_t>(c)] = coilMetres(s, c < activeCoils ? c : 0, bass);
        string.setActiveTaps(activeCoils);
        string.setTaps(at);
        // What the coils had seen of the string's rest belongs to the old
        // places.
        swing[static_cast<size_t>(s)] = {};
        swingTop[static_cast<size_t>(s)] = {};
        updateCoilGeometry(s);
    }
}

// The bass is set up so its fretted notes play in tune with its open
// strings. The fretting finger sharpens every fretted note by its stretch
// (fretPressMetres, the action's stretch on top), the stiffer cores most.
// Setting the saddle back lengthens every fretted string by the same
// distance, flattening the high frets most; moving the nut toward the bridge
// (a compensated nut) shortens only the open string, which is then tuned back
// up to pitch. The two together put every fret in tune where the saddle
// alone, set at the 12th fret as Fender's setup does it, leaves the low frets
// as sharp as before (Varieschi and Gower, "Intonation and compensation of
// fretted string instruments", Am. J. Phys. 78(1), 2010). Both are fitted
// here to this finger's stretch, least squares over the 20 frets: a fretted
// note's pitch over the open string's is openMetres / (L 2^(-n/12) + setback)
// times the root of its tension ratio, which is linear in openMetres and
// setback once the tempered ratio is asked of it (BasstraEngineTests'
// testIntonation). The strings take the setup's lengths: the coil and the
// fingers are placed from each string's own saddle (BassString::fretMetres).
// The owner asked Electry's guitar to be in tune (Electry's
// Docs/decisions.md), and the bass follows it.
std::pair<double, double> BasstraEngine::intonation(int stringIndex) noexcept
{
    constexpr int frets = 20;
    const double length = BassString::scaleMetres;
    double n = 0.0, sw = 0.0, sww = 0.0, sy = 0.0, swy = 0.0;
    for (int fret = 1; fret <= frets; ++fret)
    {
        BassBridge alone;
        alone.setPress(stringIndex, fretPressMetres + actionStretchMetres(fret));
        const double sharp = math::Sqrt(alone.tensionRatio(stringIndex));
        // openMetres - setback * w = y puts this fret on its tempered pitch.
        const double w = math::Pow(2.0, fret / 12.0) / sharp;
        const double y = length / sharp;
        n += 1.0;
        sw += w;
        sww += w * w;
        sy += y;
        swy += w * y;
    }
    const double det = n * sww - sw * sw;
    const double openMetres = (sy * sww - sw * swy) / det;
    const double setback = (sw * sy - n * swy) / det;
    return {openMetres, setback};
}

// The player tunes each open string with a tuner at an ordinary stroke and
// reads it once the attack has passed. A string swinging that hard is
// stretched and reads sharp of its pitch at rest (BassString::setTuning),
// and the neck it couples to pulls its loop a little further, so each string
// sits that much flat at rest: every open string at the ordinary stroke reads
// within 0.3 cents of its pitch over 0.4 to 0.8 s (BasstraPerformerTests'
// testTunedAtTheOrdinaryStroke, which measured these). 0.8.0 re-read them
// from 2.20, 1.22, 1.01 and 1.57 cents: the stiffer neck (BassString.cpp)
// pulls the open strings' loops less at the nut. Then again from 1.37, 0.95,
// 0.87 and 1.09: a finger holding the whole force before it lets go
// (BasstraPerformer's fingerHeldShare) swings the string further than the
// strike it replaced, and at the old rest the open strings read 1.78, 0.98,
// 0.58 and 0.54 cents sharp. 0.9.0 re-read them from 3.15, 1.93, 1.45 and
// 1.63: the low E's fundamental decays four times as fast (BassString.cpp,
// t60Fundamental), so less of its swing is left to stretch it over 0.4 to
// 0.8 s, and the fingers reaching toward the neck at the ordinary stroke
// (BasstraPerformer.cpp, fingerReach) swing every string a little further;
// at the old rest the open strings read -0.81, +0.16, +0.09 and +0.09 cents.
// 3.5.0 re-read them from 2.34, 2.09, 1.54 and 1.72: the neck as measured
// (BassString.cpp, BassNeck) takes less of the open E, whose fundamental at
// velocity 80 falls 5.8 dB/s where it fell 8.0, so more of its swing is left
// to stretch it; at the old rest the open strings read +0.33, -0.09, +0.04
// and +0.07 cents. 3.6.0 re-read the E from 2.67: its own fundamental
// rings 52 s again (BassString.cpp, t60Fundamental), so more of its swing is
// left to stretch it, and at the old rest it read +1.35 cents.
double BasstraEngine::restPitch(int stringIndex) noexcept
{
    constexpr double flatCents[stringCount] = {4.02, 2.00, 1.58, 1.79};
    return math::Pow(2.0, -flatCents[stringIndex < 0 ? 0 : stringIndex % stringCount] / 1200.0);
}

void BasstraEngine::setOversampling(int factor) noexcept
{
    const int clean = factor >= 4 ? 4 : (factor == 2 ? 2 : 1);
    requestedOversampling = clean;
    if (resolveOversampling(clean, hostSampleRate) == oversampling)
        return;
    const BassCircuit::Controls savedControls = circuit.controls();
    const double savedAge = stringAge();
    prepare(hostSampleRate);
    setControls(savedControls);
    if (savedAge != 0.0)
        setStringAge(savedAge);
}

void BasstraEngine::prepare(double sampleRate) noexcept
{
    hostSampleRate = sanitizeSampleRate(sampleRate);
    oversampling = resolveOversampling(requestedOversampling, hostSampleRate);
    // The strings, the coil under them and the circuit run at this rate.
    stringRate = hostSampleRate * oversampling;
    activeCoils = coilsOf(circuit.controls().bass);
    for (int s = 0; s < stringCount; ++s)
    {
        BassString& string = strings[static_cast<size_t>(s)];
        const auto [openMetres, setback] = intonation(s);
        string.setIntonation(openMetres, setback);
        string.setRestPitch(restPitch(s) * masterTune);
        string.prepare(stringRate, s, controlPeriod * oversampling);
        string.setTapAperture(pickupApertureMetres);
        string.setActiveTaps(activeCoils);
        std::array<double, coilCount> at {};
        for (int c = 0; c < coilCount; ++c)
            at[static_cast<size_t>(c)] = coilMetres(s, c < activeCoils ? c : 0, circuit.controls().bass);
        string.setTaps(at);
        gapSetSpeaking[static_cast<size_t>(s)] = string.fretMetres(gapSetFret);
        steel[static_cast<size_t>(s)] = static_cast<float>(steelCoupling(s));
        // Two loops of the open string slackened to a quarter of its
        // tension, the longest the string can be.
        quietLimit[static_cast<size_t>(s)] = static_cast<int>(
            4.0 * stringRate / BassString::construction(s).openHz);
        pending[static_cast<size_t>(s)] = Pending {};
    }
    for (int i = 0; i < fluxTableSize; ++i)
        fluxTable[static_cast<size_t>(i)] = static_cast<float>(
            fluxSlope(i * fluxStepMetres) / fluxSlope(gapBassMetres));
    swingLeak = static_cast<float>(1.0 - 2.0 * pi * swingLeakHz / stringRate);
    swingSteps = static_cast<float>(acrossShare / (stringRate * fluxStepMetres));
    fixedBridge = BassBridge {};
    bridgeMoved = false;
    // Nothing stands between the circuit and the jack. A solid body does not
    // filter what the coil reads: the string's motion over the poles is all
    // the pickup hears, and what the body and neck take from that motion is
    // already in the strings' decay and the neck (BassNeck). 0.5.0 put a
    // +3.2 dB shelf under 360 Hz here, a fixed tone curve no measurement
    // named; 0.7.0 took it out.
    circuit.prepare(stringRate);
    neck.prepare(stringRate);
    for (int s = 0; s < stringCount; ++s)
        placeOnNeck(s);
    designKaiserDecimator<halfbandPairs>(decimator, halfbandBeta);
    designKaiserDecimator<secondStagePairs>(decimator2, halfbandBeta);
    reset();
}

void BasstraEngine::reset() noexcept
{
    for (int s = 0; s < stringCount; ++s)
    {
        strings[static_cast<size_t>(s)].reset();
        strings[static_cast<size_t>(s)].setTuning(pending[static_cast<size_t>(s)].fret,
                                                  fixedBridge.tensionRatio(s));
        quietSamples[static_cast<size_t>(s)] = quietLimit[static_cast<size_t>(s)];
        resting[static_cast<size_t>(s)] = true;
        swing[static_cast<size_t>(s)] = {};
        swingTop[static_cast<size_t>(s)] = {};
        // reset clears motion, not the held fret and bend. Keep the pickup
        // geometry consistent with the bridge's retained tension. A reset
        // also clears a lift, so the neck carries that string again.
        updateCoilGeometry(s);
        placeOnNeck(s);
    }
    neck.reset();
    circuit.reset();
    decimator.Reset();
    decimator2.Reset();
    phase = 0;
}

void BasstraEngine::setControls(const BassCircuit::Controls& controls) noexcept
{
    const BassCircuit::Bass before = circuit.controls().bass;
    circuit.setControls(controls);
    if (circuit.controls().bass != before)
        placeCoils();
}

void BasstraEngine::placeOnNeck(int stringIndex) noexcept
{
    const BassString& string = strings[static_cast<size_t>(stringIndex)];
    neck.place(stringIndex, pending[static_cast<size_t>(stringIndex)].fret,
               string.onFret() ? string.impedance() : 0.0);
}

// Fretting stretches the string: the finger pushes it past the fret's crown
// toward the board, and its tension rises by its axial stiffness times the
// stretch (BassBridge). Electry fitted one stretch for every string and fret
// of a Strat to the intonation of two IDMT-SMT-Guitar sessions (192 fretted
// notes against their open strings): 25.3 um once the action's own stretch
// is taken off, the finger about 0.8 mm past the crown 10 mm behind the fret.
// That span's stretch, d^2 / 2a, is the finger's depth and place and not the
// string's, so the bass takes it as a sibling's (README, Known gaps): on its
// cores it sharpens the E 6.8 cents, the A 5.1, the D 4.1 and the G 3.6.
//
// On top of it the string comes down from its straight line onto the crown
// (actionStretchMetres): 3.9 um at the 1st fret, 9.2 at the 12th and 17.7 at
// the 20th under the action below.
const double BasstraEngine::fretPressMetres = 25.3e-6;

// The string's height over each fret's crown: 6/64 in at the 17th fret on
// both sides, Fender's for its basses (Fender's bass setup guide),
// and 0.6 mm over the 1st, an estimate for a bass's nut: a guitar's is cut to
// leave about 0.5 mm, and the bass's thicker strings and wider swing ask a
// little more (README, Known gaps). Between them, and on to the nut and the
// saddle, the height grows along the string; the neck's relief is left out.
double BasstraEngine::actionMetres(double fret) noexcept
{
    if (fret == 0.0)
        return actionNutMetres;
    if (fret >= 1.0e8)
        return actionSaddleMetres;
    constexpr double atFirst = 0.0006, atSeventeenth = 6.0 / 64.0 * 0.0254;
    const double fromNut = BassString::scaleMetres * (1.0 - math::Pow(2.0, -fret / 12.0));
    return atFirst + (atSeventeenth - atFirst) * (fromNut - actionFromNut1)
        / (actionFromNut17 - actionFromNut1);
}

double BasstraEngine::actionStretchMetres(double fret) noexcept
{
    if (fret <= 0.0)
        return 0.0;
    const double length = BassString::scaleMetres;
    const double toFret = length * (1.0 - math::Pow(2.0, -fret / 12.0));
    return math::Hypot(toFret, actionNutMetres)
        + math::Hypot(length - toFret, actionSaddleMetres)
        - actionBaseHypotMetres;
}

void BasstraEngine::setFret(int stringIndex, double fret, bool glide) noexcept
{
    if (stringIndex < 0 || stringIndex >= stringCount)
        return;
    // The string, pickup gap, bridge and neck must all see the same fret.
    fret = sanitizeClamped(fret, -12.0, 36.0, 0.0);
    Pending& p = pending[static_cast<size_t>(stringIndex)];
    if (fret != 0.0 || glide)
        strings[static_cast<size_t>(stringIndex)].setFingerEnd(0.0);
    p.fret = fret;
    const double press = fret > 0.0 ? fretPressMetres + actionStretchMetres(fret) : 0.0;
    if (press != fixedBridge.pressMetres(stringIndex))
        fixedBridge.setPress(stringIndex, press);
    if (glide)
    {
        p.glide = true;
        p.changed = true;
        return;
    }
    p.changed = false;
    p.glide = false;
    strings[static_cast<size_t>(stringIndex)].setTuning(
        fret, fixedBridge.tensionRatio(stringIndex));
    updateCoilGeometry(stringIndex);
    placeOnNeck(stringIndex);
}

void BasstraEngine::setExtraFretPress(int stringIndex, double metres) noexcept
{
    if (stringIndex < 0 || stringIndex >= stringCount)
        return;
    Pending& p = pending[static_cast<size_t>(stringIndex)];
    if (p.fret <= 0.0)
        return;
    const double stretch = fretPressMetres + actionStretchMetres(p.fret) + metres;
    if (stretch != fixedBridge.pressMetres(stringIndex))
    {
        fixedBridge.setPress(stringIndex, stretch);
        p.changed = true;
    }
}

void BasstraEngine::rub(int stringIndex, double metresFromBridge, double speed,
                      double newtons) noexcept
{
    if (stringIndex < 0 || stringIndex >= stringCount)
        return;
    BassString& string = strings[static_cast<size_t>(stringIndex)];
    if (!math::IsFinite(metresFromBridge) || !math::IsFinite(speed) || !math::IsFinite(newtons))
        return;
    if (speed == 0.0 && !string.isRubbing())
        return;
    string.rub(metresFromBridge, speed, newtons);
    quietSamples[static_cast<size_t>(stringIndex)] = 0;
}

void BasstraEngine::press(int stringIndex, double fret, double depthMetres, double seconds,
                        double landingScale) noexcept
{
    if (stringIndex < 0 || stringIndex >= stringCount)
        return;
    if (!math::IsFinite(fret) || !math::IsFinite(depthMetres) || !math::IsFinite(seconds)
        || !math::IsFinite(landingScale)
        || math::Abs(seconds * stringRate) >= INT_MAX)
        return;
    setFret(stringIndex, fret);
    strings[static_cast<size_t>(stringIndex)].press(depthMetres, seconds, landingScale);
    quietSamples[static_cast<size_t>(stringIndex)] = 0;
}

void BasstraEngine::liftFromFret(int stringIndex, double kilogramsPerSecond, double chatterMetres,
                                 double chatterSeconds) noexcept
{
    if (stringIndex < 0 || stringIndex >= stringCount)
        return;
    if (!math::IsFinite(kilogramsPerSecond) || !math::IsFinite(chatterMetres)
        || !math::IsFinite(chatterSeconds) || chatterSeconds * stringRate >= INT_MAX)
        return;
    strings[static_cast<size_t>(stringIndex)].setFingerEnd(kilogramsPerSecond, chatterMetres, chatterSeconds);
    if (kilogramsPerSecond > 0.0 && fixedBridge.pressMetres(stringIndex) > 0.0)
    {
        fixedBridge.setPress(stringIndex, 0.0);
        pending[static_cast<size_t>(stringIndex)].changed = true;
    }
    placeOnNeck(stringIndex);
}

void BasstraEngine::setMasterTune(double pitchRatio) noexcept
{
    // Clamp finite master tuning within +/- 2 octaves; fall back to concert on non-finite.
    pitchRatio = math::IsFinite(pitchRatio) ? math::Clamp(pitchRatio, 0.25, 4.0) : 1.0;
    if (pitchRatio == masterTune)
        return;
    masterTune = pitchRatio;
    for (int s = 0; s < stringCount; ++s)
        strings[static_cast<size_t>(s)].setRestPitch(restPitch(s) * masterTune);
    bridgeMoved = true; // restates every string's tuning
}

void BasstraEngine::setStringAge(double age) noexcept
{
    const double safe = math::IsFinite(age) ? math::Clamp(age, 0.0, 1.0) : 0.0;
    if (safe == strings[0].stringAge())
        return;
    for (BassString& string : strings)
        string.setStringAge(safe);
    bridgeMoved = true; // restates every string's tuning, which redesigns its loss
}

void BasstraEngine::setBend(int stringIndex, double pitchRatio) noexcept
{
    if (stringIndex < 0 || stringIndex >= stringCount)
        return;
    pitchRatio = sanitizeClamped(pitchRatio, 1.0, 4.0, 1.0);
    fixedBridge.setBend(stringIndex, pitchRatio);
    pending[static_cast<size_t>(stringIndex)].changed = true;
    updateCoilGeometry(stringIndex);
}

void BasstraEngine::updateCoilGeometry(int stringIndex) noexcept
{
    // A finger bend pulls the string sideways across the fretboard and over
    // the poles; how far for a given bend is Electry's estimate for its
    // guitar, which the bass keeps (README, Known gaps).
    const double r = fixedBridge.bendRatio(stringIndex);
    const double lateralMetres = 0.0022 * math::Sqrt(math::Min(r * r - 1.0, 1.0));
    const double fret = pending[static_cast<size_t>(stringIndex)].fret;
    const double speaking = fretMetres(stringIndex, fret);
    // The string runs straight from the saddle to the crown of the fret that
    // stops it, or to the nut, at the action's heights (actionMetres); the
    // gap is set with it held at the last fret, where it passes lowest over
    // the coil. Open, it stands 1.4 mm higher over the E and A half and
    // 1.2 mm over the D and G half, which the flux law reads 4.0 and 3.6 dB
    // quieter; at the 12th fret 0.7 and 0.6 mm, 2.1 and 1.9 dB. Electry
    // checked the same geometry against Strats recorded direct, whose notes
    // climb the neck so.
    const double saddle = actionSaddleMetres;
    const double end = fret > 0.0 ? 0.0 : actionNutMetres;
    const double setSpeaking = gapSetSpeaking[static_cast<size_t>(stringIndex)];
    for (int c = 0; c < activeCoils; ++c)
    {
        const double x = coilMetres(stringIndex, c, circuit.controls().bass);
        const double share = speaking > 0.0 ? math::Min(x / speaking, 1.0) : 0.0;
        constexpr float invPoleSteps = 1.0f / 80.0f;
        const float bend = static_cast<float>(lateralMetres * share / fluxStepMetres);
        bendOffset[static_cast<size_t>(stringIndex)][static_cast<size_t>(c)]
            = 0.5f * bend * bend * invPoleSteps;
        const double raised = fret >= gapSetFret ? 0.0
            : (end - saddle) * share + saddle * math::Min(x / setSpeaking, 1.0);
        gapSteps[static_cast<size_t>(stringIndex)][static_cast<size_t>(c)]
            = static_cast<float>((gapMetres(stringIndex) + raised) / fluxStepMetres);
    }
    if (fret >= 19.0)
    {
        strings[static_cast<size_t>(stringIndex)].setFretObstacle(0.272, 0.0);
    }
    else
    {
        const double obsFret = fret <= 15.0 ? 20.0 : math::Min(20.0, fret + 2.0);
        const double obsMetres = fretMetres(stringIndex, obsFret);
        const double relief = fret <= 0.0 ? openReliefMetres : frettedReliefMetres;
        // A fretted string runs straight from the crown that stops it
        // (`speaking` from the saddle, at the crowns' height) up to the
        // saddle, so over a crown obsMetres from the saddle it stands
        // saddle (speaking - obsMetres) / speaking above it: least just past
        // the fretting finger, most toward the saddle, as the open string's
        // actionMetres does from the nut. Until 0.7.0 this read
        // saddle obsMetres / speaking, the line turned end for end, which
        // gave the high frets the room the low frets should have had.
        const double line = fret <= 0.0 ? actionMetres(obsFret) : saddle * (speaking - obsMetres) / speaking;
        const double clearance = setupShare[stringIndex] * line + relief;
        strings[static_cast<size_t>(stringIndex)].setFretObstacle(obsMetres, clearance);
    }
}

void BasstraEngine::setDamper(int stringIndex, int damper, double metresFromBridge,
                            double kilogramsPerSecond, double widthMetres) noexcept
{
    if (stringIndex < 0 || stringIndex >= stringCount)
        return;
    strings[static_cast<size_t>(stringIndex)].setDamper(damper, metresFromBridge,
                                                        kilogramsPerSecond, widthMetres);
}

void BasstraEngine::pluck(int stringIndex, double forceNewtons, double metresFromBridge,
                        double releaseSeconds, double strokeMetresPerSecond,
                        bool opposedPlanes, double heldShare,
                        double contactStiffnessNewtonsPerMetre,
                        double wrapScrapeScale,
                        double contactWidthMetres,
                        double fleshShape,
                        double fleshGrainScale,
                        const BassString::SlapPopParams& slapPop,
                        double skinNewtons,
                        double skinFollowSeconds,
                        std::uint32_t skinSeed) noexcept
{
    if (stringIndex < 0 || stringIndex >= stringCount)
        return;
    // Reject a malformed stroke before it can finish a lift, move a
    // pickup's displacement observer or inject a non-finite travelling wave
    // through the shared neck. A bad jack sample is too late to catch it.
    BassString& string = strings[static_cast<size_t>(stringIndex)];
    if (!string.acceptsPluck(forceNewtons, metresFromBridge, releaseSeconds, strokeMetresPerSecond,
                             heldShare, contactStiffnessNewtonsPerMetre, wrapScrapeScale, contactWidthMetres,
                             fleshShape, fleshGrainScale, slapPop, skinNewtons, skinFollowSeconds))
        return;
    if (string.isJoiningOpen())
    {
        string.finishOpenJoin();
        fixedBridge.setPress(stringIndex, 0.0);
        string.setTuning(pending[static_cast<size_t>(stringIndex)].fret,
                         fixedBridge.tensionRatio(stringIndex), false);
        updateCoilGeometry(stringIndex);
        placeOnNeck(stringIndex);
    }
    string.pluck(forceNewtons, metresFromBridge, releaseSeconds, strokeMetresPerSecond,
                 opposedPlanes, heldShare, contactStiffnessNewtonsPerMetre, wrapScrapeScale,
                 contactWidthMetres, fleshShape, fleshGrainScale, slapPop,
                 skinNewtons, skinFollowSeconds, skinSeed);
    // The rails leave out the deflected rest the pluck starts from, so the
    // coils, which read the string's distance from their poles, take it
    // here: the string under them already stands that far aside.
    const double held = strokeMetresPerSecond > 0.0 ? heldShare * forceNewtons : forceNewtons;
    const double topSign = (opposedPlanes ? -1.0 : 1.0) * math::Clamp(slapPop.topPlaneScale, 0.0, 1.0);
    for (int c = 0; c < activeCoils; ++c)
    {
        const double rest = string.restingDeflection(held, coilMetres(stringIndex, c, circuit.controls().bass))
            * stringRate;
        swing[static_cast<size_t>(stringIndex)][static_cast<size_t>(c)] += static_cast<float>(rest);
        swingTop[static_cast<size_t>(stringIndex)][static_cast<size_t>(c)]
            += static_cast<float>(topSign * rest);
    }
    quietSamples[static_cast<size_t>(stringIndex)] = 0;
}

double BasstraEngine::fretMetres(int stringIndex, double fret) const noexcept
{
    return strings[static_cast<size_t>(stringIndex < 0 ? 0 : stringIndex % stringCount)]
        .fretMetres(fret);
}

double BasstraEngine::fundamentalHz(int stringIndex) const noexcept
{
    return strings[static_cast<size_t>(stringIndex < 0 ? 0 : stringIndex % stringCount)]
        .fundamentalHz();
}

bool BasstraEngine::isSounding(int stringIndex) const noexcept
{
    return stringIndex >= 0 && stringIndex < stringCount
        && quietSamples[static_cast<size_t>(stringIndex)]
            < quietLimit[static_cast<size_t>(stringIndex)];
}

bool BasstraEngine::isDriven(int stringIndex) const noexcept
{
    return stringIndex >= 0 && stringIndex < stringCount
        && strings[static_cast<size_t>(stringIndex)].isDriven();
}

bool BasstraEngine::isRubbing(int stringIndex) const noexcept
{
    return stringIndex >= 0 && stringIndex < stringCount
        && strings[static_cast<size_t>(stringIndex)].isRubbing();
}

bool BasstraEngine::planesOpposed(int stringIndex) const noexcept
{
    return stringIndex >= 0 && stringIndex < stringCount
        && strings[static_cast<size_t>(stringIndex)].planesOpposed();
}

double BasstraEngine::pluckMetres(int stringIndex) const noexcept
{
    return stringIndex >= 0 && stringIndex < stringCount
        ? strings[static_cast<size_t>(stringIndex)].pluckMetres()
        : 0.0;
}

void BasstraEngine::applyPending() noexcept
{
    for (int s = 0; s < stringCount; ++s)
    {
        Pending& p = pending[static_cast<size_t>(s)];
        if (!p.changed && !bridgeMoved)
            continue;
        strings[static_cast<size_t>(s)].setTuning(p.fret, fixedBridge.tensionRatio(s),
                                                  p.glide);
        updateCoilGeometry(s);
        placeOnNeck(s);
        p.changed = false;
        p.glide = false;
    }
    bridgeMoved = false;
}

void BasstraEngine::stepStrings(float (&emf)[coilCount]) noexcept
{
    // Below this on every tap for two loops a string is skipped until it is
    // played again or the neck moves it: 200 dB under a pluck, far above the
    // float subnormals its decay would otherwise reach.
    constexpr float quietVelocity = 1e-10f;
    // While the neck moves every string runs, as each hears it at its fret.
    const bool neckMoving = neck.peak() >= quietVelocity;
    std::array<bool, stringCount> running {};
    float push[BassNeck::stringSlots] {};
    bool any = false;
    for (int s = 0; s < stringCount; ++s)
    {
        const size_t k = static_cast<size_t>(s);
        running[k] = neckMoving || quietSamples[k] < quietLimit[k];
        if (!running[k])
        {
            if (!resting[k])
            {
                // No physical motion remains. Do not freeze the leaky
                // displacement observer's tiny integration residual while
                // skipping a string: otherwise the next stroke starts at a
                // different pickup gap. The string's own residue goes too
                // (BassString::settle), once per rest. A string that fell
                // quiet while the neck moved ran on with it until now.
                swing[k] = {};
                swingTop[k] = {};
                strings[k].settle();
                resting[k] = true;
            }
            continue;
        }
        resting[k] = false;
        any = true;
        const bool joining = strings[k].isJoiningOpen();
        const float arriving = strings[k].arrive();
        if (strings[k].onFret())
        {
            // arrive() completes the drain inside the sample, between
            // control updates. Reconnect the load before that sample's
            // neck solve, even if no new gesture is ever sent.
            if (joining)
                placeOnNeck(s);
            push[k] = 2.0f * static_cast<float>(strings[k].impedance()) * arriving;
        }
    }
    if (!any)
    {
        // Every string is at rest and the neck has fallen under the line;
        // let it rest too rather than ring down into subnormals.
        neck.reset();
        return;
    }
    float neckVelocity[BassNeck::stringSlots] {};
    neck.move(push, neckVelocity);

    std::array<float, BassString::tapCount> taps {};
    std::array<float, BassString::tapCount> alongTop {};
    for (int s = 0; s < stringCount; ++s)
    {
        const size_t k = static_cast<size_t>(s);
        if (!running[k])
            continue;
        strings[k].leave(neckVelocity[k], taps, alongTop);
        bool quiet = true;
        for (int c = 0; c < activeCoils; ++c)
        {
            const float v = taps[static_cast<size_t>(c)];
            const float u = alongTop[static_cast<size_t>(c)];
            quiet = quiet && math::Abs(v) < quietVelocity && math::Abs(u) < quietVelocity;
            float& y = swing[k][static_cast<size_t>(c)];
            float& x = swingTop[k][static_cast<size_t>(c)];
            y = y * swingLeak + v;
            x = x * swingLeak + u;
            // One scalar flux potential along the fixed, measured sensitivity
            // axis: d = gap - acrossShare (y + inPlaneHeard x). Above the
            // existing displacement observer's leak corner, its derivative
            // follows v + inPlaneHeard u, the velocity used below; the leak
            // retains the low-frequency stabilization, not exact DC flux.
            // The pickup belongs to the bass, not the latest
            // stroke: subtracting +/-y from x according to that stroke's tilt
            // changed its field instantly even on a zero-force repick.
            //
            // The bend offset remains the existing quasistatic gap estimate.
            // Dynamic transverse curvature would require a measured 2-D flux
            // surface and its full gradient. The former orbit-only correction
            // was neither; it changed distance without the corresponding EMF.
            const float dy = swingSteps * y;
            const float dx = swingSteps * x;
            // A string driven onto the poles reads as touching them,
            // and one far off as at the table's end.
            float d = gapSteps[k][static_cast<size_t>(c)] - dy - inPlaneHeard * dx
                + bendOffset[k][static_cast<size_t>(c)];
            d = !(d >= 0.0f) ? 0.0f : (d > fluxTableSize - 1.001f ? fluxTableSize - 1.001f : d);
            const int i = static_cast<int>(d);
            const float t = d - static_cast<float>(i);
            const float slope = fluxTable[static_cast<size_t>(i)]
                + t * (fluxTable[static_cast<size_t>(i + 1)] - fluxTable[static_cast<size_t>(i)]);
            emf[c] += steel[k] * slope * (v + inPlaneHeard * u);
        }
        // Asked last: a sounding string is rarely quiet at every coil, and
        // isDriven reads several of the string's fields.
        quiet = quiet && !strings[k].isDriven();
        quietSamples[k] = quiet ? math::Min(quietSamples[k] + 1, quietLimit[k]) : 0;
    }
}

double BasstraEngine::stepCircuit(const float (&emf)[coilCount]) noexcept
{
    return circuit.process(emf[0], emf[1]);
}

void BasstraEngine::process(float* jackVolts, int samples) noexcept
{
    if (!jackVolts || samples <= 0)
        return;
    static_assert((controlPeriod & (controlPeriod - 1)) == 0, "controlPeriod must be power of 2");
    if (oversampling == 1)
    {
        for (int i = 0; i < samples; ++i)
        {
            if (phase == 0)
                applyPending();
            phase = (phase + 1) & (controlPeriod - 1);
            float emf[coilCount] {};
            stepStrings(emf);
            const float out = static_cast<float>(stepCircuit(emf));
            jackVolts[i] = math::IsFinite(out) ? out : 0.0f;
        }
        return;
    }
    if (oversampling == 4)
    {
        for (int i = 0; i < samples; ++i)
        {
            if (phase == 0)
                applyPending();
            phase = (phase + 1) & (controlPeriod - 1);
            float sub[4] {};
            for (int k = 0; k < 4; ++k)
            {
                float emf[coilCount] {};
                stepStrings(emf);
                sub[k] = static_cast<float>(stepCircuit(emf));
            }
            if (!math::IsFinite(sub[0]) || !math::IsFinite(sub[1])
                || !math::IsFinite(sub[2]) || !math::IsFinite(sub[3]))
            {
                decimator2.Reset();
                decimator.Reset();
                jackVolts[i] = 0.0f;
                continue;
            }
            const float m0 = decimator2.Decimate(sub[0], sub[1]);
            const float m1 = decimator2.Decimate(sub[2], sub[3]);
            jackVolts[i] = decimator.Decimate(m0, m1);
        }
        return;
    }
    for (int i = 0; i < samples; ++i)
    {
        if (phase == 0)
            applyPending();
        phase = (phase + 1) & (controlPeriod - 1);
        float sub[2] {};
        for (int k = 0; k < 2; ++k)
        {
            float emf[coilCount] {};
            stepStrings(emf);
            sub[k] = static_cast<float>(stepCircuit(emf));
        }
        if (!math::IsFinite(sub[0]) || !math::IsFinite(sub[1]))
        {
            decimator.Reset();
            jackVolts[i] = 0.0f;
            continue;
        }
        jackVolts[i] = decimator.Decimate(sub[0], sub[1]);
    }
}

} // namespace basstra
