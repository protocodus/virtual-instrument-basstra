#include "BasstraEngine.h"

#include "ProtocodusDSP/Filters/StringIntonation.h"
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

// Sibling estimate: MagneticPickup's measured SSL-5 flux law also
// stands in for the bass coils. The P has two poles per string, so this
// remains a model assumption until the bass field is measured separately.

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
    const int idx = stringIndex < 0 ? 0
        : (stringIndex >= BassString::stringCount ? BassString::stringCount - 1 : stringIndex);
    const double across = idx / static_cast<double>(BassString::stringCount - 1);
    return gapBassMetres + (gapTrebleMetres - gapBassMetres) * across;
}

double steelCoupling(int stringIndex) noexcept
{
    const int idx = stringIndex < 0 ? 0
        : (stringIndex >= BassString::stringCount ? BassString::stringCount - 1 : stringIndex);
    return lowEVoltsPerMetrePerSecond
        * BassString::construction(idx).kilogramsPerMetre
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
constexpr double actionAtFirst = 0.0006;
constexpr double actionAtSeventeenth = 6.0 / 64.0 * 0.0254;
constexpr protocodus::dsp::filters::PreparedActionGeometry bassActionGeometry {
    BassString::scaleMetres,
    actionAtFirst,
    actionAtSeventeenth,
    actionFromNut1,
    actionFromNut17,
    actionNutMetres,
    actionSaddleMetres,
    actionBaseHypotMetres,
    (actionAtSeventeenth - actionAtFirst) / (actionFromNut17 - actionFromNut1)
};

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

void BasstraEngine::placePickups(Coils& coils) noexcept
{
    coils.activeCoils = coilsOf(coils.bass());
    for (int s = 0; s < stringCount; ++s)
    {
        const size_t k = static_cast<size_t>(s);
        const double span = strings[k].fretMetres(BassNeck::bodyFret);
        for (int c = 0; c < coilCount; ++c)
        {
            const double m = coilMetres(s, c < coils.activeCoils ? c : 0, coils.bass());
            coils.bodyShare[k][static_cast<size_t>(c)] = span > 0.0 ? static_cast<float>(m / span) : 0.0f;
        }
    }
}

void BasstraEngine::placeTaps() noexcept
{
    const bool fading = bassFading();
    const Coils& active = live();
    const Coils& inactive = former();
    auto tapPositions = [](const Coils& coils, int s) noexcept {
        std::array<double, coilCount> at {};
        for (int c = 0; c < coilCount; ++c)
            at[static_cast<size_t>(c)] = coilMetres(s, c < coils.activeCoils ? c : 0, coils.bass());
        return at;
    };
    for (int s = 0; s < stringCount; ++s)
    {
        BassString& string = strings[static_cast<size_t>(s)];
        string.setActiveTaps(active.activeCoils);
        string.setTaps(tapPositions(active, s));
        if (fading)
            string.setFormerTaps(tapPositions(inactive, s), inactive.activeCoils);
        else
            string.endFormerTaps();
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
    const int idx = stringIndex < 0 ? 0 : (stringIndex >= stringCount ? stringCount - 1 : stringIndex);
    const auto solution = protocodus::dsp::filters::SolveCompensatedIntonation(
        BassString::scaleMetres, frets, [idx](int fret) noexcept {
            BassBridge alone;
            alone.setPress(idx, fretPressMetres + actionStretchMetres(fret));
            return alone.tensionRatio(idx);
        });
    return {solution.openMetres, solution.setbackMetres};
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
    const int idx = stringIndex < 0 ? 0 : (stringIndex >= stringCount ? stringCount - 1 : stringIndex);
    return math::Pow(2.0, -flatCents[idx] / 1200.0);
}

void BasstraEngine::setOversampling(int factor) noexcept
{
    const int clean = factor >= 4 ? 4 : (factor == 2 ? 2 : 1);
    requestedOversampling = clean;
    if (!isPrepared)
        return;
    if (resolveOversampling(clean, hostSampleRate) == oversampling)
        return;
    const BassCircuit::Controls savedControls = live().circuit.controls();
    const double savedAge = stringAge();
    const BassString::StringType savedStringType = stringType();
    prepare(hostSampleRate);
    setControls(savedControls);
    if (savedAge != 0.0)
        setStringAge(savedAge);
    if (savedStringType != BassString::StringType::roundwound)
        setStringType(savedStringType);
}

void BasstraEngine::prepare(double sampleRate) noexcept
{
    hostSampleRate = sanitizeSampleRate(sampleRate);
    oversampling = resolveOversampling(requestedOversampling, hostSampleRate);
    // The strings, the coil under them and the circuit run at this rate.
    stringRate = hostSampleRate * oversampling;
    for (int s = 0; s < stringCount; ++s)
    {
        BassString& string = strings[static_cast<size_t>(s)];
        const auto [openMetres, setback] = intonation(s);
        string.setIntonation(openMetres, setback);
        string.setRestPitch(restPitch(s) * masterTune);
        string.prepare(stringRate, s, controlPeriod * oversampling);
        string.setTapAperture(pickupApertureMetres);
        gapSetSpeaking[static_cast<size_t>(s)] = string.fretMetres(gapSetFret);
        steel[static_cast<size_t>(s)] = static_cast<float>(steelCoupling(s));
        // Two loops of the open string slackened to a quarter of its
        // tension, the longest the string can be.
        quietLimit[static_cast<size_t>(s)] = static_cast<int>(
            4.0 * stringRate / BassString::construction(s).openHz);
        pending[static_cast<size_t>(s)] = Pending {};
    }
    pickupField.Prepare(stringRate, gapBassMetres, fluxStepMetres, swingLeakHz,
                        acrossShare, inPlaneHeard);
    fixedBridge = BassBridge {};
    bridgeMoved = false;
    // Nothing stands between the circuit and the jack. A solid body does not
    // filter what the coil reads: the string's motion over the poles is all
    // the pickup hears, and what the body and neck take from that motion is
    // already in the strings' decay and the neck (BassNeck). 0.5.0 put a
    // +3.2 dB shelf under 360 Hz here, a fixed tone curve no measurement
    // named; 0.7.0 took it out.
    for (Coils& bank : coilBank)
    {
        bank.circuit.prepare(stringRate);
        bank.pickupFade.Prepare(stringRate, 0.004);
    }
    placePickups(live());
    placePickups(former());
    bassFade.Snap(1.0);
    placeTaps();
    neck.prepare(stringRate);
    for (int s = 0; s < stringCount; ++s)
        placeOnNeck(s);
    designKaiserDecimator<halfbandPairs>(decimator, halfbandBeta);
    designKaiserDecimator<secondStagePairs>(decimator2, halfbandBeta);
    recorder.Prepare(decimator, decimator2);
    isPrepared = true;
    reset();
}

void BasstraEngine::reset() noexcept
{
    if (!isPrepared)
        return;
    bassFade.Snap(1.0);
    Coils& active = live();
    Coils& inactive = former();
    for (int s = 0; s < stringCount; ++s)
    {
        const size_t k = static_cast<size_t>(s);
        Pending& p = pending[k];
        p.changed = false;
        p.glide = false;
        geometryDirty[k] = false;
        strings[k].reset();
        strings[k].setTuning(p.fret, fixedBridge.tensionRatio(s));
        quietSamples[k] = quietLimit[k];
        resting[k] = true;
        active.swing[k] = {};
        active.swingTop[k] = {};
        inactive.swing[k] = {};
        inactive.swingTop[k] = {};
        // reset clears motion, not the held fret and bend. Keep the pickup
        // geometry consistent with the bridge's retained tension. A reset
        // also clears a lift, so the neck carries that string again.
        updateCoilGeometry(s);
        placeOnNeck(s);
    }
    anyPending = false;
    bridgeMoved = false;
    neckAtRest = true;
    neck.reset();
    active.circuit.reset();
    active.pickupFade.Reset();
    inactive.circuit.reset();
    inactive.pickupFade.Reset();
    jackSounded = false;
    decimator.Reset();
    decimator2.Reset();
    recorder.Reset();
    phase = 0;
}

void BasstraEngine::setControls(const BassCircuit::Controls& controls) noexcept
{
    BassCircuit::Controls sanitized = controls;
    sanitized.volume = sanitizeClamped(controls.volume, 0.0, 1.0, 1.0);
    sanitized.tone = sanitizeClamped(controls.tone, 0.0, 1.0, 1.0);
    sanitized.bridgeVolume = sanitizeClamped(controls.bridgeVolume, 0.0, 1.0, 1.0);
    sanitized.bass = controls.bass == BassCircuit::Bass::j ? BassCircuit::Bass::j : BassCircuit::Bass::p;
    if (sanitized == live().circuit.controls())
        return;
    if (!isPrepared)
    {
        live().circuit.setControls(sanitized);
        live().activeCoils = coilsOf(sanitized.bass);
        return;
    }
    const int fadeSamples = static_cast<int>(bassFadeSeconds * stringRate);
    if (sanitized.bass == live().bass())
    {
        if (!BassCircuit::sameEffectiveControls(sanitized, live().circuit.controls()))
            live().pickupFade.BeforeChange(live().circuit);
        live().circuit.setControls(sanitized);
        return;
    }
    if (bassFading() && sanitized.bass == former().bass())
    {
        // A toggle mid-crossfade turns back to the former bass rather than
        // dropping the signal still fading out.
        liveSlot ^= 1;
        if (bassFade.value == 0.0)
        {
            bassFade.Snap(1.0);
        }
        else
        {
            bassFade.Snap(1.0 - bassFade.value);
            bassFade.Retarget(1.0, fadeSamples);
        }
        if (!BassCircuit::sameEffectiveControls(sanitized, live().circuit.controls()))
            live().pickupFade.BeforeChange(live().circuit);
        live().circuit.setControls(sanitized);
        placeTaps();
        return;
    }
    if (jackSounded)
    {
        liveSlot ^= 1;
        bassFade.Snap(0.0);
        bassFade.Retarget(1.0, fadeSamples);
    }
    live().circuit.reset();
    live().pickupFade.Reset();
    live().circuit.setControls(sanitized);
    placePickups(live());
    for (int s = 0; s < stringCount; ++s)
    {
        const size_t k = static_cast<size_t>(s);
        if (jackSounded && isSounding(s))
        {
            for (int c = 0; c < live().activeCoils; ++c)
            {
                double polesY = 0.0, topY = 0.0;
                strings[k].displacementAt(coilMetres(s, c, live().bass()), polesY, topY);
                live().swing[k][static_cast<size_t>(c)] = static_cast<float>(polesY * stringRate);
                live().swingTop[k][static_cast<size_t>(c)] = static_cast<float>(topY * stringRate);
            }
        }
        else
        {
            live().swing[k] = {};
            live().swingTop[k] = {};
        }
        updateCoilGeometry(s);
    }
    placeTaps();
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
    return protocodus::dsp::filters::ActionMetres(bassActionGeometry, fret);
}

double BasstraEngine::actionStretchMetres(double fret) noexcept
{
    return protocodus::dsp::filters::ActionStretchMetres(bassActionGeometry, fret);
}

void BasstraEngine::setFret(int stringIndex, double fret, bool glide) noexcept
{
    if (stringIndex < 0 || stringIndex >= stringCount)
        return;
    // The string, pickup gap, bridge and neck must all see the same fret.
    fret = sanitizeClamped(fret, -12.0, 36.0, 0.0);
    const size_t k = static_cast<size_t>(stringIndex);
    Pending& p = pending[k];
    p.fret = fret;
    if (glide)
    {
        strings[k].setFingerEnd(0.0);
        const double press = fret > 0.0 ? fretPressMetres + actionStretchMetres(fret) : 0.0;
        if (press != fixedBridge.pressMetres(stringIndex))
            fixedBridge.setPress(stringIndex, press);
        p.glide = true;
        p.changed = true;
        geometryDirty[k] = true;
        anyPending = true;
        return;
    }
    p.changed = false;
    p.glide = false;
    geometryDirty[k] = false;
    if (fret != 0.0)
    {
        strings[k].setFingerEnd(0.0);
        const double press = fret > 0.0 ? fretPressMetres + actionStretchMetres(fret) : 0.0;
        if (press != fixedBridge.pressMetres(stringIndex))
            fixedBridge.setPress(stringIndex, press);
        strings[k].setTuning(fret, fixedBridge.tensionRatio(stringIndex));
        updateCoilGeometry(stringIndex);
        placeOnNeck(stringIndex);
        return;
    }
    if (!isSounding(stringIndex) || strings[k].onFret())
    {
        strings[k].setFingerEnd(0.0);
        fixedBridge.setPress(stringIndex, 0.0);
        strings[k].setTuning(0.0, fixedBridge.tensionRatio(stringIndex));
        updateCoilGeometry(stringIndex);
        placeOnNeck(stringIndex);
        return;
    }
    strings[k].setTuning(0.0, fixedBridge.tensionRatio(stringIndex));
    if (!strings[k].isJoiningOpen())
    {
        strings[k].setFingerEnd(0.0);
        fixedBridge.setPress(stringIndex, 0.0);
        strings[k].setTuning(0.0, fixedBridge.tensionRatio(stringIndex));
        updateCoilGeometry(stringIndex);
        placeOnNeck(stringIndex);
    }
}

void BasstraEngine::setExtraFretPress(int stringIndex, double metres) noexcept
{
    if (stringIndex < 0 || stringIndex >= stringCount)
        return;
    Pending& p = pending[static_cast<size_t>(stringIndex)];
    if (p.fret <= 0.0)
        return;
    const double extra = math::IsFinite(metres) ? math::Clamp(metres, 0.0, 0.01) : 0.0;
    const double stretch = fretPressMetres + actionStretchMetres(p.fret) + extra;
    if (stretch != fixedBridge.pressMetres(stringIndex))
    {
        fixedBridge.setPress(stringIndex, stretch);
        p.changed = true;
        anyPending = true;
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
    if (!isPrepared || stringIndex < 0 || stringIndex >= stringCount)
        return;
    if (!math::IsFinite(fret) || !math::IsFinite(depthMetres) || !math::IsFinite(landingScale)
        || !BassString::acceptsSeconds(seconds, stringRate))
        return;
    setFret(stringIndex, fret);
    strings[static_cast<size_t>(stringIndex)].press(depthMetres, seconds, landingScale);
    quietSamples[static_cast<size_t>(stringIndex)] = 0;
}

void BasstraEngine::liftFromFret(int stringIndex, double kilogramsPerSecond, double chatterMetres,
                                 double chatterSeconds) noexcept
{
    if (!isPrepared || stringIndex < 0 || stringIndex >= stringCount)
        return;
    if (!math::IsFinite(kilogramsPerSecond) || !math::IsFinite(chatterMetres)
        || !BassString::acceptsSeconds(chatterSeconds, stringRate))
        return;
    strings[static_cast<size_t>(stringIndex)].setFingerEnd(kilogramsPerSecond, chatterMetres, chatterSeconds);
    if (kilogramsPerSecond > 0.0 && fixedBridge.pressMetres(stringIndex) > 0.0)
    {
        fixedBridge.setPress(stringIndex, 0.0);
        pending[static_cast<size_t>(stringIndex)].changed = true;
        anyPending = true;
    }
    placeOnNeck(stringIndex);
}

void BasstraEngine::muteTouch(int stringIndex, double touchNewtons, double decaySeconds,
                              std::uint32_t seed) noexcept
{
    if (stringIndex < 0 || stringIndex >= stringCount)
        return;
    if (math::IsFinite(touchNewtons) && math::IsFinite(decaySeconds)
        && touchNewtons > 0.0 && decaySeconds > 0.0)
    {
        strings[static_cast<size_t>(stringIndex)].muteTouch(touchNewtons, decaySeconds, seed);
        quietSamples[static_cast<size_t>(stringIndex)] = 0;
    }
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
    anyPending = true;
}

void BasstraEngine::setStringAge(double age) noexcept
{
    const double safe = math::IsFinite(age) ? math::Clamp(age, 0.0, 1.0) : 0.0;
    if (safe == strings[0].stringAge())
        return;
    for (BassString& string : strings)
        string.setStringAge(safe);
    bridgeMoved = true; // restates every string's tuning, which redesigns its loss
    anyPending = true;
}

void BasstraEngine::setStringType(BassString::StringType type) noexcept
{
    const BassString::StringType safe = type == BassString::StringType::flatwound
        ? BassString::StringType::flatwound : BassString::StringType::roundwound;
    if (safe == strings[0].stringType())
        return;
    for (BassString& string : strings)
        string.setStringType(safe);
    bridgeMoved = true; // restates every string's tuning, which redesigns loss and dispersion
    anyPending = true;
}

void BasstraEngine::setBend(int stringIndex, double pitchRatio) noexcept
{
    if (stringIndex < 0 || stringIndex >= stringCount)
        return;
    pitchRatio = sanitizeClamped(pitchRatio, 1.0, 4.0, 1.0);
    fixedBridge.setBend(stringIndex, pitchRatio);
    pending[static_cast<size_t>(stringIndex)].changed = true;
    anyPending = true;
    updateCoilGeometry(stringIndex);
}

void BasstraEngine::updateCoilGeometry(int stringIndex) noexcept
{
    if (!isPrepared || stringIndex < 0 || stringIndex >= stringCount)
        return;
    // A finger bend pulls the string sideways across the fretboard and over
    // the poles; how far for a given bend is Electry's estimate for its
    // guitar, which the bass keeps (README, Known gaps).
    const size_t k = static_cast<size_t>(stringIndex);
    const double r = fixedBridge.bendRatio(stringIndex);
    const double lateralMetres = 0.0022 * math::Sqrt(math::Min(r * r - 1.0, 1.0));
    const double fret = pending[k].fret;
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
    const double setSpeaking = gapSetSpeaking[k];
    if (!(speaking > 0.0) || !(setSpeaking > 0.0))
        return;
    // Slackened keys (< 0) stretch the virtual open string past the nut, while
    // physically the string still passes over the nut at fretMetres(s, 0.0).
    const double physSpeaking = fret < 0.0 ? fretMetres(stringIndex, 0.0) : speaking;
    const auto place = [&](Coils& coils) noexcept {
        for (int c = 0; c < coils.activeCoils; ++c)
        {
            const double x = coilMetres(stringIndex, c, coils.bass());
            const double share = physSpeaking > 0.0 ? math::Min(x / physSpeaking, 1.0) : 0.0;
            constexpr float invPoleSteps = 1.0f / 80.0f;
            const float bend = static_cast<float>(lateralMetres * share / fluxStepMetres);
            coils.bendOffset[k][static_cast<size_t>(c)] = 0.5f * bend * bend * invPoleSteps;
            const double raised = fret >= gapSetFret ? 0.0
                : (end - saddle) * share + saddle * math::Min(x / setSpeaking, 1.0);
            coils.gapSteps[k][static_cast<size_t>(c)]
                = static_cast<float>((gapMetres(stringIndex) + raised) / fluxStepMetres);
        }
    };
    place(live());
    if (bassFading())
        place(former());
    // Keep the row on the same physical crown throughout a slide.
    // Switching to two frets above the finger past fret 15 moved the
    // impact about 50 mm in one step and changed the pickup phase.
    // Only at fret 20 itself is there no crown left on the string.
    const double relief = fret <= 0.0 ? openReliefMetres : frettedReliefMetres;
    const double line = fret <= 0.0 ? actionMetres(gapSetFret)
        : saddle * (speaking - setSpeaking) / speaking;
    const double clearance = fret < gapSetFret ? setupShare[stringIndex] * line + relief : 0.0;
    strings[k].setFretObstacle(setSpeaking, clearance);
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
                        std::uint32_t skinSeed,
                        StrokeTuning tuning) noexcept
{
    if (!isPrepared || stringIndex < 0 || stringIndex >= stringCount)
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
    tuning.reference = masterTune;
    string.pluck(forceNewtons, metresFromBridge, releaseSeconds, strokeMetresPerSecond,
                 opposedPlanes, heldShare, contactStiffnessNewtonsPerMetre, wrapScrapeScale,
                 contactWidthMetres, fleshShape, fleshGrainScale, slapPop,
                 skinNewtons, skinFollowSeconds, skinSeed, tuning);
    // The rails leave out the deflected rest the pluck starts from, so the
    // coils, which read the string's distance from their poles, take it
    // here: the string under them already stands that far aside.
    const double held = strokeMetresPerSecond > 0.0 ? heldShare * forceNewtons : forceNewtons;
    const double topSign = (opposedPlanes ? -1.0 : 1.0) * math::Clamp(slapPop.topPlaneScale, 0.0, 1.6);
    const auto deflect = [&](Coils& coils) noexcept {
        const size_t k = static_cast<size_t>(stringIndex);
        for (int c = 0; c < coils.activeCoils; ++c)
        {
            const double rest = string.restingDeflection(held, coilMetres(stringIndex, c, coils.bass()))
                * stringRate;
            coils.swing[k][static_cast<size_t>(c)] += static_cast<float>(rest);
            coils.swingTop[k][static_cast<size_t>(c)] += static_cast<float>(topSign * rest);
        }
    };
    deflect(live());
    if (bassFading())
        deflect(former());
    quietSamples[static_cast<size_t>(stringIndex)] = 0;
}

double BasstraEngine::fretMetres(int stringIndex, double fret) const noexcept
{
    const int idx = stringIndex < 0 ? 0 : (stringIndex >= stringCount ? stringCount - 1 : stringIndex);
    return strings[static_cast<size_t>(idx)].fretMetres(fret);
}

double BasstraEngine::fundamentalHz(int stringIndex) const noexcept
{
    const int idx = stringIndex < 0 ? 0 : (stringIndex >= stringCount ? stringCount - 1 : stringIndex);
    return strings[static_cast<size_t>(idx)].fundamentalHz();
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
    if (!anyPending)
        return;
    for (int s = 0; s < stringCount; ++s)
    {
        const size_t k = static_cast<size_t>(s);
        Pending& p = pending[k];
        if (!p.changed && !bridgeMoved)
            continue;
        strings[k].setTuning(p.fret, fixedBridge.tensionRatio(s), p.glide);
        if (geometryDirty[k])
        {
            updateCoilGeometry(s);
            geometryDirty[k] = false;
        }
        placeOnNeck(s);
        p.changed = false;
        p.glide = false;
    }
    bridgeMoved = false;
    anyPending = false;
}

void BasstraEngine::stepStrings(float (&emf)[coilCount], float (&formerEmf)[coilCount]) noexcept
{
    // Below this on every tap for two loops a string is skipped until it is
    // played again or the neck moves it: 200 dB under a pluck, far above the
    // float subnormals its decay would otherwise reach.
    constexpr float quietVelocity = 1e-10f;
    // While the neck moves every string runs, as each hears it at its fret.
    const bool neckMoving = !neckAtRest && neck.peak() >= quietVelocity;
    std::array<bool, stringCount> running {};
    float push[BassNeck::stringSlots] {};
    bool any = false;
    Coils& active = live();
    Coils& inactive = former();
    const bool fading = bassFading();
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
                active.swing[k] = {};
                active.swingTop[k] = {};
                inactive.swing[k] = {};
                inactive.swingTop[k] = {};
                strings[k].settle();
                resting[k] = true;
            }
            continue;
        }
        resting[k] = false;
        any = true;
        const bool wasJoining = strings[k].isJoiningOpen();
        const float arriving = strings[k].arrive();
        if (wasJoining && !strings[k].isJoiningOpen())
        {
            fixedBridge.setPress(s, 0.0);
            strings[k].setTuning(0.0, fixedBridge.tensionRatio(s), false);
            updateCoilGeometry(s);
            placeOnNeck(s);
        }
        if (strings[k].onFret())
            push[k] = 2.0f * static_cast<float>(strings[k].impedance()) * arriving;
    }
    if (!any)
    {
        // Every string is at rest and the neck has fallen under the line;
        // let it rest too rather than ring down into subnormals.
        if (!neckAtRest)
        {
            neck.reset();
            neckAtRest = true;
        }
        return;
    }
    neckAtRest = false;
    float neckVelocity[BassNeck::stringSlots] {};
    const float body = neck.move(push, neckVelocity);

    const auto sense = [&](Coils& coils, size_t k, float bodyMotion,
                           const std::array<float, BassString::tapCount>& tapsPoles,
                           const std::array<float, BassString::tapCount>& tapsTop,
                           float (&out)[coilCount]) noexcept {
        for (int c = 0; c < coils.activeCoils; ++c)
        {
            const size_t coil = static_cast<size_t>(c);
            const float relative = tapsPoles[coil] - coils.bodyShare[k][coil] * bodyMotion;
            if (!math::IsFinite(relative) || !math::IsFinite(tapsTop[coil]))
            {
                coils.swing[k][coil] = 0.0f;
                coils.swingTop[k][coil] = 0.0f;
                continue;
            }
            out[c] = pickupField.ProcessTrusted(relative, tapsTop[coil], coils.gapSteps[k][coil],
                                                coils.bendOffset[k][coil], steel[k],
                                                coils.swing[k][coil], coils.swingTop[k][coil],
                                                out[c]);
            if (!math::IsFinite(out[c]))
            {
                coils.swing[k][coil] = 0.0f;
                coils.swingTop[k][coil] = 0.0f;
                out[c] = 0.0f;
            }
        }
    };

    std::array<float, BassString::tapCount> taps {};
    std::array<float, BassString::tapCount> alongTop {};
    for (int s = 0; s < stringCount; ++s)
    {
        const size_t k = static_cast<size_t>(s);
        if (!running[k])
            continue;
        strings[k].leave(neckVelocity[k], taps, alongTop);
        bool finiteTaps = true;
        for (int c = 0; c < active.activeCoils; ++c)
        {
            if (!math::IsFinite(taps[static_cast<size_t>(c)])
                || !math::IsFinite(alongTop[static_cast<size_t>(c)]))
            {
                finiteTaps = false;
                break;
            }
        }
        if (!finiteTaps)
        {
            strings[k].settle();
            active.swing[k].fill(0.0f);
            active.swingTop[k].fill(0.0f);
            inactive.swing[k].fill(0.0f);
            inactive.swingTop[k].fill(0.0f);
            quietSamples[k] = quietLimit[k];
            continue;
        }
        sense(active, k, body, taps, alongTop, emf);
        if (fading)
            sense(inactive, k, body, strings[k].formerTowardPoles(), strings[k].formerAlongTop(), formerEmf);
        bool quiet = true;
        for (int c = 0; c < active.activeCoils; ++c)
        {
            const float v = taps[static_cast<size_t>(c)];
            const float u = alongTop[static_cast<size_t>(c)];
            quiet = quiet && math::Abs(v) < quietVelocity && math::Abs(u) < quietVelocity;
        }
        // Asked last: a sounding string is rarely quiet at every coil, and
        // isDriven reads several of the string's fields.
        quiet = quiet && !strings[k].isDriven();
        quietSamples[k] = quiet ? math::Min(quietSamples[k] + 1, quietLimit[k]) : 0;
    }
}

double BasstraEngine::stepCircuit(const float (&emf)[coilCount], const float (&formerEmf)[coilCount],
                                    float* recordedEmf) noexcept
{
    double sample = live().jack(emf);
    jackSounded = jackSounded || sample != 0.0;
    if (recordedEmf != nullptr)
    {
        for (int c = 0; c < coilCount; ++c)
            recordedEmf[c] = c < live().activeCoils ? emf[c] : 0.0f;
    }
    if (bassFading())
    {
        const double w = bassFade.Next();
        const double before = former().jack(formerEmf);
        jackSounded = jackSounded || before != 0.0;
        sample = before + (sample - before) * w;
        if (recordedEmf != nullptr)
        {
            const float fw = static_cast<float>(w);
            for (int c = 0; c < coilCount; ++c)
            {
                const float fc = c < former().activeCoils ? formerEmf[c] : 0.0f;
                recordedEmf[c] = fc + (recordedEmf[c] - fc) * fw;
            }
        }
        if (!bassFading())
            for (BassString& string : strings)
                string.endFormerTaps();
    }
    return sample;
}

void BasstraEngine::process(float* jackVolts, int samples, CoilBuffers coils) noexcept
{
    if (!jackVolts || samples <= 0)
        return;
    if (!isPrepared)
    {
        for (int i = 0; i < samples; ++i)
            jackVolts[i] = 0.0f;
        for (float* buf : coils)
            if (buf)
                for (int i = 0; i < samples; ++i)
                    buf[i] = 0.0f;
        return;
    }
    static_assert((controlPeriod & (controlPeriod - 1)) == 0, "controlPeriod must be power of 2");
    const bool record = recorder.Begin(coils);
    if (oversampling == 1)
    {
        for (int i = 0; i < samples; ++i)
        {
            if (phase == 0)
                applyPending();
            phase = (phase + 1) & (controlPeriod - 1);
            float emf[coilCount] {};
            float formerEmf[coilCount];
            if (bassFading())
                formerEmf[0] = formerEmf[1] = 0.0f;
            stepStrings(emf, formerEmf);
            float recordedEmf[coilCount] {};
            const float out = static_cast<float>(stepCircuit(emf, formerEmf, record ? recordedEmf : nullptr));
            if (record) recorder.Push(coils, i, 0, 1, recordedEmf);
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
                float formerEmf[coilCount];
                if (bassFading())
                    formerEmf[0] = formerEmf[1] = 0.0f;
                stepStrings(emf, formerEmf);
                float recordedEmf[coilCount] {};
                sub[k] = static_cast<float>(stepCircuit(emf, formerEmf, record ? recordedEmf : nullptr));
                if (record) recorder.Push(coils, i, k, 4, recordedEmf);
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
            const float dec = decimator.Decimate(m0, m1);
            if (!math::IsFinite(dec))
            {
                decimator2.Reset();
                decimator.Reset();
                jackVolts[i] = 0.0f;
                continue;
            }
            jackVolts[i] = dec;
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
            float formerEmf[coilCount];
            if (bassFading())
                formerEmf[0] = formerEmf[1] = 0.0f;
            stepStrings(emf, formerEmf);
            float recordedEmf[coilCount] {};
            sub[k] = static_cast<float>(stepCircuit(emf, formerEmf, record ? recordedEmf : nullptr));
            if (record) recorder.Push(coils, i, k, 2, recordedEmf);
        }
        if (!math::IsFinite(sub[0]) || !math::IsFinite(sub[1]))
        {
            decimator.Reset();
            jackVolts[i] = 0.0f;
            continue;
        }
        const float dec = decimator.Decimate(sub[0], sub[1]);
        if (!math::IsFinite(dec))
        {
            decimator.Reset();
            jackVolts[i] = 0.0f;
            continue;
        }
        jackVolts[i] = dec;
    }
}

} // namespace basstra
