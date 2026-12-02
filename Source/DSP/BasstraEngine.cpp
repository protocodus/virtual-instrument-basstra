#include "BasstraEngine.h"

#include "DspCompatibility.h"

#include <algorithm>
#include <cmath>

namespace basstra
{
namespace
{
constexpr double pi = 3.14159265358979323846;

// The split coil's halves, centred under their strings at their distances
// from the saddle: the E and A half 149 mm and the D and G half 124 mm. On
// three Fender Precisions (a 1972, a 2011 Road Worn and a Cowpoke, measured
// from the middle of the 12th fret by bassic.de's members: agschaid's
// pickup-position-db) the halves sit 28.0 to 28.4 cm and 30.7 to 31.1 cm
// from it, which on 34 in (43.18 cm from the 12th fret to the bridge) is
// 14.8 to 15.2 and 12.1 to 12.5 cm.
constexpr double bassHalfMetres = 0.149;
constexpr double trebleHalfMetres = 0.124;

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
        return (x * x + 3.0 * radius * radius) / (3.0 * base * std::cbrt(base));
    };
    return term(gap + length) - term(gap);
}

// The string's induced magnetic moment, and so the flux it carries through
// the coil as it moves, grows with the steel in its cross-section; that is
// its mass per length for these nickel-plated steel strings, counting the
// wraps as solid. For the same swing the E then gives 14 dB more than the G.
//
// The absolute coupling depends on the magnet and the turns, which nothing
// here measures, and only the level at the jack depends on it: 1 V per m/s
// under the E is a level convention, not a pickup specification.
constexpr double lowEVoltsPerMetrePerSecond = 1.0;

// How well each pole pair reads its string, over what the gap and the steel
// give. At one finger stroke on every string the rules above put the G far
// under the E; IDMT-SMT-Bass's bass 3, a Yamaha BB604 read through its
// Precision-style split coil alone (its neck setting), holds its strings
// nearer even. Its E clips the recorder at the onset of 11 of 13 takes, so
// each note is read where none does: its level below 1.2 kHz from 0.5 to
// 0.75 s after the onset, median over frets 0 to 12, stands at +3.5, 0, -2.8
// and -1.0 dB on the E, A, D and G (0.05 to 0.3 s, as far as the E's
// clipping lets it be read, gives the same within 0.1 dB). Against this
// model's notes read the same way at one stroke (BasstraPerformerTests'
// testPoleBalance), the poles take up the rest. Nothing here says which part
// of the pickup or the stroke makes the difference, so it stands with the
// poles, as one per string.
constexpr double poleBalanceDb[BassString::stringCount] = {2.28, 0.0, -1.58, 2.85};

double poleBalance(int stringIndex) noexcept
{
    return std::pow(10.0, poleBalanceDb[stringIndex] / 20.0);
}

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
// bass recorded direct sets its own (README, Known gaps).
constexpr double pickupApertureMetres = 0.0045;
constexpr double acrossShare = 0.21;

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
constexpr float inPlaneHeard = 0.15f;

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
constexpr double oversampleBelowHz = 64000.0;

// The halfband lowpass back to the host's rate: a Kaiser-windowed sinc,
// flat within 0.003 dB to 19 kHz at a 44.1 kHz host (0.3 dB at 20 kHz) and
// 68 dB down from 25.1 kHz, where anything it lets through folds back above
// 19 kHz. It delays the jack by 15.5 of the host's samples, 0.35 ms there.
constexpr double halfbandBeta = 6.76;

double besselI0(double x) noexcept
{
    double sum = 1.0, term = 1.0;
    for (int k = 1; k < 100 && term > 1e-15 * sum; ++k)
    {
        const double h = x / (2.0 * k);
        term *= h * h;
        sum += term;
    }
    return sum;
}

} // namespace

double BasstraEngine::coilMetres(int stringIndex) noexcept
{
    return stringIndex < 2 ? bassHalfMetres : trebleHalfMetres;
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
        const double sharp = std::sqrt(alone.tensionRatio(stringIndex));
        // openMetres - setback * w = y puts this fret on its tempered pitch.
        const double w = std::pow(2.0, fret / 12.0) / sharp;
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
// testTunedAtTheOrdinaryStroke, which measured these).
double BasstraEngine::restPitch(int stringIndex) noexcept
{
    constexpr double flatCents[stringCount] = {2.67, 1.76, 1.42, 1.68};
    return std::pow(2.0, -flatCents[stringIndex < 0 ? 0 : stringIndex % stringCount] / 1200.0);
}

void BasstraEngine::prepare(double sampleRate) noexcept
{
    oversampling = sampleRate < oversampleBelowHz ? 2 : 1;
    // The strings, the coil under them and the circuit run at this rate.
    stringRate = sampleRate * oversampling;
    for (int s = 0; s < stringCount; ++s)
    {
        BassString& string = strings[static_cast<size_t>(s)];
        const auto [openMetres, setback] = intonation(s);
        string.setIntonation(openMetres, setback);
        string.setRestPitch(restPitch(s) * masterTune);
        string.prepare(stringRate, s, controlPeriod * oversampling);
        string.setTapAperture(pickupApertureMetres);
        string.setTaps({coilMetres(s)});
        steel[static_cast<size_t>(s)] = static_cast<float>(steelCoupling(s) * poleBalance(s));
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
    circuit.prepare(stringRate);
    {
        // Solid-body bass wood/body warmth coupling (~+3.19 dB below ~360 Hz
        // relative to upper partials, keeping 41..196 Hz within <0.45 dB).
        const double ap = std::tan(pi * 360.0 / stringRate);
        const double az = std::tan(pi * 520.0 / stringRate);
        const double invA0 = 1.0 / (1.0 + ap);
        bodyB0 = (1.0 + az) * invA0;
        bodyB1 = (az - 1.0) * invA0;
        bodyA1 = (ap - 1.0) * invA0;
    }
    neck.prepare(stringRate);
    for (int s = 0; s < stringCount; ++s)
        placeOnNeck(s);
    {
        const double centre = 2.0 * halfbandPairs - 1.0;
        double sum = 0.0;
        for (int j = 0; j < halfbandPairs; ++j)
        {
            const double n = 2.0 * j + 1.0;
            const double r = n / centre;
            const double tap = ((j & 1) != 0 ? -1.0 : 1.0) / (pi * n)
                * besselI0(halfbandBeta * std::sqrt(1.0 - r * r)) / besselI0(halfbandBeta);
            halfband[static_cast<size_t>(j)] = static_cast<float>(tap);
            sum += tap;
        }
        // The pairs carry the other half of the gain at DC.
        for (float& tap : halfband)
            tap = static_cast<float>(tap * 0.25 / sum);
    }
    reset();
}

void BasstraEngine::reset() noexcept
{
    for (int s = 0; s < stringCount; ++s)
    {
        strings[static_cast<size_t>(s)].reset();
        quietSamples[static_cast<size_t>(s)] = quietLimit[static_cast<size_t>(s)];
        resting[static_cast<size_t>(s)] = true;
        swing[static_cast<size_t>(s)] = {};
        swingTop[static_cast<size_t>(s)] = {};
        // reset clears motion, not the held fret and bend. Keep the pickup
        // geometry consistent with the bridge's retained tension.
        updateCoilGeometry(s);
    }
    neck.reset();
    circuit.reset();
    bodyX1 = bodyY1 = 0.0;
    jackHistory.fill(0.0f);
    jackWrite = 0;
    jackQuiet = halfbandHistory;
    phase = 0;
}

void BasstraEngine::setControls(const BassCircuit::Controls& controls) noexcept
{
    circuit.setControls(controls);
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
    constexpr double atFirst = 0.0006, atSeventeenth = 6.0 / 64.0 * 0.0254;
    const auto fromNut = [](double f) {
        return BassString::scaleMetres * (1.0 - std::pow(2.0, -f / 12.0));
    };
    return atFirst + (atSeventeenth - atFirst) * (fromNut(fret) - fromNut(1.0))
        / (fromNut(17.0) - fromNut(1.0));
}

double BasstraEngine::actionStretchMetres(double fret) noexcept
{
    if (fret <= 0.0)
        return 0.0;
    const double length = BassString::scaleMetres;
    const double nut = actionMetres(0.0), saddle = actionMetres(1e9);
    const double toFret = length * (1.0 - std::pow(2.0, -fret / 12.0));
    return std::hypot(toFret, nut) + std::hypot(length - toFret, saddle)
        - std::hypot(length, saddle - nut);
}

void BasstraEngine::setFret(int stringIndex, double fret, bool glide) noexcept
{
    if (stringIndex < 0 || stringIndex >= stringCount)
        return;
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
    setFret(stringIndex, fret);
    strings[static_cast<size_t>(stringIndex)].press(depthMetres, seconds, landingScale);
    quietSamples[static_cast<size_t>(stringIndex)] = 0;
}

void BasstraEngine::liftFromFret(int stringIndex, double kilogramsPerSecond) noexcept
{
    if (stringIndex < 0 || stringIndex >= stringCount)
        return;
    strings[static_cast<size_t>(stringIndex)].setFingerEnd(kilogramsPerSecond);
    if (kilogramsPerSecond > 0.0 && fixedBridge.pressMetres(stringIndex) > 0.0)
    {
        fixedBridge.setPress(stringIndex, 0.0);
        pending[static_cast<size_t>(stringIndex)].changed = true;
    }
    placeOnNeck(stringIndex);
}

void BasstraEngine::setMasterTune(double pitchRatio) noexcept
{
    if (pitchRatio == masterTune)
        return;
    masterTune = pitchRatio;
    for (int s = 0; s < stringCount; ++s)
        strings[static_cast<size_t>(s)].setRestPitch(restPitch(s) * masterTune);
    bridgeMoved = true; // restates every string's tuning
}

void BasstraEngine::setBend(int stringIndex, double pitchRatio) noexcept
{
    if (stringIndex < 0 || stringIndex >= stringCount)
        return;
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
    const double lateralMetres = 0.0022 * std::sqrt(std::min(r * r - 1.0, 1.0));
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
    const double saddle = actionMetres(1e9);
    const double end = fret > 0.0 ? 0.0 : actionMetres(0.0);
    const double setSpeaking = fretMetres(stringIndex, gapSetFret);
    for (int c = 0; c < coilCount; ++c)
    {
        const double x = coilMetres(stringIndex);
        const double share = speaking > 0.0 ? std::min(x / speaking, 1.0) : 0.0;
        constexpr float invPoleSteps = 1.0f / 80.0f;
        const float bend = static_cast<float>(lateralMetres * share / fluxStepMetres);
        bendOffset[static_cast<size_t>(stringIndex)][static_cast<size_t>(c)]
            = 0.5f * bend * bend * invPoleSteps;
        const double raised = fret >= gapSetFret ? 0.0
            : (end - saddle) * share + saddle * std::min(x / setSpeaking, 1.0);
        gapSteps[static_cast<size_t>(stringIndex)][static_cast<size_t>(c)]
            = static_cast<float>((gapMetres(stringIndex) + raised) / fluxStepMetres);
    }
    if (fret >= 19.0)
    {
        strings[static_cast<size_t>(stringIndex)].setFretObstacle(0.272, 0.0);
    }
    else
    {
        const double obsFret = fret <= 15.0 ? 20.0 : std::min(20.0, fret + 2.0);
        const double obsMetres = fretMetres(stringIndex, obsFret);
        const double relief = fret <= 0.0 ? 0.00038 : 0.00050;
        const double clearance = ((fret <= 0.0
            ? actionMetres(obsFret)
            : saddle * (obsMetres / speaking)) + relief) / 0.87;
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
                        double fleshShape) noexcept
{
    if (stringIndex < 0 || stringIndex >= stringCount)
        return;
    BassString& string = strings[static_cast<size_t>(stringIndex)];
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
                 contactWidthMetres, fleshShape);
    // The rails leave out the deflected rest the pluck starts from, so the
    // coils, which read the string's distance from their poles, take it
    // here: the string under them already stands that far aside.
    const double held = strokeMetresPerSecond > 0.0 ? heldShare * forceNewtons : forceNewtons;
    const double topSign = opposedPlanes ? -1.0 : 1.0;
    for (int c = 0; c < coilCount; ++c)
    {
        const double rest = string.restingDeflection(held, coilMetres(stringIndex)) * stringRate;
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
        const float arriving = strings[k].arrive();
        if (strings[k].onFret())
            push[k] = 2.0f * static_cast<float>(strings[k].impedance()) * arriving;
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
        for (int c = 0; c < coilCount; ++c)
        {
            const float v = taps[static_cast<size_t>(c)];
            const float u = alongTop[static_cast<size_t>(c)];
            quiet = quiet && scalarAbs(v) < quietVelocity && scalarAbs(u) < quietVelocity;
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
            d = d < 0.0f ? 0.0f : (d > fluxTableSize - 1.001f ? fluxTableSize - 1.001f : d);
            const int i = static_cast<int>(d);
            const float t = d - static_cast<float>(i);
            const float slope = fluxTable[static_cast<size_t>(i)]
                + t * (fluxTable[static_cast<size_t>(i + 1)] - fluxTable[static_cast<size_t>(i)]);
            emf[c] += steel[k] * slope * (v + inPlaneHeard * u);
        }
        // Asked last: a sounding string is rarely quiet at every coil, and
        // isDriven reads several of the string's fields.
        quiet = quiet && !strings[k].isDriven();
        quietSamples[k] = quiet ? std::min(quietSamples[k] + 1, quietLimit[k]) : 0;
    }
}

double BasstraEngine::stepCircuit(const float (&emf)[coilCount]) noexcept
{
    const double x = circuit.process(emf[0]);
    const double y = bodyB0 * x + bodyB1 * bodyX1 - bodyA1 * bodyY1;
    bodyX1 = x;
    bodyY1 = (x == 0.0 && scalarAbs(y) < 1e-15) ? 0.0 : y;
    return bodyY1;
}

void BasstraEngine::process(float* jackVolts, int samples) noexcept
{
    constexpr int mask = halfbandHistory - 1;
    constexpr int centre = 2 * halfbandPairs - 1;
    for (int i = 0; i < samples; ++i)
    {
        if (phase == 0)
            applyPending();
        phase = (phase + 1) % controlPeriod;

        if (oversampling == 1)
        {
            float emf[coilCount] {};
            stepStrings(emf);
            jackVolts[i] = static_cast<float>(stepCircuit(emf));
            continue;
        }
        float sub[2] {};
        for (int k = 0; k < 2; ++k)
        {
            float emf[coilCount] {};
            stepStrings(emf);
            const float s = static_cast<float>(stepCircuit(emf));
            sub[k] = s;
            jackWrite = (jackWrite + 1) & mask;
            jackHistory[static_cast<size_t>(jackWrite)] = s;
            jackHistory[static_cast<size_t>(jackWrite + halfbandHistory)] = s;
        }
        if (sub[0] == 0.0f && sub[1] == 0.0f)
        {
            if (jackQuiet < halfbandHistory)
                jackQuiet += 2;
            if (jackQuiet >= halfbandHistory)
            {
                jackVolts[i] = 0.0f;
                continue;
            }
        }
        else
            jackQuiet = 0;
        int middle = (jackWrite - centre) & mask;
        if (middle < centre)
            middle += halfbandHistory;
        const float* const hPtr = jackHistory.data() + middle;
        float y = 0.5f * hPtr[0];
        for (int j = 0; j < halfbandPairs; ++j)
        {
            const int offset = 2 * j + 1;
            y += halfband[static_cast<size_t>(j)] * (hPtr[offset] + hPtr[-offset]);
        }
        jackVolts[i] = y;
    }
}

} // namespace basstra
