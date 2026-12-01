// The Stratocaster string against the physics it claims. Pitches are checked
// against equal temperament from A4 = 440 Hz, partials against the stiff
// string's f_n = n f sqrt(1 + B n^2), decays against the construction table,
// and the pick, pickup and damper positions against the nodes a point on an
// ideal string has: a pluck or a pickup at 1/k of the length neither excites
// nor hears harmonic k.
#include "DSP/BassString.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <memory>
#include <utility>
#include <vector>

namespace
{
using basstra::BassString;

int failures = 0;

void check(bool condition, const char* what)
{
    if (!condition)
    {
        ++failures;
        std::printf("FAIL: %s\n", what);
    }
}

constexpr double pi = 3.14159265358979323846;
constexpr double neckMetres = 0.162;   // L/4 from the bridge
constexpr double bridgeMetres = 0.041;
constexpr double pickMetres = 0.13;
// The string's pitch rises with its energy (testTensionModulation), as the
// square of the pluck force: 1.5 N starts the open low E 6 cents sharp.
// Tuning, decay and node checks are of the small-amplitude string, plucked
// where that rise is under a hundredth of a cent.
constexpr double lightNewtons = 0.05;

std::unique_ptr<BassString> makeString(double rate, int index, double fret)
{
    auto string = std::make_unique<BassString>();
    string->prepare(rate, index);
    string->setTaps({neckMetres, 0.098, bridgeMetres});
    string->setTuning(fret, 1.0);
    return string;
}

// Velocity under each tap for `seconds`, from tap `tap`.
std::vector<float> run(BassString& string, double rate, double seconds, int tap)
{
    // Decimal durations such as 0.7 s at 44.1 kHz can multiply to one ULP
    // below an integer. Truncation then leaves a spectral window one sample
    // beyond the allocation, even though its requested end is 0.7 s too.
    std::vector<float> out(static_cast<size_t>(std::llround(seconds * rate)));
    std::array<float, BassString::tapCount> taps {};
    std::array<float, BassString::tapCount> alongTop {};
    for (float& sample : out)
    {
        string.process(taps, alongTop);
        sample = taps[static_cast<size_t>(tap)];
    }
    return out;
}

// Hann-windowed DTFT magnitude of x[start, start + length) at f.
double magnitude(const std::vector<float>& x, double rate, double startSeconds,
                 double lengthSeconds, double f)
{
    const int start = static_cast<int>(startSeconds * rate);
    const int length = static_cast<int>(lengthSeconds * rate);
    const bool inside = start >= 0 && length > 0
        && static_cast<size_t>(start + length) <= x.size();
    check(inside, "the spectral measurement window is inside its rendered audio");
    if (!inside)
        return 0.0;
    std::complex<double> sum = 0.0;
    const std::complex<double> step = std::polar(1.0, -2.0 * pi * f / rate);
    std::complex<double> phasor = std::polar(1.0, -2.0 * pi * f * start / rate);
    for (int i = 0; i < length; ++i)
    {
        const double window = 0.5 - 0.5 * std::cos(2.0 * pi * (i + 0.5) / length);
        sum += static_cast<double>(x[static_cast<size_t>(start + i)]) * window * phasor;
        phasor *= step;
    }
    return std::abs(sum);
}

double decibels(double value) { return 20.0 * std::log10(value + 1e-30); }

// The spectral peak of x[start, start + length) within `span` Hz of
// `guess`, by golden-section search.
double peakFrequency(const std::vector<float>& x, double rate, double startSeconds,
                     double lengthSeconds, double guess, double span)
{
    double low = guess - span, high = guess + span;
    for (int i = 0; i < 32; ++i)
    {
        const double a = low + 0.382 * (high - low);
        const double b = low + 0.618 * (high - low);
        if (magnitude(x, rate, startSeconds, lengthSeconds, a)
            < magnitude(x, rate, startSeconds, lengthSeconds, b))
            low = a;
        else
            high = b;
    }
    return 0.5 * (low + high);
}

double peakFrequency(const std::vector<float>& x, double rate, double guess,
                     double span)
{
    return peakFrequency(x, rate, 0.2, 0.5, guess, span);
}

double cents(double measured, double expected)
{
    return 1200.0 * std::log2(measured / expected);
}

// MIDI notes of standard tuning, low E to high E.
constexpr int openNotes[BassString::stringCount] = {40, 45, 50, 55, 59, 64};

double equalTempered(int note) { return 440.0 * std::pow(2.0, (note - 69) / 12.0); }

void testTuningAndStiffness(double rate)
{
    double worstFundamental = 0.0, worstPartial = 0.0;
    for (int s = 0; s < BassString::stringCount; ++s)
        for (int fret : {0, 5, 12, 19, 21})
        {
            auto string = makeString(rate, s, fret);
            string->pluck(lightNewtons, pickMetres, 0.0002);
            const auto y = run(*string, rate, 0.7, 0);
            const double f0 = equalTempered(openNotes[s] + fret);
            const double measured = peakFrequency(y, rate, f0, 2.0);
            const double error = std::abs(cents(measured, f0));
            worstFundamental = error > worstFundamental ? error : worstFundamental;

            // B grows with the inverse square of the speaking length.
            const double b = BassString::construction(s).stiffness
                * std::pow(2.0, fret / 6.0);
            for (int n = 2; n <= 15; ++n)
            {
                const double fn = n * f0 * std::sqrt((1.0 + b * n * n) / (1.0 + b));
                if (fn > 4000.0)
                    break;
                // The neck tap sits at L/4 of the open string only.
                if (fret == 0 && n % 4 == 0)
                    continue;
                // The pick at L/5 leaves harmonic 5 and 10 too weak to place.
                if (fret == 0 && n % 5 == 0)
                    continue;
                const double partial = peakFrequency(y, rate, fn, 3.0);
                const double e = std::abs(cents(partial, fn));
                worstPartial = e > worstPartial ? e : worstPartial;
            }
        }
    std::printf("%.0f Hz: fundamentals within %.3f cents, partials within "
                "%.2f cents\n",
                rate, worstFundamental, worstPartial);
    check(worstFundamental < 0.5, "every fret is in tune");
    // Four identical first-order allpass sections cannot follow the stiffest
    // string across the band: the low E from fret 11 up keeps some low
    // partials 5 to 7.4 cents sharp of the stiff string (fret 18, partial 3:
    // 16.6 against 9.2 cents over harmonic), at a least-squares and at a
    // minimax fit alike; the other five strings stay within 2.8 cents. That
    // is under the 1 % (17 cents) listeners need to hear one low partial
    // mistuned (Moore, Peters and Glasberg, JASA 77, 1985).
    check(worstPartial < 8.0, "partials follow the stiff string");
}

// The wraps' lowpass as the table states it: the one pole that loses
// wrapLoss at wrapHz on the open string, dB/s at hz.
double wrapLoss(const BassString::Construction& spec, double rate, double hz)
{
    if (spec.wrapLoss <= 0.0)
        return 0.0;
    const double atWrap = std::sin(pi * BassString::wrapHz / rate);
    const double k = (std::pow(10.0, spec.wrapLoss / spec.openHz / 10.0) - 1.0) / (4.0 * atWrap * atWrap);
    const double p = ((2.0 * k + 1.0) - std::sqrt(4.0 * k + 1.0)) / (2.0 * k);
    const double at = std::sin(pi * hz / rate);
    return 10.0 * std::log10(1.0 + 4.0 * p * at * at / ((1.0 - p) * (1.0 - p))) * spec.openHz;
}

// The strongest partial n in [first, last] and its decay, dB/s, read over
// about 30 dB of its fall from 50 ms. The pick and the tap leave some
// partials 70 dB down, and the dispersion is fitted under 4 kHz, so each is
// found where it sounds.
struct TopRead
{
    double hz;
    int n;
    double fall;
};
template <typename PartialHz>
TopRead readTop(const std::vector<float>& y, double rate, double f0, PartialHz partialHz,
                int first, int last, double expected)
{
    TopRead best {0.0, first, 0.0};
    double bestEarly = 0.0;
    for (int n = first; n <= last; ++n)
    {
        const double fn = peakFrequency(y, rate, 0.05, 0.1, partialHz(n), 0.3 * f0);
        const double early = magnitude(y, rate, 0.05, 0.1, fn);
        if (early > bestEarly)
        {
            bestEarly = early;
            best.hz = fn;
            best.n = n;
        }
    }
    const double span = std::min(0.6, 30.0 / expected);
    best.fall = (decibels(bestEarly) - decibels(magnitude(y, rate, 0.05 + span, 0.1, best.hz))) / span;
    return best;
}

// The fret seen by a partial at f on a string of impedance z: the neck under
// it yields toward the poles, Y the sum over its modes of
// G (w/Q) s / (s^2 + (w/Q) s + w^2) at s = j 2 pi f, and the end reflects
// -(1 - zY) / (1 + zY). Returned without the sign.
std::complex<double> fretReflection(double z, double f)
{
    const std::complex<double> s(0.0, 2.0 * pi * f);
    std::complex<double> y = 0.0;
    for (const BassString::NeckMode& mode : BassString::neckModes)
    {
        const double w = 2.0 * pi * mode.hz;
        const double band = w / mode.q;
        y += mode.conductance * band * s / (s * s + band * s + w * w);
    }
    return (1.0 - z * y) / (1.0 + z * y);
}

// The yielding fret's pull on partial f of a note at f0, as a fraction of its
// frequency: the loop takes out the fret's phase delay at the fundamental, so
// only the difference is left, once a round trip.
double neckPull(double z, double f, double f0)
{
    const double residual = -std::arg(fretReflection(z, f)) / (2.0 * pi * f)
        + std::arg(fretReflection(z, f0)) / (2.0 * pi * f0);
    return 1.0 / (1.0 + residual * f0) - 1.0;
}

// What the yielding fret takes from partial f over the given seconds, dB.
double neckLoss(double z, double f, double f0, double seconds)
{
    return -decibels(std::abs(fretReflection(z, f))) * f0 * seconds;
}

// The table's decays at the fundamental, the eighth harmonic and the top,
// with the wraps and the neck the open string is stopped on at the nut on
// top: the table is what the string loses on its own.
void testDecay()
{
    const double rate = 48000.0;
    double worst = 0.0, worstTop = 0.0;
    for (int s = 0; s < BassString::stringCount; ++s)
    {
        const auto& spec = BassString::construction(s);
        auto string = makeString(rate, s, 0);
        string->pluck(lightNewtons, pickMetres, 0.0002);
        const auto y = run(*string, rate, 2.4, 2);
        const double b = spec.stiffness;
        auto partialHz = [&](int n) { return n * spec.openHz * std::sqrt((1.0 + b * n * n) / (1.0 + b)); };
        for (int n : {1, 8})
        {
            const double early = magnitude(y, rate, 0.3, 0.5, partialHz(n));
            const double late = magnitude(y, rate, 1.8, 0.5, partialHz(n));
            const double t60 = 60.0 * 1.5 / (decibels(early) - decibels(late));
            const double want = 60.0
                / (60.0 / (n == 1 ? spec.t60Fundamental : spec.t60EighthHarmonic) + wrapLoss(spec, rate, partialHz(n))
                   + neckLoss(string->impedance(), partialHz(n), spec.openHz, 1.0));
            const double error = std::abs(t60 / want - 1.0);
            worst = error > worst ? error : worst;
        }
        // The top of a plain string: the strongest of the four partials
        // under highHz. It may sit a few hundred hertz off the design point
        // and the fret-end interpolator adds its own few dB/s there
        // (BassString.h), so it is held to 4 dB/s of the table. A wound
        // string's top is its wraps' (testWraps).
        if (spec.wrapLoss > 0.0)
            continue;
        int high = 1;
        while (partialHz(high + 1) < spec.highHz)
            ++high;
        const TopRead top = readTop(y, rate, spec.openHz, partialHz, high - 3, high, 60.0 / spec.t60High);
        const double topError = std::abs(top.fall - 60.0 / spec.t60High);
        worstTop = topError > worstTop ? topError : worstTop;
    }
    std::printf("open-string T60s within %.1f %% of the table at the fundamental and eighth harmonic, "
                "the top within %.1f dB/s\n", 100.0 * worst, worstTop);
    check(worst < 0.1, "open strings decay as the table says");
    check(worstTop < 4.0, "the open strings' top decays as the table says");
}

// The wraps on a wound string: the strongest partial within two of wrapHz
// loses the wraps' share on top of a first-order loss, whose decibels move
// one way across frequency and so lie between the eighth harmonic's and the
// top's. Those are losses a trip, at the fundamental's trip rate; up there a
// stiff string's partials sit further apart, their trip is shorter, and they
// lose more each second, by up to the ideal stiff string's spacing over the
// fundamental.
void testWraps()
{
    const double rate = 48000.0;
    double worst = 0.0;
    for (int s = 0; s < BassString::stringCount; ++s)
    {
        const auto& spec = BassString::construction(s);
        if (spec.wrapLoss <= 0.0)
            continue;
        auto string = makeString(rate, s, 0);
        string->pluck(lightNewtons, pickMetres, 0.0002);
        const auto y = run(*string, rate, 0.8, 2);
        const double b = spec.stiffness;
        auto partialHz = [&](int n) { return n * spec.openHz * std::sqrt((1.0 + b * n * n) / (1.0 + b)); };
        const int centre = static_cast<int>(std::lround(BassString::wrapHz / partialHz(1)));
        const double low = 60.0 / spec.t60EighthHarmonic, high = 60.0 / spec.t60High;
        const TopRead read = readTop(y, rate, spec.openHz, partialHz, centre - 2, centre + 2,
                                     high + wrapLoss(spec, rate, BassString::wrapHz));
        const double wraps = wrapLoss(spec, rate, read.hz);
        const double bn = b * read.n * read.n;
        const double spread = (std::sqrt(1.0 + bn) + bn / std::sqrt(1.0 + bn)) / std::sqrt(1.0 + b);
        const double least = wraps + low, most = (wraps + high) * spread;
        const double outside = read.fall < least ? least - read.fall : (read.fall > most ? read.fall - most : 0.0);
        std::printf("string %d at %.0f Hz: %.1f dB/s, the wraps %.1f a trip, between %.1f and %.1f\n",
                    s, read.hz, read.fall, wraps, least, most);
        worst = outside > worst ? outside : worst;
    }
    // The fret-end interpolator adds its own few dB/s (testDecay).
    check(worst < 4.0, "the wound strings lose their top to the wraps");
}

// A finger sliding along the wound low E rides over its wraps: the rub's
// line moves with the speed, at speed over the wrap's pitch, and stops
// when the finger does.
void testRub()
{
    const double rate = 48000.0;
    const double wrap = BassString::construction(0).wrapMetres;
    const auto rubAt = [&](double speed, bool& stops) {
        auto string = makeString(rate, 0, 0);
        string->rub(0.5, speed, 1.0);
        const auto y = run(*string, rate, 0.4, 2);
        string->rub(0.5, 0.0, 1.0);
        run(*string, rate, 0.01, 2);
        stops = !string->isRubbing();
        return y;
    };
    bool fastStops = false, slowStops = false;
    const auto fast = rubAt(0.5, fastStops), slow = rubAt(0.35, slowStops);
    const double fastHz = 0.5 / wrap, slowHz = 0.35 / wrap;
    const auto db = [&](const std::vector<float>& y, double f) {
        return 20.0 * std::log10(magnitude(y, rate, 0.1, 0.3, f) + 1e-30);
    };
    std::printf("rub at 0.5 m/s: %.1f dB at %.0f Hz, at 0.35 m/s %.1f dB there; "
                "at %.0f Hz %.1f and %.1f dB\n",
                db(fast, fastHz), fastHz, db(slow, fastHz), slowHz, db(fast, slowHz), db(slow, slowHz));
    check(db(fast, fastHz) > db(slow, fastHz) + 6.0 && db(slow, slowHz) > db(fast, slowHz) + 6.0,
          "a rub on a wound string sings at its speed over the wrap");
    check(fastStops && slowStops, "the rub stops when the finger does");
}

// The two planes of the swing: the one along the top reflects as a string
// inPlaneShortening shorter, so every partial of it sits that share of the
// speaking length sharp, and it loses what the other loses each trip.

void testSecondPlane()
{
    const double rate = 48000.0;
    double worstSplit = 0.0, worstDecay = 0.0;
    for (int s : {0, 3, 5})
        for (int fret : {0, 7, 12})
        {
            auto string = makeString(rate, s, fret);
            string->pluck(lightNewtons, pickMetres, 0.0002);
            std::vector<float> poles, top;
            std::array<float, BassString::tapCount> taps {};
            std::array<float, BassString::tapCount> alongTop {};
            for (int i = 0; i < static_cast<int>(2.4 * rate); ++i)
            {
                string->process(taps, alongTop);
                poles.push_back(taps[2]);
                top.push_back(alongTop[2]);
            }
            const double speaking = BassString::scaleMetres * std::pow(2.0, -fret / 12.0);
            const double want = BassString::inPlaneShortening / speaking;
            const double f0 = equalTempered(openNotes[s] + fret);
            const double b = BassString::construction(s).stiffness * std::pow(2.0, fret / 6.0);
            const double z = string->impedance();
            for (int n : {1, 3})
            {
                const double fn = n * f0 * std::sqrt((1.0 + b * n * n) / (1.0 + b));
                const double fp = peakFrequency(poles, rate, 0.2, 2.0, fn, 3.0);
                // Searched about where it should be: 4 Hz up at the 12th
                // fret's third partial on the high E. The fret yields only
                // under the swing toward the poles, which it pulls.
                const double split = (1.0 + want) * (1.0 - neckPull(z, fn, f0)) - 1.0;
                const double ft = peakFrequency(top, rate, 0.2, 2.0, fp * (1.0 + split), 1.0);
                const double error = std::abs((ft / fp - 1.0) / split - 1.0);
                worstSplit = error > worstSplit ? error : worstSplit;
                const double lostPoles = decibels(magnitude(poles, rate, 0.3, 0.5, fp))
                    - decibels(magnitude(poles, rate, 1.8, 0.5, fp));
                const double lostTop = decibels(magnitude(top, rate, 0.3, 0.5, ft))
                    - decibels(magnitude(top, rate, 1.8, 0.5, ft));
                const double d = std::abs(lostTop / (lostPoles - neckLoss(z, fp, f0, 1.5)) - 1.0);
                worstDecay = d > worstDecay ? d : worstDecay;
            }
        }
    std::printf("the in-plane swing: split within %.1f %% of its shortfall, decay within "
                "%.1f %%\n", 100.0 * worstSplit, 100.0 * worstDecay);
    check(worstSplit < 0.05, "the swing along the top sits sharp by its shortfall");
    check(worstDecay < 0.02, "the swing along the top decays as the other does, less the neck");
}

void testOpposedPlanes()
{
    // A stroke at the other tilt sends the swing along the top off the other
    // way, and changes nothing toward the poles; with the push and without.
    const double rate = 48000.0;
    bool polesSame = true, topMirrored = true, topMoves = false;
    for (double stroke : {0.0, 1.5})
    {
        auto alike = makeString(rate, 1, 5), opposed = makeString(rate, 1, 5);
        alike->pluck(1.5, pickMetres, 0.0002, stroke);
        opposed->pluck(1.5, pickMetres, 0.0002, stroke, true);
        std::array<float, BassString::tapCount> pa {}, ta {}, po {}, to {};
        for (int i = 0; i < static_cast<int>(0.3 * rate); ++i)
        {
            alike->process(pa, ta);
            opposed->process(po, to);
            for (int k = 0; k < BassString::tapCount; ++k)
            {
                polesSame = polesSame && pa[static_cast<size_t>(k)] == po[static_cast<size_t>(k)];
                topMirrored = topMirrored && ta[static_cast<size_t>(k)] == -to[static_cast<size_t>(k)];
                topMoves = topMoves || ta[static_cast<size_t>(k)] != 0.0f;
            }
        }
    }
    check(polesSame, "the tilt leaves the swing toward the poles as it is");
    check(topMirrored && topMoves, "the other tilt sends the swing along the top the other way");
}

void testRepickTiltKeepsThePreviousForce()
{
    // Turning a pick that applies no new force cannot reverse any part of
    // the preceding stroke. In particular, the first stroke's 5 Hz blocked
    // force is still settling 20 ms later. Also interrupt its release and
    // its push: completing that old contact belongs to its OLD tilt.
    const double rate = 48000.0;
    for (double stroke : {0.0, 1.5})
        for (int wait : {1, 960})
        {
            auto alike = makeString(rate, 1, 5), opposed = makeString(rate, 1, 5);
            alike->pluck(1.5, pickMetres, 0.0008, stroke);
            opposed->pluck(1.5, pickMetres, 0.0008, stroke);
            run(*alike, rate, wait / rate, 0);
            run(*opposed, rate, wait / rate, 0);
            alike->pluck(0.0, pickMetres, 0.0002, 0.0, false);
            opposed->pluck(0.0, pickMetres, 0.0002, 0.0, true);
            std::array<float, BassString::tapCount> pa {}, ta {}, po {}, to {};
            bool same = true;
            for (int i = 0; i < 4800; ++i)
            {
                alike->process(pa, ta);
                opposed->process(po, to);
                same = same && pa == po && ta == to;
            }
            check(same, "a new tilt cannot turn the previous stroke's remaining force");
        }
}

void testDamperGeometryHasNoHistory()
{
    // A harmonic touch is a fractional point, whereas the finger laid over
    // it at key-up covers a finite span. The resulting contact must be the
    // same whether or not a fractional point was configured before it.
    // This is reachable when a harmonic is released before its touch lifts.
    for (double rate : {48000.0, 96000.0})
        for (int s : {0, 5})
        {
            auto touched = makeString(rate, s, 0), plain = makeString(rate, s, 0);
            touched->setDamper(1, 0.29, 0.5);
            for (BassString* string : {touched.get(), plain.get()})
            {
                string->setDamper(1, 0.07, 2.0, 0.025);
                string->pluck(lightNewtons, pickMetres, 0.0002);
            }
            check(run(*touched, rate, 0.1, 0) == run(*plain, rate, 0.1, 0),
                  "a finite finger contact forgets a preceding fractional point");
        }
}

double dashpotDecayPerSecond(double impedance, double resistance, double x,
                             double length, double waveSpeed);

void testFractionalContactResistance()
{
    // Farther than L/8 from the saddle, placeDampers uses the fractional
    // contact rather than its near-saddle spring correction. The previous
    // 7.5-sample fixture was in that near-saddle branch and did not exercise
    // fractional scattering at all. A weak contact's extra fundamental
    // decay follows the complex wave-equation root independently of the
    // interpolation's alignment; a half-grid point must not double R.
    for (double rate : {48000.0, 96000.0})
    {
        const auto& spec = BassString::construction(0);
        const double speed = 2.0 * BassString::scaleMetres * spec.openHz;
        const double impedance = spec.kilogramsPerMetre * speed;
        for (double fraction : {0.0, 0.5})
        {
            const double x = (std::floor(0.29 * rate / speed) + fraction) * speed / rate;
            const auto loss = [&](double resistance) {
                auto string = makeString(rate, 0, 0);
                string->setDamper(1, x, resistance);
                string->pluck(lightNewtons, pickMetres, 0.0002);
                const auto y = run(*string, rate, 1.3, 2);
                return (decibels(magnitude(y, rate, 0.2, 0.2, spec.openHz))
                        - decibels(magnitude(y, rate, 1.0, 0.2, spec.openHz))) / 0.8;
            };
            const double free = loss(0.0);
            for (double resistance : {0.001, 0.005})
            {
                const double actual = loss(resistance) - free;
                const double expected = 20.0 / std::log(10.0)
                    * dashpotDecayPerSecond(impedance, resistance, x,
                                             BassString::scaleMetres, speed);
                std::printf("%.0f Hz fractional contact %.1f: %.3f dB/s, theory %.3f\n",
                            rate, fraction, actual, expected);
                check(std::abs(actual / expected - 1.0) < 0.03,
                      "fractional contacts retain their physical resistance between samples");
            }
        }
    }
}

void testResetRubbing()
{
    auto used = makeString(48000.0, 0, 0), fresh = makeString(48000.0, 0, 0);
    used->rub(0.1, 0.5, 1.0);
    run(*used, 48000.0, 0.037, 0);
    used->reset();
    used->rub(0.1, 0.5, 1.0);
    fresh->rub(0.1, 0.5, 1.0);
    check(run(*used, 48000.0, 0.1, 0) == run(*fresh, 48000.0, 0.1, 0),
          "reset restarts the deterministic finger roughness");
}

void testFingerForceDoesNotFollowThePick()
{
    // The fretting hand has its own contact direction. A pick with zero
    // force cannot turn that contact merely by changing the picking hand's
    // tilt, including while the finger rides the string's wraps.
    for (int s : {0, 5})
        for (int phase : {0, 1, 2}) // beginning, running, and easing off
        {
            auto alike = makeString(48000.0, s, 5), opposed = makeString(48000.0, s, 5);
            for (BassString* string : {alike.get(), opposed.get()})
            {
                string->rub(0.1, 0.5, 1.0);
                if (phase > 0)
                    run(*string, 48000.0, 0.01, 0);
                if (phase == 2)
                {
                    string->rub(0.1, 0.0, 1.0);
                    run(*string, 48000.0, 5.0 / 48000.0, 0);
                }
            }
            alike->pluck(0.0, pickMetres, 0.0002, 0.0, false);
            opposed->pluck(0.0, pickMetres, 0.0002, 0.0, true);
            bool same = true, moving = false;
            for (int i = 0; i < 4800; ++i)
            {
                std::array<float, BassString::tapCount> pa {}, ta {}, po {}, to {};
                alike->process(pa, ta);
                opposed->process(po, to);
                same = same && pa == po && ta == to;
                moving = moving || ta[0] != 0.0f;
            }
            check(same && moving, "a force-free pick cannot turn the fretting finger's excitation");
        }
}

void testNeck()
{
    // Partials at the neck's resonance: what the poles' swing loses over
    // the top's is what the string equation gives a fret that yields.
    const double rate = 48000.0;
    struct Case { int string, fret, n; };
    double worst = 0.0, least = 1e9;
    for (const Case c : {Case {5, 5, 1}, Case {4, 9, 1}, Case {2, 7, 2}, Case {0, 9, 3}})
    {
        auto string = makeString(rate, c.string, c.fret);
        string->pluck(lightNewtons, pickMetres, 0.0002);
        std::vector<float> poles, top;
        std::array<float, BassString::tapCount> taps {};
        std::array<float, BassString::tapCount> alongTop {};
        for (int i = 0; i < static_cast<int>(2.4 * rate); ++i)
        {
            string->process(taps, alongTop);
            poles.push_back(taps[2]);
            top.push_back(alongTop[2]);
        }
        const double f0 = equalTempered(openNotes[c.string] + c.fret);
        const double b = BassString::construction(c.string).stiffness * std::pow(2.0, c.fret / 6.0);
        const double fn = c.n * f0 * std::sqrt((1.0 + b * c.n * c.n) / (1.0 + b));
        const double fp = peakFrequency(poles, rate, 0.2, 2.0, fn, 3.0);
        const double ft = peakFrequency(top, rate, 0.2, 2.0, fn, 3.0);
        const double extra = (decibels(magnitude(poles, rate, 0.3, 0.5, fp))
                              - decibels(magnitude(poles, rate, 1.8, 0.5, fp)))
            - (decibels(magnitude(top, rate, 0.3, 0.5, ft))
               - decibels(magnitude(top, rate, 1.8, 0.5, ft)));
        const double theory = neckLoss(string->impedance(), fp, f0, 1.5);
        std::printf("neck: string %d fret %d partial %d at %.0f Hz loses %.2f dB/s more toward "
                    "the poles, string theory %.2f\n",
                    c.string, c.fret, c.n, fp, extra / 1.5, theory / 1.5);
        const double e = std::abs(extra / theory - 1.0);
        worst = e > worst ? e : worst;
        least = theory < least ? theory : least;
    }
    check(least > 1.5 * 1.5, "the neck's resonance takes a dead note's sustain");
    check(worst < 0.05, "the fret yields as the string equation says");
}

// A share of each string's loss goes per second rather than per round trip,
// so an octave up the neck a partial loses 2 - a times what the open
// string's partial at the same frequency loses, not twice: open partial 10
// against partial 5 at fret 12, less what the yielding fret takes per trip,
// and times what the finger behind the fret takes (fretFingerLoss).
void testPerSecondLoss()
{
    const double rate = 48000.0;
    double worst = 0.0;
    for (int s : {0, 2, 3, 5})
    {
        const auto& spec = BassString::construction(s);
        const double a = spec.wound ? BassString::woundPerSecondShare : BassString::plainPerSecondShare;
        double decay[2] {}, f = 0.0;
        for (int fret : {0, 12})
        {
            auto string = makeString(rate, s, fret);
            // 90 mm keeps both notes clear of a pick node at this partial.
            string->pluck(lightNewtons, 0.09, 0.0002);
            const auto y = run(*string, rate, 2.4, 2);
            const double f0 = equalTempered(openNotes[s] + fret);
            const int n = fret == 0 ? 10 : 5;
            const double b = spec.stiffness * std::pow(2.0, fret / 6.0);
            const double fn = peakFrequency(y, rate, n * f0 * std::sqrt((1.0 + b * n * n) / (1.0 + b)), 3.0);
            f = fn;
            const double lost = decibels(magnitude(y, rate, 0.3, 0.5, fn)) - decibels(magnitude(y, rate, 1.8, 0.5, fn));
            decay[fret == 0 ? 0 : 1] = lost / 1.5 - neckLoss(string->impedance(), fn, f0, 1.0);
        }
        const double want = (2.0 - a) * BassString::fretFingerLoss;
        const double ratio = decay[1] / decay[0];
        const double e = std::abs(ratio / want - 1.0);
        std::printf("string %d at %.0f Hz: fret 12 loses %.2f times the open string, want %.2f\n", s, f, ratio, want);
        worst = e > worst ? e : worst;
    }
    check(worst < 0.05, "a fretted note loses the per-second share for as long as its trip");
}

void testNodes()
{
    const double rate = 48000.0;
    for (int s : {0, 5})
    {
        const double f0 = BassString::construction(s).openHz;
        const double b = BassString::construction(s).stiffness;
        const auto partial = [&](int n) {
            return n * f0 * std::sqrt((1.0 + b * n * n) / (1.0 + b));
        };
        auto string = makeString(rate, s, 0);
        string->pluck(lightNewtons, BassString::scaleMetres / 5.0, 0.00005);
        std::vector<float> neck, bridge;
        std::array<float, BassString::tapCount> taps {};
        std::array<float, BassString::tapCount> alongTop {};
        for (int i = 0; i < static_cast<int>(0.6 * rate); ++i)
        {
            string->process(taps, alongTop);
            neck.push_back(taps[0]);
            bridge.push_back(taps[2]);
        }
        const auto level = [&](const std::vector<float>& x, int n) {
            return decibels(magnitude(x, rate, 0.05, 0.5, partial(n)));
        };
        const double around5 = 0.5 * (level(bridge, 4) + level(bridge, 6));
        check(level(bridge, 5) < around5 - 30.0,
              "a pluck at L/5 leaves harmonic 5 out");
        const double around4 = 0.5 * (level(neck, 3) + level(neck, 6));
        check(level(neck, 4) < around4 - 30.0,
              "a pickup at L/4 does not hear harmonic 4");
    }
}

void testTouchHarmonic()
{
    // A finger resting at the 12th fret, lightly enough to let the string
    // ring on either side of it, is a node for the even harmonics only.
    const double rate = 48000.0;
    auto string = makeString(rate, 0, 0);
    string->pluck(1.5, pickMetres, 0.0002);
    string->setDamper(1, BassString::scaleMetres / 2.0, 50.0);
    const auto y = run(*string, rate, 1.2, 2);
    const double f0 = BassString::construction(0).openHz;
    const double b = BassString::construction(0).stiffness;
    const auto level = [&](int n) {
        return decibels(magnitude(y, rate, 0.6, 0.5,
                                  n * f0 * std::sqrt((1.0 + b * n * n) / (1.0 + b))));
    };
    check(level(1) < level(2) - 40.0 && level(3) < level(2) - 40.0,
          "a touch at the 12th fret leaves the octave harmonic");
}

// Expected decay rate of the fundamental from a dashpot alone: the complex
// root k near pi/L of Z sin(kL) + jR sin(k x) sin(k (L - x)) = 0, the ideal
// string fixed at both ends with the dashpot's force jump at x. The amplitude
// falls as exp(-Im(k) c t).
double dashpotDecayPerSecond(double impedance, double resistance, double x,
                             double length, double waveSpeed)
{
    using Complex = std::complex<double>;
    const Complex j(0.0, 1.0);
    Complex k = pi / length;
    for (int i = 0; i < 40; ++i)
    {
        const Complex f = impedance * std::sin(k * length)
            + j * resistance * std::sin(k * x) * std::sin(k * (length - x));
        const Complex df = impedance * length * std::cos(k * length)
            + j * resistance
                * (x * std::cos(k * x) * std::sin(k * (length - x))
                   + (length - x) * std::sin(k * x) * std::cos(k * (length - x)));
        k -= f / df;
    }
    return k.imag() * waveSpeed;
}

void testPalm()
{
    const double rate = 48000.0;
    const auto& spec = BassString::construction(0);
    const double waveSpeed = 2.0 * BassString::scaleMetres * spec.openHz;
    const double impedance = spec.kilogramsPerMetre * waveSpeed, sample = waveSpeed / rate;
    const auto decayDbPerSecond = [&](double x, double resistance, double width) {
        auto string = makeString(rate, 0, 0);
        string->setDamper(0, x, resistance, width);
        string->pluck(lightNewtons, pickMetres, 0.0002);
        const auto y = run(*string, rate, 2.4, 2);
        return (decibels(magnitude(y, rate, 0.3, 0.5, spec.openHz))
                - decibels(magnitude(y, rate, 1.8, 0.5, spec.openHz)))
            / 1.5;
    };
    const double undamped = decayDbPerSecond(0.0, 0.0, 0.0);
    // A dashpot near the bridge, on a sample point and between two.
    for (double samples : {7.0, 7.4})
        for (double resistance : {0.1, 0.3, 1.0})
        {
            const double x = samples * sample;
            const double extra = decayDbPerSecond(x, resistance, 0.0) - undamped;
            const double want = 20.0 / std::log(10.0)
                * dashpotDecayPerSecond(impedance, resistance, x, BassString::scaleMetres,
                                        waveSpeed);
            std::printf("dashpot %.1f kg/s at %.1f mm: %.3f dB/s, string theory %.3f dB/s\n",
                        resistance, 1000.0 * x, extra, want);
            check(std::abs(extra / want - 1.0) < 0.01,
                  "a dashpot on the string damps it as the string equation says");
        }
    // A light contact nine samples wide damps as its nine points would, each
    // with a ninth of its resistance.
    const double resistance = 0.3;
    double want = 0.0;
    for (int k = 16; k <= 24; ++k)
        want += 20.0 / std::log(10.0)
            * dashpotDecayPerSecond(impedance, resistance / 9.0, k * sample,
                                    BassString::scaleMetres, waveSpeed);
    const double extra = decayDbPerSecond(20.0 * sample, resistance, 9.0 * sample) - undamped;
    std::printf("contact %.1f kg/s over %.1f mm: %.3f dB/s, its points %.3f dB/s\n", resistance,
                9000.0 * sample, extra, want);
    check(std::abs(extra / want - 1.0) < 0.01, "a contact damps as the points it covers");
}

void testTensionModulation()
{
    // A swinging string is stretched: with energy E its tension rises by
    // EA E / (2 L T) and its pitch by EA E / (4 L T^2), so a hard pluck
    // starts sharp and settles as it decays (Legge and Fletcher, JASA 76,
    // 1984). Here EA is the steel's 207 GPa over the area pi d^2 / 4 of a
    // 0.010 in high E and of the low E's 0.0185 in core (its wrap carries no
    // tension), and E the energy of the triangle a pluck of force F at x
    // releases, F^2 x (L - x) / (2 T L), let go at once so all of it is in
    // the string. The stabilizer holds the plate (BassBridge), so none of
    // the stretch is given back.
    const double rate = 48000.0, x = pickMetres, length = BassString::scaleMetres;
    const std::pair<int, double> strings[] = {{0, 0.0185}, {5, 0.010}};
    for (const auto& pair : strings)
    {
        const int s = pair.first;
        const double inches = pair.second;
        const auto& spec = BassString::construction(s);
        const double tension = spec.kilogramsPerMetre * std::pow(2.0 * length * spec.openHz, 2.0);
        const double diameter = inches * 0.0254;
        const double steel = 207e9 * pi * diameter * diameter / 4.0;
        const auto sharpening = [&](double newtons, double startSeconds) {
            const auto pitch = [&](double force) {
                auto string = makeString(rate, s, 0);
                string->pluck(force, x, 0.0);
                const auto y = run(*string, rate, startSeconds + 0.1, 2);
                return peakFrequency(y, rate, startSeconds, 0.1, spec.openHz, 3.0);
            };
            return cents(pitch(newtons), pitch(lightNewtons));
        };
        const auto theory = [&](double newtons) {
            const double energy = newtons * newtons * x * (length - x) / (2.0 * tension * length);
            return cents(1.0 + steel * energy / (4.0 * length * tension * tension), 1.0);
        };
        const double hard = sharpening(2.0, 0.02), soft = sharpening(1.0, 0.02);
        const double late = sharpening(2.0, 1.5);
        std::printf("string %d at 2 N: %.2f cents sharp over 20-120 ms (theory %.2f at release), "
                    "%.2f at 1 N, %.2f after 1.5 s\n",
                    s, hard, theory(2.0), soft, late);
        // By the window's middle the string has lost 5 to 12 % of its energy,
        // the high E's upper partials fastest, so it is a little under.
        check(hard < theory(2.0) && hard > 0.85 * theory(2.0),
              "a hard pluck starts as sharp as its stretch says");
        check(std::abs(hard / soft - 4.0) < 0.2, "the sharpening goes as the energy");
        check(late < 0.5 * hard, "the pitch settles as the string decays");
    }
}

double peakAbs(const std::vector<float>& x)
{
    double peak = 0.0;
    for (float v : x)
        peak = std::abs(v) > peak ? std::abs(v) : peak;
    return peak;
}

void testBendAndGlide()
{
    const double rate = 48000.0;
    for (int s : {0, 3, 5})
    {
        // A whole-tone bend: tension up by 2^(4/12).
        auto string = makeString(rate, s, 7);
        string->pluck(lightNewtons, pickMetres, 0.0002);
        std::array<float, BassString::tapCount> taps {};
        std::array<float, BassString::tapCount> alongTop {};
        const double ratio = std::pow(2.0, 4.0 / 12.0);
        for (int i = 0; i < 4800; ++i)
        {
            if (i % BassString::controlPeriod == 0)
                string->setTuning(7, 1.0 + (ratio - 1.0) * i / 4800.0);
            string->process(taps, alongTop);
        }
        string->setTuning(7, ratio);
        const auto bent = run(*string, rate, 0.7, 2);
        const double want = equalTempered(openNotes[s] + 9);
        check(std::abs(cents(peakFrequency(bent, rate, want, 3.0), want)) < 0.5,
              "a whole-tone bend lands a whole tone up");

        // A slide from the 2nd to the 9th fret over a quarter second.
        string = makeString(rate, s, 2);
        string->pluck(lightNewtons, pickMetres, 0.0002);
        double before = 0.0;
        std::vector<float> slid;
        for (int i = 0; i < 12000; ++i)
        {
            if (i % BassString::controlPeriod == 0)
                string->setTuning(2.0 + 7.0 * i / 12000.0, 1.0, true);
            string->process(taps, alongTop);
            if (i < 2400)
                before = std::abs(taps[2]) > before ? std::abs(taps[2]) : before;
            slid.push_back(taps[2]);
        }
        string->setTuning(9.0, 1.0, true);
        const auto after = run(*string, rate, 0.7, 2);
        check(std::abs(cents(peakFrequency(after, rate, want, 3.0), want)) < 0.5,
              "a slide to the 9th fret is in tune there");
        check(peakAbs(slid) < 1.5 * before, "a slide adds no energy");
    }
}

void testFretJumpsStayBounded()
{
    const double rate = 44100.0;
    unsigned seed = 2024u;
    const auto next = [&seed] {
        seed = seed * 1664525u + 1013904223u;
        return (seed >> 8) * (1.0 / 16777216.0);
    };
    bool finite = true;
    double peak = 0.0;
    for (int s = 0; s < BassString::stringCount; ++s)
    {
        auto string = makeString(rate, s, 0);
        std::array<float, BassString::tapCount> taps {};
        std::array<float, BassString::tapCount> alongTop {};
        double fret = 0.0, tension = 1.0;
        for (int i = 0; i < static_cast<int>(6.0 * rate); ++i)
        {
            if (i % BassString::controlPeriod == 0)
            {
                const double r = next();
                if (r < 0.02)
                    fret = std::floor(next() * 22.0);
                if (r > 0.97)
                    tension = 0.5 + next() * 0.9;
                string->setTuning(fret, tension, r < 0.01);
                if (r > 0.995)
                    string->pluck(1.5, 0.05 + next() * 0.15, 0.0002);
                if (r > 0.4 && r < 0.402)
                    string->setDamper(0, 0.01 + next() * 0.05, next() * 2.0);
            }
            string->process(taps, alongTop);
            for (int k = 0; k < BassString::tapCount; ++k)
                for (float v : {taps[static_cast<size_t>(k)], alongTop[static_cast<size_t>(k)]})
                {
                    finite = finite && std::isfinite(v);
                    peak = std::abs(v) > peak ? std::abs(v) : peak;
                }
        }
    }
    check(finite, "frets, bends and plucks keep the string finite");
    // A 1.5 N release sends at most about 3 m/s on the thinnest string, and
    // overlapping plucks add; 40 m/s rules out runaway.
    check(peak < 40.0, "frets, bends and plucks keep the string bounded");
}

void testPickContact()
{
    // Until its reflections return, the string meets the pick as 2Z, so the
    // hand driving it at V through the grip's spring k moves the pick point at
    // V (1 - exp(-t / tau)), tau = 2Z / k. The force's 5 Hz DC blocker
    // (tau_b) leaks a little of it: V tau' / tau (1 - exp(-t / tau')) with
    // 1 / tau' = 1 / tau + 1 / tau_b. The neck tap hears that once the wave
    // has crossed to it. A slip force far above the push keeps it held.
    const double rate = 48000.0, speed = 1.0;
    auto string = makeString(rate, 0, 0.0);
    const double tau = 2.0 * string->impedance() / BassString::contactStiffness;
    const double leaky = 1.0 / (1.0 / tau + 2.0 * pi * 5.0);
    const double waveSpeed = 2.0 * BassString::scaleMetres * BassString::construction(0).openHz;
    const double travel = (neckMetres - pickMetres) / waveSpeed;
    const double returns = 2.0 * pickMetres / waveSpeed + travel;
    string->pluck(100.0, pickMetres, 0.0002, speed);
    const std::vector<float> held = run(*string, rate, returns, 0);
    double worst = 0.0;
    for (int i = static_cast<int>((travel + 0.0002) * rate); i < static_cast<int>(held.size()); ++i)
    {
        const double t = (i + 1) / rate - travel;
        const double want = speed * leaky / tau * (1.0 - std::exp(-t / leaky));
        worst = std::max(worst, std::abs(held[static_cast<size_t>(i)] - want));
    }
    check(worst < 0.005 * speed, "the pick drives the string through its grip");

    // The pick lets go once the string pushes back with the slip force, and
    // the string then sounds as a pluck of that force does: within 3 dB over
    // 20 to 60 ms, for a slow stroke and one as fast as the performer's, on
    // the heaviest and the lightest string. The push comes first and has the
    // stroke's sign.
    const auto rms = [rate](const std::vector<float>& x) {
        double sum = 0.0;
        for (size_t i = static_cast<size_t>(0.02 * rate); i < x.size(); ++i)
            sum += static_cast<double>(x[i]) * x[i];
        return std::sqrt(sum / (x.size() - static_cast<size_t>(0.02 * rate)));
    };
    for (int s : {0, 5})
    {
        auto plain = makeString(rate, s, 0.0);
        plain->pluck(2.5, pickMetres, 0.0002);
        const double reference = rms(run(*plain, rate, 0.06, 0));
        for (double stroke : {0.5, 1.5 * 2.5 / (2.0 * plain->impedance())})
        {
            auto pushed = makeString(rate, s, 0.0);
            pushed->pluck(2.5, pickMetres, 0.0002, stroke);
            const std::vector<float> out = run(*pushed, rate, 0.06, 0);
            // A tenth of the stroke's speed clears the interpolators' ripple.
            const auto first = std::find_if(out.begin(), out.end(), [stroke](float v) {
                return std::abs(v) > 0.1 * stroke;
            });
            check(first != out.end() && *first > 0.0f, "the push has the stroke's sign");
            check(std::abs(decibels(rms(out) / reference)) < 3.0,
                  "after the push the string sounds as plucked at the slip force");
        }
    }
}

void testRestingDeflection()
{
    // A pluck held at its force starts from the string bent aside under it,
    // which the rails leave out (BasstraEngine hands it to the coils), so once
    // released the string swings about a line restingDeflection back from
    // where its rails start. Taut-string statics give that line: F x (L - p)
    // / (T L) between the bridge and the force at p, F p (L - x) / (T L)
    // beyond it, T = mu (2 L f)^2 on the open string's scale. Over the high
    // E's first period the swing under each tap sits there within 10 %: the
    // force's 5 Hz DC blocker lets the bent rest creep back over 30 ms, 6 %
    // by then.
    const double rate = 96000.0, force = 1.0;
    const auto& spec = BassString::construction(5);
    const double tension = spec.kilogramsPerMetre
        * std::pow(2.0 * BassString::scaleMetres * spec.openHz, 2.0);
    for (double fret : {0.0, 7.0})
        for (int tap : {0, 2})
        {
            auto string = makeString(rate, 5, fret);
            string->pluck(force, pickMetres, 0.0001);
            const double speaking = BassString::scaleMetres * std::pow(2.0, -fret / 12.0);
            const double x = tap == 0 ? neckMetres : bridgeMetres;
            const double statics = x < pickMetres
                ? force * x * (speaking - pickMetres) / (tension * speaking)
                : force * pickMetres * (speaking - x) / (tension * speaking);
            check(std::abs(string->restingDeflection(force, x) / statics - 1.0) < 1e-6,
                  "the held force bends the string as taut-string statics say");
            const double period = 1.0 / string->fundamentalHz();
            const std::vector<float> v = run(*string, rate, 0.0005 + period, tap);
            double y = 0.0, sum = 0.0;
            const size_t from = static_cast<size_t>(0.0005 * rate);
            for (size_t i = 0; i < v.size(); ++i)
            {
                y += v[i] / rate;
                if (i >= from)
                    sum += y;
            }
            const double centre = sum / static_cast<double>(v.size() - from);
            std::printf("fret %.0f tap %d: rest %.3f mm, swing centre %.3f mm\n", fret, tap,
                        1000.0 * statics, 1000.0 * centre);
            check(std::abs(-centre / statics - 1.0) < 0.1,
                  "released, the string swings about the line it was held from");
        }
}

void testDeterminism()
{
    const auto render = [] {
        auto string = makeString(48000.0, 2, 3);
        string->pluck(1.2, pickMetres, 0.0003);
        return run(*string, 48000.0, 0.5, 1);
    };
    check(render() == render(), "the same input gives the same bits");
}

void testZeroHertzBleedAndRepeatedPlucks()
{
    // A dashpot on r + l cannot damp the 0 Hz mode (+c on right, -c on left);
    // the saddle's period-mean bleed takes it down so a muted string does not
    // leak a multi-second DC tail through the fret loss filter.
    const double rate = 48000.0;
    auto string = makeString(rate, 0, 2);
    string->pluck(2.5, pickMetres, 0.0004, 1.8, false, 0.42);
    run(*string, rate, 0.2, 0);
    string->setDamper(0, 0.13, 2.0, 0.03);
    string->setDamper(1, 0.29, 2.0, 0.03);
    run(*string, rate, 1.8, 0);
    const std::vector<float> tail = run(*string, rate, 0.1, 0);
    float peak = 0.0f;
    for (float v : tail)
        peak = std::max(peak, std::abs(v));
    check(peak < 1e-8f, "a muted low E sheds its 0 Hz standing slope within 1.8 s");

    // Repeated strokes with heldShare > 0 re-centre their force reference on
    // each pluck, so a stroke after 500 of them matches one after a single
    // stroke, the same settle and the same mute between. Compared with a
    // fresh string instead, the check also needed what the first note leaves
    // after 0.5 s of mute to stand 90 dB under the next stroke, which 2.4.1's
    // underdamped saddle bleed met and the critically damped one does not
    // (80 dB): one stroke and 500 missed it alike, so that measured the
    // bleed, not drift. Neither form fails with 2.4.1's re-centring taken
    // out (forceHeld -= forceEnd), so this guards many strokes against one
    // rather than that fix.
    const auto settledPluck = [&](int strokes) {
        auto played = makeString(rate, 3, 5);
        for (int k = 0; k < strokes; ++k)
            played->pluck(2.0, pickMetres, 0.0003, 1.5, false, 0.42);
        run(*played, rate, 0.5, 0);
        played->setDamper(0, 0.10, 5.0, 0.05);
        run(*played, rate, 0.5, 0);
        played->setDamper(0, 0.10, 0.0, 0.0);
        played->pluck(2.0, pickMetres, 0.0003, 1.5, false, 0.42);
        return run(*played, rate, 0.05, 0);
    };
    const std::vector<float> first = settledPluck(1);
    const std::vector<float> afterMany = settledPluck(500);
    double diff = 0.0, energy = 0.0;
    for (size_t i = 0; i < first.size(); ++i)
    {
        const double d = static_cast<double>(afterMany[i]) - first[i];
        diff += d * d;
        energy += static_cast<double>(first[i]) * first[i];
    }
    check(diff < 1e-9 * energy, "repeated plucks with heldShare do not drift in force");
}

void testNearSaddleMidpointDashpot()
{
    const double rate = 48000.0;
    const auto& spec = BassString::construction(0);
    const double waveSpeed = 2.0 * BassString::scaleMetres * spec.openHz;
    const double impedance = spec.kilogramsPerMetre * waveSpeed, sample = waveSpeed / rate;
    const auto decayDbPerSecond = [&](double x, double resistance) {
        auto string = makeString(rate, 0, 0);
        string->setDamper(0, x, resistance, 0.0);
        string->pluck(lightNewtons, pickMetres, 0.0002);
        const auto y = run(*string, rate, 2.4, 2);
        return (decibels(magnitude(y, rate, 0.3, 0.5, spec.openHz))
                - decibels(magnitude(y, rate, 1.8, 0.5, spec.openHz)))
            / 1.5;
    };
    const double undamped = decayDbPerSecond(0.0, 0.0);
    // Halfway between samples near the saddle, the spring correction for
    // the rounded point still matches the wave equation. This is NOT the
    // fractional scatter branch; testFractionalContactResistance covers it.
    const double xHalf = 7.5 * sample;
    const double extraHalf = decayDbPerSecond(xHalf, 0.5) - undamped;
    const double wantHalf = 20.0 / std::log(10.0)
        * dashpotDecayPerSecond(impedance, 0.5, xHalf, BassString::scaleMetres, waveSpeed);
    std::printf("fractional midpoint dashpot (7.5 samples): %.3f dB/s, string theory %.3f dB/s\n",
                extraHalf, wantHalf);
    check(std::abs(extraHalf / wantHalf - 1.0) < 0.01,
          "a fractional-sample midpoint dashpot presents the exact physical impedance");

    // The old combined fixture only asserted that a hard positive pluck
    // sounded different from a negative one. That mirrored the velocity
    // limiter; it did not establish that a string met a physical crown.
}

void testBareStringPolarity()
{
    // The bare string and yielding neck are symmetric about rest; tension
    // modulation depends on energy, so reversing the applied force reverses
    // the entire waveform even at a hard attack. A unilateral crown contact
    // would require an explicitly positioned obstacle and its clearance.
    // The 21st fret is the instrument's last: no following crown exists there.
    for (double fret : {0.0, 5.0, 21.0})
        for (double force : {1.0, 4.0})
        {
            auto positive = makeString(48000.0, 2, fret);
            auto negative = makeString(48000.0, 2, fret);
            positive->pluck(force, pickMetres, 0.0001);
            negative->pluck(-force, pickMetres, 0.0001);
            const auto a = run(*positive, 48000.0, 0.1, 2);
            const auto b = run(*negative, 48000.0, 0.1, 2);
            bool mirrored = true;
            for (size_t i = 0; i < a.size(); ++i)
                mirrored = mirrored && a[i] == -b[i];
            check(mirrored, "a bare string cannot invent a one-sided velocity collision");
        }
}

void testResetBitExactness()
{
    const double rate = 48000.0;
    auto used = makeString(rate, 0, 5);
    used->pluck(1.5, pickMetres, 0.0003);
    run(*used, rate, 1.0, 0);
    used->reset();
    used->pluck(1.5, pickMetres, 0.0003);
    const auto afterReset = run(*used, rate, 0.4, 0);

    auto fresh = makeString(rate, 0, 5);
    fresh->pluck(1.5, pickMetres, 0.0003);
    const auto expected = run(*fresh, rate, 0.4, 0);
    check(afterReset == expected, "BassString::reset() leaves bit-exact fresh state across ring wraps");
}

void testPalmTuning()
{
    double worst = 0.0;
    for (const double rate : {44100.0, 48000.0, 96000.0})
        for (int s : {0, 3, 5})
            for (int fret : {0, 12, 21})
            {
                auto string = makeString(rate, s, fret);
                string->setDamper(0, 0.020, 2.0, 0.015);
                string->pluck(lightNewtons, pickMetres, 0.0002);
                const auto y = run(*string, rate, 0.12, 0);
                const double f0 = equalTempered(openNotes[s] + fret);
                const double measured = peakFrequency(y, rate, 0.008, 0.080, f0, 0.10 * f0);
                const double error = std::abs(cents(measured, f0));
                worst = error > worst ? error : worst;
            }
    std::printf("palm-muted fundamental error across 44.1-96 kHz: %.2f cents at worst\n", worst);
    check(worst < 2.5, "near-saddle palm damping keeps the fundamental in tune");

    const double rate = 48000.0;
    auto string = makeString(rate, 3, 5);
    string->pluck(1.5, pickMetres, 0.0003);
    std::array<float, BassString::tapCount> taps {};
    std::array<float, BassString::tapCount> alongTop {};
    bool ok = true;
    double peak = 0.0;
    for (int i = 0; i < 24000; ++i)
    {
        if (i % BassString::controlPeriod == 0)
        {
            const double phase = std::sin(pi * i / 24000.0);
            string->setDamper(0, 0.020, 2.0 * phase * phase, 0.015);
        }
        string->process(taps, alongTop);
        for (int k = 0; k < BassString::tapCount; ++k)
        {
            ok = ok && std::isfinite(taps[static_cast<size_t>(k)])
                    && std::isfinite(alongTop[static_cast<size_t>(k)]);
            peak = std::max<double>(peak, std::abs(taps[static_cast<size_t>(k)]));
        }
    }
    check(ok && peak < 40.0, "live palm-damper sweeps stay finite and bounded");
}

} // namespace

int main()
{
    testTuningAndStiffness(44100.0);
    testTuningAndStiffness(48000.0);
    testTuningAndStiffness(96000.0);
    testDecay();
    testWraps();
    testRub();
    testSecondPlane();
    testOpposedPlanes();
    testRepickTiltKeepsThePreviousForce();
    testDamperGeometryHasNoHistory();
    testFractionalContactResistance();
    testResetRubbing();
    testFingerForceDoesNotFollowThePick();
    testNeck();
    testPerSecondLoss();
    testNodes();
    testTouchHarmonic();
    testPalm();
    testTensionModulation();
    testBendAndGlide();
    testFretJumpsStayBounded();
    testPickContact();
    testRestingDeflection();
    testDeterminism();
    testZeroHertzBleedAndRepeatedPlucks();
    testNearSaddleMidpointDashpot();
    testBareStringPolarity();
    testResetBitExactness();
    testPalmTuning();
    if (failures == 0)
        std::printf("BassString: all checks passed\n");
    return failures == 0 ? 0 : 1;
}
