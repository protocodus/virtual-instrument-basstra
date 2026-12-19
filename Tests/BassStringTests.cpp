// The bass string against the physics it claims. Pitches are checked
// against equal temperament from A4 = 440 Hz, partials against the stiff
// string's f_n = n f sqrt(1 + B n^2), decays against the construction table,
// and the pick, pickup and damper positions against the nodes a point on an
// ideal string has: a pluck or a pickup at 1/k of the length neither excites
// nor hears harmonic k.
#include "DSP/BassString.h"

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <complex>
#include <cstdio>
#include <limits>
#include <memory>
#include <string>
#include <vector>

namespace
{
using basstra::BassNeck;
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
constexpr double neckMetres = BassString::scaleMetres / 4.0;
constexpr double bridgeMetres = 0.041;
constexpr double pickMetres = BassString::scaleMetres / 5.0;
// The string's pitch rises with its energy (testTensionModulation), as the
// square of the pluck force: 1.5 N starts the open E 0.8 cents sharp.
// Tuning, decay and node checks are of the small-amplitude string, plucked
// where that rise is under a hundredth of a cent.
constexpr double lightNewtons = 0.05;

// A string read under one tap, `tapMetres` from the bridge, at a string age
// (BassString::setStringAge, 0 fresh to 1 worn).
std::unique_ptr<BassString> makeString(double rate, int index, double fret,
                                       double tapMetres = bridgeMetres, double age = 0.0)
{
    auto string = std::make_unique<BassString>();
    string->prepare(rate, index);
    string->setStringAge(age);
    string->setTaps({tapMetres});
    string->setTuning(fret, 1.0);
    return string;
}

// Velocity under the tap for `seconds`.
std::vector<float> run(BassString& string, double rate, double seconds)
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
        sample = taps[0];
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

void testPickAtCoil()
{
    // Until either reflection comes back, the released step travels
    // out both ways at F/(2Z). At the source it has that velocity too.
    for (double rate : {44100.0, 48000.0, 192000.0})
        for (int s : {0, 3})
        {
            const double speed = 2.0 * BassString::scaleMetres * BassString::construction(s).openHz;
            const double x = std::round(0.15 * rate / speed) * speed / rate;
            auto str = makeString(rate, s, 0.0, x);
            str->pluck(lightNewtons, x, 0.0);
            std::array<float, BassString::tapCount> p {}, t {};
            str->process(p, t);
            const double expected = -lightNewtons / (2.0 * str->impedance());
            check(std::abs(p[0] / expected - 1.0) < 1e-5 && std::abs(t[0] / expected - 1.0) < 1e-5,
                  "a coil directly under the pluck sees one wave in each plane");
        }
}

void testUpperLowEPartials()
{
    // The usual fit stops at partial 15. Listen another octave up on
    // the open E, where closely spaced partials used to collapse back
    // towards the harmonic series. Neither tap is near these nodes.
    const auto& spec = BassString::construction(0);
    for (double rate : {44100.0, 96000.0, 192000.0})
    {
        auto string = makeString(rate, 0, 0.0, 0.041);
        string->pluck(lightNewtons, 0.136, 0.0001);
        const auto y = run(*string, rate, 0.27);
        for (int n : {24, 28})
        {
            const double b = spec.stiffness;
            const double ideal = n * spec.openHz * std::sqrt((1.0 + b * n * n) / (1.0 + b));
            // Find the main lobe before refining it. A search starting
            // at the ideal can settle on a sidelobe of the same partial.
            double peak = 0.0, frequency = ideal;
            for (int i = -10; i <= 3; ++i)
            {
                const double candidate = ideal + 2.0 * i;
                const double level = magnitude(y, rate, 0.01, 0.25, candidate);
                if (level > peak)
                {
                    peak = level;
                    frequency = candidate;
                }
            }
            const double measured = peakFrequency(y, rate, 0.01, 0.25, frequency, 2.0);
            check(peak > 0.0 && std::abs(cents(measured, ideal)) < (n == 24 ? 9.0 : 16.0),
                  "the upper partials of the low E keep their stiffness");
        }
    }
}

void testSkinStopsAtNextStroke()
{
    // A pick following a finger must not carry the pad's fading rough
    // force onto another point of the string. Replace the first stroke
    // before processing any samples to isolate the new contact.
    auto picked = makeString(48000.0, 1, 0.0);
    auto changed = makeString(48000.0, 1, 0.0);
    changed->pluck(0.0, 0.17, 0.0, 0.0, false, 0.0, 800.0, 0.0, 0.0, 0.0, 0.0, {}, 0.1, 0.03);
    for (auto* string : {picked.get(), changed.get()})
        string->pluck(1.0, 0.1, 0.00035, 2.0);
    check(run(*picked, 48000.0, 0.05) == run(*changed, 48000.0, 0.05),
          "switching to a pick stops the preceding fingertip's skin noise");
}

// MIDI notes of standard tuning, E to G.
constexpr int openNotes[BassString::stringCount] = {28, 33, 38, 43};

double equalTempered(int note) { return 440.0 * std::pow(2.0, (note - 69) / 12.0); }

void testLongBridgeHistory()
{
    // At 384 kHz an open A needs 6,982 samples behind the saddle
    // while the string still needs about 3,400 in front of it. With
    // a partial period, even the 3.5 Hz DC servo pulls on the note.
    struct Note { double rate; int string, fret; };
    double worst = 0.0;
    for (auto note : {Note {192000.0, 0, -5}, Note {352800.0, 0, 0},
                      Note {384000.0, 0, -3}, Note {384000.0, 1, 0}})
    {
        auto str = makeString(note.rate, note.string, note.fret, neckMetres);
        const double f0 = equalTempered(openNotes[note.string] + note.fret);
        str->pluck(lightNewtons, pickMetres, 0.0002);
        const auto y = run(*str, note.rate, 0.7);
        const double error = cents(peakFrequency(y, note.rate, f0, 2.0), f0);
        check(std::isfinite(error), "low-note tuning measurement is finite");
        worst = std::max(worst, std::abs(error));
    }
    std::printf("high-rate bass, worst long-period pitch error %.4f cents\n", worst);
    check(worst < 0.5, "the bridge measures a full low note at high string rates");

    // A bend and a slide can move between the rail and the longer
    // window. Reset part way through a group after both rings wrap.
    constexpr double rate = 384000.0;
    auto used = makeString(rate, 0, 0.0);
    used->pluck(2.0, pickMetres, 0.0003);
    std::array<float, BassString::tapCount> taps {}, top {};
    bool finite = true;
    for (int i = 0; i < 65539; ++i)
    {
        if (i % 512 == 0)
        {
            const double fret = 14.0 * (1.0 - std::abs(i - 32768) / 32768.0);
            used->setTuning(fret, 1.0, true);
        }
        used->process(taps, top);
        finite = finite && std::isfinite(taps[0]) && std::isfinite(top[0]);
    }
    check(finite, "a slide in and out of the long window remains finite");
    used->reset();
    auto fresh = makeString(rate, 0, 0.0);
    for (auto* string : {used.get(), fresh.get()})
        string->pluck(1.5, pickMetres, 0.0003);
    check(run(*used, rate, 0.15) == run(*fresh, rate, 0.15),
          "reset clears both complete and partial groups of bridge arrivals");
}

// A worn set (string age 1) adds the wraps' lowpass, whose phase the loop
// takes out (BassString::setTuning): the same bounds hold.
void testTuningAndStiffness(double rate, double age = 0.0)
{
    double worstFundamental = 0.0, worstPartial = 0.0;
    for (int s = 0; s < BassString::stringCount; ++s)
        for (int fret : {0, 5, 12, 17, 20})
        {
            auto string = makeString(rate, s, fret, neckMetres, age);
            string->pluck(lightNewtons, pickMetres, 0.0002);
            const auto y = run(*string, rate, 0.7);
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
    std::printf("%.0f Hz, string age %.0f: fundamentals within %.3f cents, partials within "
                "%.2f cents\n",
                rate, age, worstFundamental, worstPartial);
    check(worstFundamental < 0.5, "every fret is in tune");
    // The four-section fit used to miss by 8.4 cents high on
    // the low E. Keep the same bound on all strings. The separate
    // upper-partial check reaches beyond the 15 used in the fit.
    check(worstPartial < 9.0, "partials follow the stiff string");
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

// The neck's admittance under string `string` at `fret` at f, toward the
// poles: the sum over its modes of g (w/Q) s / (s^2 + (w/Q) s + w^2) at
// s = j 2 pi f, g the mode's conductance under that string at that fret.
std::complex<double> neckAdmittance(int string, double f, double fret)
{
    const std::complex<double> s(0.0, 2.0 * pi * f);
    std::complex<double> y = 0.0;
    for (int k = 0; k < BassNeck::modeCount; ++k)
    {
        const auto& mode = BassNeck::resonances[static_cast<size_t>(k)];
        const double w = 2.0 * pi * mode.hz;
        const double band = w / mode.q;
        y += BassNeck::conductance(k, string, fret) * band * s / (s * s + band * s + w * w);
    }
    return y;
}

// The fret seen by a partial at f on a string of impedance z, the string
// alone on the neck: the end reflects -(1 - zY) / (1 + zY). Returned
// without the sign.
std::complex<double> fretReflection(int string, double z, double f, double fret)
{
    const std::complex<double> y = neckAdmittance(string, f, fret);
    return (1.0 - z * y) / (1.0 + z * y);
}

// The yielding fret's pull on partial f of a note at f0, as a fraction of its
// frequency: the loop takes out the fret's phase delay at the fundamental, so
// only the difference is left, once a round trip.
double neckPull(int string, double z, double f, double f0, double fret)
{
    const double residual = -std::arg(fretReflection(string, z, f, fret)) / (2.0 * pi * f)
        + std::arg(fretReflection(string, z, f0, fret)) / (2.0 * pi * f0);
    return 1.0 / (1.0 + residual * f0) - 1.0;
}

// What the yielding fret takes from partial f over the given seconds, dB.
double neckLoss(int string, double z, double f, double f0, double seconds, double fret)
{
    return -decibels(std::abs(fretReflection(string, z, f, fret))) * f0 * seconds;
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
        const auto y = run(*string, rate, 2.4);
        const double b = spec.stiffness;
        auto partialHz = [&](int n) { return n * spec.openHz * std::sqrt((1.0 + b * n * n) / (1.0 + b)); };
        for (int n : {1, 8})
        {
            const double early = magnitude(y, rate, 0.3, 0.5, partialHz(n));
            const double late = magnitude(y, rate, 1.8, 0.5, partialHz(n));
            const double t60 = 60.0 * 1.5 / (decibels(early) - decibels(late));
            const double want = 60.0
                / (60.0 / (n == 1 ? spec.t60Fundamental : spec.t60EighthHarmonic) + wrapLoss(spec, rate, partialHz(n))
                   + neckLoss(s, string->impedance(), partialHz(n), spec.openHz, 1.0, 0.0));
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
//
// The bass's table leaves the wraps' lowpass off (BassString.cpp), so this
// holds it once a string carries one.
void testWraps()
{
    const double rate = 48000.0;
    double worst = 0.0;
    // Every wound string is read, whether or not its wraps carry a loss of
    // their own: with wrapLoss off (BassString.cpp) the measured top, t60High,
    // is the whole of it, and a string must still fall between its eighth
    // harmonic's and its top's. Skipping the strings without one left this
    // check reading nothing.
    for (int s = 0; s < BassString::stringCount; ++s)
    {
        const auto& spec = BassString::construction(s);
        if (!spec.wound)
            continue;
        auto string = makeString(rate, s, 0);
        string->pluck(lightNewtons, pickMetres, 0.0002);
        const auto y = run(*string, rate, 0.8);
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
        const auto y = run(*string, rate, 0.4);
        string->rub(0.5, 0.0, 1.0);
        run(*string, rate, 0.01);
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
    for (int s : {0, 2, 3})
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
                poles.push_back(taps[0]);
                top.push_back(alongTop[0]);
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
                // Searched about where it should be. The fret yields only
                // under the swing toward the poles, which it pulls.
                const double split = (1.0 + want) * (1.0 - neckPull(s, z, fn, f0, fret)) - 1.0;
                const double ft = peakFrequency(top, rate, 0.2, 2.0, fp * (1.0 + split), 1.0);
                const double error = std::abs((ft / fp - 1.0) / split - 1.0);
                worstSplit = error > worstSplit ? error : worstSplit;
                const double lostPoles = decibels(magnitude(poles, rate, 0.3, 0.5, fp))
                    - decibels(magnitude(poles, rate, 1.8, 0.5, fp));
                const double lostTop = decibels(magnitude(top, rate, 0.3, 0.5, ft))
                    - decibels(magnitude(top, rate, 1.8, 0.5, ft));
                // Against the poles' whole loss: at the bass's dead spots the
                // neck takes up to nine tenths of it, and the difference would
                // read the neck's own half-percent (testNeck) as tens.
                const double d = std::abs(lostTop - (lostPoles - neckLoss(s, z, fp, f0, 1.5, fret))) / lostPoles;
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
            run(*alike, rate, wait / rate);
            run(*opposed, rate, wait / rate);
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
        for (int s : {0, 3})
        {
            auto touched = makeString(rate, s, 0), plain = makeString(rate, s, 0);
            touched->setDamper(1, 0.29, 0.5);
            for (BassString* string : {touched.get(), plain.get()})
            {
                string->setDamper(1, 0.07, 2.0, 0.025);
                string->pluck(lightNewtons, pickMetres, 0.0002);
            }
            check(run(*touched, rate, 0.1) == run(*plain, rate, 0.1),
                  "a finite finger contact forgets a preceding fractional point");
        }
}

double dashpotDecayPerSecond(int string, double impedance, double resistance, double x,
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
                const auto y = run(*string, rate, 1.3);
                return (decibels(magnitude(y, rate, 0.2, 0.2, spec.openHz))
                        - decibels(magnitude(y, rate, 1.0, 0.2, spec.openHz))) / 0.8;
            };
            const double free = loss(0.0);
            for (double resistance : {0.001, 0.005})
            {
                const double actual = loss(resistance) - free;
                const double expected = 20.0 / std::log(10.0)
                    * dashpotDecayPerSecond(0, impedance, resistance, x,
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
    run(*used, 48000.0, 0.037);
    used->reset();
    used->rub(0.1, 0.5, 1.0);
    fresh->rub(0.1, 0.5, 1.0);
    check(run(*used, 48000.0, 0.1) == run(*fresh, 48000.0, 0.1),
          "reset restarts the deterministic finger roughness");
}

void testFingerForceDoesNotFollowThePick()
{
    // The fretting hand has its own contact direction. A pick with zero
    // force cannot turn that contact merely by changing the picking hand's
    // tilt, including while the finger rides the string's wraps.
    for (int s : {0, 3})
        for (int phase : {0, 1, 2}) // beginning, running, and easing off
        {
            auto alike = makeString(48000.0, s, 5), opposed = makeString(48000.0, s, 5);
            for (BassString* string : {alike.get(), opposed.get()})
            {
                string->rub(0.1, 0.5, 1.0);
                if (phase > 0)
                    run(*string, 48000.0, 0.01);
                if (phase == 2)
                {
                    string->rub(0.1, 0.0, 1.0);
                    run(*string, 48000.0, 5.0 / 48000.0);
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

void testNeckConductance()
{
    // Fleischer's conductance at the frets the strings play (Part II, Figs.
    // 69 to 72, ms/kg as printed, read to a digit): the E at the 7th fret 4
    // at 61.5 Hz, the A at the 5th 2 at 73.5 Hz and far more at its 147 Hz
    // second partial, the D at the 4th 2 at 92.5 Hz, the G at the 3rd 9 at
    // 116.5 Hz; at the 12th fret all four under 0.5. Every one is 3.16 times
    // too large (Fleischer 2006; BassString.cpp). The neck is read off his
    // landscape along the centre line and his nut curves under each string,
    // not off these points, so it meets them within a quarter. Until 3.5.0
    // this compared the printed values with the printed landscape, and asked
    // the "custom-shop" neck 0.8.0 drew from it to yield less than that at
    // each: the correction is why the copy's dead spots had seemed too deep.
    const double tooLarge = 3.16;
    struct Point { int string; double fret, hz, printed; };
    double worst = 0.0;
    for (const Point p : {Point {0, 7, 61.5, 4.0}, Point {1, 5, 73.5, 2.0}, Point {2, 4, 92.5, 2.0},
                          Point {3, 3, 116.5, 9.0}})
    {
        const double g = 1000.0 * neckAdmittance(p.string, p.hz, p.fret).real();
        std::printf("neck: string %d fret %.0f at %.1f Hz, %.2f ms/kg (Fleischer %.2f)\n", p.string,
                    p.fret, p.hz, g, p.printed / tooLarge);
        worst = std::max(worst, std::abs(g * tooLarge / p.printed - 1.0));
    }
    check(worst < 0.25, "the neck yields at the dead spots as Fleischer measured");
    const double second = 1000.0 * neckAdmittance(1, 147.0, 5.0).real();
    const double first = 1000.0 * neckAdmittance(1, 73.5, 5.0).real();
    check(second > 2.0 * first, "the A's second partial at the 5th fret meets the neck far more");
    double twelfth = 0.0;
    for (int s = 0; s < BassString::stringCount; ++s)
        twelfth = std::max(twelfth, 1000.0 * neckAdmittance(s, equalTempered(openNotes[s] + 12), 12.0).real());
    std::printf("neck: at the 12th fret %.2f ms/kg at most\n", twelfth);
    check(twelfth < 0.5 / tooLarge, "the neck holds still under the 12th fret's notes");

    // At the nut under each string, the second bending's two peaks (Part II,
    // Fig. 27, ms/kg as printed): the twist gives the 114 Hz one to the E's
    // and A's side and the 141 Hz one to the G's. The neck's sum over its
    // modes reads the small ones up to a quarter high, by the other peak's
    // skirt.
    const double printedAtNut[2][4] = {{15.5, 19.0, 7.5, 3.5}, {2.0, 4.5, 8.0, 16.0}};
    double worstAtNut = 0.0;
    for (int k = 0; k < 2; ++k)
        for (int s = 0; s < BassString::stringCount; ++s)
        {
            const double hz = BassNeck::resonances[static_cast<size_t>(1 + k)].hz;
            const double g = 1000.0 * neckAdmittance(s, hz, 0.0).real();
            worstAtNut = std::max(worstAtNut, std::abs(g * tooLarge / printedAtNut[k][s] - 1.0));
        }
    std::printf("neck: at the nut within %.0f %% of Fleischer's curves under each string\n", 100.0 * worstAtNut);
    check(worstAtNut < 0.25, "the nut yields under each string as Fleischer measured");
    // The shapes' signs (Part II, Fig. 16): the second bending's two move
    // the frets past their node against the nut, on every string.
    bool signs = true;
    for (int s = 0; s < BassString::stringCount; ++s)
        signs = signs && BassNeck::shape(1, s, 3.0) > 0.0 && BassNeck::shape(1, s, 15.0) < 0.0
            && BassNeck::shape(2, s, 3.0) > 0.0 && BassNeck::shape(2, s, 15.0) < 0.0;
    check(signs, "the second bending changes sign at its node along the neck");
    // The dead spot players know on this neck, the G string's 6th and 7th
    // frets, is the G's alone: there the E string's side of the neck moves
    // under half as much in the 141 Hz mode.
    check(BassNeck::conductance(2, 3, 6.0) > 2.0 * BassNeck::conductance(2, 0, 6.0),
          "the neck's twist gives the 141 Hz mode to the G's side");

    // The resonance near 433 Hz (BassString.cpp) stands where the Zenodo
    // 21701071 Precisions put it: their 12th fret's 3rd partials decay in
    // 2.2 to 5.5 s, the D's at 440 Hz among them, while the G's 2nd partial
    // there, 392 Hz, keeps 7.9 and 13.8 s. The neck takes the D's partial at
    // least four times as hard; at 367 Hz and Q 3 it took the G's harder.
    const double d3 = 1000.0 * neckAdmittance(2, 3.0 * equalTempered(openNotes[2] + 12), 12.0).real();
    const double g2 = 1000.0 * neckAdmittance(3, 2.0 * equalTempered(openNotes[3] + 12), 12.0).real();
    std::printf("neck: at the 12th fret the D's 3rd partial meets %.2f ms/kg, the G's 2nd %.2f\n", d3, g2);
    check(d3 > 4.0 * g2, "the 433 Hz resonance takes the 12th fret's 3rd partials and spares the G's 2nd");
}

// Impulse response at the E's third fret, where every mode has a
// nonzero shape. With one string loading that point, the velocity per
// unit push is Y / (1 + Z Y). Evaluate Y independently at the bilinear
// frequency of each mode, including the phase as well as the level.
void testNeckResponseAtEveryRate()
{
    using Complex = std::complex<double>;
    double worst = 0.0;
    for (double rate : {44100.0, 48000.0, 96000.0, 192000.0, 352800.0, 384000.0})
    {
        constexpr double fret = 3.0, z = 2.0;
        BassNeck neck;
        neck.prepare(rate);
        neck.place(0, fret, z);
        std::array<Complex, BassNeck::modeCount> phase, step, measured {}, body {};
        phase.fill(1.0);
        for (size_t j = 0; j < step.size(); ++j)
            step[j] = std::polar(1.0, -2.0 * pi * BassNeck::resonances[j].hz / rate);

        // Two seconds puts even the slowest decay below the float floor.
        for (int i = 0; i < 2 * rate; ++i)
        {
            float push[BassNeck::stringSlots] {i == 0 ? 1.0f : 0.0f};
            float velocity[BassNeck::stringSlots] {};
            const double atBody = neck.move(push, velocity);
            for (size_t j = 0; j < step.size(); ++j)
            {
                measured[j] += static_cast<double>(velocity[0]) * phase[j];
                body[j] += atBody * phase[j];
                phase[j] *= step[j];
            }
        }
        for (size_t j = 0; j < step.size(); ++j)
        {
            const double f = BassNeck::resonances[j].hz;
            Complex y = 0.0, transfer = 0.0;
            for (int k = 0; k < BassNeck::modeCount; ++k)
            {
                const auto& mode = BassNeck::resonances[static_cast<size_t>(k)];
                const double r = std::tan(pi * f / rate) / std::tan(pi * mode.hz / rate);
                const Complex b(0.0, r / mode.q);
                const Complex h = b / (1.0 - r * r + b);
                y += BassNeck::conductance(k, 0, fret) * h;
                if (k < 3)
                    transfer += BassNeck::shape(k, 0, fret) * BassNeck::shape(k, 0, 19.0) * h;
            }
            const double error = std::abs(measured[j] / (y / (1.0 + z * y)) - 1.0);
            check(error < 1e-5, "loaded neck retains its complex admittance at every rate");
            worst = std::max(worst, error);
            const double motionError = std::abs(body[j] / (transfer / (1.0 + z * y)) - 1.0);
            check(motionError < 1e-5, "a loaded fret moves the pickup support with the signed bending shapes");
            worst = std::max(worst, motionError);
        }
    }
    std::printf("loaded neck and pickup support, 44.1 to 384 kHz: worst complex error %.3g %%\n", 100.0 * worst);
}

void testNeck()
{
    // Partials at the Action Bass's dead spots: what the poles' swing loses
    // over the top's is what the string equation gives a fret that yields,
    // at least 1.5 dB/s of each there.
    const double rate = 48000.0;
    struct Case { int string, fret, n; };
    double worst = 0.0, least = 1e9;
    for (const Case c : {Case {0, 7, 1}, Case {1, 5, 1}, Case {1, 5, 2}, Case {2, 4, 1}, Case {3, 3, 1}})
    {
        auto string = makeString(rate, c.string, c.fret);
        string->pluck(lightNewtons, pickMetres, 0.0002);
        std::vector<float> poles, top;
        std::array<float, BassString::tapCount> taps {};
        std::array<float, BassString::tapCount> alongTop {};
        for (int i = 0; i < static_cast<int>(2.4 * rate); ++i)
        {
            string->process(taps, alongTop);
            poles.push_back(taps[0]);
            top.push_back(alongTop[0]);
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
        const double theory = neckLoss(c.string, string->impedance(), fp, f0, 1.5, c.fret);
        std::printf("neck: string %d fret %d partial %d at %.0f Hz loses %.2f dB/s more toward "
                    "the poles, string theory %.2f\n",
                    c.string, c.fret, c.n, fp, extra / 1.5, theory / 1.5);
        const double e = std::abs(extra / theory - 1.0);
        worst = e > worst ? e : worst;
        least = theory < least ? theory : least;
    }
    check(least > 1.5 * 1.5, "the neck takes a share of sustain at the copy's dead spots");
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
    for (int s = 0; s < BassString::stringCount; ++s)
    {
        const auto& spec = BassString::construction(s);
        const double a = spec.wound ? BassString::woundPerSecondShare : BassString::plainPerSecondShare;
        double decay[2] {}, f = 0.0;
        for (int fret : {0, 12})
        {
            auto string = makeString(rate, s, fret);
            // 120 mm keeps both notes clear of a pluck node at this partial.
            string->pluck(lightNewtons, 0.12, 0.0002);
            const auto y = run(*string, rate, 2.4);
            const double f0 = equalTempered(openNotes[s] + fret);
            const int n = fret == 0 ? 10 : 5;
            const double b = spec.stiffness * std::pow(2.0, fret / 6.0);
            const double fn = peakFrequency(y, rate, n * f0 * std::sqrt((1.0 + b * n * n) / (1.0 + b)), 3.0);
            f = fn;
            const double lost = decibels(magnitude(y, rate, 0.3, 0.5, fn)) - decibels(magnitude(y, rate, 1.8, 0.5, fn));
            decay[fret == 0 ? 0 : 1] = lost / 1.5 - neckLoss(s, string->impedance(), fn, f0, 1.0, fret);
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
    for (int s : {0, 3})
    {
        const double f0 = BassString::construction(s).openHz;
        const double b = BassString::construction(s).stiffness;
        const auto partial = [&](int n) {
            return n * f0 * std::sqrt((1.0 + b * n * n) / (1.0 + b));
        };
        const auto heard = [&](double tapMetres) {
            auto string = makeString(rate, s, 0, tapMetres);
            string->pluck(lightNewtons, BassString::scaleMetres / 5.0, 0.00005);
            return run(*string, rate, 0.6);
        };
        const std::vector<float> neck = heard(neckMetres), bridge = heard(bridgeMetres);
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
    const auto y = run(*string, rate, 1.2);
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
// root k near pi/L of the ideal string fixed at the saddle, the dashpot's
// force jump at x, and the nut on the neck (BassNeck at the nut), less the
// same root without the dashpot. From the saddle, y = sin(k x) / k up to the
// dashpot, whose force j k R / Z y kinks the slope there; at the nut the
// neck moves at Y times the string's pull, j k y + Y Z y' = 0, Y at
// s = j k c. The amplitude falls as exp(-Im(k) c t). The E's fundamental
// sits on the neck's 39 Hz bending at the nut, which takes 2.8 dB/s of it
// and gives a dashpot near the saddle 0.5 % more than rigid ends do.
double dashpotDecayPerSecond(int string, double impedance, double resistance, double x,
                             double length, double waveSpeed)
{
    using Complex = std::complex<double>;
    const Complex j(0.0, 1.0);
    const auto end = [&](Complex k, double r) {
        const Complex y = std::sin(k * x) / k;
        const Complex slope = std::cos(k * x) + j * k * r / impedance * y;
        const double h = length - x;
        const Complex yNut = y * std::cos(k * h) + slope / k * std::sin(k * h);
        const Complex slopeNut = -y * k * std::sin(k * h) + slope * std::cos(k * h);
        const Complex s = j * k * waveSpeed;
        Complex admittance = 0.0;
        for (int m = 0; m < BassNeck::modeCount; ++m)
        {
            const auto& mode = BassNeck::resonances[static_cast<size_t>(m)];
            const double w = 2.0 * pi * mode.hz, band = w / mode.q;
            admittance += BassNeck::conductance(m, string, 0.0) * band * s / (s * s + band * s + w * w);
        }
        return j * k * yNut + admittance * impedance * slopeNut;
    };
    const auto decay = [&](double r) {
        Complex k = pi / length;
        for (int i = 0; i < 60; ++i)
        {
            const Complex step = 1e-7 * k;
            k -= end(k, r) * step / (end(k + step, r) - end(k, r));
        }
        return k.imag() * waveSpeed;
    };
    return decay(resistance) - decay(0.0);
}

void testPalm()
{
    const double rate = 48000.0;
    const auto& spec = BassString::construction(0);
    const double waveSpeed = 2.0 * BassString::scaleMetres * spec.openHz;
    const double impedance = spec.kilogramsPerMetre * waveSpeed, sample = waveSpeed / rate;
    const auto decayOn = [&](int s, double x, double resistance, double width) {
        auto string = makeString(rate, s, 0);
        string->setDamper(0, x, resistance, width);
        string->pluck(lightNewtons, pickMetres, 0.0002);
        const auto y = run(*string, rate, 2.4);
        const double f = BassString::construction(s).openHz;
        return (decibels(magnitude(y, rate, 0.3, 0.5, f)) - decibels(magnitude(y, rate, 1.8, 0.5, f))) / 1.5;
    };
    const auto decayDbPerSecond = [&](double x, double resistance, double width) {
        return decayOn(0, x, resistance, width);
    };
    const double undamped = decayDbPerSecond(0.0, 0.0, 0.0);
    // A dashpot near the bridge, on a sample point and between two, on the
    // A string. Under 0.3 kg/s 10 mm from the saddle a dashpot takes under
    // 0.05 dB/s, which the windows cannot read to a percent. Until 0.9.0
    // this read the E; its fundamental, 41 Hz, sits 2 Hz over the neck's
    // first bending (39 Hz) at the nut, and the string equation here leaves
    // the string's own loss out. Once the E lost its fundamental at 7.9 dB/s
    // rather than 3.9 (BassString.cpp, t60Fundamental 12 s), the two modes'
    // shares shifted under the windows and 0.3 kg/s read 2.0 % over the
    // equation (1.0 and 3.0 kg/s 0.5 and 0.3 %; 0.2 % at 3.9 dB/s): the
    // fixture's lossless theory, not the dashpot. The A, its fundamental
    // clear of the neck's modes, reads every one within 0.06 %.
    const auto& specA = BassString::construction(1);
    const double waveSpeedA = 2.0 * BassString::scaleMetres * specA.openHz;
    const double impedanceA = specA.kilogramsPerMetre * waveSpeedA, sampleA = waveSpeedA / rate;
    const double undampedA = decayOn(1, 0.0, 0.0, 0.0);
    for (double samples : {7.0, 7.4})
        for (double resistance : {0.3, 1.0, 3.0})
        {
            const double x = samples * sampleA;
            const double extra = decayOn(1, x, resistance, 0.0) - undampedA;
            const double want = 20.0 / std::log(10.0)
                * dashpotDecayPerSecond(1, impedanceA, resistance, x, BassString::scaleMetres,
                                        waveSpeedA);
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
            * dashpotDecayPerSecond(0, impedance, resistance / 9.0, k * sample,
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
    // 1984). Here EA is the steel's 207 GPa over the area pi d^2 / 4 of the
    // core that bends the string, B = pi^3 E d^4 / (64 T L^2): EA = 2 L
    // sqrt(E T B / pi), the E's 0.0220 in core and the G's 0.0180
    // (BassBridge; the wraps carry no tension). Those diameters, rounded to
    // a tenth of a thou, would put the E's theory 0.4 % low, more than its
    // pitch falls by the window, as the E keeps its energy long. E is the
    // energy of the triangle a pluck of force F at x
    // releases, F^2 x (L - x) / (2 T L), let go at once so all of it is in
    // the string. The bridge is fixed (BassBridge), so none of the stretch
    // is given back.
    const double rate = 48000.0, x = pickMetres, length = BassString::scaleMetres;
    for (int s : {0, 3})
    {
        const auto& spec = BassString::construction(s);
        const double tension = spec.kilogramsPerMetre * std::pow(2.0 * length * spec.openHz, 2.0);
        const double steel = 2.0 * length * std::sqrt(207e9 * tension * spec.stiffness / pi);
        const auto sharpening = [&](double newtons, double startSeconds, double seconds) {
            const auto pitch = [&](double force) {
                auto string = makeString(rate, s, 0);
                string->pluck(force, x, 0.0);
                const auto y = run(*string, rate, startSeconds + seconds);
                return peakFrequency(y, rate, startSeconds, seconds, spec.openHz, 3.0);
            };
            return cents(pitch(newtons), pitch(lightNewtons));
        };
        const auto theory = [&](double newtons) {
            const double energy = newtons * newtons * x * (length - x) / (2.0 * tension * length);
            return cents(1.0 + steel * energy / (4.0 * length * tension * tension), 1.0);
        };
        // Late, the pitch moves slowly and the window can be long: a tenth
        // of a second holds only four periods of the E, which its partials'
        // images pull more than the stretch does by then.
        const double hard = sharpening(2.0, 0.02, 0.1), soft = sharpening(1.0, 0.02, 0.1);
        const double late = sharpening(2.0, 1.5, 0.5);
        std::printf("string %d at 2 N: %.2f cents sharp over 20-120 ms (theory %.2f at release), "
                    "%.2f at 1 N, %.2f over 1.5-2 s\n",
                    s, hard, theory(2.0), soft, late);
        // By the window's middle the string has lost some of its energy,
        // its upper partials fastest, so it is a little under (allowing ~1-2%
        // finite-window rounded-core offset over 4 periods of E1).
        check(hard < 1.02 * theory(2.0) && hard > 0.85 * theory(2.0),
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
    for (int s : {0, 2, 3})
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
        const auto bent = run(*string, rate, 0.7);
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
                before = std::abs(taps[0]) > before ? std::abs(taps[0]) : before;
            slid.push_back(taps[0]);
        }
        string->setTuning(9.0, 1.0, true);
        const auto after = run(*string, rate, 0.7);
        check(std::abs(cents(peakFrequency(after, rate, want, 3.0), want)) < 0.5,
              "a slide to the 9th fret is in tune there");
        check(peakAbs(slid) < 1.5 * before, "a slide adds no energy");
    }
}

void testDispersionRetuning()
{
    // At 1.35x pitch the old half-period still fits on the new loop at
    // 2.4x. Try a bend (ramped) and a refret (immediate) without forcing
    // a relocation. Inspect the wave as it arrives at the neck. Moving
    // the split can hide a burst there from the pickup.
    constexpr double rate = 384000.0;
    for (int s : {0, 3})
        for (double fret : {0.0, 1.0})
        {
            auto string = makeString(rate, s, 0.0);
            string->setTuning(0.0, 1.35 * 1.35);
            const double incident = lightNewtons / (2.0 * string->impedance());
            string->pluck(lightNewtons, pickMetres, 0.0002);
            run(*string, rate, 0.2);
            string->setTuning(fret, 2.4 * 2.4);
            std::array<float, BassString::tapCount> taps {}, alongTop {};
            for (int i = 0; i < BassString::dispersionSections; ++i)
            {
                check(std::abs(string->arrive()) < 2.0 * incident,
                      "a refret or bend keeps dispersion memory from bursting into the neck");
                string->leave(0.0f, taps, alongTop);
            }
        }

    // A small vibrato step crosses the dispersion refit threshold.
    // Reversing it before the next sample must leave the wave intact.
    for (double sampleRate : {48000.0, 384000.0})
        for (int index : {0, 2, 3})
        {
            auto clean = makeString(sampleRate, index, 0.0);
            clean->pluck(lightNewtons, pickMetres, 0.0002);
            run(*clean, sampleRate, 0.2);
            auto bent = std::make_unique<BassString>(*clean);
            bent->setTuning(0.0, 1.025);
            bent->setTuning(0.0, 1.0);
            check(run(*clean, sampleRate, 0.05) == run(*bent, sampleRate, 0.05),
                  "a small vibrato step and its reversal leave the ringing string undamped");
        }
}

void testLargeBendRelocatesBothRails()
{
    // At 4x pitch, the old left rail alone is longer than a full new
    // period. Neither a 32 nor a 64 sample ramp can walk it far enough.
    // The safe split must therefore be immediate and independent of the
    // ramp duration. The old allpass states must not burst into the rail.
    for (double rate : {48000.0, 384000.0})
        for (int s : {0, 3})
        {
            const auto jump = [&](int ramp) {
                auto string = std::make_unique<BassString>();
                string->prepare(rate, s, ramp);
                string->setTaps({bridgeMetres});
                string->pluck(lightNewtons, pickMetres, 0.0002);
                run(*string, rate, 0.2);
                string->setTuning(0.0, 16.0);
                return run(*string, rate, 0.1);
            };
            const auto bent = jump(32);
            check(bent == jump(64), "a two-octave bend relocates the split before reading the shorter loop");
            const auto& spec = BassString::construction(s);
            const double z = spec.kilogramsPerMetre * 2.0 * BassString::scaleMetres * spec.openHz;
            const double peak = peakAbs(bent);
            check(peak > 0.0 && peak < lightNewtons / z,
                  "relocating the rails keeps the peak below two incident pluck waves");
        }
}

void testReversedBend()
{
    // Begin opening a very short loop, then reverse while the split
    // passes the midpoint of the new note. An old target used to keep
    // walking past that note's entire period.
    constexpr double rate = 48000.0;
    constexpr int index = 3;
    auto string = std::make_unique<BassString>();
    string->prepare(rate, index, 32);
    string->setTaps({bridgeMetres});
    string->pluck(lightNewtons, pickMetres, 0.0002);
    run(*string, rate, 0.2);
    string->setTuning(0.0, 16.0);
    run(*string, rate, 0.1);
    string->setTuning(0.0, 1.0);
    run(*string, rate, 39.0 / rate);
    string->setTuning(0.0, 2.4 * 2.4);
    const auto after = run(*string, rate, 0.71);
    const double target = 2.4 * BassString::construction(index).openHz;
    const double hz = peakFrequency(after, rate, target, 4.0);
    std::printf("reversed bend %.3f Hz, target %.3f Hz\n", hz, target);
    check(std::abs(cents(hz, target)) < 1.0, "a rapid bend reversal stays in tune");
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
                    fret = std::floor(next() * 21.0);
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
    // A 1.5 N release sends at most a few m/s on the lightest string, and
    // overlapping plucks add; 40 m/s rules out runaway.
    check(peak < 40.0, "frets, bends and plucks keep the string bounded");
}

void testImpactTravel()
{
    // Isolate the two local modes by subtracting an otherwise identical
    // stroke. The first contact must follow the actual displacement.
    // Once launched, a packet has one inverted saddle reflection.
    constexpr double tap = 0.149, hit = 0.272, at = 0.17;
    const double speed = 2.0 * BassString::scaleMetres * BassString::construction(0).openHz;
    for (double rate : {44100.0, 48000.0, 96000.0, 192000.0})
    {
        auto strike = [=](bool pop, double impulse, double gap, double drive,
                          double repeat = 0.0, double second = -1.0, double rebound = 0.0) {
            auto string = makeString(rate, 0, 0.0, tap);
            string->setFretObstacle(hit, gap);
            BassString::SlapPopParams impact {};
            impact.technique = pop ? BassString::PluckTechnique::pop : BassString::PluckTechnique::slap;
            impact.slapThumpImpulse = pop ? 0.0 : drive;
            impact.slapClackImpulse = impulse;
            impact.reboundShare = rebound;
            impact.fretImpactDecaySeconds = 0.016;
            impact.fretImpactStiffness = 3.6e7;
            string->pluck(pop ? -drive : 0.0, at, 0.00025, 0.0, false, 0.0,
                          BassString::contactStiffness, 0.0, 0.0, 0.0, 0.0, impact);
            if (repeat <= 0.0)
                return run(*string, rate, 0.050);
            auto first = run(*string, rate, repeat);
            if (second < 0.0)
                string->pluck(0.35, at, 0.0007);
            else
            {
                impact.technique = BassString::PluckTechnique::slap;
                impact.slapThumpImpulse = 10.5;
                impact.slapClackImpulse = second;
                string->pluck(6.0, at, 0.00025, 0.0, false, 0.0,
                              BassString::contactStiffness, 0.0, 0.0, 0.0, 0.0, impact);
            }
            auto tail = run(*string, rate, 0.050 - first.size() / rate);
            first.insert(first.end(), tail.begin(), tail.end());
            return first;
        };
        for (bool pop : {false, true})
        {
            // Isolate winding drag by removing all other drive. With no
            // obstacle, compare the direct wave before the first saddle
            // reflection or tension feedback reaches the tap.
            const auto brush = [=](double force) {
                auto string = makeString(rate, 0, 0.0, tap);
                BassString::SlapPopParams stroke {};
                stroke.technique = pop ? BassString::PluckTechnique::pop : BassString::PluckTechnique::slap;
                string->pluck(0.0, at, 0.00025, 0.0, false, 0.0, BassString::contactStiffness,
                              0.0, 0.0, 0.0, 0.0, stroke, force, pop ? 0.0035 : 0.0065);
                return run(*string, rate, 0.003);
            };
            const auto silent = brush(0.0), half = brush(0.025), full = brush(0.05);
            double power = 0.0, residual = 0.0;
            for (size_t i = 0; i < full.size(); ++i)
            {
                power += full[i] * full[i];
                const double error = full[i] - 2.0 * half[i];
                residual += error * error + silent[i] * silent[i];
            }
            check(power > 0.0 && residual < 1e-8 * power,
                  "slap and pop transmit the specified skin force, including silence");

            const double drive = pop ? 5.4 : 10.5;
            const auto x = strike(pop, 8.0, 0.0006, drive);
            const auto plain = strike(pop, 0.0, 0.0006, drive);
            const double earliest = ((hit - at) + (hit - tap)) / speed;
            const double returnTime = 2.0 * tap / speed;
            size_t start = x.size();
            double first = 0.0, echo = 0.0, outside = 0.0, onset = -1.0;
            for (size_t i = 0; i < x.size(); ++i)
            {
                const double t = (static_cast<double>(i) + 1.0) / rate;
                const double packet = x[i] - plain[i];
                if (packet == 0.0)
                    continue;
                if (onset < 0.0)
                {
                    start = i;
                    onset = t;
                }
                const double a = t - onset;
                const double b = a - returnTime;
                if (a < 0.0038)
                    first += packet * packet;
                else if (b >= -2.0 / rate && b < 0.0038 + 1.0 / rate)
                    echo += packet * packet;
                else
                    outside += packet * packet;
            }
            check(onset > earliest && onset < 0.020, "the wave must actually hit before the fret sounds");
            check(first > 0.0 && std::abs(echo / first - 1.0) < 0.002,
                  "the pickup hears the direct collision and one saddle reflection");
            check(outside == 0.0, "the local collision modes do not ring in the loop");
            // The nut branch has two extra runs of the open span above
            // the crown. Compare signed cross-correlation with the first
            // pulse at the nearest sample (the delay itself is fractional).
            const auto back = strike(pop, 8.0, 0.0006, drive, 0.0, -1.0, 0.78);
            const double flight = 2.0 * (BassString::scaleMetres - hit) / speed;
            const size_t delay = static_cast<size_t>(std::llround(flight * rate));
            const bool fits = delay > 0 && start + delay + static_cast<size_t>(0.0038 * rate) < back.size();
            check(fits, "impact and return fit inside the recording");
            if (fits)
            {
                check(std::equal(x.begin(), x.begin() + start + delay - 1, back.begin()),
                      "a return cannot precede the trip to the nut and back");
                double cross = 0.0;
                for (size_t i = start; i < start + static_cast<size_t>(0.0038 * rate); ++i)
                    cross += (x[i] - plain[i]) * (back[i + delay] - x[i + delay]);
                check(cross < -0.65 * first && cross > -0.81 * first,
                      "the returning impact inverts at the nut and loses energy");
            }
            check(x == strike(pop, 8.0, 0.0006, drive, 0.0, -1.0, -1.0)
                      && strike(pop, 8.0, 0.0006, drive, 0.0, -1.0, 1.0)
                          == strike(pop, 8.0, 0.0006, drive, 0.0, -1.0, 2.0),
                  "return amplitude stays in the passive range");
            check(strike(pop, 8.0, 0.004, 0.01, 0.0, -1.0, 0.78) == strike(pop, 0.0, 0.004, 0.01),
                  "a miss cannot create a return");
            // Pluck again while the first packet is crossing the pickup.
            // The new gesture changes the string but the travelling impact
            // and its bridge reflection must finish uninterrupted.
            const double repeat = onset + 0.0008;
            for (double second : {-1.0, 6.0})
            {
                const auto again = strike(pop, 8.0, 0.0006, drive, repeat, second);
                const auto dry = strike(pop, 0.0, 0.0006, drive, repeat, second);
                if (second > 0.0)
                    check(dry != strike(pop, 0.0, 0.0006, drive, repeat, 0.0),
                          "a second impact can sound while the first is travelling");
                double diff = 0.0;
                for (size_t i = 0; i < x.size(); ++i)
                {
                    const double error = (again[i] - dry[i]) - (x[i] - plain[i]);
                    diff += error * error;
                }
                check(diff < 1e-10 * first, "a rapid new stroke cannot cut off a travelling impact");
            }
            check(strike(pop, 8.0, 0.0, drive) == strike(pop, 0.0, 0.0, drive),
                  "the picking hand cannot strike a missing fret");
            check(strike(pop, 8.0, 0.004, 0.01) == strike(pop, 0.0, 0.004, 0.01),
                  "a stroke that misses the fret excites no local impact modes");
        }
    }
}

void testFractionalSlip()
{
    // One point contact, directly under the coil. Start unloaded and
    // reach the slip force a quarter sample in, then repeat with the
    // string already held at the slip force, as for a fingertip.
    const double speed = 2.0 * BassString::scaleMetres * BassString::construction(0).openHz;
    for (double rate : {44100.0, 96000.0, 384000.0})
        for (double force : {-lightNewtons, lightNewtons})
        {
            const double at = std::round(0.15 * rate / speed) * speed / rate;
            auto str = makeString(rate, 0, 0.0, at);
            const double twoZ = 2.0 * str->impedance();
            const double k = BassString::contactStiffness;
            const double push = std::abs(force) / (twoZ * -std::expm1(-0.25 * k / (rate * twoZ)));
            for (double held : {0.0, 1.0})
            {
                str->reset();
                str->pluck(force, at, 4.0 / rate, push, false, held, k, 0.0, 0.0, 0.34);
                const double u = (held > 0.0 ? 1.0 : 0.75) / 4.0;
                const double left = 0.66 * std::cos(0.5 * pi * u) + 0.17 * (1.0 + std::cos(pi * u));
                const double v = run(*str, rate, 1.0 / rate).front();
                check(std::abs(v * twoZ / force - (left - held)) < 1e-5,
                      "the release starts inside the slip sample in either direction");
            }
            str->reset();
            str->pluck(force, at, 0.5 / rate, push, false, 0.0, k, 0.0);
            check(run(*str, rate, 1.0 / rate).front() == 0.0f,
                  "a release shorter than the rest of the slip sample completes immediately");
        }
}

void testWideContact()
{
    // Same spring as testPickContact. Read beyond the pad before
    // either reflection can return. The 12 mm thumb spans dozens of
    // rail samples at the highest clock, yet it must not feel its
    // own outgoing waves as a push back from the string.
    constexpr double tap = 0.216, pick = 0.17;
    const double waveSpeed = 2.0 * BassString::scaleMetres * BassString::construction(0).openHz;
    for (double rate : {44100.0, 96000.0, 192000.0, 384000.0})
        for (double width : {0.002, 0.0055, 0.012})
        {
            auto string = makeString(rate, 0, 0.0, tap);
            const double k = BassString::contactStiffness;
            const double tau = 2.0 * string->impedance() / k;
            const double leaky = 1.0 / (1.0 / tau + 2.0 * pi * 5.0);
            string->pluck(100.0, pick, 0.0002, 1.0, false, 0.0, k, 0.0, width);
            const auto y = run(*string, rate, 0.006);
            double worst = 0.0;
            for (size_t i = 0; i < y.size(); ++i)
            {
                const double t = (static_cast<double>(i) + 1.0) / rate - (tap - pick) / waveSpeed;
                if (t < 0.05 / waveSpeed || t > 0.30 / waveSpeed)
                    continue;
                const double want = leaky / tau * (1.0 - std::exp(-t / leaky));
                worst = std::max(worst, std::abs(y[i] - want));
            }
            check(worst < 0.001, "a wide contact drives the string through its grip at every clock");
        }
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
    auto string = makeString(rate, 0, 0.0, neckMetres);
    const double tau = 2.0 * string->impedance() / BassString::contactStiffness;
    const double leaky = 1.0 / (1.0 / tau + 2.0 * pi * 5.0);
    const double waveSpeed = 2.0 * BassString::scaleMetres * BassString::construction(0).openHz;
    const double travel = (neckMetres - pickMetres) / waveSpeed;
    const double returns = 2.0 * pickMetres / waveSpeed + travel;
    string->pluck(100.0, pickMetres, 0.0002, speed);
    const std::vector<float> held = run(*string, rate, returns);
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
    for (int s : {0, 3})
    {
        auto plain = makeString(rate, s, 0.0, neckMetres);
        plain->pluck(2.5, pickMetres, 0.0002);
        const double reference = rms(run(*plain, rate, 0.06));
        for (double stroke : {0.5, 1.5 * 2.5 / (2.0 * plain->impedance())})
        {
            auto pushed = makeString(rate, s, 0.0, neckMetres);
            pushed->pluck(2.5, pickMetres, 0.0002, stroke);
            const std::vector<float> out = run(*pushed, rate, 0.06);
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
    // beyond it, T = mu (2 L f)^2 on the open string's scale. The force's
    // 5 Hz DC blocker lets that rest creep back as exp(-2 pi 5 t), 16 % by
    // the middle of the G's first period, so the swing under each tap
    // centres there on the line times that creep's mean over the period,
    // within 3 %.
    const double rate = 96000.0, force = 1.0;
    const auto& spec = BassString::construction(3);
    const double tension = spec.kilogramsPerMetre
        * std::pow(2.0 * BassString::scaleMetres * spec.openHz, 2.0);
    for (double fret : {0.0, 7.0})
        for (double x : {neckMetres, bridgeMetres})
        {
            auto string = makeString(rate, 3, fret, x);
            string->pluck(force, pickMetres, 0.0001);
            const double speaking = BassString::scaleMetres * std::pow(2.0, -fret / 12.0);
            const double statics = x < pickMetres
                ? force * x * (speaking - pickMetres) / (tension * speaking)
                : force * pickMetres * (speaking - x) / (tension * speaking);
            check(std::abs(string->restingDeflection(force, x) / statics - 1.0) < 1e-6,
                  "the held force bends the string as taut-string statics say");
            const double period = 1.0 / string->fundamentalHz();
            const std::vector<float> v = run(*string, rate, 0.0005 + period);
            double y = 0.0, sum = 0.0, creep = 0.0;
            const size_t from = static_cast<size_t>(0.0005 * rate);
            for (size_t i = 0; i < v.size(); ++i)
            {
                y += v[i] / rate;
                if (i >= from)
                {
                    sum += y;
                    creep += std::exp(-2.0 * pi * 5.0 * static_cast<double>(i + 1) / rate);
                }
            }
            const double centre = sum / static_cast<double>(v.size() - from);
            const double want = statics * creep / static_cast<double>(v.size() - from);
            std::printf("fret %.0f tap at %.0f mm: rest %.3f mm, swing centre %.3f mm, want %.3f\n",
                        fret, 1000.0 * x, 1000.0 * statics, 1000.0 * centre, 1000.0 * want);
            check(std::abs(-centre / want - 1.0) < 0.03,
                  "released, the string swings about the line it was held from");
        }
}

void testDeterminism()
{
    const auto render = [] {
        auto string = makeString(48000.0, 2, 3);
        string->pluck(1.2, pickMetres, 0.0003);
        return run(*string, 48000.0, 0.5);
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
    run(*string, rate, 0.2);
    string->setDamper(0, 0.13, 2.0, 0.03);
    string->setDamper(1, 0.29, 2.0, 0.03);
    run(*string, rate, 1.8);
    const std::vector<float> tail = run(*string, rate, 0.1);
    float peak = 0.0f;
    for (float v : tail)
        peak = std::max(peak, std::abs(v));
    check(peak < 1e-8f, "a muted E sheds its 0 Hz standing slope within 1.8 s");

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
        run(*played, rate, 0.5);
        played->setDamper(0, 0.10, 5.0, 0.05);
        run(*played, rate, 0.5);
        played->setDamper(0, 0.10, 0.0, 0.0);
        played->pluck(2.0, pickMetres, 0.0003, 1.5, false, 0.42);
        return run(*played, rate, 0.05);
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
        const auto y = run(*string, rate, 2.4);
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
        * dashpotDecayPerSecond(0, impedance, 0.5, xHalf, BassString::scaleMetres, waveSpeed);
    std::printf("fractional midpoint dashpot (7.5 samples): %.3f dB/s, string theory %.3f dB/s\n",
                extraHalf, wantHalf);
    check(std::abs(extraHalf / wantHalf - 1.0) < 0.01,
          "a fractional-sample midpoint dashpot presents the exact physical impedance");

    // The old combined fixture only asserted that a hard positive pluck
    // sounded different from a negative one. That mirrored the velocity
    // limiter; it did not establish that a string met a physical crown.
}

// A string's swing at 2.5 to 6 kHz, the P-bass benchmark's wrap band
// (bench_pbass_dry.py): its power, dB, and its share of all of it, dB. Two
// passes of an RBJ band-pass at the band's geometric centre, its warping
// under 0.2 dB at the strings' lowest rate, 88.2 kHz.
struct WrapBand
{
    double level, share;
};

WrapBand wrapBand(const std::vector<float>& x, double rate)
{
    const double w0 = 2.0 * pi * std::sqrt(2500.0 * 6000.0) / rate;
    const double q = std::sqrt(2500.0 * 6000.0) / (6000.0 - 2500.0);
    const double alpha = std::sin(w0) / (2.0 * q);
    const double a0 = 1.0 + alpha;
    const double b0 = alpha / a0, b2 = -alpha / a0;
    const double a1 = -2.0 * std::cos(w0) / a0, a2 = (1.0 - alpha) / a0;
    double band = 0.0, total = 0.0;
    double x1 = 0.0, x2 = 0.0, y1 = 0.0, y2 = 0.0, z1 = 0.0, z2 = 0.0, u1 = 0.0, u2 = 0.0;
    for (const float v : x)
    {
        const double y = b0 * v + b2 * x2 - a1 * y1 - a2 * y2;
        x2 = x1;
        x1 = v;
        y2 = y1;
        y1 = y;
        const double z = b0 * y + b2 * u2 - a1 * z1 - a2 * z2;
        u2 = u1;
        u1 = y;
        z2 = z1;
        z1 = z;
        band += z * z;
        total += static_cast<double>(v) * v;
    }
    const double n = static_cast<double>(x.size());
    return {10.0 * std::log10(band / n + 1e-30), 10.0 * std::log10((band + 1e-30) / (total + 1e-30))};
}

void testFretCrownRateInvariance()
{
    // A fretted string swung into the crown of a higher fret, at the rates
    // the strings run at for every host rate (88.2 kHz for 44.1, 96 for 48
    // and 96, 192 for 192), from a stroke that only reaches the crown to
    // strokes that drive into it, read over the first touches (150 ms).
    // Where the crown sat on the rails and how its force started both moved
    // with the rate until 0.7.0 (BassString::leave): the G at the 12th fret
    // read up to 7.7 dB apart in this band between rates, and jumped 14 dB
    // between strokes 8 MIDI velocities apart (the P-bass benchmark's
    // sample-rate sweep, 2026-12-03).
    const double rates[] = {88200.0, 96000.0, 192000.0};
    struct Case
    {
        int string;
        double fret;
    };
    // The strokes step by 6.6 % in force, what 8 MIDI velocities give a
    // hard stroke (BasstraPerformer's velocity law at v100 to v127).
    constexpr int strokes = 9;
    for (const Case c : {Case {3, 12.0}, Case {0, 5.0}, Case {1, 0.0}})
    {
        WrapBand band[3][strokes] {};
        for (int r = 0; r < 3; ++r)
        {
            for (int k = 0; k < strokes; ++k)
            {
                const double rate = rates[r];
                auto string = makeString(rate, c.string, c.fret);
                const double crown = string->fretMetres(20.0);
                // The crown stands where a stroke of 2 N holds the string,
                // which the release's swing carries past it.
                string->setFretObstacle(crown, string->restingDeflection(2.0, crown));
                string->pluck(1.6 * std::pow(1.066, k), pickMetres, 0.0006);
                band[r][k] = wrapBand(run(*string, rate, 0.15), rate);
            }
        }
        double worstRate = 0.0, worstStep = 0.0, worstFall = 0.0, leastRise = 1e9;
        for (int r = 0; r < 3; ++r)
            leastRise = std::min(leastRise, band[r][strokes - 1].level - band[r][0].level);
        for (int k = 0; k < strokes; ++k)
        {
            for (int r = 1; r < 3; ++r)
                worstRate = std::max({worstRate, std::abs(band[r][k].share - band[0][k].share),
                                      std::abs(band[r][k].level - band[0][k].level)});
            for (int r = 0; r < 3 && k > 0; ++r)
            {
                worstStep = std::max(worstStep, band[r][k].level - band[r][k - 1].level);
                worstFall = std::max(worstFall, band[r][k - 1].level - band[r][k].level);
            }
        }
        std::printf("crown: string %d fret %.0f at 96 kHz, 2.5-6 kHz by stroke:", c.string, c.fret);
        for (int k = 0; k < strokes; ++k)
            std::printf(" %.1f", band[1][k].level);
        std::printf(" dB, share");
        for (int k = 0; k < strokes; ++k)
            std::printf(" %.1f", band[1][k].share);
        std::printf(" dB; across rates %.2f dB at most, steps up to %.2f dB, falls up to %.2f dB, "
                    "hardest over lightest %.2f dB at least\n", worstRate, worstStep, worstFall, leastRise);
        check(worstRate <= 1.0, "the crown sounds alike at every string rate");
        check(worstStep <= 6.0, "a stroke 8 velocities harder brings the crown in by at most 6 dB");
        check(leastRise > 0.0, "the hardest stroke sounds the crown more than the lightest");
        // A string driven into the crown rattles on it, touching it more than
        // once a period, and where each touch lands moves with the stroke:
        // a stroke can sound the band up to 2.5 dB under a lighter one, at
        // every rate alike, as the G's 2nd and 7th strokes here do. That is
        // the rattle's own, not a step of the contact; a deeper dip is.
        check(worstFall <= 3.0, "a harder stroke does not sound the crown much less");
    }
}

void testBareStringPolarity()
{
    // The bare string and yielding neck are symmetric about rest; tension
    // modulation depends on energy, so reversing the applied force reverses
    // the entire waveform even at a hard attack. A unilateral crown contact
    // would require an explicitly positioned obstacle and its clearance.
    // The 20th fret is the instrument's last: no following crown exists there.
    for (double fret : {0.0, 5.0, 20.0})
        for (double force : {1.0, 4.0})
        {
            auto positive = makeString(48000.0, 2, fret);
            auto negative = makeString(48000.0, 2, fret);
            positive->pluck(force, pickMetres, 0.0001);
            negative->pluck(-force, pickMetres, 0.0001);
            const auto a = run(*positive, 48000.0, 0.1);
            const auto b = run(*negative, 48000.0, 0.1);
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
    run(*used, rate, 1.0);
    used->reset();
    used->pluck(1.5, pickMetres, 0.0003);
    const auto afterReset = run(*used, rate, 0.4);

    auto fresh = makeString(rate, 0, 5);
    fresh->pluck(1.5, pickMetres, 0.0003);
    const auto expected = run(*fresh, rate, 0.4);
    check(afterReset == expected, "BassString::reset() leaves bit-exact fresh state across ring wraps");
}

void testPalmTuning()
{
    double worst = 0.0;
    for (const double rate : {44100.0, 48000.0, 96000.0})
        for (int s : {0, 2, 3})
            for (int fret : {0, 12, 20})
            {
                auto string = makeString(rate, s, fret, neckMetres);
                string->setDamper(0, 0.020, 2.0, 0.015);
                string->pluck(lightNewtons, pickMetres, 0.0002);
                const auto y = run(*string, rate, 0.24);
                const double f0 = equalTempered(openNotes[s] + fret);
                // At least eight periods: over 80 ms, three of the open E's,
                // the window's image of the negative frequency reads the E
                // 3.5 cents flat unmuted.
                const double window = std::max(0.080, 8.0 / f0);
                const double measured = peakFrequency(y, rate, 0.008, window, f0, 0.10 * f0);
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

void testPickApertureAndFleshCurve()
{
    const double rate = 48000.0;
    const auto energyOver = [&](const BassString& sRef, const std::vector<float>& y, double lo, double hi) {
        double sum = 0.0;
        const double f0 = sRef.fundamentalHz();
        for (int n = 1; n * f0 < hi; ++n)
            if (n * f0 >= lo)
                sum += std::pow(magnitude(y, rate, 0.0, 0.25, n * f0), 2.0);
        return decibels(sum + 1e-30);
    };

    auto pointed = makeString(rate, 0, 0, neckMetres);
    pointed->pluck(2.5, BassString::scaleMetres / 5.0, 0.0012, 0.0, false, 0.0,
                   BassString::contactStiffness, 1.0, 0.0, 0.0);
    const auto yPoint = run(*pointed, rate, 0.30);

    auto fleshy = makeString(rate, 0, 0, neckMetres);
    fleshy->setTapAperture(0.006);
    fleshy->pluck(2.5, BassString::scaleMetres / 5.0, 0.0012, 0.0, false, 0.0,
                  BassString::contactStiffness, 1.0, 0.006, 0.8);
    const auto yFlesh = run(*fleshy, rate, 0.30);

    const double lowDiff = std::abs(energyOver(*fleshy, yFlesh, 35.0, 110.0)
                                    - energyOver(*pointed, yPoint, 35.0, 110.0));
    const double hiDrop = energyOver(*pointed, yPoint, 1500.0, 5000.0)
                        - energyOver(*fleshy, yFlesh, 1500.0, 5000.0);
    // Symmetry of aperture preserves the L/4 4th-harmonic notch too.
    const double f0 = fleshy->fundamentalHz();
    const double around4 = 0.5 * (decibels(magnitude(yFlesh, rate, 0.05, 0.2, 3.0 * f0))
                                  + decibels(magnitude(yFlesh, rate, 0.05, 0.2, 6.0 * f0)));
    const double at4 = decibels(magnitude(yFlesh, rate, 0.05, 0.2, 4.0 * f0));
    std::printf("aperture+flesh: fundamental diff %.2f dB, 1.5-5 kHz drop %+.1f dB, L/4 notch %.1f dB\n",
                lowDiff, hiDrop, at4 - around4);
    check(lowDiff < 0.8, "spatial pluck/aperture preserves fundamental energy");
    check(hiDrop > 4.0, "spatial pluck/aperture and smooth fingertip slip tame high-frequency corner fizz");
    check(at4 - around4 < -30.0, "symmetric pickup aperture preserves L/4 harmonic cancellation");
}

// The loop filter meets the table at every rate (BassString::designLoss):
// the pole-zero loses each string's fundamental, eighth-harmonic and top
// decays (scaled at age > 0 by BassString::wornEighthDampingGain and
// BassString::wornHighDampingGain for midrange-balanced wear), and the
// wraps' lowpass the fresh table's wrapLoss plus string age times
// wornWrapLoss at wrapHz, within 0.1 dB/s, at the strings' rates from
// 44.1 to 192 kHz (88.2 and 176.4 are the engine's oversampled 44.1 and 88.2,
// BasstraEngine), fresh and worn, open, fretted and slackened under the E.
// Each is read off the designed filter at its design point and taken back
// to dB/s through the trip's share (lossShare). Until 0.9.0 the design held
// its roots' ratio to 0.9999, a root to 0.986, and a shorter eighth-harmonic
// decay on the low strings (4.0 s on the E) missed by 4.7 dB at 192 kHz.
void testLossDesign()
{
    double worst = 0.0, worstWrap = 0.0;
    for (double rate : {44100.0, 48000.0, 88200.0, 96000.0, 176400.0, 192000.0})
        for (double age : {0.0, 1.0})
            for (int s = 0; s < BassString::stringCount; ++s)
                for (double fret : {-5.0, 0.0, 12.0, 20.0})
                {
                    const auto& spec = BassString::construction(s);
                    auto string = makeString(rate, s, fret, bridgeMetres, age);
                    const double share = string->lossShare();
                    const auto perSecond = [&](double decibelsPerTrip) {
                        return decibelsPerTrip * spec.openHz / share;
                    };
                    const double hz[3] = {spec.openHz, 8.0 * spec.openHz, std::min(spec.highHz, 0.45 * rate)};
                    const double want[3] = {
                        60.0 / spec.t60Fundamental,
                        (1.0 + BassString::wornEighthDampingGain * age) * 60.0 / spec.t60EighthHarmonic,
                        (1.0 + BassString::wornHighDampingGain * age) * 60.0 / spec.t60High};
                    for (int k = 0; k < 3; ++k)
                        worst = std::max(worst, std::abs(perSecond(string->lossDecibelsPerTrip(hz[k])) - want[k]));
                    const double wraps = spec.wrapLoss + age * spec.wornWrapLoss;
                    const double readWraps
                        = perSecond(string->wrapDecibelsPerTrip(std::min(BassString::wrapHz, 0.45 * rate)));
                    worstWrap = std::max(worstWrap, std::abs(readWraps - wraps));
                }
    std::printf("loop filter against the table at 44.1 to 192 kHz, fresh and worn: decays within %.4f dB/s, "
                "the wraps within %.4f dB/s\n", worst, worstWrap);
    check(worst < 0.1, "the loop filter meets every string's three decays at every rate");
    check(worstWrap < 0.1, "the wraps' lowpass meets the string age's loss at every rate");
}

// 800 Hz to 5 kHz of x, two passes of an RBJ band-pass at the band's
// geometric centre (as wrapBand), its mean square over [start, start +
// length), dB.
double bandDb(const std::vector<float>& x, double rate, double lo, double hi, double start, double length)
{
    const double centre = std::sqrt(lo * hi);
    const double w0 = 2.0 * pi * centre / rate, q = centre / (hi - lo);
    const double alpha = std::sin(w0) / (2.0 * q), a0 = 1.0 + alpha;
    const double b0 = alpha / a0, b2 = -alpha / a0, a1 = -2.0 * std::cos(w0) / a0, a2 = (1.0 - alpha) / a0;
    double x1 = 0.0, x2 = 0.0, y1 = 0.0, y2 = 0.0, z1 = 0.0, z2 = 0.0, u1 = 0.0, u2 = 0.0, sum = 0.0;
    const auto first = static_cast<size_t>(start * rate), last = static_cast<size_t>((start + length) * rate);
    for (size_t i = 0; i < x.size() && i < last; ++i)
    {
        const double v = x[i];
        const double y = b0 * v + b2 * x2 - a1 * y1 - a2 * y2;
        x2 = x1; x1 = v; y2 = y1; y1 = y;
        const double z = b0 * y + b2 * u2 - a1 * z1 - a2 * z2;
        u2 = u1; u1 = y; z2 = z1; z1 = z;
        if (i >= first)
            sum += z * z;
    }
    return 10.0 * std::log10(sum / static_cast<double>(last - first) + 1e-30);
}

// Every sample finite, and none a subnormal (the strings flush them).
bool clean(const std::vector<float>& y)
{
    for (float v : y)
        if (!std::isfinite(v) || (v != 0.0f && std::abs(v) < FLT_MIN))
            return false;
    return true;
}

// String age: the worn wraps take 800 Hz to 5 kHz down faster at every age
// step on every string, open and at the 5th fret, as their table says (the
// boom study's worn preview, BassString.cpp), the fundamental untouched;
// every sample finite and no subnormal, at every rate.
void testStringAge()
{
    const double rate = 48000.0;
    bool ordered = true, held = true;
    for (int s = 0; s < BassString::stringCount; ++s)
        for (double fret : {0.0, 5.0})
        {
            double drop[3] {}, fundamental[3] {};
            const double ages[3] = {0.0, 0.5, 1.0};
            for (int a = 0; a < 3; ++a)
            {
                auto string = makeString(rate, s, fret, bridgeMetres, ages[a]);
                string->pluck(lightNewtons, pickMetres, 0.0002);
                const auto y = run(*string, rate, 0.4);
                drop[a] = bandDb(y, rate, 800.0, 5000.0, 0.0, 0.06) - bandDb(y, rate, 800.0, 5000.0, 0.06, 0.14);
                const double f0 = string->fundamentalHz();
                fundamental[a] = decibels(magnitude(y, rate, 0.1, 0.25, f0));
            }
            std::printf("string %d fret %.0f: 800 Hz-5 kHz falls %.2f, %.2f, %.2f dB from 0-60 to 60-200 ms at "
                        "string age 0, 0.5, 1; fundamental %+.3f, %+.3f dB\n",
                        s, fret, drop[0], drop[1], drop[2], fundamental[1] - fundamental[0],
                        fundamental[2] - fundamental[0]);
            // Each half step takes the band down faster: 3.3 dB more on the
            // open E, 1.9 on the A, 0.3 to 0.7 on the D and G, whose worn
            // wraps lose 80 and 40 dB/s at 2.8 kHz and far less at the
            // band's 0.8 to 1.5 kHz, where their partials carry it.
            ordered = ordered && drop[1] > drop[0] + 0.2 && drop[2] > drop[1] + 0.2;
            held = held && std::abs(fundamental[2] - fundamental[0]) < 0.5;
        }
    check(ordered, "a more worn string loses its 800 Hz to 5 kHz faster");
    check(held, "string age leaves the fundamental where it was");

    bool finite = true;
    for (double r : {44100.0, 48000.0, 96000.0, 192000.0})
        for (double age : {0.0, 1.0})
            for (int s = 0; s < BassString::stringCount; ++s)
            {
                auto string = makeString(r, s, 3.0, bridgeMetres, age);
                string->pluck(2.0, pickMetres, 0.0002);
                finite = finite && clean(run(*string, r, 1.0));
            }
    check(finite, "a worn string's output stays finite and free of subnormals at every rate");

    // Tiny positive ages near 0 (including sub-1e-15 where 10^(trip/10) rounds
    // to 1.0) must never produce a 0/0 NaN wrapPole, must sound finite and
    // audible, and must equal age 0 bit-for-bit once the clamped pole vanishes.
    bool tinyClean = true, tinyIdentical = true;
    for (int s = 0; s < BassString::stringCount; ++s)
    {
        auto refString = makeString(rate, s, 0.0, bridgeMetres, 0.0);
        refString->pluck(2.0, pickMetres, 0.0002);
        const auto refY = run(*refString, rate, 0.25);
        for (const double tiny : {4.94066e-324, 1e-300, 1e-20, 1e-16, 7.1e-16, 1e-15, 1e-12, 1e-6})
        {
            auto st = makeString(rate, s, 0.0, bridgeMetres, tiny);
            st->pluck(2.0, pickMetres, 0.0002);
            const auto y = run(*st, rate, 0.25);
            double peak = 0.0;
            for (float v : y)
                peak = std::max<double>(peak, std::abs(v));
            tinyClean = tinyClean && clean(y) && peak > 1e-3;
            if (tiny <= 1e-12)
                tinyIdentical = tinyIdentical && (y == refY);
        }
    }
    check(tinyClean, "tiny positive string ages stay finite, non-silent and free of subnormals");
    check(tinyIdentical, "negligible string ages vanish cleanly to age-0 bit-identity");
}

// A string age changed mid-note (BasstraEngine restates the tuning at its
// next control period) neither clicks nor gains energy: the wraps' lowpass
// state follows the loop while the pole is 0 (BassString::process), so
// turning it on starts it from the signal, and the loop's delay ramps to its
// new length as a bend's does. Read as the largest sample-to-sample step of
// the tap's velocity in the 5 ms after the change against the 20 ms before;
// the band's energy 50 to 150 ms after the change never rises over 50 ms
// before it.
void testStringAgeAutomation()
{
    const double rate = 48000.0;
    double worstStep = -300.0;
    bool passive = true, tuned = true;
    for (int s = 0; s < BassString::stringCount; ++s)
        for (const auto& [from, to] : {std::pair<double, double> {0.0, 1.0}, std::pair<double, double> {1.0, 0.0}})
        {
            auto string = makeString(rate, s, 5.0, bridgeMetres, from);
            string->pluck(1.0, pickMetres, 0.0002);
            auto y = run(*string, rate, 0.3);
            const double before = string->fundamentalHz();
            string->setStringAge(to);
            string->setTuning(5.0, 1.0);
            const auto z = run(*string, rate, 0.3);
            y.insert(y.end(), z.begin(), z.end());
            const auto at = static_cast<size_t>(0.3 * rate);
            const auto largestStep = [&](size_t a, size_t b) {
                double m = 0.0;
                for (size_t i = a + 1; i < b; ++i)
                    m = std::max(m, static_cast<double>(std::abs(y[i] - y[i - 1])));
                return m;
            };
            const double stepDb = 20.0 * std::log10(largestStep(at, at + static_cast<size_t>(0.005 * rate))
                                                    / largestStep(at - static_cast<size_t>(0.020 * rate), at));
            worstStep = std::max(worstStep, stepDb);
            passive = passive
                && bandDb(y, rate, 35.0, 5000.0, 0.35, 0.10) < bandDb(y, rate, 35.0, 5000.0, 0.20, 0.10);
            tuned = tuned && std::abs(1200.0 * std::log2(string->fundamentalHz() / before)) < 1e-9;
        }
    std::printf("string age switched mid-note (0 to 1, 1 to 0): largest step %+.2f dB over the 20 ms before\n",
                worstStep);
    // The wraps' lowpass, switched on from rest, stepped the loop by its
    // pole's share: the low E's at 400 dB/s, 0.4 at 96 kHz.
    check(worstStep < 1.0, "a string age changed mid-note does not click");
    check(passive, "a string age changed mid-note adds no energy");
    check(tuned, "a string age changed mid-note keeps the note's pitch");
}

// Releasing a fretted note toward an open string triggers openJoinPending and
// smoothly fades the string-end DC bleed over the 1.8 ms lift without a step
// click before draining to open rest.
void testOpenJoinFade()
{
    constexpr double rate = 48000.0;
    const auto band2to8k = [](const std::vector<float>& buf, int start, int len) {
        double sum = 0.0;
        const int bins = 12;
        for (int b = 0; b < bins; ++b)
        {
            const double hz = 2000.0 + (6000.0 * b) / (bins - 1);
            double c = 0.0, s = 0.0;
            for (int i = 0; i < len; ++i)
            {
                const double w = 0.5 - 0.5 * std::cos(2.0 * pi * (i + 0.5) / len);
                const double ph = 2.0 * pi * hz * i / rate;
                const double v = static_cast<double>(buf[static_cast<size_t>(start + i)]) * w;
                c += v * std::cos(ph);
                s += v * std::sin(ph);
            }
            sum += (c * c + s * s) / std::max(1, len * len);
        }
        return 10.0 * std::log10(std::max(sum, 1e-30));
    };

    auto string = makeString(rate, 0, 5.0);
    string->pluck(1.5, 0.17, 0.0011);
    const auto before = run(*string, rate, 0.12);
    const double pre2to8k = band2to8k(before, static_cast<int>(0.090 * rate), static_cast<int>(0.025 * rate));

    string->setDamper(1, string->fretMetres(5.0) + 0.006, 2.0, 0.025);
    string->setFingerEnd(1.5);
    run(*string, rate, 0.035);

    string->setTuning(0.0, 1.0, false);
    check(string->isJoiningOpen(), "releasing a lifted fretted note toward open starts open-join drain");
    const auto during = run(*string, rate, 0.100);
    check(!string->isJoiningOpen(), "open-join drain finishes cleanly to open string");

    bool finite = true;
    for (float s : during)
        finite = finite && std::isfinite(s);
    double worstLeave = -300.0;
    for (int off = 0; off <= static_cast<int>(0.075 * rate); off += 240)
        worstLeave = std::max(worstLeave, band2to8k(during, off, static_cast<int>(0.020 * rate)));
    std::printf("open-join fade: pre 2-8k=%.1f dB, worst leave=%.1f dB\n", pre2to8k, worstLeave);
    check(finite, "open-join fade drain produces finite samples");
    check(worstLeave < pre2to8k - 10.0,
          "open-join fade drain avoids a 2-8 kHz release step click");

    // Re-plucking as an open string settles accurately at the open pitch.
    string->setDamper(1, 0.0, 0.0);
    string->setFingerEnd(0.0);
    string->pluck(lightNewtons, 0.17, 0.0011);
    const auto openRing = run(*string, rate, 0.25);
    const double openHz = BassString::construction(0).openHz;
    const double peak = peakFrequency(openRing, rate, 0.02, 0.18, openHz, 3.0);
    check(std::abs(1200.0 * std::log2(peak / openHz)) < 1.0,
          "re-plucking after open-join fade rings in tune at the open fundamental");

    // Undamped immediate open-join while DC mean is large: after the 1.8 ms
    // fade ramp finishes (and before finishOpenJoin settles), meanBleed is
    // faded to 0 so the remaining passive drain carries far less low-frequency
    // DC bleed residual than an unfaded bleed would inject.
    auto direct = makeString(rate, 3, 12.0, 0.002);
    direct->pluck(3.0, 0.17, 0.0011);
    run(*direct, rate, 0.015);
    direct->setFingerEnd(1.5);
    direct->setTuning(0.0, 1.0, false);
    check(direct->isJoiningOpen(), "immediate open release starts open-join fade");
    const auto immediateDrain = run(*direct, rate, 0.015);
    check(!direct->isJoiningOpen(), "immediate open-join drain finishes");
    // Lift fade takes 1.8 ms (~86 samples); loop delay for G fret 12 is ~5.1 ms (~245 samples),
    // so during ~[5.2 ms, 6.3 ms] any arriving fret-end wave has left and only bridge DC bleed
    // could remain if openJoinFade had not zeroed meanBleed.
    // After the 1.8 ms fade ramp finishes, openJoinFade zeroes meanBleed for
    // the rest of the passive drain before finishOpenJoin settles. Without the
    // fade, DC bleed injects ~-5.0e-3 mean over 5-7.2 ms; with it, |mean| drops
    // more than twenty-fold (~2.2e-4).
    const auto sliceMean = [&](int a, int b) {
        double sum = 0.0;
        for (int i = a; i < b; ++i)
            sum += static_cast<double>(immediateDrain[static_cast<size_t>(i)]);
        return sum / static_cast<double>(b - a);
    };
    const double mean1 = sliceMean(static_cast<int>(0.002 * rate), static_cast<int>(0.005 * rate));
    const double mean2 = sliceMean(static_cast<int>(0.005 * rate), static_cast<int>(0.0072 * rate));
    std::printf("open-join undamped drain means: 2-5ms=%.6e 5-7.2ms=%.6e\n", mean1, mean2);
    check(std::abs(mean2) < 1.0e-3,
          "open-join fade suppresses DC bleed during the post-lift drain");
}

void testNonFiniteAndInvalidSetters()
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();

    // Unprepared string: characteristicImpedance == 0 and spec == nullptr.
    {
        BassString raw;
        raw.setDamper(0, 0.10, 2.0, 0.02);
        raw.setTuning(5.0, 1.0);
        check(raw.impedance() == 0.0, "unprepared setDamper/setTuning return safely without NaN");
    }

    // Invalid prepare rates and updateSamples <= 0 sanitize to 44100 Hz and rampSamples >= 1.
    for (double badRate : {nan, inf, -inf, 0.0, -48000.0})
    {
        BassString s;
        s.prepare(badRate, 0, 0);
        s.setTaps({bridgeMetres});
        s.pluck(0.5, pickMetres, 0.001);
        const auto out = run(s, 44100.0, 0.05);
        bool finite = true;
        float peak = 0.0f;
        for (float v : out)
        {
            finite = finite && std::isfinite(v);
            peak = std::max(peak, std::abs(v));
        }
        check(finite && peak > 1e-5f, "prepare sanitizes non-finite/non-positive rates and updateSamples <= 0");
    }

    // Invalid setTuning and setDamper inputs stay finite and bounded, then recover.
    BassString str;
    str.prepare(48000.0, 0, 32);
    str.setTaps({bridgeMetres});
    str.setTuning(nan, inf, false);
    check(std::isfinite(str.fundamentalHz()) && str.fundamentalHz() > 0.0
              && std::isfinite(str.impedance()) && str.impedance() > 0.0,
          "setTuning(NaN, Inf) stays finite and positive");
    str.setTuning(-inf, -5.0, true);
    check(std::isfinite(str.fundamentalHz()) && str.fundamentalHz() > 0.0,
          "setTuning(-Inf, -5.0, glide) clamps cleanly");
    str.setDamper(0, nan, inf, -inf);
    str.setDamper(1, -1.0, nan, 10.0);
    str.setFingerEnd(1.0, 0.001, inf);
    str.press(0.001, nan);
    str.rub(0.1, inf, 1.0);
    str.pluck(0.5, pickMetres, inf);
    using Slap = BassString::SlapPopParams;
    for (auto field : {&Slap::topPlaneScale, &Slap::fretImpactStiffness, &Slap::fretImpactDecaySeconds,
                       &Slap::fretClearanceScale, &Slap::slapThumpImpulse, &Slap::slapClackImpulse,
                       &Slap::slapClackMidShare, &Slap::reboundShare, &Slap::attackPitchSnapCents, &Slap::attackPitchSnapDecaySeconds})
    {
        Slap slap;
        slap.technique = BassString::PluckTechnique::slap;
        slap.*field = inf;
        str.pluck(0.5, pickMetres, 0.001, 0.0, false, 0.0, 800.0, 1.0, 0.0, 0.0, 0.0, slap);
    }
    str.pluck(0.5, pickMetres, 0.001, 0.0, false, 0.0, 800.0, 1.0, 0.0, 0.0, 0.0, {}, 0.1, nan);
    check(str.onFret() && !str.isDriven(), "invalid gestures cannot start a force or a lift");
    str.pluck(0.5, pickMetres, 0.001);
    const auto badOut = run(str, 48000.0, 0.05);
    bool allFinite = true;
    for (float v : badOut)
        allFinite = allFinite && std::isfinite(v);
    check(allFinite, "string stays finite under NaN/Inf/out-of-range tuning and damper setters");

    str.reset();
    str.setDamper(0, 0.0, 0.0, 0.0);
    str.setDamper(1, 0.0, 0.0, 0.0);
    str.setTuning(0.0, 1.0, false);
    str.pluck(0.5, pickMetres, 0.001);
    const auto goodOut = run(str, 48000.0, 0.05);
    double peak = 0.0;
    bool recFinite = true;
    for (float v : goodOut)
    {
        recFinite = recFinite && std::isfinite(v);
        peak = std::max(peak, static_cast<double>(std::abs(v)));
    }
    check(recFinite && peak > 1e-4, "string recovers cleanly after invalid setter inputs");
}

// Slackening the E string below the nut (MIDI 23-27, fret = -5 .. -1) lowers
// tension as 2^(fret / 6), so physical stiffness B grows as 2^(-fret / 6)
// while keeping fundamental tuning within 0.5 cents at 48 and 192 kHz.
void testSlackenedLowBInharmonicity()
{
    auto fitB = [](double rate, double fret) {
        auto str = makeString(rate, 0, fret, bridgeMetres);
        str->pluck(lightNewtons, pickMetres, 0.0002);
        const auto y = run(*str, rate, 0.8);
        const double fNom = equalTempered(openNotes[0] + static_cast<int>(fret));
        const double f1 = peakFrequency(y, rate, 0.15, 0.6, fNom, 2.0);
        const double fundCents = std::abs(cents(f1, fNom));
        // Fit B from partials 2..8: (f_n / (n f_1))^2 = 1 + B (n^2 - 1) / (1 + B) -> B_eff ~ ((f_n / (n f_1))^2 - 1) / (n^2 - 1)
        const double bExpect = BassString::construction(0).stiffness * std::pow(2.0, std::abs(fret) / 6.0);
        double num = 0.0, den = 0.0;
        for (int n : {2, 3, 4, 6, 7, 8})
        {
            const double guess = n * f1 * std::sqrt((1.0 + bExpect * n * n) / (1.0 + bExpect));
            const double fn = peakFrequency(y, rate, 0.15, 0.6, guess, 4.0);
            const double r = fn / (n * f1);
            const double x = static_cast<double>(n * n - 1);
            num += x * (r * r - 1.0);
            den += x * x;
        }
        return std::pair<double, double> {fundCents, num / den};
    };
    const auto [c0_48, b0_48] = fitB(48000.0, 0.0);
    const auto [cb_48, bb_48] = fitB(48000.0, -5.0);
    const auto [cb_192, bb_192] = fitB(192000.0, -5.0);
    std::printf("slackened B0 (fret -5): pitch err %.3f/%.3f c (48/192 kHz), B=%.2e vs E1 %.2e\n",
                cb_48, cb_192, bb_48, b0_48);
    check(c0_48 < 0.5 && cb_48 < 0.5 && cb_192 < 0.5,
          "slackened B0 keeps fundamental tuning at 48 and 192 kHz");
    check(bb_48 > b0_48 * 1.5 && bb_192 > b0_48 * 1.5,
          "slackened B0 exhibits higher physical stiffness B than open E1");
}

// Flatwound ribbon-wrap voicing: faster 300-2500 Hz and 2.5-6 kHz decay,
// higher stiffness B, quieter finger-rub squeaks, smooth mid-note toggling,
// and pre-prepare() configuration across 44.1-192 kHz.
void testFlatwound()
{
    const double rate = 48000.0;
    bool darker = true, stiffer = true, finite = true;
    for (int s = 0; s < BassString::stringCount; ++s)
    {
        auto rw = makeString(rate, s, 3.0, bridgeMetres, 0.0);
        auto fw = std::make_unique<BassString>();
        fw->setStringType(BassString::StringType::flatwound); // before prepare()
        fw->prepare(rate, s);
        fw->setTaps({bridgeMetres});
        fw->setTuning(3.0, 1.0);
        check(fw->stringType() == BassString::StringType::flatwound,
              "setStringType before prepare() is preserved");

        rw->pluck(lightNewtons, pickMetres, 0.0002);
        fw->pluck(lightNewtons, pickMetres, 0.0002);
        const auto yr = run(*rw, rate, 0.6);
        const auto yf = run(*fw, rate, 0.6);
        const double midDropR = bandDb(yr, rate, 300.0, 2500.0, 0.0, 0.06) - bandDb(yr, rate, 300.0, 2500.0, 0.15, 0.25);
        const double midDropF = bandDb(yf, rate, 300.0, 2500.0, 0.0, 0.06) - bandDb(yf, rate, 300.0, 2500.0, 0.15, 0.25);
        const double hiDropR = bandDb(yr, rate, 2500.0, 6000.0, 0.0, 0.06) - bandDb(yr, rate, 2500.0, 6000.0, 0.08, 0.14);
        const double hiDropF = bandDb(yf, rate, 2500.0, 6000.0, 0.0, 0.06) - bandDb(yf, rate, 2500.0, 6000.0, 0.08, 0.14);
        darker = darker && (midDropF > midDropR + 0.5) && (hiDropF > hiDropR + 1.0);

        // Stiffness check via partial 6 stretch
        const double f0 = equalTempered(openNotes[s] + 3);
        const double f1r = peakFrequency(yr, rate, 0.1, 0.45, f0, 2.0);
        const double f1f = peakFrequency(yf, rate, 0.1, 0.45, f0, 2.0);
        const double bEst = BassString::construction(s).stiffness * std::pow(2.0, 3.0 / 6.0);
        const double f6Guess = 6.0 * f0 * std::sqrt((1.0 + 1.25 * bEst * 36.0) / (1.0 + 1.25 * bEst));
        const double p6r = peakFrequency(yr, rate, 0.1, 0.45, f6Guess, 8.0) / (6.0 * f1r);
        const double p6f = peakFrequency(yf, rate, 0.1, 0.45, f6Guess, 8.0) / (6.0 * f1f);
        stiffer = stiffer && (p6f > p6r);
    }
    check(darker, "flatwound strings damp 300-2500 Hz and 2.5-6 kHz faster than roundwounds");
    check(stiffer, "flatwound interlocking ribbon wraps increase bending stiffness");

    // Smooth finger rub check: flatwound squeaks quieter than roundwound
    auto rubLevel = [&](BassString::StringType type) {
        auto str = makeString(rate, 1, 5.0, bridgeMetres);
        str->setStringType(type);
        str->setTuning(5.0, 1.0);
        str->rub(0.45, 0.35, 0.3);
        const auto y = run(*str, rate, 0.2);
        return bandDb(y, rate, 1000.0, 6000.0, 0.02, 0.15);
    };
    const double rubR = rubLevel(BassString::StringType::roundwound);
    const double rubF = rubLevel(BassString::StringType::flatwound);
    std::printf("flatwound rub 1-6 kHz: %.1f vs roundwound %.1f dB\n", rubF, rubR);
    check(rubF < rubR - 10.0, "flatwound ground outer surface cuts finger-rub wrap squeaks");

    // Mid-note toggling and multi-rate finiteness
    for (double r : {44100.0, 48000.0, 96000.0, 192000.0})
        for (int s = 0; s < BassString::stringCount; ++s)
        {
            auto str = makeString(r, s, 5.0, bridgeMetres);
            str->pluck(1.5, pickMetres, 0.0002);
            auto y = run(*str, r, 0.15);
            str->setStringType(BassString::StringType::flatwound);
            str->setTuning(5.0, 1.0);
            const auto z1 = run(*str, r, 0.15);
            str->setStringType(BassString::StringType::roundwound);
            str->setTuning(5.0, 1.0);
            const auto z2 = run(*str, r, 0.15);
            y.insert(y.end(), z1.begin(), z1.end());
            y.insert(y.end(), z2.begin(), z2.end());
            finite = finite && clean(y);
        }
    check(finite, "flatwound mid-note toggling stays finite and subnormal-free across 44.1-192 kHz");
}

void testHardeningAndAperture()
{
    check(!BassString::acceptsSeconds(-0.001, 48000.0),
          "acceptsSeconds rejects negative durations");
    BassString raw;
    check(raw.lossDecibelsPerTrip(100.0) == 0.0 && raw.wrapDecibelsPerTrip(100.0) == 0.0,
          "unprepared string loss/wrap decibel queries return 0.0");

    BassString str;
    str.prepare(48000.0, 0, 32);
    str.setTaps({bridgeMetres, 0.145});
    str.setTapAperture(0.010);
    str.setRestPitch(100.0);
    str.setIntonation(-5.0, 10.0);
    str.setTuning(0.0, 1.0);
    check(std::isfinite(str.fundamentalHz()) && str.fundamentalHz() > 0.0
              && str.lossDecibelsPerTrip(-10.0) == 0.0 && str.wrapDecibelsPerTrip(-10.0) == 0.0,
          "sanitized restPitch, intonation, and negative frequency loss queries stay valid");

    BassString s;
    s.prepare(48000.0, 0, 32);
    s.setTaps({0.062, 0.156});
    s.setTapAperture(0.0085);
    s.pluck(1e9, -2.0, 0.001, 1e6, false, 1e6, 1e12);
    s.rub(-1.0, 1e6, 1e9);
    s.press(2.0, 0.005, 100.0);
    s.muteTouch(1e9, 0.01);
    check(!s.acceptsPluck(1.0, 0.15, -0.001, 0.0, 0.0, 800.0, 1.0, 0.0, 0.0, 0.0, {}, 0.0, 0.0),
          "acceptsPluck rejects negative release duration");
    double pDisp = 0.0, tDisp = 0.0;
    s.pluck(2.0, pickMetres, 0.001);
    const auto y = run(s, 48000.0, 0.05);
    s.displacementAt(0.156, pDisp, tDisp);
    bool finite = std::isfinite(pDisp) && std::isfinite(tDisp) && std::isfinite(s.restingDeflection(1e9, 10.0));
    for (float v : y)
        finite = finite && std::isfinite(v);
    check(finite, "clamped huge finite pluck/rub/press and displacementAt stay finite");
}

} // namespace

int main()
{
    testHardeningAndAperture();
    testLongBridgeHistory();
    testPickAtCoil();
    testUpperLowEPartials();
    testSkinStopsAtNextStroke();
    testTuningAndStiffness(44100.0);
    testTuningAndStiffness(48000.0);
    testTuningAndStiffness(96000.0);
    testTuningAndStiffness(192000.0);
    for (double rate : {44100.0, 48000.0, 96000.0, 192000.0})
        testTuningAndStiffness(rate, 1.0);
    testLossDesign();
    testStringAge();
    testStringAgeAutomation();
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
    testNeckConductance();
    testNeckResponseAtEveryRate();
    testNeck();
    testPerSecondLoss();
    testNodes();
    testTouchHarmonic();
    testPalm();
    testTensionModulation();
    testBendAndGlide();
    testDispersionRetuning();
    testLargeBendRelocatesBothRails();
    testReversedBend();
    testFretJumpsStayBounded();
    testFractionalSlip();
    testWideContact();
    testImpactTravel();
    testPickContact();
    testRestingDeflection();
    testDeterminism();
    testZeroHertzBleedAndRepeatedPlucks();
    testNearSaddleMidpointDashpot();
    testBareStringPolarity();
    testFretCrownRateInvariance();
    testResetBitExactness();
    testPalmTuning();
    testPickApertureAndFleshCurve();
    testOpenJoinFade();
    testNonFiniteAndInvalidSetters();
    testSlackenedLowBInharmonicity();
    testFlatwound();
    if (failures == 0)
        std::printf("BassString: all checks passed\n");
    return failures == 0 ? 0 : 1;
}
