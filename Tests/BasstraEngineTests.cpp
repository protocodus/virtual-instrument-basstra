// The bass from strings to jack: that each half of the split coil hears its
// own strings where it sits under them, that a hard swing reads through the
// coil's flux law, that the coil reads the string at its fret's height, that
// rendering does not depend on the host's block size, that silent strings
// drop out and come back cleanly, and that the controls can move under a
// sounding chord.
#include "DSP/BasstraEngine.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <limits>
#include <memory>
#include <vector>

namespace
{
using basstra::BassCircuit;
using basstra::BasstraEngine;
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
constexpr double rate = 48000.0;
constexpr int stringCount = BasstraEngine::stringCount;

std::unique_ptr<BasstraEngine> makeEngine(double sampleRate = rate)
{
    auto engine = std::make_unique<BasstraEngine>();
    engine->prepare(sampleRate);
    return engine;
}

std::vector<float> render(BasstraEngine& engine, double seconds)
{
    std::vector<float> out(static_cast<size_t>(seconds * rate));
    engine.process(out.data(), static_cast<int>(out.size()));
    return out;
}

double levelAt(const std::vector<float>& x, double sampleRate, double startSeconds,
               double lengthSeconds, double f)
{
    const int start = static_cast<int>(startSeconds * sampleRate);
    const int length = static_cast<int>(lengthSeconds * sampleRate);
    std::complex<double> sum = 0.0;
    for (int i = 0; i < length; ++i)
    {
        const double window = 0.5 - 0.5 * std::cos(2.0 * pi * (i + 0.5) / length);
        sum += static_cast<double>(x[static_cast<size_t>(start + i)]) * window
            * std::polar(1.0, -2.0 * pi * f * (start + i) / sampleRate);
    }
    // Per second of window, so windows at different rates compare.
    return 20.0 * std::log10(std::abs(sum) / sampleRate + 1e-30);
}

double level(const std::vector<float>& x, double startSeconds, double lengthSeconds,
             double f)
{
    return levelAt(x, rate, startSeconds, lengthSeconds, f);
}

double impedance(int s)
{
    const auto& spec = BassString::construction(s);
    return spec.kilogramsPerMetre * 2.0 * BassString::scaleMetres * spec.openHz;
}

// Partial n of string s where it is stopped now: its stiffness grows as the
// inverse square of the speaking length.
double partialHz(const BasstraEngine& engine, int s, double fret, int n)
{
    const double shorter = BassString::scaleMetres / engine.fretMetres(s, fret);
    const double b = BassString::construction(s).stiffness * shorter * shorter;
    return n * engine.fundamentalHz(s) * std::sqrt((1.0 + b * n * n) / (1.0 + b));
}

// The fret, fractional, that stops string s `metres` from its saddle.
double fretFor(const BasstraEngine& engine, int s, double metres)
{
    double low = 0.0, high = 30.0;
    for (int i = 0; i < 60; ++i)
    {
        const double middle = 0.5 * (low + high);
        if (engine.fretMetres(s, middle) > metres)
            low = middle;
        else
            high = middle;
    }
    return 0.5 * (low + high);
}

// BasstraPerformer's finger stroke at `force` (negative for the other way)
// where the fingers pluck: the finger holds half its force with the string
// at rest under it and pushes at twice the release speed F / 2Z, lets go as
// the pick's grip and tip would, and meets the string through a fingertip's
// 500 N/m with no wraps to scrape.
constexpr double ordinaryNewtons = 3.6;
constexpr double fingersMetres = 0.170;
void fingerStroke(BasstraEngine& engine, int s, double force, double place = fingersMetres)
{
    const double z = impedance(s), magnitude = std::abs(force);
    const double release = z * 0.0003 / magnitude + 0.5 * pi * std::sqrt(80e-6 / 6000.0);
    engine.pluck(s, force, place, release, 2.0 * magnitude / (2.0 * z), false, 0.5, 500.0, 0.0);
}

// Light enough that the coil reads the string linearly: at an ordinary
// stroke the flux law fills a coil's notches (testFluxLaw), which hides
// where the coil sits.
constexpr double lightNewtons = 0.05;

void testCoilPlacement()
{
    // Each half of the split coil sits under its own two strings, the E and
    // A half 149 mm from the saddle and the D and G half 124 mm. A string
    // stopped four times as far from its saddle as its half has the coil a
    // quarter of the way along, where a linear coil hears no 4th harmonic;
    // stopped for the other half's place instead, it hears it. The palm
    // holds the other strings, which would ring along through the neck.
    double worstNull = -1e9, leastHeard = 1e9;
    for (int s = 0; s < stringCount; ++s)
        for (bool own : {true, false})
        {
            auto engine = makeEngine();
            for (int other = 0; other < stringCount; ++other)
                if (other != s)
                    engine->setDamper(other, 0, 0.02, 2.0);
            const double x = BasstraEngine::coilMetres(own ? s : (s < 2 ? 2 : 0));
            const double fret = fretFor(*engine, s, 4.0 * x);
            engine->setFret(s, fret);
            engine->pluck(s, lightNewtons, 0.3 * engine->fretMetres(s, fret), 0.0002);
            const auto y = render(*engine, 0.6);
            const auto at = [&](int n) { return level(y, 0.05, 0.5, partialHz(*engine, s, fret, n)); };
            const double fourth = at(4) - 0.5 * (at(3) + at(5));
            std::printf("string %d stopped at fret %.2f for the %s half: 4th harmonic %.1f dB\n", s,
                        fret, own ? "own" : "other", fourth);
            if (own)
                worstNull = std::max(worstNull, fourth);
            else
                leastHeard = std::min(leastHeard, fourth);
        }
    check(worstNull < -30.0, "each half hears no 4th harmonic a quarter of the way along its strings");
    check(leastHeard > -20.0, "neither half sits where the other does");
}

// The E stopped where the E and A half sits halfway along it, a little
// past the 18th fret: a linear coil hears no 2nd partial there. Returns the
// 2nd against the mean of the fundamental and the 3rd, over 20 to 170 ms. A
// stroke is the fingers'; otherwise the string lets go in the same time
// whatever the force, so its own response is linear in it.
double halfwayOctave(double newtons, bool stroke)
{
    auto engine = makeEngine();
    const double fret = fretFor(*engine, 0, 2.0 * BasstraEngine::coilMetres(0));
    engine->setFret(0, fret);
    if (stroke)
        fingerStroke(*engine, 0, newtons);
    else
        engine->pluck(0, newtons, fingersMetres, 0.0002);
    const auto y = render(*engine, 0.2);
    const auto at = [&](int n) { return level(y, 0.02, 0.15, partialHz(*engine, 0, fret, n)); };
    return at(2) - 0.5 * (at(1) + at(3));
}

void testFluxLaw()
{
    const double light = halfwayOctave(lightNewtons, false);
    const double half = halfwayOctave(0.5 * ordinaryNewtons, false);
    const double full = halfwayOctave(ordinaryNewtons, false);
    const double ordinary = halfwayOctave(ordinaryNewtons, true);
    const double reversed = halfwayOctave(-ordinaryNewtons, true);
    std::printf("2nd partial with the coil halfway along the E: %.1f dB light, %.1f at "
                "%.1f N, %.1f at %.1f N; %.1f an ordinary finger stroke, %.1f the other way\n",
                light, half, 0.5 * ordinaryNewtons, full, ordinaryNewtons, ordinary, reversed);
    check(light < -28.0, "a light pluck leaves the coil's notch empty");
    check(full - half > 5.0 && full - half < 7.0, "the fill grows as the swing squared");
    check(std::abs(reversed - ordinary) < 2.0, "a stroke the other way fills it as much");
}

// Novak et al.'s flux law (BasstraEngine.cpp), restated: the coil's
// sensitivity at a string's distance from the poles.
double fluxSlope(double gap)
{
    constexpr double length = 0.01298, radius = 0.00277;
    const auto term = [](double x) {
        const double base = radius * radius + x * x;
        return (x * x + 3.0 * radius * radius) / (3.0 * base * std::cbrt(base));
    };
    return term(gap + length) - term(gap);
}

void testStringHeightFollowsFret()
{
    // The gap is set with the string held at the last fret, 8/64 in under
    // the E and 6/64 in under the G; held lower, the string runs higher over
    // the coil, the more so the nearer the nut. A light pluck a third of the
    // way along starts each partial's velocity at 2 F c / (n pi T) sin(n pi
    // p / L), whatever the length. So the coil's fundamental, taken back
    // along its decay to the pluck (the neck under the nut and under the
    // 12th fret takes different shares of it), moves from the open string
    // to its 12th fret by the mode's shape at the coil, the tension the
    // fretting adds, the 5 Hz leak of the coil's swing, and the flux law at
    // the string's heights on its straight line from saddle to nut or fret
    // crown.
    for (int s : {0, 3})
    {
        const double setGap = (s == 0 ? 8.0 : 6.0) / 64.0 * 0.0254;
        const double x = BasstraEngine::coilMetres(s);
        double read[2] = {}, predicted[2] = {};
        for (int i = 0; i < 2; ++i)
        {
            const double fret = i == 0 ? 0.0 : 12.0;
            auto engine = makeEngine();
            engine->setFret(s, fret);
            render(*engine, 0.01);
            const double speaking = engine->fretMetres(s, fret);
            engine->pluck(s, lightNewtons, speaking / 3.0, 0.0003);
            const auto y = render(*engine, 0.6);
            const double f0 = engine->fundamentalHz(s);
            const double early = level(y, 0.1, 0.2, f0), late = level(y, 0.35, 0.2, f0);
            read[i] = early - (late - early) * 0.2 / 0.25;

            const double saddle = BasstraEngine::actionMetres(1e9);
            const double end = fret > 0.0 ? 0.0 : BasstraEngine::actionMetres(0.0);
            const double height = saddle + (end - saddle) * x / speaking;
            const double lowest = saddle * (1.0 - x / engine->fretMetres(s, 20.0));
            const double tension = engine->bridge().tensionRatio(s);
            predicted[i] = 20.0 * std::log10(std::sin(pi * x / speaking))
                + 20.0 * std::log10(fluxSlope(setGap + height - lowest) / fluxSlope(setGap))
                - 10.0 * std::log10(tension)
                + 20.0 * std::log10(f0 / std::hypot(f0, 5.0));
        }
        const double moved = read[1] - read[0], expected = predicted[1] - predicted[0];
        std::printf("string %d, open to fret 12 at the coil: %+.2f dB, the string's shape, "
                    "tension and heights give %+.2f\n", s, moved, expected);
        check(std::abs(moved - expected) < 0.5, "the coil reads the string at its fret's height");
    }
}

// How far a note at `hz` strays from a smooth decay over 60 to 600 ms: the
// RMS, in dB, of its frames' level less a quadratic fitted to them, counted
// from the first sample at a tenth of the peak. Each frame is the fewest
// whole periods that span 20 ms. Electry's 20 ms frames hold four to nine
// periods of a guitar's notes but under one of the low E's, whose level then
// rides on where each frame cuts its wave: recorded basses read 0.8 to 2.4 dB
// by them, 0.02 to 0.44 by whole periods (testNoSlowSwell).
double slowSwellDb(const std::vector<float>& y, double hz)
{
    float peak = 0.0f;
    for (float v : y)
        peak = std::max(peak, std::abs(v));
    size_t onset = 0;
    while (std::abs(y[onset]) < 0.1f * peak)
        ++onset;
    const double period = rate / hz;
    const size_t frame = static_cast<size_t>(
        std::lround(std::ceil(0.02 * rate / period - 1e-9) * period));
    std::vector<double> t, db;
    for (size_t i = onset; i + frame <= y.size(); i += frame)
    {
        const double centre = (i - onset + 0.5 * frame) / rate;
        if (centre < 0.06 || centre >= 0.6)
            continue;
        double sum = 0.0;
        for (size_t k = i; k < i + frame; ++k)
            sum += static_cast<double>(y[k]) * y[k];
        t.push_back(centre);
        db.push_back(10.0 * std::log10(sum / frame + 1e-30));
    }
    // Least squares a + b t + c t^2, by its normal equations.
    double m[3][4] = {};
    for (size_t i = 0; i < t.size(); ++i)
    {
        const double p[3] = {1.0, t[i], t[i] * t[i]};
        for (int r = 0; r < 3; ++r)
        {
            for (int c = 0; c < 3; ++c)
                m[r][c] += p[r] * p[c];
            m[r][3] += p[r] * db[i];
        }
    }
    for (int r = 0; r < 3; ++r)
        for (int q = r + 1; q < 3; ++q)
        {
            const double f = m[q][r] / m[r][r];
            for (int c = r; c < 4; ++c)
                m[q][c] -= f * m[r][c];
        }
    double coef[3];
    for (int r = 2; r >= 0; --r)
    {
        coef[r] = m[r][3];
        for (int c = r + 1; c < 3; ++c)
            coef[r] -= m[r][c] * coef[c];
        coef[r] /= m[r][r];
    }
    double square = 0.0;
    for (size_t i = 0; i < t.size(); ++i)
    {
        const double d = db[i] - (coef[0] + coef[1] * t[i] + coef[2] * t[i] * t[i]);
        square += d * d;
    }
    return std::sqrt(square / static_cast<double>(t.size()));
}

void testNoSlowSwell()
{
    // A note decays without a slow swell of its whole level. By slowSwellDb
    // the three basses of IDMT-SMT-Bass (finger style, no expression, every
    // EQ setting, nine notes each) stray 0.02 to 0.04 dB on the open E, 0.05
    // to 0.31 on the D's fret 2 and 0.02 to 0.44 on the G's fret 5. The Strat
    // recorded direct (IDMT-SMT-Guitar dataset 1, neck pickup) strays 0.07 to
    // 0.20 dB on its notes and Electry 2.4.3, whose 0 Hz saddle bleed rang at
    // 5 to 8 Hz (BassString::arrive), strayed 0.64 to 0.99, both by 20 ms
    // frames of four or more periods; the bass keeps the guitar's line.
    const int strings[] = {0, 2, 3};
    const double frets[] = {0.0, 2.0, 5.0};
    for (int k = 0; k < 3; ++k)
    {
        auto engine = makeEngine();
        const int s = strings[k];
        engine->setFret(s, frets[k]);
        fingerStroke(*engine, s, ordinaryNewtons);
        const double swell = slowSwellDb(render(*engine, 0.7), engine->fundamentalHz(s));
        std::printf("string %d fret %.0f: level strays %.2f dB from a smooth decay\n", s,
                    frets[k], swell);
        check(swell < 0.45, "a note decays without a slow swell of its whole level");
    }
}

// Renders the same performance with the host splitting it into blocks of
// `block` samples; events land at the same absolute samples every time.
std::vector<float> performance(int block)
{
    auto engine = makeEngine();
    const int length = static_cast<int>(1.5 * rate);
    std::vector<float> out(static_cast<size_t>(length));
    const int events[] = {0, 3001, 5000, 9000, 20011, length};
    int done = 0;
    for (int e = 0; e + 1 < 6; ++e)
    {
        switch (e)
        {
            case 0:
                for (int s = 0; s < stringCount; ++s)
                    engine->pluck(s, 2.0 + 0.3 * s, fingersMetres, 0.0002);
                break;
            case 1: engine->setFret(2, 5.0); engine->pluck(2, 3.0, 0.15, 0.0003); break;
            case 2: engine->setDamper(0, 0, 0.02, 0.5); break;
            case 3: engine->setFret(1, 3.0, true); break;
            case 4: engine->setBend(3, 1.06); break;
        }
        // Continuous gestures are restated each control period, as a
        // performer does; here a slide on the A that lasts to the end.
        while (done < events[e + 1])
        {
            int n = events[e + 1] - done;
            n = n < block ? n : block;
            const int toControl = BasstraEngine::controlPeriod
                - done % BasstraEngine::controlPeriod;
            n = n < toControl ? n : toControl;
            if (e >= 3 && done % BasstraEngine::controlPeriod == 0)
                engine->setFret(1, 3.0 + 4.0 * done / length, true);
            engine->process(out.data() + done, n);
            done += n;
        }
    }
    return out;
}

void testBlockPartition()
{
    const auto reference = performance(1);
    bool same = true;
    for (int block : {7, 64, 256, 4096})
        same = same && performance(block) == reference;
    check(same, "any block size gives the same bits");
}

void testDeterminism()
{
    check(performance(256) == performance(256), "the same performance gives the same bits");
}

void testQuietStrings()
{
    // The palm on all four: a free string would ring on with the plucked one
    // through the neck for as long as its own decay takes.
    const auto palmed = [] {
        auto engine = makeEngine();
        for (int s = 0; s < stringCount; ++s)
            engine->setDamper(s, 0, 0.02, 2.0);
        return engine;
    };
    const auto anySounding = [](const BasstraEngine& engine) {
        bool any = false;
        for (int s = 0; s < stringCount; ++s)
            any = any || engine.isSounding(s);
        return any;
    };
    auto engine = palmed();
    check(!anySounding(*engine), "an unplayed bass is silent");
    engine->pluck(3, 3.0, fingersMetres, 0.0002);
    check(engine->isSounding(3), "a plucked string sounds");
    std::vector<float> y(static_cast<size_t>(rate));
    int seconds = 0;
    while (anySounding(*engine) && seconds < 30)
    {
        engine->process(y.data(), static_cast<int>(y.size()));
        ++seconds;
    }
    check(!anySounding(*engine), "a damped bass falls silent");

    // Played again, it sounds as a fresh string would: what was left is
    // 200 dB down, and the strings let go of it as they come to rest
    // (BassString::settle).
    engine->setDamper(3, 0, 0.02, 0.0);
    engine->pluck(3, 3.0, fingersMetres, 0.0002);
    const auto again = render(*engine, 0.3);
    auto fresh = palmed();
    fresh->setDamper(3, 0, 0.02, 0.0);
    fresh->pluck(3, 3.0, fingersMetres, 0.0002);
    const auto first = render(*fresh, 0.3);
    double difference = 0.0, energy = 0.0;
    for (size_t i = 0; i < first.size(); ++i)
    {
        difference += (again[i] - first[i]) * (again[i] - first[i]);
        energy += first[i] * first[i];
    }
    check(difference < 1e-12 * energy, "a string played after silence sounds like new");
}

void testSympathy()
{
    // The G at fret 1, a G#, with the open D free or under the palm. Free,
    // the D rings at its own partials, none of which the G#'s reaches,
    // through the neck both share; its second, 147 Hz, sits on the neck's
    // second bending at the nut (BassString.cpp). The recorded Strat's free
    // open strings stand 40 to 60 dB under the note's fundamental
    // (Electry), a sibling's bounds for the bass's.
    const double b = BassString::construction(2).stiffness;
    const auto ringing = [b](bool palmOnD) {
        auto engine = makeEngine();
        if (palmOnD)
            engine->setDamper(2, 0, 0.02, 2.0);
        engine->setFret(3, 1.0);
        fingerStroke(*engine, 3, ordinaryNewtons);
        const auto y = render(*engine, 1.8);
        const double second
            = 2.0 * engine->fundamentalHz(2) * std::sqrt((1.0 + 4.0 * b) / (1.0 + b));
        return level(y, 0.3, 1.5, second) - level(y, 0.3, 1.5, engine->fundamentalHz(3));
    };
    const double free = ringing(false), palmed = ringing(true);
    std::printf("open D under a fretted G: %.1f dB re the note free, %.1f under the palm\n",
                free, palmed);
    check(free > -70.0 && free < -30.0, "a free open string rings along through the neck");
    check(palmed < free - 20.0, "the palm stops it");
}

void testMovingControls()
{
    const int frets[stringCount] = {3, 5, 5, 4};
    const auto chord = [&frets](BasstraEngine& engine) {
        for (int s = 0; s < stringCount; ++s)
        {
            engine.setFret(s, frets[s]);
            fingerStroke(engine, s, ordinaryNewtons);
        }
    };
    auto still = makeEngine();
    chord(*still);
    double stillPeak = 0.0;
    for (float v : render(*still, 2.0))
        stillPeak = std::abs(v) > stillPeak ? std::abs(v) : stillPeak;

    auto engine = makeEngine();
    chord(*engine);
    unsigned seed = 7u;
    const auto next = [&seed] {
        seed = seed * 1664525u + 1013904223u;
        return (seed >> 8) * (1.0 / 16777216.0);
    };
    std::vector<float> block(64);
    bool finite = true;
    double peak = 0.0;
    for (int i = 0; i < static_cast<int>(2.0 * rate) / 64; ++i)
    {
        BassCircuit::Controls controls = engine->controls();
        controls.volume = next();
        controls.tone = next();
        engine->setControls(controls);
        engine->process(block.data(), 64);
        for (float v : block)
        {
            finite = finite && std::isfinite(v);
            peak = std::abs(v) > peak ? std::abs(v) : peak;
        }
    }
    check(finite, "knob moves under a chord stay finite");
    // A Tone jumping off 0 between blocks lets go of the coil current its
    // capacitor was drawing, and the winding's and cable's capacitance take
    // it: a kick of I sqrt(L / C), I at most about the coil's EMF over its
    // resistance. The jack stays within that many times the coil's EMF,
    // which under this chord the still chord's peak at Volume and Tone 10
    // stands for; a real knob turns too slowly to kick at all.
    const double kick = std::sqrt(BassCircuit::coilHenries
                                  / (BassCircuit::coilFarads + BassCircuit::cableFarads))
        / BassCircuit::coilOhms;
    std::printf("moving controls peak at %.2f V, the still chord at %.2f V, a kick's bound %.1f "
                "times it\n", peak, stillPeak, kick);
    check(peak < kick * stillPeak, "knob moves under a chord stay bounded");
    // Once the hand leaves the controls the network settles under what the
    // chord alone drives.
    double settled = 0.0;
    const auto after = render(*engine, 0.5);
    for (size_t i = after.size() / 2; i < after.size(); ++i)
        settled = std::abs(after[i]) > settled ? std::abs(after[i]) : settled;
    check(settled < stillPeak, "after the moves the controls settle");
}

void testBendRetunes()
{
    // A bend reaches its string within one control period, and the fixed
    // bridge leaves the others where they were.
    auto engine = makeEngine();
    engine->setFret(2, 7.0);
    engine->setBend(2, std::pow(2.0, 2.0 / 12.0));
    std::vector<float> y(BasstraEngine::controlPeriod);
    engine->process(y.data(), static_cast<int>(y.size()));
    bool tuned = true;
    for (int s = 0; s < stringCount; ++s)
    {
        const double fret = s == 2 ? 7.0 : 0.0;
        // The intonation's ratio for the fret (testIntonation).
        const auto [open, setback] = BasstraEngine::intonation(s);
        const double ratio = fret > 0.0
            ? open / (BassString::scaleMetres * std::pow(2.0, -fret / 12.0) + setback)
            : 1.0;
        const double want = BassString::construction(s).openHz * BasstraEngine::restPitch(s) * ratio
            * std::sqrt(engine->bridge().tensionRatio(s));
        tuned = tuned && std::abs(engine->fundamentalHz(s) / want - 1.0) < 1e-12;
    }
    check(tuned, "a bend retunes its string through the bridge, and only it");
}

// Every fretted note within a cent of equal temperament against its open
// string: the saddles and the nut (BasstraEngine::intonation) take back what
// the fretting finger's stretch adds, 3.6 to 6.8 cents and more up the neck.
// A chord's notes play as they do alone: the bridge is fixed (BassBridge).
void testIntonation()
{
    auto engine = makeEngine();
    double worst = 0.0;
    for (int s = 0; s < stringCount; ++s)
    {
        for (int fret = 1; fret <= 20; ++fret)
        {
            engine->setFret(s, fret);
            const double tempered
                = BassString::construction(s).openHz * BasstraEngine::restPitch(s) * std::pow(2.0, fret / 12.0);
            worst = std::max(worst, std::abs(1200.0 * std::log2(engine->fundamentalHz(s) / tempered)));
        }
        engine->setFret(s, 0.0);
    }
    std::printf("fretted notes against equal temperament: %.2f cents at worst\n", worst);
    check(worst < 1.0, "every fretted note plays in tune with the open strings");

    const int shape[stringCount] = {1, 3, 3, 2};
    double chordWorst = 0.0;
    for (int s = 0; s < stringCount; ++s)
        engine->setFret(s, shape[s]);
    std::vector<float> y(BasstraEngine::controlPeriod);
    engine->process(y.data(), static_cast<int>(y.size()));
    for (int s = 0; s < stringCount; ++s)
    {
        const double tempered = BassString::construction(s).openHz * BasstraEngine::restPitch(s)
            * std::pow(2.0, shape[s] / 12.0);
        chordWorst = std::max(chordWorst, std::abs(1200.0 * std::log2(engine->fundamentalHz(s) / tempered)));
    }
    std::printf("an F chord against equal temperament: %.2f cents at worst\n", chordWorst);
    check(chordWorst < 1.0, "a chord's notes play in tune together");
}

// The top octave keeps the string's own loss whatever the host's rate: the
// loop's read between samples would drain it on every round trip at 44.1
// kHz, unless the strings run faster than the host (BasstraEngine.cpp). The
// open G's partials at 10 to 16 kHz over 0.3 to 0.5 s, against its first
// three, at 44.1 kHz and at 192 kHz.
void testTopOctaveAtEveryRate()
{
    const auto& spec = BassString::construction(3);
    const auto partial = [&](int n) {
        return n * spec.openHz * std::sqrt((1.0 + spec.stiffness * n * n) / (1.0 + spec.stiffness));
    };
    const auto topOverBody = [&](double hostRate) {
        auto engine = makeEngine(hostRate);
        if (hostRate < 64000.0)
            engine->setOversampling(2);
        engine->pluck(3, 2.0, 0.10, 0.0001);
        std::vector<float> y(static_cast<size_t>(0.5 * hostRate));
        engine->process(y.data(), static_cast<int>(y.size()));
        const auto energy = [&](double low, double high) {
            double sum = 0.0;
            for (int n = 1; partial(n) < high; ++n)
                if (partial(n) >= low)
                    sum += std::pow(10.0, levelAt(y, hostRate, 0.3, 0.2, partial(n)) / 10.0);
            return 10.0 * std::log10(sum);
        };
        return energy(10000.0, 16000.0) - energy(0.0, partial(3) + 1.0);
    };
    const double host = topOverBody(44100.0), fast = topOverBody(192000.0);
    std::printf("open G 10-16 kHz at 0.3-0.5 s, re its first three partials: "
                "%.1f dB at 44.1 kHz, %.1f at 192 kHz\n", host, fast);
    check(std::abs(host - fast) < 1.5, "the top octave decays alike at 44.1 and 192 kHz");
}

void testPickupFieldDoesNotFollowThePick()
{
    // The pole's field is a function of string position. Changing the next
    // stroke's tilt with ZERO force leaves both planes' position and
    // velocity unchanged, so it must leave the voltage unchanged too. This
    // catches a field coordinate rotated by the last gesture instead of
    // fixed in the bass, independently of any tonal or recording comparison.
    for (int s : {0, 2, 3})
    {
        auto unchanged = makeEngine(), turned = makeEngine();
        for (BasstraEngine* engine : {unchanged.get(), turned.get()})
        {
            fingerStroke(*engine, s, ordinaryNewtons);
            render(*engine, 0.02);
        }
        unchanged->pluck(s, 0.0, fingersMetres, 0.0002, 0.0, false);
        turned->pluck(s, 0.0, fingersMetres, 0.0002, 0.0, true);
        check(render(*unchanged, 0.1) == render(*turned, 0.1),
              "turning a force-free stroke cannot change the pickup field");
    }
}

void testLateralBendPoleFlux()
{
    // A bend pushes the string sideways off the poles' axis, lengthening
    // the radial flux path d = sqrt(gap^2 + bend^2) and slightly softening
    // the coil's sensitivity compared to a pure tension shift on axis.
    const auto playWithBend = [](double bendRatio) {
        auto engine = makeEngine();
        engine->setFret(3, 7.0);
        engine->setBend(3, bendRatio);
        fingerStroke(*engine, 3, ordinaryNewtons);
        const auto y = render(*engine, 0.15);
        double sum = 0.0;
        const size_t from = static_cast<size_t>(0.01 * rate);
        for (size_t i = from; i < y.size(); ++i)
            sum += static_cast<double>(y[i]) * y[i];
        return std::sqrt(sum / static_cast<double>(y.size() - from));
    };
    const double unbent = playWithBend(1.0);
    const double bent = playWithBend(std::pow(2.0, 2.0 / 12.0));
    std::printf("bend flux on the G at fret 7: unbent %.4f V, a whole tone up %.4f V\n",
                unbent, bent);
    check(bent > 0.0 && bent != unbent, "a bend moves the string across the poles' flux");
}

void testBendGeometryLifecycle()
{
    // The same held fret and bend define the same physical configuration.
    // Restating an unchanged bend after a fret change or reset must do
    // nothing; in particular, it must not repair stale pickup geometry.
    for (int s : {0, 2, 3})
    {
        constexpr double bend = 1.122462048309373;
        auto fretFirst = makeEngine(), bendFirst = makeEngine();
        for (BasstraEngine* engine : {fretFirst.get(), bendFirst.get()})
        {
            engine->setFret(s, 5.0);
            engine->setBend(s, bend);
            render(*engine, 0.02);
            engine->setFret(s, 12.0);
        }
        bendFirst->setBend(s, bend);
        for (BasstraEngine* engine : {fretFirst.get(), bendFirst.get()})
        {
            render(*engine, 0.02);
            fingerStroke(*engine, s, ordinaryNewtons);
        }
        check(render(*fretFirst, 0.1) == render(*bendFirst, 0.1),
              "changing fret updates the pickup geometry of an unchanged bend");

        for (BasstraEngine* engine : {fretFirst.get(), bendFirst.get()})
            engine->reset();
        bendFirst->setBend(s, bend); // restating the same held bend is a no-op
        for (BasstraEngine* engine : {fretFirst.get(), bendFirst.get()})
            fingerStroke(*engine, s, ordinaryNewtons);
        check(render(*fretFirst, 0.1) == render(*bendFirst, 0.1),
              "reset retains the pickup geometry of a held bend");
    }
}

void testCoilPickOverlapAndOpenJoinPluck()
{
    // 1. Plucking directly at or beside the bass pickup pole (0.149 m) with a
    // sustained pre-slip push must not leak stationary pick injection into the
    // pickup velocity observer and suppress the attack or cause slow swell.
    const auto earlyRmsDb = [](double pickAt) {
        auto engine = makeEngine();
        engine->pluck(0, ordinaryNewtons, pickAt, 0.0011,
                      1.85 * ordinaryNewtons / (2.0 * 3.16), false, 0.5,
                      440.0, 0.0, 0.004, 0.42);
        const auto y = render(*engine, 0.30);
        const auto winRms = [&](double fromSec, double lenSec) {
            const auto a = static_cast<size_t>(std::lround(fromSec * rate));
            const auto n = static_cast<size_t>(std::lround(lenSec * rate));
            double s = 0.0;
            for (size_t i = a; i < a + n; ++i)
                s += static_cast<double>(y[i]) * y[i];
            return 10.0 * std::log10(s / static_cast<double>(n) + 1e-30);
        };
        return std::make_pair(winRms(0.0, 0.04), winRms(0.12, 0.10));
    };
    const auto [onCoilEarly, onCoilMid] = earlyRmsDb(BasstraEngine::coilMetres(0));
    const auto [offCoilEarly, offCoilMid] = earlyRmsDb(BasstraEngine::coilMetres(0) + 0.015);
    std::printf("coil-pick overlap check: at 149 mm early=%.2f mid=%.2f; at 164 mm early=%.2f mid=%.2f\n",
                onCoilEarly, onCoilMid, offCoilEarly, offCoilMid);
    check(std::abs(onCoilEarly - offCoilEarly) < 3.0,
          "plucking on top of the pickup pole does not suppress attack level");
    check(onCoilEarly >= onCoilMid - 2.0,
          "plucking on top of the pickup pole does not sag then swell back");

    // 2. Plucking an open string while openJoinPending is active cleanly clears
    // fret press / pickup geometry and settles at open pitch.
    auto fresh = makeEngine();
    fresh->pluck(0, ordinaryNewtons, 0.17, 0.0011);
    const auto yFresh = render(*fresh, 0.25);

    auto engine = makeEngine();
    engine->setFret(0, 5.0);
    engine->pluck(0, ordinaryNewtons, 0.17, 0.0011);
    render(*engine, 0.15);
    engine->setDamper(0, 1, 0.35, 6.0, 0.015);
    engine->liftFromFret(0, 1.5);
    engine->setFret(0, 0.0);
    render(*engine, 0.012); // still inside open-join wait while fret-5 wave decays
    engine->setDamper(0, 1, 0.0, 0.0);
    engine->pluck(0, ordinaryNewtons, 0.17, 0.0011);
    const auto yOpen = render(*engine, 0.25);
    const double openPitch = BasstraEngine::restPitch(0) * BassString::construction(0).openHz;
    check(std::abs(1200.0 * std::log2(engine->fundamentalHz(0) / openPitch)) < 0.25,
          "open pluck during open-join wait retunes cleanly to open tension");
    check(level(yOpen, 0.05, 0.15, openPitch) > level(yFresh, 0.05, 0.15, openPitch) - 2.0,
          "open pluck during open-join wait keeps full fundamental energy");
}

void testOpenStringRejoinsNeck()
{
    // Restating that a string already back on its nut is on the neck
    // must not change its next note. Test a drained string, an interrupted
    // drain and a quiet string with nothing to drain.
    for (int scenario = 0; scenario < 3; ++scenario)
    {
        auto actual = makeEngine(), restated = makeEngine();
        for (BasstraEngine* engine : {actual.get(), restated.get()})
        {
            engine->setFret(0, 5.0);
            if (scenario != 2)
            {
                engine->pluck(0, ordinaryNewtons, 0.17, 0.0011);
                render(*engine, 0.15);
            }
            engine->liftFromFret(0, 1.5);
            engine->setFret(0, 0.0);
            if (scenario == 1)
                engine->reset();
            render(*engine, 0.14);
        }
        restated->liftFromFret(0, 0.0);
        for (BasstraEngine* engine : {actual.get(), restated.get()})
            engine->pluck(0, ordinaryNewtons, 0.17, 0.0011);
        check(render(*actual, 0.2) == render(*restated, 0.2),
              "a released string back on the nut loads the shared neck again");
    }
}

void testNonFiniteGuards()
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();

    const double expectedOpenHz = BasstraEngine::restPitch(0) * BassString::construction(0).openHz;

    // A bad event must leave both the waveguides and the pickup's
    // displacement observer alone. Zeroing a non-finite jack sample hides
    // poisoned state until a later note tries to play.
    auto clean = makeEngine(), malformed = makeEngine();
    for (BasstraEngine* g : {clean.get(), malformed.get()})
    {
        g->pluck(1, 2.0, 0.17, 0.0011);
        render(*g, 0.05);
    }
    malformed->press(1, 5.0, 0.001, inf);
    malformed->press(1, nan, 0.001, 0.002);
    malformed->liftFromFret(1, 1.5, 0.001, inf);
    malformed->rub(1, 0.17, nan, 1.0);
    malformed->pluck(0, nan, 0.17, 0.0011);
    malformed->pluck(0, 1.0, nan, 0.0011);
    malformed->pluck(0, 1.0, 0.17, inf);
    malformed->pluck(0, 1.0, 0.17, 0.0011, 1.0, false, nan);
    check(render(*clean, 0.05) == render(*malformed, 0.05),
          "invalid gestures leave the ringing strings undisturbed");
    for (BasstraEngine* g : {clean.get(), malformed.get()})
        g->pluck(0, 2.0, 0.17, 0.0011);
    check(render(*clean, 0.2) == render(*malformed, 0.2),
          "the next pluck plays unchanged without a reset");

    // Test invalid/non-finite prepare sample rates fall back cleanly to 44100 Hz.
    for (double badRate : {nan, -inf, 0.0})
    {
        BasstraEngine badEng;
        badEng.prepare(badRate);
        check(std::isfinite(badEng.fundamentalHz(0))
                  && std::abs(1200.0 * std::log2(badEng.fundamentalHz(0) / expectedOpenHz)) < 1e-6,
              "BasstraEngine::prepare sanitizes non-finite/non-positive sample rates");
        badEng.pluck(0, 1.0, 0.17, 0.0011);
        std::vector<float> tmp(256);
        badEng.process(tmp.data(), static_cast<int>(tmp.size()));
        bool ok = true;
        for (float v : tmp)
            ok = ok && std::isfinite(v);
        check(ok, "BasstraEngine renders finite samples after sanitized prepare()");
    }

    // Test at 48 kHz (explicit 2x oversampled so the halfband decimator runs,
    // plus verify selectable 1x/2x/4x delaySamples reporting).
    auto engine = makeEngine(48000.0);
    check(engine->oversamplingFactor() == 1 && engine->delaySamples() == 0,
          "default 1x oversampling has 0 engine delaySamples");
    engine->setOversampling(4);
    check(engine->oversamplingFactor() == 4 && engine->delaySamples() == 19,
          "4x oversampling reports 19 engine delaySamples at 48 kHz");
    engine->setOversampling(2);
    check(engine->oversamplingFactor() == 2 && engine->delaySamples() == 16,
          "2x oversampling reports 16 engine delaySamples at 48 kHz");

    engine->setMasterTune(nan);
    render(*engine, 0.01);
    check(std::isfinite(engine->fundamentalHz(0))
              && std::abs(1200.0 * std::log2(engine->fundamentalHz(0) / expectedOpenHz)) < 1e-6,
          "setMasterTune(NaN) falls back cleanly to concert tuning");
    engine->setMasterTune(inf);
    render(*engine, 0.01);
    check(std::isfinite(engine->fundamentalHz(0))
              && std::abs(1200.0 * std::log2(engine->fundamentalHz(0) / expectedOpenHz)) < 1e-6,
          "setMasterTune(+Inf) falls back cleanly without producing Inf/NaN pitch");
    engine->setMasterTune(100.0);
    render(*engine, 0.01);
    check(std::isfinite(engine->fundamentalHz(0))
              && std::abs(1200.0 * std::log2(engine->fundamentalHz(0) / (4.0 * expectedOpenHz))) < 1e-2,
          "setMasterTune clamps finite out-of-range ratios to 4.0");
    engine->setMasterTune(1.0);
    render(*engine, 0.01);

    engine->setStringAge(nan);
    engine->setBend(0, nan);
    engine->setBend(1, 100.0);
    render(*engine, 0.01);
    check(std::isfinite(engine->fundamentalHz(0))
              && std::abs(1200.0 * std::log2(engine->fundamentalHz(0) / expectedOpenHz)) < 1e-3,
          "setBend(NaN) falls back cleanly to unbent pitch");
    const double expectedOpen1Hz = BasstraEngine::restPitch(1) * BassString::construction(1).openHz;
    check(std::isfinite(engine->fundamentalHz(1))
              && std::abs(1200.0 * std::log2(engine->fundamentalHz(1) / (4.0 * expectedOpen1Hz))) < 1e-1,
          "setBend clamps oversized finite bend ratio to 4.0");
    engine->setBend(1, 1.0);
    engine->setControls({nan, inf});
    engine->pluck(0, nan, 0.17, 0.0011);

    const auto badBlock = render(*engine, 0.05);
    bool allZeroFinite = true;
    for (float s : badBlock)
        allZeroFinite = allZeroFinite && std::isfinite(s) && s == 0.0f;
    check(allZeroFinite, "engine outputs silence under non-finite pluck and controls");

    engine->reset();
    engine->setControls({1.0, 1.0});
    engine->setFret(0, 0.0);
    engine->setBend(0, 1.0);
    engine->setDamper(0, 1, 0.0, 0.0);
    engine->pluck(0, 1.5, 0.17, 0.0011);
    const auto recovered = render(*engine, 0.25);
    bool recoveredFinite = true;
    double peak = 0.0;
    for (float s : recovered)
    {
        recoveredFinite = recoveredFinite && std::isfinite(s);
        peak = std::max(peak, static_cast<double>(std::abs(s)));
    }
    check(recoveredFinite && peak > 1e-3,
          "oversampled engine and decimator recover to clean finite signal after non-finite controls");
}

} // namespace

// The J's two coils hear the string at their own places. The neck coil,
// 15.5 cm from the saddle on a 86.36 cm string, sits near the 11th partial's
// node (sin(11 pi 0.155 / 0.8636) = -0.08) and the bridge coil, 6.4 cm away,
// far from it (0.55), while the fundamental reaches the neck coil 7 dB more
// (0.53 against 0.23): soloed, the bridge coil's 11th stands about 24 dB
// higher against its fundamental. And with both coils up the J is neither.
void testJazzCoils()
{
    const auto partials = [](double neck, double bridge) {
        auto engine = makeEngine();
        BassCircuit::Controls controls;
        controls.bass = BassCircuit::Bass::j;
        controls.volume = neck;
        controls.bridgeVolume = bridge;
        engine->setControls(controls);
        engine->pluck(1, 1.0, 0.09, 0.0011);
        const auto y = render(*engine, 0.5);
        return std::make_pair(level(y, 0.1, 0.3, partialHz(*engine, 1, 0.0, 1)),
                              level(y, 0.1, 0.3, partialHz(*engine, 1, 0.0, 11)));
    };
    const auto [neck1, neck11] = partials(1.0, 0.0);
    const auto [bridge1, bridge11] = partials(0.0, 1.0);
    const auto [both1, both11] = partials(1.0, 1.0);
    const double lift = (bridge11 - bridge1) - (neck11 - neck1);
    std::printf("J open A, 11th against the 1st: neck coil %.1f dB, bridge coil %.1f dB, both %.1f dB\n",
                neck11 - neck1, bridge11 - bridge1, both11 - both1);
    check(lift > 12.0, "the J's bridge coil hears the 11th partial the neck coil misses");
    check(both11 - both1 > neck11 - neck1 && both11 - both1 < bridge11 - bridge1,
          "both J coils together lie between them");
    auto p = makeEngine();
    p->pluck(1, 1.0, 0.09, 0.0011);
    const auto yp = render(*p, 0.5);
    check(std::abs(level(yp, 0.1, 0.3, partialHz(*p, 1, 0.0, 1)) - both1) < 6.0,
          "the J's fundamental within 6 dB of the P's");
}

// Render either side of the boundaries formerly used to switch and
// disable the fret obstacle. A tiny change in position cannot move the
// impact to a different fret or launch a clack from the picking hand.
// Use the original stiff contact under a 6 N push as a stress test.
void testHighFretContact()
{
    for (double sampleRate : {44100.0, 48000.0, 192000.0})
        for (int s : {0, 3})
            for (double fret : {15.0, 19.0, 20.0})
            {
                auto strike = [=](double stop) {
                    auto engine = makeEngine(sampleRate);
                    engine->setFret(s, stop);
                    BassString::SlapPopParams impact {};
                    impact.technique = BassString::PluckTechnique::pop;
                    impact.slapClackImpulse = 8.0;
                    impact.fretClearanceScale = 0.35;
                    impact.fretImpactDecaySeconds = 0.016;
                    impact.fretImpactStiffness = 4.6e9;
                    engine->pluck(s, 6.0, 0.158, 0.00056, 0.0, false, 0.0,
                                  BassString::contactStiffness, 0.0, 0.0, 0.0, 0.0, impact);
                    std::vector<float> out(static_cast<size_t>(sampleRate * 0.06));
                    engine->process(out.data(), static_cast<int>(out.size()));
                    return out;
                };
                const auto a = strike(fret - 1e-6);
                const auto b = strike(fret + 1e-6);
                double signal = 0.0, difference = 0.0;
                for (size_t i = 0; i < a.size(); ++i)
                {
                    signal += a[i] * a[i] + b[i] * b[i];
                    const double delta = a[i] - b[i];
                    difference += delta * delta;
                }
                check(signal > 0.0 && difference < 1e-6 * signal,
                      "a pop varies continuously across the upper frets");
            }
}

void testAdversarialEdgeCases()
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();

    // Calling setters and process() before prepare() must stay safe and finite.
    {
        auto raw = std::make_unique<BasstraEngine>();
        raw->setFret(0, 5.0);
        raw->setExtraFretPress(0, 1e-5);
        raw->setBend(0, 1.05);
        raw->rub(0, 0.2, 0.5, 1.0);
        raw->muteTouch(0, 1.0, 0.01);
        raw->pluck(0, 1.0, 0.13, 0.001);
        std::array<float, 64> out {};
        out.fill(99.0f);
        raw->process(out.data(), static_cast<int>(out.size()));
        bool ok = true;
        for (float v : out)
            ok = ok && std::isfinite(v) && v == 0.0f;
        check(ok, "unprepared BasstraEngine process outputs finite silence without crashing");
    }

    // Non-finite extra fret press must not wipe out calibrated fretting stretch.
    {
        auto clean = makeEngine(48000.0);
        auto dirty = makeEngine(48000.0);
        clean->setFret(0, 5.0);
        dirty->setFret(0, 5.0);
        dirty->setExtraFretPress(0, nan);
        dirty->setExtraFretPress(0, inf);
        dirty->setExtraFretPress(0, -inf);
        clean->pluck(0, 3.0, fingersMetres, 0.001);
        dirty->pluck(0, 3.0, fingersMetres, 0.001);
        const auto a = render(*clean, 0.2);
        const auto b = render(*dirty, 0.2);
        check(a == b, "non-finite setExtraFretPress preserves calibrated fretted pitch bit-exactly");
    }

    // +Inf muteTouch must not wake a quiet string.
    {
        auto engine = makeEngine(48000.0);
        engine->muteTouch(0, inf, 0.01);
        engine->muteTouch(0, 1.0, inf);
        check(!engine->isSounding(0), "+Inf muteTouch does not wake an idle string");
    }

    // Glide + reset() must clear pending glide so post-reset blocks match fresh fixed fret.
    {
        auto resetEng = makeEngine(48000.0);
        auto freshEng = makeEngine(48000.0);
        resetEng->setFret(0, 5.0, true);
        resetEng->reset();
        freshEng->setFret(0, 5.0, false);
        resetEng->pluck(0, 2.5, fingersMetres, 0.001);
        freshEng->pluck(0, 2.5, fingersMetres, 0.001);
        check(render(*resetEng, 0.1) == render(*freshEng, 0.1),
              "reset() clears pending glide state so post-reset matches fresh fixed fret");
    }

    // Pre-prepare oversampling & controls survive prepare(), out-of-range indices clamp,
    // negative frets stay bounded, and live P<->J switching crossfades smoothly.
    {
        auto pre = std::make_unique<BasstraEngine>();
        pre->setOversampling(2);
        pre->reset();
        BassCircuit::Controls jc {0.8, 0.7, 0.5, BassCircuit::Bass::j};
        pre->setControls(jc);
        pre->prepare(48000.0);
        check(pre->oversamplingFactor() == 2 && pre->controls() == jc,
              "pre-prepare oversampling and controls survive prepare()");
        check(pre->fundamentalHz(-1) == pre->fundamentalHz(0)
                  && pre->fundamentalHz(99) == pre->fundamentalHz(stringCount - 1),
              "fundamentalHz clamps out-of-range string indices");

        pre->setFret(0, -5.0, false);
        pre->pluck(0, 2.0, fingersMetres, 0.001);
        const auto lowB = render(*pre, 0.05);
        bool finiteB = true;
        for (float v : lowB)
            finiteB = finiteB && std::isfinite(v);
        check(finiteB, "negative-fret slack B0 renders finite with corrected geometry");

        pre->setFret(0, 5.0, false);
        pre->pluck(0, 2.0, fingersMetres, 0.001);
        render(*pre, 0.05);
        pre->setControls({0.8, 0.7, 1.0, BassCircuit::Bass::p});
        const auto fadeBlock = render(*pre, 0.02);
        double maxStep = 0.0;
        for (size_t i = 1; i < fadeBlock.size(); ++i)
            maxStep = std::max(maxStep, static_cast<double>(std::abs(fadeBlock[i] - fadeBlock[i - 1])));
        check(maxStep < 0.25, "live J->P switch crossfades without large discontinuity");

        pre->liftFromFret(0, 1.2, 0.001, 0.01);
        pre->setFret(0, 0.0, false);
        render(*pre, 0.05);
        check(pre->bridge().pressMetres(0) == 0.0,
              "lifted open-join completes cleanly and zeroes bridge press");

        // Round-trip silent P -> J -> P switch clears jack circuit state with zero phantom output.
        pre->reset();
        pre->prepare(48000.0);
        pre->setControls({1.0, 1.0, 1.0, BassCircuit::Bass::p});
        render(*pre, 0.01);
        pre->setControls({1.0, 1.0, 1.0, BassCircuit::Bass::j});
        render(*pre, 0.01);
        pre->setControls({1.0, 1.0, 1.0, BassCircuit::Bass::p});
        const auto silentSwitch = render(*pre, 0.02);
        double maxSilentAbs = 0.0;
        for (float v : silentSwitch)
            maxSilentAbs = std::max(maxSilentAbs, static_cast<double>(std::abs(v)));
        check(maxSilentAbs < 1e-6, "silent round-trip P -> J -> P produces no phantom circuit discharge");

        // Non-lifted open return while sounding (sounding + onFret) clears bridge press.
        pre->reset();
        pre->prepare(48000.0);
        pre->setFret(0, 5.0, false);
        pre->pluck(0, 2.0, fingersMetres, 0.001);
        render(*pre, 0.02);
        pre->setFret(0, 0.0, false);
        render(*pre, 0.02);
        check(pre->bridge().pressMetres(0) == 0.0,
              "non-lifted open return on sounding fretted string clears bridge press");
    }
}

int main()
{
    testHighFretContact();
    testCoilPlacement();
    testFluxLaw();
    testStringHeightFollowsFret();
    testNoSlowSwell();
    testBlockPartition();
    testDeterminism();
    testQuietStrings();
    testSympathy();
    testMovingControls();
    testBendRetunes();
    testIntonation();
    testTopOctaveAtEveryRate();
    testPickupFieldDoesNotFollowThePick();
    testLateralBendPoleFlux();
    testBendGeometryLifecycle();
    testCoilPickOverlapAndOpenJoinPluck();
    testOpenStringRejoinsNeck();
    testNonFiniteGuards();
    testJazzCoils();
    testAdversarialEdgeCases();
    if (failures == 0)
        std::printf("BasstraEngine: all checks passed\n");
    return failures == 0 ? 0 : 1;
}
