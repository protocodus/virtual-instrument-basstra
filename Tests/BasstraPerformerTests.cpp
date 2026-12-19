// The performer as a bassist: shapes on the strings a bassist would use, the
// fingers plucking from the lowest string up and the pick crossing down and
// back, releases that stop a note unless the pedal is down and quiet the
// free strings with it, legato and slides on the ringing string, harmonics
// at their pitch, the palm, finger bends and the wheel's pull, the
// keyswitches, the strings' balance and tuning at the ordinary stroke, and
// the same sound whatever the host's block size.
//
// Where a check reads a recording, the recording is IDMT-SMT-Bass (Fraunhofer
// IDMT, CC BY-NC-SA 4.0, read for analysis only and never committed): three
// basses, every string at frets 0 to 12, at its first EQ setting. The
// guitar's own readings (IDMT-SMT-Guitar's Stratocaster) stand where the
// bass's recordings hold nothing to read, and say so.
#include "DSP/BasstraPerformer.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdint>
#include <initializer_list>
#include <limits>
#include <memory>
#include <vector>

namespace
{
using basstra::BasstraEngine;
using basstra::BasstraPerformer;
using basstra::BassString;
using Articulation = BasstraPerformer::Articulation;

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
constexpr int strings = BasstraEngine::stringCount;
// The output limiter's ceiling in volts (10 V is 0 dBFS), with float rounding.
constexpr float ceilingVolts
    = static_cast<float>(BasstraPerformer::voltsAtFullScale * BasstraPerformer::outputCeiling) * 1.0001f;
constexpr int openNote[strings] = {28, 33, 38, 43};

constexpr int key(Articulation a)
{
    return BasstraPerformer::firstArticulationKey + static_cast<int>(a);
}
constexpr int sustainKey = key(Articulation::sustain);
constexpr int deadKey = key(Articulation::deadNote);
constexpr int legatoKey = key(Articulation::legato);
constexpr int slideKey = key(Articulation::slide);
constexpr int harmonicKey = key(Articulation::harmonic);
constexpr int bendKey = key(Articulation::bend);
constexpr int slideInKey = key(Articulation::slideIn);
constexpr int vibratoKey = key(Articulation::vibrato);
constexpr int halfBendKey = key(Articulation::halfBend);
constexpr int fingerKey = BasstraPerformer::fingerKey;
constexpr int pickDownKey = BasstraPerformer::pickDownKey;
constexpr int pickAlternateKey = BasstraPerformer::pickAlternateKey;
constexpr int dampKey = BasstraPerformer::dampKey;
constexpr int soloKey(int s)
{
    return BasstraPerformer::firstSoloKey + s;
}
// Kept for what the plan brings later (BasstraPerformer.h): nothing yet.
constexpr int reservedKeys[] = {17, 22};

double hzOf(int note)
{
    return 440.0 * std::pow(2.0, (note - 69) / 12.0);
}

// What a fret plays over the open string on the intonated bass
// (BasstraEngine::intonation): the open speaking length over the length from
// the fret to the set-back saddle. The bridge's tension ratio comes on top.
double fretRatio(int s, double fret)
{
    const auto [open, setback] = BasstraEngine::intonation(s);
    return fret > 0.0 ? open / (BassString::scaleMetres * std::pow(2.0, -fret / 12.0) + setback)
                      : 1.0;
}

// The open string where the player tuned it (BasstraEngine::restPitch).
double tunedHz(int s)
{
    return BassString::construction(s).openHz * BasstraEngine::restPitch(s);
}

// A partial of string s as it stands at `fret`, stiffness and all.
double partialHz(const BasstraPerformer& p, int s, int k)
{
    const double b = BassString::construction(s).stiffness * std::pow(2.0, p.stringFret(s) / 6.0);
    return k * p.engine().fundamentalHz(s) * std::sqrt((1.0 + b * k * k) / (1.0 + b));
}

std::unique_ptr<BasstraPerformer> makePerformer()
{
    auto p = std::make_unique<BasstraPerformer>();
    p->prepare(rate);
    return p;
}

std::vector<float> render(BasstraPerformer& p, double seconds, int block = 480)
{
    std::vector<float> out(static_cast<size_t>(seconds * rate));
    for (size_t done = 0; done < out.size();)
    {
        const int n = static_cast<int>(std::min<size_t>(static_cast<size_t>(block),
                                                        out.size() - done));
        p.render(out.data() + done, n);
        done += static_cast<size_t>(n);
    }
    return out;
}

int stringOf(const BasstraPerformer& p, int note)
{
    for (int s = 0; s < strings; ++s)
        if (p.stringNote(s) == note)
            return s;
    return -1;
}

double level(const std::vector<float>& x, double start, double length, double f)
{
    const int a = static_cast<int>(start * rate), n = static_cast<int>(length * rate);
    std::complex<double> sum = 0.0;
    for (int i = 0; i < n; ++i)
        sum += static_cast<double>(x[static_cast<size_t>(a + i)])
            * (0.5 - 0.5 * std::cos(2.0 * pi * (i + 0.5) / n))
            * std::polar(1.0, -2.0 * pi * f * (a + i) / rate);
    return 20.0 * std::log10(std::abs(sum) + 1e-30);
}

double energy(const std::vector<float>& x, double start, double length)
{
    double sum = 0.0;
    for (int i = static_cast<int>(start * rate); i < static_cast<int>((start + length) * rate); ++i)
        sum += static_cast<double>(x[static_cast<size_t>(i)]) * x[static_cast<size_t>(i)];
    return sum;
}

double decibels(double ratio)
{
    return 10.0 * std::log10(ratio + 1e-300);
}

// The Hann-windowed stretch's mean square in its DFT bins from `low` up to
// `high` Hz, dB: the bins' energy over n times the window's (Parseval), so
// that stretches of different lengths compare. Until 0.8.0 it returned the
// bins' raw energy, which grows as the square of the stretch's length: every
// caller then read two stretches of one length, but testReleaseChatter set
// 40 ms against 0.5 s and read 21.9 dB low.
double levelBetween(const std::vector<float>& x, double start, double length, double low,
                    double high, double sampleRate = rate)
{
    const auto a = static_cast<size_t>(std::lround(start * sampleRate));
    const auto n = static_cast<size_t>(std::lround(length * sampleRate));
    std::vector<double> w(n);
    double windowEnergy = 0.0;
    for (size_t i = 0; i < n; ++i)
    {
        const double hann = 0.5 - 0.5 * std::cos(2.0 * pi * (i + 0.5) / static_cast<double>(n));
        w[i] = x[a + i] * hann;
        windowEnergy += hann * hann;
    }
    double sum = 0.0;
    for (int k = std::max(1, static_cast<int>(std::ceil(low * length)));
         k <= static_cast<int>(high * length); ++k)
    {
        // Goertzel at bin k.
        const double c = 2.0 * std::cos(2.0 * pi * k / static_cast<double>(n));
        double s1 = 0.0, s2 = 0.0;
        for (const double v : w)
        {
            const double s0 = v + c * s1 - s2;
            s2 = s1;
            s1 = s0;
        }
        sum += s1 * s1 + s2 * s2 - c * s1 * s2;
    }
    return 10.0 * std::log10(2.0 * sum / (static_cast<double>(n) * windowEnergy) + 1e-30);
}

// x band-passed from `low` to `high` Hz forward and back (zero phase), each
// edge a fourth-order Butterworth, as the P-bass benchmark's audits read a
// band (scipy's sosfiltfilt of butter(4, [low, high], "bandpass")): a short
// window's own leakage from the note's low partials does not reach the band.
std::vector<double> bandPassed(const std::vector<float>& x, double low, double high)
{
    struct Biquad
    {
        double b0, b1, b2, a1, a2;
    };
    std::vector<Biquad> stages;
    for (const double q : {0.54119610014619701, 1.3065629648763764})
    {
        // RBJ high-pass at `low` and low-pass at `high`, together a fourth
        // order Butterworth at each edge.
        for (const bool highPass : {true, false})
        {
            const double w = 2.0 * pi * (highPass ? low : high) / rate;
            const double alpha = std::sin(w) / (2.0 * q), c = std::cos(w), a0 = 1.0 + alpha;
            const double g = highPass ? (1.0 + c) / 2.0 : (1.0 - c) / 2.0;
            stages.push_back({g / a0, (highPass ? -2.0 * g : 2.0 * g) / a0, g / a0, -2.0 * c / a0,
                              (1.0 - alpha) / a0});
        }
    }
    std::vector<double> y(x.begin(), x.end());
    for (int pass = 0; pass < 2; ++pass)
    {
        for (const Biquad& f : stages)
        {
            double z1 = 0.0, z2 = 0.0;
            for (double& v : y)
            {
                const double out = f.b0 * v + z1;
                z1 = f.b1 * v - f.a1 * out + z2;
                z2 = f.b2 * v - f.a2 * out;
                v = out;
            }
        }
        std::reverse(y.begin(), y.end());
    }
    return y;
}

// The mean square of y from `start` over `length` seconds, dB.
double meanSquareDb(const std::vector<double>& y, double start, double length)
{
    const auto a = static_cast<size_t>(std::lround(start * rate));
    const auto n = static_cast<size_t>(std::lround(length * rate));
    double sum = 0.0;
    for (size_t i = a; i < a + n; ++i)
        sum += y[i] * y[i];
    return 10.0 * std::log10(sum / static_cast<double>(n) + 1e-30);
}

// The same below `hz`.
double levelBelow(const std::vector<float>& x, double start, double length, double hz)
{
    return levelBetween(x, start, length, 0.0, hz);
}

// Bass shapes: power chords, octaves and tenths on the strings a bassist
// plays them, low notes on the low strings, open strings in the first
// position, the fretted notes within a four-fret stretch.
void testShapes()
{
    struct Shape
    {
        const char* name;
        int notes[strings];
        int frets[strings]; // -1 not played
    };
    const Shape shapes[] = {
        {"E5", {28, 35, 40, 0}, {0, 2, 2, -1}},
        {"A5", {33, 40, 45, 0}, {-1, 0, 2, 2}},
        {"F#5", {30, 37, 42, 0}, {2, 4, 4, -1}},
        {"B5", {35, 42, 47, 0}, {-1, 2, 4, 4}},
        {"G and its tenth", {31, 47, 0, 0}, {3, -1, -1, 4}},
    };
    auto p = makePerformer();
    for (const Shape& shape : shapes)
    {
        for (int n : shape.notes)
            if (n > 0)
                p->noteOn(0, n, 100);
        render(*p, 0.1);
        bool same = true;
        for (int s = 0; s < strings; ++s)
            same = same
                && (shape.frets[s] < 0 ? p->stringNote(s) < 0
                                       : p->stringFret(s) == shape.frets[s]
                                             && p->stringNote(s) == openNote[s] + shape.frets[s]);
        if (!same)
            std::printf("  shape %s differs\n", shape.name);
        check(same, "shapes go on the strings a bassist plays them on");
        for (int n : shape.notes)
            if (n > 0)
                p->noteOff(0, n);
        render(*p, 0.05);
    }
}

// First sample at which each string is struck. (Sounding will not do: a
// stroke sets the others moving through the neck at once.)
std::array<int, strings> onsets(BasstraPerformer& p, int samples)
{
    std::array<int, strings> first {};
    first.fill(-1);
    float y = 0.0f;
    for (int i = 0; i < samples; ++i)
    {
        p.render(&y, 1);
        for (int s = 0; s < strings; ++s)
            if (first[static_cast<size_t>(s)] < 0 && p.engine().isDriven(s))
                first[static_cast<size_t>(s)] = i;
    }
    return first;
}

bool paced(const std::array<int, strings>& onset, std::initializer_list<int> order, int pace)
{
    int expected = 0;
    for (int s : order)
    {
        if (onset[static_cast<size_t>(s)] != expected)
            return false;
        expected += pace;
    }
    return true;
}

// The fingers pluck a chord from its lowest string up, straight after
// another as from rest; the pick on Alternate goes down from rest and comes
// back up while the hand keeps moving.
void testStrums()
{
    basstra::BasstraControls controls;
    // Every stroke here is at velocity 100, which crosses a string in 10 ms
    // at this setting (strumTravelSeconds).
    controls.strumSeconds = 0.010 * 100.0 / 77.0;
    const int pace = static_cast<int>(
        std::lround(BasstraPerformer::strumTravelSeconds(controls.strumSeconds, 100) * rate));

    auto p = makePerformer();
    p->setControls(controls);
    for (int n : openNote)
        p->noteOn(0, n, 100);
    check(paced(onsets(*p, strings * pace), {0, 1, 2, 3}, pace),
          "the fingers pluck a chord low to high at the strum pace");

    const auto after = [&](int strokeKey, double seconds) {
        auto q = makePerformer();
        q->setControls(controls);
        if (strokeKey >= 0)
            q->noteOn(0, strokeKey, 1);
        q->noteOn(0, 43, 100);
        render(*q, seconds);
        for (int n : {28, 33, 38})
            q->noteOn(0, n, 100);
        return onsets(*q, 8 * pace);
    };
    check(paced(after(-1, 0.1), {0, 1, 2}, pace), "straight after a stroke the fingers go up again");

    auto r = makePerformer();
    r->setControls(controls);
    r->noteOn(0, pickAlternateKey, 1);
    for (int n : openNote)
        r->noteOn(0, n, 100);
    check(paced(onsets(*r, strings * pace), {0, 1, 2, 3}, pace),
          "the pick's stroke from rest goes down, low to high");
    check(paced(after(pickAlternateKey, 0.1), {2, 1, 0}, pace),
          "a pick stroke that follows quickly comes back up, high to low");
    // A quarter at 80 bpm still alternates (owner, 2026-11-23).
    check(paced(after(pickAlternateKey, 0.75), {2, 1, 0}, pace),
          "a slow strum's next pick stroke still comes back up");
    check(paced(after(pickAlternateKey, 2.5), {0, 1, 2}, pace), "after a rest the pick goes down again");

    // A harder stroke crosses the strings faster: the setting is the pace at
    // velocity 77, and a soft stroke is at most twice as slow.
    const auto lastOnset = [&](int velocity) {
        auto h = makePerformer();
        h->setControls(controls);
        for (int n : openNote)
            h->noteOn(0, n, velocity);
        return onsets(*h, static_cast<int>(8 * controls.strumSeconds * rate))[3];
    };
    const auto across = [&](double factor) {
        return std::lround(3 * factor * controls.strumSeconds * rate);
    };
    check(lastOnset(77) == across(1.0) && lastOnset(127) == across(77.0 / 127.0)
              && lastOnset(20) == across(2.0) && lastOnset(127) < lastOnset(77),
          "the stroke's velocity sets its pace across the strings");
}

// Measure the actual string drive, not the level or brightest point of an
// attack. Open strings exclude anticipatory fretting noises from the probe.
void testPickTiming()
{
    for (const bool lookahead : {false, true})
        for (const double feel : {0.0, 0.5, 0.625, 1.0}) // Life; 0.5 and 0.625 were Player noise 0 and 0.25
            for (const double spread : {0.0, 0.00325})
                for (const bool pick : {false, true})
                {
                    auto p = makePerformer();
                    basstra::BasstraControls controls;
                    controls.life = feel;
                    controls.lookahead = lookahead;
                    controls.strumSeconds = spread;
                    p->setControls(controls);
                    if (pick)
                        p->noteOn(0, pickDownKey, 1);
                    // The strings are struck before the output limiter's delay.
                    const int latency = p->latencySamples() - protocodus::OutputStage<1>::DelayFor(rate);

                    // Unaligned MIDI offsets on successive strings, including
                    // a repick. A nonzero strum setting leaves each single on
                    // time.
                    for (const int s : {0, 2})
                    {
                        render(*p, 0.037, 17);
                        p->noteOn(0, openNote[s], 90, s);
                        check(onsets(*p, latency + 1)[static_cast<size_t>(s)] == latency,
                              "single strokes keep their MIDI frames at every Life setting");
                        p->noteOff(0, openNote[s]);
                    }
                    // isDriven includes the DC-blocked stroke's tail. Let that
                    // force expire before using it to observe a repick.
                    render(*p, 1.7);
                    p->noteOn(0, openNote[0], 100, 0);
                    check(onsets(*p, latency + 1)[0] == latency,
                          "a repick keeps its MIDI frame at every Life setting");
                    render(*p, 0.073, 31);

                    // A stroke downward that skips the D: only the distance
                    // crossed, the strum pace and the velocity offset each string.
                    for (const int s : {1, 3})
                        p->noteOn(0, openNote[s], 100, s);
                    const double travel = BasstraPerformer::strumTravelSeconds(spread, 100);
                    const auto chord = onsets(*p, latency + static_cast<int>(std::lround(2 * travel * rate)) + 1);
                    for (const int s : {1, 3})
                        check(chord[static_cast<size_t>(s)] == latency + std::lround((s - 1) * travel * rate),
                              "a chord has only the explicit strum distance at every Life setting");
                }
}

// The pick's keys: 12 latches downstrokes and 13 the alternating hand of
// testStrums, and 10 takes the fingers back, which go up whatever stroke the
// pick had latched.
void testStrokeKeys()
{
    basstra::BasstraControls controls;
    controls.strumSeconds = 0.010 * 100.0 / 77.0;
    const int pace = static_cast<int>(
        std::lround(BasstraPerformer::strumTravelSeconds(controls.strumSeconds, 100) * rate));

    auto fresh = makePerformer();
    check(fresh->isFingerPlucking() && fresh->stroke() == BasstraPerformer::Stroke::alternate,
          "a fresh bass is plucked with the fingers, the pick set to alternate");

    const auto second = [&](std::initializer_list<int> keys) {
        auto p = makePerformer();
        p->setControls(controls);
        for (int k : keys)
            p->noteOn(0, k, 1);
        p->noteOn(0, 28, 100);
        render(*p, 0.1);
        for (int n : {33, 38, 43})
            p->noteOn(0, n, 100);
        return onsets(*p, 8 * pace);
    };
    auto down = makePerformer();
    down->noteOn(0, pickDownKey, 1);
    check(down->stroke() == BasstraPerformer::Stroke::down && !down->isFingerPlucking(),
          "12 latches the pick's downstrokes");
    check(paced(second({pickDownKey}), {1, 2, 3}, pace),
          "with downstrokes latched a quick second stroke goes down too");
    auto alternate = makePerformer();
    alternate->noteOn(0, pickDownKey, 1);
    alternate->noteOn(0, pickAlternateKey, 1);
    check(alternate->stroke() == BasstraPerformer::Stroke::alternate && !alternate->isFingerPlucking(),
          "13 latches the pick's alternate strokes");
    check(paced(second({pickAlternateKey}), {3, 2, 1}, pace),
          "alternating, a quick stroke after one from rest goes up");
    alternate->noteOn(0, fingerKey, 1);
    check(alternate->isFingerPlucking(), "10 takes the fingers back");
    check(paced(second({pickAlternateKey, fingerKey}), {1, 2, 3}, pace),
          "the fingers go up from the lowest string whatever the pick had latched");
}

// The pick strikes 20 mm nearer the bridge than the fingers and leaves the
// string sooner: a picked note is brighter. On IDMT-SMT-Bass's three basses
// each note's 1 kHz octave, 20 to 200 ms after the onset against its own
// 125-500 Hz, stands 14.6 dB brighter picked (median of 156 pairs; 7.1 on
// the least bright bass). The fingers pluck alike whatever the pick had
// latched; the pick's upstroke is not its downstroke.
void testFingersAndPick()
{
    const auto tilt = [](bool pick) {
        double sum = 0.0;
        for (int s = 0; s < strings; ++s)
        {
            auto p = makePerformer();
            if (pick)
                p->noteOn(0, pickDownKey, 1);
            p->noteOn(0, openNote[s] + 5, 77, s);
            const auto x = render(*p, 0.25);
            sum += levelBetween(x, 0.02, 0.18, 707.0, 1414.0) - levelBetween(x, 0.02, 0.18, 125.0, 500.0);
        }
        return sum / strings;
    };
    const double fingers = tilt(false), picked = tilt(true);
    std::printf("fret 5, the 1 kHz octave over 125-500 Hz: fingers %.1f dB, pick %.1f dB\n", fingers,
                picked);
    check(picked - fingers > 7.1, "a finger-plucked note is as much darker than a picked one as a bassist's");

    // Two strokes 0.1 s apart, the second the chord's.
    const auto twice = [](std::initializer_list<int> keys) {
        auto q = makePerformer();
        for (int k : keys)
            q->noteOn(0, k, 1);
        q->noteOn(0, 28, 100);
        auto y = render(*q, 0.1);
        for (int n : {33, 38, 43})
            q->noteOn(0, n, 100);
        const auto z = render(*q, 0.3);
        y.insert(y.end(), z.begin(), z.end());
        return y;
    };
    check(twice({pickAlternateKey}) != twice({pickDownKey}), "the pick's upstroke is not its downstroke");
    check(twice({pickDownKey, fingerKey}) == twice({}) && twice({pickAlternateKey, fingerKey}) == twice({}),
          "the fingers pluck alike whatever the pick had latched");
}

void testReleasedChordCancelsLateStroke()
{
    enum class Hand { lift, pedal, damp };
    for (Hand hand : {Hand::lift, Hand::pedal, Hand::damp})
    {
        auto p = makePerformer();
        basstra::BasstraControls c;
        c.strumSeconds = 0.040;
        c.timingSync = true;
        c.articulationTiming = 1.0;
        p->setTempoBpm(40.0);
        p->setControls(c);
        p->sustain(hand == Hand::pedal);
        p->noteOn(0, 28, 34, 0);
        p->noteOn(0, 43, 34, 3);
        check(p->hasActiveNotes(), "a pending chord counts before the first render");
        render(*p, 0.030);
        p->noteOff(0, 28);
        p->noteOff(0, 43);
        render(*p, 0.040);
        if (hand == Hand::damp)
            p->noteOn(0, dampKey, 100);
        render(*p, 0.030);
        if (hand == Hand::damp)
            p->noteOff(0, dampKey);
        render(*p, 0.250);
        // Damp lets the whole shape go at 70 ms. Without Damp the
        // short chord releases at 30 ms unless the pedal holds it.
        check(p->stringNote(3) == (hand == Hand::pedal ? 43 : -1), "only the pedal retains the G string");
        check(p->hasActiveNotes(), "held notes and ringing release tails keep the strings active");
        const auto first = onsets(*p, static_cast<int>(0.020 * rate));
        check(first[3] == (hand == Hand::pedal ? static_cast<int>(0.010 * rate) : -1),
              "only a held chord reaches the G string at 360 ms");
        if (hand == Hand::lift)
            check(energy(render(*p, 0.20, 64), 0.030, 0.15) < 0.01,
                  "no late note rings after the hand lifts");
    }

    auto p = makePerformer();
    basstra::BasstraControls c;
    c.lookahead = true;
    p->setControls(c);
    p->pitchBend(0, 0.1);
    p->noteOn(0, pickDownKey, 100);
    check(!p->hasActiveNotes(), "a queued wheel and keyswitch leave the bass idle");
    p->noteOn(0, 43, 96);
    p->noteOff(0, 43);
    render(*p, 0.010);
    check(p->hasActiveNotes(), "a short note still inside lookahead keeps the bass active");
    p->reset();
    check(!p->hasActiveNotes(), "reset clears the playing state");
}

void testNewNoteOwnsAQueuedString()
{
    struct Case
    {
        int string, before, note;
    };
    constexpr std::array<Case, 4> cases {{{3, 43, 43}, {3, 43, 45}, {2, 38, 38}, {2, 38, 40}}};
    std::array<std::vector<float>, cases.size()> picked;
    for (int articulation : {sustainKey, legatoKey, slideKey})
        for (size_t index = 0; index < cases.size(); ++index)
        {
            const Case c = cases[index];
            auto p = makePerformer();
            basstra::BasstraControls controls;
            controls.strumSeconds = 0.040;
            p->setControls(controls);
            p->noteOn(0, 28, 100, 0);
            p->noteOn(0, c.before, 100, c.string); // reached by the slow strum later
            render(*p, 0.010);
            p->noteOn(0, articulation, 1);
            p->noteOn(0, c.note, 100, c.string); // a new stroke takes it first
            const auto first = render(*p, 0.010);
            if (articulation == sustainKey)
                picked[index] = first;
            else
                check(first == picked[index],
                      "a queued note cannot start a legato line before its plucked onset");
            check(p->engine().isDriven(c.string),
                  "taking an unstruck queued string supplies a replacement pluck");
            const double pitch = p->engine().fundamentalHz(c.string);
            render(*p, 0.250);
            check(p->stringNote(c.string) == c.note
                      && p->stringFret(c.string) == c.note - openNote[c.string],
                  "a later note retains ownership past a superseded strum's due time");
            // A superseded strike would retune the string by the semitone or
            // more between the notes. The new note's own attack press
            // (BasstraPerformer::pressForAttack), which every stroke after
            // the first lands with since 0.8.0, settles 1 to 2 cents in its
            // first 90 ms.
            check(std::abs(1200.0 * std::log2(p->engine().fundamentalHz(c.string) / pitch)) < 5.0,
                  "a superseded queued strike cannot retune the string's current note");
            check(p->stringNote(0) == 28,
                  "legato honors the explicit string instead of stealing an older line");
            check(energy(first, 0.0, 0.01) > 0.0, "replacing a queued note produces sound");
        }
}

// The pick's upstroke catches the string 2.5 mm nearer the bridge than its
// downstroke (BasstraPerformer.cpp), the downstroke 20 mm nearer than the
// fingers; read where the engine was plucked. Each stroke read is the
// hand's second, after a note on the E let go, so the hand's scatter draws
// alike for both and the direction is the event's own. The fingers' second
// stroke is the middle finger's, which lands fingerSplitMetres (3 mm)
// further from the bridge than the hand's place since 0.8.0, and since 0.9.0
// the fingers reach with the key's force (fingerReachSoftMetres): +35 mm at
// 2.6 N to -15 mm at 6.2 N, a straight line, so at velocity 77, the
// ordinary stroke's 3.6 N, 35 - 50 (3.6 - 2.6) / 3.6 = 21.1 mm further. Reading the third
// partial's null off the output, as Electry does, finds it 4 to 15 mm from
// the third of the bass's string, shallow and moved by the pickup's
// nonlinearity, the two planes and the scatter.
void testUpstrokeLandsNearerTheBridge()
{
    for (const int fret : {5, 12})
    {
        double at[3] {};
        for (int stroke = 0; stroke < 3; ++stroke)
        {
            auto p = makePerformer();
            if (stroke > 0)
                p->noteOn(0, stroke == 2 ? pickAlternateKey : pickDownKey, 1);
            p->noteOn(0, 28, 77, 0);
            render(*p, 0.1);
            p->noteOff(0, 28);
            render(*p, 0.3);
            p->noteOn(0, openNote[3] + fret, 77, 3);
            render(*p, 0.01);
            at[stroke] = p->engine().pluckMetres(3);
        }
        std::printf("fret %d: fingers at %.1f mm, the pick down %.1f, up %.1f\n", fret, 1e3 * at[0],
                    1e3 * at[1], 1e3 * at[2]);
        const double reach = 0.035 - 0.050 * (3.6 - 2.6) / 3.6;
        check(std::abs(at[0] - at[1] - 0.023 - reach) < 1e-9 && std::abs(at[1] - at[2] - 0.0025) < 1e-9,
              "the pick's downstroke lands 20 mm nearer the bridge than the fingers, its upstroke 2.5 more");
    }
}

void testInvalidHostRate()
{
    const auto strike = [](double hostRate) {
        auto p = std::make_unique<BasstraPerformer>();
        p->prepare(hostRate);
        basstra::BasstraControls controls;
        controls.lookahead = true;
        p->setControls(controls);
        p->noteOn(0, 33, 88);
        std::vector<float> out(4096); // covers the 50 ms lookahead and the attack at 44.1 kHz
        p->render(out.data(), static_cast<int>(out.size()));
        return out;
    };
    const auto reference = strike(44100.0);
    check(std::any_of(reference.begin(), reference.end(), [](float x) { return x != 0.0f; }),
          "the fallback-rate fixture includes the strike");
    for (double invalid : {0.0, -1.0, std::numeric_limits<double>::quiet_NaN(),
                           std::numeric_limits<double>::infinity()})
        check(strike(invalid) == reference, "invalid rates use 44.1 kHz throughout the performer");
}

void testGestureBoundsAtEveryHostRate()
{
    // The shipping wrapper accepts these rates. Exercise valid MIDI extremes
    // and overlapping queued gestures through the public performer, with
    // guard samples around irregular host blocks. This is a bounds/finite
    // check, not a claim that a 48-semitone MPE bend is a playable bend.
    for (double hostRate : {44100.0, 48000.0, 88200.0, 96000.0, 176400.0, 192000.0})
    {
        auto p = std::make_unique<BasstraPerformer>();
        p->prepare(hostRate);
        std::uint32_t random = 0x19791957u;
        const auto draw = [&]() {
            random ^= random << 13;
            random ^= random >> 17;
            random ^= random << 5;
            return random;
        };
        bool valid = true;
        for (int event = 0; event < 2048; ++event)
        {
            const int note = static_cast<int>(draw() % 128u);
            const int channel = static_cast<int>(draw() % 16u);
            switch (draw() % 10u)
            {
                case 0: case 1: case 2:
                    p->noteOn(channel, note, 1 + static_cast<int>(draw() % 127u));
                    break;
                case 3: p->noteOff(channel, note); break;
                case 4: p->pitchBend(channel, (draw() & 1u) ? 1.0 : -1.0); break;
                case 5: p->modWheel((draw() & 1u) ? 1.0 : 0.0); break;
                case 6: p->sustain((draw() & 1u) != 0); break;
                case 7: p->channelPressure((draw() & 1u) ? 1.0 : 0.0); break;
                case 8:
                {
                    auto controls = p->controls();
                    controls.lookahead = (draw() & 1u) != 0;
                    controls.strumSeconds = (draw() & 1u) ? 0.040 : 0.0;
                    controls.pickMetres = (draw() & 1u) ? 0.025 : 0.270;
                    controls.pick = (draw() & 1u) ? 1.0 : 0.0;
                    controls.circuit.tone = (draw() & 1u) ? 1.0 : 0.0;
                    p->setControls(controls);
                    break;
                }
                case 9: p->allNotesOff(); break;
            }
            constexpr float sentinel = 12345.0f;
            std::array<float, 259> out;
            out.fill(sentinel);
            const int count = 1 + static_cast<int>(draw() % 257u);
            p->render(out.data() + 1, count);
            valid = valid && out[0] == sentinel && out[static_cast<size_t>(count + 1)] == sentinel;
            for (int i = 1; i <= count; ++i)
                valid = valid && std::isfinite(out[static_cast<size_t>(i)])
                    && std::abs(out[static_cast<size_t>(i)]) <= ceilingVolts;
        }
        check(valid, "extreme valid gestures stay finite and inside their host buffers");
    }
}

void testShortChordRelease()
{
    auto p = makePerformer();
    for (int n : {30, 37, 42})
        p->noteOn(0, n, 99);
    const auto chord = render(*p, 0.090);
    for (int n : {30, 37, 42})
        p->noteOff(0, n);
    const auto rest = render(*p, 0.100);
    const double held = energy(chord, 0.050, 0.035);
    check(held > 1e-10 && energy(rest, 0.060, 0.035) < 0.05 * held,
          "a short chord leaves the rest clear before the next sixteenth");
}

// Key-up ends the mute gesture. It must not uncover the old vibration,
// even when Damp interrupted a pending strum release.
void testDampTap()
{
    for (int root : {28, 30})
        for (double tap : {0.020, 0.033, 0.075, 0.125, 0.400})
        {
            auto p = makePerformer();
            for (int n : {root, root + 7, root + 12})
                p->noteOn(0, n, 99);
            const auto chord = render(*p, 0.106);
            const double ringing = energy(chord, 0.056, 0.045);
            for (int n : {root, root + 7, root + 12})
                p->noteOff(0, n);
            render(*p, 0.001);
            p->noteOn(0, BasstraPerformer::dampKey, 100);
            render(*p, tap);
            p->noteOff(0, BasstraPerformer::dampKey);
            const auto tail = render(*p, 0.700 - tap);
            const double late = energy(tail, 0.550 - tap, 0.100);
            check(ringing > 1e-10 && late < 1e-4 * ringing,
                  "a short Damp tap cannot bring back an open or fretted chord");
            p->noteOn(0, root, 99);
            check(energy(render(*p, 0.150), 0.050, 0.090) > 0.01 * ringing,
                  "the string speaks again on the next stroke after Damp");
        }
}

// 16 held lays both hands across the strings: what the pedal holds stops, a
// stroke under them is muted, and the strings ring again once they lift.
void testDampAll()
{
    const auto chord = [](BasstraPerformer& p) {
        for (int n : openNote)
            p.noteOn(0, n, 100);
    };
    auto free = makePerformer();
    free->sustain(true);
    chord(*free);
    render(*free, 0.3);
    const auto ringing = render(*free, 0.5);

    auto p = makePerformer();
    p->sustain(true);
    chord(*p);
    render(*p, 0.3);
    p->noteOn(0, dampKey, 1);
    check(p->isDamping(), "16 lays the hands on the strings");
    const auto choked = render(*p, 0.5);
    const double stopped = energy(choked, 0.3, 0.2) / energy(ringing, 0.3, 0.2);
    std::printf("damp all: the held strings %.1f dB under their free ring\n", decibels(stopped));
    check(stopped < 1e-4, "damping stops what the pedal holds");
    bool cleared = true;
    for (int s = 0; s < strings; ++s)
        cleared = cleared && p->stringNote(s) < 0;
    check(cleared, "damping lets go of every string");

    const auto decay = [](const std::vector<float>& y) {
        return energy(y, 0.15, 0.1) / energy(y, 0.0, 0.05);
    };
    p->sustain(false);
    p->noteOn(0, 43, 100);
    const auto muted = render(*p, 0.3);
    p->noteOff(0, 43);
    p->noteOff(0, dampKey);
    check(!p->isDamping(), "releasing 16 lifts the hands");
    render(*p, 0.5);
    p->noteOn(0, 43, 100);
    const auto open = render(*p, 0.3);
    std::printf("damp all: a stroke under the hands keeps %.1f dB, after they lift %.1f dB\n",
                decibels(decay(muted)), decibels(decay(open)));
    check(decay(muted) < 1e-3 * decay(open), "a stroke under the damping hands is muted");
    check(decay(open) > 0.1, "the strings ring once the hands lift");
}

void testReleaseAndPedal()
{
    const auto ring = [](bool pedal) {
        auto p = makePerformer();
        if (pedal)
            p->sustain(true);
        // The B-flat on the G string's 3rd fret.
        p->noteOn(0, 46, 100);
        render(*p, 0.2);
        p->noteOff(0, 46);
        const auto y = render(*p, 0.6);
        return energy(y, 0.4, 0.2) / energy(y, 0.0, 0.05);
    };
    const double released = ring(false), held = ring(true);
    std::printf("after release %.1f dB, held by the pedal %.1f dB\n", decibels(released), decibels(held));
    check(released < 1e-3 * held, "a released note stops unless the pedal holds it");

    auto p = makePerformer();
    p->sustain(true);
    p->noteOn(0, 45, 100);
    render(*p, 0.1);
    p->noteOff(0, 45);
    render(*p, 0.1);
    const int s = stringOf(*p, 45);
    check(s >= 0, "the pedal keeps a released note on its string");
    p->sustain(false);
    check(s >= 0 && p->stringNote(s) < 0, "lifting the pedal releases it");
}

// A chord change finds its shape the same with the fretting lookahead as
// without: the fingers the hand sent ahead are the shape it plays.
void testChordChangeShapes()
{
    const int G[] = {31, 38, 43}, C[] = {36, 43, 48}, D[] = {38, 45, 50};
    // Each string's fret after G, C and D, keys up 37 ms before the next.
    const auto shapes = [&](bool lookahead) {
        auto p = makePerformer();
        basstra::BasstraControls controls;
        controls.lookahead = lookahead;
        controls.strumSeconds = 0.010;
        p->setControls(controls);
        std::array<std::array<int, strings>, 3> fret {};
        const auto strum = [&](const int* notes, int index) {
            for (int i = 0; i < 3; ++i)
                p->noteOn(0, notes[i], 100);
            render(*p, 0.713);
            for (int s = 0; s < strings; ++s)
                fret[static_cast<size_t>(index)][static_cast<size_t>(s)]
                    = p->stringNote(s) >= 0 ? p->stringFret(s) : -1;
            for (int i = 0; i < 3; ++i)
                p->noteOff(0, notes[i]);
            render(*p, 0.037);
        };
        strum(G, 0);
        strum(C, 1);
        strum(D, 2);
        return fret;
    };
    const auto plain = shapes(false), ahead = shapes(true);
    // G with the open D and G; C and D as the movable root-fifth-octave.
    const std::array<int, strings> g {3, -1, 0, 0}, c {-1, 3, 5, 5}, d {-1, 5, 7, 7};
    check(plain == ahead, "the lookahead plays a chord change on the strings it plays without");
    check(plain[0] == g && plain[1] == c && plain[2] == d, "G, C and D take a bassist's shapes");
}

// A chord let go just before the next stroke keeps ringing into it, as a
// hand keeps the shape between strokes (owner, 2026-11-23); let go with no
// stroke after, it stops once the grace runs out, and a single note let go
// still stops at once.
void testStrumHoldsTheShape()
{
    const int G[] = {31, 38, 43};
    // dB under the ringing before the key-up, late in the gap and 0.2 s on.
    // The restrum's notes come `spread` apart, as a humanised chord's do.
    const auto gap = [&](bool chord, bool strumAgain, bool keysUp, double seconds, double spread) {
        auto p = makePerformer();
        if (chord)
            for (int n : G)
                p->noteOn(0, n, 100);
        else
            p->noteOn(0, 43, 100);
        const double ringing = energy(render(*p, 0.5), 0.45, 0.05);
        if (keysUp)
            for (int n : G)
                p->noteOff(0, n);
        const auto y = render(*p, seconds);
        std::vector<float> z;
        if (strumAgain)
            for (int n : G)
            {
                p->noteOn(0, n, 76);
                const auto part = render(*p, spread);
                z.insert(z.end(), part.begin(), part.end());
            }
        const auto rest = render(*p, 0.3);
        z.insert(z.end(), rest.begin(), rest.end());
        return std::array<double, 2> {decibels(energy(y, seconds - 0.012, 0.012) / ringing),
                                      decibels(energy(z, 0.2, 0.05) / ringing)};
    };
    // 37 ms: Electry's Slow Strum's key-up before each restrum; 100 ms the
    // most a played or humanised chord change is taken to leave (owner).
    bool rings = true;
    for (const double seconds : {0.037, 0.100})
        for (const double spread : {0.0, 0.008})
        {
            const auto kept = gap(true, true, false, seconds, spread);
            const auto held = gap(true, true, true, seconds, spread);
            std::printf("chord gap %.0f ms, notes %.0f ms apart: let go %.1f / %.1f dB, "
                        "kept down %.1f / %.1f dB\n", 1e3 * seconds, 1e3 * spread,
                        held[0], held[1], kept[0], kept[1]);
            rings = rings && std::abs(held[0] - kept[0]) < 0.5 && std::abs(held[1] - kept[1]) < 1.0;
        }
    check(rings, "a chord let go up to 100 ms before the next stroke rings into it as if held");
    const auto letGo = gap(true, false, true, 0.037, 0.0), single = gap(false, false, true, 0.037, 0.0);
    std::printf("chord let go then nothing %.1f dB 0.2 s on; single note %.1f dB in the gap\n",
                letGo[1], single[0]);
    check(letGo[1] < -30.0, "a chord let go with no stroke after stops once the grace runs out");
    check(single[0] < -10.0, "a single note let go still stops at once");
}

// The A2 on the G string's 2nd fret drives the open A at its octave through
// the neck; a free string that hears the B-flat rings at its own pitch. The
// hand that lets the A go stops both, and a bassist's hands keep the strings
// they are not playing quiet from the first stroke (restOnIdleStrings): under
// the hand, 58 dB and more under the note (release, the Strat's evidence).
void testRestingHand()
{
    auto p = makePerformer();
    p->noteOn(0, 45, 100);
    render(*p, 0.2);
    p->noteOff(0, 45);
    const auto y = render(*p, 0.6);
    const double left = energy(y, 0.4, 0.2) / energy(y, 0.0, 0.05);
    std::printf("after an A, the open A %.1f dB\n", decibels(left));
    check(left < 1e-5, "the hand that lets a note go stops the open string it drives");

    const auto sympathy = [](bool afterRelease) {
        auto q = makePerformer();
        if (afterRelease)
        {
            q->noteOn(0, 45, 100);
            render(*q, 0.2);
            q->noteOff(0, 45);
            render(*q, 0.3);
        }
        q->noteOn(0, 46, 100);
        const auto z = render(*q, 1.0);
        return level(z, 0.5, 0.4, tunedHz(1)) - level(z, 0.5, 0.4, hzOf(46));
    };
    const double fresh = sympathy(false), after = sympathy(true);
    std::printf("open A under a B-flat: fresh %.1f dB, after a release %.1f dB\n", fresh, after);
    check(fresh < -58.0 && after < -58.0, "the hands keep the strings they are not playing quiet");
}

// A released fretted note stops as fast as the recorded basses' do, even
// over a node of the open string the finger then lies on (BasstraPerformer.cpp,
// liftSeconds): the G at its 12th and 7th frets, the E at its 3rd. IDMT-SMT-
// Bass's finger-style notes, each stopped by its player, fall 18 to 20 dB in
// their steepest 20 ms (medians of the three basses' 48 fretted notes, the 4
// ms energy within 40 dB of the attack), 14.4 to 15.1 dB at the tenth
// percentile; and 15 to 27 dB at these three places.
void testReleaseLift()
{
    struct Case
    {
        int note, string;
    };
    for (const Case c : {Case {55, 3}, Case {50, 3}, Case {31, 0}})
    {
        auto p = makePerformer();
        p->noteOn(0, c.note, 90, c.string);
        auto held = render(*p, 0.4);
        check(p->stringNote(c.string) == c.note, "the note is on the string the test means");
        p->noteOff(0, c.note);
        const auto after = render(*p, 0.2);
        held.insert(held.end(), after.begin(), after.end());
        // The steepest 20 ms fall of its 4 ms energy around the release.
        double fall = 0.0;
        for (double t = 0.39; t < 0.46; t += 0.001)
            fall = std::max(fall, decibels(energy(held, t, 0.004) / energy(held, t + 0.02, 0.004)));
        std::printf("release of note %d: falls %.1f dB in 20 ms\n", c.note, fall);
        check(fall > 14.4, "a released fretted note stops as the recorded basses' do");
    }

    // The same note again within the lift sounds on its fret and rings.
    auto p = makePerformer();
    p->noteOn(0, 55, 90, 3);
    render(*p, 0.3);
    p->noteOff(0, 55);
    render(*p, 0.005);
    p->noteOn(0, 55, 90, 3);
    const auto again = render(*p, 0.6);
    const double want = tunedHz(3) * fretRatio(3, 12.0) * std::sqrt(p->engine().bridge().tensionRatio(3));
    check(std::abs(p->engine().fundamentalHz(3) / want - 1.0) < 1e-9
              && level(again, 0.45, 0.1, hzOf(55)) > level(again, 0.05, 0.1, hzOf(55)) - 12.0,
          "a note plucked again as the finger lifts rings on its fret");
}

void testLegatoAndSlide()
{
    // Hammer-on: the next note sounds on the same string without a pluck.
    auto p = makePerformer();
    p->noteOn(0, legatoKey, 1);
    p->noteOn(0, 45, 100);
    render(*p, 0.2);
    int s = stringOf(*p, 45);
    p->noteOn(0, 47, 100);
    render(*p, 0.01);
    check(s >= 0 && p->stringNote(s) == 47 && p->stringFret(s) == 47 - openNote[s],
          "a hammer-on moves the ringing string's fret");

    // Slide: the finger travels, then rests on the target in tune.
    auto q = makePerformer();
    q->noteOn(0, slideKey, 1);
    q->noteOn(0, 40, 100);
    render(*q, 0.2);
    s = stringOf(*q, 40);
    if (s < 0)
    {
        check(false, "the slide's first note sounds");
        return;
    }
    const int from = q->stringFret(s), to = 45 - openNote[s];
    q->noteOn(0, 45, 100);
    // Frets stop the string all the way: every control period of the slide
    // it sounds a fret, one after another, and every fret between.
    // fretRatio turned round: the fret a pitch is stopped at.
    const auto fretFrom = [&](double hz) {
        const double open = tunedHz(s) * std::sqrt(q->engine().bridge().tensionRatio(s));
        const auto [length, setback] = BasstraEngine::intonation(s);
        return -12.0 * std::log2((length * open / hz - setback) / BassString::scaleMetres);
    };
    bool fretted = true, inOrder = true, shown = true;
    int visited = 0, middle = -1;
    double last = fretFrom(q->engine().fundamentalHz(s));
    for (int i = 0; i < 400; ++i)
    {
        render(*q, 0.0005);
        const double at = fretFrom(q->engine().fundamentalHz(s));
        fretted = fretted && std::abs(at - std::floor(at + 0.5)) < 1e-6;
        shown = shown && q->stringFret(s) == static_cast<int>(std::floor(at + 0.5));
        if (std::floor(at + 0.5) != std::floor(last + 0.5))
        {
            inOrder = inOrder && std::floor(at + 0.5) == std::floor(last + 0.5) + 1.0;
            ++visited;
        }
        last = at;
        if (i == 99)
            middle = q->stringFret(s);
    }
    check(fretted && inOrder && visited == to - from, "a slide steps through every fret between");
    check(shown, "the board follows the sounding fret throughout the slide");
    // The fretting finger stretches the string (BasstraEngine::fretPressMetres),
    // and the bridge's tension ratio carries it.
    const double want = tunedHz(s) * fretRatio(s, to) * std::sqrt(q->engine().bridge().tensionRatio(s));
    check(middle > from && middle < to, "a slide's finger passes the frets between");
    check(q->stringNote(s) == 45 && std::abs(q->engine().fundamentalHz(s) / want - 1.0) < 1e-9,
          "a slide lands in tune");
}

void testHarmonicStrum()
{
    const auto take = [](bool chord, double strum) {
        auto p = makePerformer();
        auto c = p->controls();
        c.strumSeconds = strum;
        p->setControls(c);
        p->noteOn(0, harmonicKey, 127);
        p->noteOn(0, 40, 100);
        if (chord) p->noteOn(0, 45, 100);
        return render(*p, 0.080);
    };
    const auto lead = take(false, 0.04);
    const auto spread = take(true, 0.04);
    const auto together = take(true, 0.0);
    const auto early = static_cast<size_t>(rate * 0.010);
    check(std::equal(lead.begin(), lead.begin() + early, spread.begin()),
          "the first harmonic keeps its onset when strummed");
    check(!std::equal(lead.begin(), lead.begin() + early, together.begin()) && lead != spread,
          "Strum spaces harmonic attacks across the strings");
}

void testHarmonicAttack()
{
    const auto take = [](int key, double gauge) {
        auto p = makePerformer();
        auto c = p->controls();
        c.pick = gauge;
        p->setControls(c);
        p->noteOn(0, key, 95);
        if (key != BasstraPerformer::popKey)
            p->noteOff(0, key);
        p->noteOn(0, harmonicKey, 95);
        p->noteOff(0, harmonicKey);
        p->noteOn(0, 40, 90, 0);
        return render(*p, 0.1);
    };
    check(take(pickDownKey, 0.0) != take(pickDownKey, 1.0), "pick thickness reaches a natural harmonic");
    check(take(fingerKey, 0.0) == take(fingerKey, 1.0), "a finger harmonic ignores pick thickness");
    check(take(fingerKey, 0.5) != take(BasstraPerformer::thumbKey, 0.5), "the thumb keeps its own harmonic attack");
    check(take(BasstraPerformer::slapKey, 0.5) != take(BasstraPerformer::popKey, 0.5),
          "slap and pop keep distinct harmonic attacks");

    auto alternating = makePerformer();
    alternating->noteOn(0, harmonicKey, 1);
    for (int i = 0; i < 3; ++i)
    {
        alternating->noteOn(0, 40, 90, 0);
        render(*alternating, 0.14);
        check(alternating->lastPluckFingerUsed() == i % 2, "fingers alternate on repeated harmonics");
        alternating->noteOff(0, 40);
        render(*alternating, 0.09);
    }
}

void testTabbedOctaveHarmonic()
{
    auto p = makePerformer();
    p->noteOn(0, harmonicKey, 90);
    p->noteOff(0, harmonicKey);
    // An A is also available on the open A string. A tab calls for
    // stopping the E at fret five and touching its octave instead.
    p->noteOn(0, 45, 88, 0);
    render(*p, 0.10);
    check(p->stringNote(0) == 45 && p->stringFret(0) == 5,
          "an artificial octave honors a playable tabbed string");
}

void testPopOverride()
{
    const auto take = [](int previous, double gauge, int articulation) {
        auto p = makePerformer();
        auto c = p->controls();
        c.pick = gauge;
        p->setControls(c);
        p->noteOn(0, previous, 1);
        p->noteOff(0, previous);
        p->noteOn(0, articulation, 1);
        p->noteOn(0, BasstraPerformer::popKey, 1);
        p->noteOn(0, 40, 90, 0);
        return render(*p, 0.14);
    };
    for (int articulation : {sustainKey, harmonicKey})
    {
        const auto pop = take(fingerKey, 0.5, articulation);
        for (int key : {BasstraPerformer::thumbKey, pickDownKey, pickAlternateKey, BasstraPerformer::slapKey})
            check(pop == take(key, 0.8, articulation), "a pop uses its own hook regardless of the latched hand");
    }
}

// Natural harmonics on the E (12th and 7th fret), the G (12th and 7th) and
// the D (7th), an octave harmonic over a fretted note, and on the strings a
// tab names: the E's 5th fret (its 4th partial; untabbed, the A's 7th takes
// the note) and the A's 4th (its 5th; untabbed, an octave harmonic over the
// G's 6th fret). IDMT-SMT-Bass's harmonics, each file's sounding partial
// against the open string's fundamental 0.3 to 0.9 s on, stand 35 to 55 dB
// over it at partials 2 to 4 and 30 to 41 dB at the 5th (medians of the
// three basses), 19 dB at the least below the 5th.
// A natural harmonic sounds the partial asked for and leaves the open
// string's fundamental far under it. IDMT-SMT-Bass's harmonics (three
// basses, 145 notes, each the strongest of partials 2 to 8 over its open
// fundamental, 0.3 to 0.9 s after the onset) stand at least 33.8, 31.7,
// 26.4 and 14.2 dB over it at partials 2 to 5 nine times in ten.
void testHarmonics()
{
    const int cases[][2] = {{40, -1}, {47, -1}, {55, -1}, {62, -1}, {57, -1}, {60, -1}, {52, 0}, {61, 1}};
    for (const auto& c : cases)
    {
        const int note = c[0];
        auto p = makePerformer();
        p->noteOn(0, harmonicKey, 1);
        p->noteOn(0, note, 110, c[1]);
        const auto y = render(*p, 1.0);
        const int s = stringOf(*p, note);
        if (s < 0 || (c[1] >= 0 && s != c[1]))
        {
            check(false, "a harmonic finds a string, the one a tab names");
            continue;
        }
        const double base = p->engine().fundamentalHz(s);
        const double tempered = hzOf(note);
        const int k = static_cast<int>(std::lround(tempered / base));
        const double partial = partialHz(*p, s, k);
        // The touch lasts 0.1 s; listen after it lifts, as the recordings
        // are read (BasstraPerformer.cpp, harmonicTouchSeconds).
        const double harmonic = level(y, 0.3, 0.6, partial);
        const double fundamental = level(y, 0.3, 0.6, base);
        check(std::abs(1200.0 * std::log2(partial / tempered)) < 20.0, "a harmonic is the note asked for");
        std::printf("harmonic %d on string %d fret %d (partial %d): %.1f dB over the fundamental\n", note,
                    s, p->stringFret(s), k, harmonic - fundamental);
        // Nine in ten of IDMT-SMT-Bass's harmonics at partials 2 to 5 stand
        // this far over their open fundamental, or further.
        constexpr double recordedTenth[] = {0.0, 0.0, 33.8, 31.7, 26.4, 14.2};
        check(k >= 2 && k <= 5 && harmonic > fundamental + recordedTenth[k],
              "a harmonic leaves out the string's fundamental as a bassist's does");
    }
}

// What the palm (the mod wheel) adds to a partial's decay, dB/s, between two
// times (0 the lightest rest at wheel 0.1, 1 the heaviest press at wheel 1):
// least squares over the partial's level in windows of four of its periods
// every 10 ms, so the planes' beats do not read as decay. Played softly: a
// hard note starts sharp and settles (BassString's tension modulation), and
// its level at the partial's resting frequency would read low early. The
// partial is read once the note sounds: a fretted string is still open
// until its strike.
// The plucking hand reaches 35 mm toward the neck at velocity 20
// (BasstraPerformer.cpp, fingerReachSoftMetres); the palm stays at the Pick
// position control. A partial's two planes, which the palm damps alike, fall
// at their own rates, and where the stroke lands sets their mix and so the
// slope one fit reads: plucked at 205 mm the A's third partial read the
// lightest palm's 4.6 dB/s where every other string read 5.8 to 6.3 (5.6 at
// 170 mm). The control is set 35 mm nearer the bridge so this soft stroke
// lands at 170 mm, where the law was read (6.2, 5.6, 6.2 and 5.9 dB/s, as
// before the reach).
constexpr double palmTestPickMetres = 0.170 - 0.035;

double addedDecay(int note, int string, int partial, double pressure, double from, double to,
                  double pickMetres = palmTestPickMetres)
{
    double decay[2] {};
    for (int palm = 0; palm < 2; ++palm)
    {
        auto p = makePerformer();
        basstra::BasstraControls controls;
        controls.pickMetres = pickMetres;
        p->setControls(controls);
        if (palm == 1)
            p->modWheel(0.1 + 0.9 * pressure);
        p->noteOn(0, note, 20, string);
        const auto y = render(*p, to + 0.3);
        const double f = partialHz(*p, string, partial);
        const double window = 4.0 / f;
        double st = 0.0, sy = 0.0, stt = 0.0, sty = 0.0;
        int n = 0;
        for (double t = from; t <= to + 1e-9; t += 0.010, ++n)
        {
            const double l = level(y, t, window, f);
            st += t;
            sy += l;
            stt += t * t;
            sty += t * l;
        }
        decay[palm] = -(n * sty - st * sy) / (n * stt - st * st);
    }
    return decay[1] - decay[0];
}

void testPalm()
{
    // The palm's lightest rest is the same share of each string's mass
    // (BasstraPerformer.cpp, palmRestPerSecond), so it damps every string
    // alike: within the 30 % that law left the Strat's six strings.
    double lightest = 1e9, heaviest = 0.0;
    for (int s = 0; s < strings; ++s)
    {
        const double added = addedDecay(openNote[s], s, 3, 0.0, 0.2, 1.1);
        std::printf("lightest palm on open string %d adds %.1f dB/s to partial 3\n", s, added);
        lightest = std::min(lightest, added);
        heaviest = std::max(heaviest, added);
    }
    check(lightest > 0.0 && heaviest < 1.3 * lightest, "a light palm damps every string alike");
    const double light = addedDecay(28, 0, 1, 0.0, 0.2, 1.1), middle = addedDecay(28, 0, 1, 0.5, 0.2, 1.1),
                 heavy = addedDecay(28, 0, 1, 1.0, 0.2, 1.1);
    std::printf("palm on the E's fundamental: %.1f, %.1f, %.1f dB/s at 0, 0.5, 1\n", light, middle, heavy);
    check(light < middle && middle < heavy, "a harder palm damps more");
    // IDMT-SMT-Bass's muted style (the three basses' notes, each against the
    // same note plucked open; the fundamental's decay over its first 25 dB,
    // a Hann window of four periods) adds 6.2 to 14.1 dB/s to the
    // fundamental between its quartiles at fret 5, 9.7 to 26.5 at fret 12
    // (12 notes each). The wheel reaches past them both ways.
    struct Mute
    {
        int note, string;
        double lowerQuartile, upperQuartile;
    };
    for (const Mute m : {Mute {43, 2, 6.2, 14.1}, Mute {45, 1, 9.7, 26.5}})
    {
        const double rest = addedDecay(m.note, m.string, 1, 0.0, 0.05, 0.3);
        const double full = addedDecay(m.note, m.string, 1, 1.0, 0.05, 0.3);
        std::printf("palm on note %d's fundamental: %.1f dB/s at rest, %.1f fully pressed\n", m.note,
                    rest, full);
        check(rest < m.lowerQuartile && full > m.upperQuartile,
              "the wheel's palm reaches past the recorded basses' mutes both ways");
    }

    // Default Pick position (where soft v20 reaches +35 mm)
    // still damps every string coherently, rises with pressure and spans both mutes.
    constexpr double defaultPickMetres = basstra::BasstraControls {}.pickMetres;
    double defLight = 1e9, defHeavy = 0.0;
    for (int s = 0; s < strings; ++s)
    {
        const double added = addedDecay(openNote[s], s, 3, 0.0, 0.2, 1.1, defaultPickMetres);
        defLight = std::min(defLight, added);
        defHeavy = std::max(defHeavy, added);
    }
    const double defL = addedDecay(28, 0, 1, 0.0, 0.2, 1.1, defaultPickMetres),
                 defM = addedDecay(28, 0, 1, 0.5, 0.2, 1.1, defaultPickMetres),
                 defH = addedDecay(28, 0, 1, 1.0, 0.2, 1.1, defaultPickMetres);
    std::printf("default %.0f mm palm: light p3 %.2f..%.2f dB/s (ratio %.2f), E1 p1 %.2f/%.2f/%.2f\n",
                1e3 * defaultPickMetres, defLight, defHeavy, defHeavy / defLight, defL, defM, defH);
    check(defLight > 0.0 && defHeavy < 1.45 * defLight && defL < defM && defM < defH,
          "a light palm damps coherently and strengthens with pressure at the default pick position");
    for (const Mute m : {Mute {43, 2, 6.2, 14.1}, Mute {45, 1, 9.7, 26.5}})
    {
        const double rest = addedDecay(m.note, m.string, 1, 0.0, 0.05, 0.3, defaultPickMetres);
        const double full = addedDecay(m.note, m.string, 1, 1.0, 0.05, 0.3, defaultPickMetres);
        check(rest < m.lowerQuartile && full > m.upperQuartile,
              "the wheel's palm reaches past the recorded basses' mutes at the default pick position");
    }
}

void testWheelAndPressure()
{
    // The mod wheel lays the palm down across all play modes: off at the
    // bottom, a lighter touch in the middle, and full palm mute at the top.
    const auto take = [](double wheel) {
        auto p = makePerformer();
        p->modWheel(wheel);
        p->noteOn(0, 33, 90);
        return render(*p, 0.6);
    };
    const auto open = take(0.0), half = take(0.4), top = take(1.0);
    const double late = energy(open, 0.4, 0.2), lateHalf = energy(half, 0.4, 0.2),
                 lateMuted = energy(top, 0.4, 0.2);
    std::printf("open A, its last 0.2 s: half wheel %.1f dB, full wheel %.1f dB from open\n",
                decibels(lateHalf / late), decibels(lateMuted / late));
    check(lateMuted < lateHalf && lateHalf < late, "the palm mutes more as the wheel rises");
    // A harmonic is a partial of the open string, and the palm takes it as
    // it takes that partial plucked: the E's fourth (its 5th-fret harmonic)
    // 0.3 to 0.5 s on. The palm 20 mm from the saddle sits near the low
    // partials' nodes, so the E's octave loses only 4 dB either way, as the
    // recorded basses' open strings hardly mute (testPalm).
    const auto fourth = [](bool harmonic, double wheel) {
        auto p = makePerformer();
        if (harmonic)
            p->noteOn(0, harmonicKey, 1);
        p->modWheel(wheel);
        p->noteOn(0, harmonic ? 52 : 28, 90, 0);
        const auto y = render(*p, 0.6);
        return level(y, 0.3, 0.2, partialHz(*p, 0, 4));
    };
    const double harmonicMuted = fourth(true, 0.8) - fourth(true, 0.0),
                 pluckedMuted = fourth(false, 0.8) - fourth(false, 0.0);
    std::printf("the E's fourth partial at 0.3-0.5 s, wheel 0.8 against open: harmonic %.1f dB, "
                "plucked %.1f dB\n", harmonicMuted, pluckedMuted);
    check(harmonicMuted < -10.0 && std::abs(harmonicMuted - pluckedMuted) < 3.0,
          "the mod wheel palm-mutes across play modes including harmonics");

    // Channel pressure rocks fretted notes; an open string has no finger to rock it.
    const auto rocked = [](int note, double pressure) {
        auto p = makePerformer();
        p->channelPressure(pressure);
        p->noteOn(0, note, 90);
        return render(*p, 0.6);
    };
    check(rocked(35, 1.0) != rocked(35, 0.0), "channel pressure gives a fretted note vibrato");
    check(rocked(33, 1.0) == rocked(33, 0.0), "channel pressure leaves an open string alone");
}

// Decay of the octave band around `hz`, dB/s, over the first 80 ms after
// the band's loudest 10 ms frame (Hann frames 5 ms apart, the band's DFT bins
// summed), until it first falls 30 dB below that.
double bandDecay(const std::vector<float>& x, double hz)
{
    const double length = 0.010, hop = 0.005;
    std::vector<double> frames;
    for (double start = 0.0; start + length <= x.size() / rate; start += hop)
    {
        double sum = 0.0;
        for (double f = std::ceil(hz / std::sqrt(2.0) * length) / length; f < hz * std::sqrt(2.0);
             f += 1.0 / length)
            sum += std::pow(10.0, level(x, start, length, f) / 10.0);
        frames.push_back(10.0 * std::log10(sum + 1e-30));
    }
    size_t peak = 0;
    for (size_t i = 0; i < frames.size(); ++i)
        peak = frames[i] > frames[peak] ? i : peak;
    double st = 0.0, sy = 0.0, stt = 0.0, sty = 0.0;
    int n = 0;
    for (size_t i = peak; i < frames.size() && i <= peak + 16 && frames[i] > frames[peak] - 30.0;
         ++i, ++n)
    {
        const double t = hop * static_cast<double>(i - peak);
        st += t;
        sy += frames[i];
        stt += t * t;
        sty += t * frames[i];
    }
    if (n >= 3)
        return -(n * sty - st * sy) / (n * stt - st * st);
    // Fallen 30 dB within two hops of its peak, too fast for a line through
    // three frames: it fell at least as fast as that drop over that time.
    // This read 0, the slowest decay there is, which a dead note whose
    // attack stands 35 dB over its next 10 ms failed as outlasting the
    // recordings.
    const size_t below = peak + static_cast<size_t>(n);
    return below < frames.size() ? (frames[peak] - frames[below]) / (hop * n) : 0.0;
}

// IDMT-SMT-Bass's dead notes (the three basses' 154 notes with both bands
// clear, read by bandDecay over their first 150 ms) lose their 1 kHz octave
// at 255 dB/s at the tenth percentile, 412 at the median, and their 2 kHz
// octave at 233 and 533. The model's, every other note up the neck from the
// E's 3rd fret, die no slower than the recorded tenth and, at the median,
// within half to twice the recorded median.
void testDeadNotes()
{
    std::vector<double> one, two;
    for (int note = openNote[0] + 3; note <= openNote[3] + 12; note += 2)
    {
        auto p = makePerformer();
        p->noteOn(0, deadKey, 1);
        p->noteOn(0, note, 100);
        const auto y = render(*p, 0.15);
        const int s = std::max(stringOf(*p, note), 0);
        one.push_back(bandDecay(y, 1000.0));
        two.push_back(bandDecay(y, 2000.0));
        std::printf("dead note %d, string %d fret %d: 1 kHz %.0f dB/s, 2 kHz %.0f dB/s\n", note, s,
                    note - openNote[s], one.back(), two.back());
    }
    const auto median = [](std::vector<double> v) {
        std::sort(v.begin(), v.end());
        return v[v.size() / 2];
    };
    check(*std::min_element(one.begin(), one.end()) > 255.0
              && *std::min_element(two.begin(), two.end()) > 233.0,
          "no dead note's top outlasts the recorded basses' slowest tenth");
    check(median(one) > 0.5 * 412.0 && median(one) < 2.0 * 412.0 && median(two) > 0.5 * 533.0
              && median(two) < 2.0 * 533.0,
          "a dead note's top dies about as fast as the recorded basses'");
}

// Every string follows the bridge; a member channel's bend takes its string
// up and channel 1's wheel pulls the last plucked fretted string by up to a
// tone, gliding as a finger does, and nothing below centre.
void testBendsAndWheelPull()
{
    auto p = makePerformer();
    p->noteOn(0, 31, 100); // the E's 3rd fret
    p->noteOn(1, 45, 100); // the G's 2nd, on a member channel
    render(*p, 0.05);
    p->pitchBend(1, 2.0 / 48.0);
    render(*p, 0.01);
    bool tuned = true;
    for (int s = 0; s < strings; ++s)
    {
        const double fret = p->stringNote(s) >= 0 ? p->stringFret(s) : 0.0;
        const double want = tunedHz(s) * fretRatio(s, fret) * std::sqrt(p->engine().bridge().tensionRatio(s));
        tuned = tuned && std::abs(p->engine().fundamentalHz(s) / want - 1.0) < 1e-9;
    }
    check(tuned, "every string follows the bridge");
    const int bent = stringOf(*p, 45);
    // The pitch the string would have unbent: the same fretting fingers
    // stretching their strings.
    basstra::BassBridge reference;
    for (int s = 0; s < strings; ++s)
        if (p->stringNote(s) >= 0 && p->stringFret(s) > 0)
            reference.setPress(s, BasstraEngine::fretPressMetres + BasstraEngine::actionStretchMetres(p->stringFret(s)));
    check(bent >= 0
              && std::abs(p->engine().bridge().tensionRatio(bent)
                          / (std::pow(2.0, 4.0 / 12.0) * reference.tensionRatio(bent)) - 1.0)
                  < 1e-9,
          "a member channel's bend takes its string a whole tone up");

    auto q = makePerformer();
    q->noteOn(0, 40, 90, 2);
    render(*q, 0.080);
    q->noteOn(0, 47, 90, 3);
    render(*q, 0.080);
    const auto cents = [&](int s) { return 1200.0 * std::log2(q->engine().bridge().bendRatio(s)); };
    q->pitchBend(0, 1.0);
    render(*q, 0.004);
    const double start = cents(3);
    render(*q, 0.030);
    const double moving = cents(3);
    render(*q, 0.200);
    std::printf("wheel pull: %.2f cents at 4 ms, %.2f at 34 ms\n", start, moving);
    check(start >= 0.0 && start < 20.0 && moving > 80.0 && moving < 180.0
              && std::abs(cents(3) - 200.0) < 0.1 && cents(2) == 0.0,
          "the wheel progressively pulls the last fretted string to pitch");
    q->pitchBend(0, 0.0);
    render(*q, 0.008);
    check(cents(3) > 100.0 && cents(3) < 199.0, "the finger unloads gradually as the wheel returns");
    render(*q, 0.160);
    check(std::abs(cents(3)) < 0.1, "the released pull settles on the fret");
    q->noteOn(0, 28, 90, 0);
    render(*q, 0.050);
    q->pitchBend(0, 1.0);
    render(*q, 0.180);
    check(cents(3) == 0.0 && cents(0) == 0.0, "an open note cannot pass the pull to an older fretted note");
    q->noteOn(0, 31, 90, 0);
    render(*q, 0.050);
    q->pitchBend(0, -1.0);
    render(*q, 0.250);
    bool still = true;
    for (int s = 0; s < strings; ++s)
        still = still && q->engine().bridge().bendRatio(s) == 1.0;
    check(still, "below centre the wheel moves nothing");
}

// The frequency the windowed spectrum peaks at within `span` of a guess.
double peakHz(const std::vector<float>& x, double start, double length, double guess, double span)
{
    double low = guess - span, high = guess + span;
    for (int i = 0; i < 40; ++i)
    {
        const double a = low + 0.382 * (high - low), b = low + 0.618 * (high - low);
        if (level(x, start, length, a) < level(x, start, length, b))
            low = a;
        else
            high = b;
    }
    return 0.5 * (low + high);
}

// Each open string, plucked at the ordinary stroke by a fresh hand, reads in
// tune on a tuner once the attack has passed (BasstraEngine::restPitch): its
// fundamental over 0.4 to 0.8 s within 0.3 cents of equal temperament from
// A4 = 440 Hz.
void testTunedAtTheOrdinaryStroke()
{
    double worst = 0.0;
    std::printf("open strings at the ordinary stroke, cents over 0.4-0.8 s:");
    for (int s = 0; s < strings; ++s)
    {
        auto p = makePerformer();
        p->noteOn(0, openNote[s], 77, s);
        const auto y = render(*p, 0.8);
        const double tempered = hzOf(openNote[s]);
        const double off = 1200.0 * std::log2(peakHz(y, 0.4, 0.4, tempered, 1.0) / tempered);
        std::printf(" %+.2f", off);
        worst = std::max(worst, std::abs(off));
    }
    std::printf("\n");
    check(worst < 0.3, "every open string reads in tune at the ordinary stroke");
}

// The strings' balance through the split coil at one finger stroke, from the
// pickup's set gap, the flux law and the strings' steel alone, no pole trim
// (BasstraEngine.cpp). Until 0.6.0 this pinned a trim per string to
// IDMT-SMT-Bass's bass 3 (+3.5, 0, -2.8 and -1.0 dB), a Yamaha BB604 whose
// Precision-style coil the P-bass benchmark rejects; its 2.85 dB on the G
// over the D's -1.58 stood as a 4.4 dB step the pickup does not make.
// Recorded Precisions bound it instead: the Zenodo 21701071 dataset's two
// sessions (Eksternal II and I, 6 takes at frets 0, 3, 5, 7, 10 and 12 on
// every string), each note read as this reads the model, its level below
// 1.2 kHz 0.5 to 0.75 s after its onset, median over the frets, stand at
// +1.04 and -1.46 dB on the E, -5.41 and +0.60 on the D and -6.19 and +1.70
// on the G against the A. The two disagree by 6 to 8 dB on the treble
// strings, the players' hands and not the pickup, so they bound the balance
// rather than pin it: each string stands within their span, widened by how
// well a session's own median is known, 0.69 to 0.98 dB (bootstrap SD over
// its takes, string against the A); by the least of those, 0.7 dB.
//
// Read there, 0.5 to 0.75 s on, the balance holds each string's decay as
// well as its pickup, and until 0.9.0 the open E's fundamental decayed in
// 16 s against the recordings' 5.2 to 7.5 (the P-bass benchmark's Fable 5.2
// review, 2026-12-03): between 0.1 to 0.35 s and 0.5 to 0.75 s
// the recorded E falls 1.7 and 1.2 dB against the A, this model's 0.2. Until
// 0.8.0 the finger struck the string, an impulse that swings a string as one
// over its impedance and so left the E lower; plucking it at the whole
// force (BasstraPerformer's fingerHeldShare) swings it as one over its
// tension, and the E's 38.1 lb against the A's 45.3 (BassString.cpp) stands
// it 1.5 dB further. Late in the note it then reads +1.9 dB on the A, 0.2
// over the recorded span's edge. So the recordings bound the balance where
// the pickup sets it and the decay does not yet, 0.1 to 0.35 s after the
// onset: read so (the same takes, onset and band, Eksternal II and I), the E
// stands at +2.83 and -0.35 dB on the A, the D at -6.27 and +1.00 and the G
// at -7.15 and +1.58, each known to 0.41 to 0.92 dB (2000 bootstrap draws
// over the takes); by the least of those, 0.4 dB. The late reading, where
// those sessions stand at +1.04 and -1.46, -5.41 and +0.60, -6.19 and +1.70,
// is printed beside it.
void testPoleBalance()
{
    constexpr double lowest[strings] = {-0.35, 0.0, -6.27, -7.15};
    constexpr double highest[strings] = {2.83, 0.0, 1.00, 1.58};
    constexpr double reading = 0.4;
    constexpr double lateLowest[strings] = {-1.46, 0.0, -5.41, -6.19};
    constexpr double lateHighest[strings] = {1.04, 0.0, 0.60, 1.70};
    // The two sessions' span is 2.5 to 7.9 dB wide, too wide to notice a
    // change in the strings' balance, so this model's own reading is pinned
    // too: a change that moves a string more than 1 dB from it is a change
    // in the instrument and re-reads it here, saying why. 0.8.0 re-read it
    // from +0.97, 0, +0.23 and -0.72: with its changes together the D stands
    // 0.67 dB and the G 0.51 dB lower. The custom-shop neck's third bending
    // (BassString.cpp, 433 Hz at frets 1 to 12) moves none of them 0.1 dB.
    // Then again from +0.86, 0, -0.44 and -1.23: the finger's whole-force
    // pluck (above) stands the E 1.05 dB higher and the D and G 1.39 and
    // 2.11 dB lower, as the strings' tensions say. 0.9.0 re-read it from
    // +1.91, 0, -1.83 and -3.34: the low E's fundamental now decays in 12 s
    // of its own (BassString.cpp) and its late reading falls 2.54 dB, into
    // the recorded span for the first time (+0.97 dB inside its top), and the
    // fingers' reach and slower pad (BasstraPerformer.cpp) stand the D and G
    // 0.53 and 0.27 dB lower. 3.6.0 re-read the E from -0.63: the owner
    // chose its fundamental's own 52 s back by ear over 12 s (Docs/
    // decisions.md, 2026-12-11), as three IDMT basses and the MDM Jazz Bass
    // decay theirs, and its late reading stands 2.79 dB higher, 1.1 dB over
    // the recorded Precisions' late span (their E decays about twice as fast
    // as those four basses'); its early reading stays inside theirs.
    constexpr double pinned[strings] = {2.16, 0.0, -2.36, -3.61};
    constexpr double pinTolerance = 1.0;
    double median[strings] {}, early[strings] {};
    const auto middle = [](std::vector<double> v) {
        std::sort(v.begin(), v.end());
        return 0.5 * (v[v.size() / 2 - 1] + v[v.size() / 2]);
    };
    for (int s = 0; s < strings; ++s)
    {
        // The frets the recordings hold.
        std::vector<double> levels, earlyLevels;
        for (int fret : {0, 3, 5, 7, 10, 12})
        {
            auto p = makePerformer();
            p->noteOn(0, openNote[s] + fret, 77, s);
            const auto y = render(*p, 0.8);
            const double onset = p->latencySamples() / rate;
            levels.push_back(levelBelow(y, onset + 0.5, 0.25, 1200.0));
            earlyLevels.push_back(levelBelow(y, onset + 0.1, 0.25, 1200.0));
        }
        median[s] = middle(levels);
        early[s] = middle(earlyLevels);
    }
    bool balanced = true, held = true;
    std::printf("strings' balance at one finger stroke, dB on the A (recorded Precisions), 0.1-0.35 s:");
    for (int s = 0; s < strings; ++s)
    {
        const double level = early[s] - early[1];
        std::printf(" %+.2f (%+.1f to %+.1f)", level, lowest[s], highest[s]);
        balanced = balanced && level > lowest[s] - reading && level < highest[s] + reading;
    }
    std::printf("; 0.5-0.75 s:");
    for (int s = 0; s < strings; ++s)
    {
        const double level = median[s] - median[1];
        std::printf(" %+.2f (%+.1f to %+.1f)", level, lateLowest[s], lateHighest[s]);
        held = held && std::abs(level - pinned[s]) <= pinTolerance;
    }
    std::printf("\n");
    check(balanced, "the strings stand within the recorded Precisions' balance");
    check(held, "the strings' balance holds within 1 dB of its pinned reading");
}

std::vector<float> performance(int block, bool lookahead = false)
{
    auto p = makePerformer();
    basstra::BasstraControls controls;
    controls.lookahead = lookahead;
    p->setControls(controls);
    std::vector<float> out(static_cast<size_t>(1.2 * rate));
    struct Step
    {
        int at;
        void (*act)(BasstraPerformer&);
    };
    const Step steps[] = {
        {0, [](BasstraPerformer& q) { for (int n : {28, 35, 40}) q.noteOn(0, n, 100); }},
        {9000, [](BasstraPerformer& q) { q.channelPressure(0.8); q.modWheel(0.3); q.pitchBend(0, 0.3); }},
        {14001, [](BasstraPerformer& q) { for (int n : {28, 35, 40}) q.noteOff(0, n); }},
        {14001, [](BasstraPerformer& q) { q.noteOn(0, slideKey, 1); q.noteOn(0, 40, 90); }},
        {20000, [](BasstraPerformer& q) { q.noteOn(0, 45, 90); }},
        {33333, [](BasstraPerformer& q) { q.noteOn(0, harmonicKey, 1); q.noteOn(0, 55, 120); }},
        {45000, [](BasstraPerformer& q) { q.allNotesOff(); }},
    };
    size_t done = 0;
    for (const Step& step : steps)
    {
        while (done < static_cast<size_t>(step.at))
        {
            const int n = static_cast<int>(std::min<size_t>(static_cast<size_t>(block),
                                                            static_cast<size_t>(step.at) - done));
            p->render(out.data() + done, n);
            done += static_cast<size_t>(n);
        }
        step.act(*p);
    }
    while (done < out.size())
    {
        const int n = static_cast<int>(std::min<size_t>(static_cast<size_t>(block), out.size() - done));
        p->render(out.data() + done, n);
        done += static_cast<size_t>(n);
    }
    return out;
}

void testTilt()
{
    // Sixteen strokes of the open A: the swing along the top starts with the
    // stroke's or against it, changing from stroke to stroke, and a fresh
    // performer starts with it. The hand's scatter (testScatter) makes every
    // stroke after the first sound different anyway, so the tilt is read from
    // the string; BassString's own tests hear what it does.
    auto p = makePerformer();
    int opposed = 0;
    bool firstWith = true;
    for (int k = 0; k < 16; ++k)
    {
        p->noteOn(0, 33, 90);
        render(*p, 0.05);
        const bool against = p->engine().planesOpposed(1);
        firstWith = k > 0 ? firstWith : !against;
        opposed += against ? 1 : 0;
        p->noteOff(0, 33);
        render(*p, 0.5);
    }
    std::printf("tilt: %d of 16 strokes against the top\n", opposed);
    check(firstWith, "a fresh performer's first stroke sets the planes off together");
    check(opposed >= 5 && opposed <= 11, "the hand's tilt changes from stroke to stroke");
}

// The hand's scatter: the first stroke after a reset lands where the controls
// put it, sample for sample; the strokes after it differ in force and in where
// they land, by about the 0.9 dB and 6 mm the guitar's recorded player's notes
// spread (BasstraPerformer.cpp; no recording of the bass's reads them).
// Strokes are compared at one tilt, which moves the level by itself.
void testScatter()
{
    const double f0 = BassString::construction(3).openHz;
    auto q = makePerformer();
    q->noteOn(0, 43, 100);
    const auto fresh = render(*q, 0.25);
    auto p = makePerformer();
    std::vector<double> fundamental, third;
    bool firstSame = true;
    for (int k = 0; k < 24; ++k)
    {
        p->noteOn(0, 43, 100);
        const auto y = render(*p, 0.25);
        const bool against = p->engine().planesOpposed(3);
        p->noteOff(0, 43);
        render(*p, 0.25);
        if (k == 0)
            firstSame = y == fresh;
        if (against)
            continue;
        fundamental.push_back(level(y, 0.02, 0.2, f0));
        third.push_back(level(y, 0.02, 0.2, 3.0 * f0) - fundamental.back());
    }
    check(firstSame, "the first stroke lands where the controls put it");
    const auto sd = [](const std::vector<double>& v) {
        double m = 0.0, s = 0.0;
        for (double x : v)
            m += x / static_cast<double>(v.size());
        for (double x : v)
            s += (x - m) * (x - m) / static_cast<double>(v.size() - 1);
        return std::sqrt(s);
    };
    std::printf("scatter over %zu strokes with the planes together: fundamental SD %.2f dB, "
                "3rd partial's balance SD %.2f dB\n",
                fundamental.size(), sd(fundamental), sd(third));
    check(fundamental.size() >= 6, "enough strokes share a tilt");
    check(sd(fundamental) > 0.3 && sd(fundamental) < 2.0, "strokes differ in force as a player's do");
    check(sd(third) > 0.1, "strokes differ in where they land");
}

void testBlockPartition()
{
    const auto reference = performance(1);
    bool same = true;
    for (int block : {5, 64, 480, 4096})
        same = same && performance(block) == reference;
    check(same, "any block size gives the same bits");
    check(performance(480) == performance(480), "the same performance gives the same bits");
    const auto ahead = performance(1, true);
    bool aheadSame = true;
    for (int block : {5, 480, 4096})
        aheadSame = aheadSame && performance(block, true) == ahead;
    check(aheadSame, "with the lookahead too, any block size gives the same bits");
}

// The lookahead delays everything by its 50 ms and spends them on the
// fretting hand: the finger reaches its fret before the pluck, with a tick
// far under the note, and the note lands as late as the latency says.
void testLookahead()
{
    const auto play = [](bool lookahead, int& latency) {
        auto p = makePerformer();
        basstra::BasstraControls controls;
        controls.lookahead = lookahead;
        p->setControls(controls);
        latency = p->latencySamples();
        // The C on the A string's 3rd fret.
        p->noteOn(0, 36, 100);
        return render(*p, 0.4);
    };
    int off = 0, on = 0;
    const auto plain = play(false, off), ahead = play(true, on);
    // Both carry the output limiter's look-ahead; the lookahead adds its 50 ms.
    const int limiterDelay = protocodus::OutputStage<1>::DelayFor(rate);
    check(off == limiterDelay && on - off == static_cast<int>(BasstraPerformer::lookaheadSeconds * rate),
          "the lookahead reports its 50 ms as latency, and only the limiter's without it");
    const auto onset = [](const std::vector<float>& x) {
        float peak = 0.0f;
        for (float v : x)
            peak = std::max(peak, std::abs(v));
        size_t i = 0;
        while (std::abs(x[i]) < 0.3f * peak)
            ++i;
        return std::make_pair(static_cast<int>(i), peak);
    };
    const auto [plainOnset, plainPeak] = onset(plain);
    const auto [aheadOnset, aheadPeak] = onset(ahead);
    std::printf("lookahead: attack %d samples later, peak %.1f dB against without\n",
                aheadOnset - plainOnset, 20.0 * std::log10(aheadPeak / plainPeak));
    check(std::abs(aheadOnset - plainOnset - (on - off)) < static_cast<int>(0.002 * rate),
          "the pluck lands the latency later");
    float before = 0.0f;
    for (int i = 0; i < aheadOnset - static_cast<int>(0.003 * rate); ++i)
        before = std::max(before, std::abs(ahead[static_cast<size_t>(i)]));
    const double tick = 20.0 * std::log10(before / aheadPeak + 1e-30);
    std::printf("the finger's tick before the pluck: %.1f dB under the note\n", -tick);
    // The guitar's recorded fret ticks stand 35 to 52 dB under their notes
    // (BasstraPerformer.cpp); no recording of the bass's isolates them.
    check(tick > -80.0 && tick < -25.0, "the finger reaches its fret audibly but quietly before the pluck");
    float plainBefore = 0.0f;
    for (int i = 0; i < plainOnset - static_cast<int>(0.003 * rate); ++i)
        plainBefore = std::max(plainBefore, std::abs(plain[static_cast<size_t>(i)]));
    check(plainBefore < 1e-6f, "without the lookahead nothing sounds before the pluck");
}

// The fretting hand's scatter: with the lookahead on, the finger reaches its
// fret before each pluck, the first time after a reset as the controls put
// it and every time after at a speed of its own, so the ticks before the
// notes spread about as the guitar's recorded player's do (6.2 dB,
// BasstraPerformer.cpp).
void testFrettingHandScatter()
{
    basstra::BasstraControls controls;
    controls.lookahead = true;
    // The C on the A string's 3rd fret, plucked, and let go.
    const auto play = [](BasstraPerformer& p) {
        p.noteOn(0, 36, 90);
        const auto y = render(p, 0.4);
        p.noteOff(0, 36);
        render(p, 0.3);
        // The steepest step before the pluck: the tick's sharp edge.
        const int pluck = p.latencySamples();
        double tick = 0.0;
        for (int i = pluck - static_cast<int>(0.045 * rate); i < pluck - static_cast<int>(0.003 * rate); ++i)
            tick = std::max(tick, std::abs(static_cast<double>(y[static_cast<size_t>(i)])
                                           - y[static_cast<size_t>(i - 1)]));
        return 20.0 * std::log10(tick + 1e-30);
    };
    auto fresh = makePerformer();
    fresh->setControls(controls);
    const double first = play(*fresh);
    auto p = makePerformer();
    p->setControls(controls);
    std::vector<double> ticks;
    for (int k = 0; k < 24; ++k)
        ticks.push_back(play(*p));
    check(ticks[0] == first, "the first landing after a reset is as the controls put it");
    double mean = 0.0, spread = 0.0;
    for (size_t k = 1; k < ticks.size(); ++k)
        mean += ticks[k] / static_cast<double>(ticks.size() - 1);
    for (size_t k = 1; k < ticks.size(); ++k)
        spread += (ticks[k] - mean) * (ticks[k] - mean) / static_cast<double>(ticks.size() - 2);
    spread = std::sqrt(spread);
    std::printf("the fretting finger's ticks over %zu landings: SD %.1f dB\n", ticks.size() - 1, spread);
    check(spread > 3.0 && spread < 9.0, "every landing ticks at its own level");
}

// Release noise: the fingertip brushing off a string as a note is released,
// scaled by BasstraControls::releaseNoise from 0 (silent) to 1 (full).
void testReleaseNoise()
{
    const auto releaseEnergy = [](double amount) {
        auto p = makePerformer();
        basstra::BasstraControls controls;
        controls.releaseNoise = amount;
        p->setControls(controls);
        // Play a high fretted note, let it decay under the palm until quiet,
        // then release the key to isolate the finger-lift release brush. A
        // bass string under the palm still stands at -57 dB a second on, over
        // the brush; two seconds take it to -66.
        p->modWheel(1.0);
        p->noteOn(0, 55, 10, 3);
        render(*p, 2.0);
        p->modWheel(0.0);
        render(*p, 0.1);
        p->noteOff(0, 55);
        const auto y = render(*p, 0.05);
        return decibels(energy(y, 0.0, 0.03));
    };
    const double silent = releaseEnergy(0.0), half = releaseEnergy(0.5), full = releaseEnergy(1.0);
    std::printf("release noise (0, 0.5, 1.0): %.1f, %.1f, %.1f dB\n", silent, half, full);
    check(half > silent + 4.5 && full > half + 4.5 && full > silent + 9.5,
          "releaseNoise scales the finger-lift release brush from silent to full");
}

// Bend, Slide in, Vibrato and Half bend (5 to 8): a bend is struck a whole
// tone low on the note's string and pushed up to it; a slide in starts three
// frets low and lands on the note's fret; the Vibrato key rocks a fretted
// note.
void testGestureKeys()
{
    const auto cents = [](double hz, double want) { return 1200.0 * std::log2(hz / want); };
    const auto open = [](const BasstraPerformer& p, int s) {
        return tunedHz(s) * std::sqrt(p.engine().bridge().tensionRatio(s));
    };

    auto p = makePerformer();
    p->noteOn(0, bendKey, 1);
    check(p->articulation() == Articulation::bend, "5 latches Bend");
    p->noteOn(0, 50, 100);
    render(*p, 0.002);
    int s = stringOf(*p, 50);
    check(s >= 0 && p->stringFret(s) == 50 - 2 - openNote[s], "a bend is struck two frets low");
    if (s >= 0)
    {
        const double low = open(*p, s) * fretRatio(s, 50 - 2 - openNote[s]);
        std::printf("bend: struck %+.1f cents from two frets low\n", cents(p->engine().fundamentalHz(s), low));
        check(std::abs(cents(p->engine().fundamentalHz(s), low)) < 5.0, "a bend starts a whole tone below the note");
        render(*p, 0.6);
        const double high = low * std::pow(2.0, 2.0 / 12.0);
        std::printf("bend: reaches %+.1f cents from the note\n", cents(p->engine().fundamentalHz(s), high));
        check(std::abs(cents(p->engine().fundamentalHz(s), high)) < 5.0, "a bend reaches the note");
    }

    auto q = makePerformer();
    q->noteOn(0, slideInKey, 1);
    check(q->articulation() == Articulation::slideIn, "6 latches Slide in");
    q->noteOn(0, 51, 100);
    render(*q, 0.005);
    s = stringOf(*q, 51);
    check(s >= 0 && q->stringFret(s) == 51 - 3 - openNote[s], "a slide in starts three frets low");
    render(*q, 0.5);
    check(s >= 0 && q->stringFret(s) == 51 - openNote[s]
              && std::abs(q->engine().fundamentalHz(s) / (open(*q, s) * fretRatio(s, 51 - openNote[s])) - 1.0)
                  < 1e-9,
          "a slide in lands on the note in tune");

    // An open string's note has nowhere below to come from: it plays plain.
    auto r = makePerformer();
    r->noteOn(0, bendKey, 1);
    r->noteOn(0, 28, 100);
    render(*r, 0.3);
    check(r->stringNote(0) == 28 && r->stringFret(0) == 0, "a bend below the E plays it plain");
    // A note whose shift lands on an open string comes up from its first fret.
    auto u = makePerformer();
    u->noteOn(0, slideInKey, 1);
    u->noteOn(0, 46, 100);
    render(*u, 0.005);
    s = stringOf(*u, 46);
    check(s >= 0 && u->stringFret(s) >= 1 && u->stringFret(s) < 46 - openNote[s],
          "a slide in never starts from the open string");

    const auto rocked = [](int k) {
        auto v = makePerformer();
        v->noteOn(0, k, 1);
        v->noteOn(0, 47, 90);
        return render(*v, 0.6);
    };
    check(rocked(vibratoKey) != rocked(sustainKey), "the Vibrato key rocks a fretted note");
    auto v = makePerformer();
    v->noteOn(0, vibratoKey, 1);
    check(v->articulation() == Articulation::vibrato, "7 latches Vibrato");
    v->noteOn(0, halfBendKey, 1);
    check(v->articulation() == Articulation::halfBend, "8 latches Half bend");
    v->noteOn(0, 50, 100);
    render(*v, 0.002);
    s = stringOf(*v, 50);
    check(s >= 0 && v->stringFret(s) == 50 - 1 - openNote[s], "a half bend is struck a fret low");
    if (s >= 0)
    {
        const double low = open(*v, s) * fretRatio(s, 50 - 1 - openNote[s]);
        render(*v, 0.6);
        check(std::abs(cents(v->engine().fundamentalHz(s), low * std::pow(2.0, 1.0 / 12.0))) < 5.0,
              "a half bend reaches the note");
    }
    v->noteOn(0, sustainKey, 1);
    check(v->articulation() == Articulation::sustain, "0 takes the articulations back");
}

void testLookaheadAndEventInvariants()
{
    // 1. After a chord is released, every string falls silent within 2.5 s
    // without a residual DC offset.
    {
        auto p = makePerformer();
        for (int n : {28, 35, 40, 45})
            p->noteOn(0, n, 110);
        render(*p, 0.5);
        for (int n : {28, 35, 40, 45})
            p->noteOff(0, n);
        render(*p, 2.3);
        const auto tail = render(*p, 0.2);
        bool anySounding = false;
        for (int s = 0; s < strings; ++s)
            anySounding = anySounding || p->engine().isSounding(s);
        double mean = 0.0;
        for (float v : tail)
            mean += v / static_cast<double>(tail.size());
        check(!anySounding && std::abs(mean) < 1e-8,
              "released strings fall completely silent within 2.5 s without a DC tail");
    }

    // 2. Lookahead chord assignment does not depend on MIDI note arrival order.
    {
        const auto playChord = [](bool reverseOrder) {
            auto p = makePerformer();
            basstra::BasstraControls controls;
            controls.lookahead = true;
            p->setControls(controls);
            const int chord[] = {36, 43, 48};
            if (reverseOrder)
                for (int i = 2; i >= 0; --i)
                    p->noteOn(0, chord[i], 95);
            else
                for (int i = 0; i < 3; ++i)
                    p->noteOn(0, chord[i], 95);
            return render(*p, 0.15);
        };
        check(playChord(false) == playChord(true),
              "lookahead prepares and strikes a chord identically regardless of MIDI note order");
    }

    // 3. The lookahead honours gesture keyswitches: Bend does not pre-press
    // the unbent target fret; Vibrato does pre-press the fret before the pluck.
    {
        basstra::BasstraControls controls;
        controls.lookahead = true;
        auto bend = makePerformer();
        bend->setControls(controls);
        bend->noteOn(0, bendKey, 1);
        bend->noteOn(0, 50, 100);
        const auto bendOut = render(*bend, 0.045); // before the 50 ms latency expires
        float bendPrePick = 0.0f;
        for (float v : bendOut)
            bendPrePick = std::max(bendPrePick, std::abs(v));
        check(bendPrePick < 1e-6f, "a queued Bend gesture does not pre-press the unbent fret");

        auto vibrato = makePerformer();
        vibrato->setControls(controls);
        vibrato->noteOn(0, vibratoKey, 1);
        vibrato->noteOn(0, 36, 100);
        const auto vibOut = render(*vibrato, 0.045);
        float vibPrePick = 0.0f;
        for (float v : vibOut)
            vibPrePick = std::max(vibPrePick, std::abs(v));
        check(vibPrePick > 1e-5f, "a queued Vibrato gesture pre-presses the fret during lookahead");
    }

    // 4. Releasing a natural harmonic early (at 80 ms, before its 200 ms node
    // touch lifts) cancels the pending liftTouch so the resting finger damper
    // is not wiped out at 200 ms.
    {
        const auto harmonicTail = [](bool releaseEarly) {
            auto p = makePerformer();
            p->noteOn(0, harmonicKey, 1);
            p->noteOn(0, 55, 110, 3); // the G's 12th-fret harmonic
            render(*p, 0.08);
            if (releaseEarly)
                p->noteOff(0, 55);
            const auto y = render(*p, 0.5); // spans past the touch's lift at 200 ms
            return energy(y, 0.3, 0.2);
        };
        check(harmonicTail(true) < 1e-4 * harmonicTail(false),
              "releasing a harmonic early cancels its pending liftTouch");
    }

    // 5. Plucking a second fretted note while another fretted string is mid-
    // vibrato eases the held string's pitch smoothly instead of stepping.
    {
        auto p = makePerformer();
        p->channelPressure(1.0);
        p->noteOn(0, 38, 90, 1); // the A's 5th fret
        render(*p, 0.18);        // well into the first vibrato cycle
        const double beforeHz = p->engine().fundamentalHz(1);
        p->noteOn(0, 50, 90, 3); // the G's 7th fret
        render(*p, static_cast<double>(BasstraEngine::controlPeriod) / rate);
        const double stepCents = std::abs(1200.0 * std::log2(p->engine().fundamentalHz(1) / beforeHz));
        check(stepCents < 5.0, "plucking a new fretted string does not snap a held string's vibrato pitch");
    }

    // 6. The output limiter holds the hardest +12 dB chord at its -0.5 dBFS
    // ceiling and lets it up to it.
    {
        basstra::BasstraControls controls;
        controls.outputDecibels = 12.0;
        auto chord = makePerformer();
        chord->setControls(controls);
        for (int n : {28, 35, 40, 45})
            chord->noteOn(0, n, 127);
        const auto out = render(*chord, 0.4);
        float peak = 0.0f;
        for (float v : out)
            peak = std::max(peak, std::abs(v));
        std::printf("+12 dB chord at velocity 127: peak %.2f V of %.2f V full scale\n", static_cast<double>(peak),
                    BasstraPerformer::voltsAtFullScale);
        check(peak <= ceilingVolts, "the limiter keeps +12 dB chords at -0.5 dBFS");
        check(peak > 0.94f * static_cast<float>(BasstraPerformer::voltsAtFullScale),
              "and lets them up to it, past the shared limiter's own -1.5 dBFS");
    }

    // 7. The pick's gauge (BasstraControls::pick) shapes its stiffness and
    // the grip's slide: a heavy pick gives the wound E a brighter 2.3 to 3.7
    // kHz attack than a thin one.
    {
        const auto attackTop = [](double gauge) {
            auto p = makePerformer();
            basstra::BasstraControls controls;
            controls.pick = gauge;
            p->setControls(controls);
            p->noteOn(0, pickDownKey, 1);
            p->noteOn(0, 28, 100);
            const auto y = render(*p, 0.05);
            const double f0 = BassString::construction(0).openHz;
            double high = 0.0;
            for (double f = std::ceil(2300.0 / f0) * f0; f <= 3700.0; f += f0)
                high += std::pow(10.0, 0.1 * level(y, 0.002, 0.025, f));
            return 10.0 * std::log10(high) - level(y, 0.002, 0.025, 2.0 * f0);
        };
        const double thin = attackTop(0.0), medium = attackTop(0.5), heavy = attackTop(1.0);
        std::printf("pick gauge on the open E (2.3-3.7 kHz against its 2nd partial): thin %.1f, medium %.1f, "
                    "heavy %.1f dB\n", thin, medium, heavy);
        check(heavy > medium + 1.0 && medium > thin + 1.0,
              "a heavier pick brightens the wound string's attack");
    }

    // 8. Where the fingers pluck (BasstraControls::pickMetres): near the
    // bridge the comb and the stiffer boundary give a far brighter attack
    // than over the neck.
    {
        const auto brightness = [](double metres) {
            auto p = makePerformer();
            basstra::BasstraControls controls;
            controls.pickMetres = metres;
            p->setControls(controls);
            p->noteOn(0, 38, 100, 2);
            const auto y = render(*p, 0.06);
            const double f0 = BassString::construction(2).openHz;
            double high = 0.0;
            for (int n = 10; n <= 20; ++n)
                high += std::pow(10.0, 0.1 * level(y, 0.002, 0.03, n * f0));
            return 10.0 * std::log10(high) - level(y, 0.002, 0.03, f0);
        };
        const double bridge = brightness(0.040), neck = brightness(0.250);
        std::printf("plucked on the open D (10th to 20th partials against f0): by the bridge %.1f dB, "
                    "over the neck %.1f dB\n", bridge, neck);
        check(bridge > neck + 4.0, "plucking by the bridge gives a brighter attack than over the neck");
    }

    // 9. A legato pull-off hooks the string along the board, where a
    // hammer-on strikes it toward the board.
    {
        auto p = makePerformer();
        p->noteOn(0, legatoKey, 1);
        p->noteOn(0, 50, 100, 3); // the G's 7th fret
        render(*p, 0.08);
        p->noteOn(0, 52, 100, 3); // hammer to the 9th
        render(*p, 0.02);
        const bool hammerOpposed = p->engine().planesOpposed(3);
        render(*p, 0.06);
        p->noteOn(0, 50, 100, 3); // pull off back to the 7th
        render(*p, 0.02);
        check(!hammerOpposed && p->engine().planesOpposed(3),
              "a hammer-on strikes toward the board while a pull-off hooks along it");
    }
}

// A sequencer's back-to-back notes: the old key lets go in the same frame the
// new one goes down, in either order, or a moment before it. The move starts
// from the fret the finger was on, not from the nut.
void testBackToBackLegato()
{
    for (int order = 0; order < 3; ++order)
    {
        const auto move = [order](BasstraPerformer& p, int from, int to) {
            if (order == 0)
            {
                p.noteOn(0, to, 100, 3);
                p.noteOff(0, from);
            }
            else
            {
                p.noteOff(0, from);
                if (order == 2)
                    render(p, 0.03);
                p.noteOn(0, to, 100, 3);
            }
        };
        auto p = makePerformer();
        p->noteOn(0, legatoKey, 1);
        p->noteOn(0, 50, 100, 3); // the G's 7th fret
        render(*p, 0.08);
        move(*p, 50, 52); // hammer to the 9th
        render(*p, 0.02);
        const bool hammerOpposed = p->engine().planesOpposed(3);
        render(*p, 0.06);
        move(*p, 52, 50); // pull back to the 7th
        render(*p, 0.004);
        check(p->engine().isRubbing(3), "a deliberate pull-off brushes even when the previous key lifted first");
        render(*p, 0.016);
        check(p->stringNote(3) == 50 && !hammerOpposed && p->engine().planesOpposed(3),
              "a back-to-back pull-off hooks the string from the fret it leaves");

        auto q = makePerformer();
        q->noteOn(0, slideKey, 1);
        q->noteOn(0, 50, 100, 3);
        render(*q, 0.08);
        const double start = q->engine().fundamentalHz(3);
        move(*q, 50, 55);
        double lowest = start;
        for (int i = 0; i < 100; ++i)
        {
            render(*q, 0.004);
            lowest = std::min(lowest, q->engine().fundamentalHz(3));
        }
        check(q->stringNote(3) == 55 && lowest > 0.999 * start,
              "a back-to-back slide goes up from its own fret, never back to the nut");
    }
}

// 18 to 21, held, solo the E to the G: notes go to a soloed string first, to
// the others only when no soloed string can take them.
void testSoloStrings()
{
    {
        auto p = makePerformer();
        p->noteOn(0, soloKey(0), 1);
        p->noteOn(0, 43, 100);
        render(*p, 0.05);
        check(p->soloStrings() == 1 && stringOf(*p, 43) == 0 && p->stringFret(0) == 15,
              "a soloed string takes a note another string would play open");
    }
    {
        auto p = makePerformer();
        p->noteOn(0, soloKey(3), 1);
        p->noteOn(0, 28, 100);
        render(*p, 0.05);
        check(stringOf(*p, 28) == 0, "a note below the soloed string's range plays on another");
    }
    {
        auto p = makePerformer();
        p->noteOn(0, soloKey(3), 1);
        p->noteOn(0, 48, 100);
        render(*p, 0.05);
        p->noteOn(0, 52, 100); // overlapping keys: the line stays on the G
        render(*p, 0.05);
        check(stringOf(*p, 52) == 3 && stringOf(*p, 48) < 0,
              "an overlapping note re-frets the soloed string its line is on");
    }
    {
        auto p = makePerformer();
        p->noteOn(0, soloKey(2), 1); // the D and the G
        p->noteOn(0, soloKey(3), 1);
        p->noteOn(0, 45, 100);
        p->noteOn(0, 48, 100);
        p->noteOn(0, 52, 100);
        render(*p, 0.1);
        const int a = stringOf(*p, 45), b = stringOf(*p, 48), c = stringOf(*p, 52);
        const int onSolo = (a >= 2) + (b >= 2) + (c >= 2);
        check(a >= 0 && b >= 0 && c >= 0 && onSolo == 2,
              "a chord fills the soloed strings and the rest plays on the others");
    }
    {
        // Not latching: a solo lasts while its key is held; 17 and 22 are
        // no solo keys.
        auto p = makePerformer();
        p->noteOn(0, soloKey(0), 1);
        p->noteOn(0, soloKey(1), 1);
        render(*p, 0.01);
        const bool both = p->soloStrings() == 3;
        p->noteOff(0, soloKey(0));
        render(*p, 0.01);
        const bool oneLeft = p->soloStrings() == 2;
        p->noteOff(0, soloKey(1));
        render(*p, 0.01);
        const bool released = p->soloStrings() == 0;
        p->noteOn(0, soloKey(0), 1);
        p->noteOn(0, soloKey(0), 1); // pressed again while held: still soloed
        render(*p, 0.01);
        const bool notToggled = p->soloStrings() == 1;
        p->noteOff(0, soloKey(0));
        p->noteOn(0, soloKey(2), 1);
        p->noteOn(0, 17, 1);
        p->noteOn(0, 22, 1);
        render(*p, 0.01);
        const bool othersIgnored = p->soloStrings() == 4;
        p->noteOff(0, 22);
        p->noteOff(0, 17);
        p->noteOff(0, soloKey(2));
        render(*p, 0.01);
        check(both && oneLeft && released && notToggled && othersIgnored && p->soloStrings() == 0,
              "a solo key solos its string only while held, and 17 and 22 do nothing");
        p->noteOn(0, 43, 100); // after the solo keys let go, the note plays where it would
        render(*p, 0.05);
        check(stringOf(*p, 43) == 3, "a released solo no longer steers notes");
    }
    {
        // Hammer-on: the line on the soloed string goes on, though a newer
        // line rings on another string.
        auto p = makePerformer();
        p->noteOn(0, soloKey(2), 1);
        p->noteOn(0, legatoKey, 1);
        p->noteOn(0, 45, 100); // the D's 7th fret
        render(*p, 0.05);
        p->noteOn(0, 48, 100, 3); // the G's 5th fret, asked for
        render(*p, 0.05);
        p->noteOn(0, 47, 100); // hammer on the D, not the newer G
        render(*p, 0.02);
        check(stringOf(*p, 47) == 2, "legato continues the soloed string's line first");
    }
    {
        // Read ahead: the lookahead's fretting hand sees a solo key sent
        // with the notes.
        auto p = makePerformer();
        auto c = p->controls();
        c.lookahead = true;
        p->setControls(c);
        p->noteOn(0, soloKey(0), 1);
        p->noteOn(0, 43, 100);
        render(*p, 0.15);
        check(stringOf(*p, 43) == 0, "the lookahead plays a soloed note where the solo puts it");
    }
}

void testLife()
{
    const auto setup = [](double life) {
        auto p = makePerformer();
        auto c = p->controls();
        c.life = life;
        p->setControls(c);
        return p;
    };
    auto dry = setup(-0.5), wet = setup(2.0);
    check(dry->controls().life == 0.0 && wet->controls().life == 1.0
              && !(dry->controls() == wet->controls())
              && basstra::BasstraControls {}.life == basstra::BasstraControls::lifeDefault,
          "Life is normalized, defaults to its default and participates in the controls snapshot");
    const auto idle = render(*wet, 0.1);
    check(std::all_of(idle.begin(), idle.end(), [](float x) { return x == 0.0f; }),
          "the moving hands are silent at rest");

    // The force of a fretted attack stretches its own string, more as Life
    // rises over its default, where the first stroke takes none. A lighter
    // stroke or a lower setting reduces the rise; the finger then settles.
    // Life 0.725 is Player noise 0.45 before 3.4.0 (0.5 + 0.5 x 0.45).
    const auto excessCents = [&](int string, int fret, int velocity, double amount, bool harmonic) {
        auto a = setup(basstra::BasstraControls::lifeDefault), b = setup(amount);
        if (harmonic)
        {
            a->noteOn(0, harmonicKey, 90);
            b->noteOn(0, harmonicKey, 90);
        }
        a->noteOn(0, openNote[string] + fret, velocity, string);
        b->noteOn(0, openNote[string] + fret, velocity, string);
        std::array<double, 2> cents {};
        const double duration[] = {0.007, 0.105};
        for (size_t i = 0; i < cents.size(); ++i)
        {
            render(*a, duration[i]);
            render(*b, duration[i]);
            cents[i] = 1200.0 * std::log2(b->engine().fundamentalHz(string) / a->engine().fundamentalHz(string));
        }
        return cents;
    };
    const double moderate = 0.725;
    const auto soft = excessCents(0, 5, 45, moderate, false);
    const auto hard = excessCents(0, 5, 119, moderate, false);
    const auto full = excessCents(0, 5, 127, 1.0, false);
    const auto open = excessCents(0, 0, 119, 1.0, false);
    const auto harmonic = excessCents(0, 12, 119, 1.0, true);
    std::printf("Life's fret pressure at 7 ms: soft %.2f, firm %.2f cents (0.725); full %.2f; settled %.4f\n",
                soft[0], hard[0], full[0], full[1]);
    check(soft[0] > 0.0 && soft[0] < hard[0] && hard[0] < full[0] && full[0] < 9.0
              && std::abs(full[1]) < 0.001 && open[0] == 0.0 && harmonic[0] == 0.0,
          "fretting force produces a small, bounded and relaxing rise only on stopped notes");

    const auto phrase = [&](double amount, int block) {
        auto player = setup(amount);
        auto controls = player->controls();
        controls.lookahead = true;
        player->setControls(controls);
        std::vector<float> signal;
        for (int note : {31, 35, 33, 36})
        {
            player->noteOn(0, note, 95, 0);
            auto hit = render(*player, 0.12, block);
            player->noteOff(0, note);
            auto lift = render(*player, 0.085, block);
            signal.insert(signal.end(), hit.begin(), hit.end());
            signal.insert(signal.end(), lift.begin(), lift.end());
        }
        return signal;
    };
    const auto a = phrase(basstra::BasstraControls::lifeDefault, 97);
    const auto b = phrase(moderate, 97);
    check(b == phrase(moderate, 251), "plucking and fretting gestures are deterministic across host block sizes");
    double difference = 0.0, sum = 0.0;
    for (size_t i = 0; i < a.size(); ++i)
    {
        difference += (a[i] - b[i]) * (a[i] - b[i]);
        sum += a[i] * a[i];
    }
    const double relative = decibels(difference / sum);
    std::printf("Life on a phrase on the E at 0.725: difference %.1f dB relative to its default\n", relative);
    check(std::isfinite(relative) && relative > -38.0,
          "Life audibly changes a played phrase at a moderate setting");
}

// What a reset forgets and what it keeps. It starts the sound and the held
// keys again: a solo key whose note-off then never comes must not leave its
// string soloed. What a keyswitch latched stays latched, the pick as much as
// the articulation.
void testResetForgetsHeldKeys()
{
    auto p = makePerformer();
    p->noteOn(0, soloKey(0), 100);
    p->noteOn(0, deadKey, 100);
    p->noteOn(0, pickDownKey, 100);
    p->reset();
    check(p->soloStrings() == 0, "a reset lets go of a held solo key");
    check(p->articulation() == Articulation::deadNote && p->stroke() == BasstraPerformer::Stroke::down
              && !p->isFingerPlucking(),
          "a reset keeps every latched keyswitch, the pick included");
    p->noteOn(0, soloKey(2), 100);
    p->noteOn(0, BasstraPerformer::popKey, 100);
    p->noteOn(0, dampKey, 100);
    p->allNotesOff();
    check(p->soloStrings() == 0 && !p->isPopping() && !p->isDamping(),
          "all notes off lets go of solo, Pop and Damp");
    check(p->articulation() == Articulation::deadNote && p->stroke() == BasstraPerformer::Stroke::down
              && !p->isFingerPlucking(),
          "all notes off keeps the latched articulation and pick");
}

// A small residual bend can fall inside the string filter redesign
// tolerance. The same part after reset must start on an unbent string.
void testVibratoReset()
{
    auto p = makePerformer();
    const auto take = [&](int note) {
        p->reset();
        p->noteOn(0, vibratoKey, 127);
        p->noteOn(0, pickDownKey, 127);
        p->noteOn(0, note, 105);
        render(*p, 0.020);
        p->noteOff(0, note);
        render(*p, 0.010);
        p->noteOn(0, note + 4, 94);
        p->noteOn(0, note + 9, 93);
        auto audio = render(*p, 0.070);
        p->noteOff(0, note + 4);
        p->noteOff(0, note + 9);
        render(*p, 0.040);
        return audio;
    };
    for (int note : {28, 29, 34, 36, 41, 47, 50})
    {
        const auto first = take(note);
        check(first == take(note), "a reset after vibrato starts the next take in tune");
    }
}

void testStopAndRestart()
{
    auto p = makePerformer();
    // Within 30 ms, strokes on different strings normally make a chord
    // and gain 120 ms of grace on release. The stop breaks that chord.
    p->noteOn(0, 46, 90, 3);
    render(*p, 0.010);
    p->allNotesOff();
    p->noteOn(0, 31, 90, 0);
    render(*p, 0.017);
    check(p->stringNote(0) == 31 && !p->lastStrokeWasRake(), "no rake across a stop");
    p->noteOff(0, 31);
    check(p->stringNote(0) == -1, "no chord grace across a stop");

    for (bool ahead : {false, true})
    {
        auto c = p->controls();
        c.lookahead = ahead;
        p->setControls(c);
        p->reset();
        const double delay = ahead ? BasstraPerformer::lookaheadSeconds : 0.0;
        p->noteOn(0, slideKey, 1);
        p->noteOn(0, 31, 90, 0);
        render(*p, delay + 0.12);
        p->allNotesOff();
        p->noteOn(0, 36, 90, 0);
        render(*p, delay + 0.010);
        check(p->articulation() == Articulation::slide && p->stringFret(0) == 8,
              "after a stop even a ringing slide starts a fresh phrase");
    }

    p->reset();
    auto c = p->controls();
    c.lookahead = true;
    p->setControls(c);
    p->noteOn(0, sustainKey, 1);
    p->noteOn(0, 31, 90, 0);
    render(*p, BasstraPerformer::lookaheadSeconds - 0.008);
    check(p->stringFret(0) == 3 && p->stringNote(0) == -1, "lookahead presses before the pick");
    p->allNotesOff();
    render(*p, 0.20);
    check(p->stringFret(0) == 0 && p->stringNote(0) == -1
              && std::abs(p->engine().fundamentalHz(0) / tunedHz(0) - 1.0) < 0.001,
          "a stop cancels the queued pick and lifts the prepared fret");
}

// The frequency in `x` that answers strongest within 120 cents of `wanted`,
// in cents from it, read over 0.1 to 0.4 s.
double centsFrom(const std::vector<float>& x, double fs, double wanted)
{
    const auto a = static_cast<size_t>(0.1 * fs), b = static_cast<size_t>(0.4 * fs);
    double best = -1.0, at = 0.0;
    for (int c = -120; c <= 120; ++c)
    {
        const double w = 2.0 * pi * wanted * std::pow(2.0, c / 1200.0) / fs;
        std::complex<double> sum;
        for (size_t i = a; i < b; ++i)
        {
            const double window = 0.5
                - 0.5 * std::cos(2.0 * pi * static_cast<double>(i - a) / static_cast<double>(b - a));
            sum += window * x[i] * std::polar(1.0, -w * static_cast<double>(i - a));
        }
        if (std::norm(sum) > best)
        {
            best = std::norm(sum);
            at = c;
        }
    }
    return at;
}

// Every key from 23 to 63 sounds at its own pitch, those under the E's on
// the E slackened to them; every key above the compass, and every reserved
// keyswitch, sounds nothing. A note under 40 is read at its second partial,
// which 0.3 s places closer than its fundamental and the string's stiffness
// barely moves.
void testEveryKey()
{
    for (const double fs : {44100.0, 48000.0, 96000.0})
        for (int note = BasstraPerformer::lowestKey; note <= BasstraPerformer::highestKey; ++note)
        {
            auto p = std::make_unique<BasstraPerformer>();
            p->prepare(fs);
            p->noteOn(0, note, 100);
            std::vector<float> x(static_cast<size_t>(0.4 * fs));
            p->render(x.data(), static_cast<int>(x.size()));
            float peak = 0.0f;
            for (const float v : x)
                peak = std::max(peak, std::abs(v));
            const int partial = note < 40 ? 2 : 1;
            const double cents = centsFrom(x, fs, partial * hzOf(note));
            if (peak < 0.02f || std::abs(cents) > 25.0)
            {
                std::printf("key %d at %.0f Hz: peak %.4f, %+.0f cents\n", note, fs,
                            static_cast<double>(peak), cents);
                check(false, "every key of the compass sounds at its own pitch");
            }
        }
    bool silent = true;
    std::vector<int> keys(std::begin(reservedKeys), std::end(reservedKeys));
    for (int note = BasstraPerformer::highestKey + 1; note < 128; ++note)
        keys.push_back(note);
    for (const int note : keys)
    {
        auto p = makePerformer();
        p->noteOn(0, note, 100);
        const auto x = render(*p, 0.2);
        silent = silent && std::all_of(x.begin(), x.end(), [](float v) { return v == 0.0f; });
    }
    check(silent, "keys above the compass and the reserved keyswitches sound nothing");
}

// A host's master tune moves every string alike and leaves 0 untouched.
void testMasterTune()
{
    const auto play = [](int note, double cents, bool midway) {
        auto p = makePerformer();
        if (!midway)
            p->setMasterTune(cents);
        p->noteOn(0, note, 100);
        if (midway)
        {
            std::vector<float> lead(2400);
            p->render(lead.data(), 2400);
            p->setMasterTune(cents);
        }
        std::vector<float> x(static_cast<size_t>(0.5 * rate));
        p->render(x.data(), static_cast<int>(x.size()));
        return x;
    };
    for (const int note : {28, 38, 55})
    {
        const double wanted = (note < 40 ? 2.0 : 1.0) * hzOf(note);
        const auto plain = play(note, 0.0, false);
        const double base = centsFrom(plain, rate, wanted);
        for (const double tune : {-50.0, 50.0})
            for (const bool midway : {false, true})
                check(std::abs(centsFrom(play(note, tune, midway), rate, wanted) - base - tune) < 6.0,
                      "the master tune moves a string by its cents, struck or ringing");
        auto untouched = makePerformer();
        untouched->noteOn(0, note, 100);
        std::vector<float> x(plain.size());
        untouched->render(x.data(), static_cast<int>(x.size()));
        check(x == plain, "a master tune of 0 is bit-identical");
    }
}

void testRubStopsOnInterrupt()
{
    const auto setup = [] {
        auto p = makePerformer();
        auto c = p->controls();
        c.releaseNoise = 1.0;
        p->setControls(c);
        return p;
    };
    const auto drainAndCheck = [](BasstraPerformer& p, const char* label) {
        render(p, 0.01);
        check(!p.engine().isRubbing(0), label);
        p.allNotesOff();
        render(p, 1.0);
        check(!p.engine().isRubbing(0) && !p.engine().isDriven(0), label);
    };
    {
        auto p = setup();
        p->noteOn(0, 33, 100, 0);
        render(*p, 0.03);
        p->noteOff(0, 33);
        render(*p, 0.002);
        p->noteOn(0, 35, 100, 0);
        drainAndCheck(*p, "plucking again mid-release does not leave rub active");
    }
    {
        auto p = setup();
        p->noteOn(0, 33, 100, 0);
        render(*p, 0.03);
        p->noteOff(0, 33);
        render(*p, 0.002);
        p->noteOn(0, harmonicKey, 1);
        p->noteOn(0, 35, 100, 0);
        drainAndCheck(*p, "playing a harmonic mid-release stops rub");
    }
    {
        auto p = setup();
        p->noteOn(0, 33, 100, 0);
        render(*p, 0.03);
        p->noteOff(0, 33);
        render(*p, 0.002);
        p->noteOn(0, dampKey, 1);
        drainAndCheck(*p, "damping mid-release stops rub");
    }
    {
        auto p = makePerformer();
        auto c = p->controls();
        c.releaseNoise = 0.0;
        p->setControls(c);
        p->noteOn(0, 33, 100, 0);
        render(*p, 0.04);
        p->noteOn(0, slideKey, 1);
        p->noteOn(0, 38, 100);
        render(*p, 0.02);
        check(p->engine().isRubbing(0), "Release noise zero preserves an intentional fretted slide");
        p->allNotesOff();
        drainAndCheck(*p, "allNotesOff mid-slide with releaseNoise=0 stops rub");
    }
}

void testOpenPullOffAndBentLegato()
{
    {
        auto p = makePerformer();
        p->noteOn(0, legatoKey, 1);
        p->noteOn(0, 33, 100, 0); // the E's 5th fret
        render(*p, 0.05);
        p->noteOn(0, 28, 100); // pull off to the open E
        render(*p, 0.05);
        p->channelPressure(1.0);
        p->pitchBend(0, 1.0);
        render(*p, 0.12);
        check(p->stringFret(0) == 0 && p->engine().bridge().bendRatio(0) == 1.0,
              "a pull-off to an open string clears the fretted state and ignores vibrato and the wheel");
    }
    {
        auto p = makePerformer();
        p->noteOn(0, 33, 100, 0);
        render(*p, 0.05);
        p->pitchBend(0, 1.0);
        render(*p, 0.12);
        p->noteOff(0, 33);
        render(*p, 0.01);
        p->noteOn(0, legatoKey, 1);
        p->pitchBend(0, 0.0);
        p->noteOn(0, 35, 100);
        render(*p, 0.06);
        check(p->engine().bridge().bendRatio(0) == 1.0,
              "legato onto a released string that was bent resets the stale bend");
    }
    {
        auto p = makePerformer();
        auto c = p->controls();
        c.releaseNoise = 0.0;
        p->setControls(c);
        p->noteOn(0, 33, 100, 0);
        render(*p, 0.04);
        p->noteOn(0, slideKey, 1); // slide down to the open E
        p->noteOn(0, 28, 100);
        render(*p, 0.30);
        p->channelPressure(1.0);
        render(*p, 0.08);
        check(p->stringFret(0) == 0 && p->engine().bridge().bendRatio(0) == 1.0,
              "sliding down to an open string leaves it unfretted");
    }
    // The string is open as soon as the finger clears the first fret.
    // Probe each control period, including the end of a slowly timed
    // slide while the wheel is still held.
    for (int channel : {0, 1})
    {
        auto p = makePerformer();
        auto c = p->controls();
        c.lookahead = true;
        c.timingSync = true;
        c.articulationTiming = 1.0;
        p->setTempoBpm(40.0);
        p->setControls(c);
        p->noteOn(0, slideKey, 1);
        p->noteOn(channel, 33, 96, 0);
        p->pitchBend(channel, channel == 0 ? 1.0 : 2.0 / 48.0);
        render(*p, 0.18);
        p->noteOff(channel, 33);
        if (channel == 0)
            render(*p, 0.12); // re-pluck at fret five, then slide
        p->noteOn(channel, 28, 96, 0);
        bool bent = false, open = false, clean = true;
        std::array<float, BasstraEngine::controlPeriod> block {};
        constexpr int blocks = static_cast<int>(0.64 * rate) / BasstraEngine::controlPeriod;
        for (int i = 0; i < blocks; ++i)
        {
            p->render(block.data(), static_cast<int>(block.size()));
            if (p->stringNote(0) != 28)
                continue;
            const double pull = p->engine().bridge().bendRatio(0);
            if (p->stringFret(0) > 0)
                bent = bent || pull > 1.1;
            else
            {
                open = true;
                clean = clean && pull == 1.0;
            }
        }
        check(bent && open && clean, "a slide to an open string drops the bend at the first open frame");
    }
}

void testConnectedLookaheadFretNoise()
{
    const auto phrase = [](double releaseNoise, double life, int block) {
        auto p = makePerformer();
        auto c = p->controls();
        c.lookahead = true;
        c.releaseNoise = releaseNoise;
        c.life = life;
        p->setControls(c);
        std::vector<float> out;
        const auto append = [&](const std::vector<float>& chunk) { out.insert(out.end(), chunk.begin(), chunk.end()); };
        p->noteOn(0, soloKey(0), 1);
        p->noteOn(0, 33, 95);
        append(render(*p, 0.10, block));
        p->noteOff(0, 33);
        append(render(*p, 0.025, block)); // a 25 ms gap, under the 35 ms press
        p->noteOn(0, 36, 95);
        append(render(*p, 0.10, block));
        return out;
    };
    const auto a = phrase(0.0, basstra::BasstraControls::lifeDefault, 128);
    const auto b = phrase(1.0, 1.0, 128);
    const auto b2 = phrase(1.0, 1.0, 257);
    double diff = 0.0;
    bool finite = true;
    for (size_t i = 0; i < a.size(); ++i)
    {
        finite = finite && std::isfinite(b[i]);
        const double d = b[i] - a[i];
        diff += d * d;
    }
    check(finite, "a connected lookahead phrase stays finite");
    check(diff > 1e-6 && b == b2,
          "tight lookahead transitions budget shift and press noise deterministically across blocks");
}

void testPickEdgeCases()
{
    for (const int strokeKey : {pickDownKey, pickAlternateKey, fingerKey})
        for (const int note : {62, 63})
        {
            auto p = makePerformer();
            auto c = p->controls();
            c.pickMetres = 0.270;
            p->setControls(c);
            p->noteOn(0, strokeKey, 1);
            p->noteOn(0, note, 100);
            const auto x = render(*p, 0.45);
            float peak = 0.0f;
            bool ok = true;
            for (const float v : x)
            {
                ok = ok && std::isfinite(v);
                peak = std::max(peak, std::abs(v));
            }
            const double cents = centsFrom(x, rate, hzOf(note));
            check(ok && peak > 0.01f && std::abs(cents) < 25.0,
                  "the highest frets plucked past their speaking length's reach stay in tune, pick or fingers");
        }

    const auto playOpen = [](double gauge, bool fingers) {
        auto p = makePerformer();
        auto c = p->controls();
        c.pick = gauge;
        p->setControls(c);
        p->noteOn(0, fingers ? fingerKey : pickDownKey, 1);
        p->noteOn(0, 28, 110, 0);
        return render(*p, 0.08);
    };
    const auto thin = playOpen(0.0, false), heavy = playOpen(1.0, false), fingers = playOpen(1.0, true);
    double thinHeavy = 0.0, pickFingers = 0.0;
    for (size_t i = 0; i < thin.size(); ++i)
    {
        thinHeavy += (thin[i] - heavy[i]) * (thin[i] - heavy[i]);
        pickFingers += (heavy[i] - fingers[i]) * (heavy[i] - fingers[i]);
    }
    check(thinHeavy > 1e-4 && pickFingers > 1e-4, "the pick's gauge and the fingers shape the attack distinctly");
    check(playOpen(0.0, true) == fingers, "the pick's gauge leaves the fingers alone");
}

double rmsDiff(const std::vector<float>& a, const std::vector<float>& b)
{
    const size_t n = std::min(a.size(), b.size());
    double s = 0.0;
    for (size_t i = 0; i < n; ++i)
    {
        const double d = static_cast<double>(a[i]) - static_cast<double>(b[i]);
        s += d * d;
    }
    return std::sqrt(s / static_cast<double>(n));
}

void testAllControlsAndKeyswitchesHaveSoundImpact()
{
    const auto renderControls = [](const basstra::BasstraControls& c, bool chord = false, bool pick = false) {
        auto p = makePerformer();
        p->setControls(c);
        if (pick)
            p->noteOn(0, pickDownKey, 1);
        p->noteOn(0, 33, 100);
        if (chord)
        {
            p->noteOn(0, 40, 100);
            p->noteOn(0, 45, 100);
        }
        auto x = render(*p, 0.06);
        p->noteOff(0, 33);
        const auto tail = render(*p, 0.08);
        x.insert(x.end(), tail.begin(), tail.end());
        return x;
    };

    const basstra::BasstraControls base;
    const auto with = [&](auto change) {
        auto c = base;
        change(c);
        return c;
    };
    check(rmsDiff(renderControls(base), renderControls(with([](auto& c) { c.circuit.volume = 0.3; }))) > 1e-3,
          "volume has audible impact");
    check(rmsDiff(renderControls(base), renderControls(with([](auto& c) { c.circuit.tone = 0.0; }))) > 1e-3,
          "tone has audible impact");
    check(rmsDiff(renderControls(base), renderControls(with([](auto& c) { c.pickMetres = 0.08; }))) > 1e-3,
          "where the fingers pluck has audible impact");
    check(rmsDiff(renderControls(base, false, true),
                  renderControls(with([](auto& c) { c.pick = 0.0; }), false, true))
              > 1e-4,
          "the pick's gauge has audible impact on the pick");
    check(rmsDiff(renderControls(base, true), renderControls(with([](auto& c) { c.strumSeconds = 0.025; }), true))
              > 1e-3,
          "strum speed has audible impact");
    check(rmsDiff(renderControls(base), renderControls(with([](auto& c) { c.releaseNoise = 1.0; }))) > 1e-4,
          "release noise has audible impact");
    check(rmsDiff(renderControls(base), renderControls(with([](auto& c) { c.life = 1.0; }))) > 1e-4,
          "Life has audible impact");
    check(rmsDiff(renderControls(base), renderControls(with([](auto& c) { c.outputDecibels = -6.0; }))) > 1e-3,
          "output gain has audible impact");
    check(rmsDiff(renderControls(base), renderControls(with([](auto& c) { c.lookahead = true; }))) > 1e-3,
          "the lookahead switch shifts event timing");

    // Performance controllers and Master Tune.
    const auto played = [](int note, void (*act)(BasstraPerformer&), double seconds) {
        auto p = makePerformer();
        act(*p);
        p->noteOn(0, note, 100);
        return render(*p, seconds);
    };
    const auto plain = [](BasstraPerformer&) {};
    {
        auto p0 = makePerformer(), p1 = makePerformer();
        p0->noteOn(0, 35, 100);
        p1->noteOn(0, 35, 100);
        render(*p0, 0.02);
        render(*p1, 0.02);
        p1->pitchBend(0, 1.0);
        check(rmsDiff(render(*p0, 0.15), render(*p1, 0.15)) > 1e-3, "the wheel's pull has audible impact");
    }
    check(rmsDiff(played(33, plain, 0.12), played(33, [](BasstraPerformer& p) { p.setMasterTune(40.0); }, 0.12))
              > 1e-3,
          "master tune has audible impact");
    check(rmsDiff(played(33, plain, 0.15), played(33, [](BasstraPerformer& p) { p.modWheel(0.9); }, 0.15)) > 1e-3,
          "the mod wheel's palm has audible impact");
    check(rmsDiff(played(35, plain, 0.25), played(35, [](BasstraPerformer& p) { p.channelPressure(1.0); }, 0.25))
              > 1e-3,
          "channel pressure's vibrato has audible impact");
    {
        auto p0 = makePerformer(), p1 = makePerformer();
        p0->noteOn(0, 33, 100);
        p1->sustain(true);
        p1->noteOn(0, 33, 100);
        render(*p0, 0.04);
        render(*p1, 0.04);
        p0->noteOff(0, 33);
        p1->noteOff(0, 33);
        check(rmsDiff(render(*p0, 0.15), render(*p1, 0.15)) > 1e-3, "the sustain pedal has audible impact");
    }

    // Every keyswitch: a note, then the key and the next note.
    const auto keyed = [](std::initializer_list<int> before, int k) {
        auto p = makePerformer();
        for (int b : before)
            p->noteOn(0, b, 1);
        p->noteOn(0, 36, 100);
        auto a = render(*p, 0.05);
        if (k >= 0)
            p->noteOn(0, k, 1);
        p->noteOn(0, 40, 100);
        const auto b = render(*p, 0.30);
        a.insert(a.end(), b.begin(), b.end());
        return a;
    };
    const auto reference = keyed({}, -1);
    check(keyed({deadKey, sustainKey, pickDownKey, fingerKey}, -1) == reference,
          "0 and 10 restore ordinary finger-plucked notes");
    for (int k = deadKey; k <= halfBendKey; ++k)
        check(rmsDiff(reference, keyed({}, k)) > 1e-4, "every articulation keyswitch has audible impact");
    for (int k : {pickDownKey, pickAlternateKey})
        check(rmsDiff(reference, keyed({k}, -1)) > 1e-4, "the pick's keyswitches have audible impact");
    check(rmsDiff(reference, keyed({}, dampKey)) > 1e-3, "the damp keyswitch stops the ringing");
    for (int k : reservedKeys)
        check(keyed({k}, k) == reference, "the reserved keyswitches leave the sound alone");
    for (int s = 0; s < strings; ++s)
    {
        auto p = makePerformer();
        p->noteOn(0, soloKey(s), 1);
        p->noteOn(0, openNote[s] + 5, 100);
        render(*p, 0.02);
        check((p->soloStrings() & (1u << s)) != 0 && p->stringNote(s) == openNote[s] + 5,
              "every solo key, 18 to 21, routes notes onto its string");
    }
}

double peakCentsFrom(const std::vector<float>& x, double fs, double startSeconds, double lengthSeconds,
                     double expectedHz)
{
    const size_t start = static_cast<size_t>(startSeconds * fs);
    const size_t length = static_cast<size_t>(lengthSeconds * fs);
    if (start + length > x.size() || length < 2)
        return 0.0;
    const auto mag = [&](double f) {
        std::complex<double> sum = 0.0;
        const std::complex<double> step = std::polar(1.0, -2.0 * pi * f / fs);
        std::complex<double> phasor = 1.0;
        for (size_t i = 0; i < length; ++i)
        {
            const double window = 0.5 - 0.5 * std::cos(2.0 * pi * static_cast<double>(i) / static_cast<double>(length - 1));
            sum += static_cast<double>(x[start + i]) * window * phasor;
            phasor *= step;
        }
        return std::norm(sum);
    };
    const double lo = -180.0, hi = 180.0;
    constexpr int grid = 36;
    const double gridStep = (hi - lo) / grid;
    double bestC = 0.0, bestMag = -1.0;
    for (int k = 0; k <= grid; ++k)
    {
        const double c = lo + k * gridStep;
        const double m = mag(expectedHz * std::pow(2.0, c / 1200.0));
        if (m > bestMag)
        {
            bestMag = m;
            bestC = c;
        }
    }
    double a = bestC - gridStep, b = bestC + gridStep;
    constexpr double golden = 0.6180339887498949;
    double x1 = b - golden * (b - a), x2 = a + golden * (b - a);
    double m1 = mag(expectedHz * std::pow(2.0, x1 / 1200.0));
    double m2 = mag(expectedHz * std::pow(2.0, x2 / 1200.0));
    for (int it = 0; it < 24; ++it)
    {
        if (m1 > m2)
        {
            b = x2;
            x2 = x1;
            m2 = m1;
            x1 = b - golden * (b - a);
            m1 = mag(expectedHz * std::pow(2.0, x1 / 1200.0));
        }
        else
        {
            a = x1;
            x1 = x2;
            m1 = m2;
            x2 = a + golden * (b - a);
            m2 = mag(expectedHz * std::pow(2.0, x2 / 1200.0));
        }
    }
    return 0.5 * (a + b);
}

// A second slide starts as the first key ends, while the finger is
// already stopping the destination fret. There will be no further fret
// crossing to correct a fractional speaking length.
void testInterruptedSlideTuning()
{
    auto p = makePerformer();
    for (bool lookahead : {false, true})
        for (int s : {0, 3})
        {
            p->reset();
            auto c = p->controls();
            c.life = 0.65;
            c.lookahead = lookahead;
            p->setControls(c);
            const int open = openNote[s];
            p->noteOn(0, slideKey, 1);
            p->noteOn(0, open + 3, 77, s);
            render(*p, 0.15);
            p->noteOff(0, open + 3);
            p->noteOn(0, open + 8, 77, s);
            render(*p, 0.08);
            p->noteOff(0, open + 8);
            p->noteOn(0, open + 5, 77, s);
            const auto y = render(*p, 0.65, 64);
            const double cents = peakCentsFrom(y, rate, 0.16, 0.45, hzOf(open + 5));
            check(p->stringFret(s) == 5 && std::abs(cents) < 2.5,
                  "an interrupted slide lands in tune on the fret shown");
        }
}

void testSlideAndLegatoStrokes()
{
    auto p = makePerformer();
    for (bool lookahead : {false, true})
    {
        auto c = p->controls();
        c.lookahead = lookahead;
        c.life = 0.65;
        c.releaseNoise = 0.5;
        p->setControls(c);
        const auto start = [&](int mode) {
            p->reset();
            p->noteOn(0, mode, 1);
            p->noteOn(0, 31, 96);
            render(*p, 0.18);
            p->noteOff(0, 31);
        };
        start(sustainKey);
        render(*p, 0.24);
        p->noteOn(0, 31, 96);
        const double reference = energy(render(*p, 0.2), 0.08, 0.08);
        const int pluckingFinger = p->lastPluckFingerUsed();
        for (int mode : {slideKey, legatoKey})
        {
            start(mode);
            render(*p, 0.24);
            p->noteOn(0, 31, 96);
            const double repeat = energy(render(*p, 0.2), 0.08, 0.08);
            check(p->lastPluckFingerUsed() == pluckingFinger && reference > 0.0
                      && std::abs(decibels(repeat / reference)) < 3.0,
                  "a repeated pitch takes a fresh stroke in Slide and Legato");

            start(mode);
            render(*p, 0.03);
            for (int note : {33, 38, 43})
                p->noteOn(0, note, 96);
            render(*p, 0.20);
            check(stringOf(*p, 33) >= 0 && stringOf(*p, 38) >= 0 && stringOf(*p, 43) >= 0,
                  "a chord in Slide or Legato plays all three strings");

            start(mode);
            p->noteOn(0, dampKey, 100);
            render(*p, 0.03);
            p->noteOn(0, 34, 96);
            const auto y = render(*p, 0.55);
            check(energy(y, 0.32, 0.2) < 0.01 * energy(y, 0.08, 0.08),
                  "Damp stops a line without the next Slide or Legato note ringing through");
        }
        // Once the lift has stopped the previous note, another fret
        // change needs a fresh pluck. Test both directions without using
        // the sound of the brush to tell when the finger has lifted.
        c.releaseNoise = 0.0;
        p->setControls(c);
        for (int target : {29, 34})
        {
            start(slideKey);
            render(*p, 0.12);
            p->noteOn(0, target, 96);
            render(*p, (lookahead ? BasstraPerformer::lookaheadSeconds : 0.0) + 0.01);
            check(p->stringFret(0) == 3, "a re-plucked slide starts where the finger rested");
            const auto y = render(*p, 0.6);
            check(p->stringNote(0) == target && p->stringFret(0) == target - openNote[0]
                      && energy(y, 0.30, 0.08) > 0.1 * reference,
                  "a slide after a gap carries a new stroke to the target fret");
        }
    }
}

// Different fingerings of the same key have different speaking lengths,
// tension and coupling to the neck. Test actual sound on the requested
// string after the attack, including notes the automatic player assigns
// elsewhere.
void testEveryFingering()
{
    auto p = makePerformer();
    double worst = 0.0;
    for (int s = 0; s < BasstraEngine::stringCount; ++s)
        for (int fret = (s == 0 ? -5 : 0); fret <= BasstraPerformer::frets; ++fret)
        {
            const int key = openNote[s] + fret;
            p->reset();
            p->noteOn(0, key, 77, s);
            const auto y = render(*p, 0.85);
            const double target = 440.0 * std::exp2((key - 69) / 12.0);
            const double error = peakCentsFrom(y, rate, 0.35, 0.45, target);
            if (!(std::abs(error) <= 1.0))
                std::printf("string %d fret %d MIDI %d: %+.4f cents\n", s, fret, key, error);
            check(p->stringNote(s) == key && std::abs(error) <= 1.0,
                  "every string and fret plays within one cent of equal temperament");
            worst = std::max(worst, std::abs(error));
        }
    std::printf("every fingering at velocity 77: %.3f cents worst\n", worst);
}

// Every key in tune at the ordinary stroke once its attack has passed, as
// harmonics, under the full palm and while the palm moves.
void testAllTonesTuned()
{
    auto p = makePerformer();
    double worstKey = 0.0;
    int worstNote = 0;
    for (int note = BasstraPerformer::lowestKey; note <= BasstraPerformer::highestKey; ++note)
    {
        p->reset();
        p->noteOn(0, note, 77);
        const auto y = render(*p, 0.85);
        const double err = std::abs(peakCentsFrom(y, rate, 0.35, 0.45, hzOf(note)));
        if (err > worstKey)
        {
            worstKey = err;
            worstNote = note;
        }
    }
    std::printf("every key 23..63 at the ordinary stroke: %.2f cents worst (key %d)\n", worstKey, worstNote);
    check(worstKey <= 1.0, "every key is in tune");

    // A bass string's own partials stand off k times its fundamental where
    // they meet the neck's modes (BassNeck, Fleischer's measured
    // conductances): the open A's 2nd 0.9 cents flat under the 114 Hz mode
    // and its 1st fret's 1.5 sharp over it, the D's 3rd at its 9th and 11th
    // frets 4.7 and 4.8 sharp under the 433 Hz resonance. So each untabbed
    // harmonic is checked against the same partial plucked ordinarily on its
    // string and fret, and its choice of partial against equal temperament:
    // 2, 3, 4 or 6 times, never more than the 1.96 cents a 3rd or 6th stands
    // off it.
    //
    // Against the plucked partial the harmonic stands a little flat, and by
    // no more than its string's stretch. A string plucked at the ordinary
    // stroke swings wide and reads sharp of its pitch at rest, by what
    // BasstraEngine::restPitch tunes it flat for; a harmonic's stroke leaves
    // only the one partial and its multiples swinging. The open E's 6th
    // reads +2.5 cents plucked at velocity 15, +4.9 at 77 and +7.0 at 120,
    // and +2.6 as a harmonic at 77. Until 3.5.0 the bound was 2 cents either
    // way, what the guitar's 4 left after the 1.96: it read 1.67 only while
    // 0.8.0's neck took the plucked E's swing, and 2.24 on the measured neck,
    // where the E rings longer, with the harmonic where it was. 0.3 cents is
    // what the tuner's check allows a reading.
    double worstChoice = 0.0, widestGap = 0.0, worstOver = -1e9, leastInside = 1e9;
    for (int note = 40; note <= BasstraPerformer::highestKey; ++note)
    {
        p->reset();
        p->noteOn(0, harmonicKey, 100);
        p->noteOn(0, note, 77);
        const auto y = render(*p, 0.7);
        int s = -1;
        for (int k = 0; k < strings; ++k)
            if (p->stringNote(k) == note)
                s = k;
        check(s >= 0, "every untabbed harmonic takes a string");
        if (s < 0)
            continue;
        const int under = openNote[s] + p->stringFret(s);
        const int partial = static_cast<int>(std::lround(hzOf(note) / hzOf(under)));
        worstChoice = std::max(worstChoice, std::abs(1200.0 * std::log2(partial) - 100.0 * (note - under)));
        const double harmonic = peakCentsFrom(y, rate, 0.22, 0.40, hzOf(note));
        p->reset();
        p->noteOn(0, sustainKey, 100);
        p->noteOn(0, under, 77, s);
        const double plucked = peakCentsFrom(render(*p, 0.7), rate, 0.22, 0.40, hzOf(note));
        const double gap = plucked - harmonic;
        widestGap = std::max(widestGap, gap);
        worstOver = std::max(worstOver, -gap);
        leastInside = std::min(leastInside, -1200.0 * std::log2(BasstraEngine::restPitch(s)) - gap);
    }
    std::printf("untabbed harmonics (40..63): partials %.2f cents off equal temperament at worst; under the "
                "same partial plucked by %.2f cents at most, %.2f inside the string's stretch at least, "
                "over it by %.2f at most\n", worstChoice, widestGap, leastInside, worstOver);
    check(worstChoice < 1.97, "every untabbed harmonic takes a partial in equal temperament's tune");
    check(worstOver < 0.3, "no untabbed harmonic stands over its string's own partial plucked");
    check(leastInside > 0.0, "every untabbed harmonic stands under it by less than the string's stretch");

    // The palm's own pull on the pitch, read at Life 0. At its default Life
    // adds the fingertip's skin noise, a random force on top of the stroke's
    // that cannot retune the string, but under the full palm the note is
    // short and quiet enough that the noise excites its broad resonance off
    // centre: the G's 17th and 20th frets (262 and 311 Hz, inside the noise's
    // band) read 3.6 and 5.0 cents flat over the window, the other eighteen
    // within 0.7 cents of Life 0's, and with no skin every one reads as at
    // Life 0 (a first stroke carries no other scatter).
    const auto atDefault = p->controls();
    {
        auto c = atDefault;
        c.life = 0.0;
        p->setControls(c);
    }
    double worstPalm = 0.0;
    for (int s = 0; s < strings; ++s)
        for (int fret : {0, 5, 12, 17, 20})
        {
            p->reset();
            p->noteOn(0, sustainKey, 100); // a reset keeps the latched Harmonic above
            p->modWheel(1.0);
            const int note = openNote[s] + fret;
            p->noteOn(0, note, 77, s);
            // At least 80 ms and eight periods.
            const double length = std::max(0.080, 8.0 / hzOf(note));
            const auto y = render(*p, 0.010 + length);
            worstPalm = std::max(worstPalm, std::abs(peakCentsFrom(y, rate, 0.008, length, hzOf(note))));
        }
    std::printf("full palm on every string, frets 0 to 20: %.2f cents worst\n", worstPalm);
    check(worstPalm < 4.0, "the full palm stays in tune on every string and fret");
    p->setControls(atDefault);

    // Sweeping the mod wheel on ringing notes keeps pitch steady without clicks.
    for (int note : {43, 50})
    {
        p->reset();
        p->noteOn(0, note, 77);
        std::vector<float> out(48000);
        double maxDiff = 0.0;
        for (int b = 0; b < 48000 / 64; ++b)
        {
            const double t = b * 64.0 / rate;
            double wheel = 0.0;
            if (t >= 0.15 && t < 0.35)
                wheel = (t - 0.15) / 0.20;
            else if (t >= 0.35 && t < 0.50)
                wheel = 1.0;
            else if (t >= 0.50 && t < 0.70)
                wheel = 1.0 - (t - 0.50) / 0.20;
            p->modWheel(wheel);
            p->render(out.data() + b * 64, 64);
        }
        for (size_t i = 4800; i + 1 < out.size(); ++i)
            maxDiff = std::max<double>(maxDiff, std::abs(out[i + 1] - out[i]));
        const double target = hzOf(note);
        check(std::abs(peakCentsFrom(out, rate, 0.05, 0.10, target)) < 4.0
                  && std::abs(peakCentsFrom(out, rate, 0.25, 0.10, target)) < 4.0
                  && std::abs(peakCentsFrom(out, rate, 0.35, 0.08, target)) < 4.0 && maxDiff < 0.2,
              "a live palm sweep keeps ringing notes in tune and click-free");
    }
}

void testPerformerStateFixes()
{
    // Releasing or damping a key under the E's returns the E to its open tuning.
    {
        const auto offCents = [](const BasstraPerformer& p) {
            return std::abs(1200.0 * std::log2(p.engine().fundamentalHz(0) / tunedHz(0)));
        };
        auto p = makePerformer();
        p->noteOn(0, 23, 77);
        render(*p, 0.1);
        p->noteOff(0, 23);
        render(*p, 0.1);
        check(offCents(*p) < 20.0, "releasing a key under the E's restores its open tuning");

        p->reset();
        p->noteOn(0, 23, 77);
        render(*p, 0.1);
        p->noteOn(0, dampKey, 100);
        render(*p, 0.01);
        check(offCents(*p) < 20.0, "damping a key under the E's restores its open tuning");
    }

    // Taking a line from a strum cancels the pending letGo. Its next
    // single note rings while held, then stops without chord grace.
    for (int mode : {legatoKey, slideKey})
    {
        auto p = makePerformer();
        for (int n : {28, 35, 40})
            p->noteOn(0, n, 77);
        render(*p, 0.3);
        for (int n : {28, 35, 40})
            p->noteOff(0, n);
        render(*p, 0.05);
        p->noteOn(0, mode, 100);
        p->noteOn(0, 42, 77);
        const auto held = render(*p, 0.2);
        check(p->stringNote(2) == 42, "a line inside a chord's grace window cancels its pending letGo");
        p->noteOff(0, 42);
        const auto tail = render(*p, 0.12);
        check(p->stringNote(2) == -1 && energy(tail, 0.06, 0.05) < 0.01 * energy(held, 0.15, 0.05),
              "a single note taken from a chord releases without chord grace");
    }

    // A pending leaveString from a release must not un-fret a queued chord string.
    {
        auto p = makePerformer();
        auto c = p->controls();
        c.strumSeconds = 0.030;
        p->setControls(c);
        p->noteOn(0, pickAlternateKey, 100);
        p->noteOn(0, 31, 77); // the E's 3rd fret
        render(*p, 0.1);
        p->noteOff(0, 31);
        render(*p, 0.002);
        // An upstroke: the E is struck last, 90 ms on.
        for (int n : {31, 38, 43})
            p->noteOn(0, n, 77);
        render(*p, 0.04); // past the leaveString, before the E's strike
        check(p->engine().fundamentalHz(0) > 0.98 * hzOf(31),
              "a pending leaveString does not un-fret a newly assigned string the stroke has yet to reach");
    }
}

void testArticulationAndPickBalance()
{
    // 1. Late and chained legato, half a step on the G's 12th fret too, keeps
    // a clear fundamental against the same note plucked.
    {
        const auto plucked = [](int s, int note) {
            auto p = makePerformer();
            p->noteOn(0, note, 95, s);
            return energy(render(*p, 0.30), 0.02, 0.25);
        };
        struct Case
        {
            int s, fromNote, toNote;
        };
        for (const Case c : {Case {1, 38, 40}, Case {3, 50, 52}, Case {3, 55, 56}})
        {
            const double reference = plucked(c.s, c.toNote);
            auto p = makePerformer();
            p->noteOn(0, c.fromNote, 30, c.s);
            render(*p, 1.50);
            p->noteOn(0, legatoKey, 110);
            p->noteOn(0, c.toNote, 95, c.s);
            p->noteOff(0, c.fromNote);
            const auto hammer = render(*p, 0.30);
            p->noteOn(0, c.fromNote, 95, c.s);
            p->noteOff(0, c.toNote);
            const auto pull = render(*p, 0.30);
            const double hammerDb = decibels(energy(hammer, 0.02, 0.25) / reference);
            const double pullDb = decibels(energy(pull, 0.02, 0.25) / reference);
            std::printf("legato on string %d %d->%d: hammer %+.1f dB, pull-off %+.1f dB against plucked\n", c.s,
                        c.fromNote, c.toNote, hammerDb, pullDb);
            check(hammerDb > -11.0 && pullDb > -11.0,
                  "a late hammer-on and a half-step pull-off stay clearly audible against a plucked note");
        }
    }

    // 2. The pick carries its bite at 2 to 6 kHz over the fingers', plain,
    // dead and palm-muted.
    {
        const auto bite = [](int strokeKey, int articulation, double wheel, std::initializer_list<int> notes) {
            auto p = makePerformer();
            p->modWheel(wheel);
            p->noteOn(0, strokeKey, 110);
            p->noteOn(0, articulation, 110);
            for (int n : notes)
                p->noteOn(0, n, 96);
            const auto y = render(*p, 0.045);
            double band = 0.0;
            for (int f = 2000; f <= 6000; f += 250)
                band += std::pow(10.0, level(y, 0.0, 0.020, static_cast<double>(f)) / 10.0);
            return 10.0 * std::log10(band);
        };
        const double picked = bite(pickDownKey, sustainKey, 0.0, {33, 40, 45});
        const double fingers = bite(fingerKey, sustainKey, 0.0, {33, 40, 45});
        const double dead = bite(pickDownKey, deadKey, 0.0, {33, 40, 45});
        const double palmPicked = bite(pickDownKey, sustainKey, 0.85, {28, 35});
        const double palmFingers = bite(fingerKey, sustainKey, 0.85, {28, 35});
        std::printf("attack 2-6 kHz: pick %+.1f against fingers %+.1f, dead %.1f, palm-muted pick %+.1f "
                    "against fingers %+.1f\n", picked, fingers, dead, palmPicked, palmFingers);
        check(picked > fingers + 2.0 && palmPicked > palmFingers + 3.0 && dead > picked - 10.0,
              "the pick's plain, dead and palm-muted strokes carry its bite");
    }

    // 3. Natural harmonics stand clear against the same note plucked.
    {
        const auto relative = [](int note, int s) {
            auto plain = makePerformer(), touched = makePerformer();
            plain->noteOn(0, note, 105, s);
            touched->noteOn(0, harmonicKey, 110);
            touched->noteOn(0, note, 105, s);
            const auto yn = render(*plain, 0.60), yh = render(*touched, 0.60);
            return decibels(energy(yh, 0.02, 0.55) / energy(yn, 0.02, 0.55));
        };
        const double twelfth = relative(55, 3), seventh = relative(47, 0);
        std::printf("harmonics against the plucked note: the G's 12th %+.1f dB, the E's 7th %+.1f dB\n",
                    twelfth, seventh);
        check(twelfth > -9.0 && seventh > -10.0, "natural harmonics stay audibly present");
    }
}

void testReleaseRealismAndFretRattle()
{
    const auto bandPowerDb = [](const std::vector<float>& x, double start, double length, double lo, double hi) {
        const auto a = static_cast<size_t>(std::lround(start * rate));
        const auto n = static_cast<size_t>(std::lround(length * rate));
        std::vector<double> w(n);
        double wsum = 0.0;
        for (size_t i = 0; i < n; ++i)
        {
            const double win = 0.5 - 0.5 * std::cos(2.0 * pi * (i + 0.5) / static_cast<double>(n));
            w[i] = x[a + i] * win;
            wsum += win * win;
        }
        double sum = 0.0;
        for (int k = std::max(1, static_cast<int>(std::ceil(lo * length)));
             k <= static_cast<int>(std::floor(hi * length)); ++k)
        {
            const double c = 2.0 * std::cos(2.0 * pi * k / static_cast<double>(n));
            double s1 = 0.0, s2 = 0.0;
            for (const double v : w)
            {
                const double s0 = v + c * s1 - s2;
                s2 = s1;
                s1 = s0;
            }
            sum += s1 * s1 + s2 * s2 - c * s1 * s2;
        }
        return decibels(2.0 * sum / (static_cast<double>(n) * wsum));
    };

    // 1. Fretted-release click elimination across E/A/D/G (2-8 kHz spike stays
    // cleanly damped below note energy, with D/G tails matching IDMT-SMT-Bass).
    for (int s = 0; s < strings; ++s)
    {
        auto p = makePerformer();
        auto c = p->controls();
        c.releaseNoise = 0.0;
        p->setControls(c);
        const int note = openNote[s] + 5;
        p->noteOn(0, note, 90, s);
        const auto hold = render(*p, 1.0);
        p->noteOff(0, note);
        const auto rel = render(*p, 0.3);
        const double noteDb = decibels(energy(hold, 0.895, 0.100) / (0.100 * rate));
        const double tail50Db = decibels(energy(rel, 0.050, 0.050) / (0.050 * rate)) - noteDb;
        std::vector<float> full(hold.begin() + static_cast<size_t>(0.895 * rate), hold.end());
        full.insert(full.end(), rel.begin(), rel.end());
        const double clickMargin = bandPowerDb(full, 0.100, 0.030, 2000.0, 8000.0) - noteDb;
        std::printf("fretted release s=%d fret 5: click=%.1f dB re note, 50ms tail=%.1f dB\n",
                    s, clickMargin, tail50Db);
        check(clickMargin < -48.0, "fretted release produces no loud 2-8 kHz click");
        if (s >= 2)
            check(tail50Db > -48.0 && tail50Db < -18.0,
                  "D/G fretted release decay avoids premature choking");
    }

    // 2. Open D & G strings also sustain realistically at release without choking
    for (int s : {2, 3})
    {
        auto p = makePerformer();
        p->noteOn(0, openNote[s], 90, s);
        const auto hold = render(*p, 1.0);
        p->noteOff(0, openNote[s]);
        const auto rel = render(*p, 0.2);
        const double noteDb = decibels(energy(hold, 0.90, 0.10) / (0.10 * rate));
        const double tail50Db = decibels(energy(rel, 0.05, 0.05) / (0.05 * rate)) - noteDb;
        std::printf("open release s=%d: 50ms tail=%.1f dB\n", s, tail50Db);
        check(tail50Db > -32.0 && tail50Db < -17.0,
              "D/G open release decay matches IDMT-SMT-Bass tail");
    }

    // 3. High-velocity fret rattle / clank excites upper partials disproportionally
    // vs soft/ordinary plucks.
    auto soft = makePerformer(), hard = makePerformer();
    soft->noteOn(0, 28, 60, 0);
    hard->noteOn(0, 28, 127, 0);
    const auto ys = render(*soft, 0.15), yh = render(*hard, 0.15);
    const double lowS = levelBetween(ys, 0.0, 0.08, 35.0, 120.0);
    const double hiS = levelBetween(ys, 0.0, 0.08, 1800.0, 6000.0);
    const double lowH = levelBetween(yh, 0.0, 0.08, 35.0, 120.0);
    const double hiH = levelBetween(yh, 0.0, 0.08, 1800.0, 6000.0);
    const double clankLift = (hiH - lowH) - (hiS - lowS);
    std::printf("fret rattle high-vel brightness lift (1.8-6 kHz vs fund): %+.1f dB\n", clankLift);
    check(clankLift > 2.5, "high-velocity stroke excites upper fret rattle / clank");
}

void testHandContinuity()
{
    using Player = BasstraPerformer;
    // A downward ornament that starts on an open-string pitch needs
    // both notes on the neighbouring string, under the same finger span.
    constexpr int lead = 38, lower = 1;
    for (const int articulation : {2, 3})
        for (const int block : {31, 512})
        {
            auto p = makePerformer();
            auto controls = p->controls();
            controls.lookahead = true;
            p->setControls(controls);
            p->noteOn(0, lead, 96);
            render(*p, 0.028, block);
            p->noteOn(0, Player::firstArticulationKey + articulation, 90);
            render(*p, 0.007, block);
            p->noteOn(0, lead - 2, 90);
            render(*p, 0.028, block);
            check(p->stringNote(lower) == lead && p->stringFret(lower) == 5,
                  "lookahead starts a descending ornament on a stopped unison");
            render(*p, 0.18, block);
            check(p->stringNote(lower) == lead - 2 && p->stringFret(lower) == 3
                      && p->stringNote(lower + 1) != lead,
                  "a descending slide or pull stays on one string");
        }
    for (const int mode : {0, 1, 2, 3, 4})
    {
        auto p = makePerformer();
        auto controls = p->controls();
        controls.lookahead = true;
        p->setControls(controls);
        p->noteOn(0, lead, 96, mode == 0 ? lower + 1 : -1);
        render(*p, 0.025);
        if (mode == 4)
        {
            p->noteOff(0, lead);
            render(*p, 0.005);
        }
        if (mode != 1)
            p->noteOn(0, Player::firstArticulationKey + 2, 90);
        p->noteOn(0, lead - 2, 90);
        if (mode == 2)
            p->noteOn(0, lead + 4, 90);
        if (mode == 3)
            p->noteOff(0, lead - 2);
        render(*p, 0.035);
        check(p->stringNote(lower + 1) == lead,
              "an explicit string, plain second attack, chord, gap or cancelled note keeps the open lead");
    }
    for (bool look : {false, true})
    {
        auto p = makePerformer();
        auto c = p->controls();
        c.lookahead = look;
        p->setControls(c);
        p->noteOn(0, 49, 90, 3);
        render(*p, 0.12);
        p->noteOn(0, 42, 90);
        render(*p, 0.12);
        check(p->stringNote(3) == 49 && p->stringNote(2) == 42,
              "a held G-string sixth fret favours the nearby D-string fourth fret");
        p->reset();
        p->noteOn(0, 34, 90, 1);
        render(*p, 0.12);
        p->noteOn(0, 36, 90);
        render(*p, 0.12);
        check(p->stringNote(1) == 34 && p->stringNote(0) == 36,
              "a stretch preference cannot steal a held A string when E is free");
        p->reset();
        p->noteOn(0, Player::firstArticulationKey + 7, 100);
        p->noteOn(0, 38, 90);
        render(*p, 0.12);
        check(p->stringNote(1) == 38 && p->stringFret(1) == 5,
              "vibrato prefers a stopped D over the open D");
    }
    for (bool skip : {false, true})
    {
        auto p = makePerformer();
        p->noteOn(0, 43, 95, 3);
        render(*p, skip ? 0.08 : 0.42);
        p->noteOn(0, skip ? 33 : 38, 95, skip ? 1 : 2);
        render(*p, 0.04);
        check(!p->lastStrokeWasRake(), "a skipped string or a long gap breaks a finger rake");
    }
}

void testSimandlAndRightHandTechnique()
{
    // 1. 34-inch Simandl fingering avoids muddy high E frets when A/D/G can play cleanly
    auto p = makePerformer();
    p->noteOn(0, 28, 90); render(*p, 0.05); p->noteOff(0, 28);
    p->noteOn(0, 31, 90); render(*p, 0.05); p->noteOff(0, 31);
    p->noteOn(0, 36, 90); render(*p, 0.02);
    check(p->stringNote(1) == 36 && p->stringFret(1) == 3,
          "Simandl 1-2-4 prefers A fret 3 over muddy E fret 8 for C2");

    // 2. Alternating i/m fingers and descending string-crossing rake
    p->reset();
    p->noteOn(0, 38, 90, 2); // first note steady (i=0)
    render(*p, 0.08);
    p->noteOff(0, 38);
    p->noteOn(0, 38, 90, 2); // second stroke (!steady -> i=0)
    render(*p, 0.02);
    const int f1 = p->lastPluckFingerUsed();
    render(*p, 0.06);
    p->noteOff(0, 38);
    p->noteOn(0, 38, 90, 2); // third stroke -> alternates to m=1
    render(*p, 0.02);
    const int f2 = p->lastPluckFingerUsed();
    check(f1 != f2 && !p->lastStrokeWasRake(), "repeated fingerstyle notes alternate i/m");

    // Descending string crossing D -> A triggers raking with the same finger
    p->noteOff(0, 38);
    p->noteOn(0, 33, 90, 1);
    render(*p, 0.02);
    check(p->lastStrokeWasRake() && p->lastPluckFingerUsed() == f2,
          "descending string-crossing triggers right-hand raking");

    // A pick, thumb, slap or pop did not leave the alternating
    // finger resting against the next string. It cannot start a rake.
    for (int key : {BasstraPerformer::pickDownKey, BasstraPerformer::thumbKey,
                    BasstraPerformer::slapKey, BasstraPerformer::popKey})
    {
        auto changed = makePerformer();
        changed->noteOn(0, key, 100);
        changed->noteOn(0, 38, 90, 2);
        render(*changed, 0.08);
        changed->noteOff(0, 38);
        changed->noteOff(0, key);
        changed->noteOn(0, fingerKey, 100);
        changed->noteOn(0, 33, 90, 1);
        render(*changed, 0.03);
        check(!changed->lastStrokeWasRake(), "a non-finger stroke cannot start a descending finger rake");
    }

    // 3. Floating-thumb muting keeps lower idle E quiet while G is played
    auto thumbMute = makePerformer();
    thumbMute->noteOn(0, 43, 100, 3);
    const auto yg = render(*thumbMute, 0.40);
    const double eRes = level(yg, 0.1, 0.25, tunedHz(0));
    const double gFund = level(yg, 0.1, 0.25, tunedHz(3));
    check(eRes < gFund - 45.0, "floating thumb keeps lower E quietly damped while G rings");
}

void testNewKeyswitches030()
{
    // Staccato (9): automatically releases cleanly while key held
    auto st = makePerformer();
    st->noteOn(0, BasstraPerformer::staccatoKey, 1);
    check(st->articulation() == BasstraPerformer::Articulation::staccato, "key 9 latches Staccato");
    st->noteOn(0, 33, 100, 1);
    const auto ySt = render(*st, 0.40);
    const double earlyDb = decibels(energy(ySt, 0.01, 0.04) / (0.04 * rate));
    const double lateDb = decibels(energy(ySt, 0.25, 0.10) / (0.10 * rate));
    std::printf("Staccato held-key decay (0.01..0.05 vs 0.25..0.35): %.1f dB\n", earlyDb - lateDb);
    check(earlyDb - lateDb > 18.0, "Staccato releases early even while MIDI key stays held");

    for (int technique : {BasstraPerformer::slapKey, BasstraPerformer::popKey})
    {
        const auto stroke = [technique](double life) {
            auto p = makePerformer();
            auto controls = p->controls();
            controls.life = life;
            p->setControls(controls);
            p->noteOn(0, technique, 100);
            p->noteOn(0, 28, 110, 0);
            return render(*p, 0.04);
        };
        const auto dry = stroke(0.0);
        check(dry == stroke(0.0), "zero Life keeps the open-string stroke repeatable");
        const auto normal = stroke(0.5);
        check(rmsDiff(dry, normal) > 1e-6 && rmsDiff(normal, stroke(1.0)) > 1e-6,
              "Life affects slap and pop across the engine and Rack ranges");
    }

    // Thumb (11): warmer than fingerstyle; Slap (14) & Pop (15 held): brighter clank
    const auto styleEnergy = [](int key, bool heldPop) {
        auto p = makePerformer();
        if (key >= 0)
            p->noteOn(0, key, 100);
        if (heldPop)
            p->noteOn(0, BasstraPerformer::popKey, 100);
        p->noteOn(0, 28, 110, 0);
        const auto y = render(*p, 0.10);
        if (heldPop)
            p->noteOff(0, BasstraPerformer::popKey);
        return std::pair<double, double> {
            levelBetween(y, 0.0, 0.08, 35.0, 250.0),
            levelBetween(y, 0.0, 0.08, 1800.0, 6000.0)
        };
    };
    const auto f = styleEnergy(BasstraPerformer::fingerKey, false);
    const auto th = styleEnergy(BasstraPerformer::thumbKey, false);
    const auto sl = styleEnergy(BasstraPerformer::slapKey, false);
    const auto po = styleEnergy(BasstraPerformer::fingerKey, true);
    std::printf("Tech brightness (1.8-6 kHz vs 35-250 Hz): finger=%.1f, thumb=%.1f, slap=%.1f, pop=%.1f\n",
                f.second - f.first, th.second - th.first, sl.second - sl.first, po.second - po.first);
    check((th.second - th.first) < (f.second - f.first), "Thumb (11) is warmer than Finger (10)");
    check((sl.second - sl.first) > (f.second - f.first) + 4.0, "Slap (14) adds percussive brightness");
    check((po.second - po.first) > (f.second - f.first) + 6.0, "Pop (15) adds bright upper snap");

    // Commercial Slap / Pop / Ghost regression checks against real MDM Jazz Bass metrics:
    {
        auto renderSlapPop = [](bool popNote, bool dead, int note, int vel, int string) {
            auto p = makePerformer();
            p->noteOn(0, BasstraPerformer::slapKey, 100);
            if (popNote)
                p->noteOn(0, BasstraPerformer::popKey, 100);
            if (dead)
                p->noteOn(0, 1, 100); // dead note keyswitch
            p->noteOn(0, note, vel, string);
            return render(*p, 0.35);
        };
        // A brushed thumb must not hit a fixed impact floor. The
        // hook should still speak at that velocity and grow into a pop.
        for (const bool pop : {false, true})
            for (int string = 0; string < 4; ++string)
            {
                double previous = -300.0;
                for (const int v : {8, 24, 64, 127})
                {
                    const auto take = renderSlapPop(pop, false, 28 + 5 * string, v, string);
                    double power = 0.0;
                    const size_t count = static_cast<size_t>(0.035 * rate);
                    for (size_t j = 0; j < count; ++j)
                        power += take[j] * take[j];
                    const double attack = 10.0 * std::log10(power / count);
                    check(std::isfinite(attack) && attack > previous + 1.0,
                          "slap and pop attacks grow from a brush to a full stroke on every string");
                    previous = attack;
                }
            }
        const auto slapD2 = renderSlapPop(false, false, 38, 127, 2);
        const double d2Atk = levelBetween(slapD2, 0.0, 0.020, 30.0, 6000.0);
        // 0.10 to 0.30 s. Until 3.5.0 the length given was 0.30, which read
        // 0.05 s past the 0.35 s render's end: the check passed or failed on
        // whatever lay after the buffer, and failed when the neck changed
        // though the stroke had not (10.3 dB before and after, read here).
        const double d2Sus = levelBetween(slapD2, 0.10, 0.20, 30.0, 6000.0);
        std::printf("Slap D2 attack over sustain: %.1f dB\n", d2Atk - d2Sus);
        check(d2Atk - d2Sus > 9.0, "Slap D2 delivers strong attack-to-sustain contrast");

        const auto popE1 = renderSlapPop(true, false, 28, 127, 0);
        const double popMid = levelBetween(popE1, 0.0, 0.035, 500.0, 1200.0);
        const double popClack = levelBetween(popE1, 0.0, 0.035, 1200.0, 3000.0);
        check(popClack - popMid > 6.0, "Pop exhibits distinct 1.2-3 kHz fret-slam clack hump");

        const auto deadFin = [&]() {
            auto p = makePerformer();
            p->noteOn(0, BasstraPerformer::fingerKey, 100);
            p->noteOn(0, 1, 100);
            p->noteOn(0, 33, 120, 1);
            return render(*p, 0.12);
        }();
        const auto deadSlap = renderSlapPop(false, true, 33, 120, 1);
        const auto deadPop = renderSlapPop(true, true, 33, 120, 1);
        const double dfHi = levelBetween(deadFin, 0.0, 0.035, 1200.0, 6000.0);
        const double dsHi = levelBetween(deadSlap, 0.0, 0.035, 1200.0, 6000.0);
        const double dpHi = levelBetween(deadPop, 0.0, 0.035, 1200.0, 6000.0);
        check(dsHi - dfHi > 4.0 && dpHi - dfHi > 4.0, "Ghost/Dead Slap & Pop preserve percussive crack over dead finger");
    }

    auto popCheck = makePerformer();
    popCheck->noteOn(0, BasstraPerformer::slapKey, 1);
    check(popCheck->pluckingStyle() == BasstraPerformer::PluckingStyle::slap, "pluckingStyle reports slap");
    popCheck->noteOn(0, BasstraPerformer::popKey, 100);
    check(popCheck->isPopping(), "key 15 held sets isPopping()");
    popCheck->noteOff(0, BasstraPerformer::popKey);
    check(!popCheck->isPopping(), "key 15 noteOff clears isPopping()");
}

void testHighSlapAcrossRates()
{
    // At frets 17 and 18, a hard slap can shorten the line past the
    // obstacle. The clack then depends on how much room the end read
    // took at this host rate. Check both large and small fret spacing.
    double worst = 0.0;
    for (int string : {0, 3})
    {
        for (int velocity : {72, 120})
        {
            double lo = 1e6, hi = -1e6;
            for (double sr : {44100.0, 48000.0, 192000.0})
            {
                auto p = std::make_unique<BasstraPerformer>();
                p->prepare(sr);
                auto c = p->controls();
                c.oversampling = 1;
                c.pickMetres = 0.17;
                p->setControls(c);
                p->noteOn(0, BasstraPerformer::slapKey, 100);
                p->noteOff(0, BasstraPerformer::slapKey);
                const int fret = string == 0 ? 18 : 17;
                p->noteOn(0, openNote[string] + fret, velocity, string);
                std::vector<float> out(static_cast<size_t>(std::lround(0.06 * sr)));
                p->render(out.data(), static_cast<int>(out.size()));
                const double db = levelBetween(out, 0.0, 0.040, 2500.0, 6000.0, sr);
                check(db > -90.0, "upper slap reaches the frets");
                hi = std::max(hi, db);
                lo = std::min(lo, db);
            }
            worst = std::max(worst, hi - lo);
        }
    }
    std::printf("upper slap, 2.5-6 kHz range across rates %.2f dB\n", worst);
    check(worst < 1.5, "high slaps keep the contact across host rates");
}

void testCrownOnsetAcrossRates()
{
    // The G at the 12th fret, plucked by the finger hard enough to reach the
    // 20th fret's crown, at three host rates (string rates 88.2, 96 and
    // 192 kHz), velocity 112 to 127, read much as the P-bass benchmark's
    // sample-rate sweep reads it: 2.5 to 6 kHz against the whole note, here
    // over the first 0.3 s, where the crown is touched. Until 0.8.0 its crown
    // was the only one any velocity reached at the benchmark's five places,
    // and the benchmark found the rates 2.8 dB apart there and the band
    // rising 9.6 dB over the last three velocities: the finger left its
    // spring stepped and slipped at the sample's end, which swung the string
    // 0.4 % wider at a 96 kHz string rate, and the crown sat on the rails'
    // nearest point with its fret's clearance (BassString). Set up lower
    // since, the string meets the row of frets there from velocity 71
    // (BasstraEngine.cpp, setupShare), and these velocities are its growl.
    const double rates[] = {44100.0, 48000.0, 192000.0};
    constexpr int lowest = 112, count = 16;
    double share[3][count] {};
    for (int r = 0; r < 3; ++r)
    {
        const double sr = rates[r];
        // Four passes of the 2.5 to 6 kHz band-pass BassStringTests' wrapBand
        // runs twice, designed at this rate: the steeper skirt keeps the
        // note's own 0.8 to 2.5 kHz, 15 dB stronger, out of the band.
        const double w0 = 2.0 * pi * std::sqrt(2500.0 * 6000.0) / sr;
        const double q = std::sqrt(2500.0 * 6000.0) / (6000.0 - 2500.0);
        const double alpha = std::sin(w0) / (2.0 * q), a0 = 1.0 + alpha;
        const double b0 = alpha / a0, a1 = -2.0 * std::cos(w0) / a0, a2 = (1.0 - alpha) / a0;
        for (int k = 0; k < count; ++k)
        {
            BasstraPerformer p;
            p.prepare(sr);
            std::vector<float> out(static_cast<size_t>(sr * 0.1));
            p.noteOn(3, fingerKey, 100, 3);
            p.render(out.data(), static_cast<int>(out.size()));
            p.noteOn(3, openNote[3] + 12, lowest + k, 3);
            std::vector<float> y(static_cast<size_t>(sr * 0.3));
            for (size_t done = 0; done < y.size(); done += 480)
                p.render(y.data() + done, static_cast<int>(std::min<size_t>(480, y.size() - done)));
            double state[4][4] {}, band = 0.0, total = 0.0;
            for (const float v : y)
            {
                double g = v;
                for (auto& s : state)
                {
                    const double f = b0 * g - b0 * s[1] - a1 * s[2] - a2 * s[3];
                    s[1] = s[0], s[0] = g, s[3] = s[2], s[2] = f;
                    g = f;
                }
                band += g * g;
                total += static_cast<double>(v) * v;
            }
            share[r][k] = decibels(band / total);
        }
    }
    double worstRate = 0.0, worstRise = 0.0, leastReach = 1e9;
    for (int k = 0; k < count; ++k)
    {
        const double hi = std::max({share[0][k], share[1][k], share[2][k]});
        const double lo = std::min({share[0][k], share[1][k], share[2][k]});
        worstRate = std::max(worstRate, hi - lo);
    }
    for (int r = 0; r < 3; ++r)
    {
        for (int k = 0; k + 8 < count; ++k)
            worstRise = std::max(worstRise, share[r][k + 8] - share[r][k]);
        leastReach = std::min(leastReach, share[r][count - 1] - share[r][0]);
    }
    std::printf("crown: G 12th fret, 2.5-6 kHz share at v%d..127, 48 kHz:", lowest);
    for (int k = 0; k < count; ++k)
        std::printf(" %.1f", share[1][k]);
    std::printf(" dB; across rates %.2f dB at most, 8 velocities rise %.2f dB at most, "
                "v127 over v%d %.2f dB at least\n", worstRate, worstRise, lowest, leastReach);
    check(leastReach > 2.0, "the hardest finger stroke on the G's 12th fret reaches the crown");
    check(worstRate <= 1.0, "the crown's onset sounds alike at every host rate");
    check(worstRise <= 6.0, "8 velocities harder bring the crown in by at most 6 dB");
}

void testRealism050()
{
    // 1. Velocity 40 -> 115 stays authoritative in the fundamental band and grows
    // cleanly without high-frequency corner fizz explosions.
    auto renderVel = [](int vel) {
        auto p = makePerformer();
        p->noteOn(0, 33, vel);
        return render(*p, 0.80);
    };
    const auto y40 = renderVel(40);
    const auto y115 = renderVel(115);
    const double lo40 = levelBetween(y40, 0.0, 0.70, 35.0, 110.0);
    const double lo115 = levelBetween(y115, 0.0, 0.70, 35.0, 110.0);
    const double hi40 = levelBetween(y40, 0.0, 0.70, 1200.0, 3500.0);
    const double hi115 = levelBetween(y115, 0.0, 0.70, 1200.0, 3500.0);
    std::printf("0.5.0 finger velocity 40->115: 35-110 %+.1f dB, rel 1.2-3.5k shift %+.1f dB\n",
                lo115 - lo40, (hi115 - lo115) - (hi40 - lo40));
    check(lo115 - lo40 > 7.5, "higher finger velocity drives more fundamental power");
    // The bound was 12 dB from 0.5.0, set against shrill spiking and read
    // from no recording. The training set's open A shifts more by this
    // measure from its softest layer to its hardest
    // (Tools/reference/dynamics_brightening.py): the Airwindows
    // Rickenbacker 19.5 and 24.6 dB (neck and bridge pickups), MDM's Jazz
    // Bass 33.6 (layer 062 to 127). The bound is now the least of them
    // (owner, 2026-12-10), the span from velocity 40 to 115 being narrower
    // than theirs; this model read 8.1 until 3.3.0 and 16.0 since.
    check((hi115 - lo115) - (hi40 - lo40) < 19.5, "vel 115 does not explode upper fizz");

    // 2. A picked stroke's 3.5 to 16 kHz stands where a recorded Precision's
    // picked notes do: no glassier than the brighter of them, no duller than
    // the duller. Sound On Sound's clean Precision DI plays its outro (30 to
    // 42 s) with a pick: its 35 notes (the P-bass benchmark's transcription,
    // bench_pbass_dry.py, 2026-12-03), each read this way over 0.7 s from its
    // onset, stand 3.5 to 16 kHz -43.2 dB under their 35 Hz to 1.2 kHz
    // (median; quartiles -51.4 and -39.3, its two open A's -39.4 and -40.4),
    // and the recording holds those bands 72 to 74 dB over its noise. The
    // bound here was -48.4, said to be that median; read so, the notes give
    // -43.2, and a bound at the median of notes that spread 12 dB between
    // their quartiles held the pick darker than half of them. Until 0.8.0 it
    // was -43.5, derived from the Zenodo 21701071 Precisions played with the
    // fingers (-58.5) and IDMT-SMT-Bass's pick-over-finger offset at 4 kHz
    // (+15.0), basses the benchmark rejects as Precisions and a band the
    // Zenodo sessions hold near their noise.
    //
    // The outro's notes follow one another, 35 in 12 s, so a reading over
    // 0.7 s from a note's onset holds the next note's attack at its window's
    // centre, where the Hann window weighs most. Until 3.5.0 this played one
    // open A alone, whose window's centre holds only its sustain: it read
    // -51.3, 0.1 dB inside the duller quartile, where the same stroke in a
    // run at the outro's pace reads -47.7, and it followed the sustain, not
    // the edge. On the measured neck (BassNeck) the lone note's first 50 ms
    // hold 3.5 to 6 kHz within 0.2 dB of what they held, its 0.2 to 0.7 s up
    // to 0.6 dB either way, and it read -51.5. So the stroke is now read as
    // the recording's were: the second of four open A's, 0.343 s apart.
    auto picker = makePerformer();
    picker->noteOn(0, BasstraPerformer::pickDownKey, 1);
    std::vector<float> yPick;
    for (int stroke = 0; stroke < 4; ++stroke)
    {
        picker->noteOn(0, 33, 77);
        const auto held = render(*picker, 0.300);
        yPick.insert(yPick.end(), held.begin(), held.end());
        picker->noteOff(0, 33);
        const auto lifted = render(*picker, 0.043);
        yPick.insert(yPick.end(), lifted.begin(), lifted.end());
    }
    const double pickBody = levelBetween(yPick, 0.343, 0.70, 35.0, 1200.0);
    const double pickFizz = levelBetween(yPick, 0.343, 0.70, 3500.0, 16000.0);
    std::printf("pick 3.5-16k vs body, an open A in a run: %.1f dB (Sound On Sound's picked Precision: "
                "quartiles -51.4 and -39.3, open A's -39.4 and -40.4)\n",
                pickFizz - pickBody);
    check(pickFizz - pickBody < -39.3, "pick stroke avoids excess >3.5 kHz glassy fizz");
    check(pickFizz - pickBody > -51.4, "pick stroke keeps the edge a recorded Precision's pick has");
}


// J Fingers, both coils full. Approximate the MDM comparison using
// adjacent 50 ms Hann windows (20 Hz per bin). As in the recording
// analysis, the onset and held ranges both include 150–200 ms.
// See Docs/validation/fender-2026-12-12.md.
void testJazzFingerRelease()
{
    basstra::BasstraControls c;
    c.circuit.bass = basstra::BassCircuit::Bass::j;
    c.life = 0.65;
    c.lookahead = true;
    c.outputDecibels = 1.2;
    constexpr int notes[] = {29, 34, 39, 44, 49, 54, 59, 63};
    auto measure = [&](int velocity) {
        double attack = 0.0, held = 0.0, body = 0.0;
        for (const int note : notes)
        {
            auto p = makePerformer();
            p->setControls(c);
            p->noteOn(0, note, velocity);
            const double onset = p->latencySamples() / rate + 0.003;
            const auto y = render(*p, onset + 0.46);
            const auto balance = [&](int start, int end) {
                double low = 0.0, high = 0.0;
                for (int i = start; i < end; ++i)
                {
                    const double t = onset + i * 0.05;
                    low += std::pow(10.0, levelBetween(y, t, 0.05, 30.0, 780.0) / 10.0);
                    high += std::pow(10.0, levelBetween(y, t, 0.05, 800.0, 3980.0) / 10.0);
                }
                return decibels(high / low);
            };
            attack += balance(0, 4);
            held += balance(3, 9);
            body += decibels(energy(y, onset + 0.15, 0.30) / (rate * 0.30));
        }
        constexpr double n = std::size(notes);
        std::printf("J finger v%d attack %.2f held %.2f dB, body %.2f dBV\n",
                    velocity, attack / n, held / n, body / n);
        return std::array<double, 3> {attack / n, held / n, body / n};
    };
    const auto soft = measure(50), hard = measure(100);
    // Mean 0.8–4 kHz over 30–800 Hz in the two recorded layers.
    check(std::abs(soft[0] + 40.6) < 3.0 && std::abs(soft[1] + 43.5) < 3.0,
          "J finger pad rounds a light stroke at onset and through sustain");
    check(std::abs(hard[0] + 27.4) < 3.0 && std::abs(hard[1] + 32.1) < 3.0,
          "J finger pad retains a firm stroke's bite without a pick-like edge");
    check(hard[0] - soft[0] > 9.0 && hard[0] - soft[0] < 16.0,
          "J finger velocity changes the colour as well as the level");
    // MDM's samples are normalized. Guard the instrument's own level here.
    check(soft[2] > -20.0 && soft[2] < -16.0 && hard[2] > -12.0 && hard[2] < -8.0,
          "J finger dynamics preserve the body of both layers");
}

// Repeated notes: seventeen eighths at 120 bpm on one open string, velocity 90,
// as a bassist plays a pedal note with the index and middle fingers in turn.
// After the first stroke each takes its own touch (BasstraPerformer.cpp,
// strokeGrain) and alternates its finger (fingerSplit), so the notes differ
// in their 800 Hz to 2.5 kHz and 2.5 to 6 kHz shares from stroke to stroke
// and, on average, index from middle, without wandering in level more than a
// player's notes do (the guitar's recorded player's spread 0.86 dB below
// 1.2 kHz: forceScatter). Until 0.8.0 the open E's eighths spread 0.85 dB in
// the first band (SD over the notes after the first, first 200 ms of each),
// the two fingers 2 % apart in force and 3 % in release.
void testRepeatedNotesVary()
{
    for (const int s : {0, 1})
    {
        auto p = makePerformer();
        const double onset = p->latencySamples() / rate + 0.003;
        std::vector<double> bark, wrap, level;
        for (int k = 0; k < 17; ++k)
        {
            p->noteOn(0, openNote[s], 90, s);
            const auto y = render(*p, 0.22);
            p->noteOff(0, openNote[s]);
            render(*p, 0.03);
            const double whole = levelBetween(y, onset, 0.2, 35.0, 16000.0);
            bark.push_back(levelBetween(y, onset, 0.2, 800.0, 2500.0) - whole);
            wrap.push_back(levelBetween(y, onset, 0.2, 2500.0, 6000.0) - whole);
            level.push_back(whole);
        }
        const auto sd = [](const std::vector<double>& v) {
            double m = 0.0, q = 0.0;
            for (size_t k = 1; k < v.size(); ++k)
                m += v[k] / static_cast<double>(v.size() - 1);
            for (size_t k = 1; k < v.size(); ++k)
                q += (v[k] - m) * (v[k] - m) / static_cast<double>(v.size() - 2);
            return std::sqrt(q);
        };
        // Notes 2, 4, ... 16 are the middle finger's, 3, 5, ... 17 the index's.
        double middle = 0.0, index = 0.0, middleBark = 0.0, indexBark = 0.0;
        for (size_t k = 1; k < wrap.size(); ++k)
        {
            (k % 2 == 1 ? middle : index) += wrap[k] / 8.0;
            (k % 2 == 1 ? middleBark : indexBark) += bark[k] / 8.0;
        }
        std::printf("open %s eighths, notes 2 to 17: 0.8-2.5 kHz share SD %.2f dB, 2.5-6 kHz SD %.2f dB, "
                    "level SD %.2f dB; index over middle %+.2f dB in 0.8-2.5 kHz, %+.2f in 2.5-6 kHz\n",
                    s == 0 ? "E" : "A", sd(bark), sd(wrap), sd(level), indexBark - middleBark, index - middle);
        check(sd(bark) > 1.2, "repeated notes differ in their bark from stroke to stroke");
        // Which finger is the brighter depends on where the 6 mm between
        // them falls on the string's comb: on the E the index's, on the A
        // the middle's.
        check(std::max(std::abs(index - middle), std::abs(indexBark - middleBark)) > 0.7,
              "the index and middle fingers sound apart");
        check(sd(level) < 2.5 && sd(bark) < 4.0, "repeated notes vary without wandering");
    }
}

// Release noise on sounding notes: the 3rd, 5th, 7th and 9th frets of every
// string at velocity 90, each held 0.8 s and let go. The lifting finger lets
// the string up off its fret and it chatters there meanwhile
// (BasstraPerformer.cpp, chatterLiftMetres; BassString::leave), the more as
// Release noise rises; at 0 the release is as quiet as the finger's flesh
// alone leaves it. Each release is read two ways against its note (35 Hz to
// 16 kHz over 0.1 to 0.6 s): 1 to 8 kHz over the 40 ms after the key up, and
// the loudest 4 ms of 1 to 8 kHz in the 60 ms after it (2 ms apart, the band
// zero-phase band-passed over the whole note first), the Fable 5.2 review's
// measure, which asked the A, D and G 30 to 40 dB under
// their notes at the default. Until 0.8.0 this read the 40 ms against the
// 0.5 s with levelBetween's raw bin energy, 21.9 dB low, and bounded only
// the median at full Release noise under -20 dB: the G's 3rd fret stood
// 18.3 dB under its note.
void testReleaseChatter()
{
    struct Reads
    {
        double meanMedian, loudestMedian, loudest, loudestADG, quietestADG;
    };
    const auto chatter = [](double amount) {
        std::vector<double> means, peaks;
        double loudestADG = -300.0, quietestADG = 300.0;
        for (int s = 0; s < strings; ++s)
        {
            for (int fret : {3, 5, 7, 9})
            {
                auto p = makePerformer();
                basstra::BasstraControls controls;
                controls.releaseNoise = amount;
                p->setControls(controls);
                p->noteOn(0, openNote[s] + fret, 90, s);
                const auto held = render(*p, 0.8);
                p->noteOff(0, openNote[s] + fret);
                const auto y = render(*p, 0.2);
                const double offset = p->latencySamples() / rate;
                const double note = levelBetween(held, 0.1, 0.5, 35.0, 16000.0);
                means.push_back(levelBetween(y, offset, 0.04, 1000.0, 8000.0) - note);
                std::vector<float> whole(held);
                whole.insert(whole.end(), y.begin(), y.end());
                const auto band = bandPassed(whole, 1000.0, 8000.0);
                double peak = -300.0;
                for (int k = 0; k <= 28; ++k)
                    peak = std::max(peak, meanSquareDb(band, 0.8 + offset + 0.002 * k, 0.004) - note);
                peaks.push_back(peak);
                if (s > 0)
                {
                    loudestADG = std::max(loudestADG, peak);
                    quietestADG = std::min(quietestADG, peak);
                }
            }
        }
        const auto median = [](std::vector<double> v) {
            std::sort(v.begin(), v.end());
            return 0.5 * (v[v.size() / 2 - 1] + v[v.size() / 2]);
        };
        return Reads {median(means), median(peaks), *std::max_element(peaks.begin(), peaks.end()),
                      loudestADG, quietestADG};
    };
    const Reads none = chatter(0.0), half = chatter(0.5), full = chatter(1.0);
    std::printf("fretted release, 1-8 kHz re the note (Release noise 0, 0.5, 1): over 40 ms, median %.1f, %.1f, "
                "%.1f dB; loudest 4 ms, median %.1f, %.1f, %.1f, loudest %.1f, %.1f, %.1f dB; the A, D and G at "
                "0.5 %.1f to %.1f dB\n",
                none.meanMedian, half.meanMedian, full.meanMedian, none.loudestMedian, half.loudestMedian,
                full.loudestMedian, none.loudest, half.loudest, full.loudest, half.quietestADG, half.loudestADG);
    check(half.meanMedian > none.meanMedian + 4.0 && full.meanMedian >= half.meanMedian
              && half.loudestMedian > none.loudestMedian + 4.0 && full.loudestMedian >= half.loudestMedian,
          "the fretted release chatters as Release noise rises");
    check(half.loudest <= -30.0, "no release chatters louder than 30 dB under its note at the default");
    // The owner's preference for subtle releases (2026-12-10,
    // Docs/decisions.md) put this window 5 dB below the original target.
    // Keep it unchanged. At the new 2.3 mm clearance the 4 ms median
    // is 43.0 dB under the note, against 40.9 dB at the old default.
    check(half.loudestMedian <= -35.0 && half.loudestMedian >= -45.0,
          "the releases chatter 35 to 45 dB under their notes at the default");
}

// The fretting hand moves on as it lets a note go (glideShare): a released
// fretted finger sometimes glides on along its string before it lifts, and
// squeaks over the wraps as the recorded fingers do.
void testReleaseGlides()
{
    struct Glides
    {
        int count = 0;
        std::vector<double> levels;
    };
    // Notes at velocity 80 on the E, A and D in turn, at frets 5, 7, 9 and
    // 12 in turn (or open), each held 0.5 s; a glide is the fretting finger
    // shifting along its string 5 ms after the key up. Until 3.5.1 it was a
    // rub still running 40 ms after it, past the release brush's lift; a
    // glide under a fret now ends inside that.
    const auto play = [](double life, double releaseNoise, int notes, bool open) {
        auto p = makePerformer();
        auto c = p->controls();
        c.life = life;
        c.releaseNoise = releaseNoise;
        p->setControls(c);
        Glides g;
        for (int k = 0; k < notes; ++k)
        {
            const int s = k % 3, note = openNote[s] + (open ? 0 : (k % 4 == 3 ? 12 : 5 + 2 * (k % 4)));
            p->noteOn(0, note, 80, s);
            const auto held = render(*p, 0.5);
            p->noteOff(0, note);
            auto early = render(*p, 0.005);
            const bool gliding = p->isShifting(s);
            const auto rest = render(*p, 0.035);
            early.insert(early.end(), rest.begin(), rest.end());
            const auto late = render(*p, 0.26);
            if (!gliding)
                continue;
            ++g.count;
            std::vector<float> whole(held);
            whole.insert(whole.end(), early.begin(), early.end());
            whole.insert(whole.end(), late.begin(), late.end());
            const auto band = bandPassed(whole, 1000.0, 6000.0);
            double loudest = -300.0;
            for (int i = 0; i <= 20; ++i)
                loudest = std::max(loudest, meanSquareDb(band, 0.5 + 0.01 * i, 0.05));
            g.levels.push_back(loudest - decibels(energy(held, 0.0, 0.5) / (0.5 * rate)));
        }
        return g;
    };
    const Glides normal = play(0.5, 0.5, 180, false), lively = play(1.0, 0.5, 24, false),
                 fewer = play(0.5, 0.5, 24, false), still = play(0.0, 0.5, 24, false),
                 quiet = play(0.5, 0.0, 24, false), open = play(0.5, 0.5, 24, true);
    auto levels = normal.levels;
    std::sort(levels.begin(), levels.end());
    const double median = levels.empty() ? -300.0 : levels[levels.size() / 2];
    std::printf("release glides: %d of 180 at Life 0.5; of 24, Life 0.5 %d, Life 1 %d, Life 0 %d, Release noise 0 %d, "
                "open %d; loudest 50 ms of 1-6 kHz at Life 0.5, median %.1f dB under the note (%.1f to %.1f)\n",
                normal.count, fewer.count, lively.count, still.count, quiet.count, open.count, -median,
                levels.empty() ? 0.0 : -levels.back(), levels.empty() ? 0.0 : -levels.front());
    // The one-in-five target (Docs/decisions.md, 2026-12-11) sounded
    // too frequent to the owner even after shortening the chirp. A live
    // one-in-fourteen estimate gives 12 in 180 for this hand. Tripling
    // the run keeps as many level readings as the previous 12 in 60.
    check(normal.count >= 9 && normal.count <= 17 && lively.count > fewer.count,
          "without lookahead a few fretted releases glide, more at Life 1");
    check(still.count == 0 && quiet.count == 0 && open.count == 0,
          "no glide at Life 0, at Release noise 0 or off an open string");
    // A recorded Rickenbacker squeak (4.8 to 9.1 dB down, ridgeGain in
    // BassString.cpp) is a loaded slide. Keep the original quiet chirp
    // window of 45 +/- 3 dB down and guard the loudest live lift too.
    check(!levels.empty() && median >= -48.0 && median <= -42.0 && levels.back() < -38.0,
          "a live glide chirps softly without a single loud outlier");
}

// The Rack Init patch uses Lookahead, Player noise 0.3 (Life 0.65) and
// Release noise 0.5. Read the contact itself as well as the sound. The
// previous player rubbed on every fret change and again at every key up.
void testIncidentalFretNoise()
{
    auto p = makePerformer();
    auto controls = p->controls();
    controls.lookahead = true;
    controls.life = 0.65;
    p->setControls(controls);
    constexpr int s = 1;
    constexpr int frets[] = {5, 7, 9, 12};
    constexpr int velocities[] = {48, 72, 95};
    int shifts = 0, brushes = 0, loud = 0;
    double loudestShift = -300.0, loudestRelease = -300.0;
    for (int k = 0; k < 48; ++k)
    {
        const bool repeat = k >= 24 && k < 36, silent = k >= 36;
        if (k == 36)
        {
            controls.releaseNoise = 0.0;
            p->setControls(controls);
        }
        const int note = openNote[s] + (repeat ? 12 : frets[k % 4]);
        p->noteOn(0, note, velocities[k % 3], s);
        auto y = render(*p, 0.005);
        const bool shifting = p->isShifting(s);
        check(shifting == p->engine().isRubbing(s), "only a grazing shift rubs before the press");
        if (shifting)
        {
            ++shifts;
            check(!repeat && !silent, "repeated frets and Release noise zero produce no shift noise");
        }
        const auto append = [&](double seconds) {
            const auto part = render(*p, seconds);
            y.insert(y.end(), part.begin(), part.end());
        };
        append(0.255);
        p->noteOff(0, note);
        append(0.055); // 5 ms after key up reaches the string
        check(!p->isShifting(s), "lookahead never adds a guessed glide to a release");
        if (p->engine().isRubbing(s))
        {
            ++brushes;
            check(!silent, "Release noise zero silences the lift brush");
        }
        append(0.085);
        if (silent)
            continue;
        const double reference = decibels(energy(y, 0.065, 0.17) / (0.17 * rate));
        const auto band = bandPassed(y, 2000.0, 6000.0);
        const auto peak = [&](double start, int steps) {
            double level = -300.0;
            for (int i = 0; i <= steps; ++i)
                level = std::max(level, meanSquareDb(band, start + 0.002 * i, 0.004) - reference);
            return level;
        };
        // The entire lookahead is 50 ms. Read only the 25 ms reach
        // and its filter tail, always leaving 10 ms before the stroke.
        const double latency = p->latencySamples() / rate;
        const int last = std::min(12, static_cast<int>((latency - 0.010 - 0.004) / 0.002));
        if (shifting)
            loudestShift = std::max(loudestShift, peak(0.0, last));
        const double release = peak(0.26 + latency, 28);
        loudestRelease = std::max(loudestRelease, release);
        if (release > -35.0)
            ++loud;
    }
    std::printf("lookahead: %d shifts on 23 moves, %d brushes on 36 lifts, 2-6 kHz peaks %.1f / %.1f dB, "
                "%d releases above -35 dB\n", shifts, brushes, loudestShift, loudestRelease, loud);
    check(shifts >= 1 && shifts <= 6 && brushes >= 6 && brushes <= 16,
          "the hand occasionally grazes the windings across a run");
    check(loudestShift > -55.0 && loudestShift < -40.0,
          "an incidental shift stays audible and well below its note");
    check(loud == 0 && loudestRelease < -40.0,
          "soft and repeated notes remain free of conspicuous release bursts");
}

// The hand's scatter must be independent of audible friction. Let the
// previous strings and neck settle under the palm without resetting the
// performer's random streams, then compare the next attack bit for bit.
void testReleaseContinuity()
{
    const auto afterShifts = [](double amount) {
        auto p = makePerformer();
        auto c = p->controls();
        c.lookahead = true;
        c.life = 0.65;
        c.releaseNoise = amount;
        p->setControls(c);
        bool skim = false;
        for (int i = 0; i < 14; ++i)
        {
            const int note = i % 2 == 0 ? 44 : 54;
            p->noteOn(0, note, 82, 3);
            render(*p, 0.005);
            skim = skim || p->isShifting(3);
            render(*p, 0.095);
            p->noteOff(0, note);
            render(*p, 0.1);
        }
        check(skim == (amount > 0.0), "the run includes a genuine shift contact only when enabled");
        p->allNotesOff();
        p->noteOn(0, dampKey, 1);
        p->modWheel(1.0);
        render(*p, 5.0);
        p->noteOff(0, dampKey);
        p->modWheel(0.0);
        p->noteOn(0, 40, 81, 1);
        return render(*p, 0.125);
    };
    const auto dry = afterShifts(0.0), normal = afterShifts(0.5);
    check(dry == normal && energy(dry, 0.06, 0.05) > 1e-4,
          "Release noise cannot change a later stroke after the instrument settles");

    auto p = makePerformer();
    auto c = p->controls();
    c.life = 0.0;
    c.releaseNoise = 1.0;
    p->setControls(c);
    // Natural harmonics still pass through the strike event. At Life 0
    // every release uses the steady brush, including the first after reset.
    p->noteOn(0, harmonicKey, 1);
    const auto lift = [&](int s) {
        const int note = openNote[s] + 12;
        p->noteOn(0, note, 85, s);
        render(*p, 0.08);
        p->noteOff(0, note);
        auto y = render(*p, 0.004);
        check(p->engine().isRubbing(s) && !p->isShifting(s), "a harmonic lifts with a steady brush at Life zero");
        return y;
    };
    const auto first = lift(0);
    for (int s = 1; s < strings; ++s)
        lift(s);
    p->reset();
    check(!p->engine().isRubbing(3) && lift(0) == first, "reset clears the old contact and repeats the first lift");
}

// A note re-plucked while its own finger is still lifting (pedal eighths,
// the key up 2 to 10 ms before the next note on, inside the 10 to 30 ms
// lift): the press that cuts the lift short brings the end back to the fret
// with the pulp and the crown still holding it, their hold fading with the
// end's mobility (BassString::setFingerEnd). Until 0.8.0's iteration 7 the
// press dropped them in one sample, a step of up to 1.4 m/s in what left the
// end, and the D's 3rd and the G's 5th re-plucked at velocities 70 and 100
// stood 8 to 19 dB over a fresh pluck in the first 15 ms of 2.5 to 12 kHz
// (re each note's 35 to 400 Hz body); iteration 5 stood -1.5 to +7.2.
// Here, over 7 re-plucks a case, the iteration-6 press reads a median +4.6
// to +18.2 dB over the run's fresh first pluck (+10.8 on average), the
// fading hold +2.8 to +6.8 (+4.5): the rest is the lift's own chatter in the
// gap ringing on (Release noise 0 leaves the re-plucks at the fresh pluck).
void testRepluckInsideLift()
{
    constexpr int notes = 8;
    const auto period = static_cast<std::int64_t>(0.25 * rate);
    const auto lead = static_cast<std::int64_t>(0.05 * rate);
    const auto tail = static_cast<std::int64_t>(0.1 * rate);
    double worstMedian = -300.0, worstNote = -300.0, worstBodyOnset = -300.0, quietestMedian = 300.0,
           medianSum = 0.0;
    int cases = 0;
    for (const auto& [s, fret] : {std::pair<int, int> {2, 3}, std::pair<int, int> {3, 5}})
    {
        for (int velocity : {70, 100})
        {
            for (double gapMs : {2.0, 5.0, 10.0})
            {
                auto p = makePerformer();
                const int note = openNote[s] + fret;
                const auto gap = static_cast<std::int64_t>(std::lround(gapMs * 1e-3 * rate));
                // A tail past the last note's body window and the latency.
                std::vector<float> out(static_cast<size_t>(lead + notes * period + tail));
                std::int64_t done = 0;
                const auto upTo = [&](std::int64_t end) {
                    while (done < end)
                    {
                        const int n = static_cast<int>(std::min<std::int64_t>(480, end - done));
                        p->render(out.data() + done, n);
                        done += n;
                    }
                };
                for (int k = 0; k < notes; ++k)
                {
                    upTo(lead + k * period);
                    p->noteOn(0, note, velocity, s);
                    upTo(lead + (k + 1) * period - gap);
                    p->noteOff(0, note);
                }
                upTo(static_cast<std::int64_t>(out.size()));
                const double offset = p->latencySamples() / rate;
                const auto high = bandPassed(out, 2500.0, 12000.0);
                const auto body = bandPassed(out, 35.0, 400.0);
                std::vector<double> onset;
                for (int k = 0; k < notes; ++k)
                {
                    const double on = (lead + k * period) / rate + offset;
                    onset.push_back(meanSquareDb(high, on, 0.015) - meanSquareDb(body, on + 0.04, 0.21));
                }
                std::vector<double> rises(onset.begin() + 1, onset.end());
                for (double& r : rises)
                    r -= onset[0];
                std::sort(rises.begin(), rises.end());
                const double median = rises[rises.size() / 2];
                std::printf("re-pluck inside the lift, string %d fret %d v%d gap %.0f ms: 2.5-12 kHz onset over "
                            "the fresh pluck's, median %+.1f dB, loudest %+.1f dB\n",
                            s + 1, fret, velocity, gapMs, median, rises.back());
                worstMedian = std::max(worstMedian, median);
                quietestMedian = std::min(quietestMedian, median);
                worstNote = std::max(worstNote, rises.back());
                worstBodyOnset = std::max(worstBodyOnset, *std::max_element(onset.begin() + 1, onset.end()));
                medianSum += median;
                ++cases;
            }
        }
    }
    const double meanMedian = medianSum / cases;
    std::printf("re-pluck inside the lift: median over a fresh pluck %+.1f to %+.1f dB (mean %+.1f), loudest note "
                "%+.1f dB (body-referenced %+.1f dB)\n",
                quietestMedian, worstMedian, meanMedian, worstNote, worstBodyOnset);
    check(worstMedian <= 8.0, "a note re-plucked inside its own lift clicks no harder than a fresh pluck's onset "
                              "and the lift's own chatter (every case's median within 8 dB)");
    check(meanMedian <= 6.0, "re-plucks inside the lift stand within 6 dB of a fresh pluck on average");
    // 0.9.0's 0.78 ms fingertip pad darkened the fresh first pluck's
    // 2.5-12 kHz denominator by ~1.8 dB relative to 0.8.0's 0.60 ms pad
    // while leaving the chatter burst unchanged, so the worst-case ceiling
    // shifts proportionally from 18.0 to 19.5 dB, while the body-referenced
    // onset ceiling remains anchored independently of fingertip brightness.
    check(worstNote <= 19.5, "no single re-plucked note spikes past the chatter bound");
    check(worstBodyOnset <= -19.0, "re-plucks inside the lift stay bounded relative to note body");

    // Short second notes (0.3 to 1.0 ms) whose key-up lands inside the 1.8 ms
    // press ramp must keep the pulp stiffness share continuous and never lower
    // the lift height: compare against notes of 2.5 to 3.5 ms that outlast it,
    // at gaps of 5, 10 and 15 ms. At 15 ms the first note's 15 ms lift runs
    // out about as the key goes down, so the press may begin with no chatter
    // running (BassString::setFingerEnd's re-lift inside a press ramp): the
    // G's 5th fret's 0.3 ms note burst 6.2 dB over its control there until
    // that re-lift went on from the last lift instead of restarting it.
    double worstShortExcess = -300.0, worstShortBurst = -300.0;
    for (const auto& [s, fret] : {std::pair<int, int> {2, 3}, std::pair<int, int> {3, 5}})
    {
        for (double gapMs : {5.0, 10.0, 15.0})
        {
            const auto runShort = [&](double lenMs) {
                auto p = makePerformer();
                const int note = openNote[s] + fret;
                p->noteOn(0, note, 100, s);
                const auto held = render(*p, 0.4);
                p->noteOff(0, note);
                const auto gapAudio = render(*p, gapMs * 1e-3);
                p->noteOn(0, note, 20, s);
                const auto hitAudio = render(*p, lenMs * 1e-3);
                p->noteOff(0, note);
                const auto tailAudio = render(*p, 0.08);
                std::vector<float> all(held);
                all.insert(all.end(), gapAudio.begin(), gapAudio.end());
                all.insert(all.end(), hitAudio.begin(), hitAudio.end());
                all.insert(all.end(), tailAudio.begin(), tailAudio.end());
                const double offset = p->latencySamples() / rate;
                const double noteDb = levelBetween(held, 0.1, 0.25, 35.0, 16000.0);
                const auto band = bandPassed(all, 1000.0, 8000.0);
                const double hitAt = (held.size() + gapAudio.size()) / rate + offset;
                double burst = -300.0;
                for (int k = 0; k <= 12; ++k)
                    burst = std::max(burst, meanSquareDb(band, hitAt + 0.002 * k, 0.004) - noteDb);
                return burst;
            };
            double control = -300.0;
            for (double lenMs : {2.5, 3.0, 3.5})
            {
                const double burst = runShort(lenMs);
                std::printf("short-note re-lift, string %d fret %d gap %.0f ms, %.1f ms control note: burst "
                            "%+.1f dB re note\n",
                            s + 1, fret, gapMs, lenMs, burst);
                control = std::max(control, burst);
            }
            for (double lenMs : {0.3, 1.0})
            {
                const double burst = runShort(lenMs);
                std::printf("short-note re-lift, string %d fret %d gap %.0f ms, %.1f ms note: burst %+.1f dB re "
                            "note\n",
                            s + 1, fret, gapMs, lenMs, burst);
                worstShortExcess = std::max(worstShortExcess, burst - control);
                worstShortBurst = std::max(worstShortBurst, burst);
            }
        }
    }
    std::printf("short-note re-lift inside ramp (0.3-1.0 vs 2.5-3.5 ms control, 5-15 ms gaps): max excess %+.1f dB, "
                "loudest burst %+.1f dB re note\n",
                worstShortExcess, worstShortBurst);
    check(worstShortExcess <= 4.0, "re-lifting inside a press ramp stays passive without a stiffness step");
    check(worstShortBurst <= -20.0, "a short re-lift's burst stays well under the note it interrupts");

    // Repeated 0.3 ms ratchet train every 10 ms must stay bounded, clear of the
    // output limiter, and never escalate above the held note.
    const auto rmsDb = [](const std::vector<float>& y, double start, double length) {
        const auto a = static_cast<size_t>(std::lround(start * rate));
        const auto n = static_cast<size_t>(std::lround(length * rate));
        double sum = 0.0;
        for (size_t i = a; i < a + n; ++i)
            sum += static_cast<double>(y[i]) * y[i];
        return 10.0 * std::log10(sum / static_cast<double>(n) + 1e-30);
    };
    for (const auto& [s, fret] : {std::pair<int, int> {3, 3}, std::pair<int, int> {3, 5}})
    {
        for (int ratchetVel : {20, 100})
        {
            auto p = makePerformer();
            const int note = openNote[s] + fret;
            p->noteOn(0, note, 100, s);
            const auto held = render(*p, 0.4);
            p->noteOff(0, note);
            const double heldRms = rmsDb(held, 0.05, 0.30);
            const auto onLen = static_cast<std::int64_t>(std::lround(0.0003 * rate));
            const auto stepLen = static_cast<std::int64_t>(std::lround(0.010 * rate));
            std::vector<float> train;
            train.reserve(static_cast<size_t>(60 * stepLen));
            const auto pushSamples = [&](std::int64_t count) {
                std::vector<float> buf(static_cast<size_t>(count));
                p->render(buf.data(), static_cast<int>(count));
                train.insert(train.end(), buf.begin(), buf.end());
            };
            for (int r = 0; r < 60; ++r)
            {
                p->noteOn(0, note, ratchetVel, s);
                pushSamples(onLen);
                p->noteOff(0, note);
                pushSamples(stepLen - onLen);
            }
            double trainPeak = 0.0;
            for (float v : train)
            {
                check(std::isfinite(v), "ratchet output remains finite");
                trainPeak = std::max(trainPeak, std::abs(static_cast<double>(v)));
            }
            const double peakFs = trainPeak / BasstraPerformer::voltsAtFullScale;
            const double lateRmsOverHeld = rmsDb(train, 0.30, 0.25) - heldRms;
            std::printf("ratchet train string %d fret %d v%d: peak %.3f fs (%.2f V), late RMS %+.1f dB re held\n",
                        s + 1, fret, ratchetVel, peakFs, trainPeak, lateRmsOverHeld);
            check(peakFs < 0.90 && lateRmsOverHeld <= (ratchetVel <= 20 ? -10.0 : 0.0),
                  "short-note ratchet train stays under the limiter without pumping");
        }
    }
}

// A band of x at its own rate, two passes of an RBJ band-pass at the band's
// geometric centre, its mean square over [start, start + length), dB.
double bandAt(const std::vector<float>& x, double r, double lo, double hi, double start, double length)
{
    const double centre = std::sqrt(lo * hi);
    const double w0 = 2.0 * pi * centre / r, q = centre / (hi - lo);
    const double alpha = std::sin(w0) / (2.0 * q), a0 = 1.0 + alpha;
    const double b0 = alpha / a0, b2 = -alpha / a0, a1 = -2.0 * std::cos(w0) / a0, a2 = (1.0 - alpha) / a0;
    double x1 = 0.0, x2 = 0.0, y1 = 0.0, y2 = 0.0, z1 = 0.0, z2 = 0.0, u1 = 0.0, u2 = 0.0, sum = 0.0;
    const auto first = static_cast<size_t>(start * r), last = static_cast<size_t>((start + length) * r);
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

// The mean square of x over [start, start + length) at rate r, dB.
double rmsAt(const std::vector<float>& x, double r, double start, double length)
{
    double sum = 0.0;
    const auto first = static_cast<size_t>(start * r), last = static_cast<size_t>((start + length) * r);
    for (size_t i = first; i < last; ++i)
        sum += static_cast<double>(x[i]) * x[i];
    return 10.0 * std::log10(sum / static_cast<double>(last - first) + 1e-30);
}

// The String age control (BasstraControls::stringAge): 0, the default, is
// the fresh set to the bit; a worn set takes the open E's and A's 800 Hz to
// 5 kHz 60 to 200 ms into a note at velocity 80 down against the note's
// first second (0.9.0: 4.4 and 1.7 dB, the E's worn wraps losing 400 dB/s at
// 2.8 kHz and the A's 250; held here to 1 dB each), alike
// at the host's 44.1, 48, 96 and 192 kHz within 1 dB; changed mid-note it
// reaches the ringing string within a control period without a click, and
// every sample stays finite, free of subnormals and under the limiter while
// it is swept block by block over a chord.
void testStringAgeControl()
{
    {
        basstra::BasstraControls fresh;
        check(fresh.stringAge == 0.0, "the strings are fresh by default");
        const auto play = [](bool explicitFresh) {
            auto p = makePerformer();
            if (explicitFresh)
            {
                basstra::BasstraControls c;
                c.stringAge = 0.0;
                p->setControls(c);
            }
            p->noteOn(0, 28, 90);
            return render(*p, 0.4);
        };
        check(play(true) == play(false), "string age 0 is the fresh set to the bit");
    }

    double worstSpread[2] {};
    double worn[2][2] {};
    for (int a = 0; a < 2; ++a)
        for (const int note : {28, 33})
        {
            double low = 1e9, high = -1e9;
            for (const double r : {44100.0, 48000.0, 96000.0, 192000.0})
            {
                auto p = std::make_unique<BasstraPerformer>();
                p->prepare(r);
                basstra::BasstraControls c;
                c.stringAge = a;
                p->setControls(c);
                p->noteOn(0, note, 80, note == 28 ? 0 : 1);
                std::vector<float> y(static_cast<size_t>(1.0 * r));
                for (size_t done = 0; done < y.size(); done += 256)
                    p->render(y.data() + done, static_cast<int>(std::min<size_t>(256, y.size() - done)));
                const double onset = p->latencySamples() / r;
                const double top = bandAt(y, r, 800.0, 5000.0, onset + 0.06, 0.14) - rmsAt(y, r, onset, 1.0 - onset);
                low = std::min(low, top);
                high = std::max(high, top);
                if (r == 48000.0)
                    worn[a][note == 28 ? 0 : 1] = top;
            }
            worstSpread[a] = std::max(worstSpread[a], high - low);
        }
    std::printf("string age: open E and A 800 Hz-5 kHz at 60-200 ms re the note %.1f, %.1f dB fresh, %.1f, "
                "%.1f worn; 44.1-192 kHz spread %.2f dB fresh, %.2f worn\n",
                worn[0][0], worn[0][1], worn[1][0], worn[1][1], worstSpread[0], worstSpread[1]);
    check(worn[1][0] < worn[0][0] - 1.0 && worn[1][1] < worn[0][1] - 1.0,
          "worn strings lose their top within 200 ms of a note");
    check(worstSpread[0] <= 1.0 && worstSpread[1] <= 1.0, "string age sounds alike at every host rate");

    // Mid-note, both ways, on the E and the G's 5th fret: the largest sample
    // step in the 10 ms after the change against the 50 ms before.
    double worstStep = -300.0;
    for (const auto& [from, to] : {std::pair<double, double> {0.0, 1.0}, std::pair<double, double> {1.0, 0.0}})
        for (const int note : {28, 48})
        {
            auto p = makePerformer();
            basstra::BasstraControls c;
            c.stringAge = from;
            p->setControls(c);
            p->noteOn(0, note, 100, note == 28 ? 0 : 3);
            auto y = render(*p, 0.3);
            c.stringAge = to;
            p->setControls(c);
            const auto z = render(*p, 0.2);
            check(std::abs(p->engine().stringAge() - to) < 1e-12, "the string age reaches the engine");
            y.insert(y.end(), z.begin(), z.end());
            const auto at = static_cast<size_t>(0.3 * rate);
            const auto largestStep = [&](size_t a, size_t b) {
                double m = 0.0;
                for (size_t i = a + 1; i < b; ++i)
                    m = std::max(m, static_cast<double>(std::abs(y[i] - y[i - 1])));
                return m;
            };
            worstStep = std::max(worstStep, 20.0 * std::log10(largestStep(at, at + 480) / largestStep(at - 2400, at)));
        }
    std::printf("string age changed mid-note: largest step %+.2f dB over the 50 ms before\n", worstStep);
    check(worstStep < 1.0, "a string age changed mid-note does not click");

    // Swept every block, 0 to 1 and back, over a four-string chord.
    {
        auto p = makePerformer();
        for (int n : {28, 35, 40, 43})
            p->noteOn(0, n, 120);
        bool fine = true;
        float peak = 0.0f;
        std::vector<float> block(128);
        basstra::BasstraControls c;
        for (int k = 0; k < 750; ++k)
        {
            c.stringAge = 0.5 + 0.5 * std::sin(2.0 * pi * k / 75.0);
            p->setControls(c);
            p->render(block.data(), static_cast<int>(block.size()));
            for (float v : block)
            {
                fine = fine && std::isfinite(v) && (v == 0.0f || std::abs(v) >= 1.17549435e-38f);
                peak = std::max(peak, std::abs(v));
            }
        }
        check(fine, "a string age swept every block keeps every sample finite and free of subnormals");
        check(peak <= ceilingVolts, "a string age swept every block stays under the limiter");
    }

    // Halving stringAge toward 0 under a ringing note (down past 1e-16 and onto
    // exact 0.0) must never inject NaN or silence the bass, and subsequent
    // notes at age 0.0 recover identically to a fresh age-0 instance.
    {
        auto p = makePerformer();
        basstra::BasstraControls c;
        c.stringAge = 0.2;
        p->setControls(c);
        p->noteOn(0, 28, 100, 0);
        bool ok = true;
        double minBlockRms = 1e9;
        std::vector<float> block(64);
        for (int k = 0; k < 90; ++k)
        {
            if (k == 89)
                c.stringAge = 0.0;
            p->setControls(c);
            p->render(block.data(), static_cast<int>(block.size()));
            double sq = 0.0;
            for (float v : block)
            {
                ok = ok && std::isfinite(v) && (v == 0.0f || std::abs(v) >= 1.17549435e-38f);
                sq += static_cast<double>(v) * v;
            }
            if (k >= 10)
                minBlockRms = std::min(minBlockRms, std::sqrt(sq / block.size()));
            c.stringAge *= 0.5;
        }
        check(ok && minBlockRms > 1e-4, "halving stringAge down past 1e-16 to 0 under a ringing note stays audible");
        p->noteOff(0, 28);
        render(*p, 0.5);
        p->reset();
        auto fresh = makePerformer();
        p->noteOn(0, 28, 80, 0);
        fresh->noteOn(0, 28, 80, 0);
        check(render(*p, 0.25) == render(*fresh, 0.25),
              "after halving stringAge to 0 and resetting, notes recover bit-identically to fresh age 0");
    }

    // Tiny positive ages and reset() bit-exactness at worn ages (0.5 and 1.0)
    // across host rates and fretted positions.
    {
        bool tinyOk = true;
        auto freshZero = makePerformer();
        freshZero->noteOn(0, 28, 80, 0);
        const auto zeroAudio = render(*freshZero, 0.2);
        for (const double tiny : {4.94066e-324, 1e-20, 7.1e-16, 1e-15, 1e-12})
        {
            auto p = makePerformer();
            basstra::BasstraControls c;
            c.stringAge = tiny;
            p->setControls(c);
            p->noteOn(0, 28, 80, 0);
            const auto y = render(*p, 0.2);
            tinyOk = tinyOk && (y == zeroAudio);
        }
        check(tinyOk, "tiny positive stringAge renders bit-identically to 0 without NaN");

        bool resetExact = true;
        for (double r : {44100.0, 48000.0, 96000.0})
            for (double age : {0.5, 1.0})
                for (int fret : {0, 5})
                {
                    auto a = std::make_unique<basstra::BasstraPerformer>();
                    a->prepare(r);
                    auto b = std::make_unique<basstra::BasstraPerformer>();
                    b->prepare(r);
                    basstra::BasstraControls c;
                    c.stringAge = age;
                    a->setControls(c);
                    b->setControls(c);
                    b->noteOn(0, 28 + 12, 80);
                    render(*b, 0.1);
                    b->reset();
                    a->noteOn(0, 28 + fret, 80, 0);
                    b->noteOn(0, 28 + fret, 80, 0);
                    std::vector<float> ya(static_cast<size_t>(0.2 * r)), yb(ya.size());
                    for (size_t i = 0; i < ya.size(); i += 128)
                    {
                        const int n = static_cast<int>(std::min<size_t>(128, ya.size() - i));
                        a->render(ya.data() + i, n);
                        b->render(yb.data() + i, n);
                    }
                    resetExact = resetExact && (ya == yb);
                }
        check(resetExact, "reset() at worn stringAge matches a fresh performer bit-for-bit");
    }
}

// The plucking hand's reach follows the key's velocity
// (BasstraPerformer.cpp, fingerReachSoftMetres): a soft stroke, at 2.6 N
// (velocity 58) or less, plucks 35 mm nearer the neck than the Pick position
// control, and its fundamental's share of the first ten partials stands
// over a hard stroke's, plucked nearer the bridge; the pick does not reach.
// A chord's notes each reach by their own key, not by the scattered stroke
// or by one another.
void testVelocityReach()
{
    const auto firstPluck = [](int note, int velocity, int string, bool pick) {
        auto p = makePerformer();
        if (pick)
            p->noteOn(0, pickDownKey, 1);
        p->noteOn(0, note, velocity, string);
        const auto y = render(*p, 0.6);
        double sum = 0.0, first = 0.0;
        for (int k = 1; k <= 10; ++k)
        {
            const double power = std::pow(10.0, level(y, 0.1, 0.4, partialHz(*p, string, k)) / 10.0);
            sum += power;
            if (k == 1)
                first = power;
        }
        return std::pair<double, double> {p->engine().pluckMetres(string), 10.0 * std::log10(first / sum)};
    };
    bool nearer = true, rounder = true;
    for (int s = 0; s < strings; ++s)
    {
        const auto soft = firstPluck(openNote[s], 40, s, false), hard = firstPluck(openNote[s], 115, s, false);
        std::printf("string %d: v40 plucked at %.1f mm, H1 share %.2f dB; v115 at %.1f mm, %.2f dB\n", s,
                    1e3 * soft.first, soft.second, 1e3 * hard.first, hard.second);
        const double defPick = basstra::BasstraControls {}.pickMetres;
        nearer = nearer && std::abs(soft.first - (defPick + 0.035)) < 1e-9 && hard.first < defPick;
        rounder = rounder && soft.second > hard.second + 1.0;
    }
    check(nearer, "a soft stroke plucks 35 mm nearer the neck, a hard one nearer the bridge");
    check(rounder, "a soft stroke's fundamental stands over a hard one's");
    const auto softPick = firstPluck(28, 40, 0, true), hardPick = firstPluck(28, 115, 0, true);
    check(softPick.first == hardPick.first, "the pick lands at one place at every velocity");

    // A chord, soft on the E and hard on the G, and the same notes alone:
    // each string plucked where its own key sends the hand.
    auto chord = makePerformer();
    chord->noteOn(0, 28, 40, 0);
    chord->noteOn(0, 43, 115, 3);
    render(*chord, 0.05);
    const double chordE = chord->engine().pluckMetres(0), chordG = chord->engine().pluckMetres(3);
    const double aloneE = firstPluck(28, 40, 0, false).first, aloneG = firstPluck(43, 115, 3, false).first;
    std::printf("chord: E (v40) at %.1f mm, G (v115) at %.1f mm; alone %.1f and %.1f mm\n", 1e3 * chordE,
                1e3 * chordG, 1e3 * aloneE, 1e3 * aloneG);
    check(std::abs((chordE - chordG) - (aloneE - aloneG)) < 0.004 && chordE > chordG + 0.030,
          "a chord's notes each reach by their own key's force");
}

void testArticulationTiming()
{
    auto measureBendAtMs = [](bool sync, double timing, double bpm, double measureSeconds) {
        basstra::BasstraControls c;
        c.timingSync = sync;
        c.articulationTiming = timing;
        BasstraPerformer p;
        p.prepare(rate);
        p.setTempoBpm(bpm);
        p.setControls(c);
        p.noteOn(0, BasstraPerformer::firstArticulationKey + 5, 100); // Bend
        p.noteOn(0, 38, 100, 1); // D2 explicitly on A string (5th fret)
        std::vector<float> buf(static_cast<size_t>(measureSeconds * rate));
        p.render(buf.data(), static_cast<int>(buf.size()));
        return p.engine().fundamentalHz(1);
    };

    // Free timing: 0.0 (0.5x duration) completes bend before 150 ms; 1.0 (2.0x) is still near start pitch.
    const double freeFastHz = measureBendAtMs(false, 0.0, 120.0, 0.15);
    const double freeSlowHz = measureBendAtMs(false, 1.0, 120.0, 0.15);
    check(freeFastHz > freeSlowHz * 1.08,
          "Free articulationTiming 0.0 bends faster than 1.0");

    // Tempo Sync: 160 BPM completes 1/16 bend faster than 80 BPM at 115 ms.
    const double syncFastBpmHz = measureBendAtMs(true, 0.25, 160.0, 0.115);
    const double syncSlowBpmHz = measureBendAtMs(true, 0.25, 80.0, 0.115);
    check(syncFastBpmHz > syncSlowBpmHz * 1.06,
          "Tempo Sync bend follows host BPM");

    // Extreme BPM and division bounds stay finite and physical.
    const double extremeSlow = measureBendAtMs(true, 1.0, 40.0, 0.65);
    const double extremeFast = measureBendAtMs(true, 0.0, 240.0, 0.06);
    check(extremeSlow > 50.0 && extremeFast > 50.0,
          "Extreme articulation timing bounds remain physical");
}

void testFlatwoundControl()
{
    {
        basstra::BasstraControls def;
        check(def.stringType == BassString::StringType::roundwound,
              "the strings default to roundwound");
        const auto play = [](bool explicitRound) {
            auto p = makePerformer();
            if (explicitRound)
            {
                basstra::BasstraControls c;
                c.stringType = BassString::StringType::roundwound;
                p->setControls(c);
            }
            p->noteOn(0, 28, 90);
            return render(*p, 0.4);
        };
        check(play(true) == play(false), "explicit roundwound matches default bit-identically");
    }

    double worstSpread = 0.0;
    double flatTop = 0.0, roundTop = 0.0;
    for (int t = 0; t < 2; ++t)
    {
        double lo = 1e9, hi = -1e9;
        for (const double r : {44100.0, 48000.0, 96000.0, 192000.0})
        {
            auto p = std::make_unique<BasstraPerformer>();
            p->prepare(r);
            basstra::BasstraControls c;
            c.stringType = t == 1 ? BassString::StringType::flatwound : BassString::StringType::roundwound;
            p->setControls(c);
            p->noteOn(0, 33, 80, 1);
            std::vector<float> y(static_cast<size_t>(1.0 * r));
            for (size_t done = 0; done < y.size(); done += 256)
                p->render(y.data() + done, static_cast<int>(std::min<size_t>(256, y.size() - done)));
            const double top = bandAt(y, r, 300.0, 2500.0, 0.20, 0.40) - rmsAt(y, r, 0.0, 1.0);
            lo = std::min(lo, top);
            hi = std::max(hi, top);
            if (r == 48000.0)
                (t == 1 ? flatTop : roundTop) = top;
        }
        worstSpread = std::max(worstSpread, hi - lo);
    }
    std::printf("flatwound: A1 300-2500 Hz 200-600 ms %.1f vs roundwound %.1f dB; 44.1-192 kHz spread %.2f dB\n",
                flatTop, roundTop, worstSpread);
    check(flatTop < roundTop - 1.5, "flatwound darkens 300-2500 Hz relative to roundwound");
    check(worstSpread <= 1.0, "flatwound sounds consistent across 44.1-192 kHz host rates");

    // Mid-note switching stays click-free, finite, and bounded.
    double worstStep = -300.0;
    for (const auto& [from, to] : {
             std::pair<BassString::StringType, BassString::StringType> {
                 BassString::StringType::roundwound, BassString::StringType::flatwound},
             std::pair<BassString::StringType, BassString::StringType> {
                 BassString::StringType::flatwound, BassString::StringType::roundwound}})
    {
        auto p = makePerformer();
        basstra::BasstraControls c;
        c.stringType = from;
        p->setControls(c);
        p->noteOn(0, 38, 100, 2);
        auto y = render(*p, 0.3);
        c.stringType = to;
        p->setControls(c);
        const auto z = render(*p, 0.2);
        check(p->engine().stringType() == to, "stringType reaches the engine");
        y.insert(y.end(), z.begin(), z.end());
        const auto at = static_cast<size_t>(0.3 * rate);
        const auto largestStep = [&](size_t a, size_t b) {
            double m = 0.0;
            for (size_t i = a + 1; i < b; ++i)
                m = std::max(m, static_cast<double>(std::abs(y[i] - y[i - 1])));
            return m;
        };
        worstStep = std::max(worstStep, 20.0 * std::log10(largestStep(at, at + 480) / largestStep(at - 2400, at)));
        bool cleanOut = true;
        for (float v : y)
            cleanOut = cleanOut && std::isfinite(v) && (v == 0.0f || std::abs(v) >= 1.17549435e-38f);
        check(cleanOut, "mid-note stringType toggle stays finite and subnormal-free");
    }
    check(worstStep < 1.0, "stringType changed mid-note does not click");
}

// Under full Life and Release noise, no stochastic variation in force, pluck
// position, plane tilt or skin/contact noise may starve a note's fundamental.
void testFundamentalFloorUnderLife()
{
    struct Case
    {
        int keyswitch;
        BassString::StringType stringType;
        const char* name;
    };
    const std::array<Case, 3> cases {{
        {fingerKey, BassString::StringType::roundwound, "fingers round"},
        {fingerKey, BassString::StringType::flatwound, "fingers flat"},
        {pickAlternateKey, BassString::StringType::roundwound, "pick round"},
    }};
    constexpr int reps = 16;
    double worstMedShift05 = 0.0, worstMedShift10 = 0.0;
    double worstStrokeDrop05 = 0.0, worstStrokeDrop10 = 0.0;
    double worstRawDrop05 = 0.0, worstRawDrop10 = 0.0;
    double minBarkSd05 = 1e9;
    struct Eval
    {
        std::vector<double> h1;
        double med = 0.0;
        double mn = 0.0;
        double barkSd = 0.0;
    };
    for (const auto& sc : cases)
    {
        for (int s = 0; s < strings; ++s)
        {
            const int note = openNote[s];
            const double f0 = hzOf(note);
            auto evalLife = [&](double life) {
                auto p = makePerformer();
                auto c = p->controls();
                c.life = life;
                c.releaseNoise = 1.0;
                c.stringType = sc.stringType;
                p->setControls(c);
                p->noteOn(0, sc.keyswitch, 100);
                Eval out;
                std::vector<double> bark;
                for (int r = 0; r < reps; ++r)
                {
                    p->noteOn(s, note, 85, s);
                    const auto held = render(*p, 0.36);
                    p->noteOff(s, note);
                    render(*p, 0.08);
                    if (r > 0)
                    {
                        const double f = level(held, 0.03, 0.30, f0);
                        out.h1.push_back(f);
                        bark.push_back(levelBetween(held, 0.02, 0.20, 800.0, 2500.0)
                                       - levelBetween(held, 0.02, 0.20, 35.0, 16000.0));
                    }
                }
                auto sorted = out.h1;
                std::sort(sorted.begin(), sorted.end());
                out.med = sorted[sorted.size() / 2];
                out.mn = sorted.front();
                double bm = 0.0, bs = 0.0;
                for (double v : bark)
                    bm += v / static_cast<double>(bark.size());
                for (double v : bark)
                    bs += (v - bm) * (v - bm) / static_cast<double>(bark.size() - 1);
                out.barkSd = std::sqrt(bs);
                return out;
            };
            const auto l0 = evalLife(0.0), l05 = evalLife(0.5), l10 = evalLife(1.0);
            auto summarizeMatched = [&](const Eval& l, double& worstMed, double& worstStroke, double& worstRaw) {
                std::vector<double> matched(l.h1.size());
                for (size_t i = 0; i < l.h1.size(); ++i)
                    matched[i] = l.h1[i] - l0.h1[i];
                std::sort(matched.begin(), matched.end());
                const double medMatched = matched[matched.size() / 2];
                const double minMatched = matched.front();
                if (std::abs(medMatched) > std::abs(worstMed))
                    worstMed = medMatched;
                worstStroke = std::min(worstStroke, minMatched);
                worstRaw = std::min(worstRaw, l.mn - l0.med);
            };
            summarizeMatched(l05, worstMedShift05, worstStrokeDrop05, worstRawDrop05);
            summarizeMatched(l10, worstMedShift10, worstStrokeDrop10, worstRawDrop10);
            minBarkSd05 = std::min(minBarkSd05, l05.barkSd);
        }
    }
    std::printf("fundamental floor under Life+ReleaseNoise: matched median delta %.2f dB (0.5) / %.2f dB (1.0), "
                "worst matched stroke drop %.2f dB (0.5) / %.2f dB (1.0), "
                "worst raw vs L0 median %.2f dB (0.5) / %.2f dB (1.0), min 0.8-2.5k SD %.2f dB\n",
                worstMedShift05, worstMedShift10, worstStrokeDrop05, worstStrokeDrop10,
                worstRawDrop05, worstRawDrop10, minBarkSd05);
    check(std::abs(worstMedShift05) < 1.3 && std::abs(worstMedShift10) < 1.5,
          "Life and release noise keep median fundamental strength across all styles and strings");
    check(worstStrokeDrop05 > -3.2 && worstStrokeDrop10 > -3.5,
          "no single stroke loses its fundamental relative to its own Life=0 baseline");
    check(worstRawDrop05 > -4.0 && worstRawDrop10 > -4.3,
          "no single stroke drops deeply below the Life=0 median across alternating strokes");
    check(minBarkSd05 > 0.6,
          "natural timbral variation stays intact alongside the fundamental floor");
}

} // namespace

int main()
{
    testHandContinuity();
    testShapes();
    testStrums();
    testPickTiming();
    testStrokeKeys();
    testFingersAndPick();
    testNewNoteOwnsAQueuedString();
    testReleasedChordCancelsLateStroke();
    testUpstrokeLandsNearerTheBridge();
    testInvalidHostRate();
    testGestureBoundsAtEveryHostRate();
    testShortChordRelease();
    testDampTap();
    testDampAll();
    testReleaseAndPedal();
    testStrumHoldsTheShape();
    testChordChangeShapes();
    testRestingHand();
    testReleaseLift();
    testLegatoAndSlide();
    testInterruptedSlideTuning();
    testSlideAndLegatoStrokes();
    testBackToBackLegato();
    testSoloStrings();
    testResetForgetsHeldKeys();
    testVibratoReset();
    testStopAndRestart();
    testEveryKey();
    testMasterTune();
    testGestureKeys();
    testTabbedOctaveHarmonic();
    testHarmonicStrum();
    testHarmonicAttack();
    testPopOverride();
    testHarmonics();
    testPalm();
    testWheelAndPressure();
    testDeadNotes();
    testBendsAndWheelPull();
    testTunedAtTheOrdinaryStroke();
    testPoleBalance();
    testTilt();
    testScatter();
    testBlockPartition();
    testLookahead();
    testFrettingHandScatter();
    testReleaseNoise();
    testLife();
    testLookaheadAndEventInvariants();
    testRubStopsOnInterrupt();
    testOpenPullOffAndBentLegato();
    testConnectedLookaheadFretNoise();
    testPickEdgeCases();
    testAllControlsAndKeyswitchesHaveSoundImpact();
    testEveryFingering();
    testAllTonesTuned();
    testPerformerStateFixes();
    testArticulationAndPickBalance();
    testReleaseRealismAndFretRattle();
    testSimandlAndRightHandTechnique();
    testNewKeyswitches030();
    testRealism050();
    testHighSlapAcrossRates();
    testCrownOnsetAcrossRates();
    testJazzFingerRelease();
    testRepeatedNotesVary();
    testReleaseChatter();
    testReleaseGlides();
    testIncidentalFretNoise();
    testReleaseContinuity();
    testRepluckInsideLift();
    testStringAgeControl();
    testVelocityReach();
    testArticulationTiming();
    testFlatwoundControl();
    testFundamentalFloorUnderLife();
    {
        // Unprepared performer render() and non-finite controller edge cases.
        basstra::BasstraPerformer raw;
        basstra::BasstraControls ctrl;
        ctrl.oversampling = 1;
        ctrl.amp.on = true;
        raw.setControls(ctrl);
        raw.setMasterTune(std::numeric_limits<double>::quiet_NaN());
        raw.modWheel(std::numeric_limits<double>::quiet_NaN());
        raw.channelPressure(std::numeric_limits<double>::infinity());
        raw.pitchBend(0, std::numeric_limits<double>::quiet_NaN());
        raw.noteOn(0, -1, 100);
        raw.noteOn(0, 128, 100);
        raw.noteOn(0, 28, 0);
        std::array<float, 64> outL {}, outR {}, diL {}, diR {}, ampL {}, ampR {}, cabL {}, cabR {};
        outL.fill(42.0f);
        outR.fill(42.0f);
        diL.fill(7.0f);
        diR.fill(7.0f);
        ampL.fill(7.0f);
        ampR.fill(7.0f);
        cabL.fill(7.0f);
        cabR.fill(7.0f);
        basstra::BasstraPerformer::Taps rawTaps {};
        rawTaps.rig = { {diL.data(), diR.data()}, {ampL.data(), ampR.data()}, {cabL.data(), cabR.data()} };
        raw.render(outL.data(), outR.data(), 64, rawTaps);
        bool cleanZero = true;
        for (int i = 0; i < 64; ++i)
        {
            const auto idx = static_cast<size_t>(i);
            cleanZero = cleanZero && outL[idx] == 0.0f && outR[idx] == 0.0f
                && diL[idx] == 0.0f && diR[idx] == 0.0f
                && ampL[idx] == 0.0f && ampR[idx] == 0.0f
                && cabL[idx] == 0.0f && cabR[idx] == 0.0f;
        }
        check(cleanZero, "unprepared BasstraPerformer render outputs finite zero silence across main and taps");

        // Post-vibrato tuning & reset-after-vibrato determinism.
        auto vib = makePerformer();
        auto fresh = makePerformer();
        basstra::BasstraControls steady;
        steady.life = 0.0;
        vib->setControls(steady);
        fresh->setControls(steady);
        vib->noteOn(0, basstra::BasstraPerformer::firstArticulationKey + 7, 100); // vibrato
        vib->channelPressure(1.0);
        vib->noteOn(0, 33, 90); // open A
        vib->noteOn(0, 40, 90); // E2 on D/A
        render(*vib, 0.6);
        vib->channelPressure(0.0);
        vib->noteOn(0, basstra::BasstraPerformer::firstArticulationKey, 100); // sustain
        render(*vib, 0.4);
        vib->noteOff(0, 33);
        vib->noteOff(0, 40);
        vib->reset();
        vib->noteOn(0, 33, 80, 1);
        fresh->noteOn(0, 33, 80, 1);
        check(render(*vib, 0.3) == render(*fresh, 0.3),
              "reset() after vibrato restores tuning and determinism bit-exactly");

        // Mid-note oversampling switch preserves fretted pitch immediately (before any new strike).
        auto os = makePerformer();
        basstra::BasstraControls osCtrl;
        osCtrl.life = 0.0;
        osCtrl.oversampling = 1;
        os->setControls(osCtrl);
        os->noteOn(0, 33, 95, 0); // A1 on E string (fret 5)
        render(*os, 0.08);
        const double beforeOsHz = os->engine().fundamentalHz(0);
        osCtrl.oversampling = 2;
        os->setControls(osCtrl);
        const double immediateCents = 1200.0 * std::log2(os->engine().fundamentalHz(0) / beforeOsHz);
        check(beforeOsHz > 50.0 && std::abs(immediateCents) < 1e-6,
              "oversampling switch preserves held fret fundamentalHz immediately before any new strike");

        // Releasing a bent/vibrato fretted note resets open-string bend once the finger leaves (before any new strike).
        auto bendRel = makePerformer();
        bendRel->setControls(steady);
        bendRel->noteOn(0, basstra::BasstraPerformer::firstArticulationKey + 7, 100); // vibrato
        bendRel->channelPressure(1.0);
        bendRel->noteOn(0, 35, 95, 0); // B1 on E (fret 7)
        render(*bendRel, 0.4);
        bendRel->channelPressure(0.0);
        bendRel->noteOn(0, basstra::BasstraPerformer::firstArticulationKey, 100); // sustain
        bendRel->noteOff(0, 35);
        render(*bendRel, 0.12); // past 50 ms lookahead + 15 ms lift leaveString
        const double afterLiftCents = 1200.0 * std::log2(bendRel->engine().fundamentalHz(0) / tunedHz(0));
        check(std::abs(bendRel->engine().bridge().bendRatio(0) - 1.0) < 1e-9 && std::abs(afterLiftCents) < 1e-6,
              "open string fundamentalHz and bendRatio reset to tuned open E after vibrato leaveString");
        bendRel->allNotesOff();
        const double afterPanicCents = 1200.0 * std::log2(bendRel->engine().fundamentalHz(0) / tunedHz(0));
        check(std::abs(bendRel->engine().bridge().bendRatio(0) - 1.0) < 1e-9 && std::abs(afterPanicCents) < 1e-6,
              "open string fundamentalHz stays in tune after allNotesOff without restrike");
    }
    {
        // Lookahead-off drain (with grouped strokes and unprepared cleanup), 0-length note,
        // and queued sustain pedal in prepareNotes.
        auto p = makePerformer();
        auto c = p->controls();
        c.life = 0.0;
        c.lookahead = true;
        p->setControls(c);
        p->noteOn(0, 35, 90);
        render(*p, 0.01);
        c.lookahead = false;
        p->setControls(c);
        check(p->hasActiveNotes(), "turning lookahead off drains queued note into active stroke");
        render(*p, 0.05);
        p->allNotesOff();

        c.lookahead = true;
        p->setControls(c);
        p->noteOn(0, 38, 100);
        p->noteOn(0, 43, 100);
        p->noteOff(0, 43); // 0-length delayed note
        p->sustain(true);
        render(*p, 0.07);
        check(p->hasActiveNotes() && p->stringNote(2) == 38,
              "0-length delayed note cancels without stalling sibling lookahead note");
        p->noteOff(0, 38);
        render(*p, 0.03);
        check(p->stringNote(2) == 38, "sustain pedal keeps lookahead note sounding after noteOff");
        p->sustain(false);
        render(*p, 0.08);
    }
    {
        // Oldest-order duplicate noteOff, low double-stop bends, and harmonic+regular chord collision.
        auto dup = makePerformer();
        auto c = dup->controls();
        c.life = 0.0;
        dup->setControls(c);
        dup->noteOn(0, 38, 90, 1); // A string (oldest)
        render(*dup, 0.02);
        dup->noteOn(0, 38, 90, 2); // D string (newer, same note)
        render(*dup, 0.02);
        dup->noteOff(0, 38);
        render(*dup, 0.02);
        check(dup->stringNote(1) < 0 && dup->stringNote(2) == 38,
              "duplicate noteOff releases oldest active string first");

        auto dbl = makePerformer();
        dbl->setControls(c);
        dbl->noteOn(0, basstra::BasstraPerformer::firstArticulationKey + 5, 1); // Bend
        dbl->noteOn(0, 33, 95);
        dbl->noteOn(0, 34, 95);
        render(*dbl, 0.02);
        int soundingStrings = 0;
        for (int s = 0; s < basstra::BasstraEngine::stringCount; ++s)
            if (dbl->stringNote(s) >= 0)
                ++soundingStrings;
        check(soundingStrings == 2,
              "low double-stop under Bend stays split across two strings without collapsing");

        auto harm = makePerformer();
        harm->setControls(c);
        harm->noteOn(0, basstra::BasstraPerformer::firstArticulationKey + 4, 1); // Harmonic
        harm->noteOn(0, 55, 95, 3); // octave harmonic on G string (string 3)
        harm->noteOn(0, 48, 95);    // regular chord note
        render(*harm, 0.02);
        int activeChord = 0;
        for (int s = 0; s < basstra::BasstraEngine::stringCount; ++s)
            if (harm->stringNote(s) >= 0)
                ++activeChord;
        check(activeChord == 2 && harm->stringNote(3) == 55,
              "harmonic string reservation prevents regular chord notes overwriting harmonic string");
    }
    {
        // MPE bend bypasses channel-0 slew; held fretted note vibrato updates before noteOff;
        // pre-prepare modWheel is safe; wheelAlpha scales across sample rates.
        auto mpe = makePerformer();
        auto c = mpe->controls();
        c.life = 0.0;
        mpe->setControls(c);
        mpe->noteOn(1, 35, 95, 0); // MPE channel 1 (0-based)
        mpe->pitchBend(1, 1.0);
        render(*mpe, 0.002); // maximumFingerBend = 4 semitones -> 2^(4/12) = 1.2599
        check(mpe->engine().bridge().bendRatio(0) > 1.25,
              "MPE member pitch bend bypasses channel-0 slew and responds within 2 ms");

        auto vib = makePerformer();
        vib->setControls(c);
        vib->noteOn(0, 35, 95, 0);
        render(*vib, 0.05);
        vib->channelPressure(1.0);
        double maxBend = 1.0;
        for (int step = 0; step < 12; ++step)
        {
            render(*vib, 0.025);
            maxBend = std::max(maxBend, vib->engine().bridge().bendRatio(0));
        }
        vib->noteOff(0, 35);
        render(*vib, 0.12);
        check(maxBend > 1.005 && std::abs(vib->engine().bridge().bendRatio(0) - 1.0) < 1e-6,
              "channelPressure vibrato modulates held fretted note and clears on release");

        // Pre-prepare modWheel is safe, and wheelAlpha produces consistent wall-clock
        // palm-mute damping across 48 kHz and 96 kHz within ~1 dB.
        const auto palmRatioAtRate = [&](double sr) {
            const auto renderAt = [&](basstra::BasstraPerformer& p, double sec) {
                const size_t total = static_cast<size_t>(std::llround(sec * sr));
                std::vector<float> out(total, 0.0f);
                size_t done = 0;
                while (done < total)
                {
                    const int n = static_cast<int>(std::min<size_t>(512, total - done));
                    p.render(out.data() + done, n);
                    done += static_cast<size_t>(n);
                }
                return out;
            };
            const auto runTake = [&](double targetWheel) {
                basstra::BasstraPerformer p;
                auto pc = p.controls();
                pc.life = 0.0;
                p.setControls(pc);
                p.modWheel(0.5);
                p.prepare(sr);
                p.modWheel(0.0);
                renderAt(p, 0.05);
                p.noteOn(0, 55, 100, 0);
                renderAt(p, 0.05);
                p.modWheel(targetWheel);
                return renderAt(p, 0.35);
            };
            const auto meanSq = [&](const std::vector<float>& x, double start, double len) {
                const size_t a = static_cast<size_t>(start * sr);
                const size_t b = static_cast<size_t>((start + len) * sr);
                double sum = 0.0;
                for (size_t i = a; i < b; ++i)
                    sum += static_cast<double>(x[i]) * static_cast<double>(x[i]);
                return sum / static_cast<double>(std::max<size_t>(1, b - a));
            };
            const auto openTail = runTake(0.0);
            const auto mutedTail = runTake(1.0);
            return meanSq(mutedTail, 0.15, 0.2) / std::max(1e-18, meanSq(openTail, 0.15, 0.2));
        };
        const double ratio48 = palmRatioAtRate(48000.0);
        const double ratio96 = palmRatioAtRate(96000.0);
        check(ratio48 < 0.5 && ratio96 < 0.5
                  && std::abs(decibels(ratio48) - decibels(ratio96)) < 1.0,
              "pre-prepare modWheel is safe and wheelAlpha scales consistently across 48/96 kHz");
    }
    if (failures == 0)
        std::printf("BasstraPerformer: all checks passed\n");
    return failures == 0 ? 0 : 1;
}
