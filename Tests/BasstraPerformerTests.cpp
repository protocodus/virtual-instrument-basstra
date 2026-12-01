// The performer as a guitarist: chord shapes on the strings a player would
// use, strums that cross the strings in order and alternate, releases that
// stop a note unless the pedal is down and quiet the free strings with it,
// legato and slides on the ringing
// string, harmonics at their pitch, pinch harmonics, the palm, the arm and
// finger bends, the stroke and damping keyswitches, and the same sound
// whatever the host's block size.
#include "DSP/BasstraPerformer.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdint>
#include <initializer_list>
#include <memory>
#include <vector>

namespace
{
using basstra::BasstraEngine;
using basstra::BasstraPerformer;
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
// The output limiter's ceiling in volts (10 V is 0 dBFS), with float rounding.
constexpr float ceilingVolts = 10.0f * static_cast<float>(basstra::BasstraPerformer::outputCeiling) * 1.0001f;
constexpr int openNote[6] = {40, 45, 50, 55, 59, 64};

// What a fret plays over the open string on the intonated guitar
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

void testChordShapes()
{
    struct Shape
    {
        const char* name;
        int notes[6];
        int frets[6]; // -1 not played
    };
    const Shape shapes[] = {
        {"E", {40, 47, 52, 56, 59, 64}, {0, 2, 2, 1, 0, 0}},
        {"A", {45, 52, 57, 61, 64, 0}, {-1, 0, 2, 2, 2, 0}},
        {"G", {43, 47, 50, 55, 59, 67}, {3, 2, 0, 0, 0, 3}},
        {"D", {50, 57, 62, 66, 0, 0}, {-1, -1, 0, 2, 3, 2}},
        {"C", {48, 52, 55, 60, 64, 0}, {-1, 3, 2, 0, 1, 0}},
        {"F", {41, 48, 53, 57, 60, 65}, {1, 3, 3, 2, 1, 1}},
    };
    auto p = makePerformer();
    for (const Shape& shape : shapes)
    {
        for (int n : shape.notes)
            if (n > 0)
                p->noteOn(0, n, 100);
        render(*p, 0.1);
        bool same = true;
        for (int s = 0; s < 6; ++s)
            same = same
                && (shape.frets[s] < 0 ? p->stringNote(s) < 0
                                       : p->stringFret(s) == shape.frets[s]
                                             && p->stringNote(s) == openNote[s] + shape.frets[s]);
        if (!same)
            std::printf("  shape %s differs\n", shape.name);
        check(same, "open chords take the shapes a guitarist plays");
        for (int n : shape.notes)
            if (n > 0)
                p->noteOff(0, n);
        render(*p, 0.05);
    }
}

// First sample at which each string is struck. (Sounding will not do: a
// stroke sets the others moving through the neck at once.)
std::array<int, 6> onsets(BasstraPerformer& p, int samples)
{
    std::array<int, 6> first {};
    first.fill(-1);
    float y = 0.0f;
    for (int i = 0; i < samples; ++i)
    {
        p.render(&y, 1);
        for (int s = 0; s < 6; ++s)
            if (first[static_cast<size_t>(s)] < 0 && p.engine().isDriven(s))
                first[static_cast<size_t>(s)] = i;
    }
    return first;
}

bool paced(const std::array<int, 6>& onset, std::initializer_list<int> order, int pace)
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

void testStrums()
{
    basstra::BasstraControls controls;
    // Every stroke here is at velocity 100, which crosses a string in 10 ms
    // at this setting (strumTravelSeconds).
    controls.strumSeconds = 0.010 * 100.0 / 77.0;
    const int pace = static_cast<int>(std::lround(BasstraPerformer::strumTravelSeconds(controls.strumSeconds, 100) * rate));

    // A stroke from rest goes down, low string first, at the strum pace.
    auto p = makePerformer();
    p->setControls(controls);
    for (int n : {40, 47, 52, 56, 59, 64})
        p->noteOn(0, n, 100);
    const auto down = onsets(*p, 6 * pace);
    bool ordered = true;
    for (int s = 0; s < 6; ++s)
        ordered = ordered && down[static_cast<size_t>(s)] == s * pace;
    check(ordered, "a down-stroke crosses the strings low to high at the strum pace");

    // One that follows quickly comes back up, high string first.
    auto q = makePerformer();
    q->setControls(controls);
    q->noteOn(0, 40, 100);
    render(*q, 0.1, 1);
    for (int n : {45, 52, 57, 61, 64})
        q->noteOn(0, n, 100);
    const auto up = onsets(*q, 12 * pace);
    check(paced(up, {5, 4, 3, 2, 1}, pace), "a stroke that follows quickly goes up, high to low");
    // A slow strum still alternates: an upstroke 0.75 s on, a quarter at
    // 80 bpm (owner, 2026-11-23; it was a downstroke past 0.35 s).
    auto slow = makePerformer();
    slow->setControls(controls);
    slow->noteOn(0, 40, 100);
    render(*slow, 0.75, 1);
    for (int n : {45, 52, 57, 61, 64})
        slow->noteOn(0, n, 100);
    check(paced(onsets(*slow, 12 * pace), {5, 4, 3, 2, 1}, pace),
          "a slow strum's next stroke still comes back up");
    // After the hand has rested it starts down again.
    auto r = makePerformer();
    r->setControls(controls);
    r->noteOn(0, 64, 100);
    render(*r, 2.5, 1);
    for (int n : {40, 47, 52, 56, 59})
        r->noteOn(0, n, 100);
    const auto again = onsets(*r, 12 * pace);
    check(paced(again, {0, 1, 2, 3, 4}, pace), "after a rest the next stroke goes down");

    // A harder stroke crosses the strings faster: the setting is the pace at
    // velocity 77, and a soft stroke is at most twice as slow.
    const auto lastOnset = [&](int velocity) {
        auto h = makePerformer();
        h->setControls(controls);
        for (int n : {40, 47, 52, 56, 59, 64})
            h->noteOn(0, n, velocity);
        return onsets(*h, static_cast<int>(12 * controls.strumSeconds * rate))[5];
    };
    const auto across = [&](double factor) { return std::lround(5 * factor * controls.strumSeconds * rate); };
    check(lastOnset(77) == across(1.0) && lastOnset(127) == across(77.0 / 127.0)
              && lastOnset(20) == across(2.0) && lastOnset(127) < lastOnset(77),
          "the stroke's velocity sets its pace across the strings");
}

// Measure the actual string drive, not the level or brightest point of an
// attack. Open strings exclude anticipatory fretting noises from the probe.
void testPickTiming()
{
    for (const bool lookahead : {false, true})
        for (const double feel : {0.0, 0.25, 1.0})
            for (const double spread : {0.0, 0.00325})
            {
                auto p = makePerformer();
                basstra::BasstraControls controls;
                controls.playerNoise = feel;
                controls.lookahead = lookahead;
                controls.strumSeconds = spread;
                p->setControls(controls);
                // The strings are struck before the output limiter's delay.
                const int latency = p->latencySamples() - protocodus::OutputStage<1>::DelayFor(rate);

                // Unaligned MIDI offsets on successive strings, including a
                // repick. A nonzero strum setting leaves each single on time.
                for (const int s : {0, 2})
                {
                    render(*p, 0.037, 17);
                    p->noteOn(0, openNote[s], 90, s);
                    const auto first = onsets(*p, latency + 1);
                    check(first[static_cast<size_t>(s)] == latency,
                          "single strokes keep their MIDI frames at every Player Feel setting");
                    p->noteOff(0, openNote[s]);
                }
                // isDriven includes the DC-blocked pick tail. Let that force
                // expire before using it to observe a repick on the same string.
                render(*p, 1.7);
                p->noteOn(0, openNote[0], 100, 0);
                check(onsets(*p, latency + 1)[0] == latency,
                      "a repick keeps its MIDI frame at every Player Feel setting");
                render(*p, 0.073, 31);

                // Force the direction and skip a string in the shape. Only
                // distance crossed, strum pace and velocity affect the offset.
                p->noteOn(0, BasstraPerformer::firstStrokeKey, 1);
                for (const int s : {1, 3, 4})
                    p->noteOn(0, openNote[s], 100, s);
                const double travel = BasstraPerformer::strumTravelSeconds(spread, 100);
                const auto chord = onsets(*p, latency + static_cast<int>(std::lround(3 * travel * rate)) + 1);
                for (const int s : {1, 3, 4})
                    check(chord[static_cast<size_t>(s)] == latency + std::lround((s - 1) * travel * rate),
                          "a chord has only the explicit strum distance at every Player Feel setting");
            }
}

// The stroke keyswitches: G1 latches downstrokes, G#1 upstrokes and A1 the
// alternating hand of testStrums.
void testStrokeKeys()
{
    basstra::BasstraControls controls;
    // Every stroke here is at velocity 100, which crosses a string in 10 ms
    // at this setting (strumTravelSeconds).
    controls.strumSeconds = 0.010 * 100.0 / 77.0;
    const int pace = static_cast<int>(std::lround(BasstraPerformer::strumTravelSeconds(controls.strumSeconds, 100) * rate));

    auto p = makePerformer();
    p->setControls(controls);
    p->noteOn(0, BasstraPerformer::firstStrokeKey + 1, 1);
    check(p->stroke() == BasstraPerformer::Stroke::up, "G#1 latches upstrokes");
    for (int n : {40, 47, 52, 56, 59, 64})
        p->noteOn(0, n, 100);
    const auto up = onsets(*p, 6 * pace);
    bool ordered = true;
    for (int s = 0; s < 6; ++s)
        ordered = ordered && up[static_cast<size_t>(s)] == (5 - s) * pace;
    check(ordered, "an upstroke from rest crosses the strings high to low");

    auto q = makePerformer();
    q->setControls(controls);
    q->noteOn(0, BasstraPerformer::firstStrokeKey, 1);
    q->noteOn(0, 40, 100);
    render(*q, 0.1, 1);
    for (int n : {45, 52, 57, 61, 64})
        q->noteOn(0, n, 100);
    const auto down = onsets(*q, 12 * pace);
    check(paced(down, {1, 2, 3, 4, 5}, pace), "with downstrokes latched a quick second stroke goes down too");

    // Back to alternating after upstrokes: from rest down, then a quick one up.
    auto r = makePerformer();
    r->setControls(controls);
    r->noteOn(0, BasstraPerformer::firstStrokeKey + 1, 1);
    r->noteOn(0, BasstraPerformer::firstStrokeKey + 2, 1);
    check(r->stroke() == BasstraPerformer::Stroke::alternate, "A1 latches alternate strokes");
    r->noteOn(0, 40, 100);
    render(*r, 0.1, 1);
    for (int n : {45, 52, 57, 61, 64})
        r->noteOn(0, n, 100);
    const auto back = onsets(*r, 12 * pace);
    check(paced(back, {5, 4, 3, 2, 1}, pace), "alternating again, a quick stroke after one from rest goes up");
}

// B1 latches the fingers: plucked further from the bridge and let go more
// slowly, a note keeps its fundamental and loses its top against the pick's.
void testFingerKey()
{
    const auto tilt = [](bool fingers) {
        auto p = makePerformer();
        if (fingers)
            p->noteOn(0, BasstraPerformer::fingerKey, 1);
        p->noteOn(0, 45, 100);
        const auto x = render(*p, 0.3);
        return level(x, 0.02, 0.2, 110.0 * 12.0) - level(x, 0.02, 0.2, 110.0);
    };
    check(tilt(true) < tilt(false) - 3.0, "a finger-plucked note is darker than a picked one");

    auto p = makePerformer();
    p->noteOn(0, BasstraPerformer::fingerKey, 1);
    check(p->isFingerPlucking(), "B1 latches finger plucking");
    p->noteOn(0, BasstraPerformer::firstStrokeKey, 1);
    check(!p->isFingerPlucking(), "G1 takes the pick back");

    // The fingers ignore the stroke latched before them.
    const auto chord = [](int strokeKey, bool fingers) {
        auto q = makePerformer();
        q->noteOn(0, strokeKey, 1);
        if (fingers)
            q->noteOn(0, BasstraPerformer::fingerKey, 1);
        for (int n : {45, 52, 57, 61, 64})
            q->noteOn(0, n, 100);
        return render(*q, 0.3);
    };
    const int down = BasstraPerformer::firstStrokeKey, up = down + 1;
    check(chord(up, false) != chord(down, false), "the pick's upstroke is not its downstroke");
    check(chord(up, true) == chord(down, true) && chord(down + 2, true) == chord(down, true),
          "the fingers pluck alike whatever stroke is latched");
}

void testNewNoteOwnsAQueuedString()
{
    struct Case { int string, before, note; };
    constexpr std::array<Case, 4> cases {{{5,64,64}, {5,64,65}, {3,55,55}, {3,55,57}}};
    std::array<std::vector<float>, cases.size()> picked;
    for (int articulation : {24, 26, 27}) // sustain, legato, slide
        for (size_t index = 0; index < cases.size(); ++index)
        {
            const Case c = cases[index];
            auto p = makePerformer();
            basstra::BasstraControls controls;
            controls.strumSeconds = 0.040;
            p->setControls(controls);
            p->noteOn(0, 40, 100, 0);
            p->noteOn(0, c.before, 100, c.string); // reached by the slow strum later
            render(*p, 0.010);
            p->noteOn(0, articulation, 1);
            p->noteOn(0, c.note, 100, c.string); // a new stroke takes it first
            const auto first = render(*p, 0.010);
            if (articulation == 24)
                picked[index] = first;
            else
                check(first == picked[index],
                      "a queued note cannot start a legato line before its picked onset");
            check(p->engine().isDriven(c.string),
                  "taking an unstruck queued string supplies a replacement pluck");
            const double pitch = p->engine().fundamentalHz(c.string);
            render(*p, 0.250);
            check(p->stringNote(c.string) == c.note
                      && p->stringFret(c.string) == c.note - openNote[c.string],
                  "a later note retains ownership past a superseded strum's due time");
            check(p->engine().fundamentalHz(c.string) == pitch,
                  "a superseded queued strike cannot retune the string's current note");
            check(p->stringNote(0) == 40,
                  "legato honors the explicit string instead of stealing an older line");
            check(energy(first, 0.0, 0.01) > 0.0,
                  "replacing a queued note produces sound");
        }
}

void testFirstUpstrokePickPosition()
{
    // A downstroke at L/3 has a third-partial pluck null. The explicit
    // upstroke catches 2.5 mm nearer the bridge, so its null must move even
    // on the very first stroke. This spatial-mode oracle does not depend
    // on fitting an attack centroid or a new release-time constant.
    for (int fret : {0, 5, 12})
    {
        double notch[2] {};
        for (int up = 0; up < 2; ++up)
        {
            auto p = makePerformer();
            basstra::BasstraControls controls;
            controls.circuit.position = basstra::BassCircuit::Position::bridge;
            controls.pickMetres = p->engine().fretMetres(5, fret) / 3.0 - 0.012;
            p->setControls(controls);
            p->noteOn(0, BasstraPerformer::firstStrokeKey + up, 1);
            p->noteOn(0, 64 + fret, 1, 5);
            const auto y = render(*p, 0.25);
            const double hz = p->engine().fundamentalHz(5);
            const double b = BassString::construction(5).stiffness * std::pow(2.0, fret / 6.0);
            const auto partial = [&](int h) {
                return level(y, 0.02, 0.2,
                             h * hz * std::sqrt((1.0 + b * h * h) / (1.0 + b)));
            };
            notch[up] = partial(3) - 0.5 * (partial(2) + partial(4));
        }
        check(notch[1] > notch[0] + 10.0,
              "the first explicit upstroke moves the spatial pluck null");
    }
}

void testGestureBoundsAtEveryHostRate()
{
    // The shipping wrapper accepts these rates. Exercise valid MIDI extremes
    // and overlapping queued gestures through the public performer, with
    // guard samples around irregular host blocks. This is a bounds/finite
    // check, not a claim that a 48-semitone MPE bend is a playable guitar bend.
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
                    controls.pickMetres = (draw() & 1u) ? 0.025 : 0.250;
                    controls.pick = (draw() & 1u) ? 1.0 : 0.0;
                    controls.circuit.position = static_cast<basstra::BassCircuit::Position>(draw() % 5u);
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

// A#1 held lays the fretting hand across the strings: a chord the pedal holds
// stops, a stroke under it is muted, and the strings ring again once it lifts.
void testDampAll()
{
    const auto chord = [](BasstraPerformer& p) {
        for (int n : {40, 47, 52, 56, 59, 64})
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
    p->noteOn(0, BasstraPerformer::dampKey, 1);
    check(p->isDamping(), "A#1 lays the hand on the strings");
    const auto choked = render(*p, 0.5);
    const double stopped = energy(choked, 0.3, 0.2) / energy(ringing, 0.3, 0.2);
    std::printf("damp all: the held chord %.1f dB under its free ring\n",
                10.0 * std::log10(stopped));
    check(stopped < 1e-4, "damping stops a chord the pedal holds");
    bool cleared = true;
    for (int s = 0; s < 6; ++s)
        cleared = cleared && p->stringNote(s) < 0;
    check(cleared, "damping lets go of every string");

    const auto decay = [](const std::vector<float>& y) {
        return energy(y, 0.15, 0.1) / energy(y, 0.0, 0.05);
    };
    p->sustain(false);
    p->noteOn(0, 64, 100);
    const auto muted = render(*p, 0.3);
    p->noteOff(0, 64);
    p->noteOff(0, BasstraPerformer::dampKey);
    check(!p->isDamping(), "releasing A#1 lifts the hand");
    render(*p, 0.5);
    p->noteOn(0, 64, 100);
    const auto open = render(*p, 0.3);
    std::printf("damp all: a stroke under the hand keeps %.1f dB, after it lifts %.1f dB\n",
                10.0 * std::log10(decay(muted)), 10.0 * std::log10(decay(open)));
    check(decay(muted) < 1e-3 * decay(open), "a stroke under the damping hand is muted");
    check(decay(open) > 0.1, "the strings ring once the hand lifts");
}

void testReleaseAndPedal()
{
    const auto ring = [](bool pedal) {
        auto p = makePerformer();
        if (pedal)
            p->sustain(true);
        // The B-flat on the G string's 3rd fret.
        p->noteOn(0, 58, 100);
        render(*p, 0.2);
        p->noteOff(0, 58);
        const auto y = render(*p, 0.6);
        return energy(y, 0.4, 0.2) / energy(y, 0.0, 0.05);
    };
    const double released = ring(false), held = ring(true);
    std::printf("after release %.1f dB, held by the pedal %.1f dB\n",
                10.0 * std::log10(released), 10.0 * std::log10(held));
    check(released < 1e-3 * held, "a released note stops unless the pedal holds it");

    auto p = makePerformer();
    p->sustain(true);
    p->noteOn(0, 57, 100);
    render(*p, 0.1);
    p->noteOff(0, 57);
    render(*p, 0.1);
    const int s = [&] {
        for (int k = 0; k < 6; ++k)
            if (p->stringNote(k) == 57)
                return k;
        return -1;
    }();
    check(s >= 0, "the pedal keeps a released note on its string");
    p->sustain(false);
    check(s >= 0 && p->stringNote(s) < 0, "lifting the pedal releases it");
}

// A strummed chord let go just before the next strum keeps ringing into it,
// as a strumming hand keeps the shape (owner, 2026-11-23: Slow Strum sounded
// muted at every restrum); let go with no strum after, it stops once the
// grace runs out, and a single note let go still stops at once.
// A chord change finds its shape the same with the fretting lookahead as
// without: the fingers the hand sent ahead are the shape it plays. (The
// search once pruned the prepared shape away and played C3 at the low E's
// 8th fret and D3 at its 10th.)
void testChordChangeShapes()
{
    const int G[] = {43, 47, 50, 55, 59, 67}, C[] = {48, 52, 55, 62, 67}, D[] = {50, 57, 62, 66};
    // Each string's fret after G, C and D, strummed as Slow Strum does:
    // keys up 37 ms before the next chord.
    const auto shapes = [&](bool lookahead) {
        auto p = makePerformer();
        basstra::BasstraControls controls;
        controls.lookahead = lookahead;
        controls.strumSeconds = 0.010;
        p->setControls(controls);
        std::array<std::array<int, 6>, 3> fret {};
        const auto strum = [&](const int* notes, int count, int index) {
            for (int i = 0; i < count; ++i)
                p->noteOn(0, notes[i], 100);
            render(*p, 0.713);
            for (int s = 0; s < 6; ++s)
                fret[static_cast<size_t>(index)][static_cast<size_t>(s)]
                    = p->stringNote(s) >= 0 ? p->stringFret(s) : -1;
            for (int i = 0; i < count; ++i)
                p->noteOff(0, notes[i]);
            render(*p, 0.037);
        };
        strum(G, 6, 0);
        strum(C, 5, 1);
        strum(D, 4, 2);
        return fret;
    };
    const auto plain = shapes(false), ahead = shapes(true);
    const std::array<int, 6> c {-1, 3, 2, 0, 3, 3}, d {-1, -1, 0, 2, 3, 2};
    check(plain == ahead, "the lookahead plays a chord change on the strings it plays without");
    check(plain[1] == c && plain[2] == d, "C and D take their open shapes after G");
}

void testStrumHoldsTheShape()
{
    const int G[] = {43, 47, 50, 55, 59, 67};
    // dB under the ringing before the key-up, late in the gap and 0.2 s on.
    // The restrum's notes come `spread` apart, as a humanised chord's do.
    const auto gap = [&](bool chord, bool strumAgain, bool keysUp, double seconds, double spread) {
        auto p = makePerformer();
        if (chord)
            for (int n : G)
                p->noteOn(0, n, 100);
        else
            p->noteOn(0, 55, 100);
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
        return std::array<double, 2> {10.0 * std::log10(energy(y, seconds - 0.012, 0.012) / ringing),
                                      10.0 * std::log10(energy(z, 0.2, 0.05) / ringing)};
    };
    // 37 ms: Slow Strum's key-up before each restrum; 100 ms the most a
    // played or humanised chord change is taken to leave (owner).
    bool rings = true;
    for (const double seconds : {0.037, 0.100})
        for (const double spread : {0.0, 0.008})
        {
            const auto kept = gap(true, true, false, seconds, spread);
            const auto held = gap(true, true, true, seconds, spread);
            std::printf("strum gap %.0f ms, notes %.0f ms apart: let go %.1f / %.1f dB, "
                        "kept down %.1f / %.1f dB\n", 1e3 * seconds, 1e3 * spread,
                        held[0], held[1], kept[0], kept[1]);
            rings = rings && std::abs(held[0] - kept[0]) < 0.5 && std::abs(held[1] - kept[1]) < 1.0;
        }
    check(rings, "a chord let go up to 100 ms before the next strum rings into it as if held");
    const auto letGo = gap(true, false, true, 0.037, 0.0), single = gap(false, false, true, 0.037, 0.0);
    std::printf("chord let go then nothing %.1f dB 0.2 s on; single note %.1f dB in the gap\n",
                letGo[1], single[0]);
    check(letGo[1] < -30.0, "a chord let go with no strum after stops once the grace runs out");
    check(single[0] < -10.0, "a single note let go still stops at once");
}

// The A on the G string's 2nd fret drives the open A at its octave through
// the neck (BassString's neck); a free string that hears the B-flat rings at
// its own pitch. The hand that lets the A go stops both, and lifts at the
// next stroke.
void testRestingHand()
{
    auto p = makePerformer();
    p->noteOn(0, 57, 100);
    render(*p, 0.2);
    p->noteOff(0, 57);
    const auto y = render(*p, 0.6);
    const double left = energy(y, 0.4, 0.2) / energy(y, 0.0, 0.05);
    std::printf("after an A, the open A %.1f dB\n", 10.0 * std::log10(left));
    check(left < 1e-5, "the hand that lets a note go stops the open string it drives");

    const auto sympathy = [](bool afterRelease) {
        auto q = makePerformer();
        if (afterRelease)
        {
            q->noteOn(0, 57, 100);
            render(*q, 0.2);
            q->noteOff(0, 57);
            render(*q, 0.3);
        }
        q->noteOn(0, 58, 100);
        const auto z = render(*q, 1.0);
        return level(z, 0.5, 0.4, 110.0) - level(z, 0.5, 0.4, 233.08);
    };
    const double fresh = sympathy(false), after = sympathy(true);
    std::printf("open A under a B-flat: fresh %.1f dB, after a release %.1f dB\n", fresh, after);
    check(std::abs(after - fresh) < 3.0, "the free strings ring again from the next stroke");
}

void testReleaseLift()
{
    // A released fretted note stops fast, even over a node of the open
    // string the finger then lies on (BasstraPerformer.cpp, liftSeconds): the
    // high E at the 12th and 7th frets, the low E at the 3rd.
    // The finger lying beside the fret alone let them fall 14, 16 and 11 dB.
    struct Case
    {
        int note, string;
        double least;
    };
    for (const Case c : {Case {76, 5, 20.0}, Case {71, 5, 20.0}, Case {43, 0, 13.0}})
    {
        auto p = makePerformer();
        p->noteOn(0, c.note, 90);
        auto held = render(*p, 0.4);
        check(p->stringNote(c.string) == c.note, "the note is on the string the test means");
        p->noteOff(0, c.note);
        auto after = render(*p, 0.2);
        held.insert(held.end(), after.begin(), after.end());
        // The steepest 20 ms fall of its 4 ms energy around the release.
        double fall = 0.0;
        for (double t = 0.39; t < 0.46; t += 0.001)
            fall = std::max(fall, 10.0 * std::log10(energy(held, t, 0.004) / energy(held, t + 0.02, 0.004)));
        std::printf("release of note %d: falls %.1f dB in 20 ms\n", c.note, fall);
        check(fall > c.least, "a released fretted note stops");
    }

    // The same note again within the lift sounds on its fret and rings.
    auto p = makePerformer();
    p->noteOn(0, 76, 90);
    render(*p, 0.3);
    p->noteOff(0, 76);
    render(*p, 0.005);
    p->noteOn(0, 76, 90);
    const auto again = render(*p, 0.6);
    const double want = tunedHz(5) * fretRatio(5, 12.0)
        * std::sqrt(p->engine().bridge().tensionRatio(5));
    check(std::abs(p->engine().fundamentalHz(5) / want - 1.0) < 1e-9
              && level(again, 0.45, 0.1, 659.26) > level(again, 0.05, 0.1, 659.26) - 12.0,
          "a note struck again as the finger lifts rings on its fret");
}

void testLegatoAndSlide()
{
    // Hammer-on: the next note sounds on the same string without a pick.
    auto p = makePerformer();
    p->noteOn(0, 26, 1);
    p->noteOn(0, 69, 100);
    render(*p, 0.2);
    int s = -1;
    for (int k = 0; k < 6; ++k)
        if (p->stringNote(k) == 69)
            s = k;
    p->noteOn(0, 71, 100);
    render(*p, 0.01);
    check(s >= 0 && p->stringNote(s) == 71
              && p->stringFret(s) == 71 - openNote[s],
          "a hammer-on moves the ringing string's fret");

    // Slide: the finger travels, then rests on the target in tune.
    int middle = -1;
    auto q = makePerformer();
    q->noteOn(0, 27, 1);
    q->noteOn(0, 62, 100);
    render(*q, 0.2);
    for (int k = 0; k < 6; ++k)
        if (q->stringNote(k) == 62)
            s = k;
    const int from = q->stringFret(s);
    q->noteOn(0, 67, 100);
    // Frets stop the string all the way: every control period of the slide
    // it sounds a fret, one after another, and every fret between.
    // fretRatio turned round: the fret a pitch is stopped at.
    const auto fretFrom = [&](double hz) {
        const double open = tunedHz(s) * std::sqrt(q->engine().bridge().tensionRatio(s));
        const auto [length, setback] = BasstraEngine::intonation(s);
        return -12.0 * std::log2((length * open / hz - setback) / BassString::scaleMetres);
    };
    bool fretted = true, inOrder = true;
    int visited = 0;
    double last = fretFrom(q->engine().fundamentalHz(s));
    for (int i = 0; i < 400; ++i)
    {
        render(*q, 0.0005);
        const double at = fretFrom(q->engine().fundamentalHz(s));
        fretted = fretted && std::abs(at - std::floor(at + 0.5)) < 1e-6;
        if (std::floor(at + 0.5) != std::floor(last + 0.5))
        {
            inOrder = inOrder && std::floor(at + 0.5) == std::floor(last + 0.5) + 1.0;
            ++visited;
        }
        last = at;
        if (i == 99)
            middle = q->stringFret(s);
    }
    check(fretted && inOrder && visited == 67 - openNote[s] - from,
          "a slide steps through every fret between");
    // The fretting finger stretches the string (BasstraEngine::fretPressMetres),
    // and the bridge's tension ratio carries it.
    const double want = tunedHz(s) * fretRatio(s, 67 - openNote[s])
        * std::sqrt(q->engine().bridge().tensionRatio(s));
    check(middle > from && middle < 67 - openNote[s], "a slide's finger passes the frets between");
    check(q->stringNote(s) == 67
              && std::abs(q->engine().fundamentalHz(s) / want - 1.0) < 1e-9,
          "a slide lands in tune");
}

void testHarmonics()
{
    // Natural harmonics on the low E (12th and 7th fret), the high E (12th)
    // and the G (7th), an octave harmonic over a fretted note, and on the
    // strings a tab names: the A's 5th fret (the 4th partial; untabbed, the
    // D's 7th takes it) and the D's 4th (the 5th partial).
    const int tabbed[][2] = {{52, -1}, {59, -1}, {76, -1}, {74, -1}, {85, -1},
                             {69, 1}, {78, 2}};
    for (const auto& t : tabbed)
    {
        const int note = t[0];
        auto p = makePerformer();
        p->noteOn(0, 28, 1);
        p->noteOn(0, note, 110, t[1]);
        const auto y = render(*p, 1.0);
        int s = -1;
        for (int k = 0; k < 6; ++k)
            if (p->stringNote(k) == note)
                s = k;
        if (s < 0 || (t[1] >= 0 && s != t[1]))
        {
            check(false, "a harmonic finds a string, the one a tab names");
            continue;
        }
        const double base = p->engine().fundamentalHz(s);
        const double tempered = 440.0 * std::pow(2.0, (note - 69) / 12.0);
        const double k = std::round(tempered / base);
        const double b = BassString::construction(s).stiffness
            * std::pow(2.0, p->stringFret(s) / 6.0);
        const double partial = k * base * std::sqrt((1.0 + b * k * k) / (1.0 + b));
        // The touch lasts 0.2 s; listen after it lifts.
        const double harmonic = level(y, 0.3, 0.6, partial);
        const double fundamental = level(y, 0.3, 0.6, base);
        check(std::abs(1200.0 * std::log2(partial / tempered)) < 20.0,
              "a harmonic is the note asked for");
        std::printf("harmonic %d on string %d: %.1f dB over the fundamental\n", note, s,
                    harmonic - fundamental);
        check(harmonic > fundamental + 25.0, "a harmonic leaves out the string's fundamental");
    }
}

// A pinch at the ordinary pick position, 130 mm from the bridge: its node a
// fifth of the string from the bridge is within reach, so the 5th partial
// comes out of the fundamental, open or at the 12th fret (2/5 of half the
// string), where an ordinary stroke from there leaves it far under. The low
// E's own fundamental lasts longest under the thumb.
void testPinch()
{
    // The thumb picks the node: whichever partial it keeps, from the 3rd to
    // the 12th, must come out of the stroke. The pick strikes the low E and A
    // nearest the bridge (BasstraPerformer's pickLine), where the node within
    // reach is the 7th partial's, which their wraps drain: there it comes out
    // of the stroke but stays under the fundamental.
    for (int note : {40, 45, 50, 55, 59, 64, 76})
    {
        const auto pluck = [note](bool pinch) {
            auto p = makePerformer();
            if (pinch)
                p->noteOn(0, BasstraPerformer::firstArticulationKey + 5, 1);
            p->noteOn(0, note, 110);
            const auto y = render(*p, 0.8);
            int s = 0;
            for (int k = 0; k < 6; ++k)
                s = p->stringNote(k) == note ? k : s;
            const double base = p->engine().fundamentalHz(s);
            const double b = BassString::construction(s).stiffness
                * std::pow(2.0, p->stringFret(s) / 6.0);
            std::vector<double> over;
            for (int k = 3; k <= 12; ++k)
            {
                const double partial = k * base * std::sqrt((1.0 + k * k * b) / (1.0 + b));
                over.push_back(partial < 0.45 * rate
                                   ? level(y, 0.2, 0.5, partial) - level(y, 0.2, 0.5, base)
                                   : -1e9);
            }
            return over;
        };
        const auto pinched = pluck(true), ordinary = pluck(false);
        size_t kept = 0;
        for (size_t k = 1; k < pinched.size(); ++k)
            if (pinched[k] - ordinary[k] > pinched[kept] - ordinary[kept])
                kept = k;
        std::printf("pinch %d: partial %zu %.1f dB over the fundamental (ordinary %.1f)\n", note,
                    kept + 3, pinched[kept], ordinary[kept]);
        check(note < 50 || pinched[kept] > 0.0, "a pinch's harmonic rings over the fundamental");
        check(pinched[kept] > ordinary[kept] + 20.0,
              "a pinch brings its harmonic out of an ordinary stroke");
    }
}

void testPalm()
{
    // What the palm (controlled by the mod wheel across all play modes) adds
    // to a partial, dB/s between two windows, at a pressure (0 = lightest rest
    // at wheel 0.1, 1 = heaviest press at wheel 1.0).
    // Played softly: a hard note starts sharp and settles (BassString's
    // tension modulation), and its level at the partial's resting frequency
    // would read low early; at velocity 100 the open G's third partial then
    // seems to decay at 0.4 dB/s, against 3.4 at velocity 20.
    const auto addedDecay = [](int note, int partial, double pressure, double from, double to,
                               double window) {
        double decay[2] {};
        for (int palm = 0; palm < 2; ++palm)
        {
            auto p = makePerformer();
            if (palm == 1)
                p->modWheel(0.1 + 0.9 * pressure);
            p->noteOn(0, note, 20);
            const auto y = render(*p, to + window);
            int s = 0;
            for (int k = 0; k < 6; ++k)
                s = p->stringNote(k) == note ? k : s;
            const double b = BassString::construction(s).stiffness
                * std::pow(2.0, p->stringFret(s) / 6.0);
            const double f = partial * p->engine().fundamentalHz(s)
                * std::sqrt((1.0 + b * partial * partial) / (1.0 + b));
            decay[palm] = (level(y, from, window, f) - level(y, to, window, f)) / (to - from);
        }
        return decay[1] - decay[0];
    };
    // The recorded Strat's lightest rest damps every string alike.
    double lightest = 1e9, heaviest = 0.0;
    for (int s = 0; s < 6; ++s)
    {
        const double added = addedDecay(openNote[s], 3, 0.0, 0.2, 1.1, 0.1);
        std::printf("lightest palm on open string %d adds %.1f dB/s to partial 3\n", s, added);
        lightest = added < lightest ? added : lightest;
        heaviest = added > heaviest ? added : heaviest;
    }
    check(lightest > 0.0 && heaviest < 1.1 * lightest, "a light palm damps every string alike");
    const double light = addedDecay(40, 1, 0.0, 0.2, 1.1, 0.1),
                 middle = addedDecay(40, 1, 0.5, 0.2, 1.1, 0.1),
                 heavy = addedDecay(40, 1, 1.0, 0.2, 1.1, 0.1);
    std::printf("palm on the low E's fundamental: %.1f, %.1f, %.1f dB/s at 0, 0.5, 1\n", light,
                middle, heavy);
    check(light < middle && middle < heavy, "a harder palm damps more");
    // Its heaviest mutes took the high E's fundamental at fret 5 down at 405
    // and 490 dB/s more than an open-handed note.
    const double pressed = addedDecay(69, 1, 1.0, 0.03, 0.08, 0.02);
    std::printf("full palm on the high E's fret 5: %.0f dB/s\n", pressed);
    check(pressed > 365.0 && pressed < 540.0, "a full palm damps as the recorded heaviest mutes");
}

void testPalmPickAttack()
{
    // Clean El. Guitar's medium downstrokes on these two training pitches
    // have little energy in harmonics 5–12 at 8–48 ms (median of three takes,
    // −56 and −59 dB relative to H1). The model was at −21 and −30 dB.
    // Keep a margin on the corrected −31 and −43 dB without locking exact spectra.
    struct Attack { int note; double ceilingDb; };
    for (const Attack attack : {Attack{44, -26.0}, Attack{55, -36.0}})
    {
        auto p = makePerformer();
        p->modWheel(1.0);
        p->noteOn(0, attack.note, 68);
        const auto y = render(*p, 0.055);
        const double hz = 440.0 * std::pow(2.0, (attack.note - 69) / 12.0);
        const double fundamental = level(y, 0.008, 0.040, hz);
        double relativePower = 0.0;
        for (int n = 5; n <= 12; ++n)
            relativePower += std::pow(10.0, (level(y, 0.008, 0.040, n * hz) - fundamental) / 10.0);
        const double upper = 10.0 * std::log10(relativePower);
        std::printf("palm-muted MIDI %d: harmonics 5–12 %.1f dB re fundamental\n", attack.note, upper);
        check(upper < attack.ceilingDb, "the upper harmonics recede in a palm-muted pick attack");
    }
}

void testWheelAndPressure()
{
    // The mod wheel lays the palm down across all play modes: off at the
    // bottom, a lighter touch in the middle, and full palm mute at the top.
    const auto take = [](double wheel, bool harmonic = false) {
        auto p = makePerformer();
        if (harmonic)
            p->noteOn(0, 28, 1);
        p->modWheel(wheel);
        p->noteOn(0, harmonic ? 52 : 45, 90);
        return render(*p, 0.6);
    };
    const auto open = take(0.0), half = take(0.4), top = take(1.0);
    const double late = energy(open, 0.4, 0.2), lateHalf = energy(half, 0.4, 0.2),
                 lateMuted = energy(top, 0.4, 0.2);
    std::printf("open A, its last 0.2 s: half wheel %.1f dB, full wheel %.1f dB from open\n",
                10.0 * std::log10(lateHalf / late), 10.0 * std::log10(lateMuted / late));
    check(lateMuted < lateHalf && lateHalf < late, "the palm mutes more as the wheel rises");
    const auto harmOpen = take(0.0, true), harmMuted = take(0.8, true);
    check(energy(harmMuted, 0.3, 0.2) < 0.1 * energy(harmOpen, 0.3, 0.2),
          "the mod wheel palm-mutes across play modes including harmonics");

    // Channel pressure rocks fretted notes; an open string has no finger to rock it.
    const auto rocked = [](int note, double pressure) {
        auto p = makePerformer();
        p->channelPressure(pressure);
        p->noteOn(0, note, 90);
        return render(*p, 0.6);
    };
    check(rocked(47, 1.0) != rocked(47, 0.0), "channel pressure gives a fretted note vibrato");
    check(rocked(45, 1.0) == rocked(45, 0.0), "channel pressure leaves an open string alone");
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
    return n < 3 ? 0.0 : -(n * sty - st * sy) / (n * stt - st * st);
}

void testDeadNotes()
{
    // The recorded Strat's dead notes at frets 3, 8 and 14 lost their 2 kHz
    // octave at 830 to 2360 dB/s and their 4 kHz octave at 980 to 2540.
    // The performer picks the string, so a note is played once.
    double slowest2 = 1e9, slowest4 = 1e9;
    for (int note = openNote[0] + 3; note <= openNote[5] + 14; note += 2)
    {
        auto p = makePerformer();
        p->noteOn(0, 25, 1);
        p->noteOn(0, note, 100);
        const auto y = render(*p, 0.15);
        int s = 0;
        for (int k = 0; k < 6; ++k)
            s = p->stringNote(k) == note ? k : s;
        const double two = bandDecay(y, 2000.0), four = bandDecay(y, 4000.0);
        std::printf("dead note %d, string %d fret %d: 2 kHz %.0f dB/s, 4 kHz %.0f dB/s\n", note,
                    s, note - openNote[s], two, four);
        slowest2 = two < slowest2 ? two : slowest2;
        slowest4 = four < slowest4 ? four : slowest4;
    }
    check(slowest2 > 0.8 * 830.0 && slowest4 > 0.8 * 980.0,
          "a dead note's top dies as fast as the recorded dead notes'");
}

void testArmAndBends()
{
    auto p = makePerformer();
    p->noteOn(0, 64, 100);
    p->noteOn(1, 69, 100); // B string, 10th fret, on a member channel
    render(*p, 0.05);
    p->pitchBend(0, -0.5);
    p->pitchBend(1, 2.0 / 48.0);
    render(*p, 0.01);
    bool tuned = true;
    for (int s = 0; s < 6; ++s)
    {
        const double fret = p->stringNote(s) >= 0 ? p->stringFret(s) : 0.0;
        const double want = tunedHz(s) * fretRatio(s, fret)
            * std::sqrt(p->engine().bridge().tensionRatio(s));
        tuned = tuned && std::abs(p->engine().fundamentalHz(s) / want - 1.0) < 1e-9;
    }
    check(tuned, "every string follows the bridge");
    int bent = -1;
    for (int s = 0; s < 6; ++s)
        if (p->stringNote(s) == 69)
            bent = s;
    // The pitch the string would have unbent: the same arm, and the same
    // fretting fingers stretching their strings.
    basstra::BassBridge reference;
    reference.setArm(-0.5);
    for (int s = 0; s < 6; ++s)
        if (p->stringNote(s) >= 0 && p->stringFret(s) > 0)
            reference.setPress(s, basstra::BasstraEngine::fretPressMetres
                                      + basstra::BasstraEngine::actionStretchMetres(p->stringFret(s)));
    check(bent >= 0
              && std::abs(p->engine().bridge().tensionRatio(bent)
                          / (std::pow(2.0, 4.0 / 12.0) * reference.tensionRatio(bent)) - 1.0)
                  < 1e-9,
          "a member channel's bend takes its string a whole tone up");

    // A stream of arm messages is one movement: the arm glides from each to
    // the next over the time between them instead of stepping.
    const auto angleAt = [](double position) {
        basstra::BassBridge b;
        b.setArm(position);
        return b.angle();
    };
    auto q = makePerformer();
    q->noteOn(0, 45, 90);
    render(*q, 0.05);
    q->pitchBend(0, -0.2);
    render(*q, 0.02);
    q->pitchBend(0, -0.4);
    render(*q, 0.01);
    const double between = q->engine().bridge().angle();
    render(*q, 0.015);
    const double arrived = q->engine().bridge().angle();
    check(between > angleAt(-0.2) && between < angleAt(-0.4), "the arm glides between messages");
    check(std::abs(arrived / angleAt(-0.4) - 1.0) < 1e-12, "and arrives as the next one is due");
    render(*q, 0.3);
    q->pitchBend(0, 0.0);
    render(*q, 0.001);
    check(q->engine().bridge().angle() == 0.0, "a message after a pause is a jump");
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

// Each open string, picked at the ordinary stroke by a fresh hand, reads in
// tune on a tuner once the attack has passed (BasstraEngine::restPitch): its
// fundamental over 0.4 to 0.8 s within 0.3 cents of equal temperament from
// A4 = 440 Hz.
void testTunedAtTheOrdinaryStroke()
{
    double worst = 0.0;
    std::printf("open strings at the ordinary stroke, cents over 0.4-0.8 s:");
    for (int s = 0; s < 6; ++s)
    {
        auto p = makePerformer();
        p->noteOn(0, openNote[s], 77, s);
        const auto y = render(*p, 0.8);
        const double tempered = 440.0 * std::pow(2.0, (openNote[s] - 69) / 12.0);
        const double off = 1200.0 * std::log2(peakHz(y, 0.4, 0.4, tempered, 2.0) / tempered);
        std::printf(" %+.2f", off);
        worst = std::max(worst, std::abs(off));
    }
    std::printf("\n");
    check(worst < 0.3, "every open string reads in tune at the ordinary stroke");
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
        {0, [](BasstraPerformer& q) { for (int n : {40, 47, 52, 56, 59, 64}) q.noteOn(0, n, 100); }},
        {9000, [](BasstraPerformer& q) { q.channelPressure(0.8); q.modWheel(0.3); q.pitchBend(0, -0.3); }},
        {14001, [](BasstraPerformer& q) { for (int n : {40, 47, 52, 56, 59, 64}) q.noteOff(0, n); }},
        {14001, [](BasstraPerformer& q) { q.noteOn(0, 27, 1); q.noteOn(0, 62, 90); }},
        {20000, [](BasstraPerformer& q) { q.noteOn(0, 66, 90); }},
        {33333, [](BasstraPerformer& q) { q.noteOn(0, 28, 1); q.noteOn(0, 64, 120); }},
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
        p->noteOn(0, 45, 90);
        render(*p, 0.05);
        const bool against = p->engine().planesOpposed(1);
        firstWith = k > 0 ? firstWith : !against;
        opposed += against ? 1 : 0;
        p->noteOff(0, 45);
        render(*p, 0.5);
    }
    std::printf("tilt: %d of 16 strokes against the top\n", opposed);
    check(firstWith, "a fresh performer's first stroke sets the planes off together");
    check(opposed >= 5 && opposed <= 11, "the hand's tilt changes from stroke to stroke");
}

// The hand's scatter: the first stroke after a reset lands where the controls
// put it, sample for sample; the strokes after it differ in force and in where
// they land, by about the 0.9 dB and 6 mm the recorded player's notes spread.
// Strokes are compared at one tilt, which moves the level by itself.
void testScatter()
{
    const double f0 = BassString::construction(3).openHz;
    auto q = makePerformer();
    q->noteOn(0, 55, 100);
    const auto fresh = render(*q, 0.25);
    auto p = makePerformer();
    std::vector<double> fundamental, third;
    bool firstSame = true;
    for (int k = 0; k < 24; ++k)
    {
        p->noteOn(0, 55, 100);
        const auto y = render(*p, 0.25);
        const bool against = p->engine().planesOpposed(3);
        p->noteOff(0, 55);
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
// fretting hand: the finger reaches its fret before the pick, with a tick
// far under the note, and the note lands as late as the latency says.
void testLookahead()
{
    const auto play = [](bool lookahead, int& latency) {
        auto p = makePerformer();
        basstra::BasstraControls controls;
        controls.lookahead = lookahead;
        p->setControls(controls);
        latency = p->latencySamples();
        // The C on the B string's 1st fret.
        p->noteOn(0, 60, 100);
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
          "the pick lands the latency later");
    float before = 0.0f;
    for (int i = 0; i < aheadOnset - static_cast<int>(0.003 * rate); ++i)
        before = std::max(before, std::abs(ahead[static_cast<size_t>(i)]));
    const double tick = 20.0 * std::log10(before / aheadPeak + 1e-30);
    std::printf("the finger's tick before the pick: %.1f dB under the note\n", -tick);
    check(tick > -80.0 && tick < -25.0, "the finger reaches its fret audibly but quietly before the pick");
    float plainBefore = 0.0f;
    for (int i = 0; i < plainOnset - static_cast<int>(0.003 * rate); ++i)
        plainBefore = std::max(plainBefore, std::abs(plain[static_cast<size_t>(i)]));
    check(plainBefore < 1e-6f, "without the lookahead nothing sounds before the pick");
}

// The fretting hand's scatter: with the lookahead on, the finger reaches its
// fret before each pick, the first time after a reset as the controls put
// it and every time after at a speed of its own, so the ticks before the
// notes spread about as the recorded player's do (6.2 dB, BasstraPerformer.cpp).
void testFrettingHandScatter()
{
    basstra::BasstraControls controls;
    controls.lookahead = true;
    // The C on the B string's 1st fret, picked, and let go.
    const auto play = [](BasstraPerformer& p) {
        p.noteOn(0, 60, 90);
        const auto y = render(p, 0.4);
        p.noteOff(0, 60);
        render(p, 0.3);
        // The steepest step before the pick: the tick's sharp edge.
        const int pick = p.latencySamples();
        double tick = 0.0;
        for (int i = pick - static_cast<int>(0.045 * rate); i < pick - static_cast<int>(0.003 * rate); ++i)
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
        // then release the key to isolate the finger-lift release brush.
        p->modWheel(1.0);
        p->noteOn(0, 76, 10);
        render(*p, 1.0);
        p->modWheel(0.0);
        render(*p, 0.1);
        p->noteOff(0, 76);
        const auto y = render(*p, 0.05);
        return 10.0 * std::log10(energy(y, 0.0, 0.03) + 1e-30);
    };
    const double silent = releaseEnergy(0.0), half = releaseEnergy(0.5), full = releaseEnergy(1.0);
    std::printf("release noise (0, 0.5, 1.0): %.1f, %.1f, %.1f dB\n", silent, half, full);
    check(half > silent + 4.5 && full > half + 4.5 && full > silent + 9.5,
          "releaseNoise scales the finger-lift release brush from silent to full");
}

} // namespace

// Bend, Slide in, Vibrato and Half bend (F#1 and C2 to D2): a bend is struck
// a whole tone low on the note's string and pushed up to it; a slide in starts
// three frets low and lands on the note's fret; the Vibrato key rocks a
// fretted note.
void testGestureKeys()
{
    const auto stringOf = [](const BasstraPerformer& p, int note) {
        for (int k = 0; k < 6; ++k)
            if (p.stringNote(k) == note)
                return k;
        return -1;
    };
    const auto cents = [](double hz, double want) { return 1200.0 * std::log2(hz / want); };
    const auto open = [](const BasstraPerformer& p, int s) {
        return tunedHz(s) * std::sqrt(p.engine().bridge().tensionRatio(s));
    };

    auto p = makePerformer();
    p->noteOn(0, 30, 1);
    check(p->articulation() == BasstraPerformer::Articulation::bend, "F#1 latches Bend");
    p->noteOn(0, 69, 100);
    render(*p, 0.002);
    int s = stringOf(*p, 69);
    check(s >= 0 && p->stringFret(s) == 69 - 2 - openNote[s], "a bend is struck two frets low");
    if (s >= 0)
    {
        const double low = open(*p, s) * fretRatio(s, 69 - 2 - openNote[s]);
        std::printf("bend: struck %+.1f cents from two frets low\n", cents(p->engine().fundamentalHz(s), low));
        check(std::abs(cents(p->engine().fundamentalHz(s), low)) < 5.0,
              "a bend starts a whole tone below the note");
        render(*p, 0.6);
        const double high = low * std::pow(2.0, 2.0 / 12.0);
        std::printf("bend: reaches %+.1f cents from the note\n", cents(p->engine().fundamentalHz(s), high));
        check(std::abs(cents(p->engine().fundamentalHz(s), high)) < 5.0, "a bend reaches the note");
    }

    auto q = makePerformer();
    q->noteOn(0, 36, 1);
    check(q->articulation() == BasstraPerformer::Articulation::slideIn, "C2 latches Slide in");
    q->noteOn(0, 70, 100);
    render(*q, 0.005);
    s = stringOf(*q, 70);
    check(s >= 0 && q->stringFret(s) == 70 - 3 - openNote[s], "a slide in starts three frets low");
    render(*q, 0.5);
    check(s >= 0 && q->stringFret(s) == 70 - openNote[s]
              && std::abs(q->engine().fundamentalHz(s)
                              / (open(*q, s) * fretRatio(s, 70 - openNote[s])) - 1.0) < 1e-9,
          "a slide in lands on the note in tune");

    // An open string's note has nowhere below to come from: it plays plain.
    auto r = makePerformer();
    r->noteOn(0, 30, 1);
    r->noteOn(0, 40, 100);
    render(*r, 0.3);
    check(r->stringNote(0) == 40 && r->stringFret(0) == 0, "a bend below the low E plays it plain");
    // A note whose shift lands on an open string comes up from its first fret.
    auto u = makePerformer();
    u->noteOn(0, 36, 1);
    u->noteOn(0, 67, 100);
    render(*u, 0.005);
    s = stringOf(*u, 67);
    check(s >= 0 && u->stringFret(s) >= 1 && u->stringFret(s) < 67 - openNote[s],
          "a slide in never starts from the open string");

    const auto rocked = [](int key) {
        auto v = makePerformer();
        v->noteOn(0, key, 1);
        v->noteOn(0, 66, 90);
        return render(*v, 0.6);
    };
    check(rocked(37) != rocked(24), "the Vibrato key rocks a fretted note");
    auto v = makePerformer();
    v->noteOn(0, 37, 1);
    check(v->articulation() == BasstraPerformer::Articulation::vibrato, "C#2 latches Vibrato");
    v->noteOn(0, 38, 1);
    check(v->articulation() == BasstraPerformer::Articulation::halfBend, "D2 latches Half bend");
    v->noteOn(0, 69, 100);
    render(*v, 0.002);
    s = stringOf(*v, 69);
    check(s >= 0 && v->stringFret(s) == 69 - 1 - openNote[s], "a half bend is struck a fret low");
    if (s >= 0)
    {
        const double low = open(*v, s) * fretRatio(s, 69 - 1 - openNote[s]);
        render(*v, 0.6);
        check(std::abs(cents(v->engine().fundamentalHz(s), low * std::pow(2.0, 1.0 / 12.0))) < 5.0,
              "a half bend reaches the note");
    }
    v->noteOn(0, 24, 1);
    check(v->articulation() == BasstraPerformer::Articulation::sustain, "C1 takes Vibrato back");
}

void testLookaheadAndEventInvariants()
{
    // 1. After a chord is released, all six strings fall silent within 2.5 s
    // (against ~28 s before the 0 Hz saddle bleed) without a residual DC offset.
    {
        auto p = makePerformer();
        for (int n : {40, 47, 52, 56, 59, 64})
            p->noteOn(0, n, 110);
        render(*p, 0.5);
        for (int n : {40, 47, 52, 56, 59, 64})
            p->noteOff(0, n);
        render(*p, 2.3);
        const auto tail = render(*p, 0.2);
        bool anySounding = false;
        for (int s = 0; s < 6; ++s)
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
            const int chord[] = {48, 52, 55, 60, 64};
            if (reverseOrder)
                for (int i = 4; i >= 0; --i)
                    p->noteOn(0, chord[i], 95);
            else
                for (int i = 0; i < 5; ++i)
                    p->noteOn(0, chord[i], 95);
            return render(*p, 0.15);
        };
        check(playChord(false) == playChord(true),
              "lookahead prepares and strikes a chord identically regardless of MIDI note order");
    }

    // 3. Lookahead honours gesture keyswitches (Bend does not pre-press the
    // unbent target fret; Vibrato does pre-press the fret before the pick).
    {
        basstra::BasstraControls controls;
        controls.lookahead = true;
        auto bendPerf = makePerformer();
        bendPerf->setControls(controls);
        bendPerf->noteOn(0, 30, 1); // F#1: Bend
        bendPerf->noteOn(0, 69, 100);
        const auto bendOut = render(*bendPerf, 0.045); // before 50 ms latency expires
        float bendPrePick = 0.0f;
        for (float v : bendOut)
            bendPrePick = std::max(bendPrePick, std::abs(v));
        check(bendPrePick < 1e-6f, "a queued Bend gesture does not pre-press the unbent fret");

        auto vibPerf = makePerformer();
        vibPerf->setControls(controls);
        vibPerf->noteOn(0, 37, 1); // C#2: Vibrato gesture
        vibPerf->noteOn(0, 60, 100);
        const auto vibOut = render(*vibPerf, 0.045);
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
            p->noteOn(0, 28, 1); // Harmonic
            p->noteOn(0, 76, 110, 5); // 12th-fret harmonic on high E (touch lasts 200 ms)
            render(*p, 0.08);
            if (releaseEarly)
                p->noteOff(0, 76); // Released at 80 ms
            const auto y = render(*p, 0.5); // Spans past the old t = 200 ms liftTouch
            return energy(y, 0.3, 0.2);
        };
        check(harmonicTail(true) < 1e-4 * harmonicTail(false),
              "releasing a harmonic early cancels its pending liftTouch");
    }

    // 5. Striking a second fretted note while another fretted string is mid-
    // vibrato eases the held string's pitch smoothly instead of stepping.
    {
        auto p = makePerformer();
        p->channelPressure(1.0);
        p->noteOn(0, 50, 90, 1); // A string, 5th fret
        render(*p, 0.18);        // well into the first vibrato cycle
        const double beforeHz = p->engine().fundamentalHz(1);
        p->noteOn(0, 62, 90, 3); // G string, 7th fret
        render(*p, static_cast<double>(BasstraEngine::controlPeriod) / rate);
        const double stepCents = std::abs(1200.0 * std::log2(p->engine().fundamentalHz(1) / beforeHz));
        check(stepCents < 5.0,
              "striking a new fretted string does not snap a held string's vibrato pitch");
    }

    // 6. Clean DI compressor and the output limiter: lifts single-note
    // sustain, narrows the chord-to-single-note dynamic gap, and the limiter
    // holds extreme +12 dB strums at its -0.5 dBFS ceiling.
    {
        const auto playSingleAndChord = [](double comp, double outDb = 0.0) {
            basstra::BasstraControls controls;
            controls.compressor = comp;
            controls.outputDecibels = outDb;
            // The velocity-127 chord crosses its strings 8 ms apart, as it
            // did before the stroke's velocity set the pace: this measures
            // the compressor, not the strum.
            controls.strumSeconds = 0.008 * 127.0 / 77.0;
            auto single = makePerformer();
            single->setControls(controls);
            single->noteOn(0, 64, 90);
            const auto sOut = render(*single, 0.4);
            double singleRms = std::sqrt(energy(sOut, 0.05, 0.3) / (0.3 * rate));

            auto chord = makePerformer();
            chord->setControls(controls);
            for (int n : {40, 47, 52, 56, 59, 64})
                chord->noteOn(0, n, 127);
            const auto cOut = render(*chord, 0.4);
            double chordRms = std::sqrt(energy(cOut, 0.05, 0.3) / (0.3 * rate));
            float chordPeak = 0.0f;
            for (float v : cOut)
                chordPeak = std::max(chordPeak, std::abs(v));
            return std::array<double, 3> {singleRms, chordRms, chordPeak};
        };
        const auto dry = playSingleAndChord(0.0);
        const auto comp = playSingleAndChord(0.65);
        const auto hot = playSingleAndChord(1.0, 12.0);
        const double singleLiftDb = 20.0 * std::log10(comp[0] / dry[0]);
        const double dryGapDb = 20.0 * std::log10(dry[1] / dry[0]);
        const double compGapDb = 20.0 * std::log10(comp[1] / comp[0]);
        std::printf("compressor: single-note sustain %+.2f dB, chord/single gap %.2f dB -> %.2f dB, "
                    "+12 dB peak %.2f V\n",
                    singleLiftDb, dryGapDb, compGapDb, hot[2]);
        check(singleLiftDb > 1.8, "the clean DI compressor lifts single-note sustain");
        check(compGapDb < dryGapDb - 1.5,
              "the clean DI compressor narrows the chord-to-single-note dynamic spread");
        check(hot[2] <= ceilingVolts, "the limiter keeps +12 dB 6-string strums at -0.5 dBFS");
        check(hot[2] > 9.4, "and lets them up to it, past the shared limiter's own -1.5 dBFS");
    }

    // 7. Pick gauge (BasstraControls::pick) shapes plectrum stiffness and
    // grip-slide release across wound and plain strings: a heavy pick (1.0)
    // produces a brighter 2-5 kHz attack on the wound low E than a thin pick (0.0).
    {
        const auto attackTop = [](double pickGauge) {
            auto p = makePerformer();
            basstra::BasstraControls controls;
            controls.pick = pickGauge;
            p->setControls(controls);
            p->noteOn(0, 40, 100); // Open low E (.046w)
            const auto y = render(*p, 0.05);
            const double f0 = BassString::construction(0).openHz;
            double high = 0.0;
            for (int n = 28; n <= 45; ++n)
                high += std::pow(10.0, 0.1 * level(y, 0.002, 0.025, n * f0));
            return 10.0 * std::log10(high) - level(y, 0.002, 0.025, 2.0 * f0);
        };
        const double thin = attackTop(0.0);
        const double medium = attackTop(0.5);
        const double heavy = attackTop(1.0);
        std::printf("pick gauge on open E2 (2.3-3.7 kHz vs 2nd partial): thin %.1f, medium %.1f, heavy %.1f dB\n",
                    thin, medium, heavy);
        check(heavy > medium + 1.0 && medium > thin + 1.0,
              "a heavier pick gauge brightens the wound-string attack transient");
    }

    // 8. Pick position (BasstraControls::pickMetres) combines comb-filter node
    // placement with boundary-stiffness slip speed: picking near the bridge
    // (0.040 m) produces a markedly brighter upper-register attack than over
    // the neck (0.180 m).
    {
        const auto pickBrightness = [](double metres) {
            auto p = makePerformer();
            basstra::BasstraControls controls;
            controls.pickMetres = metres;
            p->setControls(controls);
            p->noteOn(0, 50, 100, 2); // Open D3
            const auto y = render(*p, 0.06);
            const double f0 = BassString::construction(2).openHz;
            double high = 0.0;
            for (int n = 10; n <= 20; ++n)
                high += std::pow(10.0, 0.1 * level(y, 0.002, 0.03, n * f0));
            return 10.0 * std::log10(high) - level(y, 0.002, 0.03, f0);
        };
        const double bridgePick = pickBrightness(0.040);
        const double neckPick = pickBrightness(0.180);
        std::printf("pick position on D3 (10th-20th partials re f0): bridge %.1f dB, neck %.1f dB\n",
                    bridgePick, neckPick);
        check(bridgePick > neckPick + 4.0,
              "picking near the bridge saddle produces a crisper, brighter attack than over the neck");
    }

    // 9. Legato pull-off hooks the string in the opposed horizontal plane,
    // contrasting with a downward hammer-on.
    {
        auto p = makePerformer();
        p->noteOn(0, 26, 1); // Legato
        p->noteOn(0, 62, 100, 3); // G string, 7th fret
        render(*p, 0.08);
        p->noteOn(0, 64, 100, 3); // Hammer-on to 9th fret
        render(*p, 0.02);
        const bool hammerOpposed = p->engine().planesOpposed(3);
        render(*p, 0.06);
        p->noteOn(0, 62, 100, 3); // Pull-off back to 7th fret
        render(*p, 0.02);
        const bool pullOpposed = p->engine().planesOpposed(3);
        check(!hammerOpposed && pullOpposed,
              "a hammer-on strikes in the vertical plane while a pull-off hooks laterally");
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
        p->noteOn(0, 26, 1); // Hammer-on
        p->noteOn(0, 62, 100, 3); // G string, 7th fret
        render(*p, 0.08);
        move(*p, 62, 64); // hammer to the 9th
        render(*p, 0.02);
        const bool hammerOpposed = p->engine().planesOpposed(3);
        render(*p, 0.06);
        move(*p, 64, 62); // pull back to the 7th
        render(*p, 0.02);
        check(p->stringNote(3) == 62 && !hammerOpposed && p->engine().planesOpposed(3),
              "a back-to-back pull-off hooks the string from the fret it leaves");

        auto q = makePerformer();
        q->noteOn(0, 27, 1); // Slide
        q->noteOn(0, 62, 100, 3);
        render(*q, 0.08);
        const double start = q->engine().fundamentalHz(3);
        move(*q, 62, 67);
        double lowest = start;
        for (int i = 0; i < 100; ++i)
        {
            render(*q, 0.004);
            lowest = std::min(lowest, q->engine().fundamentalHz(3));
        }
        check(q->stringNote(3) == 67 && lowest > 0.999 * start,
              "a back-to-back slide goes up from its own fret, never back to the nut");
    }
}

// C0 to F0, held, solo the strings: notes go to a soloed string first, to the
// others only when no soloed string can take them.
void testSoloStrings()
{
    const auto stringOf = [](const BasstraPerformer& p, int note) {
        for (int k = 0; k < 6; ++k)
            if (p.stringNote(k) == note)
                return k;
        return -1;
    };
    {
        auto p = makePerformer();
        p->noteOn(0, 12, 1); // solo the low E
        p->noteOn(0, 59, 100);
        render(*p, 0.05);
        check(p->soloStrings() == 1 && stringOf(*p, 59) == 0 && p->stringFret(0) == 19,
              "a soloed string takes a note another string would play open");
    }
    {
        auto p = makePerformer();
        p->noteOn(0, 17, 1); // solo the high E
        p->noteOn(0, 40, 100);
        render(*p, 0.05);
        check(stringOf(*p, 40) == 0, "a note below the soloed string's range plays on another");
    }
    {
        auto p = makePerformer();
        p->noteOn(0, 15, 1); // solo the G
        p->noteOn(0, 62, 100);
        render(*p, 0.05);
        p->noteOn(0, 67, 100); // overlapping keys: the line stays on the G
        render(*p, 0.05);
        check(stringOf(*p, 67) == 3 && stringOf(*p, 62) < 0,
              "an overlapping note re-frets the soloed string its line is on");
    }
    {
        auto p = makePerformer();
        p->noteOn(0, 15, 1); // the G and the B
        p->noteOn(0, 16, 1);
        p->noteOn(0, 64, 100);
        p->noteOn(0, 67, 100);
        p->noteOn(0, 71, 100);
        render(*p, 0.1);
        const int a = stringOf(*p, 64), b = stringOf(*p, 67), c = stringOf(*p, 71);
        const int onSolo = (a == 3 || a == 4) + (b == 3 || b == 4) + (c == 3 || c == 4);
        check(a >= 0 && b >= 0 && c >= 0 && onSolo == 2,
              "a chord fills the soloed strings and the rest plays on the others");
    }
    {
        // Not latching: a solo lasts while its key is held.
        auto p = makePerformer();
        p->noteOn(0, 12, 1);
        p->noteOn(0, 13, 1);
        render(*p, 0.01);
        const bool both = p->soloStrings() == 3;
        p->noteOff(0, 12);
        render(*p, 0.01);
        const bool oneLeft = p->soloStrings() == 2;
        p->noteOff(0, 13);
        render(*p, 0.01);
        const bool released = p->soloStrings() == 0;
        p->noteOn(0, 12, 1);
        p->noteOn(0, 12, 1); // pressed again while held: still soloed
        render(*p, 0.01);
        const bool notToggled = p->soloStrings() == 1;
        p->noteOff(0, 12);
        p->noteOn(0, 14, 1);
        p->noteOn(0, 18, 1); // F#0 is no key any more: the solo held on
        render(*p, 0.01);
        const bool f18Ignored = p->soloStrings() == 4;
        p->noteOff(0, 18);
        p->noteOff(0, 14);
        render(*p, 0.01);
        check(both && oneLeft && released && notToggled && f18Ignored && p->soloStrings() == 0,
              "a solo key solos its string only while held, and F#0 does nothing");
        p->noteOn(0, 59, 100); // after the solo keys let go, the note plays where it would
        render(*p, 0.05);
        check(stringOf(*p, 59) != 0, "a released solo no longer steers notes");
    }
    {
        // Hammer-on: the line on the soloed string goes on, though a newer
        // line rings on another string.
        auto p = makePerformer();
        p->noteOn(0, 16, 1); // solo the B
        p->noteOn(0, 26, 1); // Hammer-on
        p->noteOn(0, 62, 100); // B string, 3rd fret
        render(*p, 0.05);
        p->noteOn(0, 60, 100, 3); // the G's 5th fret, asked for
        render(*p, 0.05);
        p->noteOn(0, 63, 100); // hammer on the B, not the newer G
        render(*p, 0.02);
        check(stringOf(*p, 63) == 4, "legato continues the soloed string's line first");
    }
    {
        // Read ahead: the lookahead's fretting hand sees a solo key sent
        // with the notes.
        auto p = makePerformer();
        auto c = p->controls();
        c.lookahead = true;
        p->setControls(c);
        p->noteOn(0, 12, 1);
        p->noteOn(0, 59, 100);
        render(*p, 0.15);
        check(stringOf(*p, 59) == 0, "the lookahead plays a soloed note where the solo puts it");
    }
}

void testFingerWheel()
{
    auto p = makePerformer();
    auto config = p->controls();
    config.fingerBendWheel = true;
    p->setControls(config);
    p->noteOn(0, 60, 90, 2);
    render(*p, .080);
    p->noteOn(0, 67, 90, 4);
    render(*p, .080);
    const auto cents = [&](int s) {
        return 1200.0 * std::log2(p->engine().bridge().bendRatio(s));
    };
    p->pitchBend(0, 1.0);
    render(*p, .004);
    const double start = cents(4);
    render(*p, .030);
    const double moving = cents(4);
    render(*p, .200);
    check(start >= 0.0 && start < 20.0 && moving > 80.0 && moving < 180.0
          && std::abs(cents(4) - 200.0) < .1 && cents(2) == 0.0,
          "finger wheel progressively pulls the last fretted string to pitch");
    p->pitchBend(0, 0.0);
    render(*p, .008);
    check(cents(4) > 100.0 && cents(4) < 199.0, "finger unloads gradually on a wheel release");
    render(*p, .160);
    check(std::abs(cents(4)) < .1, "finger release settles on the fret");
    p->noteOn(0, 40, 90, 0);
    render(*p, .050);
    p->pitchBend(0, 1.0);
    render(*p, .180);
    check(cents(4) == 0.0 && cents(0) == 0.0, "an open note cannot transfer the pull to an older fretted note");
    p->pitchBend(0, -.22);
    render(*p, .150);
    check(p->engine().bridge().tensionRatio(0) < 1.0, "negative finger-mode wheel still dips the arm");
    p->pitchBend(0, .7);
    render(*p, .150);
    config.fingerBendWheel = false;
    p->setControls(config);
    render(*p, .180);
    check(p->engine().bridge().tensionRatio(0) > 1.0, "changing bend mode routes the held wheel to the bridge");
    std::printf("finger bend wheel: 4ms %.2f cents, 34ms %.2f cents\n", start, moving);
}

// The Telecaster has no arm: with the bend mode left on the arm, its wheel
// pulls the last fretted string, and below centre moves nothing.
void testTeleWheel()
{
    auto p = makePerformer();
    auto config = p->controls();
    config.circuit.guitar = basstra::BassCircuit::Guitar::tele;
    p->setControls(config);
    p->noteOn(0, 67, 90, 4);
    render(*p, .080);
    p->pitchBend(0, 1.0);
    render(*p, .250);
    check(std::abs(1200.0 * std::log2(p->engine().bridge().bendRatio(4)) - 200.0) < .1,
          "the Tele's wheel pulls the last fretted string");
    p->pitchBend(0, -1.0);
    render(*p, .250);
    check(p->engine().bridge().angle() == 0.0 && p->engine().bridge().tensionRatio(0) == 1.0,
          "below centre the Tele's wheel moves no arm");
}

void testPlayerNoise()
{
    const auto setup = [](double noise) {
        auto p = makePerformer();
        auto c = p->controls();
        c.playerNoise = noise;
        p->setControls(c);
        return p;
    };
    auto dry = setup(-0.5), wet = setup(2.0);
    check(dry->controls().playerNoise == 0.0 && wet->controls().playerNoise == 1.0
              && !(dry->controls() == wet->controls()),
          "player noise is normalized and participates in the controls snapshot");
    const auto idle = render(*wet, 0.1);
    check(std::all_of(idle.begin(), idle.end(), [](float x) { return x == 0.0f; }),
          "the moving hands are silent at rest");

    // The force of a fretted attack stretches its own string. A lighter
    // stroke or a lower setting reduces the rise; the finger then settles.
    const auto excessCents = [&](int string, int fret, int velocity, double amount, bool harmonic) {
        auto a = setup(0.0), b = setup(amount);
        if (harmonic)
        {
            a->noteOn(0, 28, 90);
            b->noteOn(0, 28, 90);
        }
        a->noteOn(0, openNote[string] + fret, velocity, string);
        b->noteOn(0, openNote[string] + fret, velocity, string);
        std::array<double, 2> cents {};
        const double duration[] = {0.007, 0.105};
        for (size_t i = 0; i < cents.size(); ++i)
        {
            render(*a, duration[i]);
            render(*b, duration[i]);
            cents[i] = 1200.0 * std::log2(b->engine().fundamentalHz(string)
                                          / a->engine().fundamentalHz(string));
        }
        return cents;
    };
    const auto soft = excessCents(0, 5, 45, 0.45, false);
    const auto hard = excessCents(0, 5, 119, 0.45, false);
    const auto full = excessCents(0, 5, 127, 1.0, false);
    const auto open = excessCents(0, 0, 119, 1.0, false);
    const auto harmonic = excessCents(0, 12, 119, 1.0, true);
    std::printf("Player Noise fret pressure at 7 ms: soft %.2f, firm %.2f cents (45%%); full %.2f; settled %.4f\n",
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
        for (int note : {43, 47, 45, 48})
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
    const auto a = phrase(0.0, 97);
    const auto b = phrase(0.45, 97);
    check(b == phrase(0.45, 251), "pick and finger gestures are deterministic across host block sizes");
    double difference = 0.0, energy = 0.0;
    for (size_t i = 0; i < a.size(); ++i)
    {
        difference += (a[i] - b[i]) * (a[i] - b[i]);
        energy += a[i] * a[i];
    }
    const double relative = 10.0 * std::log10(difference / energy);
    std::printf("Player Noise played low-string phrase at 45%%: difference %.1f dB relative to original\n", relative);
    check(std::isfinite(relative) && relative > -38.0,
          "player noise audibly changes a played phrase at a moderate setting");
}

// What a reset forgets and what it keeps. It starts the sound and the held
// keys again: a solo key whose note-off then never comes must not leave its
// string soloed. What a keyswitch latched stays latched, the fingers as much
// as the articulation and the stroke.
void testResetForgetsHeldKeys()
{
    auto p = makePerformer();
    p->noteOn(0, 12, 100); // hold the low E's solo
    p->noteOn(0, 25, 100); // latch Dead
    p->noteOn(0, 32, 100); // latch Up
    p->noteOn(0, 35, 100); // latch the fingers
    p->reset();
    check(p->soloStrings() == 0, "a reset lets go of a held solo key");
    check(p->articulation() == BasstraPerformer::Articulation::deadNote
              && p->stroke() == BasstraPerformer::Stroke::up && p->isFingerPlucking(),
          "a reset keeps every latched keyswitch, the fingers included");
    p->noteOn(0, 14, 100);
    p->allNotesOff();
    check(p->soloStrings() == 0, "all notes off lets go of a held solo key");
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

// Reason Studios' reviewers play any key of a piano. Every one from A0 to C8
// that is not a keyswitch sounds at its own pitch, those past the guitar's
// compass on its outer strings with the speaking length scaled to the key.
void testEveryPianoKey()
{
    for (const double fs : {44100.0, 48000.0, 96000.0})
        for (int note = 21; note <= 108; ++note)
        {
            if (note >= 24 && note <= 38)
                continue; // the keyswitches
            auto p = std::make_unique<BasstraPerformer>();
            p->prepare(fs);
            p->noteOn(0, note, 100);
            std::vector<float> x(static_cast<size_t>(0.4 * fs));
            p->render(x.data(), static_cast<int>(x.size()));
            float peak = 0.0f;
            for (const float v : x)
                peak = std::max(peak, std::abs(v));
            const double wanted = 440.0 * std::pow(2.0, (note - 69) / 12.0);
            // A0's 27.5 Hz is too slow for 0.3 s to place it closer: read its
            // fourth partial, which the string's stiffness barely moves.
            const int partial = note < 40 ? 4 : 1;
            const double cents = centsFrom(x, fs, partial * wanted);
            if (peak < 0.02f || std::abs(cents) > 25.0)
            {
                std::printf("key %d at %.0f Hz: peak %.4f, %+.0f cents\n", note, fs,
                            static_cast<double>(peak), cents);
                check(false, "every piano key sounds at its own pitch");
            }
        }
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
    for (const int note : {40, 57, 76})
    {
        const double wanted = 440.0 * std::pow(2.0, (note - 69) / 12.0);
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
        p->noteOn(0, 45, 100, 0);
        render(*p, 0.03);
        p->noteOff(0, 45);
        render(*p, 0.002);
        p->noteOn(0, 47, 100, 0);
        drainAndCheck(*p, "re-picking mid-release does not leave rub active");
    }
    {
        auto p = setup();
        p->noteOn(0, 45, 100, 0);
        render(*p, 0.03);
        p->noteOff(0, 45);
        render(*p, 0.002);
        p->noteOn(0, 28, 1); // Harmonic
        p->noteOn(0, 47, 100, 0);
        drainAndCheck(*p, "playing a harmonic mid-release stops rub");
    }
    {
        auto p = setup();
        p->noteOn(0, 45, 100, 0);
        render(*p, 0.03);
        p->noteOff(0, 45);
        render(*p, 0.002);
        p->noteOn(0, 34, 1); // Damp
        drainAndCheck(*p, "damping mid-release stops rub");
    }
    {
        auto p = makePerformer();
        auto c = p->controls();
        c.releaseNoise = 0.0;
        p->setControls(c);
        p->noteOn(0, 45, 100, 0);
        render(*p, 0.04);
        p->noteOn(0, 27, 1); // Slide
        p->noteOn(0, 50, 100);
        render(*p, 0.02);
        p->allNotesOff();
        drainAndCheck(*p, "allNotesOff mid-slide with releaseNoise=0 stops rub");
    }
}

void testOpenPullOffAndBentLegato()
{
    {
        auto p = makePerformer();
        auto c = p->controls();
        c.fingerBendWheel = true;
        p->setControls(c);
        p->noteOn(0, 26, 1); // Hammer-on / Pull-off
        p->noteOn(0, 45, 100, 0);
        render(*p, 0.05);
        p->noteOn(0, 40, 100); // Pull off to open E2
        render(*p, 0.05);
        p->channelPressure(1.0);
        p->pitchBend(0, 1.0);
        render(*p, 0.12);
        check(p->stringFret(0) == 0 && p->engine().bridge().bendRatio(0) == 1.0,
              "pull-off to an open string clears fretted state and ignores vibrato/wheel bend");
    }
    {
        auto p = makePerformer();
        auto c = p->controls();
        c.fingerBendWheel = true;
        p->setControls(c);
        p->noteOn(0, 45, 100, 0);
        render(*p, 0.05);
        p->pitchBend(0, 1.0);
        render(*p, 0.12);
        p->noteOff(0, 45);
        render(*p, 0.01);
        p->noteOn(0, 26, 1);
        p->pitchBend(0, 0.0);
        p->noteOn(0, 47, 100);
        render(*p, 0.06);
        check(p->engine().bridge().bendRatio(0) == 1.0,
              "legato onto a previously bent released string resets stale bend");
    }
    {
        auto p = makePerformer();
        auto c = p->controls();
        c.releaseNoise = 0.0;
        p->setControls(c);
        p->noteOn(0, 45, 100, 0);
        render(*p, 0.04);
        p->noteOn(0, 27, 1); // Slide down to open E2
        p->noteOn(0, 40, 100);
        render(*p, 0.30);
        p->channelPressure(1.0);
        render(*p, 0.08);
        check(p->stringFret(0) == 0 && p->engine().bridge().bendRatio(0) == 1.0,
              "sliding down to an open string leaves it unfretted");
    }
}

void testConnectedLookaheadFretNoise()
{
    const auto runPhrase = [](double relNoise, double playNoise, int block) {
        auto p = makePerformer();
        auto c = p->controls();
        c.lookahead = true;
        c.releaseNoise = relNoise;
        c.playerNoise = playNoise;
        p->setControls(c);
        std::vector<float> out;
        auto append = [&](const std::vector<float>& chunk) {
            out.insert(out.end(), chunk.begin(), chunk.end());
        };
        p->noteOn(0, 12, 1); // solo E2 string
        p->noteOn(0, 45, 95);
        append(render(*p, 0.10, block));
        p->noteOff(0, 45);
        append(render(*p, 0.025, block)); // 25 ms gap < 35 ms pressSeconds
        p->noteOn(0, 48, 95);
        append(render(*p, 0.10, block));
        return out;
    };
    const auto a = runPhrase(0.0, 0.0, 128);
    const auto b = runPhrase(1.0, 1.0, 128);
    const auto b2 = runPhrase(1.0, 1.0, 257);
    double diff = 0.0;
    for (size_t i = 0; i < a.size(); ++i)
    {
        check(std::isfinite(b[i]), "connected lookahead phrase stays finite");
        const double d = b[i] - a[i];
        diff += d * d;
    }
    check(diff > 1e-6 && b == b2,
          "tight lookahead transition budgets shift/press noise deterministically across blocks");
}

void testPickEdgeCases()
{
    for (const bool up : {false, true})
        for (const bool useFingers : {false, true})
            for (const int note : {85, 108})
            {
                auto p = makePerformer();
                auto c = p->controls();
                c.pickMetres = 0.250;
                p->setControls(c);
                p->noteOn(0, up ? 32 : 31, 1);
                if (useFingers)
                    p->noteOn(0, 35, 1);
                p->noteOn(0, note, 100);
                const auto x = render(*p, 0.45);
                float peak = 0.0f;
                bool ok = true;
                for (const float v : x)
                {
                    if (!std::isfinite(v))
                        ok = false;
                    peak = std::max(peak, std::abs(v));
                }
                const double wanted = 440.0 * std::pow(2.0, (note - 69) / 12.0);
                const double cents = centsFrom(x, rate, wanted);
                check(ok && peak > 0.01f && std::abs(cents) < 25.0,
                      "high frets and extended upper keys stay in tune across stroke and finger modes");
            }

    const auto playOpen = [](double gauge, bool useFingers) {
        auto p = makePerformer();
        auto c = p->controls();
        c.pick = gauge;
        p->setControls(c);
        if (useFingers)
            p->noteOn(0, 35, 1);
        p->noteOn(0, 40, 110, 0);
        return render(*p, 0.08);
    };
    const auto thin = playOpen(0.0, false);
    const auto heavy = playOpen(1.0, false);
    const auto fing = playOpen(1.0, true);
    double thinHeavyDiff = 0.0, pickFingerDiff = 0.0;
    for (size_t i = 0; i < thin.size(); ++i)
    {
        thinHeavyDiff += (thin[i] - heavy[i]) * (thin[i] - heavy[i]);
        pickFingerDiff += (heavy[i] - fing[i]) * (heavy[i] - fing[i]);
    }
    check(thinHeavyDiff > 1e-4 && pickFingerDiff > 1e-4,
          "pick gauge and fingers mode shape the attack distinctly");
}

void testAllControlsAndKeyswitchesHaveSoundImpact()
{
    const auto rmsDiff = [](const std::vector<float>& a, const std::vector<float>& b) {
        const size_t n = std::min(a.size(), b.size());
        double s = 0.0;
        for (size_t i = 0; i < n; ++i)
        {
            const double d = static_cast<double>(a[i]) - static_cast<double>(b[i]);
            s += d * d;
        }
        return std::sqrt(s / static_cast<double>(n));
    };
    const auto renderControls = [](const basstra::BasstraControls& c, bool chord = false,
                                   bool bend = false) {
        auto p = makePerformer();
        p->setControls(c);
        p->noteOn(0, 45, 100);
        if (chord)
        {
            p->noteOn(0, 52, 100);
            p->noteOn(0, 57, 100);
            p->noteOn(0, 64, 100);
        }
        auto x = render(*p, 0.06);
        if (bend)
            p->pitchBend(0, 0.8);
        p->noteOff(0, 45);
        const auto tail = render(*p, 0.08);
        x.insert(x.end(), tail.begin(), tail.end());
        return x;
    };

    const basstra::BasstraControls base;
    check(rmsDiff(renderControls(base),
                  renderControls([&] { auto c = base; c.circuit.position = basstra::BassCircuit::Position::bridge; return c; }()))
              > 1e-3,
          "pickup switch position has audible impact");
    check(rmsDiff(renderControls(base),
                  renderControls([&] { auto c = base; c.circuit.volume = 0.3; return c; }()))
              > 1e-3,
          "circuit volume has audible impact");
    check(rmsDiff(renderControls(base),
                  renderControls([&] { auto c = base; c.circuit.toneNeck = 0.0; return c; }()))
              > 1e-3,
          "neck tone knob has audible impact");
    {
        auto midBase = base;
        midBase.circuit.position = basstra::BassCircuit::Position::middle;
        auto midToned = midBase;
        midToned.circuit.toneMiddle = 0.0;
        check(rmsDiff(renderControls(midBase), renderControls(midToned)) > 1e-3,
              "middle tone knob has audible impact");
    }
    check(rmsDiff(renderControls(base),
                  renderControls([&] { auto c = base; c.pickMetres = 0.22; return c; }()))
              > 1e-3,
          "pick position has audible impact");
    check(rmsDiff(renderControls(base),
                  renderControls([&] { auto c = base; c.pick = 0.0; return c; }()))
              > 1e-4,
          "pick gauge has audible impact");
    check(rmsDiff(renderControls(base, true),
                  renderControls([&] { auto c = base; c.strumSeconds = 0.025; return c; }(), true))
              > 1e-3,
          "strum speed has audible impact");
    check(rmsDiff(renderControls(base),
                  renderControls([&] { auto c = base; c.releaseNoise = 1.0; return c; }()))
              > 1e-4,
          "release noise has audible impact");
    check(rmsDiff(renderControls(base),
                  renderControls([&] { auto c = base; c.playerNoise = 1.0; return c; }()))
              > 1e-4,
          "player noise has audible impact");
    check(rmsDiff(renderControls(base),
                  renderControls([&] { auto c = base; c.compressor = 1.0; return c; }()))
              > 1e-3,
          "compressor has audible impact");
    check(rmsDiff(renderControls(base),
                  renderControls([&] { auto c = base; c.outputDecibels = -6.0; return c; }()))
              > 1e-3,
          "output gain has audible impact");
    check(rmsDiff(renderControls(base, false, true),
                  renderControls([&] { auto c = base; c.fingerBendWheel = true; return c; }(),
                                 false, true))
              > 1e-3,
          "fingerBendWheel has audible impact");
    check(rmsDiff(renderControls(base),
                  renderControls([&] { auto c = base; c.lookahead = true; return c; }()))
              > 1e-3,
          "lookahead switch shifts event timing cleanly");

    // Performance controllers and Master Tune
    {
        auto p0 = makePerformer(), p1 = makePerformer();
        p0->noteOn(0, 45, 100);
        p1->noteOn(0, 45, 100);
        p1->pitchBend(0, -1.0);
        check(rmsDiff(render(*p0, 0.15), render(*p1, 0.15)) > 1e-3, "pitch bend arm has audible impact");
    }
    {
        auto p0 = makePerformer(), p1 = makePerformer();
        p0->noteOn(0, 45, 100);
        p1->setMasterTune(40.0);
        p1->noteOn(0, 45, 100);
        check(rmsDiff(render(*p0, 0.12), render(*p1, 0.12)) > 1e-3, "master tune has audible impact");
    }
    {
        auto p0 = makePerformer(), p1 = makePerformer();
        p0->noteOn(0, 45, 100);
        p1->noteOn(0, 45, 100);
        p1->modWheel(0.9);
        check(rmsDiff(render(*p0, 0.15), render(*p1, 0.15)) > 1e-3, "mod wheel palm mute has audible impact");
    }
    {
        auto p0 = makePerformer(), p1 = makePerformer();
        p0->noteOn(0, 47, 100);
        p1->noteOn(0, 47, 100);
        p1->channelPressure(1.0);
        check(rmsDiff(render(*p0, 0.25), render(*p1, 0.25)) > 1e-3, "channel pressure vibrato has audible impact");
    }
    {
        auto p0 = makePerformer(), p1 = makePerformer();
        p0->noteOn(0, 45, 100);
        p1->sustain(true);
        p1->noteOn(0, 45, 100);
        render(*p0, 0.04);
        render(*p1, 0.04);
        p0->noteOff(0, 45);
        p1->noteOff(0, 45);
        check(rmsDiff(render(*p0, 0.15), render(*p1, 0.15)) > 1e-3, "sustain pedal has audible impact");
    }

    // All 21 keyswitch notes (12..17 solos, 24..38 articulations/strokes/damp/fingers)
    const auto ksRef = [] {
        auto p = makePerformer();
        p->noteOn(0, 24, 1); // Sustain
        p->noteOn(0, 31, 1); // Downstroke
        p->noteOn(0, 48, 100);
        auto a = render(*p, 0.05);
        p->noteOn(0, 52, 100);
        auto b = render(*p, 0.30);
        a.insert(a.end(), b.begin(), b.end());
        return a;
    }();
    {
        auto p = makePerformer();
        p->noteOn(0, 25, 1); // Mute first
        p->noteOn(0, 24, 1); // Sustain restores ordinary notes
        p->noteOn(0, 32, 1); // Upstroke first
        p->noteOn(0, 31, 1); // Downstroke restores downstrokes
        p->noteOn(0, 48, 100);
        auto a = render(*p, 0.05);
        p->noteOn(0, 52, 100);
        auto b = render(*p, 0.30);
        a.insert(a.end(), b.begin(), b.end());
        check(a == ksRef, "Sustain and Downstroke keyswitches restore normal downstrokes");
    }
    for (int key = 25; key <= 38; ++key)
    {
        if (key == 31)
            continue;
        auto p = makePerformer();
        if (key == 32 || key == 33 || key == 35)
        {
            p->noteOn(0, key, 1);
            p->noteOn(0, 48, 100);
            auto a = render(*p, 0.05);
            p->noteOn(0, 52, 100);
            auto b = render(*p, 0.30);
            a.insert(a.end(), b.begin(), b.end());
            check(rmsDiff(ksRef, a) > 1e-4, "stroke/finger keyswitch impacts audio");
        }
        else if (key == 34)
        {
            p->noteOn(0, 48, 100);
            auto a = render(*p, 0.05);
            p->noteOn(0, 34, 1);
            auto b = render(*p, 0.30);
            a.insert(a.end(), b.begin(), b.end());
            check(rmsDiff(ksRef, a) > 1e-3, "damp keyswitch stops ringing sound");
        }
        else
        {
            p->noteOn(0, 31, 1);
            p->noteOn(0, 48, 100);
            auto a = render(*p, 0.05);
            p->noteOn(0, key, 1);
            p->noteOn(0, 52, 100);
            auto b = render(*p, 0.30);
            a.insert(a.end(), b.begin(), b.end());
            check(rmsDiff(ksRef, a) > 1e-4, "articulation/gesture keyswitch impacts audio");
        }
    }
    for (int s = 0; s < 6; ++s)
    {
        auto p = makePerformer();
        p->noteOn(0, 12 + s, 1);
        p->noteOn(0, openNote[s] + 5, 100);
        render(*p, 0.02);
        check((p->soloStrings() & (1u << s)) != 0 && p->stringNote(s) == openNote[s] + 5,
              "every solo key C0..F0 routes notes onto its soloed string");
    }
}

double peakCentsFrom(const std::vector<float>& x, double fs, double startSeconds,
                     double lengthSeconds, double expectedHz)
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
            const double window = 0.5
                - 0.5 * std::cos(2.0 * pi * static_cast<double>(i) / static_cast<double>(length - 1));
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
            b = x2; x2 = x1; m2 = m1;
            x1 = b - golden * (b - a);
            m1 = mag(expectedHz * std::pow(2.0, x1 / 1200.0));
        }
        else
        {
            a = x1; x1 = x2; m1 = m2;
            x2 = a + golden * (b - a);
            m2 = mag(expectedHz * std::pow(2.0, x2 / 1200.0));
        }
    }
    return 0.5 * (a + b);
}

void testAllTonesTuned()
{
    auto p = makePerformer();
    double worstKey = 0.0;
    for (int note = 21; note <= 108; ++note)
    {
        if (note >= 24 && note <= 38)
            continue;
        p->reset();
        p->noteOn(0, note, 77);
        const bool high = note > 85;
        const auto y = render(*p, high ? 0.35 : 0.85);
        const double target = 440.0 * std::pow(2.0, (note - 69) / 12.0);
        const double err = std::abs(peakCentsFrom(y, rate, high ? 0.12 : 0.35, high ? 0.20 : 0.45, target));
        worstKey = std::max(worstKey, err);
    }
    std::printf("all Strat piano keys (21..108) at ordinary velocity: %.2f cents worst\n", worstKey);
    check(worstKey < 2.5, "every Strat piano key is accurately tuned");

    auto tele = makePerformer();
    auto tc = tele->controls();
    tc.circuit.guitar = basstra::BassCircuit::Guitar::tele;
    tele->setControls(tc);
    double worstTele = 0.0;
    for (int note : {21, 39, 40, 45, 50, 55, 59, 64, 76, 85, 96, 108})
    {
        tele->reset();
        tele->noteOn(0, note, 77);
        const bool high = note > 85;
        const auto y = render(*tele, high ? 0.35 : 0.85);
        const double target = 440.0 * std::pow(2.0, (note - 69) / 12.0);
        const double err = std::abs(peakCentsFrom(y, rate, high ? 0.12 : 0.35, high ? 0.20 : 0.45, target));
        worstTele = std::max(worstTele, err);
    }
    std::printf("Telecaster piano sweep: %.2f cents worst\n", worstTele);
    check(worstTele < 2.5, "Telecaster notes are accurately tuned");

    double worstHarm = 0.0;
    for (int note = 40; note <= 98; ++note)
    {
        p->reset();
        p->noteOn(0, 28, 100);
        p->noteOn(0, note, 77);
        const auto y = render(*p, 0.7);
        const double target = 440.0 * std::pow(2.0, (note - 69) / 12.0);
        const double err = std::abs(peakCentsFrom(y, rate, 0.22, 0.40, target));
        worstHarm = std::max(worstHarm, err);
    }
    std::printf("untabbed harmonics (40..98): %.2f cents worst\n", worstHarm);
    check(worstHarm < 4.0, "every untabbed harmonic sounds within 4 cents of equal temperament");

    double worstPalm = 0.0;
    for (int s = 0; s < 6; ++s)
        for (int fret : {0, 5, 12, 17, 21})
        {
            p->reset();
            p->noteOn(0, 24, 100); // reset preserves latched keyswitch (Harmonic above); restore Sustain
            p->modWheel(1.0);
            const int note = openNote[s] + fret;
            p->noteOn(0, note, 77, s);
            const auto y = render(*p, 0.10);
            const double target = 440.0 * std::pow(2.0, (note - 69) / 12.0);
            const double err = std::abs(peakCentsFrom(y, rate, 0.008, 0.080, target));
            worstPalm = std::max(worstPalm, err);
        }
    std::printf("full palm mute across strings 0..5 frets 0..21: %.2f cents worst\n", worstPalm);
    check(worstPalm < 4.0, "full palm mute stays in tune across all strings and frets");

    // Sweeping the mod wheel on ringing notes keeps pitch steady without clicks.
    for (int note : {55, 64})
    {
        p->reset();
        p->noteOn(0, 24, 100);
        p->noteOn(0, note, 77);
        std::vector<float> out(48000);
        double maxDiff = 0.0;
        for (int b = 0; b < 48000 / 64; ++b)
        {
            const double t = b * 64.0 / rate;
            double mw = 0.0;
            if (t >= 0.15 && t < 0.35)
                mw = (t - 0.15) / 0.20;
            else if (t >= 0.35 && t < 0.50)
                mw = 1.0;
            else if (t >= 0.50 && t < 0.70)
                mw = 1.0 - (t - 0.50) / 0.20;
            p->modWheel(mw);
            p->render(out.data() + b * 64, 64);
        }
        for (size_t i = 4800; i + 1 < out.size(); ++i)
            maxDiff = std::max<double>(maxDiff, std::abs(out[i + 1] - out[i]));
        const double target = 440.0 * std::pow(2.0, (note - 69) / 12.0);
        check(std::abs(peakCentsFrom(out, rate, 0.05, 0.10, target)) < 4.0
                  && std::abs(peakCentsFrom(out, rate, 0.25, 0.10, target)) < 4.0
                  && std::abs(peakCentsFrom(out, rate, 0.35, 0.08, target)) < 4.0
                  && maxDiff < 0.2,
              "live mod wheel palm-mute sweep keeps ringing notes in tune and click-free");
    }
}

void testPerformerStateFixes()
{
    // Releasing or damping an extended low key (< E2) returns string 0 to open E2.
    {
        auto p = makePerformer();
        p->noteOn(0, 21, 77);
        render(*p, 0.1);
        p->noteOff(0, 21);
        render(*p, 0.1);
        check(std::abs(p->engine().fundamentalHz(0) - tunedHz(0)) < 1.0,
              "releasing an extended low key restores open string 0 tuning");

        p->reset();
        p->noteOn(0, 21, 77);
        render(*p, 0.1);
        p->noteOn(0, 34, 100); // Damp key
        render(*p, 0.01);
        check(std::abs(p->engine().fundamentalHz(0) - tunedHz(0)) < 1.0,
              "damping an extended low key restores open string 0 tuning");
    }

    // Legato during the strum grace window cancels pending letGo so the new held note stays alive.
    {
        auto p = makePerformer();
        p->noteOn(0, 40, 77);
        p->noteOn(0, 47, 77);
        p->noteOn(0, 52, 77);
        render(*p, 0.1);
        p->noteOff(0, 40);
        p->noteOff(0, 47);
        p->noteOff(0, 52);
        render(*p, 0.05);
        p->noteOn(0, 26, 100); // Legato
        p->noteOn(0, 54, 77);
        render(*p, 0.2);
        check(p->stringNote(2) == 54, "legato inside a chord grace window cancels pending letGo");
    }

    // Pending leaveString from a prior release must not un-fret a queued chord string.
    {
        auto p = makePerformer();
        auto c = p->controls();
        c.strumSeconds = 0.030;
        p->setControls(c);
        p->noteOn(0, 43, 77); // fret 3 on string 0
        render(*p, 0.1);
        p->noteOff(0, 43);
        render(*p, 0.002);
        p->noteOn(0, 32, 100); // Upstroke: string 0 is struck last (+150 ms)
        for (int n : {43, 47, 52, 56, 59, 64})
            p->noteOn(0, n, 77);
        render(*p, 0.04); // past leaveString (~15 ms), before string 0 strike (150 ms)
        check(p->engine().fundamentalHz(0) > 95.0,
              "a pending leaveString does not un-fret a newly assigned slow-strum string");
    }
}

void testArticulationAndPickBalance()
{
    // 1. Chained and late legato (including half-step fret 12->13->12 on the high E)
    // retains clear fundamental sustain relative to a picked reference note.
    {
        const auto pickEnergy = [](int s, int note) {
            auto p = makePerformer();
            p->noteOn(0, note, 95, s);
            const auto y = render(*p, 0.30);
            return energy(y, 0.02, 0.25);
        };
        struct Case { int s, fromNote, toNote; };
        for (const Case c : {Case{1, 50, 52}, Case{3, 60, 62}, Case{5, 76, 77}})
        {
            const double refE = pickEnergy(c.s, c.toNote);
            auto p = makePerformer();
            p->noteOn(0, c.fromNote, 30, c.s);
            render(*p, 1.50);
            p->noteOn(0, 26, 110); // Legato
            p->noteOn(0, c.toNote, 95, c.s);
            p->noteOff(0, c.fromNote);
            const auto ho = render(*p, 0.30);
            p->noteOn(0, c.fromNote, 95, c.s);
            p->noteOff(0, c.toNote);
            const auto po = render(*p, 0.30);
            const double hoDb = 10.0 * std::log10(energy(ho, 0.02, 0.25) / refE);
            const double poDb = 10.0 * std::log10(energy(po, 0.02, 0.25) / refE);
            std::printf("legato string %d %d->%d: HO %+.1f dB, PO %+.1f dB vs picked\n", c.s,
                        c.fromNote, c.toNote, hoDb, poDb);
            check(hoDb > -11.0 && poDb > -11.0,
                  "late hammer-on and half-step pull-off remain clearly audible vs picked reference");
        }
    }

    // 2. Picked attacks (funk chords, dead scratches, palm-muted chugs) carry a stronger
    // upper-band transient over a quiescent/fingered attack.
    {
        const auto hiEnergy = [](int ks, double wheel, std::initializer_list<int> notes) {
            auto p = makePerformer();
            auto c = p->controls();
            c.circuit.position = basstra::BassCircuit::Position::bridgeMiddle;
            c.pick = 0.65;
            p->setControls(c);
            p->modWheel(wheel);
            p->noteOn(0, ks, 110);
            for (int n : notes)
                p->noteOn(0, n, 96);
            const auto y = render(*p, 0.045);
            double bandSum = 0.0;
            for (int f = 2000; f <= 6000; f += 250)
                bandSum += std::pow(10.0, level(y, 0.0, 0.020, static_cast<double>(f)) / 10.0);
            return 10.0 * std::log10(bandSum);
        };
        const double funkPicked = hiEnergy(24, 0.0, {57, 62, 66, 69});
        const double funkFingers = hiEnergy(35, 0.0, {57, 62, 66, 69});
        const double deadPicked = hiEnergy(25, 0.0, {57, 62, 66, 69});
        const double palmPicked = hiEnergy(24, 0.85, {45, 52});
        const double palmFingers = hiEnergy(35, 0.85, {45, 52});
        std::printf("pick attack 2-6 kHz: funk %+.1f vs fingers %+.1f, dead %.1f, palm %+.1f vs fingers %+.1f\n",
                    funkPicked, funkFingers, deadPicked, palmPicked, palmFingers);
        check(funkPicked > funkFingers + 2.0 && palmPicked > palmFingers + 3.0 && deadPicked > funkPicked - 10.0,
              "picked funk chords, dead scratches and palm mutes carry clear plectrum bite");
    }

    // 3. Natural harmonics and pinch harmonics stay audibly balanced across Neck & Bridge.
    {
        const auto relHarm = [](basstra::BassCircuit::Position pos, int ks, int note, int s) {
            auto make = [pos]() {
                auto p = makePerformer();
                auto c = p->controls();
                c.circuit.position = pos;
                c.pickMetres = 0.085;
                c.pick = 0.70;
                p->setControls(c);
                return p;
            };
            auto pn = make(), ph = make();
            pn->noteOn(0, 24, 110);
            pn->noteOn(0, note, 105, s);
            ph->noteOn(0, ks, 110);
            ph->noteOn(0, note, 105, s);
            const auto yn = render(*pn, 0.60);
            const auto yh = render(*ph, 0.60);
            return 10.0 * std::log10(energy(yh, 0.02, 0.55) / energy(yn, 0.02, 0.55));
        };
        const double h12 = relHarm(basstra::BassCircuit::Position::neck, 28, 76, 5);
        const double h7 = relHarm(basstra::BassCircuit::Position::neck, 28, 59, 0);
        const double pNeckG13 = relHarm(basstra::BassCircuit::Position::neck, 29, 68, 3);
        const double pBrG13 = relHarm(basstra::BassCircuit::Position::bridge, 29, 68, 3);
        const double pBrE13 = relHarm(basstra::BassCircuit::Position::bridge, 29, 77, 5);
        std::printf("harmonic/pinch balance: H12 %+.1f, H7 %+.1f, PinchNeck %+.1f, PinchBrG13 %+.1f, PinchBrF5 %+.1f dB\n",
                    h12, h7, pNeckG13, pBrG13, pBrE13);
        check(h12 > -9.0 && h7 > -10.0 && pNeckG13 > -10.0 && pBrG13 > -10.0 && pBrE13 > -10.0,
              "natural and pinch harmonics stay audibly present across Neck and Bridge");
    }
}

int main()
{
    testFingerWheel();
    testTeleWheel();
    testChordShapes();
    testStrums();
    testPickTiming();
    testStrokeKeys();
    testNewNoteOwnsAQueuedString();
    testFirstUpstrokePickPosition();
    testGestureBoundsAtEveryHostRate();
    testFingerKey();
    testDampAll();
    testReleaseAndPedal();
    testStrumHoldsTheShape();
    testChordChangeShapes();
    testRestingHand();
    testReleaseLift();
    testLegatoAndSlide();
    testBackToBackLegato();
    testSoloStrings();
    testResetForgetsHeldKeys();
    testEveryPianoKey();
    testMasterTune();
    testGestureKeys();
    testHarmonics();
    testPinch();
    testPalm();
    testPalmPickAttack();
    testWheelAndPressure();
    testDeadNotes();
    testArmAndBends();
    testTunedAtTheOrdinaryStroke();
    testTilt();
    testScatter();
    testBlockPartition();
    testLookahead();
    testFrettingHandScatter();
    testReleaseNoise();
    testPlayerNoise();
    testLookaheadAndEventInvariants();
    testRubStopsOnInterrupt();
    testOpenPullOffAndBentLegato();
    testConnectedLookaheadFretNoise();
    testPickEdgeCases();
    testAllControlsAndKeyswitchesHaveSoundImpact();
    testAllTonesTuned();
    testPerformerStateFixes();
    testArticulationAndPickBalance();
    if (failures == 0)
        std::printf("BasstraPerformer: all checks passed\n");
    return failures == 0 ? 0 : 1;
}
