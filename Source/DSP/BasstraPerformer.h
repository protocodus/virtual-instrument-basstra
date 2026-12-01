#pragma once

#include "OutputStage.h"
#include "BasstraEngine.h"

#include <array>
#include <cstdint>
#include <memory>

namespace basstra
{

// The player's settings: the guitar's own switch and knobs, then the hands.
struct BasstraControls
{
    BassCircuit::Controls circuit {};
    double pickMetres = 0.109;    // pick position from the bridge, mean over the strings, 0.025 to 0.250
    double pick = 0.5;            // plectrum, 0 thin to 1 heavy
    double strumSeconds = 0.008;  // pick travel from one string to the next at an ordinary stroke, 0 to 0.040
    double releaseNoise = 0.5;    // finger-lift release noise, 0 silent to 1 full
    double compressor = 0.0;      // clean DI studio compressor after the circuit, 0 off to 1 full
    double outputDecibels = 0.0;  // -24 to +12
    // Play everything lookaheadSeconds late, so the fretting hand can reach
    // each note before it is picked: it lands on the fret, sliding along
    // the string from the last one when it was there (BasstraPerformer).
    bool lookahead = false;
    bool fingerBendWheel = false; // positive wheel pulls the most recently played string
    double playerNoise = 0.0;     // extra pick and fretting-hand movement, 0 to 1

    bool operator==(const BasstraControls& o) const noexcept
    {
        return circuit == o.circuit && pickMetres == o.pickMetres && pick == o.pick
            && strumSeconds == o.strumSeconds && releaseNoise == o.releaseNoise
            && playerNoise == o.playerNoise
            && compressor == o.compressor && outputDecibels == o.outputDecibels
            && fingerBendWheel == o.fingerBendWheel && lookahead == o.lookahead;
    }
};

// MIDI to a guitarist's hands. Notes 40 to 85 sound at concert pitch on the
// six strings and 21 frets. The other keys of a piano, 21 to 23, 39 and 86 to
// 108, are no guitar's: they sound at their own pitch on the outer strings,
// the speaking length scaled to the key, picked afresh and outside the
// hand's shapes. Keyswitches:
//   C1 to F#1 (24 to 30) latch Sustain (ordinary notes), Mute (a dead note),
//     Hammer-on (and pull-off), Slide, Harmonic, Pinch harmonic and Bend
//     (struck a whole tone low and bent up to the note);
//   G1, G#1 and A1 (31 to 33) latch Downstrokes, Upstrokes and Alternate
//     strokes (down from rest, alternating while the hand keeps moving);
//   A#1 (34), held, lays the fretting hand across all six strings: it stops
//     what rings, and strokes under it are muted;
//   B1 (35) latches plucking with the fingers, which pluck a chord from its
//     lowest string up whatever stroke is latched; G1 to A1 take the pick
//     back;
//   C2 to D2 (36 to 38) latch Slide in (slid up into the note from below),
//     Vibrato (a fretted note the hand rocks as channel pressure's median
//     player does) and Half bend (struck a semitone low), articulations like
//     C1 to F#1, which they take over and give back;
//   C0 to F0 (12 to 17) solo the low E to the high E string while held
//     (not latched); F#0 (18), which cleared them while solos latched, is no
//     key since 2.6.1. While any string is
//     soloed, every note goes to a soloed string that can play it, a free
//     one first; only a note none of them can reach, or a chord's notes
//     beyond them, go to the other strings, as they would without the solo.
// reset() starts the sound and the held keys again (Damp and the solos) and
// keeps what the keyswitches latched.
// Channel 1 uses the tremolo arm by default. With fingerBendWheel enabled,
// positive wheel pulls the most recently struck fretted string by up to a tone
// and negative wheel still dips the arm. The Telecaster has no arm: its wheel
// always pulls the string so, and below centre does nothing. Pitch bend on channels 2 to 16
// bends that channel's string at MPE's 48-semitone range. The mod wheel lays
// the picking hand's palm on the strings across all play modes, from off to
// a full palm mute at the top; channel pressure adds fretting-hand vibrato;
// the sustain pedal lets released notes ring. A chord's key let go holds its
// string through to the next strum, for strumGraceSeconds
// (BasstraPerformer.cpp), as a strumming hand keeps the shape between strokes.
//
// Events take effect where they are called: render up to an event's sample,
// then send it; with the lookahead on, latencySamples() later. prepare()
// allocates; nothing after it does.
class BasstraPerformer
{
public:
    static constexpr int lowestNote = 40;
    static constexpr int highestNote = 85;
    static constexpr int frets = 21;
    static constexpr int lowestKey = 21;  // a piano's A0
    static constexpr int highestKey = 108; // and its C8
    static constexpr double lookaheadSeconds = 0.050;
    // The pick's travel from one string to the next on a stroke of this
    // velocity (the stroke's mean), for a Strum setting: BasstraPerformer.cpp.
    static double strumTravelSeconds(double strumSeconds, double velocity) noexcept;

    enum class Articulation : std::uint8_t
    {
        sustain,
        deadNote,
        legato,
        slide,
        harmonic,
        pinch,
        bend,
        slideIn,
        vibrato,
        halfBend
    };
    static constexpr int firstArticulationKey = 24;
    static constexpr int articulationCount = 7;
    // Slide in, Vibrato and Half bend, on the keys above the finger key.
    static constexpr int firstGestureKey = 36;
    static constexpr int gestureCount = 3;

    enum class Stroke : std::uint8_t
    {
        down,
        up,
        alternate
    };
    static constexpr int firstStrokeKey = firstArticulationKey + articulationCount;
    static constexpr int strokeCount = 3;
    static constexpr int dampKey = firstStrokeKey + strokeCount;
    static constexpr int fingerKey = dampKey + 1;
    static constexpr int firstSoloKey = 12;
    static constexpr int soloKeyEnd = firstSoloKey + BasstraEngine::stringCount; // one past the high E's
    static_assert(soloKeyEnd < firstArticulationKey, "the solo keys sit below the articulations");
    static constexpr bool isPlayableKey(int note) noexcept
    {
        return note >= lowestKey && note <= highestKey
            && (note < firstArticulationKey || note >= firstGestureKey + gestureCount);
    }

    BasstraPerformer();
    void prepare(double sampleRate);
    void reset() noexcept;
    void setControls(const BasstraControls& controls) noexcept;
    const BasstraControls& controls() const noexcept { return current; }

    // channel 0 to 15; velocity 1 to 127 (0 is a note-off); stringIndex,
    // 0 the low E to 5, plays the note there if it can, as a tab says.
    void noteOn(int channel, int note, int velocity, int stringIndex = -1) noexcept;
    void noteOff(int channel, int note) noexcept;
    // -1 to +1.
    void pitchBend(int channel, double position) noexcept;
    // 0 to 1.
    void modWheel(double position) noexcept;
    // 0 to 1, any channel.
    void channelPressure(double position) noexcept;
    void sustain(bool down) noexcept;
    // -100 to +100 cents on every string; not played, so never held back by
    // the lookahead.
    void setMasterTune(double cents) noexcept;
    void allNotesOff() noexcept;

    void render(float* out, int samples) noexcept;
    // What the output is delayed by: the lookahead's, when on, and the
    // output limiter's 2 ms.
    int latencySamples() const noexcept { return latency + limiter.DelaySamples(); }
    // The highest sample the output limiter lets through, of the host's
    // full scale: -0.5 dBFS.
    static constexpr double outputCeiling = 0.9440608762859234;

    Articulation articulation() const noexcept { return latched; }
    Stroke stroke() const noexcept { return strokes; }
    bool isDamping() const noexcept { return damping; }
    bool isFingerPlucking() const noexcept { return fingers; }
    // Bit s set: string s (0 the low E) is soloed.
    std::uint8_t soloStrings() const noexcept { return solo; }
    const BasstraEngine& engine() const noexcept { return *guitar; }
    // The note a string is playing, or -1.
    int stringNote(int stringIndex) const noexcept;
    int stringFret(int stringIndex) const noexcept;

private:
    struct StringState
    {
        int note = -1;          // key that owns the string, -1 none
        int channel = 0;
        bool keyDown = false;
        bool sustained = false; // key up while the pedal is down
        bool chord = false;     // struck in a stroke across two strings or more
        bool strumHeld = false; // a chord's key up, held for the next strum
        double fret = 0.0;      // where the fretting hand is
        // Where its fingertip lies behind the fret, a share of the way to
        // the next one toward the nut (BasstraPerformer.cpp, placeShare).
        double place = 1.0 / 3.0;
        bool fretted = false;   // pressed to the fret (not touching)
        bool released = false;  // let go, the finger still on it
        bool handResting = false; // free, under the hand that let a note go
        double bend = 1.0;      // finger bend and vibrato, pitch ratio
        double wheelPull = 0.0, wheelMotion = 0.0; // finger travel in semitones and its smoothed target
        bool slide = false;
        double rubNewtons = 0.0; // the finger's press as it slides or glides
        // Bend: the finger pushes the string up by bendSemitones over
        // bendLength samples from bendStart.
        double bendSemitones = 0.0;
        std::int64_t bendStart = 0, bendLength = 0;
        double slideFrom = 0.0, slideTo = 0.0;
        std::int64_t slideStart = 0, slideLength = 0;
        std::uint64_t order = 0;
        // Where a released note's finger rests on it, and since when.
        double restFret = 0.0;
        double extraPressMetres = 0.0; // extra initial string stretch, relaxed after landing
        // The finger gliding along it to the next fret (lookahead).
        bool shifting = false;
        double shiftFrom = 0.0, shiftTo = 0.0;
        std::int64_t shiftStart = 0, shiftLength = 0;
        // The fingertip brushing off the string as it releases a note.
        bool releasing = false;
        double releaseAt = 0.0;
        std::int64_t releaseStart = 0, releaseLength = 0;
        // The note the fretting hand has gone ahead to, -1 none.
        int prepared = -1;
        std::int64_t preparedDue = 0;
        std::int64_t struckAt = -1;
        double vibratoFrom = 0.0;
        std::int64_t vibratoSettleStart = 0;
    };

    enum class EventKind : std::uint8_t
    {
        strike,
        liftTouch,
        leaveString,
        prepare,   // the fretting hand reads the notes due at `due`
        shift,     // a finger glides along the string to the next fret
        press,     // and presses the string down onto it
        letGo      // a chord's finger lets go when no strum came for it
    };
    struct Event
    {
        std::int64_t time = 0;
        EventKind kind = EventKind::strike;
        int string = 0;
        double fret = 0.0;
        double force = 0.0;
        double touchMetres = 0.0;
        double touchResistance = 0.0;
        double touchWidth = 0.0;
        bool pinch = false;
        int harmonicPartial = 0; // natural harmonic partial (2..6), 0 otherwise
        double pickOffset = 0.0; // the hand's wander this stroke
        std::int64_t due = 0;    // prepare: when the notes are picked
        double from = 0.0, to = 0.0; // shift: fingertip metres from the bridge
        std::int64_t length = 0;     // shift or press: samples
        double place = 1.0 / 3.0;    // press: where the fingertip lands
        double slideFrets = 0.0;     // strike: frets it slides up after the pick
        double bendSemitones = 0.0;  // strike: how far the finger bends it up
    };

    // MIDI held back by the lookahead, in arrival order.
    enum class MidiKind : std::uint8_t
    {
        noteOn,
        noteOff,
        bend,
        wheel,
        pressure,
        pedal
    };
    struct Midi
    {
        std::int64_t time = 0;
        MidiKind kind = MidiKind::noteOn;
        int channel = 0;
        int note = 0;
        int velocity = 0;
        double value = 0.0;
        int string = -1;
        bool prepared = false;
    };

    struct Pending
    {
        int note = 0;
        int channel = 0;
        int velocity = 0;
        int string = -1;
    };

    double velocityForce(int velocity) const noexcept;
    double releaseSeconds(int stringIndex, double force) const noexcept;
    void startStroke() noexcept;
    bool playOnSoundingString(const Pending& p) noexcept;
    bool playHarmonic(const Pending& p, double force) noexcept;
    // held: the strings a key holds through the stroke.
    // soloMask: the strings soloed when the notes are picked.
    void assign(const Pending* notes, int count, const std::array<bool, 6>& held,
                std::uint8_t soloMask, std::array<int, 6>& stringFor) const noexcept;
    void schedule(const Event& e) noexcept;
    void cancelEvents(int stringIndex, EventKind kind) noexcept;
    bool strikeQueued(int stringIndex) const noexcept;
    bool queue(const Midi& m) noexcept;
    void dispatch(const Midi& m) noexcept;
    void playNoteOn(int channel, int note, int velocity, int stringIndex) noexcept;
    void playNoteOff(int channel, int note) noexcept;
    void playPitchBend(int channel, double position) noexcept;
    void playSustain(bool down) noexcept;
    void prepareNotes(std::int64_t due) noexcept;
    void unprepare() noexcept;
    void runEvent(const Event& e) noexcept;
    void stopRub(int stringIndex) noexcept;
    void release(int stringIndex) noexcept;
    void liftRestingHand() noexcept;
    void dampStrings(bool down) noexcept;
    bool nextTiltOpposed() noexcept;
    static constexpr std::uint32_t tiltSeed = 0x9E3779B9u;
    double nextScatter() noexcept;
    double strokeForce(int velocity) noexcept;
    static constexpr std::uint32_t scatterSeed = 0x85EBCA6Bu;
    static constexpr std::uint32_t wobbleSeed = 0xC2B2AE35u;
    static constexpr std::uint32_t pressSeed = 0x165667B1u;
    static constexpr std::uint32_t fretHandSeed = 0xD3A2646Cu;
    // The fretting hand's scatter (BasstraPerformer.cpp): where a finger lands
    // behind its fret, how fast it lands and how hard it rubs, and how it
    // lifts; as the controls put them on the first stroke after a reset.
    double nextPlace() noexcept;
    double handScale(double logSpread) noexcept;
    double rubForce(int stringIndex, double newtons) noexcept;
    void pressForAttack(int stringIndex, double force) noexcept;
    std::uint32_t playerHand = 0xA511E9B3u;
    // The palm as the Palm mute key, the mod wheel and this stroke's
    // pressure off the Palm control (palmOffset) put it.
    void applyPalm() noexcept;
    void controlUpdate() noexcept;

    std::unique_ptr<BasstraEngine> guitar;
    BasstraControls current;
    // The main wheel bends the last struck string rather than moving an arm.
    bool fingerWheel() const noexcept
    {
        return current.fingerBendWheel || current.circuit.guitar == BassCircuit::Guitar::tele;
    }
    double sampleRate = 48000.0;
    double outputGain = 1.0;
    protocodus::OutputStage<1> limiter;
    double compressorTarget = 0.0;
    double compressorMix = 0.0;
    double compressorSmooth = 0.0;
    double compressorAttack = 0.0;
    double compressorRelease = 0.0;
    double compressorEnvelope = 0.0;
    Articulation latched = Articulation::sustain;
    Stroke strokes = Stroke::alternate;
    bool damping = false;
    bool fingers = false; // plucking with the fingers, not the pick
    std::uint8_t solo = 0;

    std::array<StringState, BasstraEngine::stringCount> strings {};
    std::array<double, 16> channelBend {};
    // The arm, followed between channel 1's bend messages (playPitchBend).
    int lastPickedString = -1;
    double mainWheelPosition = 0.0;
    double pullRise = 1.0, pullRelease = 1.0;
    double armFrom = 0.0, armTo = 0.0, armNow = 0.0;
    std::int64_t armStart = 0, armLength = 0;
    std::int64_t lastArmMessage = -1;
    double wheel = 0.0;        // the mod wheel, 0 to 1
    double wheelTarget = 0.0;
    double palmOffset = 0.0;   // this stroke's palm pressure off the Palm control
    double vibratoDepth = 0.0;
    double vibratoTarget = 0.0;
    double vibratoPhase = 0.0;
    double vibratoCycleHz = 0.0;   // this cycle's rate and depth
    double vibratoCycleDepth = 1.0;
    std::int64_t vibratoHold = 0;  // samples before the hand starts to rock
    std::uint32_t wobble = wobbleSeed; // the rocking hand's scatter
    void startVibrato() noexcept;
    bool pedal = false;
    double hand = 2.0;
    bool nextStrokeUp = false;
    std::uint32_t tilt = tiltSeed; // the picking hand's tilt from stroke to stroke
    std::uint32_t scatter = scatterSeed; // and its place and push
    std::uint32_t press = pressSeed;     // and the palm's from stroke to stroke
    std::uint32_t fretHand = fretHandSeed; // and the fretting hand's
    double strokePick = 0.0;    // this stroke's pick offset from the control
    bool steadyStroke = true;   // the first stroke after a reset
    std::int64_t lastStroke = -1000000;
    // The strokes of one chord, played by hand or humanised a little apart
    // (chordWithinSeconds): when it began and the strings they struck.
    std::int64_t chordStart = -1000000;
    std::uint8_t chordStrings = 0;
    std::uint64_t orderCounter = 0;

    static constexpr int maxPending = 16;
    std::array<Pending, maxPending> pending {};
    int pendingCount = 0;

    static constexpr int maxEvents = 64;
    std::array<Event, maxEvents> events {};
    int eventCount = 0;

    static constexpr int maxMidi = 512;
    std::array<Midi, maxMidi> delayed {};
    int delayedHead = 0, delayedCount = 0;
    int latency = 0;

    std::int64_t now = 0;
};

} // namespace basstra
