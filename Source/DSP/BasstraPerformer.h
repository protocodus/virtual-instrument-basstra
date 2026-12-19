#pragma once

#include "BassAmp.h"
#include "BasstraEngine.h"
#include "OutputStage.h"

#include "ProtocodusDSP/Control/Smoother.h"
#include "ProtocodusDSP/Math/RandomBits.h"

#include <array>
#include <cstdint>
#include <memory>

namespace basstra
{

// The player's settings: the bass's own knobs, then the hands and amp.
struct BasstraControls
{
    BassCircuit::Controls circuit {};
    // Where the plucking fingers meet the string, metres from the bridge,
    // from 0.025 to over the end of the neck; a pick meets it 20 mm nearer
    // the bridge (fingerOffsetMetres, BasstraPerformer.cpp).
    double pickMetres = 0.170;
    double pick = 0.5;            // plectrum, 0 thin to 1 heavy
    double strumSeconds = 0.008;  // pick travel from one string to the next at an ordinary stroke, 0 to 0.040
    double releaseNoise = 0.5;    // lift and incidental shift noise, 0 silent to 1 full
    double outputDecibels = 0.0;  // -24 to +12
    // Play everything lookaheadSeconds late, so the fretting hand can reach
    // each note before it is plucked: it lands on the fret, sometimes grazing the
    // string as it moves from the previous fret (BasstraPerformer).
    bool lookahead = false;
    // Life, 0 to 1: how much the hands and the strings move that no note
    // asks for. 0 is a machine's perfection, every stroke alike and nothing
    // sounding but the strings' own swing. lifeDefault is a professional's
    // hands on a well-kept bass: each stroke's scatter from the last (its
    // force, place, release, grip, grain and tilt, the fretting hand's
    // landing, rub, press and lift) as voiced since 0.8.0, and the
    // fingertip's skin dragging on the string as it plucks, fitted to the
    // owner's training set (BasstraPerformer.cpp, skinDragShare). Between 0
    // and the default all of it grows from none; above it the scatter widens
    // as the Feel control (player noise, 0.3.0 to 3.3.0) widened it from 0
    // to 1, and the drag grows to twice its default.
    static constexpr double lifeDefault = 0.5;
    double life = lifeDefault;
    // How worn the strings are, 0 a fresh set (the default, Sound On Sound's
    // clean Precision DI) to 1 a worn one whose wound strings' top dies
    // within 150 ms (BassString::setStringAge).
    double stringAge = 0.0;
    bool timingSync = false;      // false: Free (0.5x..2.0x), true: Tempo Sync (1/32..1/4)
    double articulationTiming = 0.5; // normalized 0..1 (0.5 = 1.0x Free / 1/8 Sync)
    int oversampling = 1;         // 1 = 1x (default), 2 = 2x, 4 = 4x (syncs engine & amp stage)
    BassAmpSettings amp {};
    BassString::StringType stringType = BassString::StringType::roundwound;

    bool operator==(const BasstraControls& o) const noexcept
    {
        return circuit == o.circuit && pickMetres == o.pickMetres && pick == o.pick
            && strumSeconds == o.strumSeconds && releaseNoise == o.releaseNoise
            && life == o.life && outputDecibels == o.outputDecibels
            && lookahead == o.lookahead && stringAge == o.stringAge
            && timingSync == o.timingSync && articulationTiming == o.articulationTiming
            && oversampling == o.oversampling && amp == o.amp && stringType == o.stringType;
    }
};

// MIDI to a bassist's hands. Only the keys a bass can play sound (owner,
// 2026-12-01, against the portfolio's every-piano-key rule): notes 28 to 63
// at concert pitch on the four strings and 20 frets, and 23 to 27, under the
// open E, on the E slackened to the key, as a detuned string does, the
// five-string's low B to come. Keyswitches sit below the notes, on 0 to 22
// (C-2 to A#-1 in Reason's names):
//   0 to 8 latch Normal, Ghost (a dead note), Legato (hammer-on and
//     pull-off), Slide, Harmonic, Bend (struck a whole tone low and bent up
//     to the note), Slide in (slid up into the note from below), Vibrato (a
//     fretted note the hand rocks as channel pressure's median player does)
//     and Half bend (struck a semitone low);
//   9 latches Staccato (shorter plucked decay, freed when switching style);
//   10 latches Finger (the default); 11 latches Thumb; 12 and 13 latch the
//     pick, Downstrokes and Alternate strokes (down from rest, alternating
//     while the hand keeps moving); 14 latches Slap; 15 held switches to Pop;
//   16, held, lays both hands across the strings: it stops what rings, and
//     strokes under it are muted;
//   18 to 21 solo the E to the G string while held. While any string is
//     soloed, every note goes to a soloed string that can play it, a free
//     one first; only a note none of them can reach, or a chord's notes
//     beyond them, go to the other strings, as they would without the solo.
//   17 and 22 are reserved unused slots at the ends of the keyswitch map.
// reset() restarts the sound. Both reset() and allNotesOff() release
// Pop, Damp and solos and keep what the keyswitches latched.
// On channel 1 the pitch wheel pulls the most recently plucked fretted
// string by up to a tone; below centre it does nothing, as no finger pushes
// a string flat. Pitch bend on channels 2 to 16 bends that channel's string
// at MPE's 48-semitone range. The mod wheel lays the plucking hand's palm on
// the strings, from off to a full palm mute at the top; channel pressure
// adds fretting-hand vibrato; the sustain pedal lets released notes ring. A held
// chord's key-up carries its string through to the next strum, for up to
// strumGraceSeconds (BasstraPerformer.cpp), as a strumming hand keeps the
// shape between strokes.
//
// Events take effect where they are called: render up to an event's sample,
// then send it; with the lookahead on, latencySamples() later. prepare()
// allocates; nothing after it does.
class BasstraPerformer
{
public:
    static constexpr int lowestNote = 28;
    static constexpr int highestNote = 63;
    static constexpr int frets = 20;
    static constexpr int lowestKey = 23;
    static constexpr int highestKey = highestNote;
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
        bend,
        slideIn,
        vibrato,
        halfBend,
        staccato
    };
    static constexpr int firstArticulationKey = 0;
    static constexpr int articulationCount = 10;

    enum class Stroke : std::uint8_t
    {
        down,
        alternate
    };
    enum class PluckingStyle : std::uint8_t
    {
        fingers = 0,
        thumb = 1,
        pickDown = 2,
        pickAlternate = 3,
        slap = 4
    };
    static constexpr int staccatoKey = 9;
    static constexpr int fingerKey = 10;
    static constexpr int thumbKey = 11;
    static constexpr int pickDownKey = 12;
    static constexpr int pickAlternateKey = 13;
    static constexpr int slapKey = 14;
    static constexpr int popKey = 15;
    static constexpr int dampKey = 16;
    static constexpr int firstSoloKey = 18;
    static constexpr int soloKeyEnd = firstSoloKey + BasstraEngine::stringCount; // one past the G's
    static_assert(soloKeyEnd <= lowestKey, "the keyswitches sit below the notes");
    static constexpr bool isPlayableKey(int note) noexcept
    {
        return note >= lowestKey && note <= highestKey;
    }

    BasstraPerformer();
    void prepare(double sampleRate);
    void reset() noexcept;
    void setControls(const BasstraControls& controls) noexcept;
    const BasstraControls& controls() const noexcept { return current; }

    // channel 0 to 15; velocity 1 to 127 (0 is a note-off); stringIndex,
    // 0 the E to 3 the G, plays the note there if it can, as a tab says.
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
    void setTempoBpm(double bpm) noexcept;
    void allNotesOff() noexcept;

    using Taps = protocodus::dsp::rigs::InstrumentTaps;
    // Recording feeds are pre-fader volts. The host can compensate the
    // stages after the tap without changing the main limiter or its gain.
    void render(float* left, float* right, int samples, Taps taps = {}) noexcept;
    int limiterDelay() const noexcept { return limiter.DelaySamples(); }
    int ampDelay() const noexcept { return amp->delaySamples(); }
    void render(float* out, int samples) noexcept;
    // A gliding finger is grazing the string (for tests). A silent
    // reach still lands on the scheduled fret.
    bool isShifting(int stringIndex) const noexcept
    {
        return stringIndex >= 0 && stringIndex < static_cast<int>(strings.size())
            && strings[static_cast<size_t>(stringIndex)].shifting;
    }
    // What the output is delayed by: the lookahead's, when on, the output
    // limiter's 2 ms, the string engine's oversampling halfband filter when
    // engaged, and the amp's oversampling halfband filter when engaged.
    int latencySamples() const noexcept
    {
        return latency + limiter.DelaySamples() + guitar->delaySamples() + amp->delaySamples();
    }
    // render() gives the jack's volts; the host reads this many as full
    // scale. Electry's guitar takes 10 V, where its ordinary playing reads
    // -11 VU on Reason's meter, as its owner asked (2026-11-25). The bass's
    // reads -17.4 VU there, so its sibling takes it 6.42 dB hotter, at
    // 4.78 V, and reads -11 VU too (Tools/BasstraLevels.cpp --typical -11).
    // Front ends divide render()'s output by it. Re-read at each change of the
    // engine's level: 0.8.0's finger and stiffer neck left the jack 2.2 dB
    // quieter, -13.2 VU at 0.7.0's 4.10 V, so it takes 3.17 V, where typical
    // playing reads -11.0 VU and the loudest -2.3 VU, out of the red, its
    // attacks peaking at -3.1 dBFS, 2.6 dB under the limiter. Then the finger
    // began to pluck at its whole force rather than strike (BasstraPerformer.cpp,
    // fingerHeldShare) and the jack ran 2.9 dB hotter, -8.11 VU at 3.17 V, so
    // it takes 4.42 V, where typical playing reads -11.0 VU, peaking at
    // -3.2 dBFS, and the loudest -2.0 VU, peaking at -1.4 dBFS, 0.9 dB under
    // the limiter. 0.9.0's low E decaying sooner and the fingers reaching
    // toward the neck at soft and ordinary strokes left typical playing
    // -11.44 VU at 4.42 V, so it takes 4.19 V, where typical playing reads
    // -11.00 VU, peaking at -2.81 dBFS, and the loudest -1.77 VU, peaking at
    // -0.85 dBFS, 0.35 dB under the limiter (a hard stroke now plucks nearer
    // the bridge). On 3.5.0's measured neck (BassString.cpp, BassNeck) the
    // notes ring longer and typical playing read -10.73 VU at 4.19 V (-10.94
    // before it), so it takes 4.32 V, where typical playing reads -11.00 VU
    // and the loudest -1.57 (Tools/BasstraLevels.cpp). 3.6.0's low E ringing
    // its own 52 s again (BassString.cpp) left typical playing -10.51 VU at
    // 4.32 V, so it takes 4.57 V.
    static constexpr double voltsAtFullScale = 4.57;
    // The highest sample the output limiter lets through, of the host's
    // full scale: -0.5 dBFS.
    static constexpr double outputCeiling = 0.9440608762859234;

    Articulation articulation() const noexcept { return latched; }
    Stroke stroke() const noexcept { return strokes; }
    PluckingStyle pluckingStyle() const noexcept { return pluckStyle; }
    bool isDamping() const noexcept { return damping; }
    bool isPopping() const noexcept { return popping; }
    bool isFingerPlucking() const noexcept { return fingers; }
    bool lastStrokeWasRake() const noexcept { return lastStrokeRaked; }
    int lastPluckFingerUsed() const noexcept { return lastPluckFinger; }
    // Bit s set: string s (0 the E) is soloed.
    std::uint8_t soloStrings() const noexcept { return solo; }
    const BasstraEngine& engine() const noexcept { return *guitar; }
    // The note a string is playing, or -1.
    int stringNote(int stringIndex) const noexcept;
    int stringFret(int stringIndex) const noexcept;
    // A string clock change must wait for queued notes, held strings
    // and the last ringing strings after release.
    bool hasActiveNotes() const noexcept;

private:
    struct StringState
    {
        int note = -1;          // key that owns the string, -1 none
        int channel = 0;
        bool keyDown = false;
        bool sustained = false; // key up while the pedal is down
        bool chord = false;     // struck in a stroke across two strings or more
        std::int64_t keyDownAt = 0; // before the pick travels across the chord
        bool strumHeld = false; // a chord's key up, held for the next strum
        double fret = 0.0;      // where the fretting hand is
        // Where its fingertip lies behind the fret, a share of the way to
        // the next one toward the nut (BasstraPerformer.cpp, placeShare).
        double place = 1.0 / 3.0;
        bool fretted = false;   // pressed to the fret (not touching)
        bool released = false;  // let go, the finger still on it
        bool handResting = false; // free, under a resting hand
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
        double releaseAt = 0.0, brushTravel = 0.0;
        // The played stroke's strength. A queued or cancelled press
        // has none. Strike (including harmonics) or legato sets it.
        // Release, damping and reset clear the whole StringState.
        double strokeShare = 0.0;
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
        slapBounce,
        liftTouch,
        leaveString,
        prepare,   // the fretting hand reads the notes due at `due`
        shift,     // a finger glides along the string to the next fret
        press,     // and presses the string down onto it
        letGo,     // a chord's finger lets go when no strum came for it
        staccatoRelease // an early staccato release while the key is held
    };
    struct Event
    {
        std::int64_t time = 0;
        EventKind kind = EventKind::strike;
        int string = 0;
        double fret = 0.0;
        double force = 0.0;
        // strike: the force the key's velocity asks for (velocityForce),
        // before the hand's scatter and the fingers' split; where the
        // plucking hand reaches follows it (BasstraPerformer::strike).
        double nominalForce = 0.0;
        double touchMetres = 0.0;
        double touchResistance = 0.0;
        double touchWidth = 0.0;
        int harmonicPartial = 0; // natural harmonic partial (2..6), 0 otherwise
        double pickOffset = 0.0; // the hand's wander this stroke
        std::int64_t due = 0;    // prepare: when the notes are picked
        double from = 0.0, to = 0.0; // shift: fingertip metres from the bridge
        std::int64_t length = 0;     // shift or press: samples
        double place = 1.0 / 3.0;    // press: where the fingertip lands
        double slideFrets = 0.0;     // strike: signed fret travel after the pick
        double bendSemitones = 0.0;  // strike: how far the finger bends it up
        PluckingStyle style = PluckingStyle::fingers;
        std::uint8_t finger = 0;
        bool raked = false;
        bool steady = true;
        bool pop = false;
        bool staccato = false;
        bool landing = false;  // strike: the fretting finger lands with the pick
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
    // How far past the ordinary stroke a force digs in: 0 at the ordinary
    // stroke and under it, 1 at velocity 127's force and over it.
    double digIn(double force) const noexcept;
    // muted: a dead or damped stroke's pad, at the time its thump was
    // calibrated with (BasstraPerformer.cpp, mutedTipSeconds).
    // dig: digIn of the stroke's force, 0 where the stroke does not dig in.
    double releaseSeconds(int stringIndex, double force, bool muted,
                          PluckingStyle style, bool isPop, double dig) const noexcept;
    void startStroke() noexcept;
    // A slide after a lift asks startStroke to pluck its string again.
    bool playOnSoundingString(const Pending& p, int& pluckedSlideString) noexcept;
    void setPluckingHand(Event& e, bool allowRake) noexcept;
    bool prepareHarmonic(const Pending& p, double force, Event& e) noexcept;
    // The held strings a key holds through the stroke.
    // soloMask: the strings soloed when the notes are picked.
    // forbiddenMask: strings already claimed by another sub-group (e.g. harmonics) in the stroke.
    bool descendingOrnament(const Pending& lead, Articulation initial, int start) const noexcept;
    void assign(const Pending* notes, int count,
                const std::array<bool, BasstraEngine::stringCount>& held, std::uint8_t soloMask,
                std::uint8_t forbiddenMask, Articulation style,
                std::array<int, BasstraEngine::stringCount>& stringFor, int afterLead = 0) const noexcept;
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
    // handMoves: the hand may glide on as it lets go (glideShare); not on
    // all notes off, where nothing moves it.
    void release(int stringIndex, bool handMoves = true) noexcept;
    // The playing hands lie across every string but `struck` that holds no
    // note (BasstraPerformer.cpp).
    void restOnIdleStrings(int struck) noexcept;
    void dampStrings(bool down) noexcept;
    bool nextTiltOpposed() noexcept;
    static constexpr std::uint32_t tiltSeed = 0x9E3779B9u;
    double nextScatter() noexcept;
    // The voiced scatter's share: 0 at Life 0 to 1 at its default and above.
    double lifeShare() const noexcept
    {
        return current.life < BasstraControls::lifeDefault ? current.life / BasstraControls::lifeDefault : 1.0;
    }
    // What the Feel control stood at for the same scatter: 0 up to Life's
    // default, then to 1 at Life 1.
    double feel() const noexcept
    {
        return current.life > BasstraControls::lifeDefault
            ? (current.life - BasstraControls::lifeDefault) / (1.0 - BasstraControls::lifeDefault) : 0.0;
    }
    // A drawn value from `steady` toward `drawn` as far as Life allows.
    double lifeDraw(double steady, double drawn) const noexcept;
    // The plucking fingertip's skin on the string (BasstraPerformer.cpp,
    // skinDragShare): each stroke's own noise.
    static constexpr std::uint32_t skinSeed = 0x6C8E9CF5u;
    protocodus::dsp::math::XorShift32Noise skin {skinSeed};
    // Incidental brush and shift gestures have a separate stream so that
    // no other stroke or hand scatter changes when friction is disabled.
    static constexpr std::uint32_t glideSeed = 0x9E3779B1u;
    protocodus::dsp::math::XorShift32Noise glideHand {glideSeed};
    static constexpr std::uint32_t muteSeed = 0xA5C3F127u;
    protocodus::dsp::math::XorShift32Noise muteHand {muteSeed};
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
    double lightTouch(double strokeShare) noexcept;
    void pressForAttack(int stringIndex, double force) noexcept;
    static constexpr std::uint32_t playerHandSeed = 0xA511E9B3u;
    protocodus::dsp::math::XorShift32Noise playerHand {playerHandSeed};
    // Each stroke's own touch after the first (BasstraPerformer.cpp,
    // strokeGrain): its release, grip, push and fingertip grain.
    static constexpr std::uint32_t grainSeed = 0x27D4EB2Fu;
    protocodus::dsp::math::XorShift32Noise grain {grainSeed};
    // The palm as the Palm mute key, the mod wheel and this stroke's
    // pressure off the Palm control (palmOffset) put it.
    void applyPalm() noexcept;
    // The plucking hand on one string: the palm while the wheel holds it
    // down, else a fingertip resting where it plucks on an open string it
    // stopped (release), else off it.
    void placePluckingHand(int stringIndex) noexcept;
    void liftPluckingHand(int stringIndex) noexcept;
    bool controlUpdateIdle() const noexcept;
    void controlUpdate() noexcept;
    void updateTimingScale() noexcept;
    double timingDurationScale() const noexcept { return cachedTimingScale; }
    double slideTimingScale() const noexcept;
    double bendTimingScale() const noexcept;
    double vibratoRateHz() const noexcept;
    double vibratoDelayScaledSeconds() const noexcept;
    double effectiveStrumSeconds(double baseSeconds, double velocity) const noexcept;

    std::unique_ptr<BasstraEngine> guitar;
    std::unique_ptr<BassAmp> amp;
    BasstraControls current;
    double sampleRate = 48000.0;
    double wheelAlpha = 0.35;
    double tempoBpm = 120.0;
    double cachedOutputDecibels = 0.0;
    double cachedTimingScale = 1.0;
    std::array<double, BasstraEngine::stringCount> palmRest {};
    std::array<double, BasstraEngine::stringCount> palmLog2Ratio {};
    struct AppliedDamper
    {
        double metres = -1.0;
        double resistance = -1.0;
        double width = -1.0;
        bool operator==(const AppliedDamper& o) const noexcept
        {
            return metres == o.metres && resistance == o.resistance && width == o.width;
        }
    };
    std::array<AppliedDamper, BasstraEngine::stringCount> lastPalm {};
    protocodus::dsp::control::OnePoleSmoother outputGain {1.0, 1.0, 0.0};
    protocodus::OutputStage<2> limiter;
    Articulation latched = Articulation::sustain;
    Stroke strokes = Stroke::alternate;
    PluckingStyle pluckStyle = PluckingStyle::fingers;
    bool damping = false;
    bool popping = false;
    bool fingers = true; // plucking with the fingers, not the pick
    std::uint8_t nextPluckFinger = 0; // 0 = index (i), 1 = middle (m)
    std::uint8_t lastPluckFinger = 0;
    int lastPluckString = -1;
    bool lastStrokeRaked = false;
    std::uint8_t solo = 0;

    std::array<StringState, BasstraEngine::stringCount> strings {};
    // Open strings the plucking hand stopped and rests on (release). Kept
    // apart from StringState, which every new note clears, because the
    // fingertip stays until that string is played again.
    std::array<bool, BasstraEngine::stringCount> pluckHandResting {};
    std::array<double, 16> channelBend {};
    // Channel 1's wheel pulls the last plucked string (controlUpdate).
    int lastPickedString = -1;
    double mainWheelPosition = 0.0;
    double pullRise = 1.0, pullRelease = 1.0;
    double wheel = 0.0;        // the mod wheel, 0 to 1
    double wheelTarget = 0.0;
    double palmOffset = 0.0;   // this stroke's palm pressure off the Palm control
    double vibratoDepth = 0.0;
    double vibratoTarget = 0.0;
    double vibratoPhase = 0.0;
    double vibratoCycleHz = 0.0;   // this cycle's rate and depth
    double vibratoCycleDepth = 1.0;
    std::int64_t vibratoHold = 0;  // samples before the hand starts to rock
    protocodus::dsp::math::XorShift32Noise wobble {wobbleSeed}; // the rocking hand's scatter
    void startVibrato() noexcept;
    bool pedal = false;
    double hand = 2.0;
    bool nextStrokeUp = false;
    protocodus::dsp::math::XorShift32Noise tilt {tiltSeed}; // the picking hand's tilt from stroke to stroke
    protocodus::dsp::math::XorShift32Noise scatter {scatterSeed}; // and its place and push
    protocodus::dsp::math::XorShift32Noise press {pressSeed};     // and the palm's from stroke to stroke
    protocodus::dsp::math::XorShift32Noise fretHand {fretHandSeed}; // and the fretting hand's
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

    static constexpr int maxEvents = 128;
    std::array<Event, maxEvents> events {};
    int eventCount = 0;

    static constexpr int maxMidi = 512;
    std::array<Midi, maxMidi> delayed {};
    int delayedHead = 0, delayedCount = 0;
    int latency = 0;
    bool isPrepared = false;

    std::int64_t now = 0;
};

} // namespace basstra
