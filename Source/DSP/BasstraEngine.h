#pragma once

#include "BassBridge.h"
#include "BassCircuit.h"
#include "BassString.h"
#include "ProtocodusDSP/Control/Smoother.h"
#include "ProtocodusDSP/Oversampling/LinearPhaseHalfband.h"
#include "ProtocodusDSP/Pickups/MagneticPickup.h"
#include "ProtocodusDSP/Rigs/InstrumentTaps.h"

#include <array>
#include <utility>

namespace basstra
{

// The bass from the strings to the jack: four strings on the fixed bridge,
// the neck under them, the split coil reading them, and the passive circuit.
// It plays what it is told, string by string; MIDI, fingering and
// articulations belong to the performer. Large (the string rails): construct
// it on the heap.
class BasstraEngine
{
public:
    static constexpr int stringCount = BassString::stringCount;
    // The P's split coil, or the J's neck and bridge coils.
    static constexpr int coilCount = BassString::tapCount;
    static constexpr int controlPeriod = BassString::controlPeriod;

    // The P's coil's centre under a string, metres from that string's saddle.
    static double coilMetres(int stringIndex) noexcept;
    // The centre of a bass's coil (0 the P's split coil or the J's neck coil,
    // 1 the J's bridge coil) under a string, metres from its saddle.
    static double coilMetres(int stringIndex, int coil, BassCircuit::Bass bass) noexcept;
    // How many coils a bass reads.
    static int coilsOf(BassCircuit::Bass bass) noexcept { return bass == BassCircuit::Bass::j ? 2 : 1; }

    void prepare(double sampleRate) noexcept;
    void setOversampling(int factor) noexcept;
    int oversamplingFactor() const noexcept { return oversampling; }
    int delaySamples() const noexcept
    {
        if (oversampling <= 1)
            return 0;
        // The string runs at the high rate, so no upsampler sets the phase of
        // a base sample: the decimator's delay is its group delay, K - 0.5
        // base samples (15.5 for K = 16), rounded up to 16 as Basstra has
        // always reported. (ProtocodusDSP 0.27.1, 69d33ce, changed LatencySamples() to
        // K - 1 for an upsampler round trip, which does not describe this.)
        if (oversampling == 2)
            return static_cast<int>(decimator.BaseRateDelaySamples() + 0.5);
        return static_cast<int>(decimator.BaseRateDelaySamples() + 0.5 * decimator2.BaseRateDelaySamples() + 0.5);
    }
    void reset() noexcept;
    void setControls(const BassCircuit::Controls& controls) noexcept;
    const BassCircuit::Controls& controls() const noexcept { return live().circuit.controls(); }

    // A fret change without glide stops the string there at once, so a pluck
    // in the same sample sounds the new note. A glide, the arm and finger
    // bends follow at the next control period; restate them at least that
    // often for a smooth gesture. Any fret above 0 is pressed, which
    // stretches the string by fretPressMetres (BassBridge::setPress).
    void setFret(int stringIndex, double fret, bool glide = false) noexcept;
    // Excess axial length held by the fretting finger beyond the calibrated press.
    void setExtraFretPress(int stringIndex, double metres) noexcept;
    // The fretting finger lets the string up off its fret: until the next
    // setFret the flesh, of this resistance in kg/s, ends the string there.
    void liftFromFret(int stringIndex, double kilogramsPerSecond, double chatterMetres = 0.0,
                      double chatterSeconds = 0.0) noexcept;
    void muteTouch(int stringIndex, double touchNewtons, double decaySeconds, std::uint32_t seed = 1u) noexcept;
    // How far a fretting finger stretches a string (BasstraEngine.cpp has the
    // measurement).
    static const double fretPressMetres;
    // The string's height over a fret's crown, the action, at fret 1 to 20.
    static double actionMetres(double fret) noexcept;
    // How much longer the string is taken down onto that fret's crown than
    // on its straight line from nut to saddle.
    static double actionStretchMetres(double fret) noexcept;
    // The open string's speaking length and the saddle's setback, metres,
    // that play this string's fretted notes in tune (BasstraEngine.cpp).
    static std::pair<double, double> intonation(int stringIndex) noexcept;
    // The open string's pitch at rest over standard pitch, where the player
    // tuned it (BasstraEngine.cpp).
    static double restPitch(int stringIndex) noexcept;
    // The host's master tune, as a pitch ratio over standard: every string
    // retuned at the tuner. A ringing string follows within a control period.
    void setMasterTune(double pitchRatio) noexcept;
    // How worn the strings are, 0 fresh to 1 worn (BassString::setStringAge):
    // every string, a ringing one within a control period, in tune.
    void setStringAge(double age) noexcept;
    double stringAge() const noexcept { return strings[0].stringAge(); }
    // Roundwound vs flatwound string voicing (BassString::setStringType):
    // every string, a ringing one within a control period, in tune.
    void setStringType(BassString::StringType type) noexcept;
    BassString::StringType stringType() const noexcept { return strings[0].stringType(); }
    // BassString::fretMetres: from the string's saddle to where `fret`
    // stops it, the nut at fret 0, metres.
    double fretMetres(int stringIndex, double fret) const noexcept;
    // A finger bend to `pitchRatio` over the string's unbent pitch.
    void setBend(int stringIndex, double pitchRatio) noexcept;
    const BassBridge& bridge() const noexcept { return fixedBridge; }
    void setDamper(int stringIndex, int damper, double metresFromBridge,
                   double kilogramsPerSecond, double widthMetres = 0.0) noexcept;
    // BassString::rub: the fretting finger's own force.
    void rub(int stringIndex, double metresFromBridge, double speed, double newtons) noexcept;
    // A finger taking the string down to `fret` (setFret, then
    // BassString::press).
    void press(int stringIndex, double fret, double depthMetres, double seconds,
               double landingScale = 1.0) noexcept;
    // BassString::pluck.
    void pluck(int stringIndex, double forceNewtons, double metresFromBridge,
               double releaseSeconds, double strokeMetresPerSecond = 0.0,
               bool opposedPlanes = false, double heldShare = 0.0,
               double contactStiffnessNewtonsPerMetre = BassString::contactStiffness,
               double wrapScrapeScale = 1.0,
               double contactWidthMetres = 0.0,
               double fleshShape = 0.0,
               double fleshGrainScale = 0.0,
               const BassString::SlapPopParams& slapPop = {},
               double skinNewtons = 0.0,
               double skinFollowSeconds = 0.0,
               std::uint32_t skinSeed = 1u,
               StrokeTuning tuning = {}) noexcept;

    double fundamentalHz(int stringIndex) const noexcept;
    // Moving under a pickup, from its own stroke or another's through the
    // neck, above 200 dB under a pluck.
    bool isSounding(int stringIndex) const noexcept;
    // A pick or a finger is driving it (BassString::isDriven).
    bool isDriven(int stringIndex) const noexcept;
    // A finger rub is active on the string (BassString::isRubbing).
    bool isRubbing(int stringIndex) const noexcept;
    // BassString::planesOpposed.
    bool planesOpposed(int stringIndex) const noexcept;
    // BassString::pluckMetres.
    double pluckMetres(int stringIndex) const noexcept;

    // Writes `samples` of the voltage at the jack.
    using CoilBuffers = std::array<float*, coilCount>;
    void process(float* jackVolts, int samples, CoilBuffers coils = {}) noexcept;

private:
    struct Pending
    {
        double fret = 0.0;
        bool glide = false;
        bool changed = false;
    };
    struct Coils
    {
        std::array<std::array<float, coilCount>, stringCount> gapSteps {};
        std::array<std::array<float, coilCount>, stringCount> bodyShare {};
        std::array<std::array<float, coilCount>, stringCount> swing {};
        std::array<std::array<float, coilCount>, stringCount> swingTop {};
        std::array<std::array<float, coilCount>, stringCount> bendOffset {};
        BassCircuit circuit;
        protocodus::dsp::control::StateCrossfade<BassCircuit> pickupFade;
        int activeCoils = 1;

        BassCircuit::Bass bass() const noexcept { return circuit.controls().bass; }
        double jack(const float (&emf)[coilCount]) noexcept
        {
            return pickupFade.Process(circuit, [&](BassCircuit& path) noexcept {
                return path.process(emf[0], emf[1]);
            });
        }
    };
    Coils& live() noexcept { return coilBank[static_cast<size_t>(liveSlot)]; }
    const Coils& live() const noexcept { return coilBank[static_cast<size_t>(liveSlot)]; }
    Coils& former() noexcept { return coilBank[static_cast<size_t>(liveSlot ^ 1)]; }
    const Coils& former() const noexcept { return coilBank[static_cast<size_t>(liveSlot ^ 1)]; }
    bool bassFading() const noexcept { return !bassFade.Settled(); }

    void applyPending() noexcept;
    // The string's place over each coil at its fret and bend.
    void updateCoilGeometry(int stringIndex) noexcept;
    // Puts every string's taps under the live coils (and former coils while fading).
    void placePickups(Coils& coils) noexcept;
    void placeTaps() noexcept;
    // One sample of every sounding string, and of every string while the
    // neck moves, summed into the coil's EMF.
    void stepStrings(float (&emf)[coilCount], float (&formerEmf)[coilCount]) noexcept;
    // The coil's EMF through the circuit: the jack's voltage at the same
    // instant.
    double stepCircuit(const float (&emf)[coilCount], const float (&formerEmf)[coilCount],
                       float* recordedEmf = nullptr) noexcept;

    std::array<BassString, stringCount> strings {};
    double masterTune = 1.0;
    BassNeck neck;
    // Puts the string on the neck where it is stopped now (BassNeck::place).
    void placeOnNeck(int stringIndex) noexcept;
    std::array<Pending, stringCount> pending {};
    std::array<bool, stringCount> geometryDirty {};
    std::array<int, stringCount> quietSamples {};
    std::array<int, stringCount> quietLimit {};
    // Skipped since it last ran, its motion settled.
    std::array<bool, stringCount> resting {};
    // One flux table, with separate motion for each string at each coil.
    protocodus::dsp::pickups::MagneticPickup pickupField;
    std::array<float, stringCount> steel {};
    std::array<double, stringCount> gapSetSpeaking {};
    double hostSampleRate = 44100.0;
    double stringRate = 44100.0; // the strings', coils' and circuit's rate
    int requestedOversampling = 1; // 1 (default), 2, or 4 (clamped so stringRate <= 384 kHz)
    int oversampling = 1;
    static constexpr int halfbandPairs = 16;
    static constexpr int secondStagePairs = 8;
    protocodus::dsp::oversampling::KaiserHalfband2xN<halfbandPairs, float, 1> decimator {};
    protocodus::dsp::oversampling::KaiserHalfband2xN<secondStagePairs, float, 1> decimator2 {};
    protocodus::dsp::rigs::PickupRecorder<coilCount, decltype(decimator), decltype(decimator2)> recorder;
    BassBridge fixedBridge;
    bool anyPending = false;
    bool bridgeMoved = false;
    bool neckAtRest = true;
    static constexpr double bassFadeSeconds = 0.004;
    std::array<Coils, 2> coilBank {};
    int liveSlot = 0;
    protocodus::dsp::control::QuinticGlide bassFade;
    bool jackSounded = false;
    int phase = 0;
    bool isPrepared = false;
};

} // namespace basstra
