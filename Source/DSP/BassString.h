#pragma once

#include "ProtocodusDSP/Control/Smoother.h"
#include "ProtocodusDSP/Filters/DelayLine.h"
#include "ProtocodusDSP/Filters/WaveguideDamper.h"
#include "ProtocodusDSP/Filters/WaveguideDesign.h"
#include "ProtocodusDSP/Filters/WaveguideFret.h"
#include "ProtocodusDSP/Filters/WaveguideSplit.h"
#include "ProtocodusDSP/Filters/WaveguideTap.h"
#include "ProtocodusDSP/Math/Complex.h"
#include "ProtocodusDSP/Math/RandomBits.h"
#include "ProtocodusDSP/Modal/FretboardAdmittance.h"
#include "ProtocodusDSP/Oscillators/StringRub.h"
#include "ProtocodusDSP/Physics/HertzContact.h"

#include <array>
#include <cstdint>

namespace basstra
{
// Amount of calibrated pitch in the attack, and the difference
// from this string's normal sustain intonation.
struct StrokeTuning
{
    double amount = 0.0;
    double cents = 0.0;
    int partial = 0;        // 0 for a normal stroke, 2..10 for a touch
    double reference = 1.0; // master tune and any string detune
};

enum class BassPluckTechnique
{
    standard = 0,
    slap,
    pop
};

struct BassSlapPopParams
{
    BassPluckTechnique technique = BassPluckTechnique::standard;
    double topPlaneScale = 1.0;
    double fretImpactStiffness = 0.0;
    double fretImpactDecaySeconds = 0.0;
    double fretClearanceScale = 1.0;
    double slapThumpImpulse = 0.0;
    double slapClackImpulse = 0.0;
    double slapClackMidShare = 0.5;
    double attackPitchSnapCents = 0.0;
    double attackPitchSnapDecaySeconds = 0.0;
    // Fraction of the collision retained on return from the nut or stopped fret.
    double reboundShare = 0.0;
};

// The instrument under the frets, toward the poles: the body and neck's
// resonances as the strings feel them where they are stopped. Mode k moves
// under string s at fret f by its shape there, phi_k(s, f), signed: the
// neck's bending changes sign at its nodes along the fingerboard, and its
// twist sets the E's side apart from the G's. The mode's admittance at that
// point is phi^2 H_k(s), H_k(s) = (w/Q) s / (s^2 + (w/Q) s + w^2) through the
// bilinear transform warped to its w, so phi^2 is its peak conductance there
// (BassString.cpp has the measurements). Each string pushes on the modes at
// its own fret, the nut for an open string, and the modes move every string
// at its fret by the same shapes, so a string meets the others through the
// modes it shares with them, in step or against them as their signs say.
class BassNeck
{
public:
    static constexpr int modeCount = 5;
    static constexpr int stringSlots = 4;
    static constexpr double bodyFret = 19.0; // last measured point toward the bridge

    using Resonance = protocodus::dsp::modal::NeckResonanceSpec;
    // The first bending, the second bending's pair (each with the neck's
    // twist), the floor and the resonance near 433 Hz (BassString.cpp).
    static const std::array<Resonance, modeCount> resonances;
    // Mode k's shape under string `string` (0 the low E) where `fret` stops
    // it, sqrt(s/kg): the nut at 0 and below, fractional frets between
    // theirs. Its square is the mode's conductance at its peak there, s/kg.
    static double shape(int mode, int string, double fret) noexcept;
    static double conductance(int mode, int string, double fret) noexcept;

    void prepare(double sampleRate) noexcept;
    void reset() noexcept;
    // String `slot` (0 the low E) meets the neck at `fret` through its
    // impedance, kg/s; an impedance of 0 takes it off (a string lifted off
    // its fret).
    void place(int slot, double fret, double impedance) noexcept;
    // One sample: push[s] is 2 Z y for each string, its impedance times
    // twice the velocity arriving at its fret. Writes the velocity the neck
    // moves at under each one; each string's fret sends back that less what
    // arrived. Returns the body's normal velocity at bodyFret from the
    // three measured bending shapes, to read motion relative to the coils.
    float move(const float (&push)[stringSlots], float (&velocity)[stringSlots]) noexcept;
    // The largest of those velocities, last sample.
    float peak() const noexcept { return admittance.PeakVelocity(); }

private:
    protocodus::dsp::modal::FretboardAdmittance<modeCount, stringSlots> admittance {};
    std::array<double, 3> bodyShapes {};
    std::array<double, stringSlots> fretAt {};
    std::array<float, stringSlots> lastImpedance {};
    std::array<bool, stringSlots> placed {};
};

// One bass string as a two-rail digital waveguide of velocity waves,
// indexed from the bridge saddle. The plucking hand, the pickup and the palm
// all sit nearer the bridge, so the rails are exact delays there; the losses,
// the stiffness dispersion and the tuning's fractional delay are lumped at the
// fret end, which is the only place a fret change or a bend moves.
//
//   bridge (-1) -> right-going rail -> fret: loss, dispersion, -1 -> left-going rail
//
// Positions on both rails count samples of travel from the bridge at the
// string's current wave speed, so a pickup's comb stays at the same harmonic
// numbers through a bend, as it does on the bass.
//
// The string swings in two planes: toward the poles and along the top. Each
// has its own pair of rails. The pick, the palm and a fret act on both, and
// their ends differ only by the in-plane speaking length (inPlaneShortening),
// so each partial is a pair a fraction of a hertz apart that the pickup hears
// beating (BasstraEngine reads both). Toward the poles the neck also yields
// under the fret, through its modes where the fret lies (BassNeck), and the
// strings that share it reach one another through it.
class BassString
{
public:
    static constexpr int stringCount = 4;
    static_assert(stringCount <= BassNeck::stringSlots, "every string has a place on the neck");
    // The pickups' places on each string: the P's split coil reads the
    // first; the J's neck and bridge coils both.
    static constexpr int tapCount = 2;
    // 34 in, the long-scale bass's.
    static constexpr double scaleMetres = 0.8636;
    // Tuning updates arrive this often, in the host's samples; the fret-end
    // delay ramps across one period so a bend never steps.
    static constexpr int controlPeriod = 32;

    struct Construction
    {
        double openHz;
        double kilogramsPerMetre;
        // Inharmonicity B of the open string at standard tension:
        // f_n = n f sqrt(1 + B n^2).
        double stiffness;
        // Open-string decay of the fundamental, the eighth harmonic and
        // one high frequency.
        double t60Fundamental;
        double t60EighthHarmonic;
        double highHz;
        double t60High;
        // A wound string's wraps: their own loss on the open string at
        // wrapHz, dB/s, on top of the rest (BassString.cpp); 0 for a plain
        // string.
        double wrapLoss;
        // Wrapped strings lose their upper partials faster than solid ones.
        bool wound;
        // The wrap wire's diameter, the pitch of the ridges a finger
        // sliding along the string rides over; 0 for a plain string.
        double wrapMetres;
        // What a worn set's wraps add to wrapLoss at wrapHz, dB/s, at
        // string age 1 (setStringAge); 0 for a plain string.
        double wornWrapLoss = 0.0;
    };
    enum class StringType : std::uint8_t
    {
        roundwound = 0,
        flatwound = 1
    };
    static const Construction& construction(int stringIndex) noexcept;
    // Worn roundwound damping gains on the 8th-harmonic and high targets at
    // string age 1 (designLoss / testLossDesign).
    static constexpr double wornEighthDampingGain = 0.65;
    static constexpr double wornHighDampingGain = 1.25;

    // A string run faster than its host (BasstraEngine) takes its tuning
    // updates every updateSamples of its own.
    void prepare(double sampleRate, int stringIndex, int updateSamples = controlPeriod) noexcept;
    void reset() noexcept;
    static bool acceptsSeconds(double seconds, double rate) noexcept;
    // Clears the motion a string that has fallen quiet still holds
    // (BasstraEngine), so its next stroke starts from rest as a fresh
    // string's does, to the bit. Its tuning, taps and dampers stay.
    void settle() noexcept;

    // fret: 0 open, fractional while sliding, below 0 a string longer than
    // the open one (BasstraPerformer's keys under the low E). tensionRatio: tension over
    // the tuned string's at rest (finger bends and the press). A fret change
    // without glide stops the string there at once; with glide the fret end
    // travels, as a slide does.
    void setTuning(double fret, double tensionRatio, bool glide = false) noexcept;
    double fundamentalHz() const noexcept { return fundamental; }

    // The setup that plays the fretted notes in tune (BasstraEngine::prepare):
    // the open string's speaking length from nut to saddle, and how far the
    // saddle sits behind the scale's end, metres. Call it before prepare.
    // Every position on the string (setTaps, pluck, setDamper, rub) is metres
    // from this saddle. This also engages the sustain calibration for
    // the assembled instrument (neck, pickups and player).
    void setIntonation(double openMetres, double saddleSetbackMetres) noexcept;
    // Where the player's tuner left the open string at rest: its pitch over
    // standard pitch (BasstraEngine::restPitch), with the host's master tune on
    // it. A string already sounding follows at the next setTuning.
    void setRestPitch(double ratio) noexcept
    {
        restPitch = protocodus::dsp::math::IsFinite(ratio) && ratio > 0.0
            ? protocodus::dsp::math::Clamp(ratio, 0.01, 16.0)
            : 1.0;
        tunedTension = -1.0;
    }
    // How worn the strings are, 0 a fresh set to 1 a worn one: the wraps'
    // lowpass grows by the table's wornWrapLoss times it (BassString.cpp). A
    // string already sounding follows at the next setTuning, which redesigns
    // its loss and dispersion and keeps it in tune; BasstraEngine restates
    // every string's tuning within a control period.
    void setStringAge(double age) noexcept;
    double stringAge() const noexcept { return age; }
    // Roundwound (default) vs flatwound ribbon-wrap string voicing
    // (BassString.cpp). A sounding string follows at the next setTuning.
    void setStringType(StringType type) noexcept;
    StringType stringType() const noexcept { return activeStringType; }
    // The loop filter's loss over one round trip at hz, dB (positive a
    // loss): the pole-zero through the table's three decays, and the wraps'
    // lowpass on its own. Read by the tests against the table.
    double lossDecibelsPerTrip(double hz) const noexcept;
    double wrapDecibelsPerTrip(double hz) const noexcept;
    // The share of the open string's loss each trip carries at the current
    // fret and tension (setTuning), the loop filter's design point.
    double lossShare() const noexcept { return designedLossShare; }
    // From the saddle to where `fret` stops the string, the nut at fret 0 and
    // past it below 0.
    double fretMetres(double fret) const noexcept;

    void setTaps(const std::array<double, tapCount>& metresFromBridge) noexcept;
    // How many of the taps are read (1 or 2); the rest read nothing, so a
    // P reads its one coil at its old cost.
    void setActiveTaps(int count) noexcept;
    int activeTapCount() const noexcept { return activeTaps; }
    // Spatial magnetic aperture width around each pickup tap (metres); 0 uses
    // idealized point sampling.
    void setTapAperture(double apertureMetres) noexcept;
    // Second set of pickup taps while the engine fades between bass circuits.
    void setFormerTaps(const std::array<double, tapCount>& metresFromBridge, int count) noexcept;
    void endFormerTaps() noexcept { readingFormer = false; }
    const std::array<float, tapCount>& formerTowardPoles() const noexcept { return formerPoles; }
    const std::array<float, tapCount>& formerAlongTop() const noexcept { return formerTop; }

    // The string lifted off its fret under the finger: the flesh, of this
    // resistance in kg/s, ends it instead of the fret, which the neck then no
    // longer feels, until the string is put back on a fret (0). With a
    // chatter height the finger lets the string up off the fret it leaves
    // only that far over chatterSeconds, its unloading fingertip still
    // holding the end, which meets the fret's crown whenever it swings back
    // past it (BassString.cpp, leave).
    void setFingerEnd(double kilogramsPerSecond, double chatterMetres = 0.0,
                      double chatterSeconds = 0.0) noexcept;
    // The nut of an open string is a rigid termination too; false only
    // while the released string ends on the fingertip's flesh.
    bool onFret() const noexcept { return !lifted; }
    bool isJoiningOpen() const noexcept { return openJoinPending; }
    void finishOpenJoin() noexcept;

    // Unilateral passive fret-crown collision at `metresFromBridge` with
    // `clearanceMetres` toward the fingerboard (0 disables it): past the
    // clearance by p the frets push back as F = K p^2 (1 + lambda v), Hunt
    // and Crossley's law with exponent 2, and never pull. K is taken for the
    // low E and scaled by each string's wave impedance. A K of 0 takes
    // crownRowStiffness, a negative lambda crownHuntCrossley.
    void setFretObstacle(double metresFromBridge, double clearanceMetres,
                         double stiffnessNewtonsPerSquareMetre = 0.0,
                         double huntCrossleySecondsPerMetre = -1.0) noexcept;
    // The one crown here stands for the row of frets past the fretting
    // finger, N/m^2. Until 0.8.0 it pushed as one crown, linearly, with
    // 28 kN/m: the string relaxed against it in 2Z / k, 80 us on the G to
    // 170 us on the E, and its first graze already stopped the arriving
    // swing's corner. Set up low enough to touch at a medium stroke
    // (BasstraEngine::updateCoilGeometry), that crown took a note's 2.5 to
    // 6 kHz up 11 to 15 dB within 8 MIDI velocities of its first touch and
    // the G's 5th fret to 16 dB under the whole note, a sitar's, against
    // the 6 dB an 8-velocity step may bring (the P-bass benchmark's
    // sample-rate sweep, 2026-12-03). A row of frets does not meet the string
    // at once: under the neck's relief and the frets' levelling the swing
    // that passes the first crown meets the next, so the push grows faster
    // than the penetration, as Hunt and Crossley's law with an exponent over
    // 1 does. With exponent 2 and this K, scaled by the impedance so that
    // every string's touch relaxes alike (2Z / K p, 3 ms at 1 mm to 30 ms at
    // 0.1), the first touch is a graze and the frets' kiss grows by at most
    // 5.6 dB in 2.5 to 6 kHz and 5.7 dB in 0.8 to 2.5 kHz over any 8
    // velocities from 40 to 127 at the benchmark's five places, alike within
    // 0.3 dB at 44.1, 48, 96 and 192 kHz; 2.0e6 took the G's 12th fret's
    // 0.8 to 2.5 kHz up 6.3 dB. The string first touches at velocity 76 to
    // 89 open and on frets 3 to 10, 71 and 63 at the G's 12th and 15th, is
    // kissed for 40 to 80 ms at 90 (the G high up 300 to 420) and 70 to
    // 430 ms at 100. The exponent and K are voiced to the owner's direction
    // (2026-12-03: a clean stroke to velocity 65, the frets kissed from 75
    // and a growl from 105), not measured: an estimate (README, Known gaps).
    static constexpr double crownRowStiffness = protocodus::dsp::physics::UnilateralFretObstacle::kDefaultCrownRowStiffness;
    // Where the row's stiffness is read from at a first graze, so that a
    // touch of no depth still relaxes (K times 9 um, 14 N/m on the E).
    static constexpr double crownGrazeMetres = protocodus::dsp::physics::UnilateralFretObstacle::kDefaultCrownGrazeMeters;
    // Hunt and Crossley's lambda for a steel string on a nickel-silver crown,
    // s/m: lambda = 3 (1 - e) / (2 v) for a restitution e at an impact speed
    // v (Hunt and Crossley, "Coefficient of restitution interpreted as
    // damping in vibroimpact", J. Appl. Mech. 42(2), 1975). Steel on steel
    // rebounds with e near 0.8 at the 0.1 to 0.5 m/s a string meets a crown;
    // at 0.3 m/s that is 1.0 s/m. An estimate (README, Known gaps).
    static constexpr double crownHuntCrossley = protocodus::dsp::physics::UnilateralFretObstacle::kDefaultHuntCrossley;

    // The fretting finger's own force on the string where it touches it,
    // toward the poles: rubbing, the fingertip sliding along the string at
    // `speed` m/s while pressing on it with `newtons`, sent into the rails
    // as the pick's force is, half each way. Restate it every update period
    // (it ramps between); a speed of 0 ends it.
    void rub(double metresFromBridge, double speed, double newtons) noexcept;
    bool isRubbing() const noexcept { return rubRamp.target != 0.0f || rubRamp.value != 0.0f; }
    // The finger taking the string down onto its fret: the string's end
    // there goes `depthMetres` toward the board over `seconds` and meets the
    // fret at landingScale times the speed the recordings' ticks give
    // (BassString.cpp). The string is already stopped at that fret
    // (setTuning).
    void press(double depthMetres, double seconds, double landingScale = 1.0) noexcept;

    // A damper on the string (palm, a touching finger): a point, or a
    // contact spread evenly along a width of string centred there.
    // Resistance in kg/s, in all; 0 lifts it.
    static constexpr int damperCount = 2;
    void setDamper(int damper, double metresFromBridge, double kilogramsPerSecond,
                   double widthMetres = 0.0) noexcept;

    // Plucks the string: the force at which it slips off the pick (its sign
    // the stroke's direction), the pick's distance from the bridge and the
    // time the release takes. With a stroke speed the hand first drives the
    // pick into the string at that speed, through the give of its grip, until
    // the string pushes back with the slip force; without one the string
    // starts held at that force, as a fingertip leaves it. Adds to whatever
    // is already sounding. With opposedPlanes the stroke sets the swing along
    // the top off in the other sense to the swing toward the poles, as a pick
    // leaving the string at the other tilt does (BasstraPerformer draws it).
    // With a heldShare the push starts from that share of the slip force,
    // taken up so slowly that the string stands at rest under it, as it does
    // under the whole force without a push.
    using PluckTechnique = BassPluckTechnique;
    using SlapPopParams = BassSlapPopParams;

    // Also checked by the engine before a stroke can finish a lift.
    bool acceptsPluck(double forceNewtons, double metresFromBridge, double releaseSeconds,
                      double strokeMetresPerSecond, double heldShare, double contactStiffnessNewtonsPerMetre,
                      double wrapScrapeScale, double contactWidthMetres, double fleshShape, double fleshGrainScale,
                      const SlapPopParams& slapPop, double skinNewtons, double skinFollowSeconds) const noexcept;

    void pluck(double forceNewtons, double metresFromBridge, double releaseSeconds,
               double strokeMetresPerSecond = 0.0, bool opposedPlanes = false,
               double heldShare = 0.0,
               double contactStiffnessNewtonsPerMetre = contactStiffness,
               double wrapScrapeScale = 1.0,
               double contactWidthMetres = 0.0,
               double fleshShape = 0.0,
               double fleshGrainScale = 0.0,
               const SlapPopParams& slapPop = {},
               double skinNewtons = 0.0,
               double skinFollowSeconds = 0.0,
               std::uint32_t skinSeed = 1u,
               StrokeTuning tuning = {}) noexcept;
    // Gentle warm right-hand pad touch when muting/stopping a ringing string
    // (driven by BasstraControls::releaseNoise). Zero adds none.
    void muteTouch(double touchNewtons, double decaySeconds, std::uint32_t seed = 1u) noexcept;
    // skinNewtons: the RMS of the rough force a fingertip's skin adds as it
    // drags on the string, from the stroke's start through its release and
    // then fading over skinFollowSeconds; skinSeed its own noise
    // (BasstraPerformer's skinDragShare). 0 adds none.
    // The spring between the hand and the string: fitted with the stroke
    // (BasstraPerformer's heldShare and pushRatio) to the attacks of two Strats
    // recorded direct. 400 and 1600 N/m leave the neck pickup's first swing
    // after the release at 0.57 and 0.75 of the largest that follows (0.71
    // here, the recordings 0.86 and 0.90) and the first 260 ms 3.0 and 3.2 dB
    // off one of them in third octaves (2.7 here).
    static constexpr double contactStiffness = 800.0;

    // Where a wound string's wraps loss is stated.
    static constexpr double wrapHz = 2800.0;

    // The swing along the top reflects as if the string were this much
    // shorter than its swing toward the poles (BassString.cpp has the
    // measurement).
    static const double inPlaneShortening;
    // The share of an open string's loss that goes per second rather than
    // per round trip, wound and plain (BassString.cpp).
    static const double woundPerSecondShare;
    static const double plainPerSecondShare;
    // What a fretted string's loss is multiplied by, the finger behind the
    // fret taking its share (BassString.cpp).
    static const double fretFingerLoss;
    // One sample on a neck of its own; writes the string's velocity (m/s)
    // under each tap, toward the poles and along the top.
    void process(std::array<float, tapCount>& towardPoles,
                 std::array<float, tapCount>& alongTop) noexcept;
    // The same sample in two halves, so that strings sharing a neck meet at
    // it: arrive() returns the velocity of the wave arriving at the fret
    // toward the poles, and leave() reflects it off the fret moving at the
    // neck's velocity and finishes the sample.
    float arrive() noexcept;
    void leave(float neckVelocity, std::array<float, tapCount>& towardPoles,
               std::array<float, tapCount>& alongTop) noexcept;
    // The latest stroke set the swing along the top against its own.
    bool planesOpposed() const noexcept { return topDrive < 0.0f; }
    // Where the latest stroke caught the string, metres from the bridge.
    double pluckMetres() const noexcept { return pickMetres; }
    // A release or its high-passed tail is still driving the string.
    bool isDriven() const noexcept
    {
        return stickRemaining > 0 || releasePosition < releaseLength || blockedForce != 0.0
            || topBlockedForce != 0.0 || pendingTopForce != 0.0
            || slapThumpRemaining > 0 || impactWindow > 0 || clack.remaining > 0 || previousClack.remaining > 0
            || fingerActive || pressPosition < pressLength || skinEnvelope > 0.0f;
    }

    // Waveguide characteristic impedance sqrt(T mu) at the current tension.
    double impedance() const noexcept { return characteristicImpedance; }
    // How far a force held at the latest pluck's point bends the speaking
    // length aside at a point (metres from the bridge), at rest: the
    // deflected rest that a pluck's held force leaves out of the rails.
    double restingDeflection(double forceNewtons, double atMetres) const noexcept;
    void displacementAt(double metresFromBridge, double& polesDisplacement,
                        double& topDisplacement) const noexcept;

    // The maximum dispersion section count and phase delay for the current
    // stiffness, exposed for the tuning check.
    static constexpr int dispersionSections = 8;
    static double allpassPhaseDelay(double omega, double coefficient) noexcept;
    static double allpassPhaseDelay(double omega, double sine, double cosine,
                                    double coefficient) noexcept;
    // The loss filter k (1 + zero z^-1) / (1 + pole z^-1).
    static double lossPhaseDelay(double omega, double zero, double pole) noexcept;
    static double lossPhaseDelay(double omega, double sine, double cosine,
                                 double zero, double pole) noexcept;

private:
    static constexpr int railSize = 8192;
    static constexpr int railMask = railSize - 1;
    // Rail L slot for position s is write + leftOffset + s.
    static constexpr int leftOffset = 8;

    using Tap = protocodus::dsp::filters::WaveguideTap<4>;
    static Tap tapAt(double position) noexcept;
    // The fret end reads once per round trip, so its interpolator's top-end
    // loss adds to the string's on every trip: seventh order keeps it under
    // 4 dB/s on the high E at 8 kHz (third order loses 75, more than the
    // string's own 37).
    protocodus::dsp::filters::Lagrange7TapPair fretTap;

    struct LoopTap : protocodus::dsp::filters::WaveguideTap<8>
    {
        // When the physical aperture is wider than the eight-sample
        // stencil, keep the three cubic reads at their actual positions.
        bool wide = false;
        Tap center {}, near {}, far {};
    };
    static LoopTap pickupTapAt(double position, double halfApertureSamples, double maxPosition) noexcept;
    void readPickupPair(const LoopTap& tap, float& towardPoles, float& alongTop) const noexcept;
    void readCoils(const std::array<LoopTap, tapCount>& set, const std::array<float, tapCount>& overlaps,
                   int count, float polesInject, float topVelocity,
                   std::array<float, tapCount>& towardPoles,
                   std::array<float, tapCount>& alongTop) const noexcept;

    // One plane of the swing: its counter-propagating circular rails and
    // bridge DC/energy history accumulators.
    struct Plane
    {
        float dcMean = 0.0f;
        double historySum = 0.0;
        std::array<float, railSize> right {};
        std::array<float, railSize> left {};
    };
    float arrivingAtNeck = 0.0f;

    void designDispersion(double stiffnessNow, double f0) noexcept;
    double positionSamples(double metres) const noexcept;
    void clearLeft(int fromPosition, int toPosition) noexcept;
    void clearRight(int fromPosition, int toPosition) noexcept;

    double sampleRate = 48000.0;
    const Construction* spec = nullptr;
    int sectionCount = 4;
    int write = 0;

    // Fret end.
    double fret = 0.0;
    double fundamental = 0.0;
    double intonedOpen = scaleMetres;
    double saddleSetback = 0.0;
    double restPitch = 1.0;
    double samplesPerMetre = 0.0;
    double characteristicImpedance = 0.0;
    protocodus::dsp::filters::WaveguideSplit<railSize, leftOffset> split {};
    // The whole loop in samples less the fret-end filters' phase delay.
    double baseLoopDelay = 0.0;
    double damperDelay = 0.0;
    int rampSamples = controlPeriod;
    bool tuned = false;
    // What the last full setTuning was given and left (setTuning's skip);
    // a tension of -1 asks for the next one in full.
    double tunedTension = -1.0;
    int tunedLeftLength = -1;
    // The in-plane loop's shortfall, samples.
    double topShortfall = 0.0;

    // Tension modulation, the twang of a hard pluck: the swinging string
    // stretches and its tension rises with its energy, so the loop shortens by
    // stretchSamplesPerJoule times that energy, measured every control period
    // and ramped between.
    double stretchSamplesPerJoule = 0.0;
    double stretchStiffness = 0.0;
    // A fitted instrument compensates the settled string. The bare string
    // retains its physical small-signal tuning at every excitation level.
    bool intonated = false;
    int attackPartial = 0;
    double attackMix = 0.0;
    double attackRatio = 0.0;
    double attackOffset = 0.0;
    double sustainStretch = 0.0;
    double sustainMix = 0.0;
    double sustainStep = 0.0;
    int attackLeft = 0;
    double stretch = 0.0;
    double stretchStep = 0.0;
    int stretchCountdown = 0;
    // The last historyLength arrivals at the bridge, as running sums of the
    // samples (Plane::historySum) and of their squares, recounted every so
    // often.
    double historySquares = 0.0;
    float dcPole = 0.0f;
    float dcBleed = 0.0f;
    int historyLength = 0;
    float historyInvLength = 0.0f;
    int recountCountdown = 0;
    void measureStretch() noexcept;

    // On the lowest notes the moving wave and the last period of
    // arrivals no longer fit on one rail at high rates. Store sums
    // over eight arrivals, including every sample in the energy.
    static constexpr int groupSize = 8;
    static constexpr int groupCount = 2 * railSize / groupSize;
    static_assert((groupCount & (groupCount - 1)) == 0, "arrival groups wrap by mask");
    struct BridgeGroup
    {
        float normal = 0.0f, lateral = 0.0f, squares = 0.0f;
    };
    bool collectGroups = false, groupedHistory = false;
    int groupHead = 0, groupSamples = 0;
    BridgeGroup pendingGroup;
    std::array<BridgeGroup, groupCount> bridgeGroups {};
    void recordArrivals(float normal, float lateral) noexcept;
    void resizeGroupedHistory(int requested) noexcept;

    // The loop filter through the open string's measured losses, with the
    // per-second share scaled to the current trip's time.
    void designLoss(double share) noexcept;
    double designedLossShare = -1.0;
    // setStringAge's age and setStringType's voicing, plus the values the loop
    // filter was last designed at.
    double age = 0.0;
    double designedStringAge = 0.0;
    StringType activeStringType = StringType::roundwound;
    StringType designedStringType = StringType::roundwound;
    protocodus::dsp::filters::WaveguideLoss loss {};
    protocodus::dsp::filters::WaveguideFret<4, protocodus::dsp::filters::WrapBypass::Track> fretFilter4 {};
    protocodus::dsp::filters::WaveguideFret<dispersionSections, protocodus::dsp::filters::WrapBypass::Track> fretFilter8 {};
    protocodus::dsp::math::Complex wrapResponse(double omega) const noexcept;
    protocodus::dsp::math::Complex wrapResponse(double sine, double cosine) const noexcept;
    // The neck process() plays on, this string alone at its fret.
    BassNeck ownNeck;
    // Which string it is across the neck, 0 the low E (prepare): the neck's
    // modes move each string's side differently.
    int neckSlot = 0;
    void placeOnOwnNeck() noexcept;
    // Off the fret, the finger's end: the share of an arriving wave it
    // sends back inverted, (R - Z) / (R + Z). Smoothly ramped so lifting or
    // joining never steps in one sample.
    bool lifted = false;
    float fingerEnd = 0.0f;
    protocodus::dsp::control::LinearRampT<float> fingerReflection {-1.0f, -1.0f, 0.0f, 0};
    int liftRampSamples = 40;
    int fretLeaveRampSamples = 66;
    int damperRampSamples = 48;
    bool openJoinPending = false;
    int openJoinWaitRemaining = 0;
    int openJoinFadeRemaining = 0;
    int openJoinDrainRemaining = 0;
    // The lifting finger's chatter (setFingerEnd): how far the end has
    // swung toward the fret it leaves and how fast it moved last sample, how
    // high it is let up yet, the lift's
    // length in samples (the fingertip unloads over it), the crown's
    // stiffness under the end, T / crownToFingertip, N/m, and the force it
    // held the end with as the lift ended (the most it yields from after).
    // A press that cuts the lift short keeps them until the end is the
    // fret's again (setFingerEnd).
    bool chattering = false;
    double chatterDisp = 0.0;
    double chatterVelocity = 0.0;
    double chatterLift = 0.0;
    double chatterLiftStep = 0.0;
    int chatterRemaining = 0;
    int chatterLength = 1;
    double chatterPulpStart = 1.0;
    double chatterCrownStiffness = 0.0;
    double chatterCrownHold = 0.0;
    double openJoinTensionRatio = 1.0;
    void beginOpenJoin(double tensionRatio) noexcept;
    void stepOpenJoin() noexcept;
    // Unilateral fret-crown obstacle (disabled when obstacleClearance <= 0).
    protocodus::dsp::physics::UnilateralFretObstacle fretObstacle {};
    double obstacleMetres = 0.272;
    double obstacleClearance = 0.0;
    // At the last frets, the end filters use part of the speaking
    // length. Refer the crown to the last readable point on the rail.
    double obstacleRead = 0.0;
    double obstacleGap = 0.0;
    double obstacleLever = 1.0;
    // The crown between the rails' points obstaclePosition and the next,
    // obstacleFraction of the way (placeObstacle).
    double obstacleFraction = 0.0;
    void placeObstacle() noexcept;
    double obstacleStiffness = crownRowStiffness;
    double obstacleHuntCrossley = crownHuntCrossley;
    int obstaclePosition = 1;
    // Leaky resting-deflection offset in rail coordinates (from pluck) and
    // pressing-finger line offset, kept outside UnilateralFretObstacle's state
    // so mid-note retuning does not reset contact displacement.
    double obstaclePluckDisp = 0.0;
    double obstacleLineShare = 0.0;
    double pressLine = 0.0;
    // Cached Setup parameters so mid-note bend/vibrato updates parameters via
    // UpdateParameters() without re-Prepare().
    double obstaclePreparedGap = 0.0;
    double obstaclePreparedStiffness = 0.0;
    double obstaclePreparedHuntCrossley = 0.0;
    double obstaclePreparedLever = 1.0;
    double obstaclePreparedImpedance = 0.0;
    double obstaclePreparedRate = 0.0;
    // Chatter displacement leak and sample period (1 / sampleRate).
    double chatterLeak = 1.0;
    double chatterInvRate = 1.0 / 48000.0;
    // The yielding fret's phase delay at the fundamental, samples: the loop
    // takes it out so a fretted note stays in tune, and the plane along the
    // top, whose fret does not yield, puts it back.
    double neckDelay = 0.0;
    double fretPhaseDelay(double omega) const noexcept;
    double neckPhaseDelay(double omega) const noexcept;
    double designedStiffness = -1.0;
    float allpassCoefficient = 0.0f;

    std::array<double, tapCount> tapMetres {};
    std::array<LoopTap, tapCount> taps {};
    double tapApertureMetres = 0.0;
    int activeTaps = 1;
    std::array<double, tapCount> formerTapMetres {};
    std::array<LoopTap, tapCount> formerTaps {};
    std::array<float, tapCount> formerPickOverlap {};
    std::array<float, tapCount> formerPoles {};
    std::array<float, tapCount> formerTop {};
    int formerActiveTaps = 1;
    bool readingFormer = false;

    using Damper = protocodus::dsp::filters::WaveguideDamper;
    std::array<Damper, damperCount> dampers {};

    // The pick's force as a step the release ramps through, injected at the
    // pick into both rails. It is high-passed far below any string's
    // fundamental so a finished release leaves nothing to carry.
    double pickMetres = 0.13;
    double pickWidthMetres = 0.0;
    bool usePickAperture = false;
    Tap pick {};
    // A contact of some width (updatePickTaps): a raised cosine read at
    // pickSpreadCount points, its weights summing to one.
    static constexpr int maxPickSpread = 9;
    std::array<Tap, maxPickSpread> pickSpread {};
    std::array<float, maxPickSpread> pickSpreadWeight {};
    int pickSpreadCount = 0;
    double force = 0.0;
    float topDrive = 1.0f; // the latest stroke's sense along the top, +-1
    double forceStart = 0.0;
    double forceEnd = 0.0;
    int releaseLength = 0;
    int releasePosition = 0;
    double releaseRate = 1.0;
    // How much of its first sample the release had already run: the tip
    // slips within a sample, not at its end.
    double releaseLead = 0.0;
    // The pick edge's wrap ripple over this release, and its mean under the
    // release's swell, taken out so that the ripple adds no net push.
    double releaseWraps = 0.0;
    double releaseWrapMean = 0.0;
    // While the pick carries the string: its speed, the force the string
    // slips at, the force before the contact, and the release to follow.
    int stickRemaining = 0;
    double contact = 0.0;
    double stickDecay = 1.0;
    double stickSpeed = 0.0;
    double stickLimit = 0.0;
    double stickBase = 0.0;
    double stickRelease = 0.0;
    double activeContactStiffness = contactStiffness;
    double activeWrapScrape = 1.0;
    double activeFleshShape = 0.0;
    double activeFleshGrain = 0.0;
    std::array<float, tapCount> coilPickOverlap {};
    void updatePickTaps(bool pushing) noexcept;
    void startRelease(double from, double to, double seconds) noexcept;
    // A wide contact drives points on either side of the centre.
    // 256 samples cover the 12 mm thumb even on a slack E at 384 kHz.
    static constexpr int contactHistory = 256;
    static constexpr int contactMask = contactHistory - 1;
    std::array<double, contactHistory> pickOverlap {};
    std::array<float, contactHistory> injected {};
    int pickTail = 0;
    int contactAge = 0;
    double forceHeld = 0.0;
    double blockedForce = 0.0;
    // Each stroke's tilt applies only to that stroke's force change. The
    // previous stroke's high-pass tail keeps its own direction when the
    // next pick turns; pendingTopForce completes an interrupted old contact
    // in its old direction before the next one starts.
    double topBlockedForce = 0.0;
    double pendingTopForce = 0.0;
    double blockCoefficient = 0.0;
    void placeDampers() noexcept;
    void placeDampers(double lastUsable) noexcept;
    double damperPhaseDelay(double omega) const noexcept;
    void updateDamperTuning() noexcept;
    double lastUsablePosition() const noexcept;

    // The fretting finger: its rubbing force, and the fret end's press.
    float fingerForce() noexcept;
    bool fingerActive = false;
    double fingerMetres = 0.0;
    Tap fingerTap {};
    protocodus::dsp::control::LinearRampT<float> rubRamp {};
    float rubNewtons = 0.0f;
    static constexpr std::uint32_t rubNoiseSeed = 0x2545F491u;
    protocodus::dsp::oscillators::StringRub rubOsc {};
    float rubbing() noexcept;
    double pressDepth = 0.0;
    double pressLanding = 0.0;
    int pressPosition = 0, pressLength = 0;

    // Slap & Pop transient fret-crown impact, thumb thump, the first echo,
    // and elastic attack pitch snap (all zero/neutral for standard strokes).
    double slapImpactEnv = 0.0;
    double slapImpactDecay = 0.0;
    double slapFretStiffnessBoost = 0.0;
    double slapFretClearanceScale = 1.0;

    int slapThumpRemaining = 0;
    int slapThumpLength = 0;
    double slapThumpAmplitude = 0.0;

    // The local fret impact crosses each pickup on the way to
    // the bridge and again after reflection. The nut-side branch
    // arrives later, with its own saddle reflection.
    int impactWindow = 0; // one trip for this stroke to meet the row
    bool returningPop = false;
    double armedMid = 0.0, armedHigh = 0.0;
    double armedRebound = 0.0;
    double clackDepth = 0.0;
    struct ImpactWave
    {
        int remaining = 0;
        double scale = 0.0;
        double time = 0.0, hit = 0.0;
        double travel = 0.0; // seconds per metre at impact
        double mid = 0.0, high = 0.0;
        double pitch = 1.0;
        double returnDelay = 0.0, returnGain = 0.0;
        double packet(double seconds) const noexcept;
    };
    ImpactWave clack, previousClack;
    void armImpact(const SlapPopParams& stroke) noexcept;
    void startClack(double touch) noexcept;
    void readClack(ImpactWave& wave, std::array<float, tapCount>& towardPoles) const noexcept;

    // The plucking fingertip's skin dragging on the string (pluck): its
    // noise, a velocity, at full level for skinHold samples and then
    // fading; xorshift32 through a one-pole lowpass (skinCornerHz).
    float skinVelocity = 0.0f;
    float skinEnvelope = 0.0f;
    float skinFade = 0.0f;
    int skinHold = 0;
    std::uint32_t skinNoise = 1u;
    // The shaped draw at or before now and the one after, on the
    // roughness's clock.
    float skinDraw = 0.0f, skinDrawNext = 0.0f;
    double skinClock = 0.0, skinStep = 1.0;
    float nextSkinDraw() noexcept
    {
        return protocodus::dsp::math::SignedXorShift32(skinNoise);
    }
    // The next draw through the lowpass and the floor, both on the clock.
    float shapedSkinDraw() noexcept
    {
        skinLow += skinPole * (nextSkinDraw() - skinLow);
        skinFloor += skinFloorPole * (skinLow - skinFloor);
        const float band = skinLow - skinFloor;
        if (skinSecondPole >= 1.0f)
            return band;
        skinLow2 += skinSecondPole * (band - skinLow2);
        return skinLow2;
    }
    float skinLow = 0.0f;
    float skinLow2 = 0.0f;
    float skinFloor = 0.0f;
    float skinPole = 0.0f;
    float skinSecondPole = 1.0f;
    float skinFloorPole = 0.0f;
    float skinUnit = 1.0f;
    float fingerSkinPole = 0.0f;
    float fingerSkinFloorPole = 0.0f;
    float fingerSkinUnit = 1.0f;
    float pickSkinPole = 0.0f;
    float pickSkinFloorPole = 0.0f;
    float pickSkinUnit = 1.0f;
    float muteSkinPole = 0.0f;
    float muteSkinFloorPole = 0.0f;
    float muteSkinUnit = 1.0f;
    double pitchSnapOffset = 0.0;
    double pitchSnapDecay = 0.0;

    // Toward the poles: the plane the pick's contact is solved in, the
    // stretch measured on and the pickup's distance follows (kept after hot
    // scalars for L1 data-cache locality).
    Plane poles;
    Plane top;
};

} // namespace basstra
