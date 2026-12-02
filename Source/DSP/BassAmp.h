#pragma once

#include "ProtocodusDSP/Circuits/LinearCircuit.h"
#include "ProtocodusDSP/Filters/Biquad.h"
#include "ProtocodusDSP/Microphones/Microphone.h"
#include "ProtocodusDSP/Reverbs/StudioRoom.h"
#include "ProtocodusDSP/Speakers/Loudspeaker.h"
#include "ProtocodusDSP/Speakers/Radiation.h"

#include <array>

namespace basstra
{

enum class BassAmpModel : int
{
    TubeStudio = 0, // Classic warm studio tube head (B-15 / vintage DI)
    RockStack = 1,  // Big-iron rock bass head (SVT-style mid growl)
    SolidPunch = 2  // Modern clean solid-state / FET punch
};

enum class BassAmpChannel : int
{
    Clean = 0,
    Overdrive = 1,  // Warm staged drive + sub-preserving clean blend
    Distortion = 2  // High-gain saturation + parallel clean low end
};

enum class BassCabinetModel : int
{
    Cab115 = 0, // 1x15" warm ported studio bass cabinet
    Cab810 = 1, // 8x10" sealed classic rock bass enclosure
    Cab410 = 2  // 4x10" crisp modern studio bass cabinet
};

struct BassMicPlacement
{
    bool on = true;
    int type = 5;           // 0..7 in ProtocodusDSP::rigs::kMicrophoneList
    double position = 0.0;  // metres off-axis from cone centre (0..0.15)
    double distance = 0.03; // metres from grille (0.01..1.0)
    double angle = 0.0;     // radians toward cone axis (0..pi/2)

    bool operator==(const BassMicPlacement& o) const noexcept
    {
        return on == o.on && type == o.type && position == o.position
            && distance == o.distance && angle == o.angle;
    }
};

struct BassAmpSettings
{
    bool on = false;
    BassAmpModel model = BassAmpModel::TubeStudio;
    BassAmpChannel channel = BassAmpChannel::Clean;
    BassCabinetModel cabinet = BassCabinetModel::Cab115;
    double gain = 0.5;    // 0..1
    double bass = 0.5;    // 0..1
    double middle = 0.5;  // 0..1
    double treble = 0.5;  // 0..1
    double contour = 0.5; // 0..1 (vintage warm < 0.5 < modern scoop/presence)
    double master = 0.5;  // 0..1
    double room = 0.25;   // 0..1 studio living-room ambience
    std::array<BassMicPlacement, 2> mics {{
        {true, 5, 0.0, 0.03, 0.0},
        {false, 6, 0.04, 0.12, 0.0}
    }};

    bool operator==(const BassAmpSettings& o) const noexcept
    {
        return on == o.on && model == o.model && channel == o.channel
            && cabinet == o.cabinet && gain == o.gain && bass == o.bass
            && middle == o.middle && treble == o.treble && contour == o.contour
            && master == o.master && room == o.room && mics == o.mics;
    }
};

// Phase-coherent electric bass amplifier, electro-mechanical loudspeaker load,
// baffled multi-driver cabinet radiation, studio living room, and stereo mics.
//
// Calibrated so Clean / 50% controls match the dry instrument nominal level
// (-11 VU). When `on == false` (once bypassed/faded), passes dry mono input
// bit-for-bit to both channels at zero CPU.
class BassAmp
{
public:
    // Nominal input volts RMS from BasstraEngine (approx -11 VU at FS 4.775 V).
    static constexpr double kNominalInputVolts = 0.32;

    void prepare(double sampleRate) noexcept;
    void reset() noexcept;
    void setSettings(const BassAmpSettings& settings) noexcept;
    const BassAmpSettings& settings() const noexcept { return targetSettings; }

    void process(const float* in, float* left, float* right, int samples) noexcept;

private:
    struct Halfband2x
    {
        static constexpr int kTaps = 15;
        static constexpr int kCenter = 7;
        double upHist[8] {};
        double downEven[8] {};
        double downOdd[8] {};
        int pos = 0;

        void reset() noexcept;
        void up(double x, double& y0, double& y1) noexcept;
        double down(double x0, double x1) noexcept;
    };

    struct Point3
    {
        double x, y, z;
    };

    static constexpr int kMaxCones = 8;
    // Direct cones + up to 6 room surface images (centroid/pair images keep
    // room CPU lean even on 8x10).
    static constexpr int kMaxArrivals = kMaxCones + 6;

    struct Arrival
    {
        protocodus::dsp::speakers::ConePath path;
        double pattern = 0.0;
        double near = 0.0;
        bool reflection = false;
    };

    void updateAmpFilters() noexcept;
    void updateToneFilters() noexcept;
    void updateSpeakerLoad() noexcept;
    void prepareRoom() noexcept;
    void applyMicChanges(const BassAmpSettings& prev) noexcept;
    double micSeparation() const noexcept;
    void aimMicrophone(int side) noexcept;
    void wakeMicrophone(int side) noexcept;
    double hearMicrophone(int side, double diffuse) noexcept;
    double stepPreampSample(double volts) noexcept;

    double hostRate = 48000.0;
    double ampRate = 96000.0;
    bool oversample2x = true;

    BassAmpSettings targetSettings {};
    BassAmpSettings activeSettings {};

    // Glitch-free bypass and mode/cab crossfades
    bool bypassed = true;
    double bypassMix = 0.0;
    double fade = 1.0;
    double fadeStep = 0.0;
    bool switching = false;
    int hold = 0;

    // Smoothed controls
    double gainSmooth = 0.5;
    double masterSmooth = 0.5;
    double roomSmooth = 0.25;
    double bassSmooth = 0.5;
    double middleSmooth = 0.5;
    double trebleSmooth = 0.5;
    double contourSmooth = 0.5;
    bool eqMoving = false;
    double controlStep = 0.0;
    double ampOutGain = 1.0;
    double chDriveBase = 1.0;
    double chDriveSpan = 2.8;
    double chAsym = 0.08;
    double chS2Drive = 0.9;
    double chSubShare = 0.0;
    double chLevel = 1.0;
    double chSagCoeffScale = 0.18;
    double sagEnv = 0.0;
    double sagAttack = 0.0;
    double sagRelease = 0.0;

    // Preamp & tone stack (at ampRate)
    Halfband2x halfband {};
    protocodus::dsp::filters::Biquad inputHpf {};
    protocodus::dsp::filters::Biquad subSplitLp {};
    protocodus::dsp::filters::Biquad preEmphasis {};
    protocodus::dsp::filters::Biquad bassFilter {};
    protocodus::dsp::filters::Biquad midFilter {};
    protocodus::dsp::filters::Biquad trebleFilter {};
    protocodus::dsp::filters::Biquad contourMid {};
    protocodus::dsp::filters::Biquad contourHigh {};
    protocodus::dsp::filters::Biquad dcBlock {};

    // Power-amp + electrical speaker load (at ampRate)
    protocodus::dsp::circuits::LinearCircuit<4, 3, 1, 1> speakerLoad {};
    int loadSourceResistanceIdx = -1;
    protocodus::dsp::speakers::LoudspeakerParts loadParts {};
    double loadVelocityPerVolt = 0.05;

    // Speaker cabinet & room (at hostRate)
    protocodus::dsp::speakers::Cone cone {};
    protocodus::dsp::speakers::ConePower frontPower {};
    protocodus::dsp::reverbs::DiffuseField roomField {};
    protocodus::dsp::microphones::Microphone mics[2] {};
    protocodus::dsp::speakers::ConePath directPath[2] {};
    Arrival arrivals[2][kMaxArrivals] {};
    int arrivalCount[2] {};
    double micMakeup[2] {1.0, 1.0};
    double micDiffuseShare[2] {1.0, 1.0};
    double micGain[2] {1.0, 0.0};
    double outputNormalize = 1.0;
};

} // namespace basstra
