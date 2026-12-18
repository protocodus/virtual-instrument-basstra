#pragma once

#include "ProtocodusDSP/Rigs/AmpStage.h"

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

using BassMicPlacement = protocodus::dsp::rigs::MicPlacement;

struct BassAmpSettings
{
    bool on = false;
    bool cabinetOn = false;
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
    int oversampling = 1; // 1 = 1x (default), 2 = 2x, 4 = 4x
    std::array<BassMicPlacement, 2> mics {{
        {true, 5, 0.0, 0.03, 0.0, 1.0, 0.0, false},
        {false, 6, 0.04, 0.12, 0.0, 1.0, 0.0, false}
    }};

    protocodus::dsp::rigs::AmpOutputMixer mixer {};
    protocodus::dsp::rigs::ToneSettings inputEq {}, cabEq {};

    bool operator==(const BassAmpSettings& o) const noexcept
    {
        auto sameMic = [](const BassMicPlacement& a, const BassMicPlacement& b) noexcept {
            return a.on == b.on && a.type == b.type && a.position == b.position
                && a.distance == b.distance && a.angle == b.angle
                && a.volume == b.volume && a.pan == b.pan && a.phaseInvert == b.phaseInvert;
        };
        return on == o.on && cabinetOn == o.cabinetOn && model == o.model && channel == o.channel
            && cabinet == o.cabinet && gain == o.gain && bass == o.bass
            && middle == o.middle && treble == o.treble && contour == o.contour
            && master == o.master && room == o.room && oversampling == o.oversampling
            && sameMic(mics[0], o.mics[0]) && sameMic(mics[1], o.mics[1])
            && mixer == o.mixer && inputEq == o.inputEq && cabEq == o.cabEq;
    }
};

// Thin bass-settings wrapper over ProtocodusDSP::rigs::AmpStage: models
// TubeStudio/RockStack/SolidPunch heads, electro-mechanical loudspeaker
// loads, baffled 1x15 / 8x10 / 4x10 radiation, studio room, and stereo mics.
// Bypasses bit-exactly to mono-in/stereo-out when off.
class BassAmp
{
public:
    // Nominal input volts RMS from BasstraEngine (approx -11 VU at FS 4.498 V).
    static constexpr double kNominalInputVolts = 0.32;

    void prepare(double sampleRate) noexcept;
    void reset() noexcept;
    void setSettings(const BassAmpSettings& settings) noexcept;
    const BassAmpSettings& settings() const noexcept { return currentSettings; }

    void process(const float* in, float* left, float* right, int samples,
                     protocodus::dsp::rigs::AmpTaps taps = {}) noexcept;
    int delaySamples() const noexcept { return prepared ? stage.DelaySamples() : 0; }

private:
    protocodus::dsp::rigs::AmpStage stage {};
    BassAmpSettings currentSettings {};
    bool prepared = false;
};

} // namespace basstra
