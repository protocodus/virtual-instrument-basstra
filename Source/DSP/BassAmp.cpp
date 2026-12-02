#include "BassAmp.h"

#include "ProtocodusDSP/Math/Builtins.h"

namespace basstra
{
namespace
{
namespace math = protocodus::dsp::math;
namespace rigs = protocodus::dsp::rigs;

constexpr rigs::AmpStageConfig kStageConfig {
    0.72,  // ampVoltsPerInput (matches 6.60 V DI reference at -11 VU)
    0.270, // outputVoltsPerPascal (aligns Clean 115/810/410 & OD/Dist to DI -11 VU)
    true,  // useCabinetNormalization (1x15/8x10/4x10)
    0.0,   // warmSeconds (immediate fade-in from cold bypass)
    0.01,  // fadeSeconds (10 ms glitch-free bypass & mode crossfade)
    0.015  // controlSmoothSeconds (15 ms continuous pot & tone-stack slewing)
};

rigs::Amp toStageAmp(BassAmpModel m) noexcept
{
    switch (m)
    {
        case BassAmpModel::TubeStudio: return rigs::Amp::BassTubeStudio;
        case BassAmpModel::RockStack: return rigs::Amp::BassRockStack;
        case BassAmpModel::SolidPunch: return rigs::Amp::BassSolidPunch;
        default: return rigs::Amp::BassTubeStudio;
    }
}

BassAmpModel fromStageAmp(rigs::Amp a) noexcept
{
    switch (a)
    {
        case rigs::Amp::BassTubeStudio: return BassAmpModel::TubeStudio;
        case rigs::Amp::BassRockStack: return BassAmpModel::RockStack;
        case rigs::Amp::BassSolidPunch: return BassAmpModel::SolidPunch;
        default: return BassAmpModel::TubeStudio;
    }
}

rigs::Cabinet toStageCabinet(BassCabinetModel c) noexcept
{
    switch (c)
    {
        case BassCabinetModel::Cab115: return rigs::Cabinet::Bass115;
        case BassCabinetModel::Cab810: return rigs::Cabinet::Bass810;
        case BassCabinetModel::Cab410: return rigs::Cabinet::Bass410;
        default: return rigs::Cabinet::Bass115;
    }
}

BassCabinetModel fromStageCabinet(rigs::Cabinet c) noexcept
{
    switch (c)
    {
        case rigs::Cabinet::Bass115: return BassCabinetModel::Cab115;
        case rigs::Cabinet::Bass810: return BassCabinetModel::Cab810;
        case rigs::Cabinet::Bass410: return BassCabinetModel::Cab410;
        default: return BassCabinetModel::Cab115;
    }
}

rigs::AmpStageSettings toStageSettings(const BassAmpSettings& s) noexcept
{
    rigs::AmpStageSettings out {};
    out.on = s.on;
    out.amp = toStageAmp(s.model);
    out.cabinet = toStageCabinet(s.cabinet);
    const int ch = static_cast<int>(s.channel);
    out.controls.channel = ch >= 0 && ch <= 2 ? ch : 0;
    out.controls.gain = s.gain;
    out.controls.bass = s.bass;
    out.controls.middle = s.middle;
    out.controls.treble = s.treble;
    out.controls.presence = 0.5;
    out.controls.master = s.master;
    out.controls.contour = s.contour;
    out.room = math::IsFinite(s.room) ? math::Clamp(s.room, 0.0, 1.0) : 0.25;
    for (std::size_t side = 0; side < 2; ++side)
    {
        const auto& m = s.mics[side];
        out.mics[side] = {m.on, m.type, m.position, m.distance, m.angle, m.volume, m.pan, m.phaseInvert};
    }
    return out;
}

BassAmpSettings fromStageSettings(const rigs::AmpStageSettings& s) noexcept
{
    BassAmpSettings out {};
    out.on = s.on;
    out.model = fromStageAmp(s.amp);
    out.channel = static_cast<BassAmpChannel>(math::Clamp(s.controls.channel, 0, 2));
    out.cabinet = fromStageCabinet(s.cabinet);
    out.gain = s.controls.gain;
    out.bass = s.controls.bass;
    out.middle = s.controls.middle;
    out.treble = s.controls.treble;
    out.contour = s.controls.contour;
    out.master = s.controls.master;
    out.room = s.room;
    for (std::size_t side = 0; side < 2; ++side)
    {
        const auto& m = s.mics[side];
        out.mics[side] = {m.on, m.type, m.position, m.distance, m.angle, m.volume, m.pan, m.phaseInvert};
    }
    return out;
}

} // namespace

void BassAmp::prepare(double sampleRate) noexcept
{
    stage.Prepare(sampleRate, kStageConfig);
    stage.SetSettings(toStageSettings(currentSettings));
    currentSettings = fromStageSettings(stage.Settings());
}

void BassAmp::reset() noexcept
{
    stage.Reset();
}

void BassAmp::setSettings(const BassAmpSettings& s) noexcept
{
    stage.SetSettings(toStageSettings(s));
    currentSettings = fromStageSettings(stage.Settings());
}

void BassAmp::process(const float* in, float* left, float* right, int samples) noexcept
{
    stage.Process(in, left, right, samples);
}

} // namespace basstra
