#pragma once

#include "ProtocodusDSP/Filters/Biquad.h"

#include <array>

namespace basstra
{

enum class BassCompMode : int
{
    Opto = 0, // Smooth optical program-dependent bass leveling
    Fet = 1   // Fast punchy FET peak/transient control
};

// Post-amp / post-DI bass effects chain: stereo-linked optical/FET bass
// compression, phase-coherent sub-safe EQ, and sub-safe stereo bass chorus
// (>125 Hz modulated, sub-bass strictly mono and unmodulated).
//
// When `on == false` (default), once any active fade settles the chain is a
// bit-exact passthrough costing zero CPU. All parameters are smoothed cleanly
// with zero allocations or locks on the audio thread.
struct BassFxSettings
{
    bool on = false;
    double comp = 0.0;                  // 0..1 optical/FET compression amount
    BassCompMode compMode = BassCompMode::Opto;
    double chorus = 0.0;                // 0..1 sub-safe stereo bass chorus (>125 Hz)
    double subEq = 0.5;                 // 0..1 sub-safe EQ (0.5 = neutral)

    bool operator==(const BassFxSettings& o) const noexcept
    {
        return on == o.on && comp == o.comp && compMode == o.compMode
            && chorus == o.chorus && subEq == o.subEq;
    }
};

class BassFx
{
public:
    void prepare(double sampleRate) noexcept;
    void reset() noexcept;
    void setSettings(const BassFxSettings& settings) noexcept;
    const BassFxSettings& settings() const noexcept { return current; }

    // Processes `samples` frames in place; sanitizes non-finite inputs to 0.
    void process(float* left, float* right, int samples) noexcept;
    bool engaged() const noexcept { return current.on || wetMix > 0.0f; }

private:
    static constexpr int chorusDelaySize = 2048; // covers up to 192 kHz (>10 ms)
    static constexpr int chorusDelayMask = chorusDelaySize - 1;
    static constexpr double fadeSeconds = 0.010;

    void updateFilterCoefficients() noexcept;

    BassFxSettings current {};
    double sampleRate = 48000.0;

    // Smoothed controls.
    float wetMix = 0.0f;
    float wetTarget = 0.0f;
    float wetStep = 0.0f;
    float compAmount = 0.0f;
    float compTarget = 0.0f;
    float fetBlend = 0.0f;
    float fetTarget = 0.0f;
    float chorusMix = 0.0f;
    float chorusTarget = 0.0f;
    float subEqPos = 0.5f;
    float subEqTarget = 0.5f;
    float controlAlpha = 0.01f;
    int coeffCountdown = 0;

    // Compressor state (stereo-linked, sidechain HPF at ~80 Hz).
    protocodus::dsp::filters::Biquad scHpfL {};
    protocodus::dsp::filters::Biquad scHpfR {};
    float envFast = 0.0f;
    float envSlow = 0.0f;
    float optoAttackCoeff = 0.01f;
    float optoFastRelCoeff = 0.002f;
    float optoSlowRelCoeff = 0.0005f;
    float fetAttackCoeff = 0.05f;
    float fetRelCoeff = 0.004f;

    // Sub-safe EQ (28 Hz safety HPF + sub/mud shaping).
    protocodus::dsp::filters::Biquad hpfL {}, hpfR {};
    protocodus::dsp::filters::Biquad subShelfL {}, subShelfR {};
    protocodus::dsp::filters::Biquad mudBellL {}, mudBellR {};

    // Sub-safe stereo chorus (140 Hz Linkwitz-Riley 4th-order split; >140 Hz modulated).
    protocodus::dsp::filters::Biquad xoLowL {}, xoLowR {}, xoLow2L {}, xoLow2R {};
    protocodus::dsp::filters::Biquad xoHighL {}, xoHighR {}, xoHigh2L {}, xoHigh2R {};
    protocodus::dsp::filters::Biquad chorusToneL {}, chorusToneR {};
    std::array<float, chorusDelaySize> delayL {};
    std::array<float, chorusDelaySize> delayR {};
    int delayWrite = 0;
    double lfoPhase = 0.0;
    double lfoStep = 0.0;
};

} // namespace basstra
