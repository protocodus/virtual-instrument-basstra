#include "BassFx.h"

#include "ProtocodusDSP/Math/Builtins.h"
#include "ProtocodusDSP/Math/FastMath.h"

#include <cmath>

namespace basstra
{
namespace
{
namespace math = protocodus::dsp::math;
namespace filters = protocodus::dsp::filters;

template <typename T>
T clampVal(T x, T lo, T hi) noexcept
{
    return x < lo ? lo : (x > hi ? hi : x);
}

double cleanUnit(double x, double fallback) noexcept
{
    return math::IsFinite(x) ? clampVal(x, 0.0, 1.0) : fallback;
}

inline float flushDenormal(float x) noexcept
{
    return math::Abs(x) < 1.0e-24f ? 0.0f : x;
}

// 4-point cubic Lagrange / Catmull-Rom read from a power-of-two ring buffer.
inline float readDelayCubic(const float* buf, int writeIdx, int mask, double delaySamples) noexcept
{
    const int i0 = math::FloorToInt(delaySamples);
    const float t = static_cast<float>(delaySamples - static_cast<double>(i0));
    const float xm1 = buf[(writeIdx - i0 + 1) & mask];
    const float x0 = buf[(writeIdx - i0) & mask];
    const float x1 = buf[(writeIdx - i0 - 1) & mask];
    const float x2 = buf[(writeIdx - i0 - 2) & mask];
    const float c0 = x0;
    const float c1 = 0.5f * (x1 - xm1);
    const float c2 = xm1 - 2.5f * x0 + 2.0f * x1 - 0.5f * x2;
    const float c3 = 0.5f * (x2 - xm1) + 1.5f * (x0 - x1);
    return ((c3 * t + c2) * t + c1) * t + c0;
}
} // namespace

void BassFx::prepare(double rate) noexcept
{
    sampleRate = math::IsFinite(rate) && rate >= 8000.0 ? clampVal(rate, 8000.0, 768000.0) : 48000.0;
    wetStep = static_cast<float>(1.0 / (fadeSeconds * sampleRate));
    controlAlpha = static_cast<float>(1.0 - math::Exp(-1.0 / (0.008 * sampleRate)));

    optoAttackCoeff = static_cast<float>(1.0 - math::Exp(-1.0 / (0.012 * sampleRate)));
    optoFastRelCoeff = static_cast<float>(1.0 - math::Exp(-1.0 / (0.080 * sampleRate)));
    optoSlowRelCoeff = static_cast<float>(1.0 - math::Exp(-1.0 / (0.320 * sampleRate)));
    fetAttackCoeff = static_cast<float>(1.0 - math::Exp(-1.0 / (0.0012 * sampleRate)));
    fetRelCoeff = static_cast<float>(1.0 - math::Exp(-1.0 / (0.065 * sampleRate)));

    scHpfL = filters::Design(filters::Shape::HighPass, 85.0, 0.70710678, 0.0, sampleRate);
    scHpfR = scHpfL;
    xoLowL = filters::Design(filters::Shape::LowPass, 140.0, 0.70710678, 0.0, sampleRate);
    xoLowR = xoLowL;
    xoLow2L = xoLowL;
    xoLow2R = xoLowL;
    xoHighL = filters::Design(filters::Shape::HighPass, 140.0, 0.70710678, 0.0, sampleRate);
    xoHighR = xoHighL;
    xoHigh2L = xoHighL;
    xoHigh2R = xoHighL;
    chorusToneL = filters::Design(filters::Shape::LowPass, 5500.0, 0.70710678, 0.0, sampleRate);
    chorusToneR = chorusToneL;

    lfoStep = 0.55 / sampleRate; // 0.55 Hz smooth bass chorus
    reset();
    updateFilterCoefficients();
}

void BassFx::reset() noexcept
{
    scHpfL.Clear();
    scHpfR.Clear();
    hpfL.Clear();
    hpfR.Clear();
    subShelfL.Clear();
    subShelfR.Clear();
    mudBellL.Clear();
    mudBellR.Clear();
    xoLowL.Clear();
    xoLowR.Clear();
    xoLow2L.Clear();
    xoLow2R.Clear();
    xoHighL.Clear();
    xoHighR.Clear();
    xoHigh2L.Clear();
    xoHigh2R.Clear();
    chorusToneL.Clear();
    chorusToneR.Clear();
    delayL.fill(0.0f);
    delayR.fill(0.0f);
    delayWrite = 0;
    lfoPhase = 0.0;
    envFast = 0.0f;
    envSlow = 0.0f;
    wetMix = current.on ? 1.0f : 0.0f;
    compAmount = compTarget;
    fetBlend = fetTarget;
    chorusMix = chorusTarget;
    subEqPos = subEqTarget;
    coeffCountdown = 0;
}

void BassFx::setSettings(const BassFxSettings& s) noexcept
{
    current.on = s.on;
    current.comp = cleanUnit(s.comp, 0.0);
    current.compMode = s.compMode == BassCompMode::Fet ? BassCompMode::Fet : BassCompMode::Opto;
    current.chorus = cleanUnit(s.chorus, 0.0);
    current.subEq = cleanUnit(s.subEq, 0.5);

    wetTarget = current.on ? 1.0f : 0.0f;
    compTarget = static_cast<float>(current.comp);
    fetTarget = current.compMode == BassCompMode::Fet ? 1.0f : 0.0f;
    chorusTarget = static_cast<float>(current.chorus);
    subEqTarget = static_cast<float>(current.subEq);
    if (!current.on && wetMix == 0.0f)
    {
        compAmount = compTarget;
        fetBlend = fetTarget;
        chorusMix = chorusTarget;
        subEqPos = subEqTarget;
    }
}

void BassFx::updateFilterCoefficients() noexcept
{
    // Sub-safe EQ:
    // - Below 0.5: raises HPF from 28 Hz -> 52 Hz and cuts mud around 185 Hz (up to -4.5 dB).
    // - Above 0.5: keeps 28 Hz safety HPF, boosts 62 Hz warm sub peak/shelf (up to +4.5 dB),
    //   and gently scoops 220 Hz (-1.5 dB) for clear low-end punch.
    const double pos = static_cast<double>(subEqPos);
    const double hpfHz = pos < 0.5 ? 28.0 + (0.5 - pos) * 48.0 : 28.0;
    const double subDb = pos > 0.5 ? (pos - 0.5) * 9.0 : 0.0;
    const double mudDb = pos < 0.5 ? -(0.5 - pos) * 9.0 : -(pos - 0.5) * 3.0;
    hpfL = filters::Design(filters::Shape::HighPass, hpfHz, 0.70710678, 0.0, sampleRate);
    hpfR.b0 = hpfL.b0; hpfR.b1 = hpfL.b1; hpfR.b2 = hpfL.b2; hpfR.a1 = hpfL.a1; hpfR.a2 = hpfL.a2;

    subShelfL = filters::Design(filters::Shape::Peak, 62.0, 0.75, subDb, sampleRate);
    subShelfR.b0 = subShelfL.b0; subShelfR.b1 = subShelfL.b1; subShelfR.b2 = subShelfL.b2;
    subShelfR.a1 = subShelfL.a1; subShelfR.a2 = subShelfL.a2;

    mudBellL = filters::Design(filters::Shape::Peak, pos < 0.5 ? 185.0 : 220.0, 0.90, mudDb, sampleRate);
    mudBellR.b0 = mudBellL.b0; mudBellR.b1 = mudBellL.b1; mudBellR.b2 = mudBellL.b2;
    mudBellR.a1 = mudBellL.a1; mudBellR.a2 = mudBellL.a2;
}

void BassFx::process(float* left, float* right, int samples) noexcept
{
    if (left == nullptr || right == nullptr || samples <= 0)
        return;

    if (!current.on && wetMix == 0.0f)
    {
        for (int i = 0; i < samples; ++i)
        {
            if (!math::IsFinite(left[i]))
                left[i] = 0.0f;
            if (!math::IsFinite(right[i]))
                right[i] = 0.0f;
        }
        return;
    }

    const double baseDelaySamples = 0.0085 * sampleRate; // 8.5 ms center delay
    const double modDepthSamples = 0.0030 * sampleRate;  // +-3.0 ms sweep

    for (int i = 0; i < samples; ++i)
    {
        const float dryL = math::IsFinite(left[i]) ? clampVal(left[i], -16.0f, 16.0f) : 0.0f;
        const float dryR = math::IsFinite(right[i]) ? clampVal(right[i], -16.0f, 16.0f) : 0.0f;

        // Smooth bypass crossfade and parameter smoothing.
        if (wetMix < wetTarget)
            wetMix = math::Min(wetMix + wetStep, wetTarget);
        else if (wetMix > wetTarget)
            wetMix = math::Max(wetMix - wetStep, wetTarget);

        compAmount += controlAlpha * (compTarget - compAmount);
        fetBlend += controlAlpha * (fetTarget - fetBlend);
        chorusMix += controlAlpha * (chorusTarget - chorusMix);
        const float prevSubEq = subEqPos;
        subEqPos += controlAlpha * (subEqTarget - subEqPos);

        if (coeffCountdown-- <= 0)
        {
            coeffCountdown = 31;
            if (math::Abs(subEqPos - prevSubEq) > 1.0e-5f || math::Abs(subEqTarget - subEqPos) > 1.0e-5f)
                updateFilterCoefficients();
        }

        // 1. Sub-safe EQ (28 Hz safety HPF + sub/low-mid focus).
        double xL = mudBellL.Process(subShelfL.Process(hpfL.Process(static_cast<double>(dryL))));
        double xR = mudBellR.Process(subShelfR.Process(hpfR.Process(static_cast<double>(dryR))));

        // 2. Optical / FET bass compressor (stereo-linked sidechain).
        if (compAmount > 1.0e-4f)
        {
            const double scL = scHpfL.Process(xL);
            const double scR = scHpfR.Process(xR);
            const float det = math::Max(math::Abs(static_cast<float>(scL)),
                                        math::Abs(static_cast<float>(scR)));
            const float att = optoAttackCoeff + fetBlend * (fetAttackCoeff - optoAttackCoeff);
            const float relFast = optoFastRelCoeff + fetBlend * (fetRelCoeff - optoFastRelCoeff);
            const float relSlow = optoSlowRelCoeff + fetBlend * (fetRelCoeff - optoSlowRelCoeff);
            envFast = flushDenormal(envFast + (det > envFast ? att : relFast) * (det - envFast));
            envSlow = flushDenormal(envSlow + (det > envSlow ? att : relSlow) * (det - envSlow));
            const float env = 0.65f * envFast + 0.35f * envSlow;

            if (env > 1.0e-6f)
            {
                // Sidechain receives volts (BasstraPerformer::voltsAtFullScale = 4.498 V);
                // normalize to host full scale before threshold comparison.
                constexpr double kFullScaleVolts = 4.498;
                const double levelDb = math::GainToDecibels(static_cast<double>(env) / kFullScaleVolts);
                const double threshDb = -16.0 - 14.0 * static_cast<double>(compAmount);
                const double ratio = 2.5 + 3.5 * static_cast<double>(compAmount)
                                   + 2.5 * static_cast<double>(fetBlend * compAmount);
                constexpr double knee = 8.0;
                const double over = levelDb - threshDb;
                double grDb = 0.0;
                if (over > -0.5 * knee)
                {
                    const double slope = 1.0 - 1.0 / ratio;
                    if (over < 0.5 * knee)
                    {
                        const double u = over + 0.5 * knee;
                        grDb = slope * u * u / (2.0 * knee);
                    }
                    else
                    {
                        grDb = slope * over;
                    }
                }
                const double makeupDb = static_cast<double>(compAmount) * (3.0 + 1.5 * static_cast<double>(fetBlend));
                const double gain = math::DecibelsToGain(makeupDb - grDb);
                xL *= gain;
                xR *= gain;
            }
        }
        else
        {
            envFast = flushDenormal(envFast * 0.995f);
            envSlow = flushDenormal(envSlow * 0.995f);
        }

        // 3. Sub-safe stereo bass chorus (>140 Hz modulated, sub <=140 Hz strictly mono).
        const double lfoL = math::SinTurns(lfoPhase);
        const double lfoR = math::CosTurns(lfoPhase);
        lfoPhase += lfoStep;
        if (lfoPhase >= 1.0)
            lfoPhase -= 1.0;

        if (chorusMix > 1.0e-4f)
        {
            const double highL = xoHigh2L.Process(xoHighL.Process(xL));
            const double highR = xoHigh2R.Process(xoHighR.Process(xR));
            delayL[static_cast<std::size_t>(delayWrite)] = static_cast<float>(highL);
            delayR[static_cast<std::size_t>(delayWrite)] = static_cast<float>(highR);
            const double lowMono = 0.5 * (xoLow2L.Process(xoLowL.Process(xL))
                                        + xoLow2R.Process(xoLowR.Process(xR)));
            const double tapL = baseDelaySamples + modDepthSamples * static_cast<double>(chorusMix) * lfoL;
            const double tapR = baseDelaySamples - modDepthSamples * static_cast<double>(chorusMix) * lfoR;
            const double wetChorusL = chorusToneL.Process(
                static_cast<double>(readDelayCubic(delayL.data(), delayWrite, chorusDelayMask, tapL)));
            const double wetChorusR = chorusToneR.Process(
                static_cast<double>(readDelayCubic(delayR.data(), delayWrite, chorusDelayMask, tapR)));
            const double cMix = 0.42 * static_cast<double>(chorusMix);
            const double outHighL = (1.0 - 0.35 * cMix) * highL + cMix * wetChorusL;
            const double outHighR = (1.0 - 0.35 * cMix) * highR + cMix * wetChorusR;
            const double monoBlend = static_cast<double>(chorusMix);
            xL = (1.0 - monoBlend) * xL + monoBlend * (lowMono + outHighL);
            xR = (1.0 - monoBlend) * xR + monoBlend * (lowMono + outHighR);
        }
        else
        {
            delayL[static_cast<std::size_t>(delayWrite)] = 0.0f;
            delayR[static_cast<std::size_t>(delayWrite)] = 0.0f;
        }
        delayWrite = (delayWrite + 1) & chorusDelayMask;

        const float w = wetMix;
        const float outL = dryL + w * (static_cast<float>(xL) - dryL);
        const float outR = dryR + w * (static_cast<float>(xR) - dryR);
        left[i] = flushDenormal(outL);
        right[i] = flushDenormal(outR);
    }
}

} // namespace basstra
