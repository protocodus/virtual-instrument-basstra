#include "BassCircuit.h"

#include "ProtocodusDSP/Circuits/LinearCircuit.h"
#include "ProtocodusDSP/Math/Builtins.h"

namespace basstra
{
namespace
{
namespace math = protocodus::dsp::math;

double sanitizeClamped(double value, double low, double high, double fallback) noexcept
{
    return math::IsFinite(value) ? math::Clamp(value, low, high) : fallback;
}

// Clamp host/oversampled rates to a finite physical safety envelope (8 kHz to
// 1.536 MHz, falling back to 44.1 kHz if non-finite or non-positive).
double sanitizeSampleRate(double rate) noexcept
{
    if (!math::IsFinite(rate) || rate <= 0.0)
        return 44100.0;
    return math::Clamp(rate, 8000.0, 1536000.0);
}

} // namespace

double BassCircuit::audioTaper(double rotation) noexcept
{
    return protocodus::dsp::circuits::TaperFraction(protocodus::dsp::circuits::Taper::Audio, rotation);
}

void BassCircuit::prepare(double rate) noexcept
{
    sampleRate = sanitizeSampleRate(rate);
    updateCoefficients();
    reset();
}

void BassCircuit::setControls(const Controls& controls) noexcept
{
    Controls sanitized = controls;
    sanitized.volume = sanitizeClamped(controls.volume, 0.0, 1.0, 1.0);
    sanitized.tone = sanitizeClamped(controls.tone, 0.0, 1.0, 1.0);
    if (sanitized == current)
        return;
    current = sanitized;
    updateCoefficients();
}

void BassCircuit::reset() noexcept
{
    solver.Reset();
}

void BassCircuit::updateCoefficients() noexcept
{
    // States: coil current 0, coil terminal voltage 1, tone capacitor
    // voltage 2, jack voltage 3. Node X has no capacitance of its own; its
    // voltage is the conductance-weighted mean of the nodes joined to it. The
    // current is carried times the coil's characteristic impedance,
    // sqrt(L / C), so it is volts like the other states and the matrix keeps
    // its exponential accurate.
    const double volume = audioTaper(current.volume);
    const double coilConductance = 1.0 / contactOhms;
    const double toneConductance = 1.0 / (contactOhms + audioTaper(current.tone) * potOhms);
    const double topConductance = 1.0 / ((1.0 - volume) * potOhms + potEndOhms);
    const double groundConductance = 1.0 / (volume * potOhms + potEndOhms) + 1.0 / ampInputOhms;

    const double total = coilConductance + toneConductance + topConductance;
    // Node X voltage as weights over the state vector.
    double nodeX[stateCount] {};
    nodeX[1] = coilConductance / total;
    nodeX[2] = toneConductance / total;
    nodeX[3] = topConductance / total;

    double a[stateCount * stateCount] {};
    // A branch of conductance g from node X into a capacitor C.
    const auto feedFromX = [&](int row, double g, double c) {
        for (int j = 0; j < stateCount; ++j)
            a[row * stateCount + j] += g * nodeX[j] / c;
        a[row * stateCount + row] -= g / c;
    };
    const double coilImpedance = math::Sqrt(coilHenries / coilFarads);
    a[0 * stateCount + 0] = -coilOhms / coilHenries;
    a[0 * stateCount + 1] = -coilImpedance / coilHenries;
    a[1 * stateCount + 0] = 1.0 / (coilImpedance * coilFarads);
    a[1 * stateCount + 1] -= 1.0 / (eddyOhms * coilFarads);
    feedFromX(1, coilConductance, coilFarads);
    feedFromX(2, toneConductance, toneFarads);
    feedFromX(3, topConductance, cableFarads);
    a[3 * stateCount + 3] -= groundConductance / cableFarads;

    const double b[stateCount] = {coilImpedance / coilHenries, 0.0, 0.0, 0.0};
    if (!solver.Discretize(sampleRate, a, b, stateCount, inputCount, 1))
        return;

    const double c[stateCount] = {0.0, 0.0, 0.0, 1.0};
    solver.SetOutputMatrices(c, nullptr);
}

double BassCircuit::process(double coil) noexcept
{
    return solver.Process(math::IsFinite(coil) ? coil : 0.0);
}

} // namespace basstra
