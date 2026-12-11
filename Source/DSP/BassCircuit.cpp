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
    sanitized.bridgeVolume = sanitizeClamped(controls.bridgeVolume, 0.0, 1.0, 1.0);
    sanitized.bass = controls.bass == Bass::j ? Bass::j : Bass::p;
    if (sanitized == current)
        return;
    const bool switched = sanitized.bass != current.bass;
    current = sanitized;
    updateCoefficients();
    // The other bass's network holds no charge once it is picked up.
    if (switched)
        reset();
}

void BassCircuit::reset() noexcept
{
    solver.Reset();
    jazz.Reset();
}

void BassCircuit::updateCoefficients() noexcept
{
    if (current.bass == Bass::j)
    {
        updateJazzCoefficients();
        return;
    }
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

void BassCircuit::updateJazzCoefficients() noexcept
{
    // States: neck coil current 0 and terminal voltage 1, bridge coil
    // current 2 and terminal voltage 3, tone capacitor voltage 4, jack 5.
    // Each coil's hot lead is its Volume pot's wiper: the track below it runs
    // to ground, the track above it to the jack, where the two pots' upper
    // lugs join and the cable's capacitance holds the voltage. Currents are
    // carried times each coil's characteristic impedance, as the P's.
    constexpr int n = jStateCount;
    const double neckVolume = audioTaper(current.volume);
    const double bridgeVolume = audioTaper(current.bridgeVolume);
    const double neckTop = 1.0 / ((1.0 - neckVolume) * potOhms + potEndOhms);
    const double bridgeTop = 1.0 / ((1.0 - bridgeVolume) * potOhms + potEndOhms);
    const double neckLow = 1.0 / (neckVolume * potOhms + potEndOhms);
    const double bridgeLow = 1.0 / (bridgeVolume * potOhms + potEndOhms);
    const double toneConductance = 1.0 / (contactOhms + audioTaper(current.tone) * potOhms);
    const double jackToGround = 1.0 / ampInputOhms;

    double a[n * n] {};
    double b[n * jInputCount] {};
    const auto coil = [&](int i, int v, double ohms, double henries, double farads, double eddy,
                          double top, double low, int input) {
        const double z = math::Sqrt(henries / farads);
        a[i * n + i] = -ohms / henries;
        a[i * n + v] = -z / henries;
        a[v * n + i] = 1.0 / (z * farads);
        a[v * n + v] = -(1.0 / eddy + top + low) / farads;
        a[v * n + 5] = top / farads;
        b[i * jInputCount + input] = z / henries;
        // The jack takes the coil's current through the pot's upper track.
        a[5 * n + v] += top / cableFarads;
        a[5 * n + 5] -= top / cableFarads;
    };
    coil(0, 1, jNeckOhms, jNeckHenries, jNeckFarads, jNeckEddyOhms, neckTop, neckLow, 0);
    coil(2, 3, jBridgeOhms, jBridgeHenries, jBridgeFarads, jBridgeEddyOhms, bridgeTop, bridgeLow, 1);
    a[4 * n + 4] = -toneConductance / toneFarads;
    a[4 * n + 5] = toneConductance / toneFarads;
    a[5 * n + 4] += toneConductance / cableFarads;
    a[5 * n + 5] -= (toneConductance + jackToGround) / cableFarads;

    if (!jazz.Discretize(sampleRate, a, b, n, jInputCount, 1))
        return;
    const double c[n] = {0.0, 0.0, 0.0, 0.0, 0.0, 1.0};
    jazz.SetOutputMatrices(c, nullptr);
}

double BassCircuit::process(double coil, double bridgeCoil) noexcept
{
    if (current.bass == Bass::j)
    {
        const double in[jInputCount] = {math::IsFinite(coil) ? coil : 0.0,
                                        math::IsFinite(bridgeCoil) ? bridgeCoil : 0.0};
        double out = 0.0;
        jazz.Process(in, &out);
        return out;
    }
    return solver.Process(math::IsFinite(coil) ? coil : 0.0);
}

} // namespace basstra
