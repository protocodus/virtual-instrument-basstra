#include "BassCircuit.h"

#include "ProtocodusDSP/Circuits/LinearCircuit.h"
#include "ProtocodusDSP/Circuits/StateSpaceCircuit.h"
#include "ProtocodusDSP/Math/Builtins.h"

namespace basstra
{
namespace
{
namespace math = protocodus::dsp::math;
namespace circuits = protocodus::dsp::circuits;

// The augmented system [x; u; du] that integrates a linearly interpolated
// input exactly: its exponential over one sample carries phi and both input
// matrices.
constexpr int augmentedSize
    = BassCircuit::stateCount + 2 * BassCircuit::inputCount;
using Matrix = std::array<double, augmentedSize * augmentedSize>;

constexpr int n = augmentedSize;

} // namespace

double BassCircuit::audioTaper(double rotation) noexcept
{
    return protocodus::dsp::circuits::TaperFraction(protocodus::dsp::circuits::Taper::Audio, rotation);
}

void BassCircuit::prepare(double sampleRate) noexcept
{
    samplePeriod = 1.0 / sampleRate;
    updateCoefficients();
    reset();
}

void BassCircuit::setControls(const Controls& controls) noexcept
{
    if (controls == current)
        return;
    current = controls;
    updateCoefficients();
}

void BassCircuit::reset() noexcept
{
    state.fill(0.0);
    lastInput = 0.0;
    idle = true;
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

    double a[stateCount][stateCount] {};
    // A branch of conductance g from node X into a capacitor C.
    const auto feedFromX = [&](int row, double g, double c) {
        for (int j = 0; j < stateCount; ++j)
            a[row][j] += g * nodeX[j] / c;
        a[row][row] -= g / c;
    };
    const double coilImpedance = math::Sqrt(coilHenries / coilFarads);
    a[0][0] = -coilOhms / coilHenries;
    a[0][1] = -coilImpedance / coilHenries;
    a[1][0] = 1.0 / (coilImpedance * coilFarads);
    a[1][1] -= 1.0 / (eddyOhms * coilFarads);
    feedFromX(1, coilConductance, coilFarads);
    feedFromX(2, toneConductance, toneFarads);
    feedFromX(3, topConductance, cableFarads);
    a[3][3] -= groundConductance / cableFarads;

    Matrix augmented {};
    const double h = samplePeriod;
    for (int row = 0; row < stateCount; ++row)
        for (int column = 0; column < stateCount; ++column)
            augmented[row * n + column] = a[row][column] * h;
    augmented[0 * n + stateCount] = h * coilImpedance / coilHenries;
    augmented[stateCount * n + stateCount + inputCount] = 1.0;

    Matrix e {};
    circuits::MatrixExpPade13<augmentedSize> pade;
    if (!pade.Compute(augmented.data(), e.data()))
        return;
    for (int row = 0; row < stateCount; ++row)
    {
        for (int column = 0; column < stateCount; ++column)
            phi[static_cast<size_t>(row * stateCount + column)] = e[row * n + column];
        const double level = e[row * n + stateCount];
        const double ramp = e[row * n + stateCount + inputCount];
        previousInput[static_cast<size_t>(row)] = level - ramp;
        currentInput[static_cast<size_t>(row)] = ramp;
    }
}

double BassCircuit::process(double coil) noexcept
{
    if (idle && coil == 0.0)
        return 0.0;
    std::array<double, stateCount> next {};
    bool zeroAll = coil == 0.0;
    for (int row = 0; row < stateCount; ++row)
    {
        double sum = 0.0;
        for (int column = 0; column < stateCount; ++column)
            sum += phi[static_cast<size_t>(row * stateCount + column)] * state[static_cast<size_t>(column)];
        sum += previousInput[static_cast<size_t>(row)] * lastInput
            + currentInput[static_cast<size_t>(row)] * coil;
        // A rung-down network reaches exactly zero, so it can rest.
        next[static_cast<size_t>(row)] = math::Abs(sum) < 1e-30 ? 0.0 : sum;
        zeroAll = zeroAll && next[static_cast<size_t>(row)] == 0.0;
    }
    state = next;
    lastInput = coil;
    idle = zeroAll;
    return state[3];
}

} // namespace basstra
