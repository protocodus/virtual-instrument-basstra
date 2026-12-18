#include "BassCircuit.h"

#include "ProtocodusDSP/Circuits/LinearCircuit.h"
#include "ProtocodusDSP/Math/Builtins.h"

namespace basstra
{
namespace
{
namespace math = protocodus::dsp::math;
namespace circuits = protocodus::dsp::circuits;
using PrecisionNetwork = circuits::SwitchBusPickupNetwork<BassCircuit::inputCount, 1>;
using JazzNetwork = circuits::DualVolumePickupNetwork;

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

circuits::PickupNetworkLoad bassLoad() noexcept
{
    using C = BassCircuit;
    circuits::PickupNetworkLoad load;
    load.potOhms = C::potOhms;
    load.toneFarads = C::toneFarads;
    load.cableFarads = C::cableFarads;
    load.ampInputOhms = C::ampInputOhms;
    load.contactOhms = C::contactOhms;
    load.potEndOhms = C::potEndOhms;
    load.volumeTaper = circuits::Taper::Audio;
    load.toneTaper = circuits::Taper::Audio;
    return load;
}

PrecisionNetwork::Configuration buildPrecisionConfig(const BassCircuit::Controls& controls) noexcept
{
    using C = BassCircuit;
    PrecisionNetwork::Configuration config;
    config.coils = {circuits::CoilSpec {C::coilOhms, C::coilHenries, C::coilFarads, C::eddyOhms}};
    config.coilConnected = {true};
    config.toneRotation = {controls.tone};
    config.toneConnected = {true};
    config.volumeRotation = controls.volume;
    config.load = bassLoad();
    return config;
}

JazzNetwork::Configuration buildJazzConfig(const BassCircuit::Controls& controls) noexcept
{
    using C = BassCircuit;
    JazzNetwork::Configuration config;
    config.neckCoil = {C::jNeckOhms, C::jNeckHenries, C::jNeckFarads, C::jNeckEddyOhms};
    config.bridgeCoil = {C::jBridgeOhms, C::jBridgeHenries, C::jBridgeFarads, C::jBridgeEddyOhms};
    config.neckVolume = controls.volume;
    config.bridgeVolume = controls.bridgeVolume;
    config.toneRotation = controls.tone;
    config.load = bassLoad();
    return config;
}

BassCircuit::Controls normalizeEffectiveControls(const BassCircuit::Controls& c) noexcept
{
    BassCircuit::Controls out = c;
    if (out.bass == BassCircuit::Bass::p)
        out.bridgeVolume = 1.0;
    return out;
}

} // namespace

bool BassCircuit::sameEffectiveControls(const Controls& a, const Controls& b) noexcept
{
    return normalizeEffectiveControls(a) == normalizeEffectiveControls(b);
}

double BassCircuit::audioTaper(double rotation) noexcept
{
    return circuits::TaperFraction(circuits::Taper::Audio, rotation);
}

void BassCircuit::prepare(double rate) noexcept
{
    sampleRate = sanitizeSampleRate(rate);
    prepared = true;
    precision.SetContractiveBalanced(true);
    jazz.SetContractiveBalanced(true);
    precision.Prepare(sampleRate, buildPrecisionConfig(current));
    jazz.Prepare(sampleRate, buildJazzConfig(current));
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
    const bool effectiveChanged = !sameEffectiveControls(sanitized, current);
    current = sanitized;
    if (prepared && effectiveChanged)
        updateCoefficients();
    // The other bass's network holds no charge once it is picked up.
    if (prepared && switched)
        reset();
}

void BassCircuit::reset() noexcept
{
    precision.Reset();
    jazz.Reset();
}

void BassCircuit::updateCoefficients() noexcept
{
    if (current.bass == Bass::j)
    {
        updateJazzCoefficients();
        return;
    }
    precision.Configure(buildPrecisionConfig(current));
}

void BassCircuit::updateJazzCoefficients() noexcept
{
    jazz.Configure(buildJazzConfig(current));
}

double BassCircuit::process(double coil, double bridgeCoil) noexcept
{
    if (current.bass == Bass::j)
        return jazz.Process(coil, bridgeCoil);
    const double in[inputCount] = {coil};
    return precision.Process(in);
}

} // namespace basstra
