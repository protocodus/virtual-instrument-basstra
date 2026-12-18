#pragma once

#include "ProtocodusDSP/Circuits/PickupNetwork.h"

namespace basstra
{

// The passive output network of a Precision bass (P) or a Jazz bass (J): the
// coils' induced voltages in, the voltage at the amplifier input out.
//
// Wiring: the coil's two halves, one under the E and A strings and one under
// the D and G, are in series (the engine sums what each reads of its own two
// strings), and the pair drives node X, the top of the Volume pot, with the
// Tone pot and its capacitor from X to ground. The Volume wiper drives the
// jack, the cable and the amp input. The coil is its induced voltage in
// series with its resistance and inductance, with its winding capacitance and
// its loss across the terminals.
//
// The network is discretised exactly for an input that is linear between
// samples (ramp invariance): no frequency warping, and the very fast modes
// the near-zero contact and pot-end resistances create decay at once instead
// of ringing at Nyquist as they would under the bilinear transform.
//
// The J (Fender's 1960s wiring, StewMac's "Wiring for Jazz Bass"): two
// single coils, one near the neck and one near the bridge, each coil's hot
// lead on its Volume pot's wiper, the pots' upper lugs joined at the jack
// with one master Tone. Turning a Volume down loads its coil toward ground
// and puts the pot's track between the jack and that ground, so at 0 that
// coil is silent and the other still sounds, loaded by 250 kOhm more: the
// J's well-known interaction, and how its players solo a coil. The bridge
// coil is reverse wound with its magnets reversed, so the strings' signals
// add and hum cancels with both up.
class BassCircuit
{
public:
    enum class Bass
    {
        p, // a Precision: the split coil
        j  // a Jazz: neck and bridge single coils
    };

    struct Controls
    {
        // Knob rotations, 0 (knob at 0) to 1 (knob at 10). On the J, volume
        // is the neck coil's Volume and bridgeVolume the bridge coil's; the
        // P has no bridge coil and ignores it.
        double volume = 1.0;
        double tone = 1.0;
        double bridgeVolume = 1.0;
        // Last, so the knobs keep their places in brace lists.
        Bass bass = Bass::p;

        bool operator==(const Controls& other) const noexcept
        {
            return bass == other.bass && volume == other.volume && tone == other.tone
                && bridgeVolume == other.bridgeVolume;
        }
    };

    // Fender's Pure Vintage '62 Precision Bass pickup, both halves together:
    // 10.5 kOhm and 5.9 H, Alnico 5, enamel wire (Fender product listing
    // 0992046000).
    static constexpr double coilOhms = 10500.0;
    static constexpr double coilHenries = 5.9;
    // Winding capacitance and loss, sibling evidence: no one has published a
    // Precision coil's. Each half is wound much as a Jazz coil is (a Jazz
    // reissue's measure 7.3 and 7.5 kOhm and 3.0 and 3.1 H against these
    // halves' 5.25 kOhm and about 3 H), and the UIUC Physics 406 lab measured
    // Fender's '62 reissue Jazz coils at 86 and 76 pF, their impedance peaking
    // at 0.73 and 0.79 MOhm at 6.7 kHz (Errede, "Guitar_Bass_Pickup_Data").
    // Two such halves in series halve the capacitance and double the loss
    // across them: 40 pF, which with 5.9 H puts the unloaded resonance at
    // 10.3 kHz, and 1.5 MOhm (README, Known gaps).
    // Winding capacitance and eddy/core loss: coilFarads from two halves in
    // series (~40 pF); eddyOhms = 380 kOhm models real split-coil pole-piece
    // eddy damping, softening the 2.0-2.9 kHz resonant peak to ~+0.5 dB.
    static constexpr double coilFarads = 40e-12;
    static constexpr double eddyOhms = 380e3;
    // 250 kOhm audio-taper Volume and Tone, Fender's values for the Precision.
    // The tone capacitor is an estimate: Fender's current Precisions list
    // 0.047 uF and older ones are reported at 0.05 and 0.1 uF; the middle of
    // those (README, Known gaps).
    static constexpr double potOhms = 250e3;
    static constexpr double toneFarads = 0.047e-6;
    // Studio instrument cable (~6.8 m at ~100 pF/m, inside Lemme's 300-1000 pF
    // range): places the -3 dB roll-off near 3.13 kHz while keeping 40 Hz-2 kHz
    // flat within 0.7 dB.
    static constexpr double cableFarads = 680e-12;
    // The J's coils: Fender's Pure Vintage '62 Jazz Bass set (product
    // listing 0992123000), Alnico 2, Formvar wire, fiber bobbins, flush poles.
    // The neck: 7.25 kOhm and 3.2 H; the bridge: 7.5 kOhm and 3.35 H.
    static constexpr double jNeckOhms = 7250.0;
    static constexpr double jNeckHenries = 3.2;
    static constexpr double jBridgeOhms = 7500.0;
    static constexpr double jBridgeHenries = 3.35;
    // Winding capacitance and loss: the UIUC Physics 406 lab's '62 reissue
    // Jazz coils (Errede, "Guitar_Bass_Pickup_Data"), neck 86 pF and bridge
    // 76 pF, their unloaded impedance peaking at 0.73 and 0.79 MOhm. With the
    // listed coils those peaks leave a parallel loss of 0.85 and 0.91 MOhm
    // (the peak is the loss in parallel with L / (R C), 5.1 and 5.9 MOhm). His
    // coils read 3.0 and 3.1 H and peaked at 6.7 kHz, which his meter's own
    // capacitance must have lowered; the values are taken as reported, an
    // estimate (README, Known gaps).
    static constexpr double jNeckFarads = 86e-12;
    static constexpr double jBridgeFarads = 76e-12;
    static constexpr double jNeckEddyOhms = 0.85e6;
    static constexpr double jBridgeEddyOhms = 0.91e6;
    // Fender's Jazz bass: 250 kOhm audio-taper Volumes and Tone and a
    // 0.047 uF tone capacitor, the P's values (estimate, as the P's).
    // The standard instrument-amplifier input.
    static constexpr double ampInputOhms = 1e6;
    // Numerical conventions, not voicing: a closed contact and each end of a
    // pot track keep 1 Ohm, so the network keeps one shape at every knob
    // setting.
    static constexpr double contactOhms = 1.0;
    static constexpr double potEndOhms = 1.0;

    // Fraction of the track below the wiper at a knob rotation: the usual
    // audio ("A") taper, 10 % of the track at half rotation, as the
    // exponential law (81^r - 1) / 80 through both ends and that point. Real
    // carbon tracks approximate it in two or three linear segments.
    static double audioTaper(double rotation) noexcept;

    static bool sameEffectiveControls(const Controls& a, const Controls& b) noexcept;

    void prepare(double sampleRate) noexcept;
    void setControls(const Controls& controls) noexcept;
    const Controls& controls() const noexcept { return current; }
    void reset() noexcept;

    // The coils' induced voltages at this sample (the P reads only the
    // first, its split coil; the J the neck then the bridge); returns the
    // amplifier input voltage at the same instant.
    double process(double coil, double bridgeCoil = 0.0) noexcept;

    // P: coil current, coil terminal voltage, tone capacitor voltage, jack.
    static constexpr int stateCount = 4;
    static constexpr int inputCount = 1;
    // J: each coil's current and terminal voltage, neck then bridge, the
    // tone capacitor's voltage and the jack's.
    static constexpr int jStateCount = 6;
    static constexpr int jInputCount = 2;

    bool isContractiveBalanced() const noexcept
    {
        return current.bass == Bass::j ? jazz.IsContractiveBalanced()
                                       : precision.IsContractiveBalanced();
    }
    const protocodus::dsp::math::ContractiveBalanceReport& contractiveReport() const noexcept
    {
        return current.bass == Bass::j ? jazz.ContractiveReport()
                                       : precision.ContractiveReport();
    }
    const protocodus::dsp::circuits::SwitchBusPickupNetwork<inputCount, 1>& precisionNetwork() const noexcept
    {
        return precision;
    }
    const protocodus::dsp::circuits::DualVolumePickupNetwork& jazzNetwork() const noexcept
    {
        return jazz;
    }

private:
    void updateCoefficients() noexcept;
    void updateJazzCoefficients() noexcept;

    double sampleRate = 48000.0;
    bool prepared = false;
    Controls current;
    protocodus::dsp::circuits::SwitchBusPickupNetwork<inputCount, 1> precision;
    protocodus::dsp::circuits::DualVolumePickupNetwork jazz;
};

} // namespace basstra
