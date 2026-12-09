#pragma once

#include "ProtocodusDSP/Circuits/StateSpaceCircuit.h"

namespace basstra
{

// The passive output network of a Precision bass: the split coil's induced
// voltage in, the voltage at the amplifier input out.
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
class BassCircuit
{
public:
    struct Controls
    {
        // Knob rotations, 0 (knob at 0) to 1 (knob at 10).
        double volume = 1.0;
        double tone = 1.0;

        bool operator==(const Controls& other) const noexcept
        {
            return volume == other.volume && tone == other.tone;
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

    void prepare(double sampleRate) noexcept;
    void setControls(const Controls& controls) noexcept;
    const Controls& controls() const noexcept { return current; }
    void reset() noexcept;

    // The coil's induced voltage at this sample; returns the amplifier input
    // voltage at the same instant.
    double process(double coil) noexcept;

    // Coil current, coil terminal voltage, tone capacitor voltage, jack.
    static constexpr int stateCount = 4;
    static constexpr int inputCount = 1;

private:
    void updateCoefficients() noexcept;

    double sampleRate = 48000.0;
    Controls current;
    protocodus::dsp::circuits::StateSpaceCircuit<stateCount, inputCount, 1> solver;
};

} // namespace basstra
