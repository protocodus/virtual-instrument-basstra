// The P bass's passive circuit against independent circuit math. The
// expected response is the analog network solved by complex impedances (the
// coil as a Thevenin source, node X by Millman's theorem, the Volume pot as a
// loaded divider), not by the engine's state-space form. Ramp invariance
// makes the discrete response the analog response seen through the
// linear-interpolation kernel, summed over its spectral images:
//
//   H(e^jwT) = sum_k Ha(j(w + k ws)) sinc^2((w + k ws) T / 2).
#include "DSP/BassCircuit.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <limits>
#include <vector>

namespace
{
using basstra::BassCircuit;
using Complex = std::complex<double>;

int failures = 0;

void check(bool condition, const char* what)
{
    if (!condition)
    {
        ++failures;
        std::printf("FAIL: %s\n", what);
    }
}

constexpr double pi = 3.14159265358979323846;

// Analog transfer from the coil's induced voltage to the jack, with the
// contact and pot-end resistances given explicitly so the ideal 0 Ohm network
// can be compared.
Complex analogResponse(const BassCircuit::Controls& controls, Complex s,
                       double contactOhms = BassCircuit::contactOhms,
                       double potEndOhms = BassCircuit::potEndOhms)
{
    const double volume = BassCircuit::audioTaper(controls.volume);
    const double top = (1.0 - volume) * BassCircuit::potOhms + potEndOhms;
    const double bottom = volume * BassCircuit::potOhms + potEndOhms;
    const Complex jack = 1.0
        / (s * BassCircuit::cableFarads + 1.0 / bottom + 1.0 / BassCircuit::ampInputOhms);

    const Complex coilSeries = BassCircuit::coilOhms + s * BassCircuit::coilHenries;
    const Complex winding = 1.0 / (s * BassCircuit::coilFarads + 1.0 / BassCircuit::eddyOhms);
    const Complex theveninImpedance = coilSeries * winding / (coilSeries + winding);
    const Complex theveninGain = winding / (coilSeries + winding);
    const Complex branch = 1.0 / (theveninImpedance + contactOhms);
    const Complex tone = 1.0
        / (contactOhms + BassCircuit::audioTaper(controls.tone) * BassCircuit::potOhms
           + 1.0 / (s * BassCircuit::toneFarads));
    // Millman: node X = source admittance * source over all admittances.
    const Complex nodeX = branch * theveninGain / (branch + tone + 1.0 / (top + jack));
    return nodeX * jack / (top + jack);
}

Complex expectedDiscrete(const BassCircuit::Controls& controls, double frequency,
                         double sampleRate)
{
    const double omega = 2.0 * pi * frequency;
    const double omegaS = 2.0 * pi * sampleRate;
    Complex sum = 0.0;
    for (int k = -400; k <= 400; ++k)
    {
        const double w = omega + k * omegaS;
        const double x = w / (2.0 * sampleRate);
        const double kernel = std::sin(x) / x;
        sum += analogResponse(controls, Complex(0.0, w)) * kernel * kernel;
    }
    return sum;
}

std::vector<double> impulseResponse(const BassCircuit::Controls& controls, double sampleRate,
                                    int length)
{
    BassCircuit circuit;
    circuit.setControls(controls);
    circuit.prepare(sampleRate);
    std::vector<double> response(static_cast<size_t>(length));
    for (int i = 0; i < length; ++i)
        response[static_cast<size_t>(i)] = circuit.process(i == 0 ? 1.0 : 0.0);
    return response;
}

Complex dtft(const std::vector<double>& x, double frequency, double sampleRate)
{
    Complex sum = 0.0;
    const double step = -2.0 * pi * frequency / sampleRate;
    for (size_t i = 0; i < x.size(); ++i)
        sum += x[i] * std::polar(1.0, step * static_cast<double>(i));
    return sum;
}

// The J's network by nodal analysis: the neck and bridge coils' terminals
// (each a Volume pot's wiper) and the jack, three complex node equations
// solved by Cramer's rule. `coil` picks which coil's induced voltage drives
// it (0 the neck, 1 the bridge); the other coil's is 0.
Complex analogJazz(const BassCircuit::Controls& controls, Complex s, int coil)
{
    const double rotations[2] = {controls.volume, controls.bridgeVolume};
    const double ohms[2] = {BassCircuit::jNeckOhms, BassCircuit::jBridgeOhms};
    const double henries[2] = {BassCircuit::jNeckHenries, BassCircuit::jBridgeHenries};
    const double farads[2] = {BassCircuit::jNeckFarads, BassCircuit::jBridgeFarads};
    const double eddies[2] = {BassCircuit::jNeckEddyOhms, BassCircuit::jBridgeEddyOhms};
    Complex y[2], g[2], top[2], low[2];
    for (int i = 0; i < 2; ++i)
    {
        const double v = BassCircuit::audioTaper(rotations[i]);
        top[i] = 1.0 / ((1.0 - v) * BassCircuit::potOhms + BassCircuit::potEndOhms);
        low[i] = 1.0 / (v * BassCircuit::potOhms + BassCircuit::potEndOhms);
        const Complex series = ohms[i] + s * henries[i];
        const Complex winding = 1.0 / (s * farads[i] + 1.0 / eddies[i]);
        y[i] = (series + winding) / (series * winding); // Thevenin admittance
        g[i] = winding / (series + winding);            // Thevenin gain
    }
    const Complex tone = 1.0
        / (BassCircuit::contactOhms + BassCircuit::audioTaper(controls.tone) * BassCircuit::potOhms
           + 1.0 / (s * BassCircuit::toneFarads));
    const Complex jackSelf = top[0] + top[1] + tone + s * BassCircuit::cableFarads
        + 1.0 / BassCircuit::ampInputOhms;
    // [a0 0 -t0; 0 a1 -t1; -t0 -t1 jackSelf] [n0 n1 j] = [y0 g0 e0, y1 g1 e1, 0]
    const Complex a0 = y[0] + low[0] + top[0], a1 = y[1] + low[1] + top[1];
    const Complex b0 = coil == 0 ? y[0] * g[0] : 0.0, b1 = coil == 1 ? y[1] * g[1] : 0.0;
    const Complex det = a0 * (a1 * jackSelf - top[1] * top[1]) - top[0] * (top[0] * a1);
    const Complex num = a0 * (a1 * 0.0 + top[1] * b1) + top[0] * (b0 * a1);
    return num / det;
}

Complex expectedJazz(const BassCircuit::Controls& controls, double frequency, double sampleRate,
                     int coil)
{
    const double omega = 2.0 * pi * frequency;
    const double omegaS = 2.0 * pi * sampleRate;
    Complex sum = 0.0;
    for (int k = -400; k <= 400; ++k)
    {
        const double w = omega + k * omegaS;
        const double x = w / (2.0 * sampleRate);
        const double kernel = std::sin(x) / x;
        sum += analogJazz(controls, Complex(0.0, w), coil) * kernel * kernel;
    }
    return sum;
}

std::vector<double> jazzImpulse(const BassCircuit::Controls& controls, double sampleRate,
                                int length, int coil)
{
    BassCircuit circuit;
    circuit.setControls(controls);
    circuit.prepare(sampleRate);
    std::vector<double> response(static_cast<size_t>(length));
    for (int i = 0; i < length; ++i)
    {
        const double e = i == 0 ? 1.0 : 0.0;
        response[static_cast<size_t>(i)] = circuit.process(coil == 0 ? e : 0.0, coil == 1 ? e : 0.0);
    }
    return response;
}

void testTaper()
{
    check(BassCircuit::audioTaper(0.0) == 0.0, "taper is 0 at knob 0");
    check(std::abs(BassCircuit::audioTaper(1.0) - 1.0) < 1e-15,
          "taper is the whole track at knob 10");
    check(std::abs(BassCircuit::audioTaper(0.5) - 0.1) < 1e-12,
          "audio taper is 10 % at half rotation");
    double previous = -1.0;
    bool monotonic = true;
    for (int i = 0; i <= 100; ++i)
    {
        const double value = BassCircuit::audioTaper(i / 100.0);
        monotonic = monotonic && value > previous;
        previous = value;
    }
    check(monotonic, "taper rises with rotation");
}

void testAgainstAnalogMath(double sampleRate)
{
    const double knobs[][2] = {{1.0, 1.0}, {0.7, 0.5}, {0.4, 0.0}, {1.0, 0.3}, {0.05, 0.8}};
    const double frequencies[] = {40.0,   120.0,  300.0,  700.0,   1500.0, 3000.0,
                                  4500.0, 6000.0, 8000.0, 11000.0, 16000.0};
    // Slowest pole: the Tone pot at 10 with its 0.047 uF, 12 ms. Two seconds
    // leaves its tail below double precision.
    const int length = static_cast<int>(2.0 * sampleRate);
    double worst = 0.0;
    for (const auto& k : knobs)
    {
        BassCircuit::Controls controls;
        controls.volume = k[0];
        controls.tone = k[1];
        const auto response = impulseResponse(controls, sampleRate, length);
        for (double f : frequencies)
        {
            if (f >= 0.45 * sampleRate)
                continue;
            const Complex got = dtft(response, f, sampleRate);
            const Complex want = expectedDiscrete(controls, f, sampleRate);
            worst = std::max(worst, std::abs(got - want) / std::abs(want));
        }
    }
    std::printf("%.0f Hz: worst relative error against the analog network %.3g\n", sampleRate,
                worst);
    check(worst < 1e-6, "discrete circuit matches the analog network");
}

// The 1 Ohm contacts and pot ends are a numerical convention; against an
// ideal 0 Ohm network they must not be audible anywhere in the band, at the
// knob ends where they matter most included; 0.01 dB is two orders under any
// audible level difference.
void testConventionsAreInaudible()
{
    double worstDb = 0.0;
    for (double volume : {1.0, 0.5})
        for (double tone : {1.0, 0.0})
        {
            BassCircuit::Controls controls;
            controls.volume = volume;
            controls.tone = tone;
            for (double f = 20.0; f < 20000.0; f *= 1.25)
            {
                const Complex s(0.0, 2.0 * pi * f);
                const double db = std::abs(20.0 * std::log10(std::abs(
                    analogResponse(controls, s) / analogResponse(controls, s, 0.0, 0.0))));
                worstDb = std::max(worstDb, db);
            }
        }
    std::printf("convention resistances move the response by at most %.2g dB\n", worstDb);
    check(worstDb < 0.01, "convention resistances are inaudible");
}

// The knobs do what a P bass's do. With both at 10 the pots, the cable and
// the amp damp the coil's resonance flat: the response stays within 1 dB
// from 40 Hz to 2 kHz and falls 3 dB by 4 kHz. The Tone at 0 takes the top
// away and leaves the bass; the Volume at 0 leaves nothing but what the
// 1 Ohm pot end lets through.
void testKnobs()
{
    const auto gainDb = [](double volume, double tone, double f) {
        BassCircuit::Controls controls;
        controls.volume = volume;
        controls.tone = tone;
        return 20.0 * std::log10(std::abs(analogResponse(controls, Complex(0.0, 2.0 * pi * f))));
    };
    const double reference = gainDb(1.0, 1.0, 100.0);
    double flat = 0.0;
    for (double f = 40.0; f <= 2000.0; f *= 1.05)
        flat = std::max(flat, std::abs(gainDb(1.0, 1.0, f) - reference));
    double corner = 2000.0;
    while (corner < 20000.0 && gainDb(1.0, 1.0, corner) > reference - 3.0)
        corner *= 1.005;
    std::printf("knobs at 10: within %.2f dB from 40 Hz to 2 kHz, 3 dB down at %.0f Hz\n", flat,
                corner);
    check(flat < 1.0 && corner > 3000.0 && corner < 5000.0,
          "with both knobs at 10 the loaded coil is flat to 2 kHz and rolls off above");
    const double cut = gainDb(1.0, 1.0, 2000.0) - gainDb(1.0, 0.0, 2000.0);
    const double bass = gainDb(1.0, 1.0, 100.0) - gainDb(1.0, 0.0, 100.0);
    std::printf("Tone at 0 takes %.1f dB off 2 kHz and %.2f dB off 100 Hz\n", cut, bass);
    check(cut > 15.0, "the Tone at 0 takes the top away");
    check(std::abs(bass) < 1.0, "and leaves the bass");
    check(gainDb(0.0, 1.0, 100.0) < -100.0, "the Volume at 0 is silent");
}

// Knob moves keep every state physical: the output stays finite and bounded
// while both knobs are swept under a full-scale input.
void testMovingControls()
{
    BassCircuit circuit;
    circuit.prepare(44100.0);
    BassCircuit::Controls controls;
    double peak = 0.0;
    bool finite = true;
    unsigned seed = 12345u;
    const auto next = [&seed] {
        seed = seed * 1664525u + 1013904223u;
        return (seed >> 8) * (1.0 / 16777216.0);
    };
    for (int i = 0; i < 44100 * 4; ++i)
    {
        if (i % 64 == 0)
        {
            controls.volume = next();
            controls.tone = next();
            circuit.setControls(controls);
        }
        const double y = circuit.process(std::sin(2.0 * pi * 110.0 * i / 44100.0));
        finite = finite && std::isfinite(y);
        peak = std::max(peak, std::abs(y));
    }
    check(finite, "output stays finite while controls move");
    // A passive network cannot gain more than its resonance allows; a 1 V
    // drive staying under 4 V rules out runaway.
    check(peak < 4.0, "output stays bounded while controls move");
}

void testDeterminism()
{
    BassCircuit::Controls controls;
    controls.volume = 0.8;
    controls.tone = 0.6;
    check(impulseResponse(controls, 48000.0, 4096) == impulseResponse(controls, 48000.0, 4096),
          "the same input gives the same bits");
}

void testNonFiniteInputs()
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();

    BassCircuit circuit;
    circuit.prepare(nan);
    BassCircuit::Controls controls;
    controls.volume = nan;
    controls.tone = -inf;
    circuit.setControls(controls);

    bool allFinite = true;
    for (int i = 0; i < 64; ++i)
    {
        const double x = (i == 0) ? nan : ((i == 1) ? inf : ((i == 2) ? -inf : 0.5));
        const double y = circuit.process(x);
        allFinite = allFinite && std::isfinite(y);
    }
    check(allFinite, "circuit sanitizes non-finite rate, controls, and inputs without NaN/Inf state");

    circuit.prepare(96000.0);
    circuit.setControls({1.0, 1.0});
    const double finiteOut = circuit.process(1.0);
    check(std::isfinite(finiteOut) && std::abs(finiteOut) > 1e-6,
          "circuit recovers cleanly to normal response after non-finite inputs");

    BassCircuit prePrepare;
    BassCircuit::Controls jControls;
    jControls.bass = BassCircuit::Bass::j;
    jControls.volume = nan;
    jControls.tone = inf;
    jControls.bridgeVolume = -inf;
    prePrepare.setControls(jControls);
    prePrepare.prepare(48000.0);
    bool jFinite = true;
    for (int i = 0; i < 64; ++i)
    {
        const double y = prePrepare.process(i == 0 ? nan : 0.25, i == 1 ? inf : -0.25);
        jFinite = jFinite && std::isfinite(y);
    }
    check(jFinite && prePrepare.controls().bass == BassCircuit::Bass::j
              && prePrepare.controls().volume == 1.0 && prePrepare.controls().bridgeVolume == 1.0,
          "J circuit sanitizes non-finite controls before prepare() and dual inputs");
}

} // namespace

// The J's two coils, two Volumes and master Tone against the nodal solution,
// from each coil.
void testJazzAgainstAnalogMath(double sampleRate)
{
    const double knobs[][3] = {{1.0, 1.0, 1.0}, {0.7, 1.0, 0.5}, {1.0, 0.0, 1.0},
                               {0.0, 1.0, 0.3}, {0.4, 0.8, 0.0}};
    const double frequencies[] = {40.0, 120.0, 300.0, 700.0, 1500.0, 3000.0, 6000.0, 11000.0};
    const int length = static_cast<int>(2.0 * sampleRate);
    double worst = 0.0;
    for (const auto& k : knobs)
    {
        BassCircuit::Controls controls;
        controls.bass = BassCircuit::Bass::j;
        controls.volume = k[0];
        controls.bridgeVolume = k[1];
        controls.tone = k[2];
        for (int coil = 0; coil < 2; ++coil)
        {
            const auto response = jazzImpulse(controls, sampleRate, length, coil);
            for (double f : frequencies)
            {
                if (f >= 0.45 * sampleRate)
                    continue;
                const Complex want = expectedJazz(controls, f, sampleRate, coil);
                if (std::abs(want) < 1e-9)
                    continue; // a coil at Volume 0: checked as silence below
                const Complex got = dtft(response, f, sampleRate);
                worst = std::max(worst, std::abs(got - want) / std::abs(want));
            }
        }
    }
    std::printf("%.0f Hz: J worst relative error against the analog network %.3g\n", sampleRate,
                worst);
    check(worst < 1e-6, "the J's discrete circuit matches its analog network");
}

// Either J Volume at 0 silences its own coil and leaves the other sounding
// nearly whole: how a J's coil is soloed. With both up the coils are in
// parallel at the jack, so at low frequencies, where each is little more
// than its resistance, each reaches it at half its voltage and the two
// average: a J with both coils up is about as loud as one coil alone.
void testJazzVolumes()
{
    const auto level = [](double neck, double bridge, int coil, double f) {
        BassCircuit::Controls controls;
        controls.bass = BassCircuit::Bass::j;
        controls.volume = neck;
        controls.bridgeVolume = bridge;
        return 20.0 * std::log10(std::abs(dtft(jazzImpulse(controls, 48000.0, 96000, coil), f, 48000.0)));
    };
    check(level(0.0, 1.0, 0, 200.0) < -60.0, "the J's neck Volume at 0 silences the neck coil");
    check(level(1.0, 0.0, 1, 200.0) < -60.0, "the J's bridge Volume at 0 silences the bridge coil");
    const double both = level(1.0, 1.0, 1, 200.0);
    const double solo = level(0.0, 1.0, 1, 200.0);
    std::printf("J bridge coil at 200 Hz: both up %+.2f dB, neck at 0 %+.2f dB\n", both, solo);
    check(solo > -1.5 && solo < 0.5, "a soloed J coil reaches the jack nearly whole");
    check(both > -7.0 && both < -5.5, "with both up each coil reaches it at about half");
}

// The P ignores the J's knob and input, so a P bass is unchanged by them.
void testPIgnoresJazz()
{
    BassCircuit::Controls p;
    BassCircuit::Controls withBridge = p;
    withBridge.bridgeVolume = 0.2;
    BassCircuit a, b;
    a.setControls(p);
    b.setControls(withBridge);
    a.prepare(48000.0);
    b.prepare(48000.0);
    bool same = true;
    for (int i = 0; i < 4096; ++i)
    {
        const double e = i == 0 ? 1.0 : 0.0;
        same = same && a.process(e) == b.process(e, 0.5 * e);
    }
    check(same, "the P ignores the J's bridge Volume and coil");
}

// Independent power-iteration spectral-norm verifier (non-circular against
// ProtocodusDSP's ContractiveBalance Jacobi implementation).
double powerSpectralNorm(const double* mat, std::size_t n)
{
    double bestNorm = 0.0;
    std::uint64_t seed = 0x517cc1b727220a95ULL ^ static_cast<std::uint64_t>(n);
    auto nextUnit = [&]() {
        seed ^= seed >> 12;
        seed ^= seed << 25;
        seed ^= seed >> 27;
        return static_cast<double>((seed * 0x2545F4914F6CDD1DULL) >> 11)
            * (1.0 / 9007199254740992.0) * 2.0 - 1.0;
    };
    for (int trial = 0; trial < 4; ++trial)
    {
        std::array<double, 16> v {}, y {}, z {};
        double nrm = 0.0;
        for (std::size_t i = 0; i < n; ++i)
        {
            v[i] = nextUnit();
            nrm += v[i] * v[i];
        }
        nrm = std::sqrt(nrm);
        if (nrm == 0.0)
            continue;
        for (std::size_t i = 0; i < n; ++i)
            v[i] /= nrm;

        double sigma = 0.0;
        double prevSigma = -1.0;
        for (int iter = 0; iter < 4000; ++iter)
        {
            double ySq = 0.0;
            for (std::size_t i = 0; i < n; ++i)
            {
                double sum = 0.0;
                for (std::size_t j = 0; j < n; ++j)
                    sum += mat[i * n + j] * v[j];
                y[i] = sum;
                ySq += sum * sum;
            }
            sigma = std::sqrt(ySq);
            if (iter > 10 && std::abs(sigma - prevSigma) <= 1.0e-15 * std::max(1.0, sigma))
                break;
            prevSigma = sigma;
            double zSq = 0.0;
            for (std::size_t j = 0; j < n; ++j)
            {
                double sum = 0.0;
                for (std::size_t i = 0; i < n; ++i)
                    sum += mat[i * n + j] * y[i];
                z[j] = sum;
                zSq += sum * sum;
            }
            const double zNorm = std::sqrt(zSq);
            if (zNorm == 0.0)
            {
                sigma = 0.0;
                break;
            }
            for (std::size_t j = 0; j < n; ++j)
                v[j] = z[j] / zNorm;
        }
        if (sigma > bestNorm)
            bestNorm = sigma;
    }
    return bestNorm;
}

void testContractiveBalanceAndLiveSweeps()
{
    namespace circuits = protocodus::dsp::circuits;

    const auto packPhiNorm = [](const auto& solver, std::size_t n) {
        std::array<double, 16 * 16> phi {};
        for (std::size_t r = 0; r < n; ++r)
            for (std::size_t c = 0; c < n; ++c)
                phi[r * n + c] = solver.Phi(r, c);
        return powerSpectralNorm(phi.data(), n);
    };

    // 1. Verify ||Phi_tilde||_2 < 1 across P & J, sample rates, and pot extremes.
    double worstBalancedNorm = 0.0;
    for (double sr : {44100.0, 48000.0, 96000.0})
    {
        BassCircuit circuit;
        circuit.prepare(sr);
        for (double vol : {0.0, 0.25, 0.5, 1.0})
        {
            for (double tone : {0.0, 0.5, 1.0})
            {
                BassCircuit::Controls pCtrl;
                pCtrl.bass = BassCircuit::Bass::p;
                pCtrl.volume = vol;
                pCtrl.tone = tone;
                circuit.setControls(pCtrl);
                check(circuit.isContractiveBalanced(), "P bass stays contractive balanced");
                check(circuit.contractiveReport().converged, "P bass Lyapunov balance converged");
                const double pNorm = packPhiNorm(circuit.precisionNetwork().Solver(),
                                                 BassCircuit::stateCount);
                check(pNorm < 1.0 && circuit.contractiveReport().balancedSpectralNorm < 1.0,
                      "P bass ||Phi_tilde||_2 < 1");
                check(pNorm <= circuit.contractiveReport().balancedSpectralNorm + 1.0e-6,
                      "P bass independent ||Phi_tilde||_2 respects contractive report bound");
                worstBalancedNorm = std::max(worstBalancedNorm, pNorm);

                for (double bVol : {0.0, 0.5, 1.0})
                {
                    BassCircuit::Controls jCtrl;
                    jCtrl.bass = BassCircuit::Bass::j;
                    jCtrl.volume = vol;
                    jCtrl.bridgeVolume = bVol;
                    jCtrl.tone = tone;
                    circuit.setControls(jCtrl);
                    check(circuit.isContractiveBalanced(), "J bass stays contractive balanced");
                    check(circuit.contractiveReport().converged, "J bass Lyapunov balance converged");
                    const double jNorm = packPhiNorm(circuit.jazzNetwork().Solver(),
                                                     BassCircuit::jStateCount);
                    check(jNorm < 1.0 && circuit.contractiveReport().balancedSpectralNorm < 1.0,
                          "J bass ||Phi_tilde||_2 < 1");
                    check(jNorm <= circuit.contractiveReport().balancedSpectralNorm + 1.0e-6,
                          "J bass independent ||Phi_tilde||_2 respects contractive report bound");
                    worstBalancedNorm = std::max(worstBalancedNorm, jNorm);
                }
            }
        }
    }
    std::printf("BassCircuit contractive worst ||Phi_tilde||_2 = %.6f\n", worstBalancedNorm);

    // 2. Verify click-free live pot sweeps for both P and J against unbalanced reference.
    constexpr double fs = 48000.0;
    constexpr int totalSamples = 72000;
    const auto bassLoad = []() {
        circuits::PickupNetworkLoad load;
        load.potOhms = BassCircuit::potOhms;
        load.toneFarads = BassCircuit::toneFarads;
        load.cableFarads = BassCircuit::cableFarads;
        load.ampInputOhms = BassCircuit::ampInputOhms;
        load.contactOhms = BassCircuit::contactOhms;
        load.potEndOhms = BassCircuit::potEndOhms;
        return load;
    };

    // P-bass live sweep
    {
        BassCircuit bal;
        bal.prepare(fs);
        circuits::SwitchBusPickupNetwork<1, 1> ref;
        ref.SetContractiveBalanced(false);
        circuits::SwitchBusPickupNetwork<1, 1>::Configuration cfg {};
        cfg.coils = {circuits::CoilSpec {BassCircuit::coilOhms, BassCircuit::coilHenries,
                                         BassCircuit::coilFarads, BassCircuit::eddyOhms}};
        cfg.coilConnected = {true};
        cfg.toneConnected = {true};
        cfg.load = bassLoad();
        ref.Prepare(fs, cfg);

        double maxDiff = 0.0;
        double maxStep = 0.0;
        double prevY = 0.0;
        for (int i = 0; i < totalSamples; ++i)
        {
            const double t = static_cast<double>(i) / static_cast<double>(totalSamples - 1);
            if (i % 8 == 0)
            {
                const double vol = 0.5 + 0.5 * std::cos(2.0 * pi * t);
                const double tone = 0.5 + 0.5 * std::sin(2.0 * pi * 2.0 * t);
                BassCircuit::Controls c;
                c.bass = BassCircuit::Bass::p;
                c.volume = vol;
                c.tone = tone;
                bal.setControls(c);
                cfg.volumeRotation = vol;
                cfg.toneRotation = {tone};
                ref.Configure(cfg);
            }
            const double x = std::sin(2.0 * pi * 220.0 * i / fs);
            const double yBal = bal.process(x);
            const double yRef = ref.Process(&x);
            maxDiff = std::max(maxDiff, std::abs(yBal - yRef));
            if (i > 0)
                maxStep = std::max(maxStep, std::abs(yBal - prevY));
            prevY = yBal;
        }
        std::printf("BassCircuit P live sweep: maxDiff=%.3e, maxStep=%.4f\n", maxDiff, maxStep);
        check(maxDiff < 1.0e-10, "P bass live pot sweep matches unbalanced physical reference");
        check(maxStep < 0.15, "P bass live pot sweep is click-free");
    }

    // J-bass live sweep
    {
        BassCircuit bal;
        BassCircuit::Controls initCtrl;
        initCtrl.bass = BassCircuit::Bass::j;
        bal.setControls(initCtrl);
        bal.prepare(fs);

        circuits::DualVolumePickupNetwork ref;
        ref.SetContractiveBalanced(false);
        circuits::DualVolumePickupNetwork::Configuration cfg {};
        cfg.neckCoil = {BassCircuit::jNeckOhms, BassCircuit::jNeckHenries,
                        BassCircuit::jNeckFarads, BassCircuit::jNeckEddyOhms};
        cfg.bridgeCoil = {BassCircuit::jBridgeOhms, BassCircuit::jBridgeHenries,
                          BassCircuit::jBridgeFarads, BassCircuit::jBridgeEddyOhms};
        cfg.load = bassLoad();
        ref.Prepare(fs, cfg);

        double maxDiff = 0.0;
        double maxStep = 0.0;
        double prevY = 0.0;
        for (int i = 0; i < totalSamples; ++i)
        {
            const double t = static_cast<double>(i) / static_cast<double>(totalSamples - 1);
            if (i % 8 == 0)
            {
                const double nVol = 0.5 + 0.5 * std::cos(2.0 * pi * t);
                const double bVol = 0.5 - 0.5 * std::cos(2.0 * pi * 1.5 * t);
                const double tone = 0.5 + 0.5 * std::sin(2.0 * pi * 2.0 * t);
                BassCircuit::Controls c;
                c.bass = BassCircuit::Bass::j;
                c.volume = nVol;
                c.bridgeVolume = bVol;
                c.tone = tone;
                bal.setControls(c);
                cfg.neckVolume = nVol;
                cfg.bridgeVolume = bVol;
                cfg.toneRotation = tone;
                ref.Configure(cfg);
            }
            const double e0 = std::sin(2.0 * pi * 220.0 * i / fs);
            const double e1 = -0.6 * std::sin(2.0 * pi * 220.0 * i / fs);
            const double yBal = bal.process(e0, e1);
            const double yRef = ref.Process(e0, e1);
            maxDiff = std::max(maxDiff, std::abs(yBal - yRef));
            if (i > 0)
                maxStep = std::max(maxStep, std::abs(yBal - prevY));
            prevY = yBal;
        }
        std::printf("BassCircuit J live sweep: maxDiff=%.3e, maxStep=%.4f\n", maxDiff, maxStep);
        check(maxDiff < 1.0e-10, "J bass live pot sweep matches unbalanced physical reference");
        check(maxStep < 0.15, "J bass live pot sweep is click-free");
    }

    // 3. Benchmark live pot-move setControls() / Configure() latency across 1-coil (P) and 2-coil (J).
    {
        constexpr int kSteps = 200;
        constexpr int kTrials = 5;

        const auto threadCpuUs = []() noexcept {
#if defined(CLOCK_THREAD_CPUTIME_ID)
            timespec ts {};
            if (clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts) == 0)
                return 1.0e6 * static_cast<double>(ts.tv_sec) + 1.0e-3 * static_cast<double>(ts.tv_nsec);
#endif
            return std::chrono::duration<double, std::micro>(
                std::chrono::steady_clock::now().time_since_epoch()).count();
        };

        const auto medianOf = [](auto&& fn) {
            std::array<double, kTrials> samples {};
            for (int tr = 0; tr < kTrials; ++tr)
                samples[static_cast<std::size_t>(tr)] = fn();
            std::sort(samples.begin(), samples.end());
            return samples[kTrials / 2];
        };

        // 3a. 1-coil (P bass) pot sweep
        BassCircuit pBal;
        pBal.prepare(fs);
        circuits::SwitchBusPickupNetwork<1, 1> pRef;
        pRef.SetContractiveBalanced(false);
        circuits::SwitchBusPickupNetwork<1, 1>::Configuration pCfg {};
        pCfg.coils = {circuits::CoilSpec {BassCircuit::coilOhms, BassCircuit::coilHenries,
                                          BassCircuit::coilFarads, BassCircuit::eddyOhms}};
        pCfg.coilConnected = {true};
        pCfg.toneConnected = {true};
        pCfg.load = bassLoad();
        pRef.Prepare(fs, pCfg);

        const double pUnbalUs = medianOf([&]() {
            const double t0 = threadCpuUs();
            for (int i = 0; i < kSteps; ++i)
            {
                const double t = static_cast<double>(i) / static_cast<double>(kSteps - 1);
                pCfg.volumeRotation = 1.0 - t;
                pCfg.toneRotation = {t};
                pRef.Configure(pCfg);
            }
            return (threadCpuUs() - t0) / kSteps;
        });

        const double pBalUs = medianOf([&]() {
            const double t0 = threadCpuUs();
            for (int i = 0; i < kSteps; ++i)
            {
                const double t = static_cast<double>(i) / static_cast<double>(kSteps - 1);
                BassCircuit::Controls c;
                c.bass = BassCircuit::Bass::p;
                c.volume = 1.0 - t;
                c.tone = t;
                pBal.setControls(c);
            }
            return (threadCpuUs() - t0) / kSteps;
        });
        const double pOverheadUs = pBalUs - pUnbalUs;

        // 3b. 2-coil (J bass) pot sweep
        BassCircuit jBal;
        BassCircuit::Controls jInit;
        jInit.bass = BassCircuit::Bass::j;
        jBal.setControls(jInit);
        jBal.prepare(fs);

        circuits::DualVolumePickupNetwork jRef;
        jRef.SetContractiveBalanced(false);
        circuits::DualVolumePickupNetwork::Configuration jCfg {};
        jCfg.neckCoil = {BassCircuit::jNeckOhms, BassCircuit::jNeckHenries,
                         BassCircuit::jNeckFarads, BassCircuit::jNeckEddyOhms};
        jCfg.bridgeCoil = {BassCircuit::jBridgeOhms, BassCircuit::jBridgeHenries,
                           BassCircuit::jBridgeFarads, BassCircuit::jBridgeEddyOhms};
        jCfg.load = bassLoad();
        jRef.Prepare(fs, jCfg);

        const double jUnbalUs = medianOf([&]() {
            const double t0 = threadCpuUs();
            for (int i = 0; i < kSteps; ++i)
            {
                const double t = static_cast<double>(i) / static_cast<double>(kSteps - 1);
                jCfg.neckVolume = 1.0 - t;
                jCfg.bridgeVolume = 0.1 + 0.9 * t;
                jCfg.toneRotation = t;
                jRef.Configure(jCfg);
            }
            return (threadCpuUs() - t0) / kSteps;
        });

        const double jBalUs = medianOf([&]() {
            const double t0 = threadCpuUs();
            for (int i = 0; i < kSteps; ++i)
            {
                const double t = static_cast<double>(i) / static_cast<double>(kSteps - 1);
                BassCircuit::Controls c;
                c.bass = BassCircuit::Bass::j;
                c.volume = 1.0 - t;
                c.bridgeVolume = 0.1 + 0.9 * t;
                c.tone = t;
                jBal.setControls(c);
            }
            return (threadCpuUs() - t0) / kSteps;
        });
        const double jOverheadUs = jBalUs - jUnbalUs;

        std::printf("BassCircuit setControls() pot-move median: 1-coil(P)=%.2f us "
                    "(unbal=%.2f us, overhead=%.2f us), 2-coil(J)=%.2f us "
                    "(unbal=%.2f us, overhead=%.2f us)\n",
                    pBalUs, pUnbalUs, pOverheadUs, jBalUs, jUnbalUs, jOverheadUs);
#if defined(NDEBUG) && !defined(__SANITIZE_ADDRESS__) && !defined(__SANITIZE_UNDEFINED__)
        bool isSanitized = false;
#if defined(__has_feature)
        if (__has_feature(address_sanitizer) || __has_feature(undefined_behavior_sanitizer))
            isSanitized = true;
#endif
        if (!isSanitized)
        {
            check(pOverheadUs < 25.0, "1-coil (P) setControls() balancing overhead < 25 us");
            check(jOverheadUs < 25.0, "2-coil (J) setControls() balancing overhead < 25 us");
        }
#endif
    }
}

void testEffectiveControlsAndPrePrepare()
{
    BassCircuit::Controls pA {0.75, 0.4, 0.0, BassCircuit::Bass::p};
    BassCircuit::Controls pB {0.75, 0.4, 1.0, BassCircuit::Bass::p};
    check(BassCircuit::sameEffectiveControls(pA, pB),
          "P bass effective controls ignore unused bridgeVolume");
    BassCircuit::Controls jA {0.75, 0.4, 0.0, BassCircuit::Bass::j};
    BassCircuit::Controls jB {0.75, 0.4, 1.0, BassCircuit::Bass::j};
    check(!BassCircuit::sameEffectiveControls(jA, jB),
          "J bass effective controls distinguish bridgeVolume");

    BassCircuit circuit;
    circuit.setControls({0.8, 0.6, 0.15, BassCircuit::Bass::p});
    circuit.prepare(48000.0);
    check(circuit.controls().bass == BassCircuit::Bass::p
              && circuit.controls().bridgeVolume == 0.15,
          "pre-prepare controls survive prepare()");
    circuit.setControls({0.8, 0.6, 0.15, BassCircuit::Bass::j});
    check(circuit.controls().bass == BassCircuit::Bass::j
              && circuit.controls().bridgeVolume == 0.15,
          "switching to J preserves bridgeVolume stored while in P mode");
}

int main()
{
    testTaper();
    testAgainstAnalogMath(44100.0);
    testAgainstAnalogMath(48000.0);
    testAgainstAnalogMath(96000.0);
    testConventionsAreInaudible();
    testKnobs();
    testMovingControls();
    testDeterminism();
    testNonFiniteInputs();
    testJazzAgainstAnalogMath(44100.0);
    testJazzAgainstAnalogMath(48000.0);
    testJazzAgainstAnalogMath(96000.0);
    testJazzVolumes();
    testPIgnoresJazz();
    testContractiveBalanceAndLiveSweeps();
    testEffectiveControlsAndPrePrepare();
    if (failures == 0)
        std::printf("BassCircuit: all checks passed\n");
    return failures == 0 ? 0 : 1;
}
