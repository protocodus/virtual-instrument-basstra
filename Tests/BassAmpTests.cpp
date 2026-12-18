#include "DSP/BasstraPerformer.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <limits>
#include <memory>
#include <vector>

namespace
{
using namespace basstra;

constexpr double kRate = 48000.0;
constexpr double kPi = 3.14159265358979323846;

int failures = 0;

void check(bool cond, const char* msg)
{
    if (!cond)
    {
        ++failures;
        std::printf("FAIL: %s\n", msg);
    }
}

double rmsDb(const std::vector<float>& x, int start, int len)
{
    double s = 0.0;
    for (int i = start; i < start + len; ++i)
        s += static_cast<double>(x[static_cast<size_t>(i)]) * x[static_cast<size_t>(i)];
    return 10.0 * std::log10(s / std::max(1, len) + 1e-30);
}

double bandDb(const std::vector<float>& x, double lo, double hi, int start, int len)
{
    std::vector<double> w(static_cast<size_t>(len));
    double wsum = 0.0;
    for (int i = 0; i < len; ++i)
    {
        const double win = 0.5 - 0.5 * std::cos(2.0 * kPi * (i + 0.5) / len);
        w[static_cast<size_t>(i)] = x[static_cast<size_t>(start + i)] * win;
        wsum += win * win;
    }
    double sum = 0.0;
    for (int k = std::max(1, static_cast<int>(std::ceil(lo * len / kRate)));
         k <= static_cast<int>(std::floor(hi * len / kRate)); ++k)
    {
        const double c = 2.0 * std::cos(2.0 * kPi * k / len);
        double s1 = 0.0, s2 = 0.0;
        for (double v : w)
        {
            const double s0 = v + c * s1 - s2;
            s2 = s1;
            s1 = s0;
        }
        sum += s1 * s1 + s2 * s2 - c * s1 * s2;
    }
    return 10.0 * std::log10(2.0 * sum / (len * wsum) + 1e-30);
}

void testBitExactBypass()
{
    auto p = std::make_unique<BasstraPerformer>();
    auto ref = std::make_unique<BasstraPerformer>();
    p->prepare(kRate);
    ref->prepare(kRate);
    auto c = p->controls();
    c.amp.on = false;
    c.amp.cabinetOn = false;
    p->setControls(c);

    p->noteOn(0, 33, 100);
    ref->noteOn(0, 33, 100);
    std::vector<float> L(24000), R(24000), M(24000);
    p->render(L.data(), R.data(), 24000);
    ref->render(M.data(), 24000);

    bool exact = true;
    for (int i = 0; i < 24000; ++i)
        if (L[static_cast<size_t>(i)] != R[static_cast<size_t>(i)]
            || L[static_cast<size_t>(i)] != M[static_cast<size_t>(i)])
            exact = false;
    check(exact, "dry DI with amp off passes bit-exact mono to stereo");
}

void testAmpModelsChannelsCabinetsAndMics()
{
    auto di = std::make_unique<BasstraPerformer>();
    di->prepare(kRate);
    di->noteOn(0, 28, 105);
    std::vector<float> diL(24000), diR(24000);
    di->render(diL.data(), diR.data(), 24000);
    const double diDb = rmsDb(diL, 2000, 20000);

    std::vector<double> ampDb(3);
    for (int m = 0; m < 3; ++m)
    {
        auto p = std::make_unique<BasstraPerformer>();
        p->prepare(kRate);
        auto c = p->controls();
        c.amp.on = true;
        c.amp.cabinetOn = true;
        c.amp.model = static_cast<BassAmpModel>(m);
        c.amp.channel = BassAmpChannel::Clean;
        c.amp.cabinet = static_cast<BassCabinetModel>(m);
        c.amp.mics[0] = {true, 5, 0.0, 0.03, 0.0, 1.0, -1.0, false};
        c.amp.mics[1] = {true, 7, 0.05, 0.14, 0.15, 1.0, 1.0, false};
        p->setControls(c);
        p->noteOn(0, 28, 105);
        std::vector<float> L(24000), R(24000);
        p->render(L.data(), R.data(), 24000);
        ampDb[static_cast<size_t>(m)] = rmsDb(L, 2000, 20000);

        double diffLR = 0.0;
        for (int i = 2000; i < 22000; ++i)
        {
            const double d = static_cast<double>(L[static_cast<size_t>(i)]) - R[static_cast<size_t>(i)];
            diffLR += d * d;
        }
        check(diffLR > 1e-8, "dual microphones produce distinct stereo cabinet image");
        for (int i = 0; i < 24000; ++i)
            check(std::isfinite(L[static_cast<size_t>(i)]) && std::isfinite(R[static_cast<size_t>(i)]),
                  "amp output stays finite");
    }
    std::printf("DI=%.1f dBV, TubeStudio/115=%.1f, RockStack/810=%.1f, SolidPunch/410=%.1f\n",
                diDb, ampDb[0], ampDb[1], ampDb[2]);
    check(std::abs(ampDb[0] - diDb) < 5.0, "Clean TubeStudio 1x15 level tracks nominal DI level");

    // Distortion preserves sub weight below 95 Hz cleanly
    auto dist = std::make_unique<BasstraPerformer>();
    dist->prepare(kRate);
    auto cd = dist->controls();
    cd.amp.on = true;
    cd.amp.cabinetOn = true;
    cd.amp.channel = BassAmpChannel::Distortion;
    cd.amp.gain = 0.85;
    dist->setControls(cd);
    dist->noteOn(0, 28, 105);
    std::vector<float> distL(24000), distR(24000);
    dist->render(distL.data(), distR.data(), 24000);
    const double subDb = bandDb(distL, 35.0, 95.0, 2000, 20000);
    const double gritDb = bandDb(distL, 800.0, 3500.0, 2000, 20000);
    std::printf("Distortion sub(35-95Hz)=%.1f dB, grit(800-3500Hz)=%.1f dB\n", subDb, gritDb);
    check(subDb > gritDb - 3.0, "distortion keeps solid parallel sub-bass weight");
}

void testGlitchFreeSwitchingAndRoomWake()
{
    // Glitch-free automation/switching
    auto p = std::make_unique<BasstraPerformer>();
    p->prepare(kRate);
    auto ctl = p->controls();
    ctl.amp.on = true;
    ctl.amp.cabinetOn = true;
    p->setControls(ctl);
    p->noteOn(0, 33, 95);
    std::vector<float> swL(4800), swR(4800);
    p->render(swL.data(), swR.data(), 4800);

    float maxJump = 0.0f;
    for (int step = 0; step < 6; ++step)
    {
        ctl.amp.model = static_cast<BassAmpModel>(step % 3);
        ctl.amp.channel = static_cast<BassAmpChannel>((step + 1) % 3);
        ctl.amp.cabinet = static_cast<BassCabinetModel>((step + 2) % 3);
        if (step == 4)
        {
            ctl.amp.on = false;
            ctl.amp.cabinetOn = false;
        }
        p->setControls(ctl);
        float prev = swL.back();
        p->render(swL.data(), swR.data(), 4800);
        for (int i = 0; i < 4800; ++i)
        {
            maxJump = std::max(maxJump, std::abs(swL[static_cast<size_t>(i)] - prev));
            prev = swL[static_cast<size_t>(i)];
            check(std::isfinite(swL[static_cast<size_t>(i)]), "switching stays finite");
        }
    }
    std::printf("Glitch-free mode/cab/bypass max sample delta = %.4f V\n", maxJump);
    check(maxJump < 0.8f, "amp/cab/bypass switching introduces no hard step glitches");

    // EQ / contour / mic-while-switching / room-wake automation smoothness
    auto amp = std::make_unique<BassAmp>();
    amp->prepare(kRate);
    BassAmpSettings ampS;
    ampS.on = true;
    ampS.cabinetOn = true;
    ampS.model = BassAmpModel::TubeStudio;
    ampS.channel = BassAmpChannel::Clean;
    ampS.cabinet = BassCabinetModel::Cab115;
    ampS.room = 0.7;
    ampS.mics[0] = {true, 5, 0.0, 0.04, 0.0};
    ampS.mics[1] = {true, 7, 0.08, 0.25, 0.2};
    amp->setSettings(ampS);

    std::vector<float> bufL(4800), bufR(4800);
    // Warm up room FDN and reflection delay lines with loud signal
    for (int i = 0; i < 4800; ++i)
        bufL[static_cast<size_t>(i)] = static_cast<float>(0.4 * std::sin(2.0 * kPi * 110.0 * i / kRate));
    amp->process(bufL.data(), bufL.data(), bufR.data(), 4800);

    // Silence input and drop room to 0 for 0.2 s so any stale FDN state would stay frozen if not cleared
    std::vector<float> zeros(4800, 0.0f);
    ampS.room = 0.0;
    amp->setSettings(ampS);
    amp->process(zeros.data(), bufL.data(), bufR.data(), 4800);
    amp->process(zeros.data(), bufL.data(), bufR.data(), 4800);

    // Wake room back up under silent input: must stay silent (< -80 dBV), zero stale reverb burst
    ampS.room = 0.85;
    amp->setSettings(ampS);
    amp->process(zeros.data(), bufL.data(), bufR.data(), 4800);
    double wakePeak = 0.0;
    for (float v : bufL)
        wakePeak = std::max(wakePeak, static_cast<double>(std::abs(v)));
    std::printf("Room wake under silence peak = %.6f V\n", wakePeak);
    check(wakePeak < 1.0e-4, "BassAmp room wake clears stale FDN/reflection state");

    // Abrupt EQ automation during sustained note must stay click-free
    ampS.bass = 0.0;
    ampS.middle = 1.0;
    ampS.treble = 0.0;
    ampS.contour = 0.0;
    amp->setSettings(ampS);
    for (int i = 0; i < 4800; ++i)
        bufL[static_cast<size_t>(i)] = static_cast<float>(0.3 * std::sin(2.0 * kPi * 98.0 * i / kRate));
    amp->process(bufL.data(), bufL.data(), bufR.data(), 4800);
    float eqPrev2 = bufL[4798];
    float eqPrev = bufL[4799];
    ampS.bass = 1.0;
    ampS.middle = 0.0;
    ampS.treble = 1.0;
    ampS.contour = 1.0;
    amp->setSettings(ampS);
    float eqMaxJump = 0.0f;
    float eqMaxSecondDiff = 0.0f;
    for (int i = 0; i < 4800; ++i)
    {
        const float in = static_cast<float>(0.3 * std::sin(2.0 * kPi * 98.0 * (4800 + i) / kRate));
        float outL = 0.0f, outR = 0.0f;
        amp->process(&in, &outL, &outR, 1);
        eqMaxJump = std::max(eqMaxJump, std::abs(outL - eqPrev));
        eqMaxSecondDiff = std::max(eqMaxSecondDiff, std::abs(outL - 2.0f * eqPrev + eqPrev2));
        eqPrev2 = eqPrev;
        eqPrev = outL;
    }
    // Also queue a model switch + concurrent mic type/position change while keeping same cabinet
    ampS.model = BassAmpModel::RockStack;
    ampS.mics[0] = {true, 6, 0.12, 0.30, 0.5};
    amp->setSettings(ampS);
    amp->process(zeros.data(), bufL.data(), bufR.data(), 4800);
    std::printf("EQ step max sample delta = %.4f V, 2nd diff = %.4f V\n", eqMaxJump, eqMaxSecondDiff);
    check(eqMaxJump < 0.12f && eqMaxSecondDiff < 0.025f, "EQ and contour automation stays click-free");
    for (int i = 0; i < 4800; ++i)
        check(std::isfinite(bufL[static_cast<size_t>(i)]) && std::isfinite(bufR[static_cast<size_t>(i)]),
              "mic update during model switch without cabinet change stays finite");
}

double vuReading300ms(const BasstraControls& controls, double& outPeakDbfs)
{
    auto p = std::make_unique<BasstraPerformer>();
    p->prepare(kRate);
    p->setControls(controls);
    const std::vector<int> notes {28, 33, 38, 43};
    const int slot = static_cast<int>(1.5 * kRate);
    const int hold = static_cast<int>(0.8 * kRate);
    const int win = static_cast<int>(0.3 * kRate);
    double maxEventVu = -300.0;
    std::vector<double> eventVus;
    outPeakDbfs = -300.0;
    std::vector<float> L(static_cast<size_t>(slot)), R(static_cast<size_t>(slot));
    for (int note : notes)
    {
        p->noteOn(0, note, 95);
        p->render(L.data(), R.data(), hold);
        p->noteOff(0, note);
        p->render(L.data() + hold, R.data() + hold, slot - hold);
        double sqSum = 0.0;
        double evVu = -300.0;
        for (int i = 0; i < slot; ++i)
        {
            const double v = 0.5 * (L[static_cast<size_t>(i)] + R[static_cast<size_t>(i)])
                           / BasstraPerformer::voltsAtFullScale;
            outPeakDbfs = std::max(outPeakDbfs, 20.0 * std::log10(std::abs(v) + 1e-15));
            sqSum += v * v;
            if (i >= win)
            {
                const double old = 0.5 * (L[static_cast<size_t>(i - win)] + R[static_cast<size_t>(i - win)])
                                 / BasstraPerformer::voltsAtFullScale;
                sqSum -= old * old;
            }
            if (i + 1 >= win)
                evVu = std::max(evVu, 10.0 * std::log10(std::max(sqSum / win, 1e-30)) + 12.0);
        }
        eventVus.push_back(evVu);
        maxEventVu = std::max(maxEventVu, evVu);
    }
    std::sort(eventVus.begin(), eventVus.end());
    return 0.5 * (eventVus[1] + eventVus[2]);
}

void testGainStagingAndOutputPlacement()
{
    // 1. outputDecibels runs AFTER amp (scaling final voltage without altering overdrive saturation)
    BasstraControls lowOut, highOut;
    lowOut.amp.on = true;
    lowOut.amp.cabinetOn = true;
    lowOut.amp.model = BassAmpModel::RockStack;
    lowOut.amp.channel = BassAmpChannel::Overdrive;
    lowOut.amp.gain = 0.65;
    lowOut.amp.cabinet = BassCabinetModel::Cab810;
    lowOut.outputDecibels = -18.0;

    highOut = lowOut;
    highOut.outputDecibels = -6.0;

    auto renderOne = [](const BasstraControls& ctl) {
        auto p = std::make_unique<BasstraPerformer>();
        p->prepare(kRate);
        p->setControls(ctl);
        p->reset();
        p->noteOn(0, 33, 100);
        std::vector<float> L(24000), R(24000);
        p->render(L.data(), R.data(), 24000);
        return L;
    };
    const auto aLow = renderOne(lowOut);
    const auto aHigh = renderOne(highOut);
    const double scaleRatio = std::pow(10.0, (-6.0 - (-18.0)) / 20.0);
    double maxRelErr = 0.0;
    for (int i = 2000; i < 20000; ++i)
        maxRelErr = std::max(maxRelErr, static_cast<double>(std::abs(aHigh[static_cast<size_t>(i)]
                                                 - static_cast<float>(scaleRatio) * aLow[static_cast<size_t>(i)])));
    std::printf("Post-amp outputGain linearity error (-18 vs -6 dB): %.6f V\n", maxRelErr);
    check(maxRelErr < 5.0e-5, "outputDecibels scales strictly post-amp");

    {
        auto p = std::make_unique<BasstraPerformer>();
        p->prepare(kRate);
        p->setControls(lowOut);
        p->reset();
        p->noteOn(0, 33, 100);
        std::vector<float> L(4800), R(4800);
        p->render(L.data(), R.data(), 2400);
        p->setControls(highOut);
        p->render(L.data() + 2400, R.data() + 2400, 2400);
        const double stepJump = std::abs(L[2400] - L[2399]);
        check(stepJump < 0.08, "mid-note outputDecibels change smooths without a step click");
    }

    // 2. Amp channel levels stay near -11 VU without limiter slam
    BasstraControls cleanStudio;
    cleanStudio.amp.on = true;
    cleanStudio.amp.cabinetOn = true;
    cleanStudio.amp.model = BassAmpModel::TubeStudio;
    cleanStudio.amp.channel = BassAmpChannel::Clean;
    cleanStudio.amp.cabinet = BassCabinetModel::Cab115;

    BasstraControls rockOd;
    rockOd.amp.on = true;
    rockOd.amp.cabinetOn = true;
    rockOd.amp.model = BassAmpModel::RockStack;
    rockOd.amp.channel = BassAmpChannel::Overdrive;
    rockOd.amp.gain = 0.62;
    rockOd.amp.master = 0.5;
    rockOd.amp.cabinet = BassCabinetModel::Cab810;

    BasstraControls metalDist = rockOd;
    metalDist.amp.channel = BassAmpChannel::Distortion;

    double cleanPeak = 0.0, odPeak = 0.0, distPeak = 0.0;
    const double cleanVu = vuReading300ms(cleanStudio, cleanPeak);
    const double odVu = vuReading300ms(rockOd, odPeak);
    const double distVu = vuReading300ms(metalDist, distPeak);
    std::printf("VU check: CleanStudio=%.2f VU (pk=%.2f dBFS), RockOD=%.2f VU (pk=%.2f dBFS), Dist=%.2f VU (pk=%.2f dBFS)\n",
                cleanVu, cleanPeak, odVu, odPeak, distVu, distPeak);
    check(cleanVu > -14.0 && cleanVu < -7.5, "Clean Studio stays near nominal -11 VU");
    check(odVu > -13.0 && odVu < -3.0 && odPeak <= -0.4, "RockStack Overdrive stays musical without slamming limiter");
    // Distortion stays calibrated without slamming limiter (note: single-mic
    // center pan = 0.0 applies -3.01 dB constant-power law on 0.5*(L+R)).
    check(distVu > -16.5 && distVu < -3.0 && distPeak <= -0.4, "Distortion channel stays calibrated without slamming limiter");
}

void testMicVolumePanAndPhase()
{
    const auto renderStereo = [&](const std::array<BassMicPlacement, 2>& mics,
                                  std::vector<float>& L, std::vector<float>& R) {
        auto p = std::make_unique<BasstraPerformer>();
        p->prepare(kRate);
        auto c = p->controls();
        c.amp.on = true;
        c.amp.cabinetOn = true;
        c.amp.room = 0.0;
        c.amp.mics = mics;
        p->setControls(c);
        L.resize(24000);
        R.resize(24000);
        // Settle past the 10 ms amp-on dry-to-wet bypass crossfade before playing.
        p->render(L.data(), R.data(), 960);
        p->noteOn(0, 33, 100);
        p->render(L.data(), R.data(), 24000);
    };

    std::vector<float> cL, cR, sL, sR, lL, lR, hL, hR, nL, nR;
    renderStereo({{{true, 5, 0.0, 0.03, 0.0, 1.0, 0.0, false},
                   {false, 6, 0.04, 0.12, 0.0, 1.0, 0.0, false}}}, cL, cR);
    bool centeredMono = true;
    for (int i = 0; i < 24000; ++i)
        centeredMono = centeredMono && std::abs(cL[static_cast<size_t>(i)] - cR[static_cast<size_t>(i)]) < 1e-6f;
    check(centeredMono && rmsDb(cL, 2000, 20000) > -40.0, "centered single mic feeds L and R identically");

    // With monoSingleMic enabled, a lone active mic centers identically (unity compensation) regardless of pan.
    renderStereo({{{true, 5, 0.0, 0.03, 0.0, 1.0, -1.0, false},
                   {false, 6, 0.04, 0.12, 0.0, 1.0, 0.0, false}}}, sL, sR);
    bool singlePanMono = true;
    for (int i = 0; i < 24000; ++i)
        singlePanMono = singlePanMono && std::abs(sL[static_cast<size_t>(i)] - sR[static_cast<size_t>(i)]) < 1e-6f
            && std::abs(sL[static_cast<size_t>(i)] - cL[static_cast<size_t>(i)]) < 1e-5f;
    check(singlePanMono, "single enabled mic ignores pan and plays centered mono at unity");

    // When both mics are enabled, stereo panning applies normally.
    renderStereo({{{true, 5, 0.0, 0.03, 0.0, 1.0, -1.0, false},
                   {true, 6, 0.04, 0.12, 0.0, 0.0, 1.0, false}}}, lL, lR);
    double rightLeak = 0.0;
    for (float v : lR)
        rightLeak = std::max(rightLeak, static_cast<double>(std::abs(v)));
    check(rmsDb(lL, 2000, 20000) > -40.0 && rightLeak == 0.0, "hard-left mic pan leaves right silent when dual mics enabled");

    renderStereo({{{true, 5, 0.0, 0.03, 0.0, 0.5, -1.0, false},
                   {true, 6, 0.04, 0.12, 0.0, 0.0, 1.0, false}}}, hL, hR);
    const double deltaDb = rmsDb(hL, 2000, 20000) - rmsDb(lL, 2000, 20000);
    check(std::abs(deltaDb - (-6.0206)) < 0.15, "mic volume 0.5 drops level by 6 dB");

    renderStereo({{{true, 5, 0.0, 0.03, 0.0, 1.0, 0.0, false},
                   {true, 5, 0.0, 0.03, 0.0, 1.0, 0.0, true}}}, nL, nR);
    double peakNull = 0.0;
    for (size_t i = 2000; i < 24000; ++i)
        peakNull = std::max(peakNull, static_cast<double>(std::abs(nL[i])));
    check(peakNull < 1e-4, "phase-inverted twin centered mics cancel out");
}

void testIndependentAmpAndCabinetModes()
{
    BasstraControls ampOnly;
    ampOnly.amp.on = true;
    ampOnly.amp.cabinetOn = false;
    ampOnly.amp.model = BassAmpModel::TubeStudio;
    ampOnly.amp.channel = BassAmpChannel::Clean;

    BasstraControls cabOnly;
    cabOnly.amp.on = false;
    cabOnly.amp.cabinetOn = true;
    cabOnly.amp.cabinet = BassCabinetModel::Cab810;
    cabOnly.amp.mics[0] = {true, 5, 0.0, 0.03, 0.0, 1.0, -1.0, false};
    cabOnly.amp.mics[1] = {true, 6, 0.04, 0.12, 0.2, 1.0, 1.0, false};

    double ampPk = 0.0, cabPk = 0.0;
    const double ampVu = vuReading300ms(ampOnly, ampPk);
    const double cabVu = vuReading300ms(cabOnly, cabPk);
    std::printf("Independent modes VU: ampOnly=%.2f VU (pk=%.2f dBFS), cabOnly=%.2f VU (pk=%.2f dBFS)\n",
                ampVu, ampPk, cabVu, cabPk);
    check(ampVu > -16.0 && ampVu < -5.0 && ampPk <= -0.4, "amp-only direct out tracks nominal level");
    check(cabVu > -16.0 && cabVu < -5.0 && cabPk <= -0.4, "cab-only DI->cabinet tracks nominal level");
}

void testTenMicsDelaySamplesAndBypassBoundaries()
{
    auto amp = std::make_unique<BassAmp>();
    amp->prepare(kRate);
    BassAmpSettings s;
    s.on = false;
    s.cabinetOn = false;
    amp->setSettings(s);
    check(amp->delaySamples() == 0, "delaySamples is 0 in bypass");

    s.cabinetOn = true;
    amp->setSettings(s);
    check(amp->delaySamples() == 0, "delaySamples is 0 in cab-only bypass");

    s.on = true;
    s.oversampling = 1;
    amp->setSettings(s);
    check(amp->delaySamples() == 0, "delaySamples is 0 at 1x oversampling when amp is on");

    s.oversampling = 2;
    amp->setSettings(s);
    check(amp->delaySamples() == 11, "delaySamples is 11 for 2x halfband filter when amp is on at 48 kHz");

    s.oversampling = 4;
    amp->setSettings(s);
    check(amp->delaySamples() == 15, "delaySamples is 15 for 4x halfband filters when amp is on at 48 kHz");

    // SolidPunch dual-stage LinearPhaseFir5 PolyADAA adds 8 internal samples (1x: 8, 2x: 11 + 4 = 15, 4x: 15 + 2 = 17).
    s.model = BassAmpModel::SolidPunch;
    s.on = false;
    s.cabinetOn = false;
    s.oversampling = 1;
    amp->setSettings(s);
    check(amp->delaySamples() == 0, "SolidPunch delaySamples is 0 in bypass");
    s.cabinetOn = true;
    amp->setSettings(s);
    check(amp->delaySamples() == 0, "SolidPunch delaySamples is 0 in cab-only bypass");
    s.on = true;
    s.oversampling = 1;
    amp->setSettings(s);
    check(amp->delaySamples() == 8, "SolidPunch delaySamples is 8 at 1x oversampling");
    s.oversampling = 2;
    amp->setSettings(s);
    check(amp->delaySamples() == 15, "SolidPunch delaySamples is 15 at 2x oversampling");
    s.oversampling = 4;
    amp->setSettings(s);
    check(amp->delaySamples() == 17, "SolidPunch delaySamples is 17 at 4x oversampling");

    {
        auto perf = std::make_unique<BasstraPerformer>();
        perf->prepare(kRate);
        auto pc = perf->controls();
        pc.lookahead = false;
        pc.oversampling = 1;
        pc.amp.on = true;
        perf->setControls(pc);
        check(perf->latencySamples() == 96, "Performer latencySamples is 96 (limiter only) at 1x");
        pc.oversampling = 2;
        perf->setControls(pc);
        check(perf->latencySamples() == 96 + 16 + 11, "Performer latencySamples is 123 (limiter + engine 16 + amp 11) at 2x");
        pc.oversampling = 4;
        perf->setControls(pc);
        check(perf->latencySamples() == 96 + 19 + 15, "Performer latencySamples is 130 (limiter + engine 19 + amp 15) at 4x");
        pc.amp.on = false;
        perf->setControls(pc);
        check(perf->latencySamples() == 96 + 19, "Performer latencySamples drops amp delay when amp bypassed at 4x");

        pc.amp.model = BassAmpModel::SolidPunch;
        pc.amp.on = true;
        pc.oversampling = 1;
        perf->setControls(pc);
        check(perf->latencySamples() == 96 + 8, "Performer SolidPunch latencySamples is 104 at 1x");
        pc.oversampling = 2;
        perf->setControls(pc);
        check(perf->latencySamples() == 96 + 16 + 15, "Performer SolidPunch latencySamples is 127 at 2x");
        pc.oversampling = 4;
        perf->setControls(pc);
        check(perf->latencySamples() == 96 + 19 + 17, "Performer SolidPunch latencySamples is 132 at 4x");
        pc.amp.on = false;
        perf->setControls(pc);
        check(perf->latencySamples() == 96 + 19, "Performer SolidPunch latencySamples drops amp delay when bypassed at 4x");
    }

    for (int micType : {8, 9})
    {
        auto p = std::make_unique<BasstraPerformer>();
        p->prepare(kRate);
        auto c = p->controls();
        c.amp.on = true;
        c.amp.cabinetOn = true;
        c.amp.model = BassAmpModel::SolidPunch;
        c.amp.cabinet = BassCabinetModel::Cab410;
        c.amp.mics[0] = {true, micType, 0.0, 0.04, 0.0, 1.0, 0.0, false};
        c.amp.mics[1].on = false;
        p->setControls(c);
        p->noteOn(0, 28, 100, 0);
        std::vector<float> L(12000), R(12000);
        p->render(L.data(), R.data(), 12000);
        const double db = rmsDb(L, 1000, 10000);
        check(std::isfinite(db) && db > -40.0, "new mic type produces finite nominal output");
    }

    // OFF -> ON -> OFF bypass boundary crossfade check (no step click) for TubeStudio and SolidPunch.
    for (BassAmpModel model : {BassAmpModel::TubeStudio, BassAmpModel::SolidPunch})
    {
        auto fadeAmp = std::make_unique<BassAmp>();
        fadeAmp->prepare(kRate);
        BassAmpSettings fs;
        fs.model = model;
        fs.on = false;
        fs.cabinetOn = false;
        fadeAmp->setSettings(fs);
        std::vector<float> in(9600), L(9600), R(9600);
        for (int i = 0; i < 9600; ++i)
            in[static_cast<size_t>(i)] = static_cast<float>(0.3 * std::sin(2.0 * kPi * 98.0 * i / kRate));
        fadeAmp->process(in.data(), L.data(), R.data(), 2400);
        float prev = L[2399];
        fs.on = true;
        fs.cabinetOn = true;
        fadeAmp->setSettings(fs);
        fadeAmp->process(in.data() + 2400, L.data() + 2400, R.data() + 2400, 2400);
        fs.on = false;
        fs.cabinetOn = false;
        fadeAmp->setSettings(fs);
        fadeAmp->process(in.data() + 4800, L.data() + 4800, R.data() + 4800, 4800);
        float maxJump = 0.0f;
        for (int i = 2400; i < 9600; ++i)
        {
            maxJump = std::max(maxJump, std::abs(L[static_cast<size_t>(i)] - prev));
            prev = L[static_cast<size_t>(i)];
            check(std::isfinite(L[static_cast<size_t>(i)]) && std::isfinite(R[static_cast<size_t>(i)]),
                  "bypass toggle stays finite");
        }
        check(maxJump < 0.08f, "OFF -> ON -> OFF bypass crossfades cleanly without step clicks");
    }
}

void testSolidPunchPolyAdaaAliasingAlignmentAndReset()
{
    // 1. O(1) reset vs fresh instance bit-parity on SolidPunch Overdrive (1x).
    auto warmed = std::make_unique<BassAmp>();
    auto fresh = std::make_unique<BassAmp>();
    warmed->prepare(kRate);
    fresh->prepare(kRate);
    BassAmpSettings s;
    s.on = true;
    s.cabinetOn = false;
    s.model = BassAmpModel::SolidPunch;
    s.channel = BassAmpChannel::Overdrive;
    s.gain = 0.85;
    s.oversampling = 1;
    s.room = 0.0;
    warmed->setSettings(s);
    fresh->setSettings(s);

    std::vector<float> in(2048), outL(2048), outR(2048), refL(2048), refR(2048);
    for (int i = 0; i < 2048; ++i)
        in[static_cast<size_t>(i)] = static_cast<float>(0.4 * std::sin(2.0 * kPi * 5000.0 * i / kRate));
    warmed->process(in.data(), outL.data(), outR.data(), 2048);
    warmed->reset();
    warmed->process(in.data(), outL.data(), outR.data(), 2048);
    fresh->process(in.data(), refL.data(), refR.data(), 2048);

    float maxResetDiff = 0.0f;
    for (int i = 0; i < 2048; ++i)
        maxResetDiff = std::max(maxResetDiff, std::abs(outL[static_cast<size_t>(i)] - refL[static_cast<size_t>(i)]));
    check(maxResetDiff == 0.0f, "SolidPunch reset() is bit-equivalent to fresh prepare()");

    // 2. Parallel DI dry-delay AND true wet-path impulse/phase delay match SolidPunch DelaySamples() (8 @ 1x, 15 @ 2x, 17 @ 4x).
    auto alignAmp = std::make_unique<BassAmp>();
    alignAmp->prepare(kRate);
    BassAmpSettings alignS = s;
    alignS.channel = BassAmpChannel::Clean;
    alignS.mixer.enabled = true;
    alignS.mixer.followChain = false;
    alignS.mixer.di = 1.0;
    alignS.mixer.amp = 0.0;
    alignS.mixer.cab = 0.0;
    alignAmp->setSettings(alignS);
    alignAmp->reset();
    std::vector<float> pulse(128, 0.0f), diL(128), diR(128);
    pulse[32] = 1.0f;
    alignAmp->process(pulse.data(), diL.data(), diR.data(), 128);
    int peakIdx = 0;
    for (int i = 1; i < 128; ++i)
        if (std::abs(diL[static_cast<size_t>(i)]) > std::abs(diL[static_cast<size_t>(peakIdx)]))
            peakIdx = i;
    check(peakIdx == 32 + alignAmp->delaySamples() && alignAmp->delaySamples() == 8 && std::abs(diL[40] - 1.0f) < 1e-6f,
          "SolidPunch 1x mixer DI path delays dry by exactly 8 samples to align with dual LinearPhaseFir5 PolyADAA");

    // 2b. True wet-path impulse peak verification at 1x (8), 2x (15), and 4x (17).
    for (const int os : {1, 2, 4})
    {
        auto wetAmp = std::make_unique<BassAmp>();
        wetAmp->prepare(kRate);
        BassAmpSettings wetS = s;
        wetS.channel = BassAmpChannel::Clean;
        wetS.oversampling = os;
        wetS.gain = 0.5;
        wetS.master = 0.5;
        wetS.bass = 0.5;
        wetS.middle = 0.5;
        wetS.treble = 0.5;
        wetS.contour = 0.5;
        wetS.mixer.enabled = true;
        wetS.mixer.followChain = false;
        wetS.mixer.di = 0.0;
        wetS.mixer.amp = 1.0;
        wetS.mixer.cab = 0.0;
        wetAmp->setSettings(wetS);
        wetAmp->reset();

        std::vector<float> imp(128, 0.0f), wetL(128), wetR(128);
        imp[32] = 0.05f;
        wetAmp->process(imp.data(), wetL.data(), wetR.data(), 128);
        int wetPeakIdx = 0;
        for (int i = 1; i < 128; ++i)
            if (std::abs(wetL[static_cast<size_t>(i)]) > std::abs(wetL[static_cast<size_t>(wetPeakIdx)]))
                wetPeakIdx = i;
        const float peakAbs = std::abs(wetL[static_cast<size_t>(wetPeakIdx)]);
        float preMax = 0.0f;
        for (int i = 0; i < wetPeakIdx; ++i)
            preMax = std::max(preMax, std::abs(wetL[static_cast<size_t>(i)]));
        const int expectedDelay = wetAmp->delaySamples();
        const int measuredDelay = wetPeakIdx - 32;
        std::printf("SolidPunch %dx wet-path impulse delay: measured=%d, delaySamples()=%d, preMax/peak=%.4f\n",
                    os, measuredDelay, expectedDelay, peakAbs > 0.0f ? (preMax / peakAbs) : 0.0f);
        check(measuredDelay == expectedDelay && preMax < 0.4f * peakAbs,
              "SolidPunch wet-path impulse peak lands at exact delaySamples() with bounded FIR5 pre-ringing");
    }

    // 3. SolidPunch 1x Distortion aliasing suppression on a 5 kHz sine at 48 kHz.
    auto aliasAmp = std::make_unique<BassAmp>();
    aliasAmp->prepare(kRate);
    BassAmpSettings distS = s;
    distS.channel = BassAmpChannel::Distortion;
    distS.gain = 0.9;
    aliasAmp->setSettings(distS);
    std::vector<float> tone(7200), distL(7200), distR(7200);
    for (int i = 0; i < 7200; ++i)
        tone[static_cast<size_t>(i)] = static_cast<float>(0.45 * std::sin(2.0 * kPi * 5000.0 * i / kRate));
    aliasAmp->process(tone.data(), distL.data(), distR.data(), 7200);
    const double fundDb = bandDb(distL, 4900.0, 5100.0, 2400, 4800);
    const double alias3kDb = bandDb(distL, 2900.0, 3100.0, 2400, 4800);
    const double alias13kDb = bandDb(distL, 12900.0, 13100.0, 2400, 4800);
    const double worstAliasDb = std::max(alias3kDb, alias13kDb);
    const double sfdrDb = fundDb - worstAliasDb;
    std::printf("SolidPunch 1x Distortion 5kHz: fund=%.1f dB, alias3k=%.1f dB, alias13k=%.1f dB, SFDR=%.1f dB\n",
                fundDb, alias3kDb, alias13kDb, sfdrDb);
    check(sfdrDb > 30.0, "SolidPunch 1x PolyADAA suppresses high-frequency foldback aliasing (> 30 dB SFDR)");

    // 4. Heavy-drive 5 kHz & 10 kHz SolidPunch peak-boundedness check (zero residual bypass overshoot).
    for (const double freqHz : {5000.0, 10000.0})
    {
        auto hotAmp = std::make_unique<BassAmp>();
        hotAmp->prepare(kRate);
        BassAmpSettings hotS = s;
        hotS.channel = BassAmpChannel::Distortion;
        hotS.gain = 1.0;
        hotS.master = 1.0;
        hotS.contour = 0.0;
        hotS.oversampling = 1;
        hotS.cabinetOn = false;
        hotS.room = 0.0;
        hotAmp->setSettings(hotS);
        hotAmp->reset();

        std::vector<float> hotIn(4800), hotL(4800), hotR(4800);
        for (int i = 0; i < 4800; ++i)
            hotIn[static_cast<size_t>(i)] = static_cast<float>(15.0 * std::sin(2.0 * kPi * freqHz * i / kRate));
        hotAmp->process(hotIn.data(), hotL.data(), hotR.data(), 4800);

        float peakOut = 0.0f;
        bool allFinite = true;
        for (int i = 2400; i < 4800; ++i)
        {
            const float v = std::abs(hotL[static_cast<size_t>(i)]);
            allFinite = allFinite && std::isfinite(hotL[static_cast<size_t>(i)]) && std::isfinite(hotR[static_cast<size_t>(i)]);
            peakOut = std::max(peakOut, v);
        }
        std::printf("SolidPunch 1x heavy-drive %.0f Hz: peak=%.4f V\n", freqHz, peakOut);
        check(allFinite && peakOut <= 4.0f,
              "SolidPunch heavy-drive 5kHz/10kHz output remains bounded without residual HF bypass spike");
    }
}

void testPrePrepareAndNonFinite()
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    const float nanF = std::numeric_limits<float>::quiet_NaN();
    const float infF = std::numeric_limits<float>::infinity();

    auto amp = std::make_unique<BassAmp>();
    check(amp->delaySamples() == 0, "unprepared BassAmp reports zero delaySamples");
    BassAmpSettings s;
    s.on = true;
    s.cabinetOn = true;
    s.model = BassAmpModel::RockStack;
    s.cabinet = BassCabinetModel::Cab810;
    s.oversampling = 2;
    s.gain = nan;
    s.bass = inf;
    s.room = -inf;
    s.mixer.enabled = true;
    s.mixer.di = nan;
    amp->setSettings(s);
    amp->reset();

    std::vector<float> in(64, 0.25f);
    in[0] = nanF;
    in[1] = infF;
    std::vector<float> left(64, 99.0f), right(64, 99.0f);
    amp->process(in.data(), left.data(), right.data(), 64);
    bool prePass = left[0] == 0.0f && right[0] == 0.0f && left[1] == 0.0f && right[1] == 0.0f;
    for (int i = 2; i < 64; ++i)
        prePass = prePass && left[static_cast<size_t>(i)] == 0.25f && right[static_cast<size_t>(i)] == 0.25f;
    check(prePass, "unprepared BassAmp process() safely passes sanitized dry through without crashing");

    amp->prepare(48000.0);
    check(amp->settings().oversampling == 2 && amp->delaySamples() > 0,
          "prepare() preserves pre-prepare oversampling setting");
    const auto cleanSettings = amp->settings();
    amp->setSettings(cleanSettings);
    in[0] = nanF;
    in[1] = infF;
    in[2] = -infF;
    in[3] = 1.0e20f;
    amp->process(in.data(), left.data(), right.data(), 64);
    bool allFinite = true;
    for (int i = 0; i < 64; ++i)
        allFinite = allFinite && std::isfinite(left[static_cast<size_t>(i)])
                 && std::isfinite(right[static_cast<size_t>(i)]);
    check(allFinite, "BassAmp stays finite under NaN/Inf/1e20f input spikes");

    double rms = 0.0;
    for (int b = 0; b < 40; ++b)
    {
        for (int i = 0; i < 64; ++i)
            in[static_cast<size_t>(i)] = 0.2f * std::sin(2.0f * 3.14159265f * 82.4f * (b * 64 + i) / 48000.0f);
        amp->process(in.data(), left.data(), right.data(), 64);
        if (b >= 30)
            for (float v : left)
                rms += static_cast<double>(v) * v;
    }
    check(std::isfinite(rms) && rms > 1e-4, "BassAmp recovers cleanly to normal audio after NaN/Inf spikes");
}

} // namespace

int main()
{
    testBitExactBypass();
    testAmpModelsChannelsCabinetsAndMics();
    testGlitchFreeSwitchingAndRoomWake();
    testGainStagingAndOutputPlacement();
    testMicVolumePanAndPhase();
    testIndependentAmpAndCabinetModes();
    testTenMicsDelaySamplesAndBypassBoundaries();
    testSolidPunchPolyAdaaAliasingAlignmentAndReset();
    testPrePrepareAndNonFinite();
    if (failures == 0)
        std::printf("Basstra.BassAmp: all checks passed\n");
    return failures == 0 ? 0 : 1;
}
