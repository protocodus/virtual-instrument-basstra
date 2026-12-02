#include "DSP/BasstraPerformer.h"

#include <cmath>
#include <complex>
#include <cstdio>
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
    BasstraPerformer p, ref;
    p.prepare(kRate);
    ref.prepare(kRate);
    auto c = p.controls();
    c.amp.on = false;
    c.fx.on = false;
    p.setControls(c);

    p.noteOn(0, 33, 100);
    ref.noteOn(0, 33, 100);
    std::vector<float> L(24000), R(24000), M(24000);
    p.render(L.data(), R.data(), 24000);
    ref.render(M.data(), 24000);

    bool exact = true;
    for (int i = 0; i < 24000; ++i)
        if (L[static_cast<size_t>(i)] != R[static_cast<size_t>(i)]
            || L[static_cast<size_t>(i)] != M[static_cast<size_t>(i)])
            exact = false;
    check(exact, "dry DI with amp/fx off passes bit-exact mono to stereo");
}

void testAmpModelsChannelsCabinetsAndMics()
{
    BasstraPerformer di;
    di.prepare(kRate);
    di.noteOn(0, 28, 105);
    std::vector<float> diL(24000), diR(24000);
    di.render(diL.data(), diR.data(), 24000);
    const double diDb = rmsDb(diL, 2000, 20000);

    std::vector<double> ampDb(3);
    for (int m = 0; m < 3; ++m)
    {
        BasstraPerformer p;
        p.prepare(kRate);
        auto c = p.controls();
        c.amp.on = true;
        c.amp.model = static_cast<BassAmpModel>(m);
        c.amp.channel = BassAmpChannel::Clean;
        c.amp.cabinet = static_cast<BassCabinetModel>(m);
        c.amp.mics[0] = {true, 5, 0.0, 0.03, 0.0};
        c.amp.mics[1] = {true, 7, 0.05, 0.14, 0.15};
        p.setControls(c);
        p.noteOn(0, 28, 105);
        std::vector<float> L(24000), R(24000);
        p.render(L.data(), R.data(), 24000);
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
    BasstraPerformer dist;
    dist.prepare(kRate);
    auto cd = dist.controls();
    cd.amp.on = true;
    cd.amp.channel = BassAmpChannel::Distortion;
    cd.amp.gain = 0.85;
    dist.setControls(cd);
    dist.noteOn(0, 28, 105);
    std::vector<float> distL(24000), distR(24000);
    dist.render(distL.data(), distR.data(), 24000);
    const double subDb = bandDb(distL, 35.0, 95.0, 2000, 20000);
    const double gritDb = bandDb(distL, 800.0, 3500.0, 2000, 20000);
    std::printf("Distortion sub(35-95Hz)=%.1f dB, grit(800-3500Hz)=%.1f dB\n", subDb, gritDb);
    check(subDb > gritDb - 3.0, "distortion keeps solid parallel sub-bass weight");
}

void testBassFxAndGlitchFreeSwitching()
{
    // Sub-safe stereo chorus: below 90 Hz strictly mono (L-R near 0), above 250 Hz stereo
    BassFx fx;
    fx.prepare(kRate);
    BassFxSettings s;
    s.on = true;
    s.chorus = 0.8;
    fx.setSettings(s);

    const int n = 24000;
    std::vector<float> L(static_cast<size_t>(n)), R(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i)
    {
        const double t = i / kRate;
        const float sig = static_cast<float>(0.3 * std::sin(2.0 * kPi * 55.0 * t)
                                             + 0.2 * std::sin(2.0 * kPi * 660.0 * t));
        L[static_cast<size_t>(i)] = sig;
        R[static_cast<size_t>(i)] = sig;
    }
    fx.process(L.data(), R.data(), n);
    std::vector<float> diff(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i)
        diff[static_cast<size_t>(i)] = 0.5f * (L[static_cast<size_t>(i)] - R[static_cast<size_t>(i)]);
    const double subDiff = bandDb(diff, 35.0, 90.0, 4000, 16000);
    const double hiDiff = bandDb(diff, 400.0, 1200.0, 4000, 16000);
    std::printf("BassFx chorus L-R: sub(35-90)=%.1f dB, high(400-1200)=%.1f dB\n", subDiff, hiDiff);
    check(hiDiff - subDiff > 18.0, "BassFx chorus keeps sub-bass mono while widening upper harmonics");

    // FET vs Opto compressor reduces peaks cleanly
    BassFxSettings compS;
    compS.on = true;
    compS.comp = 0.9;
    compS.compMode = BassCompMode::Fet;
    fx.reset();
    fx.setSettings(compS);
    std::vector<float> cL(static_cast<size_t>(n), 0.6f), cR(static_cast<size_t>(n), 0.6f);
    for (int i = 0; i < n; ++i)
    {
        const float v = static_cast<float>(0.75 * std::sin(2.0 * kPi * 110.0 * i / kRate));
        cL[static_cast<size_t>(i)] = v;
        cR[static_cast<size_t>(i)] = v;
    }
    fx.process(cL.data(), cR.data(), n);
    check(rmsDb(cL, 12000, 8000) < rmsDb(std::vector<float>(20000, 0.75f / 1.414f), 0, 8000) - 2.0,
          "BassFx compressor reduces sustained level cleanly");

    // Glitch-free automation/switching
    BasstraPerformer p;
    p.prepare(kRate);
    auto ctl = p.controls();
    ctl.amp.on = true;
    ctl.fx.on = true;
    p.setControls(ctl);
    p.noteOn(0, 33, 95);
    std::vector<float> swL(4800), swR(4800);
    p.render(swL.data(), swR.data(), 4800);

    float maxJump = 0.0f;
    for (int step = 0; step < 6; ++step)
    {
        ctl.amp.model = static_cast<BassAmpModel>(step % 3);
        ctl.amp.channel = static_cast<BassAmpChannel>((step + 1) % 3);
        ctl.amp.cabinet = static_cast<BassCabinetModel>((step + 2) % 3);
        ctl.fx.compMode = static_cast<BassCompMode>(step % 2);
        if (step == 4)
            ctl.amp.on = false;
        p.setControls(ctl);
        float prev = swL.back();
        p.render(swL.data(), swR.data(), 4800);
        for (int i = 0; i < 4800; ++i)
        {
            maxJump = std::max(maxJump, std::abs(swL[static_cast<size_t>(i)] - prev));
            prev = swL[static_cast<size_t>(i)];
            check(std::isfinite(swL[static_cast<size_t>(i)]), "switching stays finite");
        }
    }
    std::printf("Glitch-free mode/cab/bypass max sample delta = %.4f V\n", maxJump);
    check(maxJump < 0.8f, "amp/cab/fx switching introduces no hard step glitches");

    // EQ / contour / mic-while-switching / room-wake automation smoothness
    BassAmp amp;
    amp.prepare(kRate);
    BassAmpSettings ampS;
    ampS.on = true;
    ampS.model = BassAmpModel::TubeStudio;
    ampS.channel = BassAmpChannel::Clean;
    ampS.cabinet = BassCabinetModel::Cab115;
    ampS.room = 0.7;
    ampS.mics[0] = {true, 5, 0.0, 0.04, 0.0};
    ampS.mics[1] = {true, 7, 0.08, 0.25, 0.2};
    amp.setSettings(ampS);

    std::vector<float> bufL(4800), bufR(4800);
    // Warm up room FDN and reflection delay lines with loud signal
    for (int i = 0; i < 4800; ++i)
        bufL[static_cast<size_t>(i)] = static_cast<float>(0.4 * std::sin(2.0 * kPi * 110.0 * i / kRate));
    amp.process(bufL.data(), bufL.data(), bufR.data(), 4800);

    // Silence input and drop room to 0 for 0.2 s so any stale FDN state would stay frozen if not cleared
    std::vector<float> zeros(4800, 0.0f);
    ampS.room = 0.0;
    amp.setSettings(ampS);
    amp.process(zeros.data(), bufL.data(), bufR.data(), 4800);
    amp.process(zeros.data(), bufL.data(), bufR.data(), 4800);

    // Wake room back up under silent input: must stay silent (< -80 dBV), zero stale reverb burst
    ampS.room = 0.85;
    amp.setSettings(ampS);
    amp.process(zeros.data(), bufL.data(), bufR.data(), 4800);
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
    amp.setSettings(ampS);
    for (int i = 0; i < 4800; ++i)
        bufL[static_cast<size_t>(i)] = static_cast<float>(0.3 * std::sin(2.0 * kPi * 98.0 * i / kRate));
    amp.process(bufL.data(), bufL.data(), bufR.data(), 4800);
    float eqPrev2 = bufL[4798];
    float eqPrev = bufL[4799];
    ampS.bass = 1.0;
    ampS.middle = 0.0;
    ampS.treble = 1.0;
    ampS.contour = 1.0;
    amp.setSettings(ampS);
    float eqMaxJump = 0.0f;
    float eqMaxSecondDiff = 0.0f;
    for (int i = 0; i < 4800; ++i)
    {
        const float in = static_cast<float>(0.3 * std::sin(2.0 * kPi * 98.0 * (4800 + i) / kRate));
        float outL = 0.0f, outR = 0.0f;
        amp.process(&in, &outL, &outR, 1);
        eqMaxJump = std::max(eqMaxJump, std::abs(outL - eqPrev));
        eqMaxSecondDiff = std::max(eqMaxSecondDiff, std::abs(outL - 2.0f * eqPrev + eqPrev2));
        eqPrev2 = eqPrev;
        eqPrev = outL;
    }
    // Also queue a model switch + concurrent mic type/position change while keeping same cabinet
    ampS.model = BassAmpModel::RockStack;
    ampS.mics[0] = {true, 6, 0.12, 0.30, 0.5};
    amp.setSettings(ampS);
    amp.process(zeros.data(), bufL.data(), bufR.data(), 4800);
    std::printf("EQ step max sample delta = %.4f V, 2nd diff = %.4f V\n", eqMaxJump, eqMaxSecondDiff);
    check(eqMaxJump < 0.12f && eqMaxSecondDiff < 0.025f, "EQ and contour automation stays click-free");
    for (int i = 0; i < 4800; ++i)
        check(std::isfinite(bufL[static_cast<size_t>(i)]) && std::isfinite(bufR[static_cast<size_t>(i)]),
              "mic update during model switch without cabinet change stays finite");
}

} // namespace

int main()
{
    testBitExactBypass();
    testAmpModelsChannelsCabinetsAndMics();
    testBassFxAndGlitchFreeSwitching();
    if (failures == 0)
        std::printf("Basstra.BassAmpAndFx: all checks passed\n");
    return failures == 0 ? 0 : 1;
}
