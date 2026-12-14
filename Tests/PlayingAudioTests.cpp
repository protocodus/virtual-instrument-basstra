// Render through the playing hand, strings, pickups, circuit and output stage.
// Only relative levels and pitch matter here. A uniform output trim cannot fix
// a missing attack, a ringing fret impact or a detuned low B.
#include "DSP/BasstraPerformer.h"
#include "ProtocodusDSP/Spectral/Fft.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <numeric>
#include <vector>

namespace
{
using Bass = basstra::BassCircuit::Bass;
using Player = basstra::BasstraPerformer;
using protocodus::dsp::spectral::BuildHannWindow;
using protocodus::dsp::spectral::RealFft;

std::vector<float> stroke(Bass bass, int style, int note, int string, int velocity,
                          int rate, int oversampling, int samples)
{
    auto player = std::make_unique<Player>();
    player->prepare(rate);
    basstra::BasstraControls controls;
    controls.circuit.bass = bass;
    controls.oversampling = oversampling;
    player->setControls(controls);
    player->noteOn(0, style, 100);
    if (style != Player::popKey)
        player->noteOff(0, style);
    player->noteOn(0, note, velocity, string);
    std::vector<float> x(samples);
    for (int i = 0; i < samples; i += 64)
        player->render(x.data() + i, std::min(64, samples - i));
    return x;
}

bool valid(const std::vector<float>& x)
{
    return std::all_of(x.begin(), x.end(), [](float v) { return std::isfinite(v); })
        && std::any_of(x.begin(), x.end(), [](float v) { return std::abs(v) > 1e-5f; });
}

// Power at 2.5–6 kHz in 10 ms periodic Hann windows, 5 ms apart at 48 kHz.
// A frame has 480 samples, is padded to 512 and has window energy 180.
double treble(const float* x, int length)
{
    RealFft<double, 512> fft;
    std::array<double, 480> window {};
    std::array<double, 512> frame {};
    std::array<double, 257> re {}, im {};
    BuildHannWindow(window.data(), window.size());
    double sum = 0.0;
    int count = 0;
    for (int start = 0; start + 480 <= length; start += 240)
    {
        for (int i = 0; i < 480; ++i)
            frame[i] = x[start + i] * window[i];
        fft.Forward(frame.data(), re.data(), im.data());
        for (int bin = 27; bin < 64; ++bin)
            sum += re[bin] * re[bin] + im[bin] * im[bin];
        ++count;
    }
    return 2.0 * sum / (512.0 * 180.0 * count);
}

double median(std::array<double, 12> levels)
{
    std::sort(levels.begin(), levels.end());
    return (levels[5] + levels[6]) * 0.5;
}

// IDMT-SMT-Bass, PS/ST and PS/SP, nine takes per string and fret (analysis
// only). Across these 12 positions the median treble drop is 28.6/24.9 dB,
// the 5th percentile 16.0/14.7. Require a fivefold drop in RMS, a clear
// initial impact and less than 0.1% of held power in this band. See
// Docs/validation/string-contact-2026-12-13.md for the two pickup voicings.
bool impactDecay(Bass bass, int style)
{
    std::array<double, 12> attacks {}, tails {}, drops {};
    int n = 0;
    for (int string = 0; string < 4; ++string)
        for (int fret : {0, 5, 12})
        {
            const auto x = stroke(bass, style, 28 + 5 * string + fret, string, 80, 48000, 1, 24000);
            if (!valid(x))
                return false;
            double peak = 0.0;
            for (float sample : x)
                peak = std::max(peak, std::abs(static_cast<double>(sample)));
            const auto onset = std::find_if(x.begin(), x.end(),
                [peak](float v) { return std::abs(v) > 0.08 * peak; });
            if (x.end() - onset < 20400)
                return false;
            const float* attack = &*onset;
            const float* held = attack + 8400; // 175–425 ms after onset
            const double body = std::inner_product(held, held + 12000, held, 0.0) / 12000.0;
            const double early = treble(attack, 1680); // first 35 ms
            const double late = treble(held, 12000);
            if (!(body > 0.0 && early > 0.0 && late > 0.0))
                return false;
            attacks[n] = 10.0 * std::log10(early / body);
            tails[n] = 10.0 * std::log10(late / body);
            drops[n++] = 10.0 * std::log10(early / late);
        }
    const double attack = median(attacks), held = median(tails), drop = median(drops);
    std::printf("%c %s, 2.5-6 kHz relative to held signal: attack %.1f, held %.1f, drop %.1f dB\n",
                bass == Bass::p ? 'P' : 'J', style == Player::slapKey ? "slap" : "pop", attack, held, drop);
    return attack > -30.0 && attack < -4.0 && held < -30.0 && drop > 14.0;
}

// At 384 kHz internally the lowest strings need more than a rail for
// their tension history. Check the actual pitch coming out of the jack.
// Same 210–770 ms window as the Rack validation. Fit the log power around
// the peak near the expected frequency. Keep the FFT off the test stack.
bool lowNotes()
{
    using Fft = RealFft<double, 131072>;
    auto fft = std::make_unique<Fft>();
    std::vector<double> frame(Fft::kSize), re(Fft::kBins), im(Fft::kBins);
    constexpr int first = 20160, length = 53760;
    std::vector<double> window(length);
    BuildHannWindow(window.data(), length, false);
    for (int key : {23, 25, 28, 33})
    {
        const double bin = 440.0 * std::exp2((key - 69) / 12.0) * Fft::kSize / 96000.0;
        double reference = 0.0;
        for (int factor : {1, 4})
        {
            const auto x = stroke(Bass::p, Player::fingerKey, key, -1, 77, 96000, factor, first + length);
            if (!valid(x))
                return false;
            for (int i = 0; i < length; ++i)
                frame[i] = window[i] * x[first + i];
            fft->Forward(frame.data(), re.data(), im.data());
            const auto power = [&](int i) { return re[i] * re[i] + im[i] * im[i]; };
            const int nearBin = static_cast<int>(std::round(bin));
            int peak = nearBin;
            for (int i : {nearBin - 1, nearBin + 1})
                if (power(i) > power(peak))
                    peak = i;
            const double a = std::log(power(peak - 1)), b = std::log(power(peak)), c = std::log(power(peak + 1));
            const double offset = 0.5 * (a - c) / (a + c - 2.0 * b);
            const double cents = 1200.0 * std::log2((peak + offset) / bin);
            std::printf("MIDI %d at 96 kHz %dx: %+.3f cents\n", key, factor, cents);
            if (factor == 1)
                reference = cents;
            if (!(std::abs(cents) < 0.5 && std::abs(cents - reference) < 0.1))
                return false;
        }
    }
    return true;
}
} // namespace

int main()
{
    bool ok = lowNotes();
    for (auto bass : {Bass::p, Bass::j})
        for (int style : {Player::slapKey, Player::popKey})
            ok = impactDecay(bass, style) && ok;
    return ok ? 0 : 1;
}
