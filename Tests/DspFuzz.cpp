#include "DSP/BasstraPerformer.h"
#include "FuzzHarness.h"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace
{
using namespace basstra;
using namespace protocodus::fuzz;

double clampFinite(double x, double lo, double hi, double fb)
{
    return std::isfinite(x) ? std::clamp(x, lo, hi) : fb;
}

} // namespace

extern "C" int LLVMFuzzerTestOneInput(const std::uint8_t* data, std::size_t size)
{
    Input in {data, size};
    BasstraPerformer performer;
    // Allow pre-prepare calls and raw sample rates so host edge contracts stay exercised.
    if ((in.Byte() & 3u) == 0)
    {
        performer.modWheel(static_cast<double>(in.Scalar()));
        performer.noteOn(0, 33, 80);
        std::array<float, 32> preL {}, preR {};
        performer.render(preL.data(), preR.data(), 32);
        for (int i = 0; i < 32; ++i)
            Require(preL[static_cast<size_t>(i)] == 0.0f && preR[static_cast<size_t>(i)] == 0.0f);
    }
    double sr = in.Rate();
    performer.prepare(sr);

    constexpr std::size_t kMaxBlock = 1024;
    Sentinels<kMaxBlock> sentinels;

    BasstraControls c = performer.controls();
    int ops = 0;
    while (!in.Empty() && ops++ < 256)
    {
        const std::uint8_t op = in.Byte() % 13;
        switch (op)
        {
            case 0: // Keyswitch, upper, or negative MIDI note on
                performer.noteOn(in.Byte() & 15, static_cast<int>(in.Pick(136)) - 5,
                                 static_cast<int>(in.Pick(128)),
                                 static_cast<int>(in.Pick(6)) - 1);
                break;
            case 1: // Note off
                performer.noteOff(in.Byte() & 15, static_cast<int>(in.Pick(136)) - 5);
                break;
            case 2: // Pitch bend
                performer.pitchBend(in.Byte() & 15, static_cast<double>(in.Scalar()));
                break;
            case 3: // Mod wheel / channel pressure / sustain
                performer.modWheel(static_cast<double>(in.Scalar()));
                performer.channelPressure(static_cast<double>(in.Scalar()));
                performer.sustain((in.Byte() & 1u) != 0);
                break;
            case 4: // Master tune, tempo, & allNotesOff
                performer.setMasterTune(static_cast<double>(in.Scalar()) * 100.0);
                performer.setTempoBpm(static_cast<double>(in.Scalar()) * 240.0);
                if ((in.Byte() & 7u) == 0)
                    performer.allNotesOff();
                break;
            case 5: // Mutate circuit, amp, mics, mixer & EQ settings including extreme/non-finite values
                c.circuit.volume = static_cast<double>(in.Scalar());
                c.circuit.tone = static_cast<double>(in.Scalar());
                c.circuit.bridgeVolume = static_cast<double>(in.Scalar());
                c.circuit.bass = (in.Byte() & 1u) != 0 ? BassCircuit::Bass::j : BassCircuit::Bass::p;
                c.oversampling = static_cast<int>(in.Pick(5));
                c.stringType = (in.Byte() & 1u) != 0
                    ? BassString::StringType::flatwound : BassString::StringType::roundwound;
                c.stringAge = static_cast<double>(in.Scalar());
                c.amp.on = (in.Byte() & 1u) != 0;
                c.amp.cabinetOn = (in.Byte() & 2u) != 0;
                c.amp.oversampling = c.oversampling;
                c.amp.model = static_cast<BassAmpModel>(in.Pick(5));
                c.amp.channel = static_cast<BassAmpChannel>(in.Pick(5));
                c.amp.cabinet = static_cast<BassCabinetModel>(in.Pick(5));
                c.amp.gain = static_cast<double>(in.Scalar());
                c.amp.bass = static_cast<double>(in.Scalar());
                c.amp.middle = static_cast<double>(in.Scalar());
                c.amp.treble = static_cast<double>(in.Scalar());
                c.amp.contour = static_cast<double>(in.Scalar());
                c.amp.master = static_cast<double>(in.Scalar());
                c.amp.room = static_cast<double>(in.Scalar());
                for (int m = 0; m < 2; ++m)
                {
                    auto& mic = c.amp.mics[static_cast<size_t>(m)];
                    mic.on = (in.Byte() & 1u) != 0;
                    mic.type = static_cast<int>(in.Pick(12));
                    mic.position = static_cast<double>(in.Scalar());
                    mic.distance = static_cast<double>(in.Scalar());
                    mic.angle = static_cast<double>(in.Scalar());
                    mic.volume = static_cast<double>(in.Scalar());
                    mic.pan = static_cast<double>(in.Scalar());
                    mic.phaseInvert = (in.Byte() & 2u) != 0;
                }
                c.amp.mixer.enabled = (in.Byte() & 1u) != 0;
                c.amp.mixer.di = static_cast<double>(in.Scalar());
                c.amp.mixer.amp = static_cast<double>(in.Scalar());
                c.amp.mixer.cab = static_cast<double>(in.Scalar());
                c.amp.mixer.followChain = (in.Byte() & 2u) != 0;
                c.amp.inputEq.low = static_cast<double>(in.Scalar());
                c.amp.inputEq.high = static_cast<double>(in.Scalar());
                c.amp.cabEq.low = static_cast<double>(in.Scalar());
                c.amp.cabEq.high = static_cast<double>(in.Scalar());
                performer.setControls(c);
                break;
            case 6: // Re-prepare at raw host rate
                performer.prepare(in.Rate());
                break;
            case 7:
                performer.reset();
                break;
            default:
                c.lookahead = (in.Byte() & 1u) != 0;
                c.pickMetres = static_cast<double>(in.Scalar());
                c.pick = static_cast<double>(in.Scalar());
                c.strumSeconds = static_cast<double>(in.Scalar());
                c.releaseNoise = static_cast<double>(in.Scalar());
                c.life = static_cast<double>(in.Scalar());
                c.outputDecibels = static_cast<double>(in.Scalar()) * 24.0;
                c.timingSync = (in.Byte() & 1u) != 0;
                c.articulationTiming = static_cast<double>(in.Scalar());
                performer.setControls(c);
                break;
        }
        const std::size_t frames = 1 + (in.Byte() % 256);
        Require(performer.latencySamples() >= 0 && performer.limiterDelay() >= 0 && performer.ampDelay() >= 0);
        if ((in.Byte() & 3u) == 0)
        {
            // Also fuzz mono render(out, frames) and Taps recording feeds
            std::array<float, 256> mono {};
            performer.render(mono.data(), static_cast<int>(frames));
            for (std::size_t i = 0; i < frames; ++i)
                Require(std::isfinite(mono[i]));
        }
        else
        {
            std::array<float, 256> p0L {}, p0R {}, p1L {}, p1R {}, diL {}, diR {};
            BasstraPerformer::Taps taps {};
            if ((in.Byte() & 1u) != 0)
            {
                taps.pickups[0] = {p0L.data(), p0R.data()};
                taps.pickups[2] = {p1L.data(), p1R.data()};
                taps.rig.di = {diL.data(), diR.data()};
            }
            sentinels.Arm();
            performer.render(sentinels.Left(), sentinels.Right(), static_cast<int>(frames), taps);
            sentinels.Check(frames);
            for (std::size_t i = 0; i < frames; ++i)
                Require(std::isfinite(sentinels.Left()[i]) && std::isfinite(sentinels.Right()[i])
                        && std::isfinite(p0L[i]) && std::isfinite(p0R[i])
                        && std::isfinite(p1L[i]) && std::isfinite(p1R[i])
                        && std::isfinite(diL[i]) && std::isfinite(diR[i]));
        }
    }
    return 0;
}
