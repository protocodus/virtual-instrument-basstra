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
    double sr = in.Rate();
    if (!std::isfinite(sr) || sr < 8000.0 || sr > 384000.0)
        sr = 48000.0;
    performer.prepare(sr);

    constexpr std::size_t kMaxBlock = 1024;
    Sentinels<kMaxBlock> sentinels;

    BasstraControls c = performer.controls();
    int ops = 0;
    while (!in.Empty() && ops++ < 256)
    {
        const std::uint8_t op = in.Byte() % 12;
        switch (op)
        {
            case 0: // Keyswitch or playable note on
                performer.noteOn(in.Byte() & 15, static_cast<int>(in.Pick(70)),
                                 static_cast<int>(in.Pick(128)),
                                 static_cast<int>(in.Pick(6)) - 1);
                break;
            case 1: // Note off
                performer.noteOff(in.Byte() & 15, static_cast<int>(in.Pick(70)));
                break;
            case 2: // Pitch bend
                performer.pitchBend(in.Byte() & 15, static_cast<double>(in.Scalar()));
                break;
            case 3: // Mod wheel / channel pressure / sustain
                performer.modWheel(static_cast<double>(in.Scalar()));
                performer.channelPressure(static_cast<double>(in.Scalar()));
                performer.sustain((in.Byte() & 1u) != 0);
                break;
            case 4: // Master tune & allNotesOff
                performer.setMasterTune(static_cast<double>(in.Scalar()) * 100.0);
                if ((in.Byte() & 7u) == 0)
                    performer.allNotesOff();
                break;
            case 5: // Mutate amp settings including extreme/non-finite values
                c.circuit.volume = static_cast<double>(in.Scalar());
                c.circuit.tone = static_cast<double>(in.Scalar());
                c.amp.on = (in.Byte() & 1u) != 0;
                c.amp.cabinetOn = (in.Byte() & 2u) != 0;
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
                c.amp.mics[0].on = (in.Byte() & 1u) != 0;
                c.amp.mics[0].type = static_cast<int>(in.Pick(12));
                c.amp.mics[0].distance = static_cast<double>(in.Scalar());
                c.amp.mics[0].volume = static_cast<double>(in.Scalar());
                c.amp.mics[0].pan = static_cast<double>(in.Scalar());
                c.amp.mics[0].phaseInvert = (in.Byte() & 2u) != 0;
                c.amp.mics[1].on = (in.Byte() & 1u) != 0;
                c.amp.mics[1].type = static_cast<int>(in.Pick(12));
                c.amp.mics[1].volume = static_cast<double>(in.Scalar());
                c.amp.mics[1].pan = static_cast<double>(in.Scalar());
                c.amp.mics[1].phaseInvert = (in.Byte() & 4u) != 0;
                performer.setControls(c);
                break;
            case 6: // Re-prepare at valid random rate
                sr = clampFinite(in.Rate(), 8000.0, 384000.0, 48000.0);
                performer.prepare(sr);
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
                c.playerNoise = static_cast<double>(in.Scalar());
                c.outputDecibels = static_cast<double>(in.Scalar()) * 24.0;
                performer.setControls(c);
                break;
        }
        const std::size_t frames = 1 + (in.Byte() % 256);
        sentinels.Arm();
        performer.render(sentinels.Left(), sentinels.Right(), static_cast<int>(frames));
        sentinels.Check(frames);
    }
    return 0;
}
