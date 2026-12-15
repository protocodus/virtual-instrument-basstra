// Renders a MIDI file through the bass performer to a mono 32-bit float WAV,
// for listening and for measuring the model against recordings. Every render
// is local material: write it outside the checkout.
//
//   RenderBasstra [--rate HZ] [--volume 0-1] [--tone 0-1] [--pick METRES]
//                 [--lookahead] [--tab] [--palm 0-1] [--tail SECONDS]
//                 [--string-age 0-1] [--flatwound] [--life 0-1] [--bass p|j]
//                 [--bridge-volume 0-1] <in.mid> <out.wav>
//
// --volume and --tone turn the bass's knobs (1 is full up); on the J
// --volume is the neck coil's Volume and --bridge-volume the bridge coil's.
// --bass picks the P (the default) or the J.
// --string-age sets how worn the strings are, 0 fresh (the default) to 1
// worn (BasstraControls::stringAge).
// --life sets how much the hands and strings move that no note asks for,
// 0 none to 1 (BasstraControls::life); left out, its default.
// --tab plays each note on the string its MIDI channel names, channel 1 the
// low E to 4 the G, as a transcription with string numbers asks.

#include "../Source/DSP/BasstraPerformer.h"
#include "PresetDemoRenderer.h"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>

namespace
{
void writeWav(const char* path, const std::vector<float>& samples, int rate)
{
    std::ofstream file(path, std::ios::binary);
    const auto put = [&](std::uint32_t v, int bytes) {
        for (int i = 0; i < bytes; ++i)
            file.put(static_cast<char>((v >> (8 * i)) & 0xFF));
    };
    const std::uint32_t dataBytes = static_cast<std::uint32_t>(samples.size() * 4);
    file.write("RIFF", 4);
    put(36 + dataBytes, 4);
    file.write("WAVEfmt ", 8);
    put(16, 4);
    put(3, 2); // IEEE float
    put(1, 2);
    put(static_cast<std::uint32_t>(rate), 4);
    put(static_cast<std::uint32_t>(rate * 4), 4);
    put(4, 2);
    put(32, 2);
    file.write("data", 4);
    put(dataBytes, 4);
    file.write(reinterpret_cast<const char*>(samples.data()), static_cast<std::streamsize>(dataBytes));
}
} // namespace

int main(int argc, char** argv)
{
    int rate = 48000;
    double volume = 1.0, tone = 1.0, bridgeVolume = 1.0;
    bool jazz = false;
    double pick = -1.0, tail = 2.0, palm = -1.0, stringAge = 0.0, life = -1.0;
    bool lookahead = false, tab = false, flatwound = false;
    std::vector<const char*> paths;
    for (int i = 1; i < argc; ++i)
    {
        const std::string a = argv[i];
        if (a == "--rate" && i + 1 < argc)
            rate = std::atoi(argv[++i]);
        else if (a == "--bass" && i + 1 < argc)
            jazz = std::string(argv[++i]) == "j";
        else if (a == "--bridge-volume" && i + 1 < argc)
            bridgeVolume = std::atof(argv[++i]);
        else if (a == "--volume" && i + 1 < argc)
            volume = std::atof(argv[++i]);
        else if (a == "--tone" && i + 1 < argc)
            tone = std::atof(argv[++i]);
        else if (a == "--pick" && i + 1 < argc)
            pick = std::atof(argv[++i]);
        else if (a == "--palm" && i + 1 < argc)
            palm = std::atof(argv[++i]);
        else if (a == "--tail" && i + 1 < argc)
            tail = std::atof(argv[++i]);
        else if (a == "--string-age" && i + 1 < argc)
            stringAge = std::atof(argv[++i]);
        else if (a == "--flatwound")
            flatwound = true;
        else if (a == "--life" && i + 1 < argc)
            life = std::atof(argv[++i]);
        else if (a == "--lookahead")
            lookahead = true;
        else if (a == "--tab")
            tab = true;
        else
            paths.push_back(argv[i]);
    }
    if (paths.size() != 2 || volume < 0.0 || volume > 1.0 || tone < 0.0 || tone > 1.0
        || !(stringAge >= 0.0 && stringAge <= 1.0) || life > 1.0)
    {
        std::fprintf(stderr, "usage: RenderBasstra [--rate HZ] [--volume 0-1] [--tone 0-1] [--pick METRES] "
                             "[--lookahead] [--tab] [--palm 0-1] [--tail SECONDS] [--string-age 0-1] "
                             "[--flatwound] [--life 0-1] <in.mid> <out.wav>\n");
        return 2;
    }
    const auto midi = protocodus::demos::ReadMidi(paths[0]);

    basstra::BasstraPerformer performer;
    performer.prepare(rate);
    basstra::BasstraControls controls;
    controls.circuit.volume = volume;
    controls.circuit.tone = tone;
    controls.circuit.bridgeVolume = bridgeVolume;
    controls.circuit.bass = jazz ? basstra::BassCircuit::Bass::j : basstra::BassCircuit::Bass::p;
    if (pick > 0.0)
        controls.pickMetres = pick;
    controls.lookahead = lookahead;
    controls.stringAge = stringAge;
    controls.stringType = flatwound ? basstra::BassString::StringType::flatwound
                                    : basstra::BassString::StringType::roundwound;
    if (life >= 0.0)
        controls.life = life;
    performer.setControls(controls);
    if (palm >= 0.0)
        performer.modWheel(palm);

    const double end = (midi.empty() ? 0.0 : midi.back().seconds) + tail;
    const auto total = static_cast<std::int64_t>(end * rate) + performer.latencySamples();
    std::vector<float> out(static_cast<size_t>(total));
    std::int64_t done = 0;
    size_t next = 0;
    constexpr int block = 256;
    while (done < total)
    {
        while (next < midi.size() && static_cast<std::int64_t>(midi[next].seconds * rate) <= done)
        {
            const auto& m = midi[next++];
            const int status = m.bytes[0] & 0xF0, channel = m.bytes[0] & 0x0F;
            if (status == 0x90)
                performer.noteOn(channel, m.bytes[1], m.bytes[2], tab && channel < basstra::BasstraEngine::stringCount ? channel : -1);
            else if (status == 0x80)
                performer.noteOff(channel, m.bytes[1]);
            else if (status == 0xE0)
                performer.pitchBend(channel, ((m.bytes[2] << 7 | m.bytes[1]) - 8192) / 8192.0);
            else if (status == 0xB0 && m.bytes[1] == 1)
                performer.modWheel(m.bytes[2] / 127.0);
            else if (status == 0xD0)
                performer.channelPressure(m.bytes[1] / 127.0);
            else if (status == 0xB0 && m.bytes[1] == 64)
                performer.sustain(m.bytes[2] >= 64);
        }
        std::int64_t n = total - done < block ? total - done : block;
        if (next < midi.size())
        {
            const auto at = static_cast<std::int64_t>(midi[next].seconds * rate);
            if (at > done && at - done < n)
                n = at - done;
        }
        performer.render(out.data() + done, static_cast<int>(n));
        done += n;
    }
    // The lookahead's latency comes off the front, as a host compensates it.
    out.erase(out.begin(), out.begin() + performer.latencySamples());
    writeWav(paths[1], out, rate);
    return 0;
}
