#include "DSP/BasstraPerformer.h"
#include "ParameterMatrix.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <memory>
#include <vector>

namespace
{
using namespace basstra;
using namespace protocodus::matrix;

constexpr double kPi = 3.14159265358979323846;

enum ParamIndex : std::size_t
{
    kVolume = 0,
    kTone,
    kPickMetres,
    kPick,
    kStrumSeconds,
    kReleaseNoise,
    kLife,
    kOutputDb,
    kStringAge,
    kLookahead,
    kTimingSync,
    kArticulationTiming,
    kAmpOn,
    kCabOn,
    kAmpModel,
    kAmpChannel,
    kAmpCabinet,
    kAmpGain,
    kAmpBass,
    kAmpMiddle,
    kAmpTreble,
    kAmpContour,
    kAmpMaster,
    kAmpRoom,
    kMic0On,
    kMic0Type,
    kMic0Pos,
    kMic0Dist,
    kMic0Angle,
    kMic0Vol,
    kMic0Pan,
    kMic0Phase,
    kMic1On,
    kMic1Type,
    kMic1Pos,
    kMic1Dist,
    kMic1Angle,
    kMic1Vol,
    kMic1Pan,
    kMic1Phase,
    kBass,
    kBridgeVolume,
    kStringType,
    kParamCount
};

float normRange(double v, double lo, double hi) noexcept
{
    return static_cast<float>(std::clamp((v - lo) / (hi - lo), 0.0, 1.0));
}

double fromRange(float n, double lo, double hi) noexcept
{
    return lo + std::clamp(static_cast<double>(n), 0.0, 1.0) * (hi - lo);
}

int toDiscrete(float n, int steps) noexcept
{
    return std::clamp(static_cast<int>(std::lround(std::clamp(n, 0.0f, 1.0f) * (steps - 1))), 0, steps - 1);
}

float fromDiscrete(int v, int steps) noexcept
{
    return static_cast<float>(v) / static_cast<float>(steps - 1);
}

class BasstraDevice final : public Device
{
public:
    BasstraDevice() { performer.prepare(48000.0); }

    std::vector<Parameter> Parameters() const override
    {
        return {
            {"volume", 0, 1.0f},
            {"tone", 0, 1.0f},
            {"pickMetres", 0, normRange(basstra::BasstraControls {}.pickMetres, 0.025, 0.300)},
            {"pick", 0, 0.5f},
            {"strumSeconds", 0, normRange(0.008, 0.0, 0.040)},
            {"releaseNoise", 0, 0.5f},
            {"life", 0, 0.5f},
            {"outputDecibels", 0, normRange(0.0, -24.0, 12.0)},
            {"stringAge", 0, 0.0f},
            {"lookahead", 2, 0.0f},
            {"timingSync", 2, 0.0f},
            {"articulationTiming", 0, 0.5f},
            {"ampOn", 2, 0.0f},
            {"cabOn", 2, 0.0f},
            {"ampModel", 3, 0.0f},
            {"ampChannel", 3, 0.0f},
            {"ampCabinet", 3, 0.0f},
            {"ampGain", 0, 0.5f},
            {"ampBass", 0, 0.5f},
            {"ampMiddle", 0, 0.5f},
            {"ampTreble", 0, 0.5f},
            {"ampContour", 0, 0.5f},
            {"ampMaster", 0, 0.5f},
            {"ampRoom", 0, 0.25f},
            {"mic0On", 2, 1.0f},
            {"mic0Type", 10, fromDiscrete(5, 10)},
            {"mic0Pos", 0, 0.0f},
            {"mic0Dist", 0, normRange(0.03, 0.01, 1.0)},
            {"mic0Angle", 0, 0.0f},
            {"mic0Vol", 0, normRange(0.0, -24.0, 6.0)},
            {"mic0Pan", 0, normRange(0.0, -1.0, 1.0)},
            {"mic0Phase", 2, 0.0f},
            {"mic1On", 2, 0.0f},
            {"mic1Type", 10, fromDiscrete(6, 10)},
            {"mic1Pos", 0, normRange(0.04, 0.0, 0.15)},
            {"mic1Dist", 0, normRange(0.12, 0.01, 1.0)},
            {"mic1Angle", 0, 0.0f},
            {"mic1Vol", 0, normRange(0.0, -24.0, 6.0)},
            {"mic1Pan", 0, normRange(0.0, -1.0, 1.0)},
            {"mic1Phase", 2, 0.0f},
            {"bass", 2, 0.0f},
            {"bridgeVolume", 0, 1.0f},
            {"stringType", 2, 0.0f},
        };
    }

    int PresetCount() const override { return 3; }

    void Prepare(double sampleRate, int /*maxBlockFrames*/) override
    {
        rate = sampleRate;
        performer.prepare(sampleRate);
        applyControls();
    }

    void LoadPreset(int index) override
    {
        controls = BasstraControls {};
        if (index == 1)
        {
            controls.amp.on = true;
            controls.amp.cabinetOn = true;
            controls.amp.model = BassAmpModel::RockStack;
            controls.amp.channel = BassAmpChannel::Overdrive;
            controls.amp.cabinet = BassCabinetModel::Cab810;
            controls.amp.gain = 0.65;
        }
        else if (index == 2)
        {
            controls.amp.on = true;
            controls.amp.cabinetOn = true;
            controls.amp.model = BassAmpModel::SolidPunch;
            controls.amp.cabinet = BassCabinetModel::Cab410;
            controls.amp.contour = 0.72;
        }
        applyControls();
    }

    float GetParameter(std::size_t index) const override
    {
        switch (index)
        {
            case kVolume: return static_cast<float>(controls.circuit.volume);
            case kTone: return static_cast<float>(controls.circuit.tone);
            case kPickMetres: return normRange(controls.pickMetres, 0.025, 0.300);
            case kPick: return static_cast<float>(controls.pick);
            case kStrumSeconds: return normRange(controls.strumSeconds, 0.0, 0.040);
            case kReleaseNoise: return static_cast<float>(controls.releaseNoise);
            case kLife: return static_cast<float>(controls.life);
            case kOutputDb: return normRange(controls.outputDecibels, -24.0, 12.0);
            case kStringAge: return static_cast<float>(controls.stringAge);
            case kLookahead: return controls.lookahead ? 1.0f : 0.0f;
            case kTimingSync: return controls.timingSync ? 1.0f : 0.0f;
            case kArticulationTiming: return static_cast<float>(controls.articulationTiming);
            case kAmpOn: return controls.amp.on ? 1.0f : 0.0f;
            case kCabOn: return controls.amp.cabinetOn ? 1.0f : 0.0f;
            case kAmpModel: return fromDiscrete(static_cast<int>(controls.amp.model), 3);
            case kAmpChannel: return fromDiscrete(static_cast<int>(controls.amp.channel), 3);
            case kAmpCabinet: return fromDiscrete(static_cast<int>(controls.amp.cabinet), 3);
            case kAmpGain: return static_cast<float>(controls.amp.gain);
            case kAmpBass: return static_cast<float>(controls.amp.bass);
            case kAmpMiddle: return static_cast<float>(controls.amp.middle);
            case kAmpTreble: return static_cast<float>(controls.amp.treble);
            case kAmpContour: return static_cast<float>(controls.amp.contour);
            case kAmpMaster: return static_cast<float>(controls.amp.master);
            case kAmpRoom: return static_cast<float>(controls.amp.room);
            case kMic0On: return controls.amp.mics[0].on ? 1.0f : 0.0f;
            case kMic0Type: return fromDiscrete(controls.amp.mics[0].type, 10);
            case kMic0Pos: return normRange(controls.amp.mics[0].position, 0.0, 0.15);
            case kMic0Dist: return normRange(controls.amp.mics[0].distance, 0.01, 1.0);
            case kMic0Angle: return normRange(controls.amp.mics[0].angle, 0.0, 0.5 * kPi);
            case kMic0Vol: return normRange(20.0 * std::log10(std::max(controls.amp.mics[0].volume, 1.0e-4)), -24.0, 6.0);
            case kMic0Pan: return normRange(controls.amp.mics[0].pan, -1.0, 1.0);
            case kMic0Phase: return controls.amp.mics[0].phaseInvert ? 1.0f : 0.0f;
            case kMic1On: return controls.amp.mics[1].on ? 1.0f : 0.0f;
            case kMic1Type: return fromDiscrete(controls.amp.mics[1].type, 10);
            case kMic1Pos: return normRange(controls.amp.mics[1].position, 0.0, 0.15);
            case kMic1Dist: return normRange(controls.amp.mics[1].distance, 0.01, 1.0);
            case kMic1Angle: return normRange(controls.amp.mics[1].angle, 0.0, 0.5 * kPi);
            case kMic1Vol: return normRange(20.0 * std::log10(std::max(controls.amp.mics[1].volume, 1.0e-4)), -24.0, 6.0);
            case kMic1Pan: return normRange(controls.amp.mics[1].pan, -1.0, 1.0);
            case kMic1Phase: return controls.amp.mics[1].phaseInvert ? 1.0f : 0.0f;
            case kBass: return controls.circuit.bass == BassCircuit::Bass::j ? 1.0f : 0.0f;
            case kBridgeVolume: return static_cast<float>(controls.circuit.bridgeVolume);
            case kStringType: return controls.stringType == BassString::StringType::flatwound ? 1.0f : 0.0f;
            default: return 0.0f;
        }
    }

    void SetParameter(std::size_t index, float n) override
    {
        switch (index)
        {
            case kVolume: controls.circuit.volume = fromRange(n, 0.0, 1.0); break;
            case kTone: controls.circuit.tone = fromRange(n, 0.0, 1.0); break;
            case kPickMetres: controls.pickMetres = fromRange(n, 0.025, 0.300); break;
            case kPick: controls.pick = fromRange(n, 0.0, 1.0); break;
            case kStrumSeconds: controls.strumSeconds = fromRange(n, 0.0, 0.040); break;
            case kReleaseNoise: controls.releaseNoise = fromRange(n, 0.0, 1.0); break;
            case kLife: controls.life = fromRange(n, 0.0, 1.0); break;
            case kOutputDb: controls.outputDecibels = fromRange(n, -24.0, 12.0); break;
            case kStringAge: controls.stringAge = fromRange(n, 0.0, 1.0); break;
            case kLookahead: controls.lookahead = n >= 0.5f; break;
            case kTimingSync: controls.timingSync = n >= 0.5f; break;
            case kArticulationTiming: controls.articulationTiming = fromRange(n, 0.0, 1.0); break;
            case kAmpOn: controls.amp.on = n >= 0.5f; break;
            case kCabOn: controls.amp.cabinetOn = n >= 0.5f; break;
            case kAmpModel: controls.amp.model = static_cast<BassAmpModel>(toDiscrete(n, 3)); break;
            case kAmpChannel: controls.amp.channel = static_cast<BassAmpChannel>(toDiscrete(n, 3)); break;
            case kAmpCabinet: controls.amp.cabinet = static_cast<BassCabinetModel>(toDiscrete(n, 3)); break;
            case kAmpGain: controls.amp.gain = fromRange(n, 0.0, 1.0); break;
            case kAmpBass: controls.amp.bass = fromRange(n, 0.0, 1.0); break;
            case kAmpMiddle: controls.amp.middle = fromRange(n, 0.0, 1.0); break;
            case kAmpTreble: controls.amp.treble = fromRange(n, 0.0, 1.0); break;
            case kAmpContour: controls.amp.contour = fromRange(n, 0.0, 1.0); break;
            case kAmpMaster: controls.amp.master = fromRange(n, 0.0, 1.0); break;
            case kAmpRoom: controls.amp.room = fromRange(n, 0.0, 1.0); break;
            case kMic0On: controls.amp.mics[0].on = n >= 0.5f; break;
            case kMic0Type: controls.amp.mics[0].type = toDiscrete(n, 10); break;
            case kMic0Pos: controls.amp.mics[0].position = fromRange(n, 0.0, 0.15); break;
            case kMic0Dist: controls.amp.mics[0].distance = fromRange(n, 0.01, 1.0); break;
            case kMic0Angle: controls.amp.mics[0].angle = fromRange(n, 0.0, 0.5 * kPi); break;
            case kMic0Vol: controls.amp.mics[0].volume = std::pow(10.0, fromRange(n, -24.0, 6.0) / 20.0); break;
            case kMic0Pan: controls.amp.mics[0].pan = fromRange(n, -1.0, 1.0); break;
            case kMic0Phase: controls.amp.mics[0].phaseInvert = n >= 0.5f; break;
            case kMic1On: controls.amp.mics[1].on = n >= 0.5f; break;
            case kMic1Type: controls.amp.mics[1].type = toDiscrete(n, 10); break;
            case kMic1Pos: controls.amp.mics[1].position = fromRange(n, 0.0, 0.15); break;
            case kMic1Dist: controls.amp.mics[1].distance = fromRange(n, 0.01, 1.0); break;
            case kMic1Angle: controls.amp.mics[1].angle = fromRange(n, 0.0, 0.5 * kPi); break;
            case kMic1Vol: controls.amp.mics[1].volume = std::pow(10.0, fromRange(n, -24.0, 6.0) / 20.0); break;
            case kMic1Pan: controls.amp.mics[1].pan = fromRange(n, -1.0, 1.0); break;
            case kMic1Phase: controls.amp.mics[1].phaseInvert = n >= 0.5f; break;
            case kBass: controls.circuit.bass = n >= 0.5f ? BassCircuit::Bass::j : BassCircuit::Bass::p; break;
            case kBridgeVolume: controls.circuit.bridgeVolume = fromRange(n, 0.0, 1.0); break;
            case kStringType:
                controls.stringType = n >= 0.5f ? BassString::StringType::flatwound
                                                : BassString::StringType::roundwound;
                break;
            default: break;
        }
        applyControls();
    }

    void Process(float* left, float* right, int frames, const Event* events, int eventCount) override
    {
        int cursor = 0;
        for (int i = 0; i < eventCount; ++i)
        {
            const int target = std::clamp(events[i].offset, cursor, frames);
            if (target > cursor)
            {
                performer.render(left + cursor, right + cursor, target - cursor);
                cursor = target;
            }
            const auto b0 = events[i].bytes[0] & 0xF0u;
            const int ch = events[i].bytes[0] & 0x0Fu;
            const int d1 = events[i].size > 1 ? events[i].bytes[1] & 0x7Fu : 0;
            const int d2 = events[i].size > 2 ? events[i].bytes[2] & 0x7Fu : 0;
            // Translate piano-range matrix notes cleanly into bass compass (E1..G3)
            const auto bassNote = [](int n) {
                while (n < 28) n += 12;
                while (n > 55) n -= 12;
                return n;
            };
            if (b0 == 0x90u && d2 > 0)
                performer.noteOn(ch, bassNote(d1), d2);
            else if (b0 == 0x80u || (b0 == 0x90u && d2 == 0))
                performer.noteOff(ch, bassNote(d1));
            else if (b0 == 0xE0u)
            {
                const int raw = (d2 << 7) | d1;
                performer.pitchBend(ch, (static_cast<double>(raw) - 8192.0) / 8192.0);
            }
            else if (b0 == 0xB0u && d1 == 64)
                performer.sustain(d2 >= 64);
            else if (b0 == 0xB0u && d1 == 1)
                performer.modWheel(static_cast<double>(d2) / 127.0);
            else if (b0 == 0xD0u)
                performer.channelPressure(static_cast<double>(d1) / 127.0);
        }
        if (cursor < frames)
            performer.render(left + cursor, right + cursor, frames - cursor);
        constexpr float invFs = static_cast<float>(1.0 / BasstraPerformer::voltsAtFullScale);
        for (int i = 0; i < frames; ++i)
        {
            left[i] *= invFs;
            right[i] *= invFs;
        }
    }

    std::vector<std::uint8_t> SaveState() override
    {
        std::vector<std::uint8_t> out(sizeof(BasstraControls));
        std::memcpy(out.data(), &controls, sizeof(BasstraControls));
        return out;
    }

    void RestoreState(const std::vector<std::uint8_t>& state) override
    {
        if (state.size() == sizeof(BasstraControls))
        {
            std::memcpy(&controls, state.data(), sizeof(BasstraControls));
            applyControls();
        }
    }

    Limits LimitsFor(const Case& c) const override
    {
        Limits lim;
        lim.releaseSeconds = 2.6;
        // The P's Volume, or both of the J's, at 0 silences the bass.
        const auto silent = [](const std::vector<float>& v) {
            return v[kVolume] < 0.01f && (v[kBass] < 0.5f || v[kBridgeVolume] < 0.01f);
        };
        const bool silentVol = silent(c.values) || silent(c.base);
        const bool silentMics = (c.values[kCabOn] > 0.5f && c.values[kMic0On] < 0.5f && c.values[kMic1On] < 0.5f);
        const bool silentAmpControls = c.values[kAmpOn] > 0.5f
            && (c.values[kAmpMaster] < 0.01f || c.values[kAmpGain] < 0.01f);
        if (silentVol || silentMics || silentAmpControls)
            lim.soundsWhileHeld = false;
        return lim;
    }

    ReachRule ReachFor(std::size_t index, float /*value*/) const override
    {
        ReachRule r;
        switch (index)
        {
            case kPickMetres:
                r.reach = Reach::NewNotes;
                r.reason = "Plucking point shapes the strike excitation at note-on";
                return r;
            case kPick:
                r.reach = Reach::NewNotes;
                r.reason = "Plectrum stiffness shapes pick strikes after pick keyswitch";
                r.reach = Reach::Exempt;
                return r;
            case kStrumSeconds:
                r.reach = Reach::NewNotes;
                r.reason = "Strum timing spreads subsequent multi-note attacks";
                return r;
            case kReleaseNoise:
                r.reach = Reach::NewNotes;
                r.reason = "Finger release brush noise triggers on note-off";
                // The brush and the fret chatter sound in the 10 to 30 ms of
                // each release, under the probe's 1.5 s average; the hand's
                // draws are the same at any setting (BasstraPerformer::release),
                // and BasstraPerformerTests' testReleaseNoise hears the scale.
                r.reach = Reach::Exempt;
                return r;
            case kLife:
                // Life scales each stroke's own touch and the fingertip's
                // drag, both drawn as the stroke starts (BasstraPerformer.cpp,
                // strokeGrain, skinDragShare): it shapes the next stroke, not
                // a held note.
                r.reach = Reach::NewNotes;
                r.reason = "Life sets each stroke's scatter and skin drag as it is played";
                return r;
            case kLookahead:
                r.reach = Reach::NewNotes;
                r.reason = "Lookahead buffers subsequent incoming MIDI events";
                return r;
            case kTimingSync:
                r.reach = Reach::NewNotes;
                r.reason = "Articulation timing sync scales subsequent bends, slides, vibrato and strums";
                return r;
            case kArticulationTiming:
                r.reach = Reach::NewNotes;
                r.reason = "Articulation timing scales subsequent bends, slides, vibrato and strums";
                return r;
            case kAmpModel:
                r.with = {{kAmpOn, 1.0f}, {kCabOn, 1.0f}};
                return r;
            case kBridgeVolume:
                // Only the J has a bridge coil.
                r.with = {{kBass, 1.0f}};
                return r;
            case kAmpChannel:
            case kAmpGain:
            case kAmpBass:
            case kAmpMiddle:
            case kAmpTreble:
            case kAmpContour:
            case kAmpMaster:
                r.with = {{kAmpOn, 1.0f}};
                return r;
            case kAmpCabinet:
            case kAmpRoom:
                r.with = {{kCabOn, 1.0f}, {kMic0Dist, 0.35f}};
                return r;
            case kMic0On:
            case kMic0Type:
            case kMic0Pos:
            case kMic0Dist:
            case kMic0Angle:
            case kMic0Vol:
            case kMic0Phase:
            case kMic1On:
                r.with = {{kCabOn, 1.0f}};
                return r;
            case kMic0Pan:
                r.with = {{kCabOn, 1.0f}, {kMic0On, 1.0f}, {kMic1On, 1.0f}};
                return r;
            case kMic1Type:
                r.with = {{kAmpOn, 1.0f}, {kCabOn, 1.0f}, {kMic1On, 1.0f}, {kMic0On, 0.0f},
                          {kAmpChannel, 1.0f}, {kAmpCabinet, 1.0f}, {kAmpTreble, 1.0f}};
                return r;
            case kMic1Pos:
            case kMic1Dist:
            case kMic1Angle:
            case kMic1Vol:
            case kMic1Pan:
            case kMic1Phase:
                r.with = {{kCabOn, 1.0f}, {kMic1On, 1.0f}};
                return r;
            default:
                return r;
        }
    }

private:
    void applyControls() noexcept { performer.setControls(controls); }

    BasstraPerformer performer;
    BasstraControls controls {};
    double rate = 48000.0;
};

} // namespace

int main(int argc, char** argv)
{
    Options opts;
    opts.everyConfiguration = false;
    opts.jobs = 4;
    return Main(argc, argv, [] { return std::make_unique<BasstraDevice>(); }, opts);
}
