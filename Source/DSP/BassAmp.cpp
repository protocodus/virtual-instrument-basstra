#include "BassAmp.h"

#include "ProtocodusDSP/Math/Builtins.h"
#include "ProtocodusDSP/Math/FastMath.h"
#include "ProtocodusDSP/Rigs/AmpRig.h"

namespace basstra
{
namespace
{
namespace math = protocodus::dsp::math;
namespace filters = protocodus::dsp::filters;
namespace speakers = protocodus::dsp::speakers;
namespace reverbs = protocodus::dsp::reverbs;
namespace mics = protocodus::dsp::microphones;
namespace rigs = protocodus::dsp::rigs;

constexpr double kPi = math::kPi;
constexpr double kGrille = 0.03;

// 15-tap equiripple-windowed Kaiser halfband coefficients (passband < 0.42 Fs,
// stopband rejection > 78 dB; h[7] = 0.5, symmetric odd taps).
constexpr double kHalfbandOdd[4] = {
    0.3156283412490644,
    -0.0972017295909250,
    0.0389103242214628,
    -0.0119910421592616,
};

// Local bass loudspeaker Thiele-Small driver parameters and fitted breakup curves
// (defined locally using ProtocodusDSP::speakers primitives per #17/#21).
constexpr double k15InchSd = kPi * 0.165 * 0.165;
constexpr double k10InchSd = kPi * 0.105 * 0.105;

// 1x15" vintage warm studio driver (8 ohms, Fs 42 Hz, 98.5 dB/W/m)
constexpr speakers::DriverParameters kDriver115 {
    42.0, 6.2, 1.40e-3, 16.5, 0.088, 4.8, k15InchSd
};
constexpr speakers::ConeParameters kCone115 {{
    {filters::Shape::Peak, 75.0, 1.1, 1.8},
    {filters::Shape::Peak, 260.0, 0.9, -1.2},
    {filters::Shape::Peak, 1150.0, 1.4, 3.2},
    {filters::Shape::Peak, 2400.0, 1.8, 4.5},
    {filters::Shape::Peak, 3600.0, 1.2, -4.0},
    {filters::Shape::LowPass, 4400.0, 0.85, 0.0}
}, 6, 0.055, 1100.0};

// 8x10" classic sealed rock driver (each 8-ohm, wired 4 parallel x 2 series = 4 ohms)
constexpr speakers::DriverParameters kDriver810 {
    58.0, 5.8, 0.90e-3, 12.8, 0.036, 4.2, k10InchSd
};
constexpr speakers::ConeParameters kCone810 {{
    {filters::Shape::Peak, 115.0, 1.2, 2.2},
    {filters::Shape::Peak, 520.0, 0.8, 1.4},
    {filters::Shape::Peak, 1650.0, 1.6, 4.8},
    {filters::Shape::Peak, 2900.0, 1.4, 5.2},
    {filters::Shape::Peak, 4200.0, 1.1, -3.5},
    {filters::Shape::LowPass, 5000.0, 0.85, 0.0}
}, 6, 0.040, 1400.0};

// 4x10" crisp modern studio driver (each 8-ohm, wired 2x2 = 8 ohms)
constexpr speakers::DriverParameters kDriver410 {
    48.0, 6.0, 0.85e-3, 13.5, 0.038, 4.5, k10InchSd
};
constexpr speakers::ConeParameters kCone410 {{
    {filters::Shape::Peak, 90.0, 1.0, 1.2},
    {filters::Shape::Peak, 380.0, 0.9, -1.6},
    {filters::Shape::Peak, 1400.0, 1.2, 2.5},
    {filters::Shape::Peak, 3200.0, 1.5, 4.2},
    {filters::Shape::Peak, 5200.0, 1.0, 2.0},
    {filters::Shape::LowPass, 6800.0, 0.78, 0.0}
}, 6, 0.035, 1500.0};

struct BassCabinetGeometry
{
    int cones;
    int arrivalCones;
    double x[8];
    double y[8];
    double z[8];
    double gain[8];
    double depth;
};

// Back of cabinet at y = 1.0 m in kLivingRoom (5 x 4 x 2.5 m).
constexpr BassCabinetGeometry kGeom115 {
    1, 1,
    {2.10}, {1.42}, {0.38}, {1.0},
    0.42
};

// 8x10 fridge: miked top-left cone + top-right sibling + 3 lower horizontal pairs
// (4 sibling baffle arrivals instead of 7, preserving phase & total baffled level).
constexpr BassCabinetGeometry kGeom810 {
    8, 5,
    {1.96, 2.24, 2.10, 2.10, 2.10},
    {1.40, 1.40, 1.40, 1.40, 1.40},
    {0.98, 0.98, 0.72, 0.46, 0.20},
    {1.0,  1.0,  2.0,  2.0,  2.0},
    0.40
};

// 4x10 modern cab (2x2 array, miked upper left)
constexpr BassCabinetGeometry kGeom410 {
    4, 4,
    {1.96, 2.24, 1.96, 2.24},
    {1.42, 1.42, 1.42, 1.42},
    {0.58, 0.58, 0.30, 0.30},
    {1.0,  1.0,  1.0,  1.0},
    0.42
};

const speakers::DriverParameters& driverOf(BassCabinetModel c) noexcept
{
    switch (c)
    {
        case BassCabinetModel::Cab115: return kDriver115;
        case BassCabinetModel::Cab810: return kDriver810;
        default: return kDriver410;
    }
}

const speakers::ConeParameters& coneOf(BassCabinetModel c) noexcept
{
    switch (c)
    {
        case BassCabinetModel::Cab115: return kCone115;
        case BassCabinetModel::Cab810: return kCone810;
        default: return kCone410;
    }
}

speakers::Cabinet boxOf(BassCabinetModel c) noexcept
{
    switch (c)
    {
        case BassCabinetModel::Cab115: return {1, 1, 0.14};
        case BassCabinetModel::Cab810: return {2, 4, 0.025};
        default: return {2, 2, 0.035};
    }
}

const BassCabinetGeometry& geomOf(BassCabinetModel c) noexcept
{
    switch (c)
    {
        case BassCabinetModel::Cab115: return kGeom115;
        case BassCabinetModel::Cab810: return kGeom810;
        default: return kGeom410;
    }
}

BassAmpSettings sanitizeSettings(const BassAmpSettings& s) noexcept
{
    BassAmpSettings out = s;
    auto cleanUnit = [](double v, double fb) noexcept {
        return math::IsFinite(v) ? math::Clamp(v, 0.0, 1.0) : fb;
    };
    const int mdl = static_cast<int>(s.model);
    out.model = mdl >= 0 && mdl <= 2 ? s.model : BassAmpModel::TubeStudio;
    const int ch = static_cast<int>(s.channel);
    out.channel = ch >= 0 && ch <= 2 ? s.channel : BassAmpChannel::Clean;
    const int cab = static_cast<int>(s.cabinet);
    out.cabinet = cab >= 0 && cab <= 2 ? s.cabinet : BassCabinetModel::Cab115;
    out.gain = cleanUnit(s.gain, 0.5);
    out.bass = cleanUnit(s.bass, 0.5);
    out.middle = cleanUnit(s.middle, 0.5);
    out.treble = cleanUnit(s.treble, 0.5);
    out.contour = cleanUnit(s.contour, 0.5);
    out.master = cleanUnit(s.master, 0.5);
    out.room = cleanUnit(s.room, 0.25);
    for (int i = 0; i < 2; ++i)
    {
        auto& m = out.mics[static_cast<size_t>(i)];
        m.type = math::Clamp(m.type, 0, rigs::kMicrophoneTypes - 1);
        m.position = math::IsFinite(m.position) ? math::Clamp(m.position, 0.0, 0.15) : 0.0;
        m.distance = math::IsFinite(m.distance) ? math::Clamp(m.distance, 0.01, 1.0) : 0.03;
        m.angle = math::IsFinite(m.angle) ? math::Clamp(m.angle, 0.0, math::kHalfPi) : 0.0;
    }
    return out;
}

} // namespace

void BassAmp::Halfband2x::reset() noexcept
{
    for (int i = 0; i < 8; ++i)
    {
        upHist[i] = 0.0;
        downEven[i] = 0.0;
        downOdd[i] = 0.0;
    }
    pos = 0;
}

void BassAmp::Halfband2x::up(double x, double& y0, double& y1) noexcept
{
    upHist[pos] = x;
    // Zero-insertion upsampler scaled by 2 for unity DC:
    // y0 = 2 * 0.5 * x[n - 3], y1 = 2 * sum kOdd[m] * (x[n-3-m] + x[n-2+m])?
    // Delay center is 3.5 samples at 1x -> y0 = x[n-3], y1 = 2 * sum kOdd * symmetric pair.
    y0 = upHist[(pos - 3) & 7];
    double s = 0.0;
    for (int m = 0; m < 4; ++m)
    {
        const double a = upHist[(pos - 3 - m) & 7];
        const double b = upHist[(pos - 2 + m) & 7];
        s += kHalfbandOdd[m] * (a + b);
    }
    y1 = 2.0 * s;
    pos = (pos + 1) & 7;
}

double BassAmp::Halfband2x::down(double x0, double x1) noexcept
{
    // Decimation halfband aligned with 2x stream: center tap on even stream
    // combined with weighted odd-lag samples.
    downEven[pos] = x0;
    downOdd[pos] = x1;
    double s = 0.5 * downEven[(pos - 3) & 7];
    for (int m = 0; m < 4; ++m)
    {
        const double a = downOdd[(pos - 3 - m) & 7];
        const double b = downOdd[(pos - 2 + m) & 7];
        s += kHalfbandOdd[m] * (a + b);
    }
    pos = (pos + 1) & 7;
    return s;
}

void BassAmp::prepare(double sampleRate) noexcept
{
    hostRate = math::Clamp(sampleRate, 8000.0, 384000.0);
    oversample2x = hostRate < 88200.0;
    ampRate = oversample2x ? 2.0 * hostRate : hostRate;

    fadeStep = 1.0 / (0.010 * hostRate);
    controlStep = 1.0 / (0.015 * hostRate);
    sagAttack = 1.0 - math::Exp(-1.0 / (0.008 * ampRate));
    sagRelease = 1.0 - math::Exp(-1.0 / (0.140 * ampRate));

    // Build speaker electrical load circuit once: V_amp(1->0) -> Rout(1->2) -> Load(2->0 via 3,4)
    speakerLoad = {};
    speakerLoad.AddVoltageInput(1, 0);
    loadSourceResistanceIdx = speakerLoad.AddResistor(1, 2, 2.2);
    loadParts = speakers::AddLoudspeaker(
        speakerLoad, 2, 0, 3, 4,
        speakers::Load(driverOf(activeSettings.cabinet), boxOf(activeSettings.cabinet)));
    speakerLoad.Prepare(hostRate);

    roomField.Prepare(reverbs::kLivingRoom, hostRate);
    for (int side = 0; side < 2; ++side)
    {
        mics[side].Prepare(*rigs::kMicrophoneList[activeSettings.mics[static_cast<size_t>(side)].type], hostRate);
        micGain[side] = activeSettings.mics[static_cast<size_t>(side)].on ? 1.0 : 0.0;
    }

    targetSettings = sanitizeSettings(targetSettings);
    activeSettings = targetSettings;
    bypassed = !activeSettings.on;
    bypassMix = activeSettings.on ? 1.0 : 0.0;
    gainSmooth = activeSettings.gain;
    masterSmooth = activeSettings.master;
    roomSmooth = activeSettings.room;
    bassSmooth = activeSettings.bass;
    middleSmooth = activeSettings.middle;
    trebleSmooth = activeSettings.treble;
    contourSmooth = activeSettings.contour;
    eqMoving = false;
    fade = 1.0;
    switching = false;
    hold = 0;

    updateSpeakerLoad();
    updateAmpFilters();
    prepareRoom();
    reset();
}

static bool smoothTowards(double& val, double target, double step) noexcept
{
    val += step * (target - val);
    if (protocodus::dsp::math::Abs(target - val) <= 1.0e-5)
        val = target;
    return val != target;
}

void BassAmp::reset() noexcept
{
    halfband.reset();
    inputHpf.Clear();
    subSplitLp.Clear();
    preEmphasis.Clear();
    bassFilter.Clear();
    midFilter.Clear();
    trebleFilter.Clear();
    contourMid.Clear();
    contourHigh.Clear();
    dcBlock.Clear();
    speakerLoad.Reset();
    cone.Clear();
    frontPower.Clear();
    roomField.Clear();
    for (int side = 0; side < 2; ++side)
        wakeMicrophone(side);
    sagEnv = 0.0;
}

void BassAmp::setSettings(const BassAmpSettings& s) noexcept
{
    const BassAmpSettings clean = sanitizeSettings(s);
    targetSettings = clean;

    const bool modelOrCabChanged = clean.model != activeSettings.model
        || clean.channel != activeSettings.channel
        || clean.cabinet != activeSettings.cabinet;

    if (clean.on && bypassed)
    {
        // Waking from cold bypass: apply target topology immediately while muted
        const BassAmpSettings prev = activeSettings;
        activeSettings = clean;
        gainSmooth = clean.gain;
        masterSmooth = clean.master;
        roomSmooth = clean.room;
        bassSmooth = clean.bass;
        middleSmooth = clean.middle;
        trebleSmooth = clean.treble;
        contourSmooth = clean.contour;
        eqMoving = false;
        updateSpeakerLoad();
        updateAmpFilters();
        if (clean.cabinet != prev.cabinet)
            prepareRoom();
        else
            applyMicChanges(prev);
        reset();
        bypassed = false;
        return;
    }

    if (modelOrCabChanged && bypassMix > 0.0)
    {
        switching = true;
    }
    else if (!switching)
    {
        const BassAmpSettings prev = activeSettings;
        const bool cabChanged = clean.cabinet != prev.cabinet;
        const bool modelChanged = clean.model != prev.model || clean.channel != prev.channel;
        const bool eqChanged = clean.bass != bassSmooth || clean.middle != middleSmooth
            || clean.treble != trebleSmooth || clean.contour != contourSmooth;

        activeSettings = clean;
        if (cabChanged || modelChanged)
            updateSpeakerLoad();
        if (modelChanged)
        {
            bassSmooth = clean.bass;
            middleSmooth = clean.middle;
            trebleSmooth = clean.treble;
            contourSmooth = clean.contour;
            eqMoving = false;
            updateAmpFilters();
        }
        else if (eqChanged)
        {
            eqMoving = true;
        }
        if (cabChanged)
            prepareRoom();
        else
            applyMicChanges(prev);
    }
}

void BassAmp::updateSpeakerLoad() noexcept
{
    double rOut = 2.0;
    if (activeSettings.model == BassAmpModel::TubeStudio)
        rOut = 2.4;
    else if (activeSettings.model == BassAmpModel::RockStack)
        rOut = 1.8;
    else
        rOut = 0.25;

    const auto& drv = driverOf(activeSettings.cabinet);
    const auto box = boxOf(activeSettings.cabinet);
    const auto load = speakers::Load(drv, box);
    speakerLoad.SetResistance(loadSourceResistanceIdx, rOut);
    speakers::SetLoudspeaker(speakerLoad, loadParts, load);
    speakerLoad.Update();
    loadVelocityPerVolt = load.velocityPerVolt;
}

void BassAmp::updateToneFilters() noexcept
{
    const double bDb = (bassSmooth - 0.5) * 16.0;
    const double mDb = (middleSmooth - 0.5) * 14.0;
    const double tDb = (trebleSmooth - 0.5) * 16.0;
    const double c = contourSmooth - 0.5; // -0.5 .. +0.5

    if (activeSettings.model == BassAmpModel::TubeStudio)
    {
        bassFilter = filters::Design(filters::Shape::Peak, 65.0, 0.55, bDb, hostRate);
        midFilter = filters::Design(filters::Shape::Peak, 420.0, 0.85, mDb, hostRate);
        trebleFilter = filters::Design(filters::Shape::HighShelf, 1200.0, 0.65, tDb, hostRate);
    }
    else if (activeSettings.model == BassAmpModel::RockStack)
    {
        bassFilter = filters::Design(filters::Shape::Peak, 80.0, 0.6, bDb, hostRate);
        midFilter = filters::Design(filters::Shape::Peak, 540.0, 1.0, mDb + 1.2, hostRate);
        trebleFilter = filters::Design(filters::Shape::HighShelf, 1500.0, 0.7, tDb, hostRate);
    }
    else
    {
        bassFilter = filters::Design(filters::Shape::Peak, 75.0, 0.65, bDb, hostRate);
        midFilter = filters::Design(filters::Shape::Peak, 500.0, 0.9, mDb, hostRate);
        trebleFilter = filters::Design(filters::Shape::HighShelf, 1800.0, 0.7, tDb, hostRate);
    }

    contourMid = filters::Design(filters::Shape::Peak, 400.0, 0.75, -10.0 * c, hostRate);
    contourHigh = filters::Design(filters::Shape::HighShelf, 2200.0, 0.7, 6.0 * c, hostRate);
}

void BassAmp::updateAmpFilters() noexcept
{
    // Tighten ultra-sub rumble cleanly without losing low E (41.2 Hz) or sub B (30.9 Hz)
    inputHpf = filters::Design(filters::Shape::HighPass, 26.0, 0.707, 0.0, ampRate);
    dcBlock = filters::Design(filters::Shape::HighPass, 10.0, 0.707, 0.0, hostRate);
    subSplitLp = filters::Design(filters::Shape::LowPass, 115.0, 0.707, 0.0, ampRate);

    if (activeSettings.model == BassAmpModel::TubeStudio)
    {
        preEmphasis = filters::Design(filters::Shape::Peak, 180.0, 0.7, 1.5, ampRate);
        ampOutGain = 1.0;
    }
    else if (activeSettings.model == BassAmpModel::RockStack)
    {
        preEmphasis = filters::Design(filters::Shape::Peak, 680.0, 0.9, 2.5, ampRate);
        ampOutGain = 1.08;
    }
    else
    {
        preEmphasis = filters::Design(filters::Shape::HighShelf, 1400.0, 0.7, 1.0, ampRate);
        ampOutGain = 0.95;
    }

    updateToneFilters();

    if (activeSettings.channel == BassAmpChannel::Clean)
    {
        chDriveBase = 1.0;
        chDriveSpan = 2.8;
        chSubShare = 0.0;
        chAsym = 0.08;
        chS2Drive = 0.9;
        chLevel = 1.0;
    }
    else if (activeSettings.channel == BassAmpChannel::Overdrive)
    {
        chDriveBase = 2.6;
        chDriveSpan = 8.5;
        chSubShare = 0.25;
        chAsym = 0.16;
        chS2Drive = 1.4;
        chLevel = 0.38;
    }
    else
    {
        chDriveBase = 5.0;
        chDriveSpan = 18.0;
        chSubShare = 0.35;
        chAsym = 0.22;
        chS2Drive = 1.4;
        chLevel = 0.26;
    }
    if (activeSettings.model == BassAmpModel::SolidPunch)
    {
        chAsym *= 0.35;
        chSagCoeffScale = 0.05;
    }
    else
    {
        chSagCoeffScale = 0.18;
    }
}

double BassAmp::micSeparation() const noexcept
{
    const auto& m0 = activeSettings.mics[0];
    const auto& m1 = activeSettings.mics[1];
    const double dx = (-m0.position) - m1.position;
    const double dy = m0.distance - m1.distance;
    return math::Sqrt(dx * dx + dy * dy + 1e-6);
}

void BassAmp::applyMicChanges(const BassAmpSettings& prev) noexcept
{
    bool micChanged = false;
    for (int side = 0; side < 2; ++side)
    {
        const auto& a = prev.mics[static_cast<size_t>(side)];
        const auto& b = activeSettings.mics[static_cast<size_t>(side)];
        if (!(a == b))
        {
            micChanged = true;
            if (b.type != a.type)
                mics[side].Prepare(*rigs::kMicrophoneList[b.type], hostRate);
            aimMicrophone(side);
        }
    }
    if (micChanged)
        roomField.SetSeparation(micSeparation());
}

void BassAmp::prepareRoom() noexcept
{
    const auto& drv = driverOf(activeSettings.cabinet);
    const auto& cn = coneOf(activeSettings.cabinet);
    cone.Prepare(cn, drv, hostRate);
    for (int side = 0; side < 2; ++side)
        aimMicrophone(side);
    roomField.SetSeparation(micSeparation());

    // Calibrated so Clean / 50% knobs on all cabs matches nominal DI level (-11 VU).
    if (activeSettings.cabinet == BassCabinetModel::Cab115)
        outputNormalize = 5.6;
    else if (activeSettings.cabinet == BassCabinetModel::Cab810)
        outputNormalize = 9.4;
    else
        outputNormalize = 10.6;
}

void BassAmp::aimMicrophone(int side) noexcept
{
    const auto& g = geomOf(activeSettings.cabinet);
    const auto& p = activeSettings.mics[static_cast<size_t>(side)];
    const Point3 c0 {g.x[0], g.y[0], g.z[0]};
    const double outwards = side == 0 ? -1.0 : 1.0;
    const Point3 m {
        c0.x + outwards * math::Clamp(p.position, 0.0, 0.15),
        c0.y + kGrille + math::Clamp(p.distance, 0.01, 1.0),
        c0.z
    };
    const double turn = math::Clamp(p.angle, 0.0, math::kHalfPi);
    double sinTurn = 0.0, cosTurn = 0.0;
    math::SinCos(turn, sinTurn, cosTurn);
    const Point3 axis {-outwards * sinTurn, -cosTurn, 0.0};
    const double gradient = rigs::kMicrophoneList[p.type]->gradient;
    auto& mic = mics[side];
    const double refl = reverbs::Reflection(reverbs::kLivingRoom);

    arrivalCount[side] = 0;
    // Direct path to miked cone 0
    {
        const Point3 to {c0.x - m.x, c0.y - m.y, c0.z - m.z};
        const double r = math::Sqrt(to.x * to.x + to.y * to.y + to.z * to.z);
        const double lateral = math::Sqrt(to.x * to.x + to.z * to.z);
        directPath[side].Aim(cone, r, lateral / r, g.gain[0]);
        const double cosOff = (axis.x * to.x + axis.y * to.y + axis.z * to.z) / r;
        mic.SetAngle(cosOff);
        mic.SetNearField(math::Sqrt(r * r + cone.Radius() * cone.Radius()), speakers::kSoundSpeed);
        micMakeup[side] = 1.0 / speakers::PistonLevel(r, cone.Radius());
    }

    // Sibling cones on same baffle (phase/comb interference)
    for (int n = 1; n < g.arrivalCones; ++n)
    {
        const Point3 out {m.x - g.x[n], m.y - g.y[n], m.z - g.z[n]};
        const double r = math::Sqrt(out.x * out.x + out.y * out.y + out.z * out.z);
        const double along = out.y / r; // baffle faces +y
        const double sine = along > 0.0 ? math::Sqrt(math::Max(1.0 - along * along, 0.0)) : 1.0;
        Arrival& a = arrivals[side][arrivalCount[side]++];
        a.path.Aim(cone, r, sine, g.gain[n]);
        const double cosine = -(axis.x * out.x + axis.y * out.y + axis.z * out.z) / r;
        a.pattern = mics::Microphone::Pattern(gradient, cosine);
        a.near = cosine * speakers::kSoundSpeed / r;
        a.reflection = false;
    }

    // Six first reflections of the cabinet centroid off the studio living-room walls/floor/ceiling
    const reverbs::Point centroid {2.10, g.y[0], g.z[0]};
    for (int surface = 0; surface < 6; ++surface)
    {
        const reverbs::Point img = reverbs::Image(reverbs::kLivingRoom, centroid, surface);
        const reverbs::Point facing = reverbs::Turn({0.0, 1.0, 0.0}, surface);
        const Point3 out {m.x - img.x, m.y - img.y, m.z - img.z};
        const double r = math::Sqrt(out.x * out.x + out.y * out.y + out.z * out.z);
        const double along = (facing.x * out.x + facing.y * out.y + facing.z * out.z) / r;
        const double sine = along > 0.0 ? math::Sqrt(math::Max(1.0 - along * along, 0.0)) : 1.0;
        Arrival& a = arrivals[side][arrivalCount[side]++];
        a.path.Aim(cone, r, sine, refl * math::Sqrt(static_cast<double>(g.cones)));
        const double cosine = -(axis.x * out.x + axis.y * out.y + axis.z * out.z) / r;
        a.pattern = mics::Microphone::Pattern(gradient, cosine);
        a.near = cosine * speakers::kSoundSpeed / r;
        a.reflection = true;
    }

    micDiffuseShare[side] = mics::Microphone::Diffuse(gradient);
    if (side == 0)
    {
        const double d0 = math::Sqrt((c0.x - m.x) * (c0.x - m.x) + (c0.y - m.y) * (c0.y - m.y) + (c0.z - m.z) * (c0.z - m.z));
        const double delaySamples = (d0 + reverbs::kLivingRoom.MeanFreePath()) / speakers::kSoundSpeed * hostRate;
        frontPower.Aim(cone, delaySamples, g.cones);
    }
}

void BassAmp::wakeMicrophone(int side) noexcept
{
    mics[side].Clear();
    directPath[side].Clear();
    for (int n = 0; n < arrivalCount[side]; ++n)
        arrivals[side][n].path.Clear();
}

double BassAmp::hearMicrophone(int side, double diffuse) noexcept
{
    double around = (roomSmooth * micDiffuseShare[side]) * diffuse;
    double aroundNear = 0.0;
    const int nArr = arrivalCount[side];
    for (int n = 0; n < nArr; ++n)
    {
        Arrival& a = arrivals[side][n];
        if (a.reflection && roomSmooth == 0.0)
            continue;
        const double p = a.path.Process(cone);
        const double share = a.reflection ? roomSmooth : 1.0;
        around += (share * a.pattern) * p;
        aroundNear += (share * a.near) * p;
    }
    return micMakeup[side] * mics[side].Process(directPath[side].Process(cone), around, aroundNear);
}

double BassAmp::stepPreampSample(double volts) noexcept
{
    const double clean = inputHpf.Process(volts);
    const double emphasized = preEmphasis.Process(clean);

    // Two-stage nonlinear preamp (asymmetric triode/FET -> symmetric saturation)
    const double driveScale = chDriveBase + chDriveSpan * gainSmooth * gainSmooth;
    const double x = emphasized * driveScale;
    const double s1 = math::TanhFast(x + chAsym * x * x / (1.0 + math::Abs(x)));
    const double s2 = math::TanhFast(s1 * chS2Drive);
    double pre = s2;
    if (chSubShare > 0.0)
    {
        const double lowSub = subSplitLp.Process(clean);
        pre = s2 * (1.0 - 0.55 * chSubShare) + chSubShare * lowSub * 1.4;
    }
    pre *= chLevel;

    // Power-amp stage nonlinearity with dynamic B+ sag
    const double masterDrive = (0.35 + 2.6 * masterSmooth * masterSmooth) * ampOutGain;
    const double pwrIn = pre * masterDrive;
    const double sagCoeff = math::Abs(pwrIn) > sagEnv ? sagAttack : sagRelease;
    sagEnv += sagCoeff * (math::Abs(pwrIn) - sagEnv);
    const double sagDrop = 1.0 / (1.0 + chSagCoeffScale * sagEnv);
    return 14.0 * sagDrop * math::TanhFast(pwrIn / (1.0 + 0.12 * sagEnv) * 0.25);
}

void BassAmp::process(const float* in, float* left, float* right, int samples) noexcept
{
    if (!in || !left || !right || samples <= 0)
        return;

    const double targetBypass = targetSettings.on ? 1.0 : 0.0;
    if (bypassed && targetBypass == 0.0)
    {
        for (int i = 0; i < samples; ++i)
        {
            const float v = math::IsFinite(in[i]) ? in[i] : 0.0f;
            left[i] = v;
            right[i] = v;
        }
        return;
    }

    for (int i = 0; i < samples; ++i)
    {
        // Smooth controls and wake room cleanly without stale frozen state
        smoothTowards(gainSmooth, targetSettings.gain, controlStep);
        smoothTowards(masterSmooth, targetSettings.master, controlStep);
        const bool roomWaking = roomSmooth == 0.0 && targetSettings.room > 0.0;
        smoothTowards(roomSmooth, targetSettings.room, controlStep);
        if (roomWaking)
        {
            roomField.Clear();
            for (int side = 0; side < 2; ++side)
                for (int n = 0; n < arrivalCount[side]; ++n)
                    if (arrivals[side][n].reflection)
                        arrivals[side][n].path.Clear();
        }

        // Smooth bypass crossfade
        if (bypassMix < targetBypass)
            bypassMix = math::Min(targetBypass, bypassMix + fadeStep);
        else if (bypassMix > targetBypass)
            bypassMix = math::Max(targetBypass, bypassMix - fadeStep);

        if (bypassMix == 0.0 && targetBypass == 0.0)
        {
            bypassed = true;
            const float v = math::IsFinite(in[i]) ? in[i] : 0.0f;
            left[i] = v;
            right[i] = v;
            continue;
        }

        // Smooth model / channel / cabinet switching fade
        if (switching)
        {
            fade = math::Max(0.0, fade - fadeStep);
            if (fade == 0.0)
            {
                const BassAmpSettings prev = activeSettings;
                const bool cabChanged = targetSettings.cabinet != prev.cabinet;
                activeSettings = targetSettings;
                bassSmooth = activeSettings.bass;
                middleSmooth = activeSettings.middle;
                trebleSmooth = activeSettings.treble;
                contourSmooth = activeSettings.contour;
                eqMoving = false;
                updateSpeakerLoad();
                updateAmpFilters();
                if (cabChanged)
                    prepareRoom();
                else
                    applyMicChanges(prev);
                reset();
                switching = false;
                hold = static_cast<int>(0.025 * hostRate);
            }
        }
        else if (hold > 0)
        {
            --hold;
        }
        else if (fade < 1.0)
        {
            fade = math::Min(1.0, fade + fadeStep);
        }

        if (eqMoving)
        {
            const bool mb = smoothTowards(bassSmooth, activeSettings.bass, controlStep);
            const bool mm = smoothTowards(middleSmooth, activeSettings.middle, controlStep);
            const bool mt = smoothTowards(trebleSmooth, activeSettings.treble, controlStep);
            const bool mc = smoothTowards(contourSmooth, activeSettings.contour, controlStep);
            updateToneFilters();
            eqMoving = mb || mm || mt || mc;
        }

        const double dry = static_cast<double>(math::IsFinite(in[i]) ? in[i] : 0.0f);
        double vAmp = 0.0;
        if (oversample2x)
        {
            double x0 = 0.0, x1 = 0.0;
            halfband.up(dry, x0, x1);
            const double y0 = stepPreampSample(x0);
            const double y1 = stepPreampSample(x1);
            vAmp = halfband.down(y0, y1);
        }
        else
        {
            vAmp = stepPreampSample(dry);
        }

        // Linear 3-band bass tone stack + contour + electro-mechanical speaker load at host rate
        double eq = bassFilter.Process(vAmp);
        eq = midFilter.Process(eq);
        eq = trebleFilter.Process(eq);
        eq = contourMid.Process(eq);
        eq = contourHigh.Process(eq);
        eq = dcBlock.Process(eq);

        speakerLoad.Ready();
        const double vMotional = speakerLoad.Output(loadParts.motional, &eq);
        speakerLoad.Advance(&eq);
        const double coneVel = vMotional * loadVelocityPerVolt;

        cone.Process(coneVel * fade);
        double power = frontPower.Process(cone);
        double diffuse[2] {0.0, 0.0};
        if (roomSmooth > 0.0)
            roomField.Process(power, diffuse[0], diffuse[1]);

        double micOut[2] {0.0, 0.0};
        for (int side = 0; side < 2; ++side)
        {
            const double mTarget = activeSettings.mics[static_cast<size_t>(side)].on ? 1.0 : 0.0;
            const bool waking = micGain[side] == 0.0 && mTarget > 0.0;
            if (micGain[side] < mTarget)
                micGain[side] = math::Min(mTarget, micGain[side] + fadeStep);
            else if (micGain[side] > mTarget)
                micGain[side] = math::Max(mTarget, micGain[side] - fadeStep);
            if (waking)
                wakeMicrophone(side);
            micOut[side] = micGain[side] > 0.0 ? hearMicrophone(side, diffuse[side]) : 0.0;
        }

        const double wetL = outputNormalize * (micGain[0] * micOut[0] + (1.0 - micGain[0]) * micGain[1] * micOut[1]);
        const double wetR = outputNormalize * (micGain[1] * micOut[1] + (1.0 - micGain[1]) * micGain[0] * micOut[0]);

        left[i] = static_cast<float>(dry + bypassMix * (wetL - dry));
        right[i] = static_cast<float>(dry + bypassMix * (wetR - dry));
    }
}

} // namespace basstra
