#include "BassBridge.h"

#include "ProtocodusDSP/Filters/StringIntonation.h"
#include "ProtocodusDSP/Math/Builtins.h"

namespace basstra
{
namespace
{
constexpr double inch = 0.0254;
constexpr int count = BassBridge::stringCount;

// Steel's Young's modulus, as for the strings' stiffness.
constexpr double youngsModulus = protocodus::dsp::filters::kSteelYoungsModulusPa;

// The steel that carries the tension: the core of each wound string, as the
// stiffness of the open string implies it (BassString.cpp). The wraps over it
// add mass but hardly any axial stiffness.
constexpr double loadDiameter[count] = {0.0220 * inch, 0.0211 * inch, 0.0199 * inch, 0.0180 * inch};

// The whole stretched run, tuner post to ball end: the 34 in speaking length,
// about 50 mm from the saddle back to the ball end on a top-loading bridge
// plate, and the headstock run from the nut to its post on a four-in-line
// head, about 45 mm for the E and 40 mm further for each string after it,
// the G's post at the tip. Estimates from the layout (README, Known gaps).
double runLength(int s) noexcept
{
    return BassString::scaleMetres + 0.050 + 0.045 + 0.040 * s;
}

} // namespace

double BassBridge::axialStiffness(int s) noexcept
{
    const int clamped = s < 0 ? 0 : (s >= count ? count - 1 : s);
    return protocodus::dsp::filters::AxialStiffness(loadDiameter[clamped], runLength(clamped), youngsModulus);
}

double BassBridge::restTension(int s) noexcept
{
    const int clamped = s < 0 ? 0 : (s >= count ? count - 1 : s);
    const auto& spec = BassString::construction(clamped);
    return protocodus::dsp::filters::RestTension(BassString::scaleMetres, spec.openHz,
                                                 spec.kilogramsPerMetre);
}

BassBridge::BassBridge() noexcept
{
    bend.fill(1.0);
    for (int s = 0; s < count; ++s)
        solveString(s);
}

void BassBridge::setBend(int stringIndex, double pitchRatio) noexcept
{
    if (stringIndex < 0 || stringIndex >= count)
        return;
    const double clamped
        = protocodus::dsp::math::IsFinite(pitchRatio) && pitchRatio > 1.0
            ? (pitchRatio < 4.0 ? pitchRatio : 4.0)
            : 1.0;
    const std::size_t idx = static_cast<std::size_t>(stringIndex);
    if (clamped == bend[idx])
        return;
    bend[idx] = clamped;
    solveString(stringIndex);
}

void BassBridge::setPress(int stringIndex, double metres) noexcept
{
    if (stringIndex < 0 || stringIndex >= count)
        return;
    const double clamped
        = protocodus::dsp::math::IsFinite(metres) && metres > 0.0
            ? (metres < 0.05 ? metres : 0.05)
            : 0.0;
    const std::size_t idx = static_cast<std::size_t>(stringIndex);
    if (clamped == press[idx])
        return;
    press[idx] = clamped;
    solveString(stringIndex);
}

void BassBridge::solveString(int s) noexcept
{
    // The press adds k x to the tension; a bent string is held at its
    // target over that.
    const size_t k = static_cast<size_t>(s);
    const double t0 = restTension(s);
    const double unbent = t0 + axialStiffness(s) * press[k];
    ratio[k] = bend[k] * bend[k] * unbent / t0;
}

} // namespace basstra
