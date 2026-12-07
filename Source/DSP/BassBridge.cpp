#include "BassBridge.h"

#include "ProtocodusDSP/Math/Builtins.h"

namespace basstra
{
namespace
{
constexpr double pi = protocodus::dsp::math::kPi;
constexpr double inch = 0.0254;
constexpr int count = BassBridge::stringCount;

// Steel's Young's modulus, as for the strings' stiffness.
constexpr double youngsModulus = 207e9;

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
    const double d = loadDiameter[s];
    return youngsModulus * pi * d * d / 4.0 / runLength(s);
}

double BassBridge::restTension(int s) noexcept
{
    const auto& spec = BassString::construction(s);
    const double c = 2.0 * BassString::scaleMetres * spec.openHz;
    return spec.kilogramsPerMetre * c * c;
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
    bend[static_cast<size_t>(stringIndex)]
        = protocodus::dsp::math::IsFinite(pitchRatio) && pitchRatio > 1.0 ? pitchRatio : 1.0;
    solveString(stringIndex);
}

void BassBridge::setPress(int stringIndex, double metres) noexcept
{
    if (stringIndex < 0 || stringIndex >= count)
        return;
    press[static_cast<size_t>(stringIndex)]
        = protocodus::dsp::math::IsFinite(metres) && metres > 0.0 ? metres : 0.0;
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
