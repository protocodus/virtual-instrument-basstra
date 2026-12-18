#pragma once

#include "BassString.h"

#include <array>
#include <cstddef>

namespace basstra
{

// The fixed bridge: each string over its own saddle on a plate screwed to the
// body, so nothing one string pulls reaches another's tension. A fretting
// finger's press and a finger bend retune only their own string, each by its
// own axial stiffness.
class BassBridge
{
public:
    static constexpr int stringCount = BassString::stringCount;

    BassBridge() noexcept;

    // A finger holds this string bent to `pitchRatio` times the pitch it
    // would have unbent. 1 lifts it.
    void setBend(int stringIndex, double pitchRatio) noexcept;
    double bendRatio(int stringIndex) const noexcept
    {
        return (stringIndex >= 0 && stringIndex < stringCount)
            ? bend[static_cast<std::size_t>(stringIndex)]
            : 1.0;
    }
    // A fretting finger stretches this string by `metres` as it presses it
    // onto the fret; 0 lifts it. Its tension rises by its axial stiffness
    // times that.
    void setPress(int stringIndex, double metres) noexcept;
    double pressMetres(int stringIndex) const noexcept
    {
        return (stringIndex >= 0 && stringIndex < stringCount)
            ? press[static_cast<std::size_t>(stringIndex)]
            : 0.0;
    }

    // Each string's tension over its tension at rest, unbent.
    double tensionRatio(int stringIndex) const noexcept
    {
        return (stringIndex >= 0 && stringIndex < stringCount)
            ? ratio[static_cast<std::size_t>(stringIndex)]
            : 1.0;
    }

    // Axial stiffness of a string from tuner post to ball end, N/m, and its
    // tension at rest, N.
    static double axialStiffness(int stringIndex) noexcept;
    static double restTension(int stringIndex) noexcept;

private:
    void solveString(int stringIndex) noexcept;

    std::array<double, stringCount> bend {};
    std::array<double, stringCount> press {};
    std::array<double, stringCount> ratio {};
};

} // namespace basstra
