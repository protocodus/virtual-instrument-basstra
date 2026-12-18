// The fixed bridge: every string has its own tension at rest, a bend reaches
// its target pitch, a fretting finger's stretch raises its own string by its
// stiffness, and nothing one string does moves another.
#include "DSP/BassBridge.h"

#include <cmath>
#include <cstdio>
#include <limits>

namespace
{
using basstra::BassBridge;
using basstra::BassString;

int failures = 0;

void check(bool condition, const char* what)
{
    if (!condition)
    {
        ++failures;
        std::printf("FAIL: %s\n", what);
    }
}

constexpr int count = BassBridge::stringCount;

void testRest()
{
    BassBridge bridge;
    bool unity = true;
    for (int s = 0; s < count; ++s)
        unity = unity && bridge.tensionRatio(s) == 1.0;
    check(unity, "at rest every string has its own tension");

    // T = mu (2 L f)^2, and the strings' masses come from the tensions
    // D'Addario publishes for its EXL165 at 34 in: the low E's 38.1 lb.
    const auto& e = BassString::construction(0);
    const double c = 2.0 * BassString::scaleMetres * e.openHz;
    check(std::abs(BassBridge::restTension(0) - e.kilogramsPerMetre * c * c) < 1e-9,
          "the tension at rest is the string's mass times its wave speed squared");
    check(std::abs(BassBridge::restTension(0) / (38.1 * 4.4482216) - 1.0) < 1e-3,
          "the low E pulls with the string maker's tension");
}

void testStiffness()
{
    // E pi d^2 / 4 over the run from post to ball end, independently: the
    // E's .0220 in core over 34 in plus 50 mm behind the saddle and 45 mm
    // to its post.
    const double d = 0.0220 * 0.0254;
    const double want = 207e9 * 3.14159265358979323846 * d * d / 4.0
        / (BassString::scaleMetres + 0.095);
    check(std::abs(BassBridge::axialStiffness(0) / want - 1.0) < 1e-12,
          "the E's axial stiffness is its core's over its whole run");
    bool falling = true;
    for (int s = 1; s < count; ++s)
        falling = falling && BassBridge::axialStiffness(s) < BassBridge::axialStiffness(s - 1);
    check(falling, "the thinner cores on the longer runs are the softer");
}

void testBends()
{
    const double whole = std::pow(2.0, 2.0 / 12.0);
    for (int bent = 0; bent < count; ++bent)
    {
        BassBridge bridge;
        bridge.setBend(bent, whole);
        check(std::abs(bridge.tensionRatio(bent) - whole * whole) < 1e-12,
              "a bend reaches its target pitch");
        bool held = true;
        for (int s = 0; s < count; ++s)
            if (s != bent)
                held = held && bridge.tensionRatio(s) == 1.0;
        check(held, "a bend leaves the other strings in tune");
        bridge.setBend(bent, 1.0);
        check(bridge.tensionRatio(bent) == 1.0, "a lifted bend returns the string to rest");
    }
    BassBridge bridge;
    bridge.setBend(1, 0.9);
    check(bridge.tensionRatio(1) == 1.0, "a finger cannot bend a string flat");
}

void testPress()
{
    const double press = 25.3e-6;
    const double whole = std::pow(2.0, 2.0 / 12.0);
    for (int pressed = 0; pressed < count; ++pressed)
    {
        BassBridge bridge;
        bridge.setPress(pressed, press);
        const double want
            = 1.0 + BassBridge::axialStiffness(pressed) * press / BassBridge::restTension(pressed);
        check(std::abs(bridge.tensionRatio(pressed) / want - 1.0) < 1e-12,
              "a pressed string rises by its stretch");
        bool held = true;
        for (int s = 0; s < count; ++s)
            if (s != pressed)
                held = held && bridge.tensionRatio(s) == 1.0;
        check(held, "a press leaves the other strings in tune");

        // A bend on a pressed string goes to its target over the pressed
        // pitch, which is what the player hears before bending.
        bridge.setBend(pressed, whole);
        check(std::abs(bridge.tensionRatio(pressed) / (whole * whole * want) - 1.0) < 1e-12,
              "a pressed string bends to its target over its pressed pitch");
        bridge.setBend(pressed, 1.0);
        bridge.setPress(pressed, 0.0);
        check(bridge.tensionRatio(pressed) == 1.0, "lifting the finger returns the string");
    }
}

void testNonFiniteInputs()
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    BassBridge bridge;
    for (int s = 0; s < count; ++s)
    {
        bridge.setBend(s, nan);
        bridge.setPress(s, inf);
        check(std::isfinite(bridge.tensionRatio(s)) && bridge.tensionRatio(s) == 1.0,
              "non-finite bend and press sanitize to rest tension");
        bridge.setBend(s, -inf);
        bridge.setPress(s, -nan);
        check(std::isfinite(bridge.tensionRatio(s)) && bridge.tensionRatio(s) == 1.0,
              "negative non-finite bend and press sanitize to rest tension");
    }
    bridge.setBend(0, 1.1);
    bridge.setPress(0, 20e-6);
    check(std::isfinite(bridge.tensionRatio(0)) && bridge.tensionRatio(0) > 1.2,
          "bridge recovers cleanly for finite controls after non-finite inputs");

    bridge.setBend(-1, 1.5);
    bridge.setBend(count, 1.5);
    bridge.setPress(-1, 1e-4);
    bridge.setPress(count, 1e-4);
    check(bridge.bendRatio(-1) == 1.0 && bridge.bendRatio(count) == 1.0
              && bridge.pressMetres(-1) == 0.0 && bridge.pressMetres(count) == 0.0
              && bridge.tensionRatio(-1) == 1.0 && bridge.tensionRatio(count) == 1.0,
          "out-of-range string indices return safe defaults without out-of-bounds reads");
    check(BassBridge::axialStiffness(-1) == BassBridge::axialStiffness(0)
              && BassBridge::axialStiffness(count + 5) == BassBridge::axialStiffness(count - 1)
              && BassBridge::restTension(-1) == BassBridge::restTension(0)
              && BassBridge::restTension(count + 5) == BassBridge::restTension(count - 1),
          "static bridge queries clamp out-of-range string indices");

    bridge.setBend(0, 100.0);
    bridge.setPress(0, 1.0);
    check(bridge.bendRatio(0) == 4.0 && bridge.pressMetres(0) == 0.05
              && std::isfinite(bridge.tensionRatio(0)),
          "huge finite bend and press clamp cleanly");
}

} // namespace

int main()
{
    testRest();
    testStiffness();
    testBends();
    testPress();
    testNonFiniteInputs();
    if (failures == 0)
        std::printf("BassBridge: all checks passed\n");
    return failures == 0 ? 0 : 1;
}
