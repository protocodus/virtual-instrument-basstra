#include "DSP/BasstraPerformer.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <vector>

namespace
{
using namespace basstra;

double threadCpuSeconds() noexcept
{
#if defined(CLOCK_THREAD_CPUTIME_ID)
    timespec ts {};
    if (clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts) == 0)
        return static_cast<double>(ts.tv_sec) + 1.0e-9 * static_cast<double>(ts.tv_nsec);
#endif
    return 1.0e-9 * static_cast<double>(std::chrono::duration_cast<std::chrono::nanoseconds>(
        std::chrono::steady_clock::now().time_since_epoch()).count());
}

double measurePercentCpu(const BasstraControls& controls, const char* label)
{
    constexpr double sr = 48000.0;
    constexpr int block = 256;
    constexpr int totalSeconds = 8;
    constexpr int totalBlocks = (static_cast<int>(sr) * totalSeconds) / block;

    BasstraPerformer p;
    p.prepare(sr);
    p.setControls(controls);

    std::vector<float> left(block), right(block);
    // Warm up
    p.noteOn(0, 28, 110);
    p.noteOn(0, 35, 110);
    p.render(left.data(), right.data(), block);

    double checksum = 0.0;
    const auto w0 = std::chrono::steady_clock::now();
    const double t0 = threadCpuSeconds();
    for (int b = 0; b < totalBlocks; ++b)
    {
        if (b % 48 == 0)
        {
            p.noteOff(0, 28);
            p.noteOff(0, 35);
            p.noteOn(0, 28 + ((b / 48) % 12), 110);
            p.noteOn(0, 35 + ((b / 48) % 12), 100);
        }
        p.render(left.data(), right.data(), block);
        checksum += left[0] + right[block - 1];
    }
    const double t1 = threadCpuSeconds();
    const auto w1 = std::chrono::steady_clock::now();
    const double elapsed = t1 - t0;
    const double wall = std::chrono::duration<double>(w1 - w0).count();
    const double pct = 100.0 * elapsed / static_cast<double>(totalSeconds);
    std::printf("%-32s %.3f s cpu (%.3f s wall) / %d s = %.2f%% of one core (chk=%.3e)\n",
                label, elapsed, wall, totalSeconds, pct, checksum);
    return pct;
}

} // namespace

int main()
{
    int failures = 0;
    BasstraControls di;
    const double diPct = measurePercentCpu(di, "DI default (4 strings active)");
    if (diPct >= 10.0)
    {
        std::printf("FAIL: DI CPU %.2f%% exceeds 10.0%% core budget\n", diPct);
        ++failures;
    }

    BasstraControls solidRig;
    solidRig.amp.on = true;
    solidRig.amp.cabinetOn = true;
    solidRig.amp.model = BassAmpModel::SolidPunch;
    solidRig.amp.channel = BassAmpChannel::Overdrive;
    solidRig.amp.cabinet = BassCabinetModel::Cab410;
    solidRig.amp.mics[0] = {true, 5, 0.0, 0.03, 0.0};
    solidRig.amp.mics[1] = {true, 7, 0.04, 0.12, 0.0};
    const double solidPct = measurePercentCpu(solidRig, "4x10 SolidPunch OD + 2 mics");
    if (solidPct >= 10.0)
    {
        std::printf("FAIL: SolidPunch CPU %.2f%% exceeds 10.0%% core budget\n", solidPct);
        ++failures;
    }

    BasstraControls ampRig;
    ampRig.amp.on = true;
    ampRig.amp.cabinetOn = true;
    ampRig.amp.model = BassAmpModel::RockStack;
    ampRig.amp.channel = BassAmpChannel::Overdrive;
    ampRig.amp.cabinet = BassCabinetModel::Cab810;
    ampRig.amp.mics[0] = {true, 5, 0.0, 0.03, 0.0};
    ampRig.amp.mics[1] = {true, 7, 0.04, 0.12, 0.0};
    const double ampPct = measurePercentCpu(ampRig, "8x10 RockStack OD + 2 mics");
    // Schematic 2x12AX7 preamp + 6x6550 push-pull power stage at 96 kHz: allow <= 22.0% core budget.
    if (ampPct >= 22.0)
    {
        std::printf("FAIL: Amp CPU %.2f%% exceeds 22.0%% core budget\n", ampPct);
        ++failures;
    }

    if (failures == 0)
        std::printf("Basstra.CpuBudget: all checks passed\n");
    return failures == 0 ? 0 : 1;
}
