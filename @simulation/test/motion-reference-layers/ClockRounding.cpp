#include "LayerChecks.hpp"
#include "motion-reference/ReferenceGas.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "planet-motion/fn/MotionVelocities.hpp"
#include <cstdint>

namespace derivean::simulation::test::motionReference::layers {
namespace {
constexpr double intervalSeconds = 0x1p-10;

void checkThirds(const world::MatterView& start) {
    // At one third of 2^-10 s the binary64 spacing is 2^-64 s. The interval holds 2^54 such
    // units. Dividing by three leaves one extra unit. Ties to even put it in the middle step.
    constexpr auto units = std::uint64_t{1} << 54U;
    constexpr auto wholeUnitsPerThird = units / 3;
    static_assert(units % 3 == 1 && wholeUnitsPerThird % 2 == 1);
    constexpr double shorter = static_cast<double>(wholeUnitsPerThird) * 0x1p-64;
    constexpr double longer = static_cast<double>(wholeUnitsPerThird + 1) * 0x1p-64;
    const auto combined =
        checked(motion::advanceMotion(start, 475, intervalSeconds, recoverReferenceGas, {},
                                      {.maximumSubstepSeconds = 0.375 * intervalSeconds, .maximumSubsteps = 3}),
                "three gas substeps");
    const auto& report = combined.report;
    require(report.substeps == 3 && !report.rejectedSubsteps, "expected three accepted gas substeps");
    compare(report.shortestSubstepSeconds, shorter, 0, "shortest third (s)");
    compare(report.longestSubstepSeconds, longer, 0, "longest third (s)");
    compare(report.elapsedSeconds, intervalSeconds, 0, "sum of thirds (s)");

    auto reference = start;
    for (double seconds : {shorter, longer, shorter}) {
        auto step = checked(motion::advanceMotion(reference, 475, seconds, recoverReferenceGas),
                            "advance gas over a prescribed third");
        require(step.report.substeps == 1, "prescribed third unexpectedly split");
        reference = std::move(step.matter);
    }
    const auto& actual = *combined.matter->fields;
    const auto& expected = *reference->fields;
    const auto velocities = checked(motion::motionVelocities(actual), "recover gas velocity");
    const auto referenceVelocities = checked(motion::motionVelocities(expected), "recover reference velocity");
    compare(actual.internalEnergyJoules.at(0), expected.internalEnergyJoules.at(0), 0, "gas energy (J)");
    for (std::size_t corner = 0; corner < 4; ++corner) {
        compare(actual.extents.at(0).cornersMeters[corner], expected.extents.at(0).cornersMeters[corner], 0,
                "gas corner position (m)");
        compare(velocities.at(0)[corner], referenceVelocities.at(0)[corner], 0, "gas velocity (m/s)");
    }
}
} // namespace

void checkClockRounding() {
    constexpr world::MaterialVolume tetrahedron{{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}};
    const std::array points{world::MaterialPointInput{tetrahedron, {{0, 1}}, 1, {}}};
    const auto start = checked(world::makeMatterView(points, 474, {{{0, 0, 0}, {1, 1, 1}}, 1, 100}),
                               "store gas for the motion clock check");
    checkThirds(start);

    // One binary64 tenth rounds up. Ten steps suffice. Nine cannot cover the duration.
    motion::MotionLimits limits{.maximumSubstepSeconds = intervalSeconds / 10, .maximumSubsteps = 10};
    const auto result = checked(motion::advanceMotion(start, 475, intervalSeconds, recoverReferenceGas, {}, limits),
                                "cover a gas interval with ten tenths");
    require(result.report.substeps == 10 && !result.report.rejectedSubsteps, "expected ten accepted gas substeps");
    compare(result.report.longestSubstepSeconds, limits.maximumSubstepSeconds, 0, "longest tenth (s)");
    compare(result.report.elapsedSeconds, intervalSeconds, 0, "sum of tenths (s)");
    limits.maximumSubsteps = 9;
    const auto denied = motion::advanceMotion(start, 475, intervalSeconds, recoverReferenceGas, {}, limits);
    require(!denied && denied.error().elapsedSeconds == 0 &&
                denied.error().retrySeconds == limits.maximumSubstepSeconds,
            "a nine-step budget must reject the interval before motion");
}
} // namespace derivean::simulation::test::motionReference::layers
