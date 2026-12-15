#include "LayerChecks.hpp"
#include "motion-reference/ReferenceGas.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "planet-motion/fn/MotionVelocities.hpp"
#include <algorithm>
#include <cstdint>
#include <span>

namespace derivean::simulation::test::motionReference::layers {
namespace {
constexpr double intervalSeconds = 0x1p-10;

void checkPartition(const world::MatterView& start, double capSeconds, std::span<const double> prescribed,
                    std::size_t expectedRejections) {
    const auto combined =
        checked(motion::advanceMotion(start, 475, intervalSeconds, recoverReferenceGas, {},
                                      {.maximumSubstepSeconds = capSeconds, .maximumSubsteps = prescribed.size()}),
                "gas interval with prescribed cuts");
    const auto& report = combined.report;
    require(report.substeps == prescribed.size() && report.rejectedSubsteps == expectedRejections,
            std::format("cap {} s, expected {} gas substeps and {} rejections, got {} and {}", capSeconds,
                        prescribed.size(), expectedRejections, report.substeps, report.rejectedSubsteps));
    compare(report.shortestSubstepSeconds, std::ranges::min(prescribed), 0, "shortest gas substep (s)");
    compare(report.longestSubstepSeconds, std::ranges::max(prescribed), 0, "longest gas substep (s)");
    compare(report.elapsedSeconds, intervalSeconds, 0, "sum of gas substeps (s)");

    // Every prescribed duration is an integer multiple of 2^-66 s. Sum without binary64 addition.
    std::uint64_t coveredUnits = 0;
    auto reference = start;
    for (double seconds : prescribed) {
        auto step =
            checked(motion::advanceMotion(reference, 475, seconds, recoverReferenceGas, {}, {.maximumSubsteps = 1}),
                    "advance gas over a prescribed interval");
        require(step.report.substeps == 1 && !step.report.rejectedSubsteps, "prescribed gas step unexpectedly split");
        compare(step.report.elapsedSeconds, seconds, 0, "prescribed gas duration (s)");
        coveredUnits += static_cast<std::uint64_t>(seconds * 0x1p66);
        reference = std::move(step.matter);
    }
    require(coveredUnits == (std::uint64_t{1} << 56U), "gas partition did not cover exactly 2^-10 s");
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
    // At 0, 3/16, 6/16 and 9/16, the remaining interval exceeds the cap. The local error then
    // shortens 3/8 to 3/16 from the same start. Eight rejected attempts leave four boundaries.
    constexpr double drift = intervalSeconds * 3 / 16;
    checkPartition(start, 2 * drift, std::array{drift, drift, drift, drift, intervalSeconds / 4}, 8);
    // After 3/16, the two remaining slots can cover at most 12/16 of the root.
    const auto threeSteps = motion::advanceMotion(start, 475, intervalSeconds, recoverReferenceGas, {},
                                                  {.maximumSubstepSeconds = 2 * drift, .maximumSubsteps = 3});
    require(!threeSteps && threeSteps.error().elapsedSeconds == drift && threeSteps.error().retrySeconds == 2 * drift,
            threeSteps ? "a three-step budget bypassed the local error cuts" : threeSteps.error().reason);

    // One third of 2^-10 s has spacing 2^-64 s. Round the cap up to the longer third.
    // The first two steps consume that cap. The exact remainder is two spacings shorter.
    constexpr auto units = std::uint64_t{1} << 54U;
    constexpr auto thirdUnits = units / 3 + 1;
    static_assert(3 * thirdUnits - units == 2);
    constexpr double third = static_cast<double>(thirdUnits) * 0x1p-64;
    constexpr double remainder = static_cast<double>(units - 2 * thirdUnits) * 0x1p-64;
    checkPartition(start, third, std::array{third, third, remainder}, 2);

    // The nearest tenth rounds up. Nine identical cuts leave four fewer units of 2^-66 s.
    constexpr auto fineUnits = std::uint64_t{1} << 56U;
    constexpr auto tenthUnits = fineUnits / 10 + 1;
    static_assert(10 * tenthUnits - fineUnits == 4);
    constexpr double tenth = static_cast<double>(tenthUnits) * 0x1p-66;
    std::array<double, 10> tenths;
    tenths.fill(tenth);
    tenths.back() = static_cast<double>(fineUnits - 9 * tenthUnits) * 0x1p-66;
    checkPartition(start, tenth, tenths, 9);

    constexpr motion::MotionLimits limits{.maximumSubstepSeconds = tenth, .maximumSubsteps = 9};
    const auto denied = motion::advanceMotion(start, 475, intervalSeconds, recoverReferenceGas, {}, limits);
    require(!denied && denied.error().elapsedSeconds == 0 &&
                denied.error().retrySeconds == limits.maximumSubstepSeconds,
            "a nine-step budget must reject the interval before motion");
}
} // namespace derivean::simulation::test::motionReference::layers
