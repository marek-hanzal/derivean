#include "HydrostaticSectionChecks.hpp"
#include "MaterialSliceChecks.hpp"
#include "SurfaceChartChecks.hpp"
#include "SurfaceIntervalChecks.hpp"
#include "SurfaceInventoryChecks.hpp"
#include "SurfaceVoxelChecks.hpp"
#include "TerrainPassageChecks.hpp"
#include "gravity/constant/StandardGravity.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "simulation-tick/fn/SimulationTick.hpp"
#include "surface-motion/fn/AdvanceSurfaceMotion.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"

#include <bit>
#include <cmath>
#include <cstdio>
#include <exception>
#include <limits>

namespace {
using namespace derivean;
using namespace engine;
using namespace engine::surfaceExplorer;
using namespace simulation::time;

constexpr double radiusMeters = simulation::planet::planetReferenceRadiusMeters;
constexpr double gravity = simulation::gravity::standardGravityMetersPerSecondSquared;
constexpr auto origin = simulation::chronology::planetGenerationEnd;

bool verifyTickAdmission() {
    SimulationTimeline timeline;
    constexpr double durationSeconds = 100.0e6 * simulation::chronology::secondsPerJulianYear;
    unsigned publications = 0;
    const auto publish = [&]() noexcept {
        ++publications;
    };
    for (unsigned number = 1; number <= 2; ++number) {
        if (!acceptSimulationTick(timeline, durationSeconds) || acceptSimulationTick(timeline, 1.0) ||
            timeline.acceptedTicks != number || timeline.completedTicks != number - 1 ||
            commitSimulationTick(timeline, {durationSeconds * (number - 0.5)}, publish) ||
            !commitSimulationTick(timeline, {durationSeconds * number}, publish) ||
            commitSimulationTick(timeline, timeline.targetClock, publish) || publications != number) {
            return false;
        }
    }
    const auto saved = timeline;
    if (!acceptSimulationTick(timeline, 1.0)) {
        return false;
    }
    rejectSimulationTick(timeline);
    return !hasUnfinishedTick(timeline) && !acceptSimulationTick(timeline, -1.0) &&
           !acceptSimulationTick(timeline, std::numeric_limits<double>::quiet_NaN()) &&
           areSimulationClocksEqual(saved.targetClock, timeline.targetClock) && timeline.completedTicks == 2;
}

bool samePose(const SurfaceExplorer& first, const SurfaceExplorer& second) {
    const auto same = [](double left, double right) {
        return std::bit_cast<std::uint64_t>(left) == std::bit_cast<std::uint64_t>(right);
    };
    return same(first.chartMeters.x, second.chartMeters.x) && same(first.chartMeters.y, second.chartMeters.y) &&
           same(first.altitudeMeters, second.altitudeMeters) &&
           same(first.radialVelocityMetersPerSecond, second.radialVelocityMetersPerSecond) &&
           same(first.yawRadians, second.yawRadians) && same(first.pitchRadians, second.pitchRadians) &&
           first.flying == second.flying && first.insideSurfaceGap == second.insideSurfaceGap &&
           first.terrainChartYawOffsetRadians == second.terrainChartYawOffsetRadians &&
           first.surfaceGridOriginCells == second.surfaceGridOriginCells && first.east == second.east &&
           first.up == second.up && first.south == second.south;
}

bool replay(int framesPerSecond, bool jump, SurfaceExplorer& explorer) {
    SurfacePlayerCollision collision;
    SurfaceMotionTimeline timeline{.confirmed = origin};
    const auto at = [](double seconds) {
        return advanceSimulationClock(origin, seconds);
    };
    // Two inputs at the same instant, inside a collision step. The jump
    // survives the held-direction change. Insert the release out of order.
    if (!queueSurfaceMotion(timeline, {at(0.9), {}}) ||
        !queueSurfaceMotion(timeline, {at(0.213), {.forward = 1.0, .jump = jump}}) ||
        !queueSurfaceMotion(timeline, {at(0.213), {.lateral = 1.0}})) {
        return false;
    }
    const auto wake = [&](double seconds, std::size_t budget, double acceleration = gravity) {
        return wakeSurfaceMotion(timeline, explorer, collision, {at(seconds), budget}, radiusMeters, acceleration,
                                 100000.0);
    };
    if (framesPerSecond > 0) {
        for (int frame = 1; frame < framesPerSecond; ++frame) {
            const double seconds = static_cast<double>(frame) / framesPerSecond;
            if (seconds > 0.3 && seconds < 0.7) {
                continue;
            }
            if (wake(seconds, 5) == SimulationProgress::Rejected) {
                return false;
            }
            const auto prior = explorer;
            if (wake(seconds, 0) == SimulationProgress::Rejected || !samePose(prior, explorer)) {
                return false;
            }
        }
    }
    while (wake(1.0, framesPerSecond == 0 ? 256 : 7) == SimulationProgress::Pending) {
    }
    const auto once = explorer;
    if (wake(1.0, 256) != SimulationProgress::CaughtUp || !samePose(once, explorer) || !timeline.inputs.empty() ||
        timeline.held.jump || queueSurfaceMotion(timeline, {origin, {}})) {
        return false;
    }
    const double airborneSeconds = computeSimulationClockDifferenceSeconds(timeline.confirmed, at(0.213));
    const double expectedMeters =
        jump ? jumpMetersPerSecond * airborneSeconds - 0.5 * gravity * airborneSeconds * airborneSeconds : 0.0;
    std::printf("replay %d jump %d: x=%.12g y=%.12g height=%.12g expected=%.12g t=%.12g\n", framesPerSecond, jump,
                explorer.chartMeters.x, explorer.chartMeters.y, explorer.altitudeMeters, expectedMeters,
                airborneSeconds);
    // Ground contact allows separation within the Jolt skin. Free travel
    // stays within the 1 mm contact tolerance.
    const double travelToleranceMeters = jump ? surfacePlayerContactToleranceMeters : surfacePlayerSkinMeters;
    return std::abs(explorer.altitudeMeters - expectedMeters) < 0.001 &&
           std::abs(explorer.chartMeters.x - 0.687 * walkMetersPerSecond) < travelToleranceMeters &&
           std::abs(explorer.chartMeters.y) < 0.001;
}

bool rejectedInputIsRetryable() {
    SurfacePlayerCollision collision;
    SurfaceExplorer explorer;
    SurfaceMotionTimeline timeline;
    const auto wake = [&](double acceleration) {
        return wakeSurfaceMotion(timeline, explorer, collision, {{0.125}}, radiusMeters, acceleration, 100000.0);
    };
    return queueSurfaceMotion(timeline, {{}, {.jump = true}}) && wake(-1.0) == SimulationProgress::Rejected &&
           samePose(explorer, {}) && areSimulationClocksEqual(timeline.confirmed, {}) && timeline.inputs.size() == 1 &&
           wake(gravity) == SimulationProgress::CaughtUp && timeline.inputs.empty() && explorer.altitudeMeters > 0.0;
}

} // namespace

int main() try {
    if (!engine::test::verifySurfaceChart() || !engine::test::verifyTerrainPassage(radiusMeters, gravity) ||
        !engine::test::verifySurfaceIntervals()) {
        return 1;
    }
    if (!engine::test::verifyHydrostaticSection()) {
        std::fputs("Hydrostatic section failed\n", stderr);
        return 1;
    }
    if (!engine::test::verifyMaterialSlice()) {
        std::fputs("Material slice failed\n", stderr);
        return 1;
    }
    if (!verifyInventoryRelief(radiusMeters, gravity)) {
        std::fputs("Material displacement, voxel profile or Jolt support failed\n", stderr);
        return 1;
    }
    if (!verifyFootVoxelReanchor(radiusMeters, gravity)) {
        std::fputs("Foot voxel changed after chart reanchor\n", stderr);
        return 1;
    }
    SurfaceExplorer direct;
    SurfaceExplorer control;
    if (!verifyTickAdmission() || !rejectedInputIsRetryable() || !replay(0, true, direct) ||
        !replay(0, false, control) || samePose(control, direct)) {
        std::fprintf(stderr, "Admission, retry, jump or control failed. Direct position %.9g %.9g height %.9g m\n",
                     direct.chartMeters.x, direct.chartMeters.y, direct.altitudeMeters);
        return 1;
    }
    for (const int frequency : {30, 60, 144}) {
        SurfaceExplorer split;
        if (!replay(frequency, true, split) || !samePose(split, direct)) {
            std::fprintf(stderr, "Motion replay at %d FPS differs from direct run\n", frequency);
            return 1;
        }
    }
    std::puts("Ticks, rollback, Jolt controls and 30/60/144 FPS replay with a 400 ms stall passed");
    return 0;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "Engine test failed with %s\n", failure.what());
    return 1;
} catch (...) {
    std::fputs("Unknown exception in engine tests\n", stderr);
    return 1;
}
