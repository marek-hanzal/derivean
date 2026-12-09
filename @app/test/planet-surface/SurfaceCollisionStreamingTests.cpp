#include "SurfaceCollisionStreamingTests.hpp"

#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flight-speed/fn/SurfaceFlightSpeed.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>

namespace derivean::application::test {

bool verifySurfaceCollisionStreaming() {
    using namespace engine::surfaceExplorer;
    constexpr double radius = simulation::postImpact::surfaceRadiusMeters;
    constexpr double gravity = simulation::postImpact::surfaceGravityMetersPerSecondSquared;
    const auto flat = makeSurfaceVoxelColumn(0.0, radius);
    const auto cliff = makeSurfaceVoxelColumn(4.0, radius);
    SurfaceRelief relief{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0},
        snapSurfaceFootprintWidthCells(2.0 * reanchorDistanceMeters), flat, {}};
    relief.columns.fill(flat);
    relief.columns[simulation::postImpact::postImpactPatchCenterIndex] = cliff;
    SurfaceExplorer explorer;
    explorer.chartMeters = {-reanchorDistanceMeters - 40.0, 8.0};
    explorer.flying = true;
    explorer.yawRadians = 0.0;
    explorer.pitchRadians = 0.0;
    SurfacePlayerCollision collision;
    constexpr SurfaceMotion cruise{.lateral = 1.0, .cruiseMetersPerSecond = maximumFlightMetersPerSecond};
    const auto moveEast = [&](double seconds) {
        advanceSurfaceExplorer(collision, explorer, cruise, radius, gravity, 100000.0, seconds, &relief);
    };
    const auto eastAtWorldOrigin = [&] {
        const auto direction = surfaceDirectionToWorld(explorer, {explorer.chartMeters.x / radius, 1.0, explorer.chartMeters.y / radius});
        return radius * direction.x / direction.y;
    };
    moveEast(0.1);
    const bool stoppedBeforeWall = eastAtWorldOrigin() < -reanchorDistanceMeters &&
        eastAtWorldOrigin() > -reanchorDistanceMeters - 1.0 && explorer.altitudeMeters == 0.0;
    const bool reanchored = explorer.surfaceGridOriginCells != glm::uvec2{};
    moveEast(0.1);
    const bool rebuiltAfterReanchor = eastAtWorldOrigin() < -reanchorDistanceMeters &&
        eastAtWorldOrigin() > -reanchorDistanceMeters - 1.0 && explorer.altitudeMeters == 0.0;
    relief.columns.fill(flat);
    collision.invalidateTerrain();
    moveEast(0.1);
    const bool replacedGeometry = eastAtWorldOrigin() > -reanchorDistanceMeters + 190.0 && explorer.altitudeMeters == 0.0;

    // Sample warm 60 Hz flight with incoming collision tiles in a regular regional chart.
    relief.columnWidthCells = 0;
    relief.regions.emplace();
    for (std::size_t region = 0; region < relief.regions->columns.size(); ++region) {
        relief.regions->columns[region].topLayer = static_cast<std::int32_t>(region);
    }
    collision.invalidateTerrain();
    explorer.altitudeMeters = 10.0;
    std::array<double, 45> durationsMilliseconds{};
    for (auto& duration : durationsMilliseconds) {
        const auto start = std::chrono::steady_clock::now();
        moveEast(1.0 / 60.0);
        duration = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
    }
    std::ranges::sort(durationsMilliseconds);
    // At full speed the first wall redirects the player along its face. The second wall is
    // outside the straight path of the original input and still must stop the redirected sweep.
    relief.regions.reset();
    relief.columnWidthCells = snapSurfaceFootprintWidthCells(40.0);
    relief.columns[2] = cliff;
    relief.columns[4] = cliff;
    collision.invalidateTerrain();
    explorer = SurfaceExplorer{.chartMeters = {-24.0, -35.0}, .yawRadians = 0.0, .pitchRadians = 0.0, .flying = true};
    constexpr SurfaceMotion diagonalCruise{.forward = -1.0, .lateral = 1.0,
        .cruiseMetersPerSecond = maximumFlightMetersPerSecond};
    for (int repeat = 0; repeat < 10; ++repeat) {
        advanceSurfaceExplorer(collision, explorer, diagonalCruise, radius, gravity, 100000.0, 0.1, &relief);
    }
    const bool stopsAfterSliding = explorer.chartMeters.x > 19.0 && explorer.chartMeters.x < 20.0 &&
        explorer.chartMeters.y > -21.0 && explorer.chartMeters.y < -20.0 && explorer.altitudeMeters == 0.0;
    std::printf("[surface-collision] second wall contact at %.4f, %.4f, altitude %.4f\n",
        explorer.chartMeters.x, explorer.chartMeters.y, explorer.altitudeMeters);
    std::printf("[surface-collision] fast wall=%d reanchor=%d wall after reanchor=%d refreshed terrain=%d, "
        "two-wall slide=%d, streamed flight median %.3f ms max %.3f ms\n", stoppedBeforeWall, reanchored,
        rebuiltAfterReanchor, replacedGeometry, stopsAfterSliding, durationsMilliseconds[durationsMilliseconds.size() / 2],
        durationsMilliseconds.back());
    return stoppedBeforeWall && reanchored && rebuiltAfterReanchor && replacedGeometry && stopsAfterSliding;
}

} // namespace derivean::application::test
