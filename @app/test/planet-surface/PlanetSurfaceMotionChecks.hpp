#pragma once

#include "camera/fn/CameraOperations.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>

namespace derivean::application::test {

[[nodiscard]] inline bool verifySurfaceExplorerMotion() {
    using namespace engine::surfaceExplorer;
    constexpr double radius = simulation::secularThermal::planetReferenceRadiusMeters;
    SurfacePlayerCollision collision;
    SurfaceExplorer explorer;
    explorer.pitchRadians = 0.7;
    const auto advance = [&](SurfaceMotion motion, double seconds) {
        advanceSurfaceExplorer(collision, explorer, motion, radius, 9.81, 100000.0, seconds);
    };
    advance({.forward = 1.0}, 1.0);
    constexpr double motionToleranceMeters = 1e-3;
    const bool walking = explorer.altitudeMeters == 0.0 &&
                         std::abs(glm::length(explorer.chartMeters) - walkMetersPerSecond) < motionToleranceMeters;
    constexpr double jumpSeconds = 0.25;
    advance({.jump = true}, jumpSeconds);
    const double jumpHeight = jumpMetersPerSecond * jumpSeconds - 0.5 * 9.81 * jumpSeconds * jumpSeconds;
    const bool jumped = std::abs(explorer.altitudeMeters - jumpHeight) < motionToleranceMeters;
    advance({}, 1.0);
    const bool landed = explorer.altitudeMeters == 0.0;
    toggleSurfaceFlight(explorer);
    advance({.forward = 1.0, .accelerated = true}, 1.0);
    const double linearClimb = boostedFlightMetersPerSecond * std::sin(0.7);
    const double integratedClimb = flightBoostHeightMeters * std::expm1(linearClimb / flightBoostHeightMeters);
    const bool flightClimbed =
        explorer.altitudeMeters >= linearClimb && explorer.altitudeMeters <= integratedClimb + motionToleranceMeters;
    const double heldAltitude = explorer.altitudeMeters;
    const auto heldPosition = explorer.chartMeters;
    advance({.accelerated = true}, 1.0);
    const bool boostAloneDidNotMove =
        explorer.altitudeMeters == heldAltitude && glm::distance(heldPosition, explorer.chartMeters) < 1e-8;
    explorer.pitchRadians = 0.0;
    advance({.forward = 1.0, .accelerated = true}, 1.0);
    const bool levelBoostDidNotClimb = std::abs(explorer.altitudeMeters - heldAltitude) < motionToleranceMeters &&
                                       glm::distance(heldPosition, explorer.chartMeters) > boostedFlightMetersPerSecond;
    explorer.pitchRadians = 0.7;
    advance({.forward = -1.0, .accelerated = true}, 10.0);
    const bool flightStoppedAtGround = explorer.altitudeMeters == 0.0;
    advance({.forward = 1.0}, 1.0);
    const double flightExitAltitude = explorer.altitudeMeters;
    toggleSurfaceFlight(explorer);
    const bool exitedAboveGround =
        !explorer.flying && flightExitAltitude > 0.0 && explorer.altitudeMeters == flightExitAltitude;
    advance({}, 3.0);
    const bool landedAfterFlight = explorer.altitudeMeters == 0.0 && explorer.radialVelocityMetersPerSecond == 0.0;
    explorer.chartMeters = {reanchorDistanceMeters + 0.02, reanchorDistanceMeters * 0.1};
    const auto worldEye = [&] {
        const auto view = readSurfaceExplorerView(explorer, radius);
        return surfaceDirectionToWorld(explorer, view.eyeMeters + glm::dvec3(0, radius, 0));
    };
    const auto previousEye = worldEye();
    const auto previousGridCells =
        glm::ivec2(glm::floor(explorer.chartMeters * static_cast<double>(surfaceCellsPerMeter)));
    advance({}, 0.0);
    const auto currentGridCells =
        explorer.surfaceGridOriginCells +
        glm::uvec2(glm::ivec2(glm::floor(explorer.chartMeters * static_cast<double>(surfaceCellsPerMeter))));
    const bool reanchored = currentGridCells == glm::uvec2(previousGridCells) &&
                            glm::length(explorer.chartMeters) < 1.0 / surfaceCellsPerMeter &&
                            glm::length(worldEye() - previousEye) < 1e-8 &&
                            std::abs(glm::length(worldEye()) - (radius + eyeHeightMeters)) < 1e-8;
    std::printf("[planet-surface] walk=%d jump=%d land=%d flight=%d idle boost=%d level boost=%d clamp=%d "
                "flight-exit=%d reanchor=%d\n",
                walking, jumped, landed, flightClimbed, boostAloneDidNotMove, levelBoostDidNotClimb,
                flightStoppedAtGround, exitedAboveGround && landedAfterFlight, reanchored);
    return walking && jumped && landed && flightClimbed && boostAloneDidNotMove && levelBoostDidNotClimb &&
           flightStoppedAtGround && exitedAboveGround && landedAfterFlight && reanchored;
}

[[nodiscard]] inline bool verifySurfaceDestination() {
    using namespace engine::surfaceExplorer;
    constexpr double radius = simulation::secularThermal::planetReferenceRadiusMeters;
    engine::camera::CameraState camera;
    constexpr float aspectRatio = 16.0f / 9.0f;
    const auto center = pickSurfaceDestination(camera, {0.5f, 0.5f}, aspectRatio);
    const auto sky = pickSurfaceDestination(camera, {0.0f, 0.0f}, aspectRatio);
    const auto observer = glm::normalize(glm::dvec3(engine::camera::computeActiveCameraPosition(camera)));
    if (!center || sky || glm::length(*center - observer) > 1e-6) {
        return false;
    }

    camera.orbitalFlatMapEnabled = true;
    const auto flatCenter = pickSurfaceDestination(camera, {0.5f, 0.5f}, aspectRatio);
    const auto flatMargin = pickSurfaceDestination(camera, {0.0f, 0.0f}, aspectRatio);
    if (!flatCenter || flatMargin || glm::length(*flatCenter - glm::dvec3(1, 0, 0)) > 1e-10) {
        return false;
    }

    const auto landed = placeSurfaceExplorer(*center);
    const auto pole = placeSurfaceExplorer({0.0, 1.0, 0.0});
    const bool aboveDestination = !landed.flying && landed.altitudeMeters == 0.0 &&
                                  glm::length(surfaceExplorerDirection(landed, radius) - *center) < 1e-10;
    const bool poleBasis = std::abs(glm::length(pole.east) - 1.0) < 1e-10 && glm::dot(pole.east, pole.up) == 0.0;
    auto moved = landed;
    moved.chartMeters = {-1.25, 2.5};
    moved.surfaceGridOriginCells = {9U, 15U};
    moved.altitudeMeters = 3.0;
    moved.flying = true;
    const auto target = surfaceExplorerDirection(moved, radius);
    const auto nearby = relocateSurfaceExplorer(moved, target, radius);
    const bool preservesLocalLattice =
        nearby.surfaceGridOriginCells == moved.surfaceGridOriginCells && nearby.up == moved.up &&
        nearby.east == moved.east && nearby.south == moved.south &&
        glm::distance(nearby.chartMeters, moved.chartMeters) < 1e-8 && nearby.altitudeMeters == 0.0 && !nearby.flying;
    const auto far = relocateSurfaceExplorer(moved, -target, radius);
    const bool distantChart = far.chartMeters == glm::dvec2{} && glm::distance(far.up, -target) < 1e-14;
    std::printf("[planet-surface] globe and flat picks landed=%d pole=%d nearby lattice=%d distant chart=%d\n",
                aboveDestination, poleBasis, preservesLocalLattice, distantChart);
    return aboveDestination && poleBasis && preservesLocalLattice && distantChart;
}

[[nodiscard]] inline bool verifyChunkTransitions() {
    using namespace engine::surfaceExplorer;
    SurfaceChunkStream stream{};
    for (const glm::dvec2 center : {glm::dvec2{0, 0}, glm::dvec2{28, -80}, glm::dvec2{3636, -1465}}) {
        const auto started = std::chrono::steady_clock::now();
        updateSurfaceChunkStream(stream, center);
        const double streamMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
        std::uint64_t totalArea = 0U;
        std::size_t stitched = 0U;
        for (const auto& chunk : stream.chunks) {
            totalArea += std::uint64_t(chunk.edgeMeters) * chunk.edgeMeters;
            std::uint8_t expectedEdges = 0U;
            std::uint8_t expectedFineEdges = 0U;
            const int east = chunk.westMeters + chunk.edgeMeters;
            const int south = chunk.northMeters + chunk.edgeMeters;
            for (const auto& other : stream.chunks) {
                if (&chunk == &other) {
                    continue;
                }
                const int otherEast = other.westMeters + other.edgeMeters;
                const int otherSouth = other.northMeters + other.edgeMeters;
                const bool rowsOverlap = south > other.northMeters && otherSouth > chunk.northMeters;
                const bool columnsOverlap = east > other.westMeters && otherEast > chunk.westMeters;
                if (rowsOverlap && columnsOverlap) {
                    return false;
                }
                const auto edge = (rowsOverlap && otherEast == chunk.westMeters ? westCoarseEdge : 0U) |
                                  (rowsOverlap && other.westMeters == east ? eastCoarseEdge : 0U) |
                                  (columnsOverlap && otherSouth == chunk.northMeters ? northCoarseEdge : 0U) |
                                  (columnsOverlap && other.northMeters == south ? southCoarseEdge : 0U);
                if (edge == 0U) {
                    continue;
                }
                if (std::max(chunk.edgeMeters, other.edgeMeters) > 2 * std::min(chunk.edgeMeters, other.edgeMeters)) {
                    return false;
                }
                if (other.edgeMeters > chunk.edgeMeters) {
                    expectedEdges |= static_cast<std::uint8_t>(edge);
                }
                if (other.edgeMeters < chunk.edgeMeters) {
                    expectedFineEdges |= static_cast<std::uint8_t>(edge);
                }
            }
            if (chunk.coarseEdges != expectedEdges || chunk.fineEdges != expectedFineEdges) {
                return false;
            }
            if (expectedEdges != 0U) {
                ++stitched;
            }
        }
        constexpr std::uint64_t chartWidth = 2 * outerSurfaceChartExtentMeters;
        if (totalArea != chartWidth * chartWidth || stitched == 0U || stream.chunks.size() > 7500U) {
            return false;
        }
        std::printf("[planet-surface] stream at %.0f/%.0f m: %zu chunks (%zu stitched) in %.2f ms\n", center.x,
                    center.y, stream.chunks.size(), stitched, streamMilliseconds);
    }
    return true;
}

} // namespace derivean::application::test
