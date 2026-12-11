// 289 lines. One relief fixture checks the same column boundaries in rendering, collision and grounding.
#include "GpuContractTests.hpp"
#include "VerifyRegionalBoundaryGeometry.hpp"

#include "gravity/constant/StandardGravity.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/BuildRegionalSurfaceGeometry.hpp"
#include "regional-surface-walls/fn/AppendRegionalSurfaceWall.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::application::test {

namespace {

using namespace engine::surfaceExplorer;
using namespace render::world;
constexpr double surfaceRadiusMeters = simulation::planet::planetReferenceRadiusMeters;
constexpr double surfaceGravityMetersPerSecondSquared = simulation::gravity::standardGravityMetersPerSecondSquared;

[[nodiscard]] glm::dvec3 vector(simulation::math::Vector3Double value) noexcept {
    return {value.coordinateX, value.coordinateY, value.coordinateZ};
}

[[nodiscard]] bool verifiesPlanetaryLandingAndUniformFastPath() {
    const auto grid = simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        simulation::sphere::standardPlanetarySubdivisionLevel, surfaceRadiusMeters);
    std::vector<double> elevationsMeters(grid->totalCellCount, 0.0);
    elevationsMeters[0U] = -32.25;
    elevationsMeters[1U] = 18.5;
    const SurfaceRelief variedTerrain{.planetaryCells = buildPlanetarySurfaceRelief(grid, elevationsMeters)};
    const SurfaceRelief flatTerrain{.planetaryCells = buildPlanetarySurfaceRelief(grid)};

    for (const std::size_t cellIndex : {std::size_t{0U}, std::size_t{1U}}) {
        const auto direction = vector(grid->cellDirections[cellIndex]);
        const auto player = placeSurfaceExplorer(direction);
        const double ground = readSurfaceExplorerGroundElevationMeters(player, surfaceRadiusMeters, &variedTerrain);
        const double expected = surfaceVoxelColumnElevationMeters(variedTerrain.planetaryCells->cellColumns[cellIndex]);
        const auto view = readSurfaceExplorerView(player, surfaceRadiusMeters, &variedTerrain);
        const std::array<glm::vec4, 1> chunks{{{-2.0f, -2.0f, 4.0f, 0.0f}}};
        RegionalSurfaceGeometry geometry;
        PlanetSurfaceUniforms uniforms{};
        buildRegionalSurfaceGeometry(geometry, uniforms, chunks, player, surfaceRadiusMeters, &variedTerrain);
        const double resetGround = readSurfaceExplorerGroundElevationMeters(player, surfaceRadiusMeters, &flatTerrain);
        if (ground != expected || view.eyeMeters.y <= ground || player.altitudeMeters != 0.0 ||
            geometry.chunkCount != 1U || geometry.wallCount != 0U || geometry.drawWords[1].x != ground ||
            resetGround != 0.0) {
            std::printf("[planetary-relief] cell %zu: ground %.4f, expected %.4f, eye %.4f, reset %.4f, roof/wall "
                        "%u/%u\n",
                        cellIndex, ground, expected, view.eyeMeters.y, resetGround, geometry.chunkCount,
                        geometry.wallCount);
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool verifiesPlanetaryBoundaryCollisionAndGeometry() {
    SurfacePlayerCollision collision;
    const auto grid = simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        simulation::sphere::standardPlanetarySubdivisionLevel, surfaceRadiusMeters);
    const auto& edge = grid->edges.front();
    const auto direction = glm::normalize(vector(edge.voronoiStartDirection) + vector(edge.voronoiEndDirection));
    auto player = placeSurfaceExplorer(direction);
    constexpr double depthMeters = -32.0;
    const auto low = makeSurfaceVoxelColumn(depthMeters);
    const auto high = makeSurfaceVoxelColumn(0.0);

    SurfaceRelief relief{.reference = high, .planetaryCells = buildPlanetarySurfaceRelief(grid)};
    relief.planetaryCells->cellColumns[edge.firstCellIndex] = low;
    refreshPlanetarySurfaceReliefBounds(*relief.planetaryCells);

    const auto towardHigher = glm::normalize(vector(grid->cellDirections[edge.secondCellIndex]) -
                                             vector(grid->cellDirections[edge.firstCellIndex]));
    const double lowerGround =
        sampleSurfaceReliefElevationMeters(relief, direction - towardHigher / surfaceRadiusMeters, surfaceRadiusMeters);
    const double upperGround =
        sampleSurfaceReliefElevationMeters(relief, direction + towardHigher / surfaceRadiusMeters, surfaceRadiusMeters);
    if (lowerGround != surfaceVoxelColumnElevationMeters(low) ||
        upperGround != surfaceVoxelColumnElevationMeters(high)) {
        return false;
    }

    auto walker = placeSurfaceExplorer(direction - towardHigher / surfaceRadiusMeters);
    walker.yawRadians = std::atan2(glm::dot(towardHigher, walker.east), -glm::dot(towardHigher, walker.south));
    advanceSurfaceExplorer(collision, walker, {.forward = 1.0}, surfaceRadiusMeters,
                           surfaceGravityMetersPerSecondSquared, 1000.0, 0.5, &relief);
    const double traveledToWall = glm::length(walker.chartMeters);
    if (traveledToWall < 0.3 || traveledToWall > 1.0 || walker.altitudeMeters != 0.0 ||
        readSurfaceExplorerGroundElevationMeters(walker, surfaceRadiusMeters, &relief) != lowerGround) {
        return false;
    }
    const auto stoppedAtWall = walker.chartMeters;
    auto flyer = walker;
    flyer.flying = true;
    flyer.pitchRadians = 0.0;
    const auto intoWall = [&](SurfaceExplorer& targetPlayer, SurfaceMotion motion) {
        advanceSurfaceExplorer(collision, targetPlayer, motion, surfaceRadiusMeters,
                               surfaceGravityMetersPerSecondSquared, 1000.0, 0.1, &relief);
    };
    for (int repeat = 0; repeat < 20; ++repeat) {
        intoWall(walker, {.forward = 1.0});
        intoWall(flyer, {.forward = 1.0, .cruiseMetersPerSecond = 2000.0});
    }
    const auto stoppedOnLowSide = [&](const SurfaceExplorer& targetPlayer) {
        return targetPlayer.altitudeMeters == 0.0 &&
               readSurfaceExplorerGroundElevationMeters(targetPlayer, surfaceRadiusMeters, &relief) == lowerGround;
    };
    if (!stoppedOnLowSide(walker) || !stoppedOnLowSide(flyer) ||
        glm::distance(stoppedAtWall, walker.chartMeters) > 0.13) {
        return false;
    }
    auto lookingUp = flyer;
    lookingUp.pitchRadians = 0.4;
    for (int repeat = 0; repeat < 20; ++repeat) {
        intoWall(lookingUp, {.forward = 1.0});
    }
    if (lookingUp.altitudeMeters > 0.1 ||
        readSurfaceExplorerGroundElevationMeters(lookingUp, surfaceRadiusMeters, &relief) != lowerGround) {
        return false;
    }

    auto shortStep = walker;
    const auto savedColumns = relief.planetaryCells->cellColumns;
    const auto testStep = [&](auto testPlayer, int layers) {
        auto step = low;
        step.topLayer += layers;
        std::ranges::fill(relief.planetaryCells->cellColumns, step);
        relief.planetaryCells->cellColumns[edge.firstCellIndex] = low;
        refreshPlanetarySurfaceReliefBounds(*relief.planetaryCells);
        collision.invalidateTerrain();
        for (int repeat = 0; repeat < 10; ++repeat) {
            intoWall(testPlayer, {.forward = 1.0});
        }
        return readSurfaceExplorerGroundElevationMeters(testPlayer, surfaceRadiusMeters, &relief);
    };
    const auto allowedStep = testStep(shortStep, maximumWalkingStepLayers);
    const auto blockedStep = testStep(shortStep, maximumWalkingStepLayers + 1);
    const bool stepLimit =
        allowedStep == lowerGround + maximumWalkingStepLayers * surfaceVoxelHeightMeters && blockedStep == lowerGround;
    std::printf("[planetary-relief] Jolt two-layer ground %.4f three-layer ground %.4f\n", allowedStep, blockedStep);
    relief.planetaryCells->cellColumns = savedColumns;
    refreshPlanetarySurfaceReliefBounds(*relief.planetaryCells);
    collision.invalidateTerrain();
    if (!stepLimit) {
        return false;
    }

    intoWall(flyer, {.vertical = 1.0, .cruiseMetersPerSecond = 2000.0});
    intoWall(flyer, {.vertical = 1.0, .cruiseMetersPerSecond = 2000.0});
    for (int repeat = 0; repeat < 4; ++repeat) {
        intoWall(flyer, {.forward = 1.0});
    }
    if (readSurfaceExplorerGroundElevationMeters(flyer, surfaceRadiusMeters, &relief) != upperGround) {
        return false;
    }

    walker = placeSurfaceExplorer(direction + 0.5 * towardHigher / surfaceRadiusMeters);
    walker.yawRadians = std::atan2(-glm::dot(towardHigher, walker.east), glm::dot(towardHigher, walker.south));
    advanceSurfaceExplorer(collision, walker, {.forward = 1.0}, surfaceRadiusMeters,
                           surfaceGravityMetersPerSecondSquared, 1000.0, 0.5, &relief);
    if (readSurfaceExplorerGroundElevationMeters(walker, surfaceRadiusMeters, &relief) != lowerGround ||
        walker.altitudeMeters <= 0.0 || walker.radialVelocityMetersPerSecond >= 0.0) {
        return false;
    }

    const auto tangent = glm::normalize(glm::cross(towardHigher, direction));
    auto acrossCorner = placeSurfaceExplorer(direction - 0.2 * towardHigher / (std::sqrt(2.0) * surfaceRadiusMeters));
    const auto chartNormal = glm::normalize(towardHigher - glm::dot(towardHigher, acrossCorner.up) * acrossCorner.up);
    acrossCorner.east = glm::normalize(chartNormal - tangent);
    acrossCorner.south = glm::cross(acrossCorner.east, acrossCorner.up);
    constexpr glm::dvec2 start{-0.060, 0.200};
    constexpr glm::dvec2 end{0.180, -0.035};
    const auto groundAt = [&](glm::dvec2 position) {
        auto sample = acrossCorner;
        sample.chartMeters = position;
        return readSurfaceExplorerGroundElevationMeters(sample, surfaceRadiusMeters, &relief);
    };
    if (groundAt(start) != lowerGround || groundAt(end) != lowerGround ||
        groundAt(glm::mix(start, end, 0.28)) != upperGround) {
        return false;
    }
    acrossCorner.chartMeters = start;
    const auto travel = end - start;
    acrossCorner.yawRadians = std::atan2(travel.x, -travel.y);
    advanceSurfaceExplorer(collision, acrossCorner, {.forward = 1.0}, surfaceRadiusMeters,
                           surfaceGravityMetersPerSecondSquared, 1000.0, glm::length(travel) / walkMetersPerSecond,
                           &relief);
    if (glm::distance(acrossCorner.chartMeters, end) < 0.05 || acrossCorner.altitudeMeters != 0.0 ||
        groundAt(acrossCorner.chartMeters) != lowerGround) {
        return false;
    }

    return verifyRegionalBoundaryGeometry(player, relief, towardHigher, tangent, lowerGround, upperGround);
}

[[nodiscard]] bool verifiesRegionalWallStitch() {
    constexpr float spacing = 1.0f / surfaceCellsPerMeter;
    std::vector<glm::vec4> wall;
    appendRegionalSurfaceWall(wall, {-2.0f, 0.0f, 2.0f, eastCoarseEdge}, {16, 1}, {16, 0}, -2.0, 0.0, 1800.0f);
    return wall.size() == surfaceWallDrawWords && wall[0] == glm::vec4(0.0f, spacing, 0.0f, 0.0f) &&
           wall[1] == glm::vec4(0.0f, spacing, 0.0f, 0.0f) && wall[2].z == 1800.0f;
}

[[nodiscard]] bool verifiesMultiKilometerCliffAndPerCellTemperatureRelief() {
    SurfacePlayerCollision collision;
    const auto grid = simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        simulation::sphere::standardPlanetarySubdivisionLevel, surfaceRadiusMeters);
    const auto& edge = grid->edges.front();
    std::vector<double> elevationsMeters(grid->totalCellCount, 1'500.0);
    std::vector<double> temperaturesKelvin(grid->totalCellCount, 1'800.0);
    elevationsMeters[edge.firstCellIndex] = -2'500.0;
    temperaturesKelvin[edge.firstCellIndex] = 300.0;
    const SurfaceRelief cliffRelief{
        .planetaryCells = buildPlanetarySurfaceRelief(grid, elevationsMeters, temperaturesKelvin),
    };
    const auto& planetary = *cliffRelief.planetaryCells;
    if (planetary.isUniformElevation || planetary.isUniformTemperature ||
        planetary.minimumTopLayer != makeSurfaceVoxelColumn(-2'500.0).topLayer ||
        planetary.maximumTopLayer != makeSurfaceVoxelColumn(1'500.0).topLayer) {
        return false;
    }

    const auto edgeMidpoint = glm::normalize(vector(edge.voronoiStartDirection) + vector(edge.voronoiEndDirection));
    const auto towardHigher = glm::normalize(vector(grid->cellDirections[edge.secondCellIndex]) -
                                             vector(grid->cellDirections[edge.firstCellIndex]));
    auto walker = placeSurfaceExplorer(edgeMidpoint - 1.5 * towardHigher / surfaceRadiusMeters);
    walker.yawRadians = std::atan2(glm::dot(towardHigher, walker.east), -glm::dot(towardHigher, walker.south));
    for (int step = 0; step < 10; ++step) {
        advanceSurfaceExplorer(collision, walker, {.forward = 1.0}, surfaceRadiusMeters,
                               surfaceGravityMetersPerSecondSquared, 1000.0, 0.1, &cliffRelief);
    }
    const double groundAfterWalk = readSurfaceExplorerGroundElevationMeters(walker, surfaceRadiusMeters, &cliffRelief);
    if (groundAfterWalk != -2'500.0 || walker.altitudeMeters != 0.0) {
        return false;
    }

    const std::array<glm::vec4, 1> seamChunk{{{-2.0f, -2.0f, 4.0f, 0.0f}}};
    RegionalSurfaceGeometry geometry;
    PlanetSurfaceUniforms uniforms{};
    buildRegionalSurfaceGeometry(geometry, uniforms, seamChunk, placeSurfaceExplorer(edgeMidpoint), surfaceRadiusMeters,
                                 &cliffRelief);
    if (geometry.mixedChunkCount != 1U || geometry.wallCount == 0U) {
        return false;
    }
    constexpr std::size_t cellValueWords = cellsPerSurfaceChunkSide * cellsPerSurfaceChunkSide / 4U;
    const std::size_t temperatureStart = uniforms.regionalGeometry.z + 1U + cellValueWords;
    bool sawColdRoof = false;
    bool sawHotRoof = false;
    for (std::size_t wordOffset = 0U; wordOffset < cellValueWords; ++wordOffset) {
        const glm::vec4 packed = geometry.drawWords[temperatureStart + wordOffset];
        for (int component = 0; component < 4; ++component) {
            sawColdRoof |= packed[component] == 300.0f;
            sawHotRoof |= packed[component] == 1'800.0f;
        }
    }
    const float wallTemperature = geometry.drawWords[uniforms.regionalGeometry.x + 2U].z;
    return sawColdRoof && sawHotRoof && wallTemperature == 1'800.0f;
}

} // namespace

bool verifyRegionalSurfaceRelief() {
    const bool landing = verifiesPlanetaryLandingAndUniformFastPath();
    const bool boundary = verifiesPlanetaryBoundaryCollisionAndGeometry();
    const bool stitch = verifiesRegionalWallStitch();
    const bool emptyAndTies = verifyEmptyGridFallbackAndBoundaryVoxelTieAgreement();
    const bool multiKilometerCliff = verifiesMultiKilometerCliffAndPerCellTemperatureRelief();
    std::printf("[planetary-relief] L=4 landing, reset and roof sampling=%d right-angle risers match occupied "
                "columns=%d coarse edge chord=%d empty fallback and boundary ties=%d 4 km cliff & cell emission=%d\n",
                landing, boundary, stitch, emptyAndTies, multiKilometerCliff);
    return landing && boundary && stitch && emptyAndTies && multiKilometerCliff;
}

} // namespace derivean::application::test
