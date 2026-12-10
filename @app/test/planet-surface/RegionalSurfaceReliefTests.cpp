// 275 lines. Regional surface fixtures share the same thermal and occupied-ground checks.
#include "GpuContractTests.hpp"
#include "VerifyRegionalLidDeformation.hpp"
#include "VerifyTranslatedCrustColumn.hpp"

#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "regional-surface-relief/fn/BuildRegionalSurfaceRelief.hpp"
#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/BuildRegionalSurfaceGeometry.hpp"
#include "regional-surface-walls/fn/AppendRegionalSurfaceWall.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::application::test {

namespace {

using namespace engine::surfaceExplorer;
using namespace simulation::postImpact;
using namespace render::world;

[[nodiscard]] glm::dvec3 vector(simulation::math::Vector3Double value) noexcept {
    return {value.coordinateX, value.coordinateY, value.coordinateZ};
}

[[nodiscard]] bool verifiesRegionalLanding() {
    constexpr double hundredThousandYears = 100000.0 * 365.25 * 86400.0;
    const auto cooled = evaluateSurfaceCooling({{hundredThousandYears}});
    const auto initial = evaluateSurfaceCooling({{0.0}});
    if (!cooled || !initial) return false;
    const SurfaceRelief cooledTerrain{.regions = buildRegionalSurfaceRelief(*cooled, surfaceRadiusMeters)};
    const SurfaceRelief initialTerrain{.regions = buildRegionalSurfaceRelief(*initial, surfaceRadiusMeters)};
    const auto& grid = postImpactPlanetGrid();
    const auto& contractions = cooled->surfaceContraction;
    const auto [lower, higher] = std::ranges::minmax_element(contractions, {}, &PostImpactSurfaceContraction::volumeChangeCubicMetersPerSquareMeter);
    const double lowerElevation = computeRadialSurfaceElevationMeters(lower->volumeChangeCubicMetersPerSquareMeter, surfaceRadiusMeters);
    const double higherElevation = computeRadialSurfaceElevationMeters(higher->volumeChangeCubicMetersPerSquareMeter, surfaceRadiusMeters);
    if (higherElevation - lowerElevation < 1.0) return false;
    for (const auto* contraction : {lower, higher}) {
        const auto region = static_cast<std::size_t>(contraction - contractions.data());
        const auto direction = vector(grid.cellDirections[region]);
        const auto player = placeSurfaceExplorer(direction);
        const double ground = readSurfaceExplorerGroundElevationMeters(player, surfaceRadiusMeters, &cooledTerrain);
        const double rounded = surfaceVoxelColumnElevationMeters(cooledTerrain.regions->columns[region]);
        const auto view = readSurfaceExplorerView(player, surfaceRadiusMeters, &cooledTerrain);
        const std::array<glm::vec4, 1> chunks{{{-2.0f, -2.0f, 4.0f, 0.0f}}};
        RegionalSurfaceGeometry geometry;
        PlanetSurfaceUniforms uniforms{};
        buildRegionalSurfaceGeometry(geometry, uniforms, chunks, player, surfaceRadiusMeters, &cooledTerrain);
        const double resetGround = readSurfaceExplorerGroundElevationMeters(player, surfaceRadiusMeters, &initialTerrain);
        if (ground != rounded || view.eyeMeters.y <= ground || player.altitudeMeters != 0.0 ||
            geometry.chunkCount != 1U || geometry.wallCount != 0U || geometry.drawWords[1].x != ground ||
            resetGround != 0.0) {
            std::printf("[regional-relief] region %zu: ground %.4f, expected %.4f, eye %.4f, reset %.4f, roof/wall %u/%u\n",
                region, ground, rounded, view.eyeMeters.y, resetGround, geometry.chunkCount, geometry.wallCount);
            return false;
        }
    }
    std::printf("[regional-relief] 100k yr: free cooling extrema %.3f / %.3f m\n", lowerElevation, higherElevation);
    if (!cooled->lidDeformation || cooled->lidDeformation->contactCount != 6) return false;
    bool allWallsMatch = true;
    for (std::size_t index = 0; index < cooled->lidDeformation->contactCount; ++index) {
        allWallsMatch = verifyRegionalLidDeformation(*cooled, index) && allWallsMatch;
    }
    return verifyTranslatedCrustColumn(*cooled) && allWallsMatch;
}

[[nodiscard]] bool verifiesRegionalBoundary() {
    engine::surfaceExplorer::SurfacePlayerCollision collision;
    const auto& edge = postImpactPlanetGrid().edges.front();
    const auto direction = glm::normalize(vector(edge.voronoiStartDirection) + vector(edge.voronoiEndDirection));
    auto player = placeSurfaceExplorer(direction);
    constexpr double depthMeters = -32.0;
    const auto low = makeSurfaceVoxelColumn(depthMeters, surfaceRadiusMeters);
    const auto high = makeSurfaceVoxelColumn(0.0, surfaceRadiusMeters);
    constexpr double coverMotionMeters = 0.25;
    PostImpactPlanetCooling loaded{};
    auto& lowerCover = loaded.surfaceContraction[edge.firstCellIndex];
    auto& upperCover = loaded.surfaceContraction[edge.secondCellIndex];
    lowerCover.volumeChangeCubicMetersPerSquareMeter = depthMeters + coverMotionMeters;
    upperCover.volumeChangeCubicMetersPerSquareMeter = -coverMotionMeters;
    lowerCover.solidDepthMeters = upperCover.solidDepthMeters = 1.0;
    const auto rest = buildRegionalSurfaceRelief(loaded, surfaceRadiusMeters);
    loaded.meltCooling.emplace();
    loaded.meltCooling->regions = {edge.firstCellIndex, edge.secondCellIndex};
    loaded.meltCooling->coverDisplacementsMeters = {-coverMotionMeters, coverMotionMeters};
    SurfaceRelief relief{.reference = high, .regions = buildRegionalSurfaceRelief(loaded, surfaceRadiusMeters)};
    const auto& lower = relief.regions->columns[edge.firstCellIndex];
    const auto& upper = relief.regions->columns[edge.secondCellIndex];
    const auto& previousLower = rest.columns[edge.firstCellIndex];
    const auto& previousUpper = rest.columns[edge.secondCellIndex];
    const bool occupiedCover = lower.topLayer == low.topLayer && upper.topLayer == high.topLayer &&
        lower.topLayer - previousLower.topLayer == -2 && upper.topLayer - previousUpper.topLayer == 2 &&
        lower.topLayer - *lower.solidBaseLayer == previousLower.topLayer - *previousLower.solidBaseLayer &&
        upper.topLayer - *upper.solidBaseLayer == previousUpper.topLayer - *previousUpper.solidBaseLayer;
    if (!occupiedCover) return false;
    const auto edgeObserver = placeSurfaceExplorer(direction);
    const std::array<glm::vec4, 1> chunks{{{-2.0f, -2.0f, 4.0f, 0.0f}}};
    RegionalSurfaceGeometry geometry;
    PlanetSurfaceUniforms uniforms{};
    buildRegionalSurfaceGeometry(geometry, uniforms, chunks, edgeObserver, surfaceRadiusMeters, &relief);
    if (geometry.wallCount == 0) return false;
    const auto& grid = postImpactPlanetGrid();
    const auto towardHigher = glm::normalize(vector(grid.cellDirections[edge.secondCellIndex]) -
        vector(grid.cellDirections[edge.firstCellIndex]));
    const double lowerGround = sampleSurfaceReliefElevationMeters(relief, direction - towardHigher / surfaceRadiusMeters, surfaceRadiusMeters);
    const double upperGround = sampleSurfaceReliefElevationMeters(relief, direction + towardHigher / surfaceRadiusMeters, surfaceRadiusMeters);
    if (lowerGround != surfaceVoxelColumnElevationMeters(low) || upperGround != surfaceVoxelColumnElevationMeters(high)) return false;
    auto walker = placeSurfaceExplorer(direction - towardHigher / surfaceRadiusMeters);
    walker.yawRadians = std::atan2(glm::dot(towardHigher, walker.east), -glm::dot(towardHigher, walker.south));
    advanceSurfaceExplorer(collision, walker, {.forward = 1.0}, surfaceRadiusMeters, surfaceGravityMetersPerSecondSquared,
        1000.0, 0.5, &relief);
    const double traveledToWall = glm::length(walker.chartMeters);
    if (traveledToWall < 0.3 || traveledToWall > 1.0 || walker.altitudeMeters != 0.0 ||
        readSurfaceExplorerGroundElevationMeters(walker, surfaceRadiusMeters, &relief) != lowerGround) return false;
    const auto stoppedAtWall = walker.chartMeters;
    auto flyer = walker;
    flyer.flying = true;
    flyer.pitchRadians = 0.0;
    const auto intoWall = [&](SurfaceExplorer& player, SurfaceMotion motion) {
        advanceSurfaceExplorer(collision, player, motion, surfaceRadiusMeters, surfaceGravityMetersPerSecondSquared, 1000.0, 0.1, &relief);
    };
    for (int repeat = 0; repeat < 20; ++repeat) {
        intoWall(walker, {.forward = 1.0});
        intoWall(flyer, {.forward = 1.0, .cruiseMetersPerSecond = 2000.0});
    }
    const auto stoppedOnLowSide = [&](const SurfaceExplorer& player) {
        return player.altitudeMeters == 0.0 &&
            readSurfaceExplorerGroundElevationMeters(player, surfaceRadiusMeters, &relief) == lowerGround;
    };
    if (!stoppedOnLowSide(walker) || !stoppedOnLowSide(flyer) ||
        glm::distance(stoppedAtWall, walker.chartMeters) > 0.13) return false;
    auto lookingUp = flyer;
    lookingUp.pitchRadians = 0.4;
    for (int repeat = 0; repeat < 20; ++repeat) intoWall(lookingUp, {.forward = 1.0});
    if (lookingUp.altitudeMeters > 0.1 ||
        readSurfaceExplorerGroundElevationMeters(lookingUp, surfaceRadiusMeters, &relief) != lowerGround) return false;
    auto shortStep = walker;
    const auto limits = relief.regions->columns;
    const auto testStep = [&](auto player, int layers) {
        auto step = low;
        step.topLayer += layers;
        relief.regions->columns.fill(step);
        relief.regions->columns[edge.firstCellIndex] = low;
        collision.invalidateTerrain();
        for (int repeat = 0; repeat < 10; ++repeat) intoWall(player, {.forward = 1.0});
        return readSurfaceExplorerGroundElevationMeters(player, surfaceRadiusMeters, &relief);
    };
    const auto allowedStep = testStep(shortStep, maximumWalkingStepLayers);
    const auto blockedStep = testStep(shortStep, maximumWalkingStepLayers + 1);
    const bool stepLimit = allowedStep == lowerGround + maximumWalkingStepLayers * surfaceVoxelHeightMeters &&
        blockedStep == lowerGround;
    std::printf("[regional-relief] Jolt four-layer ground %.4f fifth-layer ground %.4f\n", allowedStep, blockedStep);
    relief.regions->columns = limits;
    collision.invalidateTerrain();
    if (!stepLimit) return false;
    intoWall(flyer, {.vertical = 1.0, .cruiseMetersPerSecond = 2000.0});
    intoWall(flyer, {.vertical = 1.0, .cruiseMetersPerSecond = 2000.0});
    for (int repeat = 0; repeat < 4; ++repeat) intoWall(flyer, {.forward = 1.0});
    if (readSurfaceExplorerGroundElevationMeters(flyer, surfaceRadiusMeters, &relief) != upperGround) return false;

    walker = placeSurfaceExplorer(direction + 0.5 * towardHigher / surfaceRadiusMeters);
    walker.yawRadians = std::atan2(-glm::dot(towardHigher, walker.east), glm::dot(towardHigher, walker.south));
    advanceSurfaceExplorer(collision, walker, {.forward = 1.0}, surfaceRadiusMeters, surfaceGravityMetersPerSecondSquared,
        1000.0, 0.5, &relief);
    if (readSurfaceExplorerGroundElevationMeters(walker, surfaceRadiusMeters, &relief) != lowerGround ||
        walker.altitudeMeters <= 0.0 || walker.radialVelocityMetersPerSecond >= 0.0) return false;

    const auto tangent = glm::normalize(glm::cross(towardHigher, direction));
    // A diagonal step can clip a raised voxel even though both endpoints are below the cliff.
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
        groundAt(glm::mix(start, end, 0.28)) != upperGround) return false;
    acrossCorner.chartMeters = start;
    const auto travel = end - start;
    acrossCorner.yawRadians = std::atan2(travel.x, -travel.y);
    advanceSurfaceExplorer(collision, acrossCorner, {.forward = 1.0}, surfaceRadiusMeters, surfaceGravityMetersPerSecondSquared,
        1000.0, glm::length(travel) / walkMetersPerSecond, &relief);
    if (glm::distance(acrossCorner.chartMeters, end) < 0.05 ||
        acrossCorner.altitudeMeters != 0.0 || groundAt(acrossCorner.chartMeters) != lowerGround) return false;

    player.east = glm::normalize(towardHigher + tangent);
    player.south = glm::cross(player.east, player.up);
    const std::array<glm::vec4, 4> chunks{{{-2.0f, -2.0f, 2.0f, 0.0f}, {0.0f, -2.0f, 2.0f, 0.0f},
        {-2.0f, 0.0f, 2.0f, 0.0f}, {0.0f, 0.0f, 2.0f, 0.0f}}};
    RegionalSurfaceGeometry geometry;
    PlanetSurfaceUniforms uniforms{};
    buildRegionalSurfaceGeometry(geometry, uniforms, chunks, player, surfaceRadiusMeters, &relief);
    if (geometry.mixedChunkCount == 0U || geometry.chunkCount + geometry.mixedChunkCount != chunks.size() ||
        geometry.drawWords.size() != uniforms.regionalGeometry.x + geometry.wallCount * surfaceWallDrawWords) return false;

    constexpr std::size_t cellsPerSide = cellsPerSurfaceChunkSide;
    constexpr double spacing = 1.0 / surfaceCellsPerMeter;
    bool sawLower = false;
    bool sawUpper = false;
    for (std::size_t index = 0; index < geometry.mixedChunkCount; ++index) {
        const auto start = uniforms.regionalGeometry.z + index * mixedSurfaceChunkDrawWords;
        const auto roof = geometry.drawWords[start];
        for (std::size_t cell = 0; cell < cellsPerSide * cellsPerSide; ++cell) {
            const float top = geometry.drawWords[start + 1U + cell / 4U][cell % 4U];
            for (double offset : {0.05, 0.95}) {
                player.chartMeters = glm::dvec2(roof) + spacing * glm::dvec2(
                    cell % cellsPerSide + offset, cell / cellsPerSide + offset);
                if (readSurfaceExplorerGroundElevationMeters(player, surfaceRadiusMeters, &relief) != top) return false;
            }
            sawLower |= top == lowerGround;
            sawUpper |= top == upperGround;
        }
    }

    bool eastFace = false;
    bool southFace = false;
    for (std::size_t index = uniforms.regionalGeometry.x; index < geometry.drawWords.size(); index += surfaceWallDrawWords) {
        const auto edgeMeters = glm::dvec4(geometry.drawWords[index]);
        const glm::dvec2 start{edgeMeters.x, edgeMeters.y};
        const glm::dvec2 end{edgeMeters.z, edgeMeters.w};
        const glm::dvec2 edge = end - start;
        if (glm::length(edge) != spacing || (edge.x != 0.0 && edge.y != 0.0) ||
            start / spacing != glm::floor(start / spacing) || end / spacing != glm::floor(end / spacing)) return false;
        const auto across = glm::dvec2{-edge.y, edge.x} * 0.25;
        const auto midpoint = 0.5 * (start + end);
        player.chartMeters = midpoint + across;
        const double firstGround = readSurfaceExplorerGroundElevationMeters(player, surfaceRadiusMeters, &relief);
        player.chartMeters = midpoint - across;
        const double secondGround = readSurfaceExplorerGroundElevationMeters(player, surfaceRadiusMeters, &relief);
        const auto [lower, upper] = std::minmax(firstGround, secondGround);
        if (lower != lowerGround || upper != upperGround ||
            geometry.drawWords[index + 2U].x != lower || geometry.drawWords[index + 2U].y != upper) return false;
        eastFace |= edge.x == 0.0;
        southFace |= edge.y == 0.0;
    }
    return sawLower && sawUpper && eastFace && southFace;
}

[[nodiscard]] bool verifiesRegionalWallStitch() {
    // One fine-piece endpoint shares the coarse roof's chord. The even vertex stays fixed.
    constexpr float spacing = 1.0f / surfaceCellsPerMeter;
    std::vector<glm::vec4> wall;
    appendRegionalSurfaceWall(wall, {-2.0f, 0.0f, 2.0f, eastCoarseEdge}, {16, 1}, {16, 0}, -2.0, 0.0);
    return wall.size() == surfaceWallDrawWords && wall[0] == glm::vec4(0.0f, spacing, 0.0f, 0.0f) &&
        wall[1] == glm::vec4(0.0f, spacing, 0.0f, 0.0f);
}

} // namespace

bool verifyRegionalSurfaceRelief() {
    const bool landing = verifiesRegionalLanding();
    const bool boundary = verifiesRegionalBoundary();
    const bool stitch = verifiesRegionalWallStitch();
    std::printf("[regional-relief] landing, reset and roof sampling=%d right-angle risers match occupied columns=%d coarse edge chord=%d\n",
        landing, boundary, stitch);
    return landing && boundary && stitch;
}

} // namespace derivean::application::test
