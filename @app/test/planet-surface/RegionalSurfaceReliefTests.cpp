#include "GpuContractTests.hpp"

#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"
#include "planet-surface-heating/fn/BuildSurfaceHeatingPatch.hpp"
#include "planet-surface-site/fn/BuildSurfaceSpawn.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "regional-surface-geometry/fn/BuildRegionalSurfaceGeometry.hpp"
#include "regional-surface-walls/fn/AppendRegionalSurfaceWall.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"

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
    const auto cooled = evaluateSurfaceCooling({hundredThousandYears, MantleConvection::Enabled, true});
    const auto initial = evaluateSurfaceCooling({0.0, MantleConvection::Enabled, true});
    if (!cooled || !cooled->planet || !initial || !initial->planet) return false;
    const auto site = buildSurfaceSpawn();
    const auto cooledPatch = buildSurfaceHeatingPatch(site, *cooled);
    const auto initialPatch = buildSurfaceHeatingPatch(site, *initial);
    if (!cooledPatch.relief.regions) return false;
    const auto& grid = postImpactPlanetGrid();
    const auto& contractions = cooled->planet->surfaceContraction;
    const auto [lower, higher] = std::ranges::minmax_element(contractions, {}, &PostImpactSurfaceContraction::volumeChangeCubicMetersPerSquareMeter);
    const double lowerElevation = computeRadialSurfaceElevationMeters(lower->volumeChangeCubicMetersPerSquareMeter, surfaceRadiusMeters);
    const double higherElevation = computeRadialSurfaceElevationMeters(higher->volumeChangeCubicMetersPerSquareMeter, surfaceRadiusMeters);
    if (higherElevation - lowerElevation < 1.0) return false;
    const auto regionAt = [&](glm::dvec3 direction) {
        return locatePostImpactPlanetRegion({direction.x, direction.y, direction.z});
    };
    // Place the complete local fixture and its rim inside one region.
    const auto referenceRegion = regionAt(site.up);
    const auto initialRadiance = computeSurfaceEmissionRadiance(initial->planet->surfaceTemperaturesKelvin[referenceRegion]);
    if (std::ranges::any_of(initialPatch.emission, [&](const auto& emission) { return emission != initialRadiance; })) {
        std::printf("[regional-relief] year-zero fixture differs from its seeded regional temperature\n");
        return false;
    }
    const double fixtureExtent = 1.5 * readSurfaceFootprintWidthMeters(cooledPatch.relief) + 1.0;
    for (double east : {-fixtureExtent, fixtureExtent}) {
        for (double south : {-fixtureExtent, fixtureExtent}) {
            if (regionAt(site.up + (site.east * east + site.south * south) / surfaceRadiusMeters) != referenceRegion) {
                std::printf("[regional-relief] fixture rim crosses the bounds of region %zu\n", referenceRegion);
                return false;
            }
        }
    }
    const auto siteColumn = cooledPatch.relief.regions->columns[referenceRegion];
    if (cooledPatch.relief.reference.topLayer != siteColumn.topLayer ||
        std::ranges::any_of(cooledPatch.relief.columns, [&](const auto& column) { return column.topLayer != siteColumn.topLayer; })) {
        std::printf("[regional-relief] uniform fixture differs from its regional surface\n");
        return false;
    }
    for (const auto* contraction : {lower, higher}) {
        const auto region = static_cast<std::size_t>(contraction - contractions.data());
        const auto direction = vector(grid.cellDirections[region]);
        const auto player = placeSurfaceExplorer(direction);
        const double ground = readSurfaceExplorerGroundElevationMeters(player, surfaceRadiusMeters, &cooledPatch.relief);
        const double rounded = surfaceVoxelColumnElevationMeters(
            makeSurfaceVoxelColumn(contraction->volumeChangeCubicMetersPerSquareMeter, surfaceRadiusMeters));
        const auto view = readSurfaceExplorerView(player, surfaceRadiusMeters, &cooledPatch.relief);
        const std::array<glm::vec4, 1> chunks{{{-2.0f, -2.0f, 4.0f, 0.0f}}};
        RegionalSurfaceGeometry geometry;
        PlanetSurfaceUniforms uniforms{};
        buildRegionalSurfaceGeometry(geometry, uniforms, chunks, player, surfaceRadiusMeters, &cooledPatch.relief);
        const double resetGround = readSurfaceExplorerGroundElevationMeters(player, surfaceRadiusMeters, &initialPatch.relief);
        if (ground != rounded || view.eyeMeters.y <= ground || player.altitudeMeters != 0.0 ||
            geometry.chunkCount != 1U || geometry.wallCount != 0U || geometry.drawWords[1].x != ground ||
            resetGround != 0.0) {
            std::printf("[regional-relief] region %zu: ground %.4f, expected %.4f, eye %.4f, reset %.4f, roof/wall %u/%u\n",
                region, ground, rounded, view.eyeMeters.y, resetGround, geometry.chunkCount, geometry.wallCount);
            return false;
        }
    }
    std::printf("[regional-relief] 100k yr: two occupied surfaces %.3f / %.3f m\n", lowerElevation, higherElevation);
    return true;
}

[[nodiscard]] bool verifiesRegionalBoundary() {
    const auto& edge = postImpactPlanetGrid().edges.front();
    const auto direction = glm::normalize(vector(edge.voronoiStartDirection) + vector(edge.voronoiEndDirection));
    const auto player = placeSurfaceExplorer(direction);
    constexpr double depthMeters = -32.0;
    const auto low = makeSurfaceVoxelColumn(depthMeters, surfaceRadiusMeters);
    const auto high = makeSurfaceVoxelColumn(0.0, surfaceRadiusMeters);
    SurfaceRelief relief{player.east, player.up, player.south, 0, high, {}};
    relief.regions.emplace();
    relief.regions->columns.fill(high);
    relief.regions->columns[edge.firstCellIndex] = low;
    const auto& grid = postImpactPlanetGrid();
    const auto towardHigher = glm::normalize(vector(grid.cellDirections[edge.secondCellIndex]) -
        vector(grid.cellDirections[edge.firstCellIndex]));
    const double lowerGround = sampleSurfaceReliefElevationMeters(relief, direction - towardHigher / surfaceRadiusMeters, surfaceRadiusMeters);
    const double upperGround = sampleSurfaceReliefElevationMeters(relief, direction + towardHigher / surfaceRadiusMeters, surfaceRadiusMeters);
    if (lowerGround != surfaceVoxelColumnElevationMeters(low) || upperGround != surfaceVoxelColumnElevationMeters(high)) return false;
    auto walker = placeSurfaceExplorer(direction - 0.5 * towardHigher / surfaceRadiusMeters);
    walker.yawRadians = std::atan2(glm::dot(towardHigher, walker.east), -glm::dot(towardHigher, walker.south));
    advanceSurfaceExplorer(walker, {.forward = 1.0}, surfaceRadiusMeters, surfaceGravityMetersPerSecondSquared,
        1000.0, 0.5, &relief);
    if (walker.chartMeters != glm::dvec2{} || walker.altitudeMeters != 0.0) return false;

    walker = placeSurfaceExplorer(direction + 0.5 * towardHigher / surfaceRadiusMeters);
    walker.yawRadians = std::atan2(-glm::dot(towardHigher, walker.east), glm::dot(towardHigher, walker.south));
    advanceSurfaceExplorer(walker, {.forward = 1.0}, surfaceRadiusMeters, surfaceGravityMetersPerSecondSquared,
        1000.0, 0.5, &relief);
    if (readSurfaceExplorerGroundElevationMeters(walker, surfaceRadiusMeters, &relief) != lowerGround ||
        walker.altitudeMeters <= 0.0 || walker.radialVelocityMetersPerSecond >= 0.0) return false;

    const std::array<glm::vec4, 2> chunks{{{-8.0f, -8.0f, 16.0f, 0.0f},
        {8.0f, -8.0f, 16.0f, 2.0f}}};
    RegionalSurfaceGeometry geometry;
    PlanetSurfaceUniforms uniforms{};
    buildRegionalSurfaceGeometry(geometry, uniforms, chunks, player, surfaceRadiusMeters, &relief);
    bool sawLower = false;
    bool sawUpper = false;
    for (std::size_t index = 0; index < uniforms.regionalGeometry.x; index += surfaceChunkDrawWords) {
        const auto record = geometry.drawWords[index + 1U];
        sawLower |= record.x == lowerGround && record.y == static_cast<float>(edge.firstCellIndex + 1U);
        sawUpper |= record.x == upperGround && record.y == static_cast<float>(edge.secondCellIndex + 1U);
    }
    if (!sawLower || !sawUpper || geometry.wallCount == 0U ||
        geometry.drawWords.size() != uniforms.regionalGeometry.x + geometry.wallCount * surfaceWallDrawWords) return false;
    double wallLength = 0.0;
    for (std::size_t index = uniforms.regionalGeometry.x; index < geometry.drawWords.size(); index += surfaceWallDrawWords) {
        const auto lowerStart = glm::dvec3{geometry.drawWords[index]};
        const auto lowerEnd = glm::dvec3{geometry.drawWords[index + 1U]};
        const auto upperStart = glm::dvec3{geometry.drawWords[index + 2U]};
        if (geometry.drawWords[index].w != lowerGround || geometry.drawWords[index + 1U].w != lowerGround ||
            geometry.drawWords[index + 2U].w != upperGround || geometry.drawWords[index + 3U].w != upperGround) return false;
        wallLength += glm::length(lowerEnd - lowerStart);
        if (std::abs(glm::length(upperStart - lowerStart) - (upperGround - lowerGround)) > 1e-4) return false;
    }
    return wallLength >= 15.9;
}

[[nodiscard]] bool verifiesNearTileEdgeWall() {
    // A nearly coincident bisector belongs to the tile containing its positive offset.
    constexpr double offsetMeters = 1e-9;
    constexpr double tileEdgeMeters = 16.0;
    std::vector<glm::vec4> wall;
    appendRegionalSurfaceWall(wall, {0.0f, 0.0f, tileEdgeMeters, 0.0f},
        {offsetMeters, 0.0}, {offsetMeters, tileEdgeMeters}, {1.0, 0.0, -offsetMeters},
        -32.0, 0.0, surfaceRadiusMeters);
    double length = 0.0;
    for (std::size_t index = 0; index < wall.size(); index += surfaceWallDrawWords) {
        length += glm::distance(glm::dvec3{wall[index]}, glm::dvec3{wall[index + 1U]});
    }
    return std::abs(length - tileEdgeMeters) < 1e-4;
}

} // namespace

bool verifyRegionalSurfaceRelief() {
    const bool landing = verifiesRegionalLanding();
    const bool boundary = verifiesRegionalBoundary();
    const bool nearTileEdge = verifiesNearTileEdgeWall();
    std::printf("[regional-relief] landing, reset and roof sampling=%d boundary and risers=%d near tile edge=%d\n",
        landing, boundary, nearTileEdge);
    return landing && boundary && nearTileEdge;
}

} // namespace derivean::application::test
