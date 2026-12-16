#include "surface-explorer/SurfaceExplorerTests.hpp"
#include "surface-explorer/SurfaceExplorerWalkFeelTests.hpp"

#include "planet-initialization/fn/InitializePlanet.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/ComputeMatteSurfaceAlbedo.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace surfaceExplorer;

bool checkVoronoiReliefSampling() {
    simulation::planetInitialization::PlanetInitializationConfiguration configuration{};
    configuration.seed = 42U;
    configuration.subdivisionLevel = 2U;
    configuration.radialLayerCount = 8U;
    configuration.mixingAmplitude = 0.05;
    auto initialized = simulation::planetInitialization::initializePlanet(configuration);
    if (!initialized) {
        std::fprintf(stderr, "Surface test: planet initialization failed: %s\n", initialized.error().c_str());
        return false;
    }

    const auto& matter = *initialized->matter;
    const auto& fields = *matter.fields;
    const auto& grid = *matter.grid;
    const std::uint32_t columnCount = grid.totalCellCount;

    std::vector<double> elevations(columnCount, 0.0);
    std::vector<double> temperatures(columnCount, 0.0);
    std::vector<glm::vec3> albedos(columnCount, defaultMatteSurfaceAlbedoRgb);
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        elevations[column] = fields.surfaceRadiusMeters[column] - matter.reference.meanSurfaceRadiusMeters;
        const std::uint32_t topCell = 1U + column * fields.radialLayerCount + (fields.radialLayerCount - 1U);
        temperatures[column] = initialized->material[topCell].temperatureKelvin;
        albedos[column] = computeMatteSurfaceAlbedoRgb(0.12, 0.35, temperatures[column]);
    }
    const auto planetary = buildPlanetarySurfaceRelief(matter.grid, matter.reference.meanSurfaceRadiusMeters,
                                                       elevations, temperatures, albedos, true);
    if (!hasValidPlanetarySurfaceRelief(planetary) || planetary.isUniformElevation || planetary.isUniformTemperature) {
        std::fprintf(stderr, "Surface test: expected non-uniform Voronoi relief and temperature.\n");
        return false;
    }

    // Sampling exactly at a Voronoi vertex must recover that column's elevation and temperature.
    std::uint32_t hint = invalidDelaunayTriangleHint;
    const auto& vertexDirection = grid.cellDirections[7U];
    double continuousElevation = 0.0;
    const auto sample = samplePlanetarySurfaceWithHint(
        planetary, {vertexDirection.coordinateX, vertexDirection.coordinateY, vertexDirection.coordinateZ}, hint,
        &continuousElevation);
    if (sample.nearestColumnIndex != 7U || std::abs(continuousElevation - elevations[7U]) > 1.0e-3 ||
        std::abs(static_cast<double>(sample.surfaceTemperatureKelvin) - temperatures[7U]) > 0.25) {
        std::fprintf(stderr, "Surface test: Voronoi vertex sample mismatch.\n");
        return false;
    }
    return true;
}

bool checkLongDistanceChartRecentering() {
    const double radiusMeters = defaultPlanetReferenceRadiusMeters;
    auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, radiusMeters);
    std::vector<double> elevations(grid->totalCellCount, 0.0);
    for (std::uint32_t index = 0U; index < grid->totalCellCount; ++index) {
        elevations[index] = 250.0 * grid->cellDirections[index].coordinateY;
    }
    const SurfaceRelief relief{
        .reference = {},
        .planetaryCells =
            std::make_shared<const PlanetarySurfaceRelief>(buildPlanetarySurfaceRelief(grid, radiusMeters, elevations)),
        .revision = 1U,
    };

    SurfaceExplorer explorer = placeSurfaceExplorer({0.0, 0.0, 1.0});
    settleSurfaceLanding(explorer, radiusMeters, relief);
    toggleSurfaceFlight(explorer);
    explorer.altitudeMeters = 2500.0;
    explorer.pitchRadians = 0.0;

    SurfacePlayerCollision collision;
    SurfaceChunkStream stream;
    updateSurfaceChunkStream(stream, explorer.chartMeters, explorer.altitudeMeters);

    const glm::dvec3 startDirection = surfaceExplorerDirection(explorer, radiusMeters);
    const auto initialView = readSurfaceExplorerView(explorer, radiusMeters, &relief);
    const glm::dvec3 startWorldLook = surfaceDirectionToWorld(explorer, initialView.look);
    const glm::uvec2 startOrigin = explorer.surfaceGridOriginCells;

    SurfaceMotion flightMotion{};
    flightMotion.forward = 1.0;
    flightMotion.accelerated = true;
    flightMotion.cruiseMetersPerSecond = 800.0;

    int chartSwitches = 0;
    glm::uvec2 lastOrigin = startOrigin;
    // Fly >120 km across dozens of 4 km tangent charts.
    for (int stepIndex = 0; stepIndex < 160; ++stepIndex) {
        const glm::dvec3 beforeDirection = surfaceExplorerDirection(explorer, radiusMeters);
        const glm::dvec3 beforeLook =
            surfaceDirectionToWorld(explorer, readSurfaceExplorerView(explorer, radiusMeters, &relief).look);
        advanceSurfaceExplorer(collision, explorer, flightMotion, radiusMeters, 9.81, maximumSurfaceAltitudeMeters, 0.1,
                               &relief);
        updateSurfaceChunkStream(stream, explorer.chartMeters, explorer.altitudeMeters);
        if (explorer.surfaceGridOriginCells != lastOrigin) {
            ++chartSwitches;
            lastOrigin = explorer.surfaceGridOriginCells;
        }
        const glm::dvec3 afterDirection = surfaceExplorerDirection(explorer, radiusMeters);
        const glm::dvec3 afterLook =
            surfaceDirectionToWorld(explorer, readSurfaceExplorerView(explorer, radiusMeters, &relief).look);
        const double stepArcMeters =
            radiusMeters * std::acos(std::clamp(glm::dot(beforeDirection, afterDirection), -1.0, 1.0));
        if (!(stepArcMeters > 100.0 && stepArcMeters < 3500.0) || glm::dot(beforeLook, afterLook) < 0.999 ||
            glm::length(explorer.chartMeters) > reanchorDistanceMeters * 1.2 || stream.chunks.empty()) {
            std::fprintf(stderr, "Surface test: discontinuity during long-distance flight at step %d.\n", stepIndex);
            return false;
        }
    }

    const glm::dvec3 endDirection = surfaceExplorerDirection(explorer, radiusMeters);
    const double totalDistanceMeters =
        radiusMeters * std::acos(std::clamp(glm::dot(startDirection, endDirection), -1.0, 1.0));
    const glm::dvec3 endWorldLook =
        surfaceDirectionToWorld(explorer, readSurfaceExplorerView(explorer, radiusMeters, &relief).look);
    if (!(totalDistanceMeters > 100'000.0) || chartSwitches < 20 ||
        !std::isfinite(glm::dot(startWorldLook, endWorldLook))) {
        std::fprintf(stderr,
                     "Surface test: expected >100 km flight and >=20 chart switches (got %.1f m, %d switches).\n",
                     totalDistanceMeters, chartSwitches);
        return false;
    }
    return true;
}

bool checkJoltWalkingAndLanding() {
    const double radiusMeters = defaultPlanetReferenceRadiusMeters;
    auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, radiusMeters);
    std::vector<double> elevations(grid->totalCellCount, 0.0);
    for (std::uint32_t index = 0U; index < grid->totalCellCount; ++index) {
        elevations[index] =
            120.0 * grid->cellDirections[index].coordinateX + 80.0 * grid->cellDirections[index].coordinateZ;
    }
    const SurfaceRelief relief{
        .reference = {},
        .planetaryCells =
            std::make_shared<const PlanetarySurfaceRelief>(buildPlanetarySurfaceRelief(grid, radiusMeters, elevations)),
        .revision = 1U,
    };

    SurfaceExplorer explorer = placeSurfaceExplorer({0.3, 0.8, 0.5});
    settleSurfaceLanding(explorer, radiusMeters, relief);
    // Drop from 4 m above ground and verify Jolt lands cleanly on terrain without falling through.
    explorer.flying = false;
    explorer.altitudeMeters = 4.0;

    SurfacePlayerCollision collision;
    SurfaceMotion idle{};
    for (int stepIndex = 0; stepIndex < 150; ++stepIndex) {
        advanceSurfaceExplorer(collision, explorer, idle, radiusMeters, 9.81, maximumSurfaceAltitudeMeters, 0.02,
                               &relief);
    }
    if (explorer.altitudeMeters > 0.05 || std::abs(explorer.radialVelocityMetersPerSecond) > 1.0e-3) {
        std::fprintf(stderr, "Surface test: player failed to settle onto terrain (alt=%.4f, vel=%.4f).\n",
                     explorer.altitudeMeters, explorer.radialVelocityMetersPerSecond);
        return false;
    }

    // Walk forward 20 meters across sloped voxel terrain and verify continuous ground support.
    const glm::dvec2 startChart = explorer.chartMeters;
    SurfaceMotion walking{};
    walking.forward = 1.0;
    walking.accelerated = true;
    for (int stepIndex = 0; stepIndex < 150; ++stepIndex) {
        advanceSurfaceExplorer(collision, explorer, walking, radiusMeters, 9.81, maximumSurfaceAltitudeMeters, 0.02,
                               &relief);
        if (explorer.altitudeMeters < 0.0 || explorer.altitudeMeters > 0.35 || !std::isfinite(explorer.chartMeters.x)) {
            std::fprintf(stderr, "Surface test: walking lost ground contact (alt=%.4f).\n", explorer.altitudeMeters);
            return false;
        }
    }
    const double walkedMeters = glm::length(explorer.chartMeters - startChart);
    if (walkedMeters < 15.0) {
        std::fprintf(stderr, "Surface test: expected >=15 m walk distance (got %.2f m).\n", walkedMeters);
        return false;
    }

    // Jump and verify ascent then landing cleanly back on ground.
    SurfaceMotion jumpMotion{};
    jumpMotion.jump = true;
    advanceSurfaceExplorer(collision, explorer, jumpMotion, radiusMeters, 9.81, maximumSurfaceAltitudeMeters, 0.02,
                           &relief);
    double peakAltitude = explorer.altitudeMeters;
    for (int stepIndex = 0; stepIndex < 120; ++stepIndex) {
        advanceSurfaceExplorer(collision, explorer, idle, radiusMeters, 9.81, maximumSurfaceAltitudeMeters, 0.02,
                               &relief);
        peakAltitude = std::max(peakAltitude, explorer.altitudeMeters);
    }
    if (peakAltitude < 0.8 || explorer.altitudeMeters > 0.05) {
        std::fprintf(stderr, "Surface test: jump/landing check failed (peak=%.3f, final=%.3f).\n", peakAltitude,
                     explorer.altitudeMeters);
        return false;
    }
    return true;
}

} // namespace

bool checkSurfaceExplorer() {
    return checkVoronoiReliefSampling() && checkLongDistanceChartRecentering() && checkJoltWalkingAndLanding() &&
           checkSurfaceExplorerWalkFeel();
}

} // namespace derivean::engine::test
