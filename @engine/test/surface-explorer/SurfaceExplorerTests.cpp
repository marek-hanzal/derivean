#include "surface-explorer/SurfaceExplorerTests.hpp"
#include "surface-explorer/SurfaceExplorerWalkFeelTests.hpp"

#include "crustal-impacts/fn/BuildImpactCraterSpatialIndex.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "regional-crust-cascade/fn/EvaluateRegionalCrustCascade.hpp"
#include "regional-crust-cascade/service/RegionalCrustCascadeCache.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-collision-tile/schema/SurfaceCollisionPatch.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerFlightStep.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/ComputeMatteSurfaceAlbedo.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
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

bool checkParameterizedResolutionGeomorphAndBloomThresholds() {
    // 1. Verify single-constant voxel parameterization holds cleanly for both 0.25 m (4 cells/m) and 0.125 m (8
    // cells/m).
    for (const int candidateCellsPerMeter : {4, 8}) {
        const double voxelMeters = computeSurfaceVoxelSizeMeters(candidateCellsPerMeter);
        const int chunkMeters = computeSmallestSurfaceChunkMeters(candidateCellsPerMeter);
        const int stepLayers = computeMaximumWalkingStepLayers(candidateCellsPerMeter);
        const double stepMeters = static_cast<double>(stepLayers) * voxelMeters;
        const int patchReach = computeSurfaceCollisionPatchReach(chunkMeters);
        const int guaranteedReach = computeGuaranteedFineVoxelReachMeters(candidateCellsPerMeter);
        const float morphStart = computeSurfaceGeomorphStartMeters(candidateCellsPerMeter);
        const float morphEnd = computeSurfaceGeomorphEndMeters(candidateCellsPerMeter);
        if (chunkMeters * candidateCellsPerMeter != static_cast<int>(cellsPerSurfaceChunkSide) ||
            stepMeters < 0.25 - 1.0e-9 || stepMeters > 0.375 + 1.0e-9 ||
            static_cast<double>(patchReach * chunkMeters) < surfaceCollisionTileMarginMeters ||
            !(morphStart > 0.0f && morphStart < morphEnd && morphEnd < static_cast<float>(guaranteedReach))) {
            std::fprintf(stderr, "Surface test: resolution parameterization check failed for %d cells/m.\n",
                         candidateCellsPerMeter);
            return false;
        }
    }

    // 2. Verify live SurfaceChunkStream ring boundaries strictly enclose the geomorph transition band.
    SurfaceChunkStream groundStream{};
    const glm::dvec2 worstCaseOffsetPlayer{0.5 * surfaceStreamAnchorStepMeters - 0.05,
                                           0.5 * surfaceStreamAnchorStepMeters - 0.05};
    updateSurfaceChunkStream(groundStream, worstCaseOffsetPlayer, 0.2);
    std::size_t fineChunkCount = 0U;
    double minimumCoarseBorderDistanceMeters = 1.0e9;
    for (const auto& chunk : groundStream.chunks) {
        if (chunk.edgeMeters == smallestSurfaceChunkMeters) {
            ++fineChunkCount;
        } else {
            const double eastGap =
                std::max({static_cast<double>(chunk.westMeters) - worstCaseOffsetPlayer.x,
                          worstCaseOffsetPlayer.x - static_cast<double>(chunk.westMeters + chunk.edgeMeters), 0.0});
            const double southGap =
                std::max({static_cast<double>(chunk.northMeters) - worstCaseOffsetPlayer.y,
                          worstCaseOffsetPlayer.y - static_cast<double>(chunk.northMeters + chunk.edgeMeters), 0.0});
            minimumCoarseBorderDistanceMeters =
                std::min(minimumCoarseBorderDistanceMeters, std::hypot(eastGap, southGap));
        }
    }
    if (fineChunkCount == 0U || minimumCoarseBorderDistanceMeters <= static_cast<double>(surfaceGeomorphEndMeters)) {
        std::fprintf(
            stderr,
            "Surface test: coarse heightfield seam intruded inside geomorph band (minDist=%.2f morphEnd=%.2f).\n",
            minimumCoarseBorderDistanceMeters, surfaceGeomorphEndMeters);
        return false;
    }

    SurfaceChunkStream highFlightStream{};
    updateSurfaceChunkStream(highFlightStream, {0.0, 0.0}, 250.0);
    std::size_t highFlightFineCount = 0U;
    for (const auto& chunk : highFlightStream.chunks) {
        if (chunk.edgeMeters == smallestSurfaceChunkMeters) {
            ++highFlightFineCount;
        }
    }
    if (highFlightFineCount != 0U || highFlightStream.chunks.empty()) {
        std::fprintf(stderr, "Surface test: expected zero fine voxel chunks at 250 m altitude (got %zu).\n",
                     highFlightFineCount);
        return false;
    }

    // 3. Verify physical HDR bloom soft-knee threshold: exact 0.0 on matte sunlit rock vs positive subtle glare
    // on incandescent blackbody emission (> 1,600 K) and solar photosphere (matching HdrBloomCommon.slang).
    constexpr float bloomThreshold = 1.20f;
    constexpr float bloomSoftKnee = 0.25f;
    constexpr float bloomIntensity = 0.040f;
    constexpr float nominalExposure = 0.94f;
    const auto evaluateSoftKnee = [](glm::vec3 exposedRadiance) noexcept -> glm::vec3 {
        const float peakChannel = std::max({exposedRadiance.r, exposedRadiance.g, exposedRadiance.b});
        if (peakChannel <= 1.0e-6f) {
            return {0.0f, 0.0f, 0.0f};
        }
        const float softRamp = std::clamp(peakChannel - (bloomThreshold - bloomSoftKnee), 0.0f, 2.0f * bloomSoftKnee);
        const float softContribution = (softRamp * softRamp) / (4.0f * bloomSoftKnee);
        const float extracted = std::max(softContribution, peakChannel - bloomThreshold);
        return exposedRadiance * (std::max(extracted, 0.0f) / peakChannel);
    };

    for (const float rockAlbedo : {0.08f, 0.20f, 0.35f, 0.55f}) {
        const glm::vec3 sunlitRockExposed = glm::vec3{rockAlbedo * 1.20f * 1.25f * nominalExposure};
        const glm::vec3 rockBloom = evaluateSoftKnee(sunlitRockExposed);
        if (rockBloom.r != 0.0f || rockBloom.g != 0.0f || rockBloom.b != 0.0f) {
            std::fprintf(stderr, "Surface test: sunlit matte rock (albedo=%.2f) triggered nonzero bloom.\n",
                         rockAlbedo);
            return false;
        }
    }

    const auto reference1800 = simulation::material::computeBlackbodyLinearRgb(1800.0);
    const double referenceLuminance =
        0.2126 * reference1800.redChannel + 0.7152 * reference1800.greenChannel + 0.0722 * reference1800.blueChannel;
    const double exposureToDisplayScale = 1.78 / referenceLuminance;
    const auto sampleExposedBlackbody = [&](double temperatureKelvin) noexcept {
        const auto physical = simulation::material::computeBlackbodyLinearRgb(temperatureKelvin);
        return glm::vec3{
            static_cast<float>(physical.redChannel * exposureToDisplayScale * nominalExposure),
            static_cast<float>(physical.greenChannel * exposureToDisplayScale * nominalExposure),
            static_cast<float>(physical.blueChannel * exposureToDisplayScale * nominalExposure),
        };
    };
    const glm::vec3 incandescent1800KelvinBloom = evaluateSoftKnee(sampleExposedBlackbody(1800.0)) * bloomIntensity;
    const glm::vec3 incandescent2000KelvinBloom = evaluateSoftKnee(sampleExposedBlackbody(2000.0)) * bloomIntensity;
    const glm::vec3 solarDiscBloom =
        evaluateSoftKnee(glm::vec3{14.5f, 14.0f, 12.8f} * nominalExposure) * bloomIntensity;
    if (!(incandescent1800KelvinBloom.r > 0.05f && incandescent1800KelvinBloom.r < 0.35f &&
          incandescent2000KelvinBloom.r > incandescent1800KelvinBloom.r && solarDiscBloom.r > 0.30f)) {
        std::fprintf(
            stderr,
            "Surface test: incandescent/solar bloom out of subtle physical range (1800K=%.4f 2000K=%.4f sun=%.4f).\n",
            incandescent1800KelvinBloom.r, incandescent2000KelvinBloom.r, solarDiscBloom.r);
        return false;
    }

    std::printf("  [geomorph-bloom] voxel=%.3f m | chunk=%d m | groundChunks=%zu (fine=%zu, minSeam=%.1f m, "
                "morph=[%.0f, %.0f] m) | "
                "alt250Fine=%zu | bloom(rock=0.0000, 1800K=%.4f, 2000K=%.4f, sun=%.4f)\n",
                surfaceVoxelHeightMeters, smallestSurfaceChunkMeters, groundStream.chunks.size(), fineChunkCount,
                minimumCoarseBorderDistanceMeters, surfaceGeomorphStartMeters, surfaceGeomorphEndMeters,
                highFlightFineCount, incandescent1800KelvinBloom.r, incandescent2000KelvinBloom.r, solarDiscBloom.r);
    return true;
}

bool checkAbsoluteFlightElevationAndCacheParity() {
    using namespace derivean::engine::regionalCrustCascade;
    constexpr double radiusMeters = defaultPlanetReferenceRadiusMeters;
    auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(4U, radiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    std::vector<double> elevations(cellCount, -50.0);
    std::vector<double> temperatures(cellCount, 290.0);
    std::vector<glm::vec3> albedos(cellCount, {0.22f, 0.21f, 0.20f});
    std::vector<float> damages(cellCount, 0.05f);
    std::vector<CellStratigraphySummary> stratigraphy(cellCount);
    for (auto& cell : stratigraphy) {
        cell.upperLayerThicknessesMeters = {120.0f, 350.0f, 600.0f};
        cell.layerCompetence = {0.92f, 0.55f, 0.80f, 0.85f};
    }

    std::uint32_t peakCellIndex = 0U;
    double bestDotProduct = -2.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid->cellDirections[cellIndex];
        const double latitude = std::asin(std::clamp(direction.coordinateY, -1.0, 1.0));
        if (direction.coordinateZ > 0.35 && std::abs(latitude) < 0.65) {
            const double envelope = std::exp(-((latitude * latitude) / (0.28 * 0.28)));
            elevations[cellIndex] = 900.0 * envelope;
            damages[cellIndex] = static_cast<float>(0.80 * envelope);
        } else {
            elevations[cellIndex] = -50.0 + 180.0 * direction.coordinateY;
        }
        const double alignment = direction.coordinateZ;
        if (alignment > bestDotProduct) {
            bestDotProduct = alignment;
            peakCellIndex = cellIndex;
        }
    }

    auto crustalSurface = std::make_shared<simulation::crustalSurface::CrustalSurfaceState>();
    crustalSurface->subdivisionLevel = 4U;
    crustalSurface->mantleSubdivisionLevel = 2U;
    crustalSurface->cellCount = static_cast<std::uint32_t>(cellCount);
    crustalSurface->revision = 1U;
    crustalSurface->planetRadiusMeters = radiusMeters;
    crustalSurface->surfaceElevationMeters.resize(cellCount);
    crustalSurface->plateVelocityEastMetersPerSecond.assign(cellCount, 0.0f);
    crustalSurface->plateVelocityNorthMetersPerSecond.assign(cellCount, 0.0f);
    crustalSurface->strainRateInvariantPerSecond.assign(cellCount, 0.0f);
    for (std::size_t index = 0U; index < cellCount; ++index) {
        crustalSurface->surfaceElevationMeters[index] = static_cast<float>(elevations[index]);
        const auto& direction = grid->cellDirections[index];
        const double latitude = std::asin(std::clamp(direction.coordinateY, -1.0, 1.0));
        if (direction.coordinateZ > 0.35 && std::abs(latitude) < 0.65) {
            const double envelope = std::exp(-((latitude * latitude) / (0.28 * 0.28)));
            crustalSurface->plateVelocityNorthMetersPerSecond[index] =
                static_cast<float>(-1.8e-9 * std::tanh(latitude / 0.14));
            crustalSurface->strainRateInvariantPerSecond[index] = static_cast<float>(3.5e-15 * envelope);
        }
    }
    crustalSurface->plasticDamage = damages;
    crustalSurface->surfaceSkinTemperatureKelvin.assign(cellCount, 290.0f);
    crustalSurface->emplacedSurfaceFluidThicknessMeters.assign(cellCount, 0.0f);
    crustalSurface->surfaceFluidHeatFluxWattsPerSquareMeter.assign(cellCount, 0.0f);
    for (std::uint32_t layerIndex = 0U; layerIndex < simulation::crustalSurface::crustalStratigraphyLayerCount;
         ++layerIndex) {
        crustalSurface->layerThicknessMeters[layerIndex].assign(cellCount, 4'500.0f);
        crustalSurface->layerPrimarySpeciesKeys[layerIndex].assign(
            cellCount, static_cast<std::uint8_t>(simulation::thermodynamics::basaltComponent));
        crustalSurface->layerSecondarySpeciesKeys[layerIndex].assign(cellCount, 0U);
        crustalSurface->layerSecondaryFractionBytes[layerIndex].assign(cellCount, 0U);
    }
    // Active molten basalt volcanic arc on the convergent suture at peakCellIndex (T > liquidus so fluid mobility
    // is physically active; cold 290 K rock elsewhere remains rigidly immobile under 4G-4d/4e melt-mobility gating).
    temperatures[peakCellIndex] = 1'700.0;
    crustalSurface->surfaceSkinTemperatureKelvin[peakCellIndex] = 1'700.0f;
    crustalSurface->emplacedSurfaceFluidThicknessMeters[peakCellIndex] = 2'600.0f;
    crustalSurface->surfaceFluidHeatFluxWattsPerSquareMeter[peakCellIndex] = 220.0f;
    crustalSurface->layerThicknessMeters[simulation::crustalSurface::surfaceCapLayerIndex][peakCellIndex] = 2'600.0f;

    auto catalog = std::make_shared<simulation::crustalImpacts::ImpactCraterCatalog>();
    catalog->bombardmentSeed = 42U;
    catalog->cellImpactFluencePerSquareKilometer.assign(cellCount, 15.0f);
    catalog->cellImpactBurialDepthMeters.assign(cellCount, 0.0f);
    catalog->cellImpactBurialFluenceCeiling.assign(cellCount, 0.0f);
    catalog->cellImpactDegradation.assign(cellCount, 0.0f);
    auto spatialIndex = std::make_shared<simulation::crustalImpacts::ImpactCraterSpatialIndex>(
        simulation::crustalImpacts::buildImpactCraterSpatialIndex(*grid, radiusMeters, *catalog));

    PlanetarySurfaceRelief planetary = buildPlanetarySurfaceRelief(
        grid, radiusMeters, elevations, temperatures, albedos, true, elevations, damages, stratigraphy, true, 1U);
    planetary.crustalSurface = crustalSurface;
    planetary.impactCatalog = catalog;
    planetary.impactSpatialIndex = spatialIndex;
    planetary.hasImpactCraters = true;
    planetary.usesCrustalSurfaceGrid = true;
    planetary.isUniformElevation = false;
    planetary.regionalCascadeCache = std::make_shared<RegionalCrustCascadeCache>();
    planetary.regionalCascadeCache->clear();

    const SurfaceRelief relief{
        .reference = {},
        .planetaryCells = std::make_shared<const PlanetarySurfaceRelief>(std::move(planetary)),
        .baseRevision = 1U,
        .revision = 1U,
    };

    const auto& peakDirection = grid->cellDirections[peakCellIndex];
    const glm::dvec3 siteDirection{peakDirection.coordinateX, peakDirection.coordinateY, peakDirection.coordinateZ};
    const auto sourceView = makeRegionalCrustSourceView(*relief.planetaryCells);
    const core::Vector3Double siteVector{siteDirection.x, siteDirection.y, siteDirection.z};

    // Confirm this fixture exhibits a strong Stage A/B relief jump over L_surface so the probe is non-vacuous.
    std::uint32_t hint = invalidDelaunayTriangleHint;
    const RegionalCascadeSamplingOptions coldOptions{0.0, false, true};
    double coldGroundMeters = 0.0;
    static_cast<void>(
        samplePlanetarySurfaceWithHint(*relief.planetaryCells, siteDirection, hint, &coldGroundMeters, &coldOptions));
    const double warmGroundMeters = readPlanetarySurfaceElevationMeters(*relief.planetaryCells, siteDirection);
    const double reliefJumpMeters = warmGroundMeters - coldGroundMeters;
    if (!(reliefJumpMeters > 100.0)) {
        std::fprintf(stderr, "Surface test: expected regional edifice peak >100 m above L7 (got %.2f m).\n",
                     reliefJumpMeters);
        return false;
    }

    // 1. Conservative peak envelope must enclose regional cascade peaks (was 204 m -> missed +670 m peaks).
    const double envelopeElevationMeters = maximumReliefElevationMeters(&relief);
    const double baseMaximumMeters = relief.planetaryCells->maximumTopLayer * surfaceVoxelHeightMeters;
    if (!(envelopeElevationMeters >= baseMaximumMeters + 2'499.0 && envelopeElevationMeters > warmGroundMeters + 4.0)) {
        std::fprintf(stderr, "Surface test: free-air peak envelope %.2f m failed to enclose regional peak %.2f m.\n",
                     envelopeElevationMeters, warmGroundMeters);
        return false;
    }

    // 2. Hover eye radial coordinate must remain 0.000000 m invariant as Stage A/B tiles load or clear at 200 m/s.
    SurfaceExplorer hovering = placeSurfaceExplorer(siteDirection);
    alignTerrainChart(hovering, radiusMeters);
    hovering.flying = true;
    hovering.altitudeMeters = 400.0;
    hovering.lastObservedFlightVelocityMetersPerSecond = {200.0, 0.0};

    relief.planetaryCells->regionalCascadeCache->clear();
    const double eyeBeforeWarmMeters = readSurfaceExplorerView(hovering, radiusMeters, &relief).eyeMeters.y;
    warmRegionalCascadeDirections(*relief.planetaryCells->regionalCascadeCache, sourceView, {&siteVector, 1U}, {},
                                  nullptr);
    const double eyeAfterStageAMeters = readSurfaceExplorerView(hovering, radiusMeters, &relief).eyeMeters.y;
    warmRegionalCascadeDirections(*relief.planetaryCells->regionalCascadeCache, sourceView, {}, {&siteVector, 1U},
                                  nullptr);
    const double eyeAfterStageBMeters = readSurfaceExplorerView(hovering, radiusMeters, &relief).eyeMeters.y;

    // Lock in absolute flight elevation via zero-second sync, then verify clearing cache changes eyeY by 0.000000 m.
    SurfacePlayerCollision collision;
    advanceSurfaceExplorer(collision, hovering, {}, radiusMeters, 9.81, maximumSurfaceAltitudeMeters, 0.0, &relief);
    const double eyeLockedWarmMeters = readSurfaceExplorerView(hovering, radiusMeters, &relief).eyeMeters.y;
    relief.planetaryCells->regionalCascadeCache->clear();
    const double eyeLockedClearedMeters = readSurfaceExplorerView(hovering, radiusMeters, &relief).eyeMeters.y;
    const double maximumEyeDeltaMeters = std::max({
        std::abs(eyeAfterStageAMeters - eyeBeforeWarmMeters),
        std::abs(eyeAfterStageBMeters - eyeBeforeWarmMeters),
        std::abs(eyeLockedClearedMeters - eyeLockedWarmMeters),
    });
    if (!(maximumEyeDeltaMeters <= 1.0e-9)) {
        std::fprintf(stderr, "Surface test: flight eye jumped %.6f m across async cascade loading/clearing.\n",
                     maximumEyeDeltaMeters);
        return false;
    }

    // 3. Flight motion parity across cold cache, Stage A only, and Stage B warm (and crossing 150 m/s) with zero snap.
    const auto runFlightSequence = [&](int cacheWarmMode) {
        relief.planetaryCells->regionalCascadeCache->clear();
        if (cacheWarmMode == 1) {
            warmRegionalCascadeDirections(*relief.planetaryCells->regionalCascadeCache, sourceView, {&siteVector, 1U},
                                          {}, nullptr);
        } else if (cacheWarmMode == 2) {
            warmRegionalCascadeDirections(*relief.planetaryCells->regionalCascadeCache, sourceView, {&siteVector, 1U},
                                          {&siteVector, 1U}, nullptr);
        }
        SurfaceExplorer flyer = placeSurfaceExplorer(siteDirection);
        alignTerrainChart(flyer, radiusMeters);
        flyer.flying = true;
        flyer.altitudeMeters = 400.0;
        flyer.pitchRadians = 0.0;
        flyer.lastObservedFlightVelocityMetersPerSecond = {200.0, 0.0};
        SurfacePlayerCollision localCollision;
        for (const double cruiseSpeed : {200.0, 140.0, 200.0, 120.0}) {
            SurfaceMotion motion{};
            motion.forward = 1.0;
            motion.cruiseMetersPerSecond = cruiseSpeed;
            advanceSurfaceExplorer(localCollision, flyer, motion, radiusMeters, 9.81, maximumSurfaceAltitudeMeters,
                                   0.02, &relief);
        }
        return flyer;
    };

    const SurfaceExplorer coldResult = runFlightSequence(0);
    const SurfaceExplorer stageAResult = runFlightSequence(1);
    const SurfaceExplorer stageBResult = runFlightSequence(2);
    const double expectedFeetMeters = warmGroundMeters + 400.0;
    const double coldFeetSnapMeters = std::abs(coldResult.absoluteFlightElevationMeters - expectedFeetMeters);
    const double maximumPositionDifferenceMeters =
        std::max(glm::length(coldResult.chartMeters - stageBResult.chartMeters),
                 glm::length(stageAResult.chartMeters - stageBResult.chartMeters));
    const double maximumElevationDifferenceMeters =
        std::max(std::abs(coldResult.absoluteFlightElevationMeters - stageBResult.absoluteFlightElevationMeters),
                 std::abs(stageAResult.absoluteFlightElevationMeters - stageBResult.absoluteFlightElevationMeters));
    if (!(coldFeetSnapMeters <= 1.0e-6 && maximumPositionDifferenceMeters <= 1.0e-9 &&
          maximumElevationDifferenceMeters <= 1.0e-9 && coldResult.altitudeMeters > 350.0)) {
        std::fprintf(stderr,
                     "Surface test: flight cache parity failed (snap=%.6f m position=%.9f m elevation=%.9f m "
                     "altitude=%.2f).\n",
                     coldFeetSnapMeters, maximumPositionDifferenceMeters, maximumElevationDifferenceMeters,
                     coldResult.altitudeMeters);
        return false;
    }

    std::printf("  [flight-eye-parity] reliefJump=%.1f m | envelope=%.1f m | maxEyeDelta=%.9f m | "
                "coldVsWarmDiff=%.9f m | finalAlt=%.2f m\n",
                reliefJumpMeters, envelopeElevationMeters, maximumEyeDeltaMeters, maximumElevationDifferenceMeters,
                coldResult.altitudeMeters);
    return true;
}

} // namespace

bool checkSurfaceExplorer() {
    return checkVoronoiReliefSampling() && checkLongDistanceChartRecentering() && checkJoltWalkingAndLanding() &&
           checkSurfaceExplorerWalkFeel() && checkParameterizedResolutionGeomorphAndBloomThresholds() &&
           checkAbsoluteFlightElevationAndCacheParity();
}

} // namespace derivean::engine::test
