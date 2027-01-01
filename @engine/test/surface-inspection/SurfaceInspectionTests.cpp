// Cohesive CPU verification suite for Surface Inspection (312 lines): verifies raymarch hit/miss, Band A SDF
// near-field intersection, ocean hits, live Meso sampler delta provenance, screen-pin round-trip, and JSON format.
#include "surface-inspection/SurfaceInspectionTests.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "sandbox-planet/constant/SandboxPlanetLayout.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-inspection/fn/BuildSurfacePointInspectionReport.hpp"
#include "surface-inspection/fn/FormatSurfacePointInspectionReport.hpp"
#include "surface-inspection/fn/SurfaceInspectionCamera.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"
#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>
#include <string>
#include <thread>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::surfaceExplorer;
using namespace derivean::engine::surfaceInspection;

struct SyntheticLiveMesoFixture {
    double deltaMeters = 22.5;
    int elevationSampleCalls = 0;
    int inspectPointCalls = 0;
};

[[nodiscard]] LiveMesoInspectionSampler makeSyntheticLiveMesoSampler(SyntheticLiveMesoFixture& fixture) noexcept {
    return LiveMesoInspectionSampler{
        .context = &fixture,
        .sampleElevationDeltaMeters = [](const void* context, double /*chartEastMeters*/, double /*chartSouthMeters*/,
                                         double& elevationDeltaMetersOut) noexcept -> bool {
            const auto* state = static_cast<const SyntheticLiveMesoFixture*>(context);
            elevationDeltaMetersOut = state->deltaMeters;
            return true;
        },
        .inspectPoint = [](const void* context, double chartEastMeters, double chartSouthMeters,
                           LiveMesoInspectionSample& sampleOut) -> bool {
            const auto* state = static_cast<const SyntheticLiveMesoFixture*>(context);
            sampleOut = LiveMesoInspectionSample{
                .status = MesoTileInspectionStatus::LiveBaked,
                .tileEastIndex = static_cast<std::int32_t>(std::floor(chartEastMeters / 10'000.0)),
                .tileSouthIndex = static_cast<std::int32_t>(std::floor(chartSouthMeters / 10'000.0)),
                .seedElevationMeters = 410.0,
                .evolvedElevationMeters = 410.0 + state->deltaMeters,
                .elevationDeltaMeters = state->deltaMeters,
                .recipeLabel = "planetary-hydraulic",
                .nearestCatalogRecipeName = "fault-gorge-landslide",
                .catalogSpecimenIdentifier = "macro_alpine_fault_gorge",
                .nearestCatalogRecipeSimilarity = 0.89,
                .activeOperators =
                    {
                        MesoOperatorInspection{
                            .operatorName = "hydraulicErosion",
                            .weight = 0.84,
                            .iterationCount = 26U,
                            .parameterSummary = "coarse=21 fine=5 rain=0.14 inc=1.12",
                        },
                        MesoOperatorInspection{
                            .operatorName = "thermalTalus",
                            .weight = 0.52,
                            .iterationCount = 3U,
                            .parameterSummary = "repose=0.70 diff=0.008",
                        },
                    },
            };
            return true;
        },
    };
}

[[nodiscard]] planetRun::Status waitUntilRunSettled(planetRun::PlanetRun& run) {
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(15);
    while (std::chrono::steady_clock::now() < deadline) {
        auto status = run.read();
        if (status.phase == planetRun::Phase::paused || status.phase == planetRun::Phase::failed) {
            return status;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    return run.read();
}

[[nodiscard]] SurfaceExplorer makeObserverAt(double latitudeDegrees, double longitudeDegrees, double planetRadiusMeters,
                                             double altitudeMeters, double yawRadians, double pitchRadians) noexcept {
    const core::Vector3Double unitCore =
        simulation::sphere::computeDirectionFromGeographicDegrees(latitudeDegrees, longitudeDegrees);
    SurfaceExplorer explorer =
        placeSurfaceExplorer(glm::dvec3{unitCore.coordinateX, unitCore.coordinateY, unitCore.coordinateZ});
    static_cast<void>(alignTerrainChart(explorer, planetRadiusMeters));
    explorer.flying = true;
    explorer.altitudeMeters = altitudeMeters;
    explorer.yawRadians = yawRadians;
    explorer.pitchRadians = pitchRadians;
    return explorer;
}

} // namespace

bool checkSurfaceInspection() {
    core::WorkQueue workQueue{4U};
    planetRun::Configuration configuration{};
    configuration.seed = sandboxPlanet::defaultSandboxPlanetSeed;
    configuration.surfaceRefinements = 3U;
    configuration.stepCount = sandboxPlanet::defaultSandboxStepCount;
    configuration.targetStep = sandboxPlanet::defaultSandboxStepCount;
    configuration.potentialTemperatureKelvin = sandboxPlanet::defaultSandboxMantlePotentialTemperatureKelvin;
    configuration.initializationMode = planetRun::PlanetInitializationMode::SandboxShowcase;

    planetRun::PlanetRun run{};
    if (auto started = run.start(configuration); !started) {
        std::fprintf(stderr, "[FAIL] SurfaceInspectionTests: failed to start sandbox planet: %s\n",
                     started.error().c_str());
        return false;
    }
    const planetRun::Status status = waitUntilRunSettled(run);
    if (status.phase != planetRun::Phase::paused || !status.snapshot) {
        std::fprintf(stderr, "[FAIL] SurfaceInspectionTests: sandbox planet did not settle\n");
        return false;
    }
    const double planetRadiusMeters = status.snapshot->reference.meanSurfaceRadiusMeters;
    const auto relief = prepareSurfaceRelief(*status.snapshot, nullptr, &workQueue);
    if (!relief) {
        std::fprintf(stderr, "[FAIL] SurfaceInspectionTests: prepareSurfaceRelief failed\n");
        return false;
    }

    // 1. Center-ray and off-center screen-ray hit accuracy + live Meso delta callback + full 4 sections.
    const SurfaceExplorer alpineObserver = makeObserverAt(28.0, -34.0, planetRadiusMeters, 180.0, 0.35, -0.28);
    SyntheticLiveMesoFixture mesoFixture{};

    SurfacePointInspectionQuery centerQuery{};
    centerQuery.targetKind = SurfaceInspectionTargetKind::ScreenRay;
    centerQuery.explorer = alpineObserver;
    centerQuery.planetRadiusMeters = planetRadiusMeters;
    centerQuery.screenNormalizedX = 0.5;
    centerQuery.screenNormalizedY = 0.5;
    centerQuery.viewportAspectRatio = 16.0 / 9.0;
    centerQuery.planetaryTimeSeconds = 4.568 * secondsPerGigayear;
    centerQuery.liveMesoSampler = makeSyntheticLiveMesoSampler(mesoFixture);

    const SurfacePointInspectionReport centerReport = buildSurfacePointInspectionReport(centerQuery, relief.get());
    if (!centerReport.hit || centerReport.location.hitSource != SurfaceInspectionHitSource::LiveMesoTilePool ||
        !(centerReport.location.hitDistanceMeters > 10.0) ||
        !(centerReport.location.hitDistanceMeters < defaultSurfaceInspectionMaximumDistanceMeters)) {
        std::fprintf(stderr, "[FAIL] SurfaceInspectionTests: center ray failed (hit=%d src=%s dist=%.2f)\n",
                     centerReport.hit ? 1 : 0,
                     std::string(surfaceInspectionHitSourceKey(centerReport.location.hitSource)).c_str(),
                     centerReport.location.hitDistanceMeters);
        return false;
    }

    // Verify 3D-to-2D projection round-trip recovers the clicked pixel within 1e-4 normalized screen units.
    const auto projected = projectSurfaceInspectionPointToScreen(alpineObserver, planetRadiusMeters, relief.get(),
                                                                 centerReport.location.worldPositionMeters, 16.0 / 9.0,
                                                                 surfaceCameraVerticalFieldOfViewRadians);
    if (!projected || std::abs(projected->x - 0.5) > 1.0e-4 || std::abs(projected->y - 0.5) > 1.0e-4) {
        std::fprintf(stderr, "[FAIL] SurfaceInspectionTests: screen projection round-trip drifted\n");
        return false;
    }

    // Verify off-center screen ray strikes a distinct surface point and projects back to the clicked screen UV.
    SurfacePointInspectionQuery offCenterQuery = centerQuery;
    offCenterQuery.screenNormalizedX = 0.68;
    offCenterQuery.screenNormalizedY = 0.62;
    const SurfacePointInspectionReport offCenterReport =
        buildSurfacePointInspectionReport(offCenterQuery, relief.get());
    const auto offCenterProjected = projectSurfaceInspectionPointToScreen(
        alpineObserver, planetRadiusMeters, relief.get(), offCenterReport.location.worldPositionMeters, 16.0 / 9.0,
        surfaceCameraVerticalFieldOfViewRadians);
    if (!offCenterReport.hit ||
        glm::length(offCenterReport.location.worldPositionMeters - centerReport.location.worldPositionMeters) < 5.0 ||
        !offCenterProjected || std::abs(offCenterProjected->x - 0.68) > 1.0e-4 ||
        std::abs(offCenterProjected->y - 0.62) > 1.0e-4) {
        std::fprintf(stderr, "[FAIL] SurfaceInspectionTests: off-center screen ray or reprojection failed\n");
        return false;
    }

    // Verify live Meso delta actually shifted solid elevation relative to query without Meso sampler.
    SurfacePointInspectionQuery noMesoQuery = centerQuery;
    noMesoQuery.liveMesoSampler = {};
    const SurfacePointInspectionReport noMesoReport = buildSurfacePointInspectionReport(noMesoQuery, relief.get());
    if (!noMesoReport.hit || noMesoReport.location.hitSource == SurfaceInspectionHitSource::LiveMesoTilePool ||
        !(centerReport.location.elevationAboveReferenceMeters > noMesoReport.location.elevationAboveReferenceMeters)) {
        std::fprintf(stderr, "[FAIL] SurfaceInspectionTests: live Meso delta did not raise hit surface\n");
        return false;
    }

    // 2. Read-only determinism: repeated queries produce bit-identical reports and JSON output.
    const SurfacePointInspectionReport repeatedReport = buildSurfacePointInspectionReport(centerQuery, relief.get());
    if (!(repeatedReport == centerReport) ||
        formatSurfacePointInspectionJson(repeatedReport) != formatSurfacePointInspectionJson(centerReport)) {
        std::fprintf(stderr, "[FAIL] SurfaceInspectionTests: repeated inspection report was not bit-identical\n");
        return false;
    }

    // 3. Verify all 4 sections are populated cleanly (archetypes, fields, Meso ops, anchor slot, material, isolation).
    if (centerReport.geology.archetypeWeights.empty() || centerReport.geology.liveMeso.activeOperators.size() != 2U ||
        centerReport.geology.liveMeso.status != MesoTileInspectionStatus::LiveBaked ||
        centerReport.geology.anchorSlot.mechanismName.empty() ||
        centerReport.material.primaryMaterialRowIndex >= surfaceMatterClassCount ||
        !(centerReport.material.temperatureKelvin > 150.0) || !(centerReport.material.pressureBar > 0.0) ||
        centerReport.isolation.mesoRecipeName != "fault-gorge-landslide" ||
        centerReport.isolation.catalogSpecimenIdentifier != "macro_alpine_fault_gorge" ||
        centerReport.isolation.sandboxSceneIdentifier.empty() ||
        centerReport.isolation.catalogMatterClassArgument.find("--matter-class ") != 0U ||
        centerReport.isolation.reproduction.find("seed=") == std::string::npos) {
        std::fprintf(stderr, "[FAIL] SurfaceInspectionTests: one or more 4-section provenance fields missing\n");
        return false;
    }

    // 4. Verify water surface hit over the tropical lagoon ocean showcase island.
    const SurfaceExplorer oceanObserver = makeObserverAt(-26.0, 72.0, planetRadiusMeters, 30.0, 0.20, -0.45);
    SurfacePointInspectionQuery oceanQuery{};
    oceanQuery.targetKind = SurfaceInspectionTargetKind::ScreenRay;
    oceanQuery.explorer = oceanObserver;
    oceanQuery.planetRadiusMeters = planetRadiusMeters;
    oceanQuery.screenNormalizedX = 0.5;
    oceanQuery.screenNormalizedY = 0.5;
    oceanQuery.viewportAspectRatio = 16.0 / 9.0;
    const SurfacePointInspectionReport oceanReport = buildSurfacePointInspectionReport(oceanQuery, relief.get());
    if (!oceanReport.hit || oceanReport.location.hitSource != SurfaceInspectionHitSource::WaterSurface ||
        !(oceanReport.material.waterDepthMeters > 0.1)) {
        std::fprintf(stderr, "[FAIL] SurfaceInspectionTests: ocean ray did not register waterSurface hit (src=%s)\n",
                     std::string(surfaceInspectionHitSourceKey(oceanReport.location.hitSource)).c_str());
        return false;
    }

    // 5. Verify sky ray above horizon cleanly misses (hit == false).
    SurfacePointInspectionQuery skyQuery = centerQuery;
    skyQuery.explorer.pitchRadians = 0.45;
    const SurfacePointInspectionReport skyReport = buildSurfacePointInspectionReport(skyQuery, relief.get());
    if (skyReport.hit || skyReport.location.hitSource != SurfaceInspectionHitSource::None) {
        std::fprintf(stderr, "[FAIL] SurfaceInspectionTests: upward sky ray unexpectedly reported hit\n");
        return false;
    }

    // 6. Verify near-field Band A 3D SDF wall hit beats far heightfield when SDF contains an overhang/wall.
    LocalSignedDistanceCollisionField wallField{};
    const SurfaceExplorerView alpineView = readSurfaceExplorerView(alpineObserver, planetRadiusMeters, relief.get());
    wallField.originChartMeters = alpineView.eyeMeters - glm::dvec3{12.0, 16.0, 12.0};
    wallField.chartUp = alpineObserver.up;
    wallField.chartEast = alpineObserver.east;
    wallField.planetRadiusMeters = planetRadiusMeters;
    wallField.voxelSpacingMeters = localCollisionFieldVoxelSpacingMeters;
    wallField.samplesX = localCollisionFieldSamplesX;
    wallField.samplesY = localCollisionFieldSamplesY;
    wallField.samplesZ = localCollisionFieldSamplesZ;
    wallField.signedDistanceHalfValues.resize(wallField.expectedSampleCount());
    wallField.authoritativeGpuVolumetricField = true;
    wallField.valid = true;
    const glm::dvec3 lookUnit = glm::normalize(alpineView.look);
    for (std::uint32_t zIndex = 0U; zIndex < wallField.samplesZ; ++zIndex) {
        for (std::uint32_t yIndex = 0U; yIndex < wallField.samplesY; ++yIndex) {
            for (std::uint32_t xIndex = 0U; xIndex < wallField.samplesX; ++xIndex) {
                const glm::dvec3 pointChart =
                    wallField.originChartMeters +
                    glm::dvec3{static_cast<double>(xIndex), static_cast<double>(yIndex), static_cast<double>(zIndex)} *
                        wallField.voxelSpacingMeters;
                const double signedDistance = 6.0 - glm::dot(pointChart - alpineView.eyeMeters, lookUnit);
                const std::size_t flatIndex =
                    (static_cast<std::size_t>(zIndex) * wallField.samplesY + yIndex) * wallField.samplesX + xIndex;
                wallField.signedDistanceHalfValues[flatIndex] =
                    encodeFloatToBinary16(static_cast<float>(signedDistance));
            }
        }
    }
    SurfacePointInspectionQuery bandAQuery = centerQuery;
    bandAQuery.bandASignedDistanceField = &wallField;
    const SurfacePointInspectionReport bandAReport = buildSurfacePointInspectionReport(bandAQuery, relief.get());
    if (!bandAReport.hit || bandAReport.location.hitSource != SurfaceInspectionHitSource::BandASparseSdf ||
        bandAReport.location.meshLevelOfDetailBand != SurfaceMeshLevelOfDetailBand::BandAThreeDimensionalSdf ||
        std::abs(bandAReport.location.hitDistanceMeters - 6.0) > 0.05) {
        std::fprintf(stderr, "[FAIL] SurfaceInspectionTests: Band A 3D SDF hit failed (src=%s dist=%.3f)\n",
                     std::string(surfaceInspectionHitSourceKey(bandAReport.location.hitSource)).c_str(),
                     bandAReport.location.hitDistanceMeters);
        return false;
    }

    const std::string clipboard = formatSurfacePointInspectionClipboardSummary(centerReport);
    const SurfaceInspectionOverlayContent overlay = formatSurfacePointInspectionOverlayContent(centerReport);
    if (clipboard.find("fault-gorge-landslide") == std::string::npos || overlay.locationAndMeshMarkup.empty() ||
        overlay.mesoAndArchetypeMarkup.empty() || overlay.materialAndStateMarkup.empty() ||
        overlay.catalogAndReproMarkup.empty()) {
        std::fprintf(stderr, "[FAIL] SurfaceInspectionTests: clipboard or overlay formatting empty\n");
        return false;
    }

    std::printf("  [surface-inspection] PASS | centerDist=%.1fm band=%s ops=%zu mat=#%u oceanSrc=%s bandADist=%.2fm\n",
                centerReport.location.hitDistanceMeters,
                std::string(surfaceMeshLevelOfDetailBandLabel(centerReport.location.meshLevelOfDetailBand)).c_str(),
                centerReport.geology.liveMeso.activeOperators.size(),
                static_cast<unsigned>(centerReport.material.primaryMaterialRowIndex),
                std::string(surfaceInspectionHitSourceKey(oceanReport.location.hitSource)).c_str(),
                bandAReport.location.hitDistanceMeters);
    return true;
}

} // namespace derivean::engine::test
