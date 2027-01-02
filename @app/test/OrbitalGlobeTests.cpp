// Cohesive headless GPU orbital globe & 2:1 flat-map contract suite (1087 lines): verifies daylight/flat inspection,
// volcano anti-strobe exposure, cover framing, Voronoi grid, bathymetry vs ocean gradients, all 20 layers + 5 vectors,
// Milestone 2 equiangular cubed-sphere LOD tile atlas convergence, transactional rollback, bake-worker invalidation,
// adaptive Swisstopo contours on both 3D Globe and 2:1 Flat Map, and fast live-playback orbital map upgrade.
#include "GpuContractTests.hpp"

#include "camera/fn/OrbitalGlobeConstants.hpp"
#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "globe-tiles/fn/BakeGlobeTile.hpp"
#include "globe-tiles/fn/GlobeCubeProjection.hpp"
#include "globe-tiles/service/GlobeTileAtlas.hpp"
#include "globe-tiles/service/GlobeTileBakeWorker.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "planet-surface-map/fn/BuildCoarseOrbitalExposureGrid.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet/constant/PlanetLayers.hpp"
#include "planet/service/PlanetMapPreparationWorker.hpp"
#include "regional-landscape/service/RegionalLandscapeCache.hpp"
#include "thermal-globe/fn/EvaluateOrbitalGlobeExposure.hpp"
#include "thermal-globe/fn/PackGlobeVisualRecords.hpp"
#include "thermal-globe/fn/PackGlobeVoronoiTopology.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include "planet/service/PlanetControl.hpp"
#include <RmlUi/Core/ElementDocument.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <memory>
#include <numbers>
#include <stop_token>
#include <string>
#include <thread>
#include <type_traits>

namespace derivean::application::test {
namespace {

bool waitPlanetReady(PlanetControl& planet) {
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(60);
    while (std::chrono::steady_clock::now() < deadline) {
        const auto status = planet.read();
        if (status.phase == engine::planetRun::Phase::paused && status.snapshot) {
            return true;
        }
        if (status.phase == engine::planetRun::Phase::failed) {
            std::fprintf(stderr, "[orbital-globe-test] Planet initialization failed: %s\n", status.error.c_str());
            return false;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    std::fprintf(stderr, "[orbital-globe-test] Timed out waiting for planet initialization.\n");
    return false;
}

double sampleMeanLuminance(const SDL_Surface& surface, int startX, int startY, int width, int height) {
    double sum = 0.0;
    std::size_t count = 0U;
    for (int row = startY; row < startY + height && row < surface.h; ++row) {
        const auto* pixels = static_cast<const std::uint8_t*>(surface.pixels) + row * surface.pitch;
        for (int column = startX; column < startX + width && column < surface.w; ++column) {
            const double red = pixels[column * 3 + 0];
            const double green = pixels[column * 3 + 1];
            const double blue = pixels[column * 3 + 2];
            sum += 0.2126 * red + 0.7152 * green + 0.0722 * blue;
            ++count;
        }
    }
    return count > 0U ? (sum / static_cast<double>(count)) : 0.0;
}

[[nodiscard]] bool verifyFastOrbitalLivePlaybackSurfaceMap() {
    core::WorkQueue workQueue(4U);
    bool allPassed = true;
    for (const std::uint32_t subdivisionLevel : {4U, 5U}) {
        engine::planetRun::Configuration configuration{};
        configuration.seed = 42U;
        configuration.surfaceRefinements = subdivisionLevel;
        configuration.stepCount = 4568U;
        configuration.targetStep = 0U;
        const auto initialized = engine::planetRun::PlanetModel::initialize(configuration, 900U + subdivisionLevel,
                                                                            std::stop_token{}, workQueue);
        if (!initialized || !*initialized || !(*initialized)->columns()) {
            std::fprintf(stderr, "[orbital-globe-test] L%u PlanetModel::initialize failed.\n", subdivisionLevel);
            return false;
        }
        const auto& baseSnapshot = **initialized;
        auto columns = std::make_shared<simulation::planetColumns::PlanetColumns>(*baseSnapshot.columns());
        columns->revision += 1U;
        columns->parameters.enableAtmosphere = true;
        columns->atmosphere.surfacePressurePascals = 101'325.0;
        columns->atmosphere.scaleHeightMeters = 8'400.0;
        columns->atmosphere.atmosphericNitrogenMassKilograms = 4.0e18;
        columns->atmosphere.atmosphericOxygenMassKilograms = 1.15e18;
        columns->atmosphere.atmosphericCarbonDioxideMassKilograms = 2.0e15;
        columns->atmosphere.atmosphericWaterVaporMassKilograms = 1.2e16;
        columns->atmosphere.oxygenPartialPressurePascals = 21'223.0;
        const auto& grid = *columns->grid;
        const std::uint32_t cellCount = columns->columnCount();
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& direction = grid.cellDirections[cellIndex];
            const double area = grid.cellAreasSquareMeters[cellIndex];
            const bool isOcean = direction.coordinateX < 0.25;
            const double temperature = 290.0 - 42.0 * direction.coordinateY * direction.coordinateY;
            columns->elevationMeters[cellIndex] = isOcean ? -1'900.0 : 700.0;
            columns->surfaceTemperatureKelvin[cellIndex] = temperature;
            columns->crustTemperatureKelvin[cellIndex] = temperature;
            columns->surfaceLiquidFraction[cellIndex] = 0.0;
            columns->waterMassKilograms[cellIndex] =
                isOcean ? (1'900.0 * area * simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter)
                        : 0.0;
            columns->coarseSiliciclasticMassKilograms[cellIndex] =
                isOcean ? 0.0
                        : (120.0 * area * simulation::planetColumns::coarseSiliciclasticDensityKilogramsPerCubicMeter);
            columns->vegetationCarbonMassKilograms[cellIndex] = (!isOcean && temperature > 274.0) ? (5.0 * area) : 0.0;
            columns->impactCraters.cellImpactFluencePerSquareKilometer[cellIndex] = 0.5f;
        }
        auto liveSample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
        liveSample->columns = columns;
        auto liveSnapshot = std::make_shared<engine::planetRun::Snapshot>(baseSnapshot);
        liveSnapshot->sample = liveSample;

        // Warm packed topology cache once (persistent across all Deep-Time steps on a given VoronoiSphereGrid).
        static_cast<void>(render::world::acquirePackedGlobeVoronoiTopology(columns->grid));

        const render::world::PlanetSurfaceMapBuildOptions fastOptions{
            .buildAllDiagnosticLayers = false,
            .fastOrbitalLivePlayback = true,
            .activeOverlayMode = engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface,
            .activeVectorOverlayMode = engine::camera::VectorOverlayMode::None,
        };
        const auto fastStart = std::chrono::steady_clock::now();
        const auto fastMap = render::world::buildPlanetSurfaceMap(*liveSnapshot, &workQueue, fastOptions);
        const double fastMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - fastStart).count();

        // Measure 1-thread Utility-equivalent live bake on a fresh uncached revision.
        auto serialColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*columns);
        serialColumns->revision += 1U;
        auto serialSample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*liveSample);
        serialSample->columns = serialColumns;
        engine::planetRun::Snapshot serialSnapshot = *liveSnapshot;
        serialSnapshot.sample = serialSample;
        const auto fastSerialStart = std::chrono::steady_clock::now();
        const auto fastSerialMap = render::world::buildPlanetSurfaceMap(serialSnapshot, nullptr, fastOptions);
        const double fastSerialMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - fastSerialStart).count();

        const render::world::PlanetSurfaceMapBuildOptions sedimentFastOptions{
            .buildAllDiagnosticLayers = false,
            .fastOrbitalLivePlayback = true,
            .activeOverlayMode = engine::camera::OrbitalDiagnosticOverlayMode::SedimentCover,
            .activeVectorOverlayMode = engine::camera::VectorOverlayMode::None,
        };
        const auto sedimentFastMap = render::world::buildPlanetSurfaceMap(serialSnapshot, nullptr, sedimentFastOptions);
        const render::world::PlanetSurfaceMapBuildOptions vegetationFastOptions{
            .buildAllDiagnosticLayers = false,
            .fastOrbitalLivePlayback = true,
            .activeOverlayMode = engine::camera::OrbitalDiagnosticOverlayMode::VegetationBiomass,
            .activeVectorOverlayMode = engine::camera::VectorOverlayMode::None,
        };
        const auto vegetationFastMap =
            render::world::buildPlanetSurfaceMap(serialSnapshot, nullptr, vegetationFastOptions);

        const render::world::PlanetSurfaceMapBuildOptions fullLiveOptions{
            .buildAllDiagnosticLayers = false,
            .fastOrbitalLivePlayback = false,
            .activeOverlayMode = engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface,
            .activeVectorOverlayMode = engine::camera::VectorOverlayMode::None,
        };
        const auto fullStart = std::chrono::steady_clock::now();
        const auto upgradedMap = render::world::buildPlanetSurfaceMap(*liveSnapshot, &workQueue, fullLiveOptions);
        const double fullMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - fullStart).count();

        const bool fastMapValid =
            fastMap != nullptr && fastSerialMap != nullptr && !fastMap->hasFullProcessRelief &&
            fastMap->authoritativeRelief != nullptr && !fastMap->authoritativeRelief->relief.processFields.valid &&
            fastMap->authoritativeRelief->relief.impactSpatialIndex == nullptr && sedimentFastMap != nullptr &&
            !sedimentFastMap->hasFullProcessRelief &&
            sedimentFastMap->sedimentCoverLayer.colorsAndScalars.size() == cellCount &&
            sedimentFastMap->sedimentCoverLayer.maximumValue > 100.0 && vegetationFastMap != nullptr &&
            !vegetationFastMap->hasFullProcessRelief &&
            vegetationFastMap->vegetationBiomassLayer.colorsAndScalars.size() == cellCount &&
            vegetationFastMap->vegetationBiomassLayer.maximumValue > 4.0 &&
            !render::world::isPlanetSurfaceMapViewReady(*fastMap,
                                                        engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface,
                                                        engine::camera::VectorOverlayMode::None, true) &&
            !render::world::isPlanetSurfaceMapViewReady(*fastMap,
                                                        engine::camera::OrbitalDiagnosticOverlayMode::Precipitation,
                                                        engine::camera::VectorOverlayMode::None, false);
        const bool upgradeValid = upgradedMap != nullptr && upgradedMap->hasFullProcessRelief &&
                                  upgradedMap->authoritativeRelief != nullptr &&
                                  upgradedMap->authoritativeRelief.get() != fastMap->authoritativeRelief.get() &&
                                  upgradedMap->authoritativeRelief->relief.processFields.valid &&
                                  upgradedMap->authoritativeRelief->relief.impactSpatialIndex != nullptr;

        // Verify PlanetMapPreparationWorker live-playback isolation (no 400 ms silent upgrade), explicit POI revision
        // carry-forward, immediate pause upgrade, and cancelAndReset + waitForExact deadlock freedom.
        bool workerUpgradeValid = true;
        if (subdivisionLevel == 4U) {
            PlanetMapPreparationWorker worker;
            const auto serialSnapshotShared = std::make_shared<const engine::planetRun::Snapshot>(serialSnapshot);
            worker.requestLatest(serialSnapshot.runIdentity, serialColumns->revision, configuration.seed,
                                 serialSnapshotShared, fastOptions);
            const auto waitCompletedRevision =
                [&](std::uint64_t expectedRevision, std::uint64_t& publicationSerialOut,
                    std::uint64_t& pointOfInterestRevisionOut,
                    std::shared_ptr<const render::world::PlanetSurfaceMap>& mapOut,
                    std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog>& catalogOut) {
                    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(5);
                    while (std::chrono::steady_clock::now() < deadline) {
                        std::uint64_t polledRevision = 0U;
                        if (worker.pollCompleted(serialSnapshot.runIdentity, polledRevision, publicationSerialOut,
                                                 mapOut, catalogOut, pointOfInterestRevisionOut) &&
                            polledRevision == expectedRevision && !worker.isWorkInFlight()) {
                            return true;
                        }
                        std::this_thread::sleep_for(std::chrono::milliseconds(2));
                    }
                    return false;
                };

            std::shared_ptr<const render::world::PlanetSurfaceMap> workerFastMap;
            std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog> workerFastCatalog;
            std::uint64_t fastPublicationSerial = 0U;
            std::uint64_t fastPointOfInterestRevision = 999U;
            const bool fastCompleted =
                waitCompletedRevision(serialColumns->revision, fastPublicationSerial, fastPointOfInterestRevision,
                                      workerFastMap, workerFastCatalog);

            // Sleep > 450 ms after a fast live-playback request: worker must NOT silently upgrade to full relief.
            std::this_thread::sleep_for(std::chrono::milliseconds(480));
            std::uint64_t afterIdleRevision = 0U;
            std::uint64_t afterIdleSerial = 0U;
            std::uint64_t afterIdlePointOfInterestRevision = 999U;
            std::shared_ptr<const render::world::PlanetSurfaceMap> afterIdleMap;
            std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog> afterIdleCatalog;
            const bool stillPolled =
                worker.pollCompleted(serialSnapshot.runIdentity, afterIdleRevision, afterIdleSerial, afterIdleMap,
                                     afterIdleCatalog, afterIdlePointOfInterestRevision);
            const bool noSilentUpgradeAfterIdle =
                fastCompleted && stillPolled && !worker.isWorkInFlight() &&
                !worker.hasCompletedNewerThan(serialSnapshot.runIdentity, serialColumns->revision,
                                              fastPublicationSerial, true) &&
                afterIdleRevision == serialColumns->revision && afterIdleSerial == fastPublicationSerial &&
                afterIdlePointOfInterestRevision == 0U && afterIdleMap != nullptr &&
                !afterIdleMap->hasFullProcessRelief && !afterIdleMap->allDiagnosticLayersBuilt;

            std::shared_ptr<const render::world::PlanetSurfaceMap> workerPausedMap;
            std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog> workerPausedCatalog;
            std::uint64_t pausedPublicationSerial = 0U;
            const render::world::PlanetSurfaceMapBuildOptions pausedOptions{
                .buildAllDiagnosticLayers = true,
                .fastOrbitalLivePlayback = false,
                .activeOverlayMode = engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface,
                .activeVectorOverlayMode = engine::camera::VectorOverlayMode::None,
            };
            worker.waitForExact(serialSnapshot.runIdentity, serialColumns->revision, configuration.seed,
                                serialSnapshotShared, workerPausedMap, workerPausedCatalog, &pausedPublicationSerial,
                                pausedOptions);
            std::uint64_t pausedRevisionCheck = 0U;
            std::uint64_t pausedSerialCheck = 0U;
            std::uint64_t pausedPointOfInterestRevision = 0U;
            std::shared_ptr<const render::world::PlanetSurfaceMap> pausedPolledMap;
            std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog> pausedPolledCatalog;
            const bool pausedPolled =
                worker.pollCompleted(serialSnapshot.runIdentity, pausedRevisionCheck, pausedSerialCheck,
                                     pausedPolledMap, pausedPolledCatalog, pausedPointOfInterestRevision);

            // Carry-forward POI check: a subsequent fast live step at revision + 1 must preserve the older POI
            // revision rather than stamping revision + 1 onto the carried-forward catalog.
            auto nextLiveColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*serialColumns);
            nextLiveColumns->revision += 1U;
            auto nextLiveSample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*serialSample);
            nextLiveSample->columns = nextLiveColumns;
            auto nextLiveSnapshot = std::make_shared<engine::planetRun::Snapshot>(serialSnapshot);
            nextLiveSnapshot->sample = nextLiveSample;
            worker.requestLatest(serialSnapshot.runIdentity, nextLiveColumns->revision, configuration.seed,
                                 nextLiveSnapshot, fastOptions);
            std::uint64_t carriedSerial = 0U;
            std::uint64_t carriedPointOfInterestRevision = 0U;
            std::shared_ptr<const render::world::PlanetSurfaceMap> carriedMap;
            std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog> carriedCatalog;
            const bool carriedCompleted = waitCompletedRevision(
                nextLiveColumns->revision, carriedSerial, carriedPointOfInterestRevision, carriedMap, carriedCatalog);
            const bool carriedPointOfInterestRevisionValid =
                carriedCompleted && carriedMap != nullptr && !carriedMap->hasFullProcessRelief &&
                carriedCatalog == workerPausedCatalog && carriedPointOfInterestRevision == serialColumns->revision;

            // Cancel-and-reset concurrency test: cancelling while a primary full build is in flight and immediately
            // calling waitForExact on the exact same (runIdentity, revision) must never deadlock.
            bool cancelResetDeadlockFree = true;
            for (std::uint64_t attempt = 0U; attempt < 4U; ++attempt) {
                auto raceColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*serialColumns);
                raceColumns->revision += 10U + attempt;
                auto raceSample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*serialSample);
                raceSample->columns = raceColumns;
                auto raceSnapshot = std::make_shared<engine::planetRun::Snapshot>(serialSnapshot);
                raceSnapshot->sample = raceSample;
                worker.requestLatest(serialSnapshot.runIdentity, raceColumns->revision, configuration.seed,
                                     raceSnapshot, pausedOptions);
                std::this_thread::sleep_for(std::chrono::milliseconds(1));
                worker.cancelAndReset();
                std::shared_ptr<const render::world::PlanetSurfaceMap> recoveredMap;
                std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog> recoveredCatalog;
                std::uint64_t recoveredSerial = 0U;
                worker.waitForExact(serialSnapshot.runIdentity, raceColumns->revision, configuration.seed, raceSnapshot,
                                    recoveredMap, recoveredCatalog, &recoveredSerial, pausedOptions);
                cancelResetDeadlockFree &= (recoveredMap != nullptr && recoveredMap->hasFullProcessRelief &&
                                            recoveredMap->allDiagnosticLayersBuilt && recoveredCatalog != nullptr);
            }

            workerUpgradeValid = noSilentUpgradeAfterIdle && pausedPolled &&
                                 pausedPointOfInterestRevision == serialColumns->revision && workerFastMap != nullptr &&
                                 !workerFastMap->hasFullProcessRelief && workerPausedMap != nullptr &&
                                 workerPausedMap->hasFullProcessRelief && workerPausedMap->allDiagnosticLayersBuilt &&
                                 workerPausedCatalog != nullptr && pausedPublicationSerial > fastPublicationSerial &&
                                 carriedPointOfInterestRevisionValid && cancelResetDeadlockFree;
        }

        const double speedupRatio = fullMilliseconds / std::max(fastMilliseconds, 1.0e-3);
        std::printf("[live-surface-map-bench] L%u (%u cells) full(4T)=%.2f ms fast(4T)=%.2f ms fast(1T)=%.2f ms "
                    "speedup=%.1fx valid=%d upgrade=%d worker=%d\n",
                    subdivisionLevel, cellCount, fullMilliseconds, fastMilliseconds, fastSerialMilliseconds,
                    speedupRatio, fastMapValid ? 1 : 0, upgradeValid ? 1 : 0, workerUpgradeValid ? 1 : 0);
        allPassed &= fastMapValid && upgradeValid && workerUpgradeValid &&
                     (fastMilliseconds * 5.0 < fullMilliseconds) && (fastMilliseconds < 15.0);
    }
    return allPassed;
}

} // namespace

bool verifyOrbitalGlobe(render::device::GraphicsDevice&) {
    render::device::GraphicsDevice headless;
    if (!headless.initialize(nullptr)) {
        std::fprintf(stderr, "[orbital-globe-test] Headless GPU init failed.\n");
        return false;
    }

    bool passed = false;
    {
        ui::DiagnosticHud desktop;
        if (!desktop.initialize(headless, 640, 360, 1.0f, false, false)) {
            std::fprintf(stderr, "[orbital-globe-test] HUD init failed.\n");
            headless.shutdown();
            return false;
        }

        DesktopScene scene;
        desktop.bindPlanet(scene.planet);
        engine::planetRun::Configuration configuration{};
        configuration.seed = 42U;
        configuration.surfaceRefinements = 2U;
        configuration.stepCount = 4U;
        configuration.targetStep = 0U;
        configuration.mixingAmplitude = 0.05;
        if (!scene.planet.start(configuration) || !waitPlanetReady(scene.planet)) {
            scene.releaseRenderResources();
            return false;
        }

        PresentedFrame frame;
        const auto renderAndCheck = [&](const char* label) -> PresentedFrame::Surface {
            if (drawDesktop(headless, desktop, &frame, &scene) != DesktopFrameResult::Complete) {
                std::fprintf(stderr, "[orbital-globe-test] drawDesktop failed for %s.\n", label);
                return PresentedFrame::Surface{nullptr, SDL_DestroySurface};
            }
            return frame.download();
        };

        // 1. Natural orbital globe with daylight=true shows matte reflectance + Planck blackbody emission.
        passed = scene.planet.view().daylight && scene.planet.setLayer(engine::planetView::Layer::natural).has_value();
        const auto naturalSurface = renderAndCheck("natural-globe");
        passed &= (naturalSurface != nullptr);
        if (passed) {
            const double centerLuminance = sampleMeanLuminance(*naturalSurface, 280, 140, 80, 80);
            const double spaceLuminance = sampleMeanLuminance(*naturalSurface, 20, 60, 60, 60);
            std::printf("[orbital-globe-test] natural globe centerLum=%.2f spaceLum=%.2f\n", centerLuminance,
                        spaceLuminance);
            passed &= (centerLuminance > 25.0) && (centerLuminance > spaceLuminance * 2.0);
        }

        // 2. Advance 1.142 Gyr (1 coarse Deep Time step) to cooled solid rock so solar matte reflectance (dayside vs
        // nightside) is tested without magma-ocean incandescence swamping reflected sunlight.
        passed &= scene.planet.advance(1U).has_value() && waitPlanetReady(scene.planet);
        auto view = scene.planet.view();
        const auto preparedBeforeFlat = scene.planet.prepare();
        double subsolarLongitudeRadians = 0.0;
        if (preparedBeforeFlat) {
            const auto sunDirection = (*preparedBeforeFlat)->spaceSky.sunDirectionAndIrradianceScale;
            const auto sunGeographic = simulation::sphere::computeGeographicCoordinatesDegrees(
                {sunDirection.x, sunDirection.y, sunDirection.z});
            subsolarLongitudeRadians = sunGeographic.longitudeDegrees * (std::numbers::pi / 180.0);
        }
        view.flatMap = true;
        view.showGrid = false;
        view.daylight = true;
        view.flatCenterLongitudeRadians = subsolarLongitudeRadians;
        view.flatCenterLatitudeRadians = 0.0;
        passed &= scene.planet.applyView(view).has_value();
        const auto flatDaylightSurface = renderAndCheck("flat-map-daylight");

        view.daylight = false;
        passed &= scene.planet.applyView(view).has_value();
        const auto flatNightSurface = renderAndCheck("flat-map-night");

        if (flatDaylightSurface != nullptr && flatNightSurface != nullptr) {
            const auto viewport = desktop.planetViewport();
            const double subsolarDaylightLuminance = sampleMeanLuminance(
                *flatDaylightSurface, viewport.x + viewport.w / 2 - 40, viewport.y + viewport.h / 2 - 30, 80, 60);
            const double subsolarFlatInspectionLuminance = sampleMeanLuminance(
                *flatNightSurface, viewport.x + viewport.w / 2 - 40, viewport.y + viewport.h / 2 - 30, 80, 60);
            const double edgeSunNightsideLuminance =
                sampleMeanLuminance(*flatDaylightSurface, viewport.x + 8, viewport.y + viewport.h / 2 - 30, 40, 60);
            const double edgeFlatInspectionLuminance =
                sampleMeanLuminance(*flatNightSurface, viewport.x + 8, viewport.y + viewport.h / 2 - 30, 40, 60);
            std::printf("[orbital-globe-test] flat map subsolarSun=%.2f edgeSunNight=%.2f subsolarFlat=%.2f "
                        "edgeFlat=%.2f\n",
                        subsolarDaylightLuminance, edgeSunNightsideLuminance, subsolarFlatInspectionLuminance,
                        edgeFlatInspectionLuminance);
            passed &= (subsolarDaylightLuminance > edgeSunNightsideLuminance + 8.0) &&
                      (edgeFlatInspectionLuminance > edgeSunNightsideLuminance + 20.0) &&
                      (subsolarFlatInspectionLuminance > 35.0);
        } else {
            passed = false;
        }

        // Verify pre-filtered equal-solid-angle orbital exposure stays completely strobe-free (max |deltaEV| <= 0.05
        // per 0.5-degree pan/rotate step) when sweeping straight across an isolated 1-cell 2000 K volcano.
        {
            using namespace render::world;
            PlanetSurfaceMap hotspotMap{};
            hotspotMap.grid =
                derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(5U, 6.371e6);
            const std::uint32_t cellCount = hotspotMap.grid->totalCellCount;
            hotspotMap.naturalAlbedoAndTemperature.assign(cellCount, glm::vec4{0.18f, 0.17f, 0.16f, 250.0f});
            // Place one isolated 2000 K volcano right at longitude = 0, latitude = 0 (+X axis).
            std::uint32_t volcanoCell = 0U;
            double bestAxisDot = -2.0;
            for (std::uint32_t index = 0U; index < cellCount; ++index) {
                if (hotspotMap.grid->cellDirections[index].coordinateX > bestAxisDot) {
                    bestAxisDot = hotspotMap.grid->cellDirections[index].coordinateX;
                    volcanoCell = index;
                }
            }
            hotspotMap.naturalAlbedoAndTemperature[volcanoCell] = glm::vec4{0.08f, 0.06f, 0.05f, 2000.0f};
            hotspotMap.coarseExposureLongitudeBins = orbitalExposureGridLongitudeBins;
            hotspotMap.coarseExposureSineLatitudeBins = orbitalExposureGridSineLatitudeBins;
            hotspotMap.coarseExposureLuminanceGrid =
                buildCoarseOrbitalExposureGrid(*hotspotMap.grid, hotspotMap.naturalAlbedoAndTemperature);

            SpaceSkyLayout sky{};
            sky.sunDirectionAndIrradianceScale = glm::vec4{1.0f, 0.0f, 0.0f, 1.0f};
            engine::camera::CameraState sweepCamera{};
            sweepCamera.orbitalDaylightEnabled = false;
            sweepCamera.orbitalFlatMapEnabled = true;
            sweepCamera.orbitalFlatZoom = 2.0f;
            const glm::vec2 flatScale =
                engine::camera::computeOrbitalFlatMapScale(16.0f / 9.0f, sweepCamera.orbitalFlatZoom);
            double maximumFlatStepStops = 0.0;
            float previousFlatExposure = 0.0f;
            for (int stepIndex = -24; stepIndex <= 24; ++stepIndex) {
                sweepCamera.orbitalFlatCenterLongitudeRadians =
                    static_cast<float>(static_cast<double>(stepIndex) * 0.5 * std::numbers::pi / 180.0);
                const float exposure =
                    evaluateOrbitalGlobeCameraExposure(&hotspotMap, sweepCamera, glm::mat4{1.0f},
                                                       glm::vec3{0.0f, 0.0f, 3.0f}, 1.0f, flatScale, 1.0f, sky, false);
                if (previousFlatExposure > 0.0f && exposure > 0.0f) {
                    maximumFlatStepStops = std::max(
                        maximumFlatStepStops,
                        std::abs(std::log2(static_cast<double>(exposure) / static_cast<double>(previousFlatExposure))));
                }
                previousFlatExposure = exposure;
            }
            std::printf("[orbital-globe-test] volcano-pan-anti-strobe maxDeltaEV=%.5f (limit 0.05)\n",
                        maximumFlatStepStops);
            passed &= (maximumFlatStepStops <= 0.05);

            // Verify zoom-scaled orbital globe drag rotation tracks closer altitudes with proportionally finer
            // precision.
            const double farDragRate = engine::camera::computeOrbitalGlobeDragRadiansPerPixel(
                engine::camera::defaultOrbitalDistanceUnits, engine::camera::defaultOrbitalVerticalFieldOfViewRadians,
                1280, 720);
            const double mediumDragRate = engine::camera::computeOrbitalGlobeDragRadiansPerPixel(
                engine::camera::orbitalGlobeRenderRadius * 2.5f,
                engine::camera::defaultOrbitalVerticalFieldOfViewRadians, 1280, 720);
            const double closeDragRate = engine::camera::computeOrbitalGlobeDragRadiansPerPixel(
                engine::camera::orbitalGlobeRenderRadius * 1.25f,
                engine::camera::defaultOrbitalVerticalFieldOfViewRadians, 1280, 720);
            std::printf("[orbital-globe-test] zoom-scaled-drag far=%.6f medium=%.6f close=%.6f rad/px\n", farDragRate,
                        mediumDragRate, closeDragRate);
            passed &= (farDragRate > mediumDragRate * 2.5) && (mediumDragRate > closeDragRate * 4.0);
        }

        // 3. 2:1 cover flat map fills 100% edge-to-edge (zero out-of-map void borders on all 4 edges & exposed
        // corners).
        view.daylight = true;
        view.showGrid = false;
        view.layer = engine::planetView::Layer::temperature;
        passed &= scene.planet.applyView(view).has_value();
        const auto flatCoverSurface = renderAndCheck("flat-map-cover-edges");
        if (flatCoverSurface != nullptr) {
            const auto viewport = desktop.planetViewport();
            const double leftEdge =
                sampleMeanLuminance(*flatCoverSurface, viewport.x + 1, viewport.y + viewport.h / 2, 4, 8);
            const double rightEdge =
                sampleMeanLuminance(*flatCoverSurface, viewport.x + viewport.w - 5, viewport.y + viewport.h / 2, 4, 8);
            const double topEdge =
                sampleMeanLuminance(*flatCoverSurface, viewport.x + viewport.w / 2, viewport.y + 1, 8, 4);
            const double bottomEdge =
                sampleMeanLuminance(*flatCoverSurface, viewport.x + viewport.w / 2, viewport.y + viewport.h - 5, 8, 4);
            const double topRightCorner =
                sampleMeanLuminance(*flatCoverSurface, viewport.x + viewport.w - 6, viewport.y + 1, 5, 5);
            const double bottomLeftCorner =
                sampleMeanLuminance(*flatCoverSurface, viewport.x + 1, viewport.y + viewport.h - 6, 5, 5);
            std::printf("[orbital-globe-test] flat cover edges L=%.1f R=%.1f T=%.1f B=%.1f TR=%.1f BL=%.1f\n", leftEdge,
                        rightEdge, topEdge, bottomEdge, topRightCorner, bottomLeftCorner);
            passed &= (leftEdge > 18.0) && (rightEdge > 18.0) && (topEdge > 18.0) && (bottomEdge > 18.0) &&
                      (topRightCorner > 18.0) && (bottomLeftCorner > 18.0);
        } else {
            passed = false;
        }

        // 4. 2:1 flat map with Voronoi grid enabled
        view.layer = engine::planetView::Layer::natural;
        view.showGrid = true;
        passed &= scene.planet.applyView(view).has_value();
        const auto flatSurface = renderAndCheck("flat-map-grid");
        if (flatSurface != nullptr) {
            const double mapLuminance = sampleMeanLuminance(*flatSurface, 200, 100, 240, 160);
            std::printf("[orbital-globe-test] flat map grid meanLum=%.2f\n", mapLuminance);
            passed &= (mapLuminance > 20.0);
        } else {
            passed = false;
        }

        // 5. Temperature diagnostic layer on orbital globe
        view.flatMap = false;
        view.showGrid = false;
        view.layer = engine::planetView::Layer::temperature;
        passed &= scene.planet.applyView(view).has_value();
        const auto temperatureSurface = renderAndCheck("temperature-layer");
        if (temperatureSurface != nullptr) {
            const double temperatureLuminance = sampleMeanLuminance(*temperatureSurface, 280, 140, 80, 80);
            std::printf("[orbital-globe-test] temperature layer centerLum=%.2f\n", temperatureLuminance);
            passed &= (temperatureLuminance > 30.0);
        } else {
            passed = false;
        }

        // 6. Verify curated Map Layers drawer entries, Inspector-only vector controls, and full PlanetSurfaceMap
        // layers.
        if (desktop.document() != nullptr) {
            for (const auto& [layer, layerKey] : mapDrawerLayers) {
                passed &=
                    desktop.document()->GetElementById(std::string{"mapLayer_"} + std::string{layerKey}) != nullptr;
            }
            for (const auto& [layer, layerKey] : planetLayers) {
                passed &= desktop.document()->GetElementById(std::string{layerKey}) == nullptr;
            }
            for (const auto& [vectorMode, vectorKey] : planetVectorOverlays) {
                const bool hasNoMapVector =
                    desktop.document()->GetElementById(std::string{"mapVector_"} + std::string{vectorKey}) == nullptr;
                const bool hasInspectorVector = desktop.document()->GetElementById(std::string{"inspectorVector_"} +
                                                                                   std::string{vectorKey}) != nullptr;
                passed &= hasNoMapVector && hasInspectorVector;
            }
            passed &= desktop.document()->GetElementById("toggleProjection") == nullptr;
            passed &= desktop.document()->GetElementById("mapPanelProjection") == nullptr;
        } else {
            passed = false;
        }
        const auto preparedForStageLayers = scene.planet.prepare();
        if (preparedForStageLayers && (*preparedForStageLayers)->surfaceMap != nullptr) {
            const auto& surfaceMap = *(*preparedForStageLayers)->surfaceMap;
            const std::size_t expectedCells = surfaceMap.grid ? surfaceMap.grid->totalCellCount : 0U;
            for (const auto& [layer, layerKey] : planetLayers) {
                const auto overlayMode = engine::planetView::toOverlayMode(layer);
                const auto* selectedLayer = render::world::selectPlanetSurfaceMapLayer(surfaceMap, overlayMode);
                if (layer == engine::planetView::Layer::natural) {
                    passed &= (selectedLayer == nullptr);
                } else {
                    passed &= (selectedLayer != nullptr && selectedLayer->colorsAndScalars.size() == expectedCells);
                }
            }
            passed &=
                render::world::selectPlanetSurfaceMapVectorOverlay(surfaceMap, engine::camera::VectorOverlayMode::None)
                    .empty();
            for (const auto mode :
                 {engine::camera::VectorOverlayMode::MantleVelocity, engine::camera::VectorOverlayMode::PlateVelocity,
                  engine::camera::VectorOverlayMode::SlabPull, engine::camera::VectorOverlayMode::RidgePush}) {
                const auto vectors = render::world::selectPlanetSurfaceMapVectorOverlay(surfaceMap, mode);
                passed &= (vectors.size() == expectedCells);
            }
        } else {
            passed = false;
        }
        // Verify adaptive spherical vector arrows visibly render at default zoom = 1.0 on BOTH 3D globe and 2:1 flat
        // map (comparing identical view with PlateVelocity vs None).
        const auto countDifferingPixels = [](const SDL_Surface& first, const SDL_Surface& second) noexcept {
            std::size_t changedPixels = 0U;
            const int width = std::min(first.w, second.w);
            const int height = std::min(first.h, second.h);
            for (int row = 0; row < height; ++row) {
                const auto* firstRow = static_cast<const std::uint8_t*>(first.pixels) + row * first.pitch;
                const auto* secondRow = static_cast<const std::uint8_t*>(second.pixels) + row * second.pitch;
                for (int column = 0; column < width; ++column) {
                    const int offset = column * 3;
                    const int redDelta =
                        std::abs(static_cast<int>(firstRow[offset]) - static_cast<int>(secondRow[offset]));
                    const int greenDelta =
                        std::abs(static_cast<int>(firstRow[offset + 1]) - static_cast<int>(secondRow[offset + 1]));
                    const int blueDelta =
                        std::abs(static_cast<int>(firstRow[offset + 2]) - static_cast<int>(secondRow[offset + 2]));
                    if (redDelta + greenDelta + blueDelta >= 36) {
                        ++changedPixels;
                    }
                }
            }
            return changedPixels;
        };

        view.zoom = 1.0;
        view.flatMap = true;
        view.layer = engine::planetView::Layer::elevation;
        view.vectorOverlay = engine::camera::VectorOverlayMode::None;
        const auto flatElevationBase = scene.planet.applyView(view).has_value()
                                           ? renderAndCheck("flat-elevation-no-arrows")
                                           : PresentedFrame::Surface{nullptr, SDL_DestroySurface};
        view.vectorOverlay = engine::camera::VectorOverlayMode::PlateVelocity;
        const auto flatElevationArrows = scene.planet.applyView(view).has_value()
                                             ? renderAndCheck("flat-elevation-plate-arrows")
                                             : PresentedFrame::Surface{nullptr, SDL_DestroySurface};
        const std::size_t flatArrowChangedPixels = (flatElevationBase && flatElevationArrows)
                                                       ? countDifferingPixels(*flatElevationBase, *flatElevationArrows)
                                                       : 0U;
        std::printf("[orbital-globe-test] flat-map default-zoom vector arrows changedPixels=%zu\n",
                    flatArrowChangedPixels);
        passed &= (flatArrowChangedPixels >= 1500U);

        view.flatMap = false;
        view.layer = engine::planetView::Layer::elevation;
        view.vectorOverlay = engine::camera::VectorOverlayMode::None;
        const auto globeElevationBase = scene.planet.applyView(view).has_value()
                                            ? renderAndCheck("globe-elevation-no-arrows")
                                            : PresentedFrame::Surface{nullptr, SDL_DestroySurface};
        view.vectorOverlay = engine::camera::VectorOverlayMode::PlateVelocity;
        const auto globeElevationArrows = scene.planet.applyView(view).has_value()
                                              ? renderAndCheck("globe-elevation-plate-arrows")
                                              : PresentedFrame::Surface{nullptr, SDL_DestroySurface};
        const std::size_t globeArrowChangedPixels =
            (globeElevationBase && globeElevationArrows)
                ? countDifferingPixels(*globeElevationBase, *globeElevationArrows)
                : 0U;
        std::printf("[orbital-globe-test] 3d-globe default-zoom vector arrows changedPixels=%zu\n",
                    globeArrowChangedPixels);
        passed &= (globeArrowChangedPixels >= 500U);

        // Render new diagnostic layers & GPU vector arrows on both 3D globe (including Natural + arrows) and flat map.
        view.flatMap = false;
        view.layer = engine::planetView::Layer::natural;
        view.vectorOverlay = engine::camera::VectorOverlayMode::RidgePush;
        passed &= scene.planet.applyView(view).has_value() && (renderAndCheck("natural-ridge-push-globe") != nullptr);

        view.layer = engine::planetView::Layer::mantleFlow;
        view.vectorOverlay = engine::camera::VectorOverlayMode::MantleVelocity;
        passed &= scene.planet.applyView(view).has_value() && (renderAndCheck("mantle-flow-velocity-globe") != nullptr);

        view.layer = engine::planetView::Layer::thermalLithosphere;
        view.vectorOverlay = engine::camera::VectorOverlayMode::PlateVelocity;
        passed &= scene.planet.applyView(view).has_value() && (renderAndCheck("lithosphere-plate-globe") != nullptr);

        view.flatMap = true;
        view.layer = engine::planetView::Layer::heatFlux;
        view.vectorOverlay = engine::camera::VectorOverlayMode::SlabPull;
        passed &= scene.planet.applyView(view).has_value() && (renderAndCheck("heatflux-slabpull-flat") != nullptr);

        view.layer = engine::planetView::Layer::cratonicKeel;
        view.vectorOverlay = engine::camera::VectorOverlayMode::None;
        passed &= scene.planet.applyView(view).has_value() && (renderAndCheck("cratonic-keel-flat") != nullptr);

        view.layer = engine::planetView::Layer::waterDepth;
        passed &= scene.planet.applyView(view).has_value() && (renderAndCheck("water-depth-flat") != nullptr);

        view.flatMap = false;
        view.layer = engine::planetView::Layer::seaIce;
        passed &= scene.planet.applyView(view).has_value() && (renderAndCheck("sea-ice-globe") != nullptr);

        // Verify wet ocean packs flat zero gradients in NaturalSurface while retaining seabed bathymetry gradients in
        // Elevation diagnostic overlay mode.
        if (const auto baseSnapshot = scene.planet.read().snapshot; baseSnapshot && baseSnapshot->sample &&
                                                                    baseSnapshot->sample->columns &&
                                                                    baseSnapshot->sample->columns->grid) {
            auto bathymetryColumns =
                std::make_shared<simulation::planetColumns::PlanetColumns>(*baseSnapshot->sample->columns);
            const auto& grid = *bathymetryColumns->grid;
            const std::uint32_t cellCount = bathymetryColumns->columnCount();
            constexpr double waterDensity = simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const double seabedElevation = grid.cellDirections[cellIndex].coordinateX >= 0.0 ? -500.0 : -9500.0;
                const double waterDepth = -seabedElevation;
                bathymetryColumns->elevationMeters[cellIndex] = seabedElevation;
                bathymetryColumns->surfaceTemperatureKelvin[cellIndex] = 288.0;
                bathymetryColumns->waterMassKilograms[cellIndex] =
                    waterDepth * grid.cellAreasSquareMeters[cellIndex] * waterDensity;
            }
            bathymetryColumns->revision += 77U;
            auto bathymetrySample =
                std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot->sample)>>(*baseSnapshot->sample);
            bathymetrySample->columns = bathymetryColumns;
            engine::planetRun::Snapshot bathymetrySnapshot = *baseSnapshot;
            bathymetrySnapshot.sample = bathymetrySample;
            const auto bathymetryMap = render::world::buildPlanetSurfaceMap(bathymetrySnapshot);
            if (bathymetryMap) {
                std::vector<render::world::GlobeCellVisualRecord> naturalRecords;
                std::vector<render::world::GlobeCellVisualRecord> elevationRecords;
                std::vector<render::world::GlobeEdgeOverlayRecord> edgeRecords;
                render::world::packGlobeVisualRecords(
                    *bathymetryMap, engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface,
                    engine::camera::VectorOverlayMode::None, false, naturalRecords, edgeRecords);
                render::world::packGlobeVisualRecords(
                    *bathymetryMap, engine::camera::OrbitalDiagnosticOverlayMode::Elevation,
                    engine::camera::VectorOverlayMode::None, false, elevationRecords, edgeRecords);
                float maximumNaturalGradient = 0.0f;
                float maximumBathymetryGradient = 0.0f;
                bool matchedSurfaceVsBedrockElevations = true;
                for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                    const glm::vec3 naturalGradient{naturalRecords[cellIndex].surfaceElevationGradientAndMeters};
                    const glm::vec3 elevationGradient{elevationRecords[cellIndex].surfaceElevationGradientAndMeters};
                    maximumNaturalGradient = std::max(maximumNaturalGradient, glm::length(naturalGradient));
                    maximumBathymetryGradient = std::max(maximumBathymetryGradient, glm::length(elevationGradient));
                    const float expectedSeabed = static_cast<float>(bathymetryColumns->elevationMeters[cellIndex]);
                    if (std::abs(naturalRecords[cellIndex].surfaceElevationGradientAndMeters.w) > 1.0e-3f ||
                        std::abs(elevationRecords[cellIndex].surfaceElevationGradientAndMeters.w - expectedSeabed) >
                            1.0f) {
                        matchedSurfaceVsBedrockElevations = false;
                    }
                }
                std::printf("[orbital-globe-test] ocean naturalGrad=%.6f elevationBathymetryGrad=%.4f elevOk=%d\n",
                            maximumNaturalGradient, maximumBathymetryGradient,
                            matchedSurfaceVsBedrockElevations ? 1 : 0);
                passed &= (maximumNaturalGradient < 1.0e-5f && maximumBathymetryGradient > 0.02f &&
                           matchedSurfaceVsBedrockElevations);
            } else {
                passed = false;
            }
        }

        // Verify Milestone 2 Equiangular Cubed-Sphere projection round-trip, deep-zoom Natural LOD convergence on both
        // 3D Globe (zoom = 1000) and 2:1 Flat Map (flatZoom = 128), and showContours ON vs OFF pixel difference.
        {
            double maximumProjectionError = 0.0;
            for (int faceIndex = 0; faceIndex < 6; ++faceIndex) {
                for (const double faceCoordinateU : {0.02, 0.25, 0.5, 0.75, 0.98}) {
                    for (const double faceCoordinateV : {0.02, 0.25, 0.5, 0.75, 0.98}) {
                        const glm::dvec3 direction = render::world::globeCubeFaceCoordinateToUnitDirection(
                            static_cast<std::uint8_t>(faceIndex), faceCoordinateU, faceCoordinateV);
                        const auto projected = render::world::projectUnitDirectionToGlobeCubeFace(direction);
                        const glm::dvec3 roundTrip = render::world::globeCubeFaceCoordinateToUnitDirection(
                            projected.cubeFaceIndex, projected.faceCoordinateU, projected.faceCoordinateV);
                        maximumProjectionError = std::max(maximumProjectionError, glm::length(direction - roundTrip));
                    }
                }
            }
            const auto renderConverged = [&](const char* label) -> PresentedFrame::Surface {
                for (int frameIndex = 0; frameIndex < 64; ++frameIndex) {
                    if (drawDesktop(headless, desktop, &frame, &scene) != DesktopFrameResult::Complete) {
                        std::fprintf(stderr, "[orbital-globe-test] drawDesktop failed for %s.\n", label);
                        return PresentedFrame::Surface{nullptr, SDL_DestroySurface};
                    }
                    if (!scene.globeBuffers.hasPendingGlobeTiles()) {
                        break;
                    }
                    scene.globeBuffers.waitForPendingGlobeTiles();
                }
                return frame.download();
            };

            const auto measureHorizontalContrast = [](const SDL_Surface& surface) noexcept {
                double sumDelta = 0.0;
                std::size_t sampleCount = 0U;
                const int startRow = surface.h / 4;
                const int endRow = (surface.h * 3) / 4;
                const int startColumn = surface.w / 4;
                const int endColumn = (surface.w * 3) / 4 - 1;
                for (int row = startRow; row < endRow; ++row) {
                    const auto* rowPixels = static_cast<const std::uint8_t*>(surface.pixels) + row * surface.pitch;
                    for (int column = startColumn; column < endColumn; ++column) {
                        const int leftOffset = column * 3;
                        const int rightOffset = (column + 1) * 3;
                        const double leftLuminance = 0.2126 * rowPixels[leftOffset] +
                                                     0.7152 * rowPixels[leftOffset + 1] +
                                                     0.0722 * rowPixels[leftOffset + 2];
                        const double rightLuminance = 0.2126 * rowPixels[rightOffset] +
                                                      0.7152 * rowPixels[rightOffset + 1] +
                                                      0.0722 * rowPixels[rightOffset + 2];
                        sumDelta += std::abs(rightLuminance - leftLuminance);
                        ++sampleCount;
                    }
                }
                return sampleCount > 0U ? (sumDelta / static_cast<double>(sampleCount)) : 0.0;
            };

            // First verify open ocean has zero spurious Natural contours on the submerged L2 planet.
            passed &= scene.planet.advance(3U).has_value() && waitPlanetReady(scene.planet);

            const auto countContourDifferingPixels = [](const SDL_Surface& first, const SDL_Surface& second,
                                                        int& maximumRgbDeltaOut) noexcept {
                std::size_t changedPixels = 0U;
                maximumRgbDeltaOut = 0;
                const int width = std::min(first.w, second.w);
                const int height = std::min(first.h, second.h);
                for (int row = 0; row < height; ++row) {
                    const auto* firstRow = static_cast<const std::uint8_t*>(first.pixels) + row * first.pitch;
                    const auto* secondRow = static_cast<const std::uint8_t*>(second.pixels) + row * second.pitch;
                    for (int column = 0; column < width; ++column) {
                        const int offset = column * 3;
                        const int deltaSum =
                            std::abs(static_cast<int>(firstRow[offset]) - static_cast<int>(secondRow[offset])) +
                            std::abs(static_cast<int>(firstRow[offset + 1]) - static_cast<int>(secondRow[offset + 1])) +
                            std::abs(static_cast<int>(firstRow[offset + 2]) - static_cast<int>(secondRow[offset + 2]));
                        maximumRgbDeltaOut = std::max(maximumRgbDeltaOut, deltaSum);
                        // Hermite-smoothed continental summits have subtle slope-gated Swisstopo contours (deltaSum
                        // 8..21) while open ocean remains bit-exact 0.
                        if (deltaSum >= 8) {
                            ++changedPixels;
                        }
                    }
                }
                return changedPixels;
            };

            auto deepView = scene.planet.view();
            deepView.daylight = false;
            deepView.showGrid = false;
            deepView.vectorOverlay = engine::camera::VectorOverlayMode::None;
            deepView.layer = engine::planetView::Layer::natural;
            deepView.flatMap = false;
            deepView.zoom = 1000.0;
            deepView.showContours = true;
            const auto oceanContoursOn = scene.planet.applyView(deepView).has_value()
                                             ? renderConverged("deep-ocean-contours-on")
                                             : PresentedFrame::Surface{nullptr, SDL_DestroySurface};
            deepView.showContours = false;
            const auto oceanContoursOff = scene.planet.applyView(deepView).has_value()
                                              ? renderConverged("deep-ocean-contours-off")
                                              : PresentedFrame::Surface{nullptr, SDL_DestroySurface};
            int oceanMaximumContourDelta = 0;
            const std::size_t oceanContourDifferingPixels =
                (oceanContoursOn && oceanContoursOff)
                    ? countContourDifferingPixels(*oceanContoursOn, *oceanContoursOff, oceanMaximumContourDelta)
                    : 1U;

            // Start a fast continental L3 planet (~1.14 Gyr) so real emerged continents and steep relief exist,
            // then frame the highest dry continental peak for Natural LOD & Swisstopo contour testing.
            engine::planetRun::Configuration continentalConfiguration{};
            continentalConfiguration.seed = 42U;
            continentalConfiguration.surfaceRefinements = 3U;
            continentalConfiguration.stepCount = 32U;
            continentalConfiguration.targetStep = 0U;
            continentalConfiguration.mixingAmplitude = 0.05;
            const auto advanceStart = std::chrono::steady_clock::now();
            passed &= scene.planet.start(continentalConfiguration).has_value() && waitPlanetReady(scene.planet) &&
                      scene.planet.advance(8U).has_value() && waitPlanetReady(scene.planet);
            const double advanceElapsedSeconds =
                std::chrono::duration<double>(std::chrono::steady_clock::now() - advanceStart).count();

            double targetLatitudeRadians = 0.0;
            double targetLongitudeRadians = 0.0;
            std::size_t dryLandCellCount = 0U;
            if (const auto snapshot = scene.planet.read().snapshot;
                snapshot && snapshot->sample && snapshot->sample->columns && snapshot->sample->columns->grid) {
                const auto& columns = *snapshot->sample->columns;
                double highestElevationMeters = -1.0e12;
                std::uint32_t highestCellIndex = 0U;
                for (std::uint32_t cellIndex = 0U; cellIndex < columns.columnCount(); ++cellIndex) {
                    const bool isDryCell = columns.waterMassKilograms[cellIndex] <= 1.0;
                    if (isDryCell) {
                        ++dryLandCellCount;
                        if (columns.elevationMeters[cellIndex] > highestElevationMeters) {
                            highestElevationMeters = columns.elevationMeters[cellIndex];
                            highestCellIndex = cellIndex;
                        }
                    }
                }
                const auto peakDirection = columns.grid->cellDirections[highestCellIndex];
                const auto peakGeographic = simulation::sphere::computeGeographicCoordinatesDegrees(peakDirection);
                targetLatitudeRadians = peakGeographic.latitudeDegrees * (std::numbers::pi / 180.0);
                targetLongitudeRadians = peakGeographic.longitudeDegrees * (std::numbers::pi / 180.0);
            }

            // Orbital camera azimuth uses +Z = +90 deg while geographic East-positive longitude (and 2:1 flat map)
            // uses -Z = +90 deg East, so orbital azimuth is the negation of geographic longitude.
            deepView = engine::planetView::setViewSphericalAngles(scene.planet.view(), -targetLongitudeRadians,
                                                                  targetLatitudeRadians);
            deepView.daylight = false;
            deepView.showGrid = false;
            deepView.vectorOverlay = engine::camera::VectorOverlayMode::None;
            deepView.layer = engine::planetView::Layer::natural;
            deepView.flatMap = false;
            deepView.zoom = 1000.0;
            deepView.showContours = true;
            const auto deepGlobeContoursOn = scene.planet.applyView(deepView).has_value()
                                                 ? renderConverged("deep-natural-globe-contours-on")
                                                 : PresentedFrame::Surface{nullptr, SDL_DestroySurface};
            const bool atlasReadyOnGlobe = scene.globeBuffers.isTileAtlasReady();
            deepView.showContours = false;
            const auto deepGlobeContoursOff = scene.planet.applyView(deepView).has_value()
                                                  ? renderConverged("deep-natural-globe-contours-off")
                                                  : PresentedFrame::Surface{nullptr, SDL_DestroySurface};
            int deepGlobeMaximumContourDelta = 0;
            const std::size_t deepGlobeContourDifferingPixels =
                (deepGlobeContoursOn && deepGlobeContoursOff)
                    ? countContourDifferingPixels(*deepGlobeContoursOn, *deepGlobeContoursOff,
                                                  deepGlobeMaximumContourDelta)
                    : 0U;
            const double deepGlobeContrast =
                deepGlobeContoursOff ? measureHorizontalContrast(*deepGlobeContoursOff) : 0.0;

            deepView.flatMap = true;
            deepView.flatCenterLongitudeRadians = targetLongitudeRadians;
            deepView.flatCenterLatitudeRadians = targetLatitudeRadians;
            deepView.flatZoom = 128.0;
            deepView.showContours = true;
            const auto deepFlatContoursOn = scene.planet.applyView(deepView).has_value()
                                                ? renderConverged("deep-natural-flat-contours-on")
                                                : PresentedFrame::Surface{nullptr, SDL_DestroySurface};
            deepView.showContours = false;
            const auto deepFlatContoursOff = scene.planet.applyView(deepView).has_value()
                                                 ? renderConverged("deep-natural-flat-contours-off")
                                                 : PresentedFrame::Surface{nullptr, SDL_DestroySurface};
            int deepFlatMaximumContourDelta = 0;
            const std::size_t deepFlatContourDifferingPixels =
                (deepFlatContoursOn && deepFlatContoursOff)
                    ? countContourDifferingPixels(*deepFlatContoursOn, *deepFlatContoursOff,
                                                  deepFlatMaximumContourDelta)
                    : 0U;
            const double deepFlatContrast = deepFlatContoursOff ? measureHorizontalContrast(*deepFlatContoursOff) : 0.0;

            deepView.flatMap = false;
            deepView.zoom = 24.0;
            deepView.layer = engine::planetView::Layer::elevation;
            deepView.showContours = true;
            const auto zoomedElevationGlobe = scene.planet.applyView(deepView).has_value()
                                                  ? renderConverged("zoomed-elevation-globe-contours")
                                                  : PresentedFrame::Surface{nullptr, SDL_DestroySurface};

            // Verify GlobeTileAtlas transactional rollback on finishSubmission(false) and GlobeTileBakeWorker
            // stale-generation in-flight key re-queueing without dropping the tile.
            bool atlasRollbackVerified = false;
            bool bakeWorkerGenerationVerified = false;
            if (const auto preparedContinental = scene.planet.prepare();
                preparedContinental && (*preparedContinental)->surfaceMap != nullptr &&
                (*preparedContinental)->surfaceMap->authoritativeRelief != nullptr) {
                const auto& continentalSurfaceMap = *(*preparedContinental)->surfaceMap;
                render::world::GlobeTileAtlas rollbackAtlas;
                if (rollbackAtlas.initialize(headless)) {
                    render::world::GlobeTileSelectionRequest rootRequest{};
                    rootRequest.flatMapEnabled = true;
                    rootRequest.maximumDesiredTiles = render::world::globeTileCubeFaceCount;
                    // Verify live-stepping full-relief overlay maps (allDiagnosticLayersBuilt == false, e.g.
                    // Precipitation/Aridity during playback) never wake GlobeTileBakeWorker.
                    render::world::PlanetSurfaceMap livePartialLayerMap = continentalSurfaceMap;
                    livePartialLayerMap.allDiagnosticLayersBuilt = false;
                    const bool livePartialSkipped =
                        !rollbackAtlas.stageFrameUpdates(&livePartialLayerMap, rootRequest) &&
                        !rollbackAtlas.hasPendingTiles();
                    (void)rollbackAtlas.stageFrameUpdates(&continentalSurfaceMap, rootRequest);
                    rollbackAtlas.waitForPendingTiles();
                    const bool stagedBatch = rollbackAtlas.stageFrameUpdates(&continentalSurfaceMap, rootRequest);
                    rollbackAtlas.finishSubmission(false);
                    const bool notReadyAfterRollback = !rollbackAtlas.isReady() && rollbackAtlas.hasPendingTiles();
                    const bool restagedBatch = rollbackAtlas.stageFrameUpdates(&continentalSurfaceMap, rootRequest);
                    bool copyPassSubmitted = false;
                    if (SDL_GPUCommandBuffer* uploadCommandBuffer =
                            SDL_AcquireGPUCommandBuffer(headless.deviceHandle());
                        uploadCommandBuffer != nullptr) {
                        if (SDL_GPUCopyPass* uploadCopyPass = SDL_BeginGPUCopyPass(uploadCommandBuffer);
                            uploadCopyPass != nullptr) {
                            rollbackAtlas.uploadReadyTiles(uploadCopyPass);
                            SDL_EndGPUCopyPass(uploadCopyPass);
                            copyPassSubmitted = SDL_SubmitGPUCommandBuffer(uploadCommandBuffer);
                        } else {
                            SDL_CancelGPUCommandBuffer(uploadCommandBuffer);
                        }
                    }
                    rollbackAtlas.finishSubmission(copyPassSubmitted);
                    atlasRollbackVerified = livePartialSkipped && stagedBatch && notReadyAfterRollback &&
                                            restagedBatch && copyPassSubmitted && rollbackAtlas.isReady() &&
                                            !rollbackAtlas.hasPendingTiles();
                    rollbackAtlas.release();
                }

                render::world::GlobeTileBakeWorker generationWorker;
                const render::world::GlobeTileKey sharedKey{0U, 0U, 0U, 0U};
                const std::uint64_t firstGeneration = generationWorker.resetForRelief(
                    continentalSurfaceMap.authoritativeRelief, 101U, continentalSurfaceMap.meanSurfaceRadiusMeters);
                generationWorker.replacePendingQueue(firstGeneration, std::span{&sharedKey, 1U});
                const std::uint64_t secondGeneration = generationWorker.resetForRelief(
                    continentalSurfaceMap.authoritativeRelief, 202U, continentalSurfaceMap.meanSurfaceRadiusMeters);
                generationWorker.replacePendingQueue(secondGeneration, std::span{&sharedKey, 1U});
                generationWorker.waitForIdle();
                const auto completed = generationWorker.drainCompleted(secondGeneration);
                bakeWorkerGenerationVerified =
                    completed.size() == 1U && completed[0].key == sharedKey && completed[0].sourceRevision == 202U;

                // Verify #634: orbital globe tiles never trigger 16 m mesoscale PDE solves at LOD 5 or LOD 11,
                // pre-cancelled bakeGlobeTile aborts immediately, and active GlobeTileBakeWorker joins in < 200 ms.
                const auto& regionalCache =
                    continentalSurfaceMap.authoritativeRelief->relief.processFields.regionalLandscapeCache;
                const std::uint64_t mesoscaleMissesBefore =
                    regionalCache ? regionalCache->mesoscaleStatistics().cacheMisses : 0U;
                const render::world::GlobeTileKey mediumTileKey{0U, 5U, 16U, 16U};
                const render::world::GlobeTileKey fineTileKey{0U, 11U, 1024U, 1024U};
                const auto bakedMedium =
                    render::world::bakeGlobeTile(*continentalSurfaceMap.authoritativeRelief, mediumTileKey, 301U,
                                                 continentalSurfaceMap.meanSurfaceRadiusMeters, nullptr);
                const auto bakedFine =
                    render::world::bakeGlobeTile(*continentalSurfaceMap.authoritativeRelief, fineTileKey, 302U,
                                                 continentalSurfaceMap.meanSurfaceRadiusMeters, nullptr);
                const std::uint64_t mesoscaleMissesAfter =
                    regionalCache ? regionalCache->mesoscaleStatistics().cacheMisses : 0U;
                std::stop_source preCancelledSource{};
                preCancelledSource.request_stop();
                const auto cancelledBake = render::world::bakeGlobeTile(
                    *continentalSurfaceMap.authoritativeRelief, mediumTileKey, 303U,
                    continentalSurfaceMap.meanSurfaceRadiusMeters, nullptr, preCancelledSource.get_token());

                double cancelDestroyMilliseconds = 0.0;
                {
                    auto cancelWorker = std::make_unique<render::world::GlobeTileBakeWorker>();
                    const std::uint64_t cancelGeneration = cancelWorker->resetForRelief(
                        continentalSurfaceMap.authoritativeRelief, 304U, continentalSurfaceMap.meanSurfaceRadiusMeters);
                    const std::array<render::world::GlobeTileKey, 4U> queuedKeys{{
                        {0U, 5U, 15U, 15U},
                        {0U, 5U, 15U, 16U},
                        {0U, 5U, 16U, 15U},
                        {0U, 5U, 16U, 16U},
                    }};
                    cancelWorker->replacePendingQueue(cancelGeneration, queuedKeys);
                    std::this_thread::sleep_for(std::chrono::milliseconds(2));
                    const auto destroyStart = std::chrono::steady_clock::now();
                    cancelWorker.reset();
                    cancelDestroyMilliseconds =
                        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - destroyStart)
                            .count();
                }
                bakeWorkerGenerationVerified =
                    bakeWorkerGenerationVerified && !bakedMedium.albedoAndDryLandMaskRgba8.empty() &&
                    !bakedFine.albedoAndDryLandMaskRgba8.empty() && mesoscaleMissesAfter == mesoscaleMissesBefore &&
                    cancelledBake.albedoAndDryLandMaskRgba8.empty() && cancelDestroyMilliseconds < 200.0;
            }

            std::printf(
                "[orbital-globe-test] m2-lod-atlas advance=%.2fs oceanContourDiff=%zu dryCells=%zu projErr=%.2e "
                "atlasReady=%d globe1000(contrast=%.2f contourDiff=%zu maxDelta=%d) flat128(contrast=%.2f "
                "contourDiff=%zu maxDelta=%d) elevZoom=%d rollback=%d workerGen=%d\n",
                advanceElapsedSeconds, oceanContourDifferingPixels, dryLandCellCount, maximumProjectionError,
                atlasReadyOnGlobe ? 1 : 0, deepGlobeContrast, deepGlobeContourDifferingPixels,
                deepGlobeMaximumContourDelta, deepFlatContrast, deepFlatContourDifferingPixels,
                deepFlatMaximumContourDelta, zoomedElevationGlobe ? 1 : 0, atlasRollbackVerified ? 1 : 0,
                bakeWorkerGenerationVerified ? 1 : 0);
            passed &= (oceanContourDifferingPixels == 0U) && (dryLandCellCount > 0U) &&
                      (maximumProjectionError < 1.0e-12) && atlasReadyOnGlobe && (deepGlobeContrast > 0.25) &&
                      (deepGlobeContourDifferingPixels >= 250U) && (deepFlatContrast > 0.25) &&
                      (deepFlatContourDifferingPixels >= 250U) && (zoomedElevationGlobe != nullptr) &&
                      atlasRollbackVerified && bakeWorkerGenerationVerified;
        }

        passed &= verifyFastOrbitalLivePlaybackSurfaceMap();

        scene.releaseRenderResources();
    }
    headless.shutdown();
    return passed;
}

} // namespace derivean::application::test
