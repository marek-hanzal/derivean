#include "GpuContractTests.hpp"

#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "planet-surface/fn/SelectVisibleSurfaceChunks.hpp"
#include "planet-surface/schema/SurfaceFlashlightMode.hpp"
#include "regional-surface-geometry/fn/BuildRegionalSurfaceGeometry.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/EvaluateChunkMagmaCrust.hpp"
#include "surface-chunk-cache/fn/EvaluateDynamicHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/SampleDynamicFlowCell.hpp"
#include "surface-clipmap/fn/SampleClipmapTexel.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "ui/DesktopUiTestHelpers.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test {
namespace {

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

// Verify parallel WorkQueue chunk batching produces bit-for-bit identical GPU draw buffers to sequential execution.
bool verifyWorkQueueBatchDeterminism(const PlanetControl& planet) {
    const auto status = planet.read();
    if (!status.snapshot || !planet.surfaceActive()) {
        return false;
    }
    const auto& surface = planet.surfaceState();
    const double radiusMeters = status.snapshot->reference.meanSurfaceRadiusMeters;
    const auto view =
        engine::surfaceExplorer::readSurfaceExplorerView(surface.explorer, radiusMeters, surface.relief.get());
    std::vector<glm::vec4> visible;
    render::world::selectVisibleSurfaceChunks(surface.chunkStream, view, radiusMeters, 0.6, 1.6, visible,
                                              surface.relief.get(), &surface.explorer);
    if (visible.empty()) {
        std::fprintf(stderr, "[planet-surface-test] Expected visible chunks for WorkQueue determinism check.\n");
        return false;
    }

    render::world::RegionalSurfaceGeometry sequentialGeometry{};
    render::world::PlanetSurfaceUniforms sequentialUniforms{};
    render::world::buildRegionalSurfaceGeometry(sequentialGeometry, sequentialUniforms, visible, surface.explorer,
                                                radiusMeters, surface.relief.get(), nullptr, nullptr);

    core::WorkQueue queue(4U);
    std::vector<render::world::RegionalSurfaceGeometry> scratch;
    render::world::RegionalSurfaceGeometry parallelGeometry{};
    render::world::PlanetSurfaceUniforms parallelUniforms{};
    render::world::buildRegionalSurfaceGeometry(parallelGeometry, parallelUniforms, visible, surface.explorer,
                                                radiusMeters, surface.relief.get(), &queue, &scratch);

    const bool identical = sequentialGeometry.drawWords == parallelGeometry.drawWords &&
                           sequentialGeometry.chunkCount == parallelGeometry.chunkCount &&
                           sequentialGeometry.transitionChunkCount == parallelGeometry.transitionChunkCount &&
                           sequentialGeometry.mixedChunkCount == parallelGeometry.mixedChunkCount &&
                           sequentialGeometry.wallCount == parallelGeometry.wallCount &&
                           sequentialGeometry.gapCount == parallelGeometry.gapCount;
    if (!identical) {
        std::fprintf(stderr, "[planet-surface-test] WorkQueue parallel chunk geometry diverged from sequential.\n");
    }
    return identical;
}

enum class WaterParityScenario {
    PolarPackIce,
    WindyOpenOcean,
    MarginalIceZone,
    CoastalSurfBreaking,
};

// Verify @render chunk, clipmap, and dynamic-flow samplers agree with SurfaceRelief over polar pack ice (crisp 0.25 m
// floes), temperate 1-bar windy open ocean (active W2 dispersive wind waves), marginal ice zone (active W3 Meylan
// wave attenuation, Timco & Weeks flexural fracturing, and Squire rigid-floe heave), and shallow coastal surf
// breakers (active W4 Koepke whitecap foam and Lekner & Dorf wet-rock optics).
bool verifyWaterFlowRenderParity(WaterParityScenario scenario) {
    const bool polarPackIceMode = (scenario == WaterParityScenario::PolarPackIce);
    const bool marginalIceZoneMode = (scenario == WaterParityScenario::MarginalIceZone);
    const bool coastalSurfMode = (scenario == WaterParityScenario::CoastalSurfBreaking);
    core::WorkQueue workQueue(2U);
    engine::planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 2U;
    configuration.stepCount = 4568U;
    configuration.targetStep = 0U;
    const auto snapshotExpected =
        engine::planetRun::PlanetModel::initialize(configuration, 1U, std::stop_token{}, workQueue);
    if (!snapshotExpected || !*snapshotExpected || !(*snapshotExpected)->sample ||
        !(*snapshotExpected)->sample->columns) {
        return false;
    }
    const auto& baseSnapshot = **snapshotExpected;
    auto oceanColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*baseSnapshot.sample->columns);
    oceanColumns->revision += static_cast<std::uint64_t>(scenario) + 1U;
    const auto& grid = *oceanColumns->grid;
    const std::size_t columnCount = oceanColumns->columnCount();
    const double columnWaterDepthMeters = coastalSurfMode ? 2.0 : 2000.0;
    std::fill(oceanColumns->elevationMeters.begin(), oceanColumns->elevationMeters.end(), -columnWaterDepthMeters);
    std::fill(oceanColumns->surfaceTemperatureKelvin.begin(), oceanColumns->surfaceTemperatureKelvin.end(),
              (polarPackIceMode || marginalIceZoneMode) ? 250.0 : 288.0);
    std::fill(oceanColumns->crustTemperatureKelvin.begin(), oceanColumns->crustTemperatureKelvin.end(),
              (polarPackIceMode || marginalIceZoneMode) ? 250.0 : 288.0);
    std::fill(oceanColumns->surfaceLiquidFraction.begin(), oceanColumns->surfaceLiquidFraction.end(), 0.0);
    if (!polarPackIceMode) {
        oceanColumns->parameters.enableAtmosphere = true;
        oceanColumns->atmosphere.surfacePressurePascals = 101'325.0;
        oceanColumns->atmosphere.meanMolarMassKilogramsPerMole = 0.02897;
        oceanColumns->atmosphere.infraredOpticalDepth = 1.0;
        oceanColumns->atmosphere.effectiveBondAlbedo = 0.30;
    }
    for (std::size_t index = 0U; index < columnCount; ++index) {
        const double waterMass = grid.cellAreasSquareMeters[index] * columnWaterDepthMeters *
                                 simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
        oceanColumns->waterMassKilograms[index] = waterMass;
        if (polarPackIceMode) {
            oceanColumns->surfaceIceMassKilograms[index] = 0.02 * waterMass;
            oceanColumns->surfaceIceFraction[index] = 0.85;
        } else if (marginalIceZoneMode) {
            oceanColumns->surfaceIceMassKilograms[index] = 0.0012 * waterMass;
            oceanColumns->surfaceIceFraction[index] = 0.55;
        } else {
            oceanColumns->surfaceIceMassKilograms[index] = 0.0;
            oceanColumns->surfaceIceFraction[index] = 0.0;
        }
    }
    auto oceanSample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    oceanSample->columns = oceanColumns;
    engine::planetRun::Snapshot oceanSnapshot = baseSnapshot;
    oceanSnapshot.sample = oceanSample;

    auto baseRelief = engine::surfaceExplorer::prepareSurfaceRelief(oceanSnapshot);
    if (!baseRelief || !baseRelief->planetaryCells) {
        return false;
    }
    if (marginalIceZoneMode || coastalSurfMode) {
        auto scenarioReliefCopy = std::make_shared<engine::surfaceExplorer::SurfaceRelief>(*baseRelief);
        auto scenarioPlanetary =
            std::make_shared<engine::surfaceExplorer::PlanetarySurfaceRelief>(*baseRelief->planetaryCells);
        if (marginalIceZoneMode) {
            scenarioPlanetary->hydrosphere.cellMarginalIcePenetrationMeters.assign(columnCount, 8'000.0f);
            scenarioPlanetary->hydrosphere.cellSeaIceFlexuralBreakupFraction.assign(columnCount, 0.85f);
        }
        if (coastalSurfMode) {
            // Shallow sandy shoal with strong 4.2 m open-ocean swell so McCowan depth breaking triggers dense Koepke
            // (1984) whitecap crests alongside dark troughs for 5-pipeline render parity verification.
            scenarioPlanetary->hasSolidifiedBasaltCrust = false;
            scenarioPlanetary->hasImpactCraters = false;
            scenarioPlanetary->hydrosphere.cellOceanSignificantWaveHeightMeters.assign(columnCount, 4.2f);
            scenarioPlanetary->hydrosphere.cellOceanPeakWavePeriodSeconds.assign(columnCount, 9.0f);
            scenarioPlanetary->hydrosphere.cellOceanWindDirectionX.assign(columnCount, 0.0f);
            scenarioPlanetary->hydrosphere.cellOceanWindDirectionY.assign(columnCount, 0.0f);
            scenarioPlanetary->hydrosphere.cellOceanWindDirectionZ.assign(columnCount, 1.0f);
        }
        scenarioReliefCopy->planetaryCells = scenarioPlanetary;
        baseRelief = scenarioReliefCopy;
    }
    const double radiusMeters = oceanSnapshot.reference.meanSurfaceRadiusMeters;
    // Select mid-latitude ocean site for temperate wind waves so Roaring Forties swells are strong.
    std::size_t siteCellIndex = 0U;
    if (!polarPackIceMode) {
        double bestLatitudeDifference = 10.0;
        for (std::size_t index = 0U; index < columnCount; ++index) {
            const double difference = std::abs(std::abs(grid.cellDirections[index].coordinateY) - 0.72);
            if (difference < bestLatitudeDifference) {
                bestLatitudeDifference = difference;
                siteCellIndex = index;
            }
        }
    }
    const glm::dvec3 centerDirection{grid.cellDirections[siteCellIndex].coordinateX,
                                     grid.cellDirections[siteCellIndex].coordinateY,
                                     grid.cellDirections[siteCellIndex].coordinateZ};
    engine::surfaceFlowPatch::LocalSurfaceFlowPatch waterPatch{};
    waterPatch.enableAstronomicalForcing = false;
    engine::surfaceFlowPatch::initializeLocalSurfaceFlowPatch(
        waterPatch, oceanSnapshot, centerDirection, oceanSnapshot.sample->time.elapsedSeconds.toSimulationClock());
    if (!waterPatch.hasActiveMobileFlow ||
        waterPatch.fluidKind != engine::surfaceExplorer::SurfaceFlowFluidKind::Water || !waterPatch.snapshot) {
        return false;
    }
    auto activeSnapshot = std::make_shared<engine::surfaceExplorer::LocalSurfaceFlowSnapshot>(*waterPatch.snapshot);
    if (!polarPackIceMode) {
        activeSnapshot->sessionElapsedSeconds = 2.5;
    }
    const auto flowRelief = engine::surfaceExplorer::attachLocalSurfaceFlowSnapshot(baseRelief, activeSnapshot);
    const auto explorer = engine::surfaceExplorer::placeSurfaceExplorer(centerDirection);
    const auto crustContext =
        render::world::makeChunkMagmaCrustContext(*flowRelief, flowRelief->planetaryCells.get(), radiusMeters);

    double maximumWaveElevationDeltaMeters = 0.0;
    double minimumSampleAlbedoLuminance = 10.0;
    double maximumSampleAlbedoLuminance = 0.0;
    const int probeCount = coastalSurfMode ? 24 : 8;
    for (int probeIndex = 0; probeIndex < probeCount; ++probeIndex) {
        const glm::dvec2 chartMeters =
            coastalSurfMode ? glm::dvec2{static_cast<double>((probeIndex % 6) - 3) * 14.0,
                                         static_cast<double>((probeIndex / 6) - 2) * 14.0}
                            : glm::dvec2{static_cast<double>(probeIndex) * 7.5, static_cast<double>(probeIndex) * 3.0};
        const glm::dvec3 direction = render::world::computeSurfaceChartDirection(explorer, chartMeters, radiusMeters);
        std::uint32_t hintRelief = engine::surfaceExplorer::invalidDelaunayTriangleHint;
        double reliefElevation = 0.0;
        const auto reliefSample =
            engine::surfaceExplorer::sampleSurfaceReliefWithHint(*flowRelief, direction, hintRelief, &reliefElevation);
        const double sampleLuminance = 0.2126 * reliefSample.matteAlbedoRgb.r + 0.7152 * reliefSample.matteAlbedoRgb.g +
                                       0.0722 * reliefSample.matteAlbedoRgb.b;
        minimumSampleAlbedoLuminance = std::min(minimumSampleAlbedoLuminance, sampleLuminance);
        maximumSampleAlbedoLuminance = std::max(maximumSampleAlbedoLuminance, sampleLuminance);

        std::uint32_t hintChunk = engine::surfaceExplorer::invalidDelaunayTriangleHint;
        bool unusedMagmaCrust = false;
        const auto chunkSample = render::world::sampleStaticPlanetaryDualStageWithMagmaCrust(
            *flowRelief, *flowRelief->planetaryCells, direction, hintChunk,
            engine::surfaceExplorer::PlanetaryCascadeEvaluationMode::StageCOnly, false, true, crustContext, 0.25, true,
            unusedMagmaCrust);

        std::uint32_t hintBase = engine::surfaceExplorer::invalidDelaunayTriangleHint;
        double baseElevation = 0.0;
        const auto basePlanetarySample = engine::surfaceExplorer::samplePlanetarySurfaceWithHint(
            *flowRelief->planetaryCells, direction, hintBase, &baseElevation);
        std::uint32_t hintCornerBase = engine::surfaceExplorer::invalidDelaunayTriangleHint;
        double cornerBaseElevation = 0.0;
        const auto cornerPlanetarySample = engine::surfaceExplorer::samplePlanetarySurfaceWithHint(
            *flowRelief->planetaryCells, direction, hintCornerBase, &cornerBaseElevation, nullptr, nullptr, true);
        maximumWaveElevationDeltaMeters =
            std::max(maximumWaveElevationDeltaMeters, std::abs(reliefElevation - baseElevation));
        bool hasAnyBlended = false;
        auto cellTemplate = render::world::buildDynamicFlowCellTemplate(
            *activeSnapshot, direction, baseElevation, basePlanetarySample.surfaceTemperatureKelvin,
            basePlanetarySample.matteAlbedoRgb, hasAnyBlended);
        cellTemplate.oceanSurfaceDecomposition = basePlanetarySample.oceanSurfaceDecomposition;
        auto cornerTemplate = render::world::buildDynamicFlowCellTemplate(
            *activeSnapshot, direction, cornerBaseElevation, cornerPlanetarySample.surfaceTemperatureKelvin,
            cornerPlanetarySample.matteAlbedoRgb, hasAnyBlended);
        cornerTemplate.oceanSurfaceDecomposition = cornerPlanetarySample.oceanSurfaceDecomposition;
        render::world::PackedAlbedoCache albedoCache{};
        const render::world::SampledSurfaceCell baseCell{
            .column = basePlanetarySample.column,
            .surfaceTemperatureKelvin = basePlanetarySample.surfaceTemperatureKelvin,
            .matteAlbedoRgb = basePlanetarySample.matteAlbedoRgb,
        };
        const auto dynamicCell =
            render::world::evaluateDynamicFlowCell(*activeSnapshot, cellTemplate, baseCell, albedoCache);
        const float dynamicCornerElevation =
            render::world::evaluateDynamicFlowCornerElevationMeters(*activeSnapshot, cornerTemplate);

        std::uint32_t hintClipmap = engine::surfaceExplorer::invalidDelaunayTriangleHint;
        std::uint16_t clipmapHalfs[4]{};
        std::uint8_t clipmapAlbedo[4]{};
        render::world::sampleSurfaceClipmapTexel(flowRelief.get(), flowRelief->planetaryCells.get(),
                                                 activeSnapshot.get(), true, explorer, radiusMeters, chartMeters, 0.0,
                                                 hintClipmap, clipmapHalfs, clipmapAlbedo);
        const auto decodeChannel = [](std::uint8_t byte) noexcept {
            const float normalized = static_cast<float>(byte) / 255.0f;
            return normalized * normalized;
        };
        const glm::vec3 decodedClipmapAlbedo{decodeChannel(clipmapAlbedo[0]), decodeChannel(clipmapAlbedo[1]),
                                             decodeChannel(clipmapAlbedo[2])};

        if (std::abs(chunkSample.primaryElevationMeters - reliefElevation) > 1.0e-5 ||
            glm::length(chunkSample.primary.matteAlbedoRgb - reliefSample.matteAlbedoRgb) > 1.0e-4f ||
            dynamicCell.column.topLayer != reliefSample.column.topLayer ||
            glm::length(dynamicCell.matteAlbedoRgb - reliefSample.matteAlbedoRgb) > 1.0e-4f ||
            std::abs(static_cast<double>(dynamicCornerElevation) - reliefElevation) > 1.0e-3 ||
            glm::length(decodedClipmapAlbedo - reliefSample.matteAlbedoRgb) > 0.03f) {
            std::fprintf(stderr,
                         "[FAIL] PlanetSurfaceTests: Water render parity mismatch (scenario=%d probe=%d relief=%.5f "
                         "chunk=%.5f dynCorner=%.5f)\n",
                         static_cast<int>(scenario), probeIndex, reliefElevation, chunkSample.primaryElevationMeters,
                         static_cast<double>(dynamicCornerElevation));
            return false;
        }
    }
    if (scenario == WaterParityScenario::WindyOpenOcean) {
        // Verify cached dynamic continuous heightfield chunks never emit unpacked 0.0f (pitch-black) vertex albedo on
        // dry coastal vertices inside the 192 m Water patch disk.
        auto dryCoastalSnapshot = std::make_shared<engine::surfaceExplorer::LocalSurfaceFlowSnapshot>(*activeSnapshot);
        std::fill(dryCoastalSnapshot->mobileDepthMeters.begin(), dryCoastalSnapshot->mobileDepthMeters.end(), 0.0f);
        std::fill(dryCoastalSnapshot->initialWaterMask.begin(), dryCoastalSnapshot->initialWaterMask.end(), 0U);
        render::world::CachedDynamicChunkBase heightfieldBase{};
        heightfieldBase.chunk = glm::vec4{0.0f, 0.0f, 8.0f, 0.0f};
        heightfieldBase.isContinuousHeightfield = true;
        render::world::buildDynamicContinuousHeightfieldBase(heightfieldBase, heightfieldBase.chunk,
                                                             *flowRelief->planetaryCells, *dryCoastalSnapshot, explorer,
                                                             radiusMeters);
        render::world::CachedSurfaceChunkGeometry bakedHeightfield{};
        render::world::bakeDynamicContinuousHeightfieldFromBase(bakedHeightfield, heightfieldBase, *dryCoastalSnapshot);
        const std::size_t albedoStartWord =
            2U + render::world::heightfieldPaddedElevationWords + render::world::heightfieldVertexAttributeWords;
        bool anyZeroPackedAlbedo = false;
        for (std::size_t wordOffset = 0U; wordOffset < render::world::heightfieldVertexAttributeWords; ++wordOffset) {
            const glm::vec4 word = bakedHeightfield.heightfieldRoofWords[albedoStartWord + wordOffset];
            const std::size_t validChannels =
                std::min<std::size_t>(4U, render::world::continuousHeightfieldVertexCount - wordOffset * 4U);
            for (std::size_t channel = 0U; channel < validChannels; ++channel) {
                if (word[static_cast<glm::length_t>(channel)] == 0.0f) {
                    anyZeroPackedAlbedo = true;
                }
            }
        }
        if (anyZeroPackedAlbedo) {
            std::fprintf(stderr,
                         "[FAIL] PlanetSurfaceTests: dry coastal dynamic heightfield emitted unpacked 0.0f albedo\n");
            return false;
        }
    }
    if (scenario == WaterParityScenario::WindyOpenOcean && !(maximumWaveElevationDeltaMeters > 0.25)) {
        std::fprintf(stderr,
                     "[FAIL] PlanetSurfaceTests: windy open-ocean render parity had negligible wind waves (%.5f m)\n",
                     maximumWaveElevationDeltaMeters);
        return false;
    }
    if (marginalIceZoneMode && !(maximumWaveElevationDeltaMeters > 0.05)) {
        std::fprintf(stderr, "[FAIL] PlanetSurfaceTests: MIZ render parity had negligible wave heave (%.5f m)\n",
                     maximumWaveElevationDeltaMeters);
        return false;
    }
    if (coastalSurfMode && !(maximumSampleAlbedoLuminance > minimumSampleAlbedoLuminance + 0.08)) {
        std::fprintf(stderr,
                     "[FAIL] PlanetSurfaceTests: coastal surf render parity showed negligible whitecap contrast "
                     "(minimumLuminance=%.4f maximumLuminance=%.4f)\n",
                     minimumSampleAlbedoLuminance, maximumSampleAlbedoLuminance);
        return false;
    }
    return true;
}

} // namespace

bool verifyPlanetSurface(render::device::GraphicsDevice&) {
    if (!verifyWaterFlowRenderParity(WaterParityScenario::PolarPackIce) ||
        !verifyWaterFlowRenderParity(WaterParityScenario::WindyOpenOcean) ||
        !verifyWaterFlowRenderParity(WaterParityScenario::MarginalIceZone) ||
        !verifyWaterFlowRenderParity(WaterParityScenario::CoastalSurfBreaking)) {
        return false;
    }
    render::device::GraphicsDevice headless;
    if (!headless.initialize(nullptr)) {
        std::fprintf(stderr, "[planet-surface-test] Headless GPU init failed.\n");
        return false;
    }

    bool passed = false;
    {
        ui::DiagnosticHud desktop;
        if (!desktop.initialize(headless, 640, 360, 1.0f, false, false)) {
            headless.shutdown();
            return false;
        }

        DesktopScene scene;
        desktop.bindPlanet(scene.planet);
        engine::planetRun::Configuration configuration{};
        configuration.seed = 42U;
        configuration.surfaceRefinements = 2U;
        configuration.stepCount = 4568U;
        // Evaluate matte sunlit vs dark-side vs flashlight illumination on cooled post-condensation solid crust
        // (10 Myr); Year-0 starts as a globally molten magma ocean and 1 Myr still sits beneath 171 bar supercritical
        // steam immediately after the ~634 kyr magma-ocean lock-up (Lebrun et al. 2013).
        configuration.targetStep = 10U;
        configuration.mixingAmplitude = 0.05;
        if (!scene.planet.start(configuration) || !waitPlanetReady(scene.planet)) {
            scene.releaseRenderResources();
            return false;
        }

        PresentedFrame frame;
        const auto renderFrame = [&](const char* label) -> PresentedFrame::Surface {
            if (drawDesktop(headless, desktop, &frame, &scene) != DesktopFrameResult::Complete) {
                std::fprintf(stderr, "[planet-surface-test] drawDesktop failed for %s.\n", label);
                return PresentedFrame::Surface{nullptr, SDL_DestroySurface};
            }
            return frame.download();
        };

        // 1. Land on sunlit surface with daylight ON by default and verify matte terrain + WorkQueue determinism.
        passed = scene.planet.view().daylight;
        const auto preparedOrbital = scene.planet.prepare();
        std::optional<core::Vector3Double> sunlitSite{};
        if (preparedOrbital) {
            const auto sunDirection = (*preparedOrbital)->spaceSky.sunDirectionAndIrradianceScale;
            sunlitSite = core::Vector3Double{sunDirection.x, sunDirection.y, sunDirection.z};
        }
        passed &= scene.planet.enterLocalSurface(sunlitSite, true, 120.0, 0.45, -0.20).has_value();
        passed &= verifyWorkQueueBatchDeterminism(scene.planet);
        const auto renderStart = std::chrono::steady_clock::now();
        const auto landed = renderFrame("surface-landing");
        const double landedMs =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - renderStart).count();
        passed &= scene.planet.setDaylight(false).has_value();
        const auto landedNoDaylight = renderFrame("surface-landing-no-daylight");
        passed &= scene.planet.setDaylight(true).has_value();
        if (landed != nullptr && landedNoDaylight != nullptr) {
            const double groundLuminance = sampleMeanLuminance(*landed, 160, 210, 320, 120);
            const double groundNoDaylightLuminance = sampleMeanLuminance(*landedNoDaylight, 160, 210, 320, 120);
            const std::size_t visibleChunks = scene.planet.surfaceVisibleChunkCount();
            std::printf("[planet-surface-test] landed %.1fms groundLum=%.2f noDaylightLum=%.2f visibleChunks=%zu "
                        "mixed=%u walls=%u\n",
                        landedMs, groundLuminance, groundNoDaylightLuminance, visibleChunks,
                        scene.planet.surfaceMixedChunkCount(), scene.planet.surfaceWallCount());
            passed &= (visibleChunks > 20U) && (groundLuminance > 15.0) &&
                      (groundLuminance > groundNoDaylightLuminance + 8.0);
        } else {
            passed = false;
        }

        // 2. Fly >30 km laterally at elevated level flight (triggering multiple chart switches & chunk loads).
        passed &= scene.planet.setSurfaceOrientation(0.45, 0.0).has_value();
        engine::surfaceExplorer::SurfaceMotion flight{};
        flight.forward = 1.0;
        flight.vertical = 0.5;
        flight.accelerated = true;
        passed &= scene.planet.setSurfaceCruiseSpeed(800.0).has_value();
        const auto flightStart = std::chrono::steady_clock::now();
        passed &= scene.planet.stepSurfaceMotion(flight, 6.0).has_value();
        const double flightMs =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - flightStart).count();
        passed &= scene.planet.setSurfaceOrientation(0.45, -0.18).has_value();
        const auto farRenderStart = std::chrono::steady_clock::now();
        const auto farFlight = renderFrame("surface-far-flight");
        const double farRenderMs =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - farRenderStart).count();
        if (farFlight != nullptr) {
            const double farGroundLuminance = sampleMeanLuminance(*farFlight, 160, 210, 320, 120);
            const std::size_t farChunks = scene.planet.surfaceVisibleChunkCount();
            std::printf("[planet-surface-test] farFlight step=%.1fms render=%.1fms alt=%.1fm groundLum=%.2f "
                        "visibleChunks=%zu\n",
                        flightMs, farRenderMs, scene.planet.surfaceState().explorer.altitudeMeters, farGroundLuminance,
                        farChunks);
            passed &= (scene.planet.surfaceState().explorer.altitudeMeters > 500.0) && (farChunks > 20U) &&
                      (farGroundLuminance > 10.0);
        } else {
            passed = false;
        }

        // 3. Verify flashlight illuminates dark matte terrain (Off vs Searchlight).
        const auto snapshot = scene.planet.read().snapshot;
        const auto& grid = *snapshot->surfaceGrid();
        core::Vector3Double darkSite = grid.cellDirections.front();
        double lowestTemperature = 1.0e9;
        for (std::uint32_t column = 0U; column < grid.totalCellCount; ++column) {
            const double temperature = snapshot->surfaceSkinTemperatureKelvin(column);
            if (temperature < lowestTemperature) {
                lowestTemperature = temperature;
                darkSite = grid.cellDirections[column];
            }
        }
        passed &= scene.planet.enterLocalSurface(darkSite, false, 0.0, 0.0, -0.35).has_value();
        passed &= scene.planet.setSurfaceFlashlightMode(render::world::SurfaceFlashlightMode::Off).has_value();
        const auto darkOff = renderFrame("flashlight-off");
        passed &= scene.planet.setSurfaceFlashlightMode(render::world::SurfaceFlashlightMode::Searchlight).has_value();
        const auto darkOn = renderFrame("flashlight-searchlight");
        if (darkOff != nullptr && darkOn != nullptr) {
            const double flashlightOffLuminance = sampleMeanLuminance(*darkOff, 220, 200, 200, 120);
            const double flashlightSearchlightLuminance = sampleMeanLuminance(*darkOn, 220, 200, 200, 120);
            std::printf("[planet-surface-test] flashlight offLum=%.2f searchlightLum=%.2f\n", flashlightOffLuminance,
                        flashlightSearchlightLuminance);
            passed &= (flashlightSearchlightLuminance > flashlightOffLuminance + 10.0);
        } else {
            passed = false;
        }

        // 4. Toggle 2:1 surface flat map (with player marker) and return cleanly to orbit.
        passed &= scene.planet.setSurfaceFlatMap(true).has_value();
        const auto surfaceMap = renderFrame("surface-flat-map");
        passed &= (surfaceMap != nullptr);
        passed &= scene.planet.leaveLocalSurface().has_value() && !scene.planet.surfaceActive();
        const auto backToOrbit = renderFrame("return-orbit");
        passed &= (backToOrbit != nullptr);

        scene.releaseRenderResources();
    }
    headless.shutdown();
    return passed;
}

} // namespace derivean::application::test
