// Cohesive headless Metal planet-surface and translucent water contract suite (1359 lines): verifies WorkQueue chunk
// batch determinism, 5-pipeline water/sea-ice/coastal-surf render parity, Pass 2 translucent water geometry and 3D
// water voxel shoreline/pool contracts, landing daylight contrast, elevated chart-switch flight, flashlight, and map.
#include "GpuContractTests.hpp"

#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "planet-surface/fn/SelectVisibleSurfaceChunks.hpp"
#include "planet-surface/schema/SurfaceFlashlightMode.hpp"
#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/BuildRegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/fn/PackWaterSurfaceAttributes.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/BakePlanetarySurfaceChunk.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/BuildVoxelWaterChunkGeometry.hpp"
#include "surface-chunk-cache/fn/EvaluateChunkMagmaCrust.hpp"
#include "surface-chunk-cache/fn/EvaluateDynamicFlowChunk.hpp"
#include "surface-chunk-cache/fn/EvaluateDynamicHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
#include "surface-chunk-cache/fn/SampleDynamicFlowCell.hpp"
#include "surface-clipmap/fn/SampleClipmapTexel.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/StepLocalSurfaceFlowPatch.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "ui/DesktopUiTestHelpers.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <bit>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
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
    if (!polarPackIceMode) {
        if (marginalIceZoneMode) {
            waterPatch.oceanWaveForcing.marginalIcePenetrationMeters = 8'000.0;
        }
        if (coastalSurfMode) {
            waterPatch.oceanWaveForcing.significantWaveHeightMeters = 4.2;
            waterPatch.oceanWaveForcing.peakWavePeriodSeconds = 9.0;
            waterPatch.oceanWaveForcing.dominantWaveDirectionUnit = {0.0, 0.0, 1.0};
            waterPatch.oceanWaveForcing.valid = true;
        }
        const auto baseClock = oceanSnapshot.sample->time.elapsedSeconds.toSimulationClock();
        for (int stepIndex = 0; stepIndex < 16; ++stepIndex) {
            const auto stepResult = engine::surfaceFlowPatch::stepLocalSurfaceFlowPatch(
                waterPatch, baseClock, 1.0, nullptr, &workQueue, nullptr, 0U, stepIndex == 15);
            if (!stepResult) {
                std::fprintf(stderr, "[FAIL] PlanetSurfaceTests: stepLocalSurfaceFlowPatch failed (%s)\n",
                             stepResult.error().c_str());
                return false;
            }
        }
    }
    const auto activeSnapshot = waterPatch.snapshot;
    if (!activeSnapshot) {
        return false;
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

bool verifyTranslucentWaterPassGeometryContract() {
    // 1. Exhaustive safe-float water attribute packing check (bit 29 = 1, bits 30..31 = 0, exponent in [64, 127],
    //    exact round-trip of foam, presence, shorelineContactOcclusion, localWaveExposure, and sqrt optical depth).
    for (std::uint32_t foamStep = 0U; foamStep <= 255U; foamStep += 51U) {
        const float foam = static_cast<float>(foamStep) / 255.0f;
        for (std::uint32_t presenceStep = 0U; presenceStep <= 15U; presenceStep += 3U) {
            const float presence = static_cast<float>(presenceStep) / 15.0f;
            for (std::uint32_t occlusionStep = 0U; occlusionStep <= 31U; occlusionStep += 6U) {
                const float occlusion = static_cast<float>(occlusionStep) / 31.0f;
                for (std::uint32_t exposureStep = 0U; exposureStep <= 63U; exposureStep += 9U) {
                    const float exposure = static_cast<float>(exposureStep) / 63.0f;
                    for (std::uint32_t depthStep = 0U; depthStep <= 63U; depthStep += 9U) {
                        const float normalizedDepth = static_cast<float>(depthStep) / 63.0f;
                        const float depthMeters = normalizedDepth * normalizedDepth *
                                                  render::world::maximumWaterSurfaceAttributeOpticalDepthMeters;
                        const float packed = render::world::packWaterSurfaceAttributesToSafeFloat(
                            foam, presence, occlusion, exposure, depthMeters);
                        const std::uint32_t bits = std::bit_cast<std::uint32_t>(packed);
                        const std::uint32_t biasedExponent = (bits >> 23U) & 0xFFU;
                        if (!std::isfinite(packed) || !std::isnormal(packed) || !(packed > 0.0f) ||
                            (bits & 0xE0000000U) != 0x20000000U || biasedExponent < 64U || biasedExponent > 127U ||
                            std::abs(render::world::unpackWaterSurfaceBreakingFoam(packed) - foam) > 1.0e-5f ||
                            std::abs(render::world::unpackWaterSurfacePresenceWeight(packed) - presence) > 1.0e-5f ||
                            std::abs(render::world::unpackWaterSurfaceShorelineContactOcclusion(packed) - occlusion) >
                                1.0e-5f ||
                            std::abs(render::world::unpackWaterSurfaceLocalWaveExposure(packed) - exposure) > 1.0e-5f ||
                            std::abs(render::world::unpackWaterSurfaceOpticalDepthHintMeters(packed) - depthMeters) >
                                1.0e-3f) {
                            std::fprintf(stderr,
                                         "[FAIL] PlanetSurfaceTests: PackWaterSurfaceAttributes bit-safety/round-trip "
                                         "failed (bits=0x%08x exp=%u)\n",
                                         bits, biasedExponent);
                            return false;
                        }
                    }
                }
            }
        }
    }
    const float nonFinitePacked = render::world::packWaterSurfaceAttributesToSafeFloat(
        std::numeric_limits<float>::quiet_NaN(), std::numeric_limits<float>::infinity(), -5.0f, 3.0f, 9999.0f);
    if (!std::isfinite(nonFinitePacked) || !std::isnormal(nonFinitePacked) || !(nonFinitePacked > 0.0f) ||
        render::world::unpackWaterSurfaceBreakingFoam(nonFinitePacked) != 0.0f ||
        render::world::unpackWaterSurfacePresenceWeight(nonFinitePacked) != 0.0f ||
        render::world::unpackWaterSurfaceShorelineContactOcclusion(nonFinitePacked) != 0.0f ||
        std::abs(render::world::unpackWaterSurfaceLocalWaveExposure(nonFinitePacked) - 1.0f) > 1.0e-5f ||
        std::abs(render::world::unpackWaterSurfaceOpticalDepthHintMeters(nonFinitePacked) -
                 render::world::maximumWaterSurfaceAttributeOpticalDepthMeters) > 1.0e-3f) {
        std::fprintf(stderr, "[FAIL] PlanetSurfaceTests: PackWaterSurfaceAttributes edge clamp failed\n");
        return false;
    }

    // 2. Real 3D submerged sea-ice keel on deep 2.7 km polar ocean (floorLayer < ceilingLayer < topLayer, keel wall
    //    height <= draft + freeboard + 1 voxel, seabed clamped to -64 m, never 2.7 km walls!) + open-water seabed +
    //    grounded shallow ice + untouched dry cell.
    const render::world::SampledSurfaceCell dryOriginalCell{
        .column = engine::surfaceExplorer::makeSurfaceVoxelColumn(5.0),
        .surfaceTemperatureKelvin = 285.0f,
        .matteAlbedoRgb = glm::vec3{0.22f, 0.19f, 0.16f},
        .packedMatteAlbedo = render::world::packSurfaceMatteAlbedoToSafeFloat(glm::vec3{0.22f, 0.19f, 0.16f}),
    };
    const render::world::TranslucentWaterSample dryWaterSample{.hasWater = false, .hasNearbyWaterSurface = false};
    const render::world::SampledSurfaceCell resolvedDry =
        render::world::resolveOpaquePassSolidCellForTranslucentWater(dryOriginalCell, 5.0, dryWaterSample, true);
    if (resolvedDry.column != dryOriginalCell.column || resolvedDry.matteAlbedoRgb != dryOriginalCell.matteAlbedoRgb) {
        std::fprintf(stderr, "[FAIL] PlanetSurfaceTests: dry cell was mutated by opaque water resolver\n");
        return false;
    }

    constexpr double deepPolarBedMeters = -2700.0;
    constexpr double polarFreeboardMeters = 0.22;
    constexpr double polarDraftMeters = 1.78;
    const render::world::TranslucentWaterSample deepPolarIceSample{
        .solidBedElevationMeters = deepPolarBedMeters,
        .liquidWaterElevationMeters = 0.0,
        .waterDepthMeters = 2700.0,
        .seaIceFreeboardDeltaMeters = polarFreeboardMeters,
        .seaIceDraftMeters = polarDraftMeters,
        .effectiveSeaIceBlend = 1.0f,
        .waterTemperatureKelvin = 260.0f,
        .dryBedAlbedoRgb = glm::vec3{0.10f, 0.09f, 0.08f},
        .seaIceSurfaceAlbedoRgb = glm::vec3{0.58f, 0.64f, 0.70f},
        .hasWater = true,
        .hasNearbyWaterSurface = true,
    };
    const render::world::SampledSurfaceCell iceOriginalCell{
        .column = engine::surfaceExplorer::makeSurfaceVoxelColumn(polarFreeboardMeters),
        .surfaceTemperatureKelvin = 260.0f,
        .matteAlbedoRgb = glm::vec3{0.58f, 0.64f, 0.70f},
    };
    double iceOpaqueElevationMeters = 0.0;
    const render::world::SampledSurfaceCell resolvedPolarIce =
        render::world::resolveOpaquePassSolidCellForTranslucentWater(
            iceOriginalCell, polarFreeboardMeters, deepPolarIceSample, true, &iceOpaqueElevationMeters);
    const render::world::TranslucentWaterSample deepOpenWaterSample{
        .solidBedElevationMeters = deepPolarBedMeters,
        .liquidWaterElevationMeters = 0.0,
        .waterDepthMeters = 2700.0,
        .effectiveSeaIceBlend = 0.0f,
        .waterTemperatureKelvin = 271.5f,
        .seabedWetnessFraction = 1.0f,
        .dryBedAlbedoRgb = glm::vec3{0.10f, 0.09f, 0.08f},
        .hasWater = true,
        .hasNearbyWaterSurface = true,
    };
    double openWaterOpaqueElevationMeters = 0.0;
    const render::world::SampledSurfaceCell resolvedOpenWater =
        render::world::resolveOpaquePassSolidCellForTranslucentWater(iceOriginalCell, 0.0, deepOpenWaterSample, true,
                                                                     &openWaterOpaqueElevationMeters);
    double exposedKeelWallHeightMeters = 0.0;
    int exposedKeelSpanCount = 0;
    engine::surfaceExplorer::forEachExposedSurfaceWall(
        resolvedPolarIce.column, resolvedOpenWater.column, [&](std::int32_t bottomLayer, std::int32_t topLayer) {
            ++exposedKeelSpanCount;
            exposedKeelWallHeightMeters +=
                static_cast<double>(topLayer - bottomLayer) * engine::surfaceExplorer::surfaceVoxelHeightMeters;
        });
    if (!engine::surfaceExplorer::hasSurfaceGap(resolvedPolarIce.column) ||
        !(resolvedPolarIce.column.floorLayer < resolvedPolarIce.column.ceilingLayer &&
          resolvedPolarIce.column.ceilingLayer < resolvedPolarIce.column.topLayer) ||
        std::abs(openWaterOpaqueElevationMeters - (-64.0)) > 1.0e-9 || exposedKeelSpanCount != 1 ||
        exposedKeelWallHeightMeters >
            (polarDraftMeters + polarFreeboardMeters + engine::surfaceExplorer::surfaceVoxelHeightMeters + 1.0e-6) ||
        render::world::unpackSurfaceLiquidWaterFractionFromSafeFloat(resolvedPolarIce.packedMatteAlbedo) != 0.0f ||
        render::world::isPackedSurfaceContinuousLiquidWaterMesh(resolvedPolarIce.packedMatteAlbedo) ||
        render::world::unpackSurfaceLiquidWaterFractionFromSafeFloat(resolvedOpenWater.packedMatteAlbedo) != 0.0f ||
        render::world::isPackedSurfaceContinuousLiquidWaterMesh(resolvedOpenWater.packedMatteAlbedo) ||
        glm::length(resolvedOpenWater.matteAlbedoRgb - render::world::deepOceanAbyssalScatterRgb) > 1.0e-5f) {
        std::fprintf(stderr,
                     "[FAIL] PlanetSurfaceTests: floating sea-ice keel / deep seabed clamp check failed "
                     "(floor=%d ceiling=%d top=%d spans=%d wallHeight=%.3f m seabedElev=%.2f m)\n",
                     resolvedPolarIce.column.floorLayer, resolvedPolarIce.column.ceilingLayer,
                     resolvedPolarIce.column.topLayer, exposedKeelSpanCount, exposedKeelWallHeightMeters,
                     openWaterOpaqueElevationMeters);
        return false;
    }

    // 3. bakeWaterSurfaceChunkWords: 0 words on dry/magma chunks; exact 165 words on wet chunks with zero freeboard
    //    or rock-cliff contamination and exact 1-ring shoreline waterPresenceWeight.
    std::vector<glm::vec4> waterWords;
    render::world::TranslucentWaterChunkGrid dryGrid{};
    render::world::bakeWaterSurfaceChunkWords(waterWords, glm::vec4{0.0f, 0.0f, 4.0f, 0.0f}, dryGrid);
    if (!waterWords.empty()) {
        std::fprintf(stderr, "[FAIL] PlanetSurfaceTests: dry water grid emitted non-empty waterSurfaceWords\n");
        return false;
    }

    render::world::TranslucentWaterChunkGrid coastalIceGrid{};
    for (std::size_t paddedRow = 0U; paddedRow < render::world::heightfieldPaddedVerticesPerSide; ++paddedRow) {
        for (std::size_t paddedColumn = 0U; paddedColumn < render::world::heightfieldPaddedVerticesPerSide;
             ++paddedColumn) {
            render::world::TranslucentWaterSample sample{};
            if (paddedColumn <= 6U) {
                sample = deepPolarIceSample;
                sample.liquidWaterElevationMeters = 1.25;
                sample.waterTemperatureKelvin = 265.0f;
            } else if (paddedColumn <= 9U) {
                sample.hasWater = false;
                sample.hasNearbyWaterSurface = true;
                sample.liquidWaterElevationMeters = 1.25;
                sample.solidBedElevationMeters = 15.0;
                sample.waterTemperatureKelvin = 305.0f;
            } else {
                sample.hasWater = false;
                sample.hasNearbyWaterSurface = false;
                sample.liquidWaterElevationMeters = 40.0;
                sample.solidBedElevationMeters = 40.0;
                sample.waterTemperatureKelvin = 310.0f;
            }
            render::world::recordTranslucentWaterGridSample(coastalIceGrid, paddedRow, paddedColumn, sample);
        }
    }
    const glm::vec4 coastalChunk{16.0f, 32.0f, 32.0f, 3.0f};
    render::world::bakeWaterSurfaceChunkWords(waterWords, coastalChunk, coastalIceGrid);
    if (waterWords.size() != render::world::waterSurfaceChunkDrawWords || waterWords[0U] != coastalChunk) {
        std::fprintf(stderr, "[FAIL] PlanetSurfaceTests: wet chunk emitted %zu water words (expected %zu)\n",
                     waterWords.size(), render::world::waterSurfaceChunkDrawWords);
        return false;
    }
    const auto readPackedWordScalar = [&](std::size_t baseWord, std::size_t scalarIndex) noexcept {
        return waterWords[baseWord + scalarIndex / 4U][static_cast<glm::length_t>(scalarIndex % 4U)];
    };
    for (std::size_t paddedIndex = 0U; paddedIndex < render::world::TranslucentWaterChunkGrid::paddedCornerCount;
         ++paddedIndex) {
        const float waterElevationMeters = readPackedWordScalar(1U, paddedIndex);
        if (std::abs(waterElevationMeters - 1.25f) > 1.0e-5f) {
            std::fprintf(stderr,
                         "[FAIL] PlanetSurfaceTests: Pass 2 water elevation contaminated by freeboard/cliff "
                         "(index=%zu elevation=%.4f expected=1.2500)\n",
                         paddedIndex, waterElevationMeters);
            return false;
        }
    }
    const std::size_t attributeBaseWord = 1U + render::world::heightfieldPaddedElevationWords;
    const float wetAttribute =
        readPackedWordScalar(attributeBaseWord, 5U * render::world::heightfieldVerticesPerSide + 4U);
    const float oneRingDryAttribute =
        readPackedWordScalar(attributeBaseWord, 5U * render::world::heightfieldVerticesPerSide + 6U);
    const float farInlandDryAttribute =
        readPackedWordScalar(attributeBaseWord, 5U * render::world::heightfieldVerticesPerSide + 12U);
    if (render::world::unpackWaterSurfacePresenceWeight(wetAttribute) < 0.99f ||
        render::world::unpackWaterSurfacePresenceWeight(oneRingDryAttribute) < 0.99f ||
        render::world::unpackWaterSurfacePresenceWeight(farInlandDryAttribute) > 0.01f ||
        std::abs(render::world::unpackWaterSurfaceOpticalDepthHintMeters(wetAttribute) -
                 render::world::maximumWaterSurfaceAttributeOpticalDepthMeters) > 1.0e-3f ||
        render::world::unpackWaterSurfaceOpticalDepthHintMeters(oneRingDryAttribute) > 1.0e-4f) {
        std::fprintf(stderr,
                     "[FAIL] PlanetSurfaceTests: shoreline 1-ring waterPresenceWeight/depth mismatch "
                     "(wet=%.2f oneRing=%.2f inland=%.2f)\n",
                     render::world::unpackWaterSurfacePresenceWeight(wetAttribute),
                     render::world::unpackWaterSurfacePresenceWeight(oneRingDryAttribute),
                     render::world::unpackWaterSurfacePresenceWeight(farInlandDryAttribute));
        return false;
    }

    // 4. End-to-end static chunk size cutoff (<= 32 m emits 165 waterSurfaceWords with zero sea-ice freeboard
    //    contamination; 64 m emits 0) + Magma dynamic chunk stays untouched (0 waterSurfaceWords).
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
    auto polarColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*baseSnapshot.sample->columns);
    polarColumns->revision += 99U;
    const auto& grid = *polarColumns->grid;
    const std::size_t columnCount = polarColumns->columnCount();
    std::fill(polarColumns->elevationMeters.begin(), polarColumns->elevationMeters.end(), -2700.0);
    std::fill(polarColumns->surfaceTemperatureKelvin.begin(), polarColumns->surfaceTemperatureKelvin.end(), 255.0);
    std::fill(polarColumns->crustTemperatureKelvin.begin(), polarColumns->crustTemperatureKelvin.end(), 255.0);
    std::fill(polarColumns->surfaceLiquidFraction.begin(), polarColumns->surfaceLiquidFraction.end(), 0.0);
    for (std::size_t index = 0U; index < columnCount; ++index) {
        const double waterMass = grid.cellAreasSquareMeters[index] * 2700.0 *
                                 simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
        polarColumns->waterMassKilograms[index] = waterMass;
        polarColumns->surfaceIceMassKilograms[index] = 0.001 * waterMass;
        polarColumns->surfaceIceFraction[index] = 0.65;
    }
    auto polarSample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    polarSample->columns = polarColumns;
    engine::planetRun::Snapshot polarSnapshot = baseSnapshot;
    polarSnapshot.sample = polarSample;
    const auto polarRelief = engine::surfaceExplorer::prepareSurfaceRelief(polarSnapshot);
    if (!polarRelief || !polarRelief->planetaryCells) {
        return false;
    }
    const glm::dvec3 siteDirection{grid.cellDirections[0U].coordinateX, grid.cellDirections[0U].coordinateY,
                                   grid.cellDirections[0U].coordinateZ};
    const auto explorer = engine::surfaceExplorer::placeSurfaceExplorer(siteDirection);
    const double radiusMeters = polarSnapshot.reference.meanSurfaceRadiusMeters;

    const auto bakeChunkOfSize = [&](const engine::surfaceExplorer::SurfaceRelief& targetRelief, float edgeMeters,
                                     unsigned edgeFlags = 0U) {
        const glm::vec4 chunk{0.0f, 0.0f, edgeMeters, static_cast<float>(edgeFlags)};
        const auto sampling = render::world::planSurfaceChunkSampling(chunk, targetRelief, *targetRelief.planetaryCells,
                                                                      explorer, radiusMeters, true);
        render::world::CachedSurfaceChunkGeometry baked{};
        render::world::bakePlanetarySurfaceChunk(baked, sampling, targetRelief, *targetRelief.planetaryCells, explorer,
                                                 radiusMeters, true);
        return baked;
    };
    const auto fineChunkFourMeters = bakeChunkOfSize(*polarRelief, 4.0f);
    const auto midPolarChunkThirtyTwoMeters = bakeChunkOfSize(*polarRelief, 32.0f);
    const auto farChunkSixtyFourMeters = bakeChunkOfSize(*polarRelief, 64.0f);

    // 4 m polar sea-ice chunks emit 220-word 3D water voxel roof records at 0.0 m (0 waterSurfaceWords) whenever
    // open leads exist (and 0 words when 100% covered by a solid sea-ice floe); 8-32 m polar sea-ice heightfields
    // stay on combined Pass 1.
    render::world::CachedSurfaceChunkGeometry polarLeadFourMeters = fineChunkFourMeters;
    for (int tileRow = 0; tileRow < 6 && polarLeadFourMeters.waterVoxelRoofWords.empty(); ++tileRow) {
        for (int tileColumn = 0; tileColumn < 6 && polarLeadFourMeters.waterVoxelRoofWords.empty(); ++tileColumn) {
            const glm::vec4 probeChunk{static_cast<float>(tileColumn) * 4.0f, static_cast<float>(tileRow) * 4.0f, 4.0f,
                                       0.0f};
            const auto probeSampling = render::world::planSurfaceChunkSampling(
                probeChunk, *polarRelief, *polarRelief->planetaryCells, explorer, radiusMeters, true);
            render::world::bakePlanetarySurfaceChunk(polarLeadFourMeters, probeSampling, *polarRelief,
                                                     *polarRelief->planetaryCells, explorer, radiusMeters, true);
        }
    }
    bool polarWaterlinePureLiquid =
        fineChunkFourMeters.waterSurfaceWords.empty() && polarLeadFourMeters.waterSurfaceWords.empty() &&
        polarLeadFourMeters.waterVoxelRoofWords.size() == render::world::waterVoxelRoofChunkDrawWords;
    if (polarWaterlinePureLiquid) {
        constexpr std::size_t continuousBaseWord = 1U + 2U * render::world::waterVoxelRoofCellWords;
        for (std::size_t paddedIndex = 0U; paddedIndex < render::world::TranslucentWaterChunkGrid::paddedCornerCount;
             ++paddedIndex) {
            const float elevationMeters =
                polarLeadFourMeters.waterVoxelRoofWords[continuousBaseWord + paddedIndex / 4U]
                                                       [static_cast<glm::length_t>(paddedIndex % 4U)];
            if (std::abs(elevationMeters) > 1.0e-4f) {
                polarWaterlinePureLiquid = false;
                break;
            }
        }
    }
    bool polarHeightfieldFloeFlat = midPolarChunkThirtyTwoMeters.waterSurfaceWords.empty() &&
                                    !midPolarChunkThirtyTwoMeters.heightfieldRoofWords.empty();
    if (polarHeightfieldFloeFlat) {
        float minimumElevation = 1.0e9f, maximumElevation = -1.0e9f;
        for (std::size_t paddedIndex = 0U; paddedIndex < render::world::TranslucentWaterChunkGrid::paddedCornerCount;
             ++paddedIndex) {
            const float elevationMeters =
                midPolarChunkThirtyTwoMeters
                    .heightfieldRoofWords[2U + paddedIndex / 4U][static_cast<glm::length_t>(paddedIndex % 4U)];
            minimumElevation = std::min(minimumElevation, elevationMeters);
            maximumElevation = std::max(maximumElevation, elevationMeters);
        }
        polarHeightfieldFloeFlat = (minimumElevation > -1.0f) && ((maximumElevation - minimumElevation) < 3.0f);
    }

    // Ice-free 32 m ocean chunk emits 165-word Pass 2 water AND watertight Pass 1 closure skirts along coarse 64 m
    // border edges (preventing grazing eye rays from escaping beneath the neighboring 64 m combined-pass water sheet).
    auto openOceanColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*polarColumns);
    openOceanColumns->revision += 1U;
    std::fill(openOceanColumns->surfaceIceMassKilograms.begin(), openOceanColumns->surfaceIceMassKilograms.end(), 0.0);
    std::fill(openOceanColumns->surfaceIceFraction.begin(), openOceanColumns->surfaceIceFraction.end(), 0.0);
    auto openOceanSample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    openOceanSample->columns = openOceanColumns;
    engine::planetRun::Snapshot openOceanSnapshot = baseSnapshot;
    openOceanSnapshot.sample = openOceanSample;
    const auto openOceanRelief = engine::surfaceExplorer::prepareSurfaceRelief(openOceanSnapshot);
    if (!openOceanRelief || !openOceanRelief->planetaryCells) {
        return false;
    }
    const auto midOpenOceanThirtyTwoCoarse =
        bakeChunkOfSize(*openOceanRelief, 32.0f, engine::surfaceExplorer::eastCoarseEdge);
    bool permanentClosureSkirtBitSet = !midOpenOceanThirtyTwoCoarse.wallWords.empty();
    for (std::size_t wallIndex = 0U; wallIndex < midOpenOceanThirtyTwoCoarse.wallWords.size() / 4U; ++wallIndex) {
        const std::uint32_t packedAttributes =
            std::bit_cast<std::uint32_t>(midOpenOceanThirtyTwoCoarse.wallWords[wallIndex * 4U + 2U].w);
        if ((packedAttributes & (1U << 22U)) == 0U) {
            permanentClosureSkirtBitSet = false;
            break;
        }
    }
    const bool openOceanThirtyTwoContract =
        midOpenOceanThirtyTwoCoarse.waterSurfaceWords.size() == render::world::waterSurfaceChunkDrawWords &&
        permanentClosureSkirtBitSet;

    // Verify corner-pure sea-ice geomorph parity across adjacent 4 m polar chunks (floe chunk next to open-lead chunk
    // must produce bitwise-identical shared continuous corner elevations with zero 64 m tear across 30-56 m morph).
    bool adjacentFourMeterPolarParity = true;
    const auto bakeChunkAtOrigin = [&](glm::vec2 originMeters) {
        const glm::vec4 chunk{originMeters.x, originMeters.y, 4.0f, 0.0f};
        const auto sampling = render::world::planSurfaceChunkSampling(chunk, *polarRelief, *polarRelief->planetaryCells,
                                                                      explorer, radiusMeters, true);
        render::world::CachedSurfaceChunkGeometry baked{};
        render::world::bakePlanetarySurfaceChunk(baked, sampling, *polarRelief, *polarRelief->planetaryCells, explorer,
                                                 radiusMeters, true);
        return baked;
    };
    const auto readMixedContinuousCorner = [](const render::world::CachedSurfaceChunkGeometry& chunkGeometry,
                                              std::size_t gridRow, std::size_t gridColumn) noexcept -> float {
        if (chunkGeometry.roofKind != render::world::SurfaceChunkRoofKind::Mixed) {
            return chunkGeometry.uniformRoofWords[1U].x;
        }
        constexpr std::size_t continuousBaseWord = 1U + 3U * 64U;
        const std::size_t paddedIndex =
            (gridRow + 1U) * render::world::heightfieldPaddedVerticesPerSide + (gridColumn + 1U);
        return chunkGeometry
            .mixedRoofWords[continuousBaseWord + paddedIndex / 4U][static_cast<glm::length_t>(paddedIndex % 4U)];
    };
    const auto polarEastNeighbor = bakeChunkAtOrigin({4.0f, 0.0f});
    for (std::size_t gridRow = 0U; gridRow < render::world::heightfieldVerticesPerSide; ++gridRow) {
        const float westSideCorner =
            readMixedContinuousCorner(fineChunkFourMeters, gridRow, render::world::heightfieldVerticesPerSide - 1U);
        const float eastSideCorner = readMixedContinuousCorner(polarEastNeighbor, gridRow, 0U);
        if (std::abs(westSideCorner - eastSideCorner) > 1.0e-4f || westSideCorner < -1.0f) {
            adjacentFourMeterPolarParity = false;
            break;
        }
    }
    if (!polarWaterlinePureLiquid || !polarHeightfieldFloeFlat || !openOceanThirtyTwoContract ||
        !adjacentFourMeterPolarParity || !farChunkSixtyFourMeters.waterSurfaceWords.empty()) {
        std::fprintf(stderr,
                     "[FAIL] PlanetSurfaceTests: translucent water chunk contract failed "
                     "(pure4m=%d polarHfFlat=%d open32Words=%zu open32SkirtBit=%d polar4mParity=%d far64=%zu)\n",
                     polarWaterlinePureLiquid ? 1 : 0, polarHeightfieldFloeFlat ? 1 : 0,
                     midOpenOceanThirtyTwoCoarse.waterSurfaceWords.size(), permanentClosureSkirtBitSet ? 1 : 0,
                     adjacentFourMeterPolarParity ? 1 : 0, farChunkSixtyFourMeters.waterSurfaceWords.size());
        return false;
    }

    // Verify shallow sloping seabed crossing the -1.375 m voxel layer boundary does not collapse to Uniform (zero
    // 0.25 m Pass 1 seabed cracks between adjacent chunks).
    auto shallowSlopeColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*openOceanColumns);
    shallowSlopeColumns->revision += 1U;
    const glm::dvec3 eastAxis{grid.cellEastTangents[0U].coordinateX, grid.cellEastTangents[0U].coordinateY,
                              grid.cellEastTangents[0U].coordinateZ};
    for (std::size_t index = 0U; index < columnCount; ++index) {
        const glm::dvec3 direction{grid.cellDirections[index].coordinateX, grid.cellDirections[index].coordinateY,
                                   grid.cellDirections[index].coordinateZ};
        const double eastMeters = glm::dot(direction, eastAxis) * radiusMeters;
        // Gentle 0.0025 m/m slope so a 4 m chunk centered near x=0 spans [-1.380, -1.370] m across -1.375 m.
        const double bedElevationMeters = -1.375 + std::clamp(eastMeters * 0.0025, -40.0, 40.0);
        const double depthMeters = std::max(0.5, 0.0 - bedElevationMeters);
        shallowSlopeColumns->elevationMeters[index] = bedElevationMeters;
        shallowSlopeColumns->waterMassKilograms[index] =
            grid.cellAreasSquareMeters[index] * depthMeters *
            simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    }
    auto shallowSlopeSample =
        std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    shallowSlopeSample->columns = shallowSlopeColumns;
    engine::planetRun::Snapshot shallowSlopeSnapshot = baseSnapshot;
    shallowSlopeSnapshot.sample = shallowSlopeSample;
    const auto shallowSlopeRelief = engine::surfaceExplorer::prepareSurfaceRelief(shallowSlopeSnapshot);
    if (!shallowSlopeRelief || !shallowSlopeRelief->planetaryCells) {
        return false;
    }
    const auto straddlingSeabedSampling =
        render::world::planSurfaceChunkSampling(glm::vec4{-2.0f, -2.0f, 4.0f, 0.0f}, *shallowSlopeRelief,
                                                *shallowSlopeRelief->planetaryCells, explorer, radiusMeters, true);
    if (straddlingSeabedSampling.uniformCell.has_value()) {
        std::fprintf(stderr, "[FAIL] PlanetSurfaceTests: shallow seabed straddling -1.375 m collapsed to Uniform\n");
        return false;
    }

    // Verify wave-free stillWaterReferenceElevationMeters survives updateSurfaceSampleOceanStateFromFlowOverlay even
    // when sea level sits at -4.0 m (exact 8 m rounding midpoint) under +-1.2 m live waves (zero 8 m abyssal jumps).
    engine::surfaceExplorer::SurfaceMaterialSample waveSample{};
    waveSample.oceanSurfaceDecomposition.hasWater = true;
    waveSample.oceanSurfaceDecomposition.hasNearbyWaterSurface = true;
    waveSample.oceanSurfaceDecomposition.solidBedElevationMeters = -2700.0;
    waveSample.oceanSurfaceDecomposition.waterSurfaceReferenceElevationMeters = -4.0;
    waveSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters = 2696.0;
    engine::surfaceExplorer::SurfaceMaterialSample crestSample = waveSample;
    engine::surfaceExplorer::SurfaceMaterialSample troughSample = waveSample;
    engine::surfaceExplorer::updateSurfaceSampleOceanStateFromFlowOverlay(
        engine::surfaceExplorer::SurfaceFlowFluidKind::Water, 2697.2, 0.0f, 0.0f, crestSample, -2.8, 0.0, 0.0, true);
    engine::surfaceExplorer::updateSurfaceSampleOceanStateFromFlowOverlay(
        engine::surfaceExplorer::SurfaceFlowFluidKind::Water, 2694.8, 0.0f, 0.0f, troughSample, -5.2, 0.0, 0.0, true);
    const auto crestWater = render::world::makeTranslucentWaterSampleFromDecomposition(
        crestSample.oceanSurfaceDecomposition, -2.8, 288.0f, glm::vec3{0.05f});
    const auto troughWater = render::world::makeTranslucentWaterSampleFromDecomposition(
        troughSample.oceanSurfaceDecomposition, -5.2, 288.0f, glm::vec3{0.05f});
    const double crestSeabed = render::world::resolveOpaquePassElevationForTranslucentWater(-2.8, crestWater);
    const double troughSeabed = render::world::resolveOpaquePassElevationForTranslucentWater(-5.2, troughWater);
    if (std::abs(crestSeabed - troughSeabed) > 1.0e-6 ||
        std::abs(crestWater.liquidWaterElevationMeters - (-2.8)) > 1.0e-6 ||
        std::abs(troughWater.liquidWaterElevationMeters - (-5.2)) > 1.0e-6) {
        std::fprintf(stderr,
                     "[FAIL] PlanetSurfaceTests: wave-displaced still-water reference caused abyssal jump "
                     "(crestBed=%.3f troughBed=%.3f)\n",
                     crestSeabed, troughSeabed);
        return false;
    }

    // Dynamic Magma chunk must stay 100% untouched (0 waterSurfaceWords).
    engine::surfaceExplorer::LocalSurfaceFlowSnapshot magmaFlow{};
    magmaFlow.fluidKind = engine::surfaceExplorer::SurfaceFlowFluidKind::Magma;
    magmaFlow.centerDirectionUnit = siteDirection;
    magmaFlow.eastAxisUnit = glm::dvec3{grid.cellEastTangents[0U].coordinateX, grid.cellEastTangents[0U].coordinateY,
                                        grid.cellEastTangents[0U].coordinateZ};
    magmaFlow.southAxisUnit =
        glm::dvec3{-grid.cellNorthTangents[0U].coordinateX, -grid.cellNorthTangents[0U].coordinateY,
                   -grid.cellNorthTangents[0U].coordinateZ};
    magmaFlow.planetRadiusMeters = radiusMeters;
    magmaFlow.minimumNormalDot = 0.0;
    magmaFlow.gridSideCells = 16U;
    magmaFlow.cellSpacingMeters = 4.0;
    magmaFlow.halfExtentMeters = 32.0;
    magmaFlow.edgeBlendMarginMeters = 4.0;
    magmaFlow.hasActiveMobileFlow = true;
    magmaFlow.ambientOnly = false;
    const std::size_t magmaCells = static_cast<std::size_t>(magmaFlow.gridSideCells) * magmaFlow.gridSideCells;
    magmaFlow.surfaceElevationMeters.assign(magmaCells, 2.0);
    magmaFlow.mobileDepthMeters.assign(magmaCells, 1.0f);
    magmaFlow.temperatureKelvin.assign(magmaCells, 1450.0f);
    magmaFlow.bulkTemperatureKelvin.assign(magmaCells, 1450.0f);
    magmaFlow.liquidMassFraction.assign(magmaCells, 0.9f);
    magmaFlow.matteAlbedoRgb.assign(magmaCells, glm::vec3{0.08f, 0.07f, 0.06f});
    render::world::CachedDynamicChunkBase magmaBase{};
    render::world::buildDynamicChunkBase(magmaBase, glm::vec4{0.0f, 0.0f, 4.0f, 0.0f}, *polarRelief,
                                         polarRelief->planetaryCells.get(), magmaFlow, explorer, radiusMeters);
    render::world::CachedSurfaceChunkGeometry bakedMagmaChunk{};
    render::world::bakeDynamicFlowChunkFromBase(bakedMagmaChunk, magmaBase, *polarRelief,
                                                polarRelief->planetaryCells.get(), magmaFlow, explorer, radiusMeters);
    if (!bakedMagmaChunk.waterSurfaceWords.empty() || !bakedMagmaChunk.waterVoxelRoofWords.empty() ||
        !bakedMagmaChunk.waterWallWords.empty()) {
        std::fprintf(stderr,
                     "[FAIL] PlanetSurfaceTests: dynamic Magma chunk emitted water geometry "
                     "(surface=%zu voxelRoof=%zu walls=%zu)\n",
                     bakedMagmaChunk.waterSurfaceWords.size(), bakedMagmaChunk.waterVoxelRoofWords.size(),
                     bakedMagmaChunk.waterWallWords.size());
        return false;
    }

    // 5. 3D translucent water voxels on 4 m chunks: dry chunk emits 0 roof + 0 wall words; stepped wave + coastal
    //    cliff + enclosed rock pool emits 220-word voxel roof, non-zero vertical water walls, positive shoreline
    //    contact occlusion next to taller rock, zero wave exposure inside the enclosed rock pool, and 0 presence on
    //    dry rock cells.
    {
        const glm::vec4 finestChunk{0.0f, 0.0f, 4.0f, 0.0f};
        render::world::SampledChunkCells dryCells{};
        render::world::VoxelWaterChunkSamples drySamples{};
        std::array<render::world::SurfaceChunkBorderLine, 4U> emptyBorders{};
        render::world::SurfaceChunkContinuousGrid drySolidGrid{};
        render::world::TranslucentWaterChunkGrid emptyWaterGrid{};
        for (auto& cell : dryCells) {
            cell.column = engine::surfaceExplorer::makeSurfaceVoxelColumn(3.0);
        }
        std::vector<glm::vec4> voxelRoofWords;
        std::vector<glm::vec4> waterWallWords;
        render::world::bakeVoxelWaterChunkGeometry(voxelRoofWords, waterWallWords, finestChunk, dryCells, emptyBorders,
                                                   drySamples, drySolidGrid, emptyWaterGrid, radiusMeters);
        if (!voxelRoofWords.empty() || !waterWallWords.empty()) {
            std::fprintf(stderr,
                         "[FAIL] PlanetSurfaceTests: dry 4 m chunk emitted water voxel geometry (roof=%zu walls=%zu)\n",
                         voxelRoofWords.size(), waterWallWords.size());
            return false;
        }

        render::world::SampledChunkCells coastalCells{};
        render::world::VoxelWaterChunkSamples coastalSamples{};
        render::world::SurfaceChunkContinuousGrid coastalSolidGrid{};
        coastalSolidGrid.spacingMeters = 0.25f;
        render::world::TranslucentWaterChunkGrid coastalWaterGrid{};
        constexpr int side = static_cast<int>(engine::surfaceExplorer::cellsPerSurfaceChunkSide);
        for (int rowIndex = 0; rowIndex < side; ++rowIndex) {
            for (int columnIndex = 0; columnIndex < side; ++columnIndex) {
                const std::size_t cellIndex =
                    static_cast<std::size_t>(rowIndex) * engine::surfaceExplorer::cellsPerSurfaceChunkSide +
                    static_cast<std::size_t>(columnIndex);
                const bool enclosedPoolCell = (columnIndex == 13 && rowIndex == 7);
                if (columnIndex <= 10 || enclosedPoolCell) {
                    const double waterElevationMeters = (columnIndex <= 5 || enclosedPoolCell) ? 1.00 : 0.50;
                    coastalCells[cellIndex].column = engine::surfaceExplorer::makeSurfaceVoxelColumn(-3.0);
                    coastalSamples.interiorCells[cellIndex] = render::world::TranslucentWaterSample{
                        .solidBedElevationMeters = -3.0,
                        .stillWaterReferenceElevationMeters = 0.75,
                        .liquidWaterElevationMeters = waterElevationMeters,
                        .waterDepthMeters = waterElevationMeters + 3.0,
                        .breakingFoamFraction = (columnIndex <= 5) ? 0.25f : 0.0f,
                        .hasWater = true,
                        .hasNearbyWaterSurface = true,
                    };
                    coastalSamples.anyWaterSample = true;
                } else {
                    coastalCells[cellIndex].column = engine::surfaceExplorer::makeSurfaceVoxelColumn(3.0);
                    coastalSamples.interiorCells[cellIndex] = render::world::TranslucentWaterSample{
                        .solidBedElevationMeters = 3.0,
                        .liquidWaterElevationMeters = 0.75,
                        .hasWater = false,
                        .hasNearbyWaterSurface = true,
                    };
                }
            }
        }
        for (std::size_t paddedRow = 0U; paddedRow < render::world::heightfieldPaddedVerticesPerSide; ++paddedRow) {
            for (std::size_t paddedColumn = 0U; paddedColumn < render::world::heightfieldPaddedVerticesPerSide;
                 ++paddedColumn) {
                const int gridColumn = static_cast<int>(paddedColumn) - 1;
                const bool wetCorner = gridColumn <= 10;
                const double waterElevationMeters = gridColumn <= 5 ? 1.00 : 0.50;
                render::world::TranslucentWaterSample cornerSample{};
                cornerSample.hasWater = wetCorner;
                cornerSample.hasNearbyWaterSurface = true;
                cornerSample.solidBedElevationMeters = wetCorner ? -3.0 : 3.0;
                cornerSample.liquidWaterElevationMeters = waterElevationMeters;
                cornerSample.waterDepthMeters = wetCorner ? (waterElevationMeters + 3.0) : 0.0;
                render::world::recordTranslucentWaterGridSample(coastalWaterGrid, paddedRow, paddedColumn,
                                                                cornerSample);
                coastalSolidGrid.cornerElevationsMeters[paddedRow * render::world::heightfieldPaddedVerticesPerSide +
                                                        paddedColumn] = wetCorner ? -3.0f : 3.0f;
            }
        }
        render::world::bakeVoxelWaterChunkGeometry(voxelRoofWords, waterWallWords, finestChunk, coastalCells,
                                                   emptyBorders, coastalSamples, coastalSolidGrid, coastalWaterGrid,
                                                   radiusMeters);
        const auto readVoxelWordScalar = [&](std::size_t baseWord, std::size_t scalarIndex) noexcept {
            return voxelRoofWords[baseWord + scalarIndex / 4U][static_cast<glm::length_t>(scalarIndex % 4U)];
        };
        if (voxelRoofWords.size() != render::world::waterVoxelRoofChunkDrawWords || waterWallWords.empty() ||
            (waterWallWords.size() % render::world::waterWallDrawWords) != 0U) {
            std::fprintf(stderr,
                         "[FAIL] PlanetSurfaceTests: stepped wave 4 m chunk failed roof/wall contract "
                         "(roofWords=%zu wallWords=%zu)\n",
                         voxelRoofWords.size(), waterWallWords.size());
            return false;
        }
        const std::size_t attributeBaseWord = 1U + render::world::waterVoxelRoofCellWords;
        const float openOceanAttribute = readVoxelWordScalar(attributeBaseWord, 7U * 16U + 2U);
        const float shorelineAttribute = readVoxelWordScalar(attributeBaseWord, 7U * 16U + 10U);
        const float enclosedPoolAttribute = readVoxelWordScalar(attributeBaseWord, 7U * 16U + 13U);
        const float dryCliffAttribute = readVoxelWordScalar(attributeBaseWord, 2U * 16U + 12U);
        if (render::world::unpackWaterSurfacePresenceWeight(openOceanAttribute) < 0.99f ||
            render::world::unpackWaterSurfaceShorelineContactOcclusion(openOceanAttribute) > 0.01f ||
            render::world::unpackWaterSurfaceLocalWaveExposure(openOceanAttribute) < 0.99f ||
            render::world::unpackWaterSurfaceShorelineContactOcclusion(shorelineAttribute) < 0.20f ||
            render::world::unpackWaterSurfaceLocalWaveExposure(shorelineAttribute) > 0.70f ||
            render::world::unpackWaterSurfaceShorelineContactOcclusion(enclosedPoolAttribute) < 0.70f ||
            render::world::unpackWaterSurfaceLocalWaveExposure(enclosedPoolAttribute) > 0.01f ||
            render::world::unpackWaterSurfacePresenceWeight(dryCliffAttribute) > 0.01f) {
            std::fprintf(stderr,
                         "[FAIL] PlanetSurfaceTests: 3D water voxel contact AO / pool shelter mismatch "
                         "(openOccl=%.2f openExp=%.2f shoreOccl=%.2f shoreExp=%.2f poolOccl=%.2f poolExp=%.2f "
                         "dryPres=%.2f)\n",
                         render::world::unpackWaterSurfaceShorelineContactOcclusion(openOceanAttribute),
                         render::world::unpackWaterSurfaceLocalWaveExposure(openOceanAttribute),
                         render::world::unpackWaterSurfaceShorelineContactOcclusion(shorelineAttribute),
                         render::world::unpackWaterSurfaceLocalWaveExposure(shorelineAttribute),
                         render::world::unpackWaterSurfaceShorelineContactOcclusion(enclosedPoolAttribute),
                         render::world::unpackWaterSurfaceLocalWaveExposure(enclosedPoolAttribute),
                         render::world::unpackWaterSurfacePresenceWeight(dryCliffAttribute));
            return false;
        }

        // 6. Shallow sloping beach (0.10 m depth where waterTopLayer == solidTopLayer) 4 m chunk: verify morph-only
        //    shoreline presence in [0.05, 0.5) is emitted for shallow water & 1-ring dry shore while inland dry rock
        //    and floating sea ice stay 0.0, and a 100% floating sea-ice chunk emits 0 roof/wall words.
        render::world::SampledChunkCells beachCells{};
        render::world::VoxelWaterChunkSamples beachSamples{};
        render::world::SurfaceChunkContinuousGrid beachSolidGrid{};
        beachSolidGrid.spacingMeters = 0.25f;
        render::world::TranslucentWaterChunkGrid beachWaterGrid{};
        for (int rowIndex = 0; rowIndex < side; ++rowIndex) {
            for (int columnIndex = 0; columnIndex < side; ++columnIndex) {
                const std::size_t cellIndex =
                    static_cast<std::size_t>(rowIndex) * engine::surfaceExplorer::cellsPerSurfaceChunkSide +
                    static_cast<std::size_t>(columnIndex);
                if (columnIndex <= 5) {
                    beachCells[cellIndex].column = engine::surfaceExplorer::makeSurfaceVoxelColumn(-0.05);
                    beachSamples.interiorCells[cellIndex] = render::world::TranslucentWaterSample{
                        .solidBedElevationMeters = -0.05,
                        .stillWaterReferenceElevationMeters = 0.05,
                        .liquidWaterElevationMeters = 0.05,
                        .waterDepthMeters = 0.10,
                        .hasWater = true,
                        .hasNearbyWaterSurface = true,
                    };
                    beachSamples.anyWaterSample = true;
                } else if (columnIndex >= 12) {
                    beachCells[cellIndex].column = engine::surfaceExplorer::makeSurfaceVoxelColumn(0.25);
                    beachSamples.interiorCells[cellIndex] = render::world::TranslucentWaterSample{
                        .solidBedElevationMeters = -3.0,
                        .stillWaterReferenceElevationMeters = 0.05,
                        .liquidWaterElevationMeters = 0.05,
                        .waterDepthMeters = 3.05,
                        .effectiveSeaIceBlend = 1.0f,
                        .hasWater = true,
                        .hasNearbyWaterSurface = true,
                        .inSeaIceZone = true,
                    };
                    beachSamples.anyWaterSample = true;
                } else {
                    const double dryBedElevation = (columnIndex == 6) ? 0.10 : 0.50;
                    beachCells[cellIndex].column = engine::surfaceExplorer::makeSurfaceVoxelColumn(dryBedElevation);
                    beachSamples.interiorCells[cellIndex] = render::world::TranslucentWaterSample{
                        .solidBedElevationMeters = dryBedElevation,
                        .liquidWaterElevationMeters = 0.05,
                        .hasWater = false,
                        .hasNearbyWaterSurface = true,
                    };
                }
            }
        }
        for (std::size_t paddedRow = 0U; paddedRow < render::world::heightfieldPaddedVerticesPerSide; ++paddedRow) {
            for (std::size_t paddedColumn = 0U; paddedColumn < render::world::heightfieldPaddedVerticesPerSide;
                 ++paddedColumn) {
                const int gridColumn = static_cast<int>(paddedColumn) - 1;
                render::world::TranslucentWaterSample cornerSample{};
                cornerSample.liquidWaterElevationMeters = 0.05;
                cornerSample.hasNearbyWaterSurface = true;
                if (gridColumn <= 6) {
                    cornerSample.hasWater = true;
                    cornerSample.solidBedElevationMeters = -0.05;
                    cornerSample.waterDepthMeters = 0.10;
                } else if (gridColumn >= 12) {
                    cornerSample.hasWater = true;
                    cornerSample.solidBedElevationMeters = -3.0;
                    cornerSample.waterDepthMeters = 3.05;
                    cornerSample.effectiveSeaIceBlend = 1.0f;
                    cornerSample.inSeaIceZone = true;
                } else {
                    cornerSample.hasWater = false;
                    cornerSample.solidBedElevationMeters = 0.50;
                }
                render::world::recordTranslucentWaterGridSample(beachWaterGrid, paddedRow, paddedColumn, cornerSample);
                beachSolidGrid.cornerElevationsMeters[paddedRow * render::world::heightfieldPaddedVerticesPerSide +
                                                      paddedColumn] =
                    static_cast<float>(cornerSample.solidBedElevationMeters);
            }
        }
        render::world::bakeVoxelWaterChunkGeometry(voxelRoofWords, waterWallWords, finestChunk, beachCells,
                                                   emptyBorders, beachSamples, beachSolidGrid, beachWaterGrid,
                                                   radiusMeters);
        if (voxelRoofWords.size() != render::world::waterVoxelRoofChunkDrawWords || !waterWallWords.empty()) {
            std::fprintf(stderr,
                         "[FAIL] PlanetSurfaceTests: shallow beach 4 m chunk failed roof/wall contract "
                         "(roofWords=%zu wallWords=%zu)\n",
                         voxelRoofWords.size(), waterWallWords.size());
            return false;
        }
        const float shallowPresence =
            render::world::unpackWaterSurfacePresenceWeight(readVoxelWordScalar(attributeBaseWord, 7U * 16U + 3U));
        const float oneRingDryShorePresence =
            render::world::unpackWaterSurfacePresenceWeight(readVoxelWordScalar(attributeBaseWord, 7U * 16U + 6U));
        const float inlandDryRockPresence =
            render::world::unpackWaterSurfacePresenceWeight(readVoxelWordScalar(attributeBaseWord, 7U * 16U + 9U));
        const float seaIcePresence =
            render::world::unpackWaterSurfacePresenceWeight(readVoxelWordScalar(attributeBaseWord, 7U * 16U + 14U));
        if (!(shallowPresence >= 0.05f && shallowPresence < 0.5f) ||
            !(oneRingDryShorePresence >= 0.05f && oneRingDryShorePresence < 0.5f) || inlandDryRockPresence > 0.01f ||
            seaIcePresence > 0.01f) {
            std::fprintf(stderr,
                         "[FAIL] PlanetSurfaceTests: shallow beach morph-only presence mismatch "
                         "(shallow=%.3f oneRingShore=%.3f inland=%.3f seaIce=%.3f)\n",
                         shallowPresence, oneRingDryShorePresence, inlandDryRockPresence, seaIcePresence);
            return false;
        }

        render::world::SampledChunkCells fullSeaIceCells{};
        render::world::VoxelWaterChunkSamples fullSeaIceSamples{};
        render::world::TranslucentWaterChunkGrid fullSeaIceWaterGrid{};
        for (std::size_t cellIndex = 0U; cellIndex < fullSeaIceCells.size(); ++cellIndex) {
            fullSeaIceCells[cellIndex].column = engine::surfaceExplorer::makeSurfaceVoxelColumn(0.25);
            fullSeaIceSamples.interiorCells[cellIndex] = beachSamples.interiorCells[14U];
        }
        fullSeaIceSamples.anyWaterSample = true;
        for (std::size_t paddedRow = 0U; paddedRow < render::world::heightfieldPaddedVerticesPerSide; ++paddedRow) {
            for (std::size_t paddedColumn = 0U; paddedColumn < render::world::heightfieldPaddedVerticesPerSide;
                 ++paddedColumn) {
                render::world::recordTranslucentWaterGridSample(fullSeaIceWaterGrid, paddedRow, paddedColumn,
                                                                beachSamples.interiorCells[14U]);
            }
        }
        render::world::bakeVoxelWaterChunkGeometry(voxelRoofWords, waterWallWords, finestChunk, fullSeaIceCells,
                                                   emptyBorders, fullSeaIceSamples, beachSolidGrid, fullSeaIceWaterGrid,
                                                   radiusMeters);
        if (!voxelRoofWords.empty() || !waterWallWords.empty()) {
            std::fprintf(stderr,
                         "[FAIL] PlanetSurfaceTests: 100%% floating sea-ice 4 m chunk emitted water voxel geometry "
                         "(roof=%zu walls=%zu)\n",
                         voxelRoofWords.size(), waterWallWords.size());
            return false;
        }

        // 7. Continuous water enclosed-pool shoreline propagation & smooth radial waveExposureFraction blend.
        render::world::TranslucentWaterChunkGrid poolWaterGrid{};
        for (std::size_t paddedRow = 0U; paddedRow < render::world::heightfieldPaddedVerticesPerSide; ++paddedRow) {
            for (std::size_t paddedColumn = 0U; paddedColumn < render::world::heightfieldPaddedVerticesPerSide;
                 ++paddedColumn) {
                const bool poolVertex = (paddedRow == 8U && paddedColumn == 8U);
                render::world::TranslucentWaterSample sample{};
                sample.hasWater = poolVertex;
                sample.hasNearbyWaterSurface = true;
                sample.solidBedElevationMeters = poolVertex ? -1.0 : 2.0;
                sample.liquidWaterElevationMeters = 0.0;
                sample.waterDepthMeters = poolVertex ? 1.0 : 0.0;
                sample.waveExposureFraction = poolVertex ? 0.0f : 1.0f;
                render::world::recordTranslucentWaterGridSample(poolWaterGrid, paddedRow, paddedColumn, sample);
            }
        }
        std::vector<glm::vec4> poolSurfaceWords;
        render::world::bakeWaterSurfaceChunkWords(poolSurfaceWords, glm::vec4{0.0f, 0.0f, 8.0f, 0.0f}, poolWaterGrid);
        const std::size_t surfaceAttributeBaseWord = 1U + render::world::heightfieldPaddedElevationWords;
        const std::size_t dryShoreVertexIndex = 7U * render::world::heightfieldVerticesPerSide + 8U;
        const float dryShorePoolAttribute = poolSurfaceWords[surfaceAttributeBaseWord + dryShoreVertexIndex / 4U]
                                                            [static_cast<glm::length_t>(dryShoreVertexIndex % 4U)];
        if (poolSurfaceWords.size() != render::world::waterSurfaceChunkDrawWords ||
            render::world::unpackWaterSurfaceLocalWaveExposure(dryShorePoolAttribute) > 0.01f) {
            std::fprintf(stderr, "[FAIL] PlanetSurfaceTests: enclosed-pool dry shoreline leaked wave exposure (%.3f)\n",
                         render::world::unpackWaterSurfaceLocalWaveExposure(dryShorePoolAttribute));
            return false;
        }

        engine::surfaceExplorer::LocalSurfaceFlowSnapshot radialExposureFlow{};
        radialExposureFlow.fluidKind = engine::surfaceExplorer::SurfaceFlowFluidKind::Water;
        radialExposureFlow.gridSideCells = 2U;
        radialExposureFlow.cellSpacingMeters = 2.0;
        radialExposureFlow.halfExtentMeters = 2.0;
        radialExposureFlow.hasActiveMobileFlow = true;
        radialExposureFlow.carriesObstacleAwareWaves = true;
        radialExposureFlow.surfaceElevationMeters = {0.0, 0.0, 0.0, 0.0};
        radialExposureFlow.mobileDepthMeters = {2.0f, 2.0f, 2.0f, 2.0f};
        radialExposureFlow.temperatureKelvin = {288.0f, 288.0f, 288.0f, 288.0f};
        radialExposureFlow.matteAlbedoRgb.assign(4U, glm::vec3{0.05f});
        radialExposureFlow.waveExposureFraction = {0.0f, 0.0f, 0.0f, 0.0f};
        render::world::DynamicFlowCellTemplate radialTemplate{
            .southWestIndex = 0U,
            .weightEast = 0.5f,
            .weightSouth = 0.5f,
            .blendWeight = 0.5f,
            .baseElevationMeters = 0.0,
            .baseTemperatureKelvin = 288.0f,
            .baseMatteAlbedoRgb = glm::vec3{0.05f},
            .oceanSurfaceDecomposition =
                engine::surfaceExplorer::OceanAndSeaIceSurfaceDecomposition{
                    .solidBedElevationMeters = -2.0,
                    .effectiveWaterDepthMeters = 2.0,
                    .waterSurfaceReferenceElevationMeters = 0.0,
                    .hasWater = true,
                    .hasNearbyWaterSurface = true,
                },
        };
        render::world::PackedAlbedoCache radialAlbedoCache{};
        render::world::TranslucentWaterSample cellHalfBlendSample{};
        render::world::TranslucentWaterSample cornerHalfBlendSample{};
        static_cast<void>(render::world::evaluateDynamicFlowCell(radialExposureFlow, radialTemplate, {},
                                                                 radialAlbedoCache, nullptr, &cellHalfBlendSample));
        static_cast<void>(render::world::evaluateDynamicFlowCornerElevationMeters(radialExposureFlow, radialTemplate,
                                                                                  &cornerHalfBlendSample));
        if (std::abs(cellHalfBlendSample.waveExposureFraction - 0.5f) > 1.0e-4f ||
            std::abs(cornerHalfBlendSample.waveExposureFraction - 0.5f) > 1.0e-4f) {
            std::fprintf(stderr,
                         "[FAIL] PlanetSurfaceTests: radial waveExposureFraction did not blend smoothly "
                         "(cell=%.4f corner=%.4f expected=0.5000)\n",
                         cellHalfBlendSample.waveExposureFraction, cornerHalfBlendSample.waveExposureFraction);
            return false;
        }
    }
    return true;
}

} // namespace

bool verifyPlanetSurface(render::device::GraphicsDevice&) {
    if (!verifyTranslucentWaterPassGeometryContract() ||
        !verifyWaterFlowRenderParity(WaterParityScenario::PolarPackIce) ||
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
