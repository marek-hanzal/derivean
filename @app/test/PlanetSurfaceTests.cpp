// Cohesive headless Metal planet-surface and translucent water contract suite (1334 lines): verifies WorkQueue chunk
// batch determinism, 5-pipeline water/sea-ice/coastal-surf render parity, Pass 2 translucent water geometry and 3D
// water voxel shoreline/pool contracts, landing daylight contrast, elevated chart-switch flight, flashlight, and map.
#include "GpuContractTests.hpp"
#include "SurfaceStreamingAndSeamRegressionTests.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "planet-surface/fn/SelectVisibleSurfaceChunks.hpp"
#include "planet-surface/schema/SurfaceFlashlightMode.hpp"
#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/BuildRegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/fn/PackSurfaceChunkGeologicalStructure.hpp"
#include "regional-surface-geometry/fn/PackWaterSurfaceAttributes.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/BakePlanetarySurfaceChunk.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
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
#include <numbers>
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
                           sequentialGeometry.heightfieldChunkCount == parallelGeometry.heightfieldChunkCount &&
                           sequentialGeometry.waterSurfaceChunkCount == parallelGeometry.waterSurfaceChunkCount &&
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
        render::world::buildDynamicContinuousHeightfieldBase(heightfieldBase, heightfieldBase.chunk, *flowRelief,
                                                             flowRelief->planetaryCells.get(), *dryCoastalSnapshot,
                                                             explorer, radiusMeters);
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

    // 1b. Exhaustive 7-bit signed-sqrt dual-vertex velocity packing check (0..126 codes, exact 0.0 at 63, strictly
    //     monotonic, IEEE-754 finite positive normal float with bit 29 = 1, bits 30..31 = 0, exponent in [64, 95]).
    float previousVelocity = -9.0f;
    for (std::uint32_t code = 0U; code <= render::world::waterSurfaceVelocityMaximumCode; ++code) {
        const float decodedVelocity = render::world::unpackWaterSurfaceVelocityComponent7Bit(code);
        const std::uint32_t repackedCode = render::world::packWaterSurfaceVelocityComponent7Bit(decodedVelocity);
        if (!(decodedVelocity > previousVelocity) || repackedCode != code ||
            (code == render::world::waterSurfaceVelocityZeroCode && decodedVelocity != 0.0f) ||
            (code == 0U && decodedVelocity != -render::world::maximumWaterSurfaceVelocityMetersPerSecond) ||
            (code == render::world::waterSurfaceVelocityMaximumCode &&
             decodedVelocity != render::world::maximumWaterSurfaceVelocityMetersPerSecond)) {
            std::fprintf(stderr,
                         "[FAIL] PlanetSurfaceTests: 7-bit velocity code %u round-trip failed (v=%.5f repacked=%u)\n",
                         code, decodedVelocity, repackedCode);
            return false;
        }
        previousVelocity = decodedVelocity;
    }
    constexpr std::array<float, 9U> testVelocitiesMetersPerSecond{-8.0f, -2.5f, -0.25f, -0.0f, 0.0f,
                                                                  0.15f, 0.75f, 3.25f,  8.0f};
    for (const float evenEast : testVelocitiesMetersPerSecond) {
        for (const float evenSouth : testVelocitiesMetersPerSecond) {
            for (const float oddEast : {-8.0f, 0.0f, 1.25f, 8.0f}) {
                for (const float oddSouth : {-8.0f, -0.35f, 0.0f, 8.0f}) {
                    const float packedPair =
                        render::world::packWaterSurfaceVelocityPair(evenEast, evenSouth, oddEast, oddSouth);
                    const std::uint32_t bits = std::bit_cast<std::uint32_t>(packedPair);
                    const std::uint32_t biasedExponent = (bits >> 23U) & 0xFFU;
                    const float decodedEvenEast =
                        render::world::unpackWaterSurfaceVelocityEastFromPair(packedPair, false);
                    const float decodedEvenSouth =
                        render::world::unpackWaterSurfaceVelocitySouthFromPair(packedPair, false);
                    const float decodedOddEast =
                        render::world::unpackWaterSurfaceVelocityEastFromPair(packedPair, true);
                    const float decodedOddSouth =
                        render::world::unpackWaterSurfaceVelocitySouthFromPair(packedPair, true);
                    const auto checkVelocityClose = [](float actual, float expected) noexcept {
                        if (expected == 0.0f) {
                            return actual == 0.0f;
                        }
                        const float tolerance = 0.02f + 0.035f * std::abs(expected);
                        return std::abs(actual - expected) <= tolerance;
                    };
                    if (!std::isfinite(packedPair) || !std::isnormal(packedPair) || !(packedPair > 0.0f) ||
                        (bits & 0xE0000000U) != 0x20000000U || biasedExponent < 64U || biasedExponent > 95U ||
                        !checkVelocityClose(decodedEvenEast, evenEast) ||
                        !checkVelocityClose(decodedEvenSouth, evenSouth) ||
                        !checkVelocityClose(decodedOddEast, oddEast) ||
                        !checkVelocityClose(decodedOddSouth, oddSouth)) {
                        std::fprintf(
                            stderr,
                            "[FAIL] PlanetSurfaceTests: dual-vertex velocity packing failed (bits=0x%08x exp=%u)\n",
                            bits, biasedExponent);
                        return false;
                    }
                }
            }
        }
    }
    const float nonFiniteVelocityPair = render::world::packWaterSurfaceVelocityPair(
        std::numeric_limits<float>::quiet_NaN(), std::numeric_limits<float>::infinity(), -99.0f, 99.0f);
    if (!std::isfinite(nonFiniteVelocityPair) || !std::isnormal(nonFiniteVelocityPair) ||
        render::world::unpackWaterSurfaceVelocityEastFromPair(nonFiniteVelocityPair, false) != 0.0f ||
        render::world::unpackWaterSurfaceVelocitySouthFromPair(nonFiniteVelocityPair, false) != 0.0f ||
        render::world::unpackWaterSurfaceVelocityEastFromPair(nonFiniteVelocityPair, true) !=
            -render::world::maximumWaterSurfaceVelocityMetersPerSecond ||
        render::world::unpackWaterSurfaceVelocitySouthFromPair(nonFiniteVelocityPair, true) !=
            render::world::maximumWaterSurfaceVelocityMetersPerSecond) {
        std::fprintf(stderr, "[FAIL] PlanetSurfaceTests: velocity packing edge clamp failed\n");
        return false;
    }

    // 2. Opaque Pass 1 seabed & sea-ice resolution: untouched dry cell, crisp floating sea-ice freeboard elevation,
    //    and deep open-water seabed clamped to -64 m with abyssal scatter albedo and zero liquidWaterFraction.
    const render::world::SampledSurfaceCell dryOriginalCell{
        .column = engine::surfaceExplorer::makeSurfaceVoxelColumn(5.0),
        .surfaceTemperatureKelvin = 285.0f,
        .matteAlbedoRgb = glm::vec3{0.22f, 0.19f, 0.16f},
        .packedMatteAlbedo = render::world::packSurfaceMatteAlbedoToSafeFloat(glm::vec3{0.22f, 0.19f, 0.16f}),
    };
    const render::world::TranslucentWaterSample dryWaterSample{.hasWater = false, .hasNearbyWaterSurface = false};
    const render::world::SampledSurfaceCell resolvedDry =
        render::world::resolveOpaquePassSolidCellForTranslucentWater(dryOriginalCell, 5.0, dryWaterSample);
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
        render::world::resolveOpaquePassSolidCellForTranslucentWater(iceOriginalCell, polarFreeboardMeters,
                                                                     deepPolarIceSample, &iceOpaqueElevationMeters);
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
        render::world::resolveOpaquePassSolidCellForTranslucentWater(iceOriginalCell, 0.0, deepOpenWaterSample,
                                                                     &openWaterOpaqueElevationMeters);
    if (std::abs(iceOpaqueElevationMeters - polarFreeboardMeters) > 1.0e-9 ||
        std::abs(openWaterOpaqueElevationMeters - (-64.0)) > 1.0e-9 ||
        render::world::unpackSurfaceLiquidWaterFractionFromSafeFloat(resolvedPolarIce.packedMatteAlbedo) != 0.0f ||
        render::world::unpackSurfaceLiquidWaterFractionFromSafeFloat(resolvedOpenWater.packedMatteAlbedo) != 0.0f ||
        glm::length(resolvedOpenWater.matteAlbedoRgb - render::world::deepOceanAbyssalScatterRgb) > 1.0e-5f) {
        std::fprintf(stderr,
                     "[FAIL] PlanetSurfaceTests: floating sea-ice / deep seabed clamp check failed "
                     "(iceElev=%.3f m seabedElev=%.2f m)\n",
                     iceOpaqueElevationMeters, openWaterOpaqueElevationMeters);
        return false;
    }

    // 3. bakeWaterSurfaceChunkWords: 0 words on dry/magma chunks; exact 202 words on wet chunks with zero freeboard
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

    // 4. End-to-end static chunk size cutoff (<= 32 m emits 202 waterSurfaceWords with zero sea-ice freeboard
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

    // All 4..32 m polar sea-ice chunks stay on the unified combined Pass 1 continuous Heightfield (0 waterSurfaceWords)
    // so sea-ice floes and adjacent leads share one seamless heightfield with flat waterline elevations.
    const auto readHeightfieldCorner = [](const render::world::CachedSurfaceChunkGeometry& chunkGeometry,
                                          std::size_t gridRow, std::size_t gridColumn) noexcept -> float {
        if (chunkGeometry.roofKind != render::world::SurfaceChunkRoofKind::Heightfield) {
            return chunkGeometry.uniformRoofWords[1U].x;
        }
        const std::size_t paddedIndex =
            (gridRow + 1U) * render::world::heightfieldPaddedVerticesPerSide + (gridColumn + 1U);
        return chunkGeometry.heightfieldRoofWords[2U + paddedIndex / 4U][static_cast<glm::length_t>(paddedIndex % 4U)];
    };
    const auto verifyFlatPolarHeightfield =
        [](const render::world::CachedSurfaceChunkGeometry& chunkGeometry) noexcept {
            if (!chunkGeometry.waterSurfaceWords.empty() ||
                chunkGeometry.roofKind != render::world::SurfaceChunkRoofKind::Heightfield ||
                chunkGeometry.heightfieldRoofWords.size() != render::world::heightfieldSurfaceChunkDrawWords) {
                return false;
            }
            float minimumElevation = 1.0e9f;
            float maximumElevation = -1.0e9f;
            for (std::size_t paddedIndex = 0U;
                 paddedIndex < render::world::TranslucentWaterChunkGrid::paddedCornerCount; ++paddedIndex) {
                const float elevationMeters =
                    chunkGeometry
                        .heightfieldRoofWords[2U + paddedIndex / 4U][static_cast<glm::length_t>(paddedIndex % 4U)];
                minimumElevation = std::min(minimumElevation, elevationMeters);
                maximumElevation = std::max(maximumElevation, elevationMeters);
            }
            return (minimumElevation > -1.0f) && ((maximumElevation - minimumElevation) < 3.0f);
        };
    const bool polarFourMeterHeightfieldFlat = verifyFlatPolarHeightfield(fineChunkFourMeters);
    const bool polarThirtyTwoMeterHeightfieldFlat = verifyFlatPolarHeightfield(midPolarChunkThirtyTwoMeters);

    // Ice-free 4 m and 32 m open ocean chunks BOTH emit unified continuous Heightfield + 202-word Pass 2
    // waterSurfaceWords (zero closure skirts), while 64 m chunks stay on combined Pass 1 (0 waterSurfaceWords).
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
    const auto fineOpenOceanFourMeters = bakeChunkOfSize(*openOceanRelief, 4.0f);
    const auto midOpenOceanThirtyTwoCoarse =
        bakeChunkOfSize(*openOceanRelief, 32.0f, engine::surfaceExplorer::eastCoarseEdge);
    const bool openOceanContinuousWaterContract =
        fineOpenOceanFourMeters.roofKind == render::world::SurfaceChunkRoofKind::Heightfield &&
        fineOpenOceanFourMeters.waterSurfaceWords.size() == render::world::waterSurfaceChunkDrawWords &&
        !fineOpenOceanFourMeters.waterSurfaceHasDryShorelineVertex &&
        midOpenOceanThirtyTwoCoarse.roofKind == render::world::SurfaceChunkRoofKind::Heightfield &&
        midOpenOceanThirtyTwoCoarse.waterSurfaceWords.size() == render::world::waterSurfaceChunkDrawWords &&
        !midOpenOceanThirtyTwoCoarse.waterSurfaceHasDryShorelineVertex;

    // Verify bitwise-identical shared continuous edge elevations across adjacent 4 m polar Heightfield chunks.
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
    const auto polarEastNeighbor = bakeChunkAtOrigin({4.0f, 0.0f});
    for (std::size_t gridRow = 0U; gridRow < render::world::heightfieldVerticesPerSide; ++gridRow) {
        const float westSideCorner =
            readHeightfieldCorner(fineChunkFourMeters, gridRow, render::world::heightfieldVerticesPerSide - 1U);
        const float eastSideCorner = readHeightfieldCorner(polarEastNeighbor, gridRow, 0U);
        if (std::bit_cast<std::uint32_t>(westSideCorner) != std::bit_cast<std::uint32_t>(eastSideCorner) ||
            westSideCorner < -1.0f) {
            adjacentFourMeterPolarParity = false;
            break;
        }
    }
    if (!polarFourMeterHeightfieldFlat || !polarThirtyTwoMeterHeightfieldFlat || !openOceanContinuousWaterContract ||
        !adjacentFourMeterPolarParity || !farChunkSixtyFourMeters.waterSurfaceWords.empty()) {
        std::fprintf(stderr,
                     "[FAIL] PlanetSurfaceTests: translucent water chunk contract failed "
                     "(polar4m=%d polar32m=%d open4mWords=%zu open32Words=%zu polar4mParity=%d far64=%zu)\n",
                     polarFourMeterHeightfieldFlat ? 1 : 0, polarThirtyTwoMeterHeightfieldFlat ? 1 : 0,
                     fineOpenOceanFourMeters.waterSurfaceWords.size(),
                     midOpenOceanThirtyTwoCoarse.waterSurfaceWords.size(), adjacentFourMeterPolarParity ? 1 : 0,
                     farChunkSixtyFourMeters.waterSurfaceWords.size());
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
    if (!bakedMagmaChunk.waterSurfaceWords.empty()) {
        std::fprintf(stderr, "[FAIL] PlanetSurfaceTests: dynamic Magma chunk emitted water geometry (surface=%zu)\n",
                     bakedMagmaChunk.waterSurfaceWords.size());
        return false;
    }

    // 5. Continuous Pass 2 water on 4 m chunks: dry chunk emits 0 waterSurfaceWords; coastal cliff + open ocean chunk
    //    emits 202-word waterSurfaceWords with hasDryShorelineVertex == true, full presence in open ocean, 0 presence
    //    on dry rock, and pure open-ocean 4 m chunk emits 202-word waterSurfaceWords with hasDryShorelineVertex ==
    //    false (routing to discard-free Early-Z interiorPipeline).
    {
        const glm::vec4 finestChunk{0.0f, 0.0f, 4.0f, 0.0f};
        render::world::TranslucentWaterChunkGrid emptyWaterGrid{};
        std::vector<glm::vec4> waterSurfaceWords;
        bool hasDryShorelineVertex = false;
        render::world::bakeWaterSurfaceChunkWords(waterSurfaceWords, finestChunk, emptyWaterGrid,
                                                  &hasDryShorelineVertex);
        if (!waterSurfaceWords.empty()) {
            std::fprintf(stderr, "[FAIL] PlanetSurfaceTests: dry 4 m chunk emitted waterSurfaceWords (%zu)\n",
                         waterSurfaceWords.size());
            return false;
        }

        render::world::TranslucentWaterChunkGrid coastalWaterGrid{};
        for (std::size_t paddedRow = 0U; paddedRow < render::world::heightfieldPaddedVerticesPerSide; ++paddedRow) {
            for (std::size_t paddedColumn = 0U; paddedColumn < render::world::heightfieldPaddedVerticesPerSide;
                 ++paddedColumn) {
                const int gridColumn = static_cast<int>(paddedColumn) - 1;
                const bool wetCorner = gridColumn <= 8;
                render::world::TranslucentWaterSample cornerSample{};
                cornerSample.hasWater = wetCorner;
                cornerSample.hasNearbyWaterSurface = true;
                cornerSample.solidBedElevationMeters = wetCorner ? -3.0 : 3.0;
                cornerSample.liquidWaterElevationMeters = 0.5;
                cornerSample.waterDepthMeters = wetCorner ? 3.5 : 0.0;
                cornerSample.waveExposureFraction = wetCorner ? 1.0f : 0.0f;
                cornerSample.velocityEastChartMetersPerSecond = wetCorner ? 1.45f : 3.0f;
                cornerSample.velocitySouthChartMetersPerSecond = wetCorner ? -0.65f : -2.0f;
                render::world::recordTranslucentWaterGridSample(coastalWaterGrid, paddedRow, paddedColumn,
                                                                cornerSample);
            }
        }
        render::world::bakeWaterSurfaceChunkWords(waterSurfaceWords, finestChunk, coastalWaterGrid,
                                                  &hasDryShorelineVertex);
        const std::size_t attributeBaseWord = 1U + render::world::heightfieldPaddedElevationWords;
        const auto readWaterAttribute = [&](std::size_t vertexRow, std::size_t vertexColumn) noexcept {
            const std::size_t vertexIndex = vertexRow * render::world::heightfieldVerticesPerSide + vertexColumn;
            return waterSurfaceWords[attributeBaseWord + vertexIndex / 4U]
                                    [static_cast<glm::length_t>(vertexIndex % 4U)];
        };
        const auto readWaterVelocity = [&](std::size_t vertexRow, std::size_t vertexColumn) noexcept {
            const std::size_t vertexIndex = vertexRow * render::world::heightfieldVerticesPerSide + vertexColumn;
            const std::size_t pairIndex = vertexIndex >> 1U;
            const float packedPair = waterSurfaceWords[render::world::waterSurfaceVelocityOffsetWords + pairIndex / 4U]
                                                      [static_cast<glm::length_t>(pairIndex % 4U)];
            const bool oddVertex = (vertexIndex & 1U) != 0U;
            return glm::vec2{render::world::unpackWaterSurfaceVelocityEastFromPair(packedPair, oddVertex),
                             render::world::unpackWaterSurfaceVelocitySouthFromPair(packedPair, oddVertex)};
        };
        const float openOceanAttribute = readWaterAttribute(8U, 2U);
        const float inlandDryCliffAttribute = readWaterAttribute(8U, 14U);
        const glm::vec2 evenWetVelocity = readWaterVelocity(8U, 2U);
        const glm::vec2 oddWetVelocity = readWaterVelocity(8U, 3U);
        const glm::vec2 dryCliffVelocity = readWaterVelocity(8U, 14U);
        if (waterSurfaceWords.size() != render::world::waterSurfaceChunkDrawWords || !hasDryShorelineVertex ||
            render::world::unpackWaterSurfacePresenceWeight(openOceanAttribute) < 0.99f ||
            render::world::unpackWaterSurfaceLocalWaveExposure(openOceanAttribute) < 0.99f ||
            render::world::unpackWaterSurfacePresenceWeight(inlandDryCliffAttribute) > 0.01f ||
            std::abs(evenWetVelocity.x - 1.45f) > 0.08f || std::abs(evenWetVelocity.y - (-0.65f)) > 0.06f ||
            std::abs(oddWetVelocity.x - 1.45f) > 0.08f || std::abs(oddWetVelocity.y - (-0.65f)) > 0.06f ||
            dryCliffVelocity.x != 0.0f || dryCliffVelocity.y != 0.0f) {
            std::fprintf(stderr,
                         "[FAIL] PlanetSurfaceTests: coastal 4 m continuous water contract failed "
                         "(words=%zu dryShore=%d openPres=%.2f dryPres=%.2f wetVel=(%.2f,%.2f) dryVel=(%.2f,%.2f))\n",
                         waterSurfaceWords.size(), hasDryShorelineVertex ? 1 : 0,
                         render::world::unpackWaterSurfacePresenceWeight(openOceanAttribute),
                         render::world::unpackWaterSurfacePresenceWeight(inlandDryCliffAttribute), evenWetVelocity.x,
                         evenWetVelocity.y, dryCliffVelocity.x, dryCliffVelocity.y);
            return false;
        }

        render::world::TranslucentWaterChunkGrid pureOceanWaterGrid{};
        for (std::size_t paddedRow = 0U; paddedRow < render::world::heightfieldPaddedVerticesPerSide; ++paddedRow) {
            for (std::size_t paddedColumn = 0U; paddedColumn < render::world::heightfieldPaddedVerticesPerSide;
                 ++paddedColumn) {
                render::world::TranslucentWaterSample cornerSample{};
                cornerSample.hasWater = true;
                cornerSample.hasNearbyWaterSurface = true;
                cornerSample.solidBedElevationMeters = -12.0;
                cornerSample.liquidWaterElevationMeters = 0.0;
                cornerSample.waterDepthMeters = 12.0;
                cornerSample.waveExposureFraction = 1.0f;
                render::world::recordTranslucentWaterGridSample(pureOceanWaterGrid, paddedRow, paddedColumn,
                                                                cornerSample);
            }
        }
        render::world::bakeWaterSurfaceChunkWords(waterSurfaceWords, finestChunk, pureOceanWaterGrid,
                                                  &hasDryShorelineVertex);
        if (waterSurfaceWords.size() != render::world::waterSurfaceChunkDrawWords || hasDryShorelineVertex) {
            std::fprintf(stderr,
                         "[FAIL] PlanetSurfaceTests: pure open-ocean 4 m chunk failed Early-Z contract "
                         "(words=%zu dryShore=%d)\n",
                         waterSurfaceWords.size(), hasDryShorelineVertex ? 1 : 0);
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
                    .oceanSignificantWaveHeightMeters = 2.0f,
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
                         "[FAIL] PlanetSurfaceTests: open-ocean radial waveExposureFraction did not blend smoothly "
                         "(cell=%.4f corner=%.4f expected=0.5000)\n",
                         cellHalfBlendSample.waveExposureFraction, cornerHalfBlendSample.waveExposureFraction);
            return false;
        }

        // Enclosed inland lake sister check (oceanSignificantWaveHeightMeters = 0.0f): zero far-field exposure leak.
        render::world::DynamicFlowCellTemplate enclosedLakeTemplate = radialTemplate;
        enclosedLakeTemplate.oceanSurfaceDecomposition.oceanSignificantWaveHeightMeters = 0.0f;
        render::world::TranslucentWaterSample lakeCellSample{};
        render::world::TranslucentWaterSample lakeCornerSample{};
        static_cast<void>(render::world::evaluateDynamicFlowCell(radialExposureFlow, enclosedLakeTemplate, {},
                                                                 radialAlbedoCache, nullptr, &lakeCellSample));
        static_cast<void>(render::world::evaluateDynamicFlowCornerElevationMeters(
            radialExposureFlow, enclosedLakeTemplate, &lakeCornerSample));
        if (lakeCellSample.waveExposureFraction != 0.0f || lakeCornerSample.waveExposureFraction != 0.0f) {
            std::fprintf(stderr,
                         "[FAIL] PlanetSurfaceTests: enclosed-lake radial waveExposureFraction leaked non-zero "
                         "exposure (cell=%.4f corner=%.4f expected=0.0000)\n",
                         lakeCellSample.waveExposureFraction, lakeCornerSample.waveExposureFraction);
            return false;
        }
    }
    return true;
}

bool verifyChunkGeologicalStructurePackingContract() {
    static_assert(render::world::heightfieldSurfaceChunkDrawWords == 239U,
                  "Heightfield chunk draw word count must remain strictly 239U (zero extra GPU bytes).");
    using namespace render::world;

    const UnpackedSurfaceChunkGeologicalStructure sampleInput{
        .strikeEastSouthChart = {0.6f, 0.8f},
        .sedimentaryBeddingWeight = 0.78f,
        .columnarBasaltWeight = 0.24f,
        .metamorphicFoliationWeight = 0.56f,
        .evaporitePolygonsWeight = 0.91f,
        .strikeCoherence = 0.835f,
        .beddingDipRadians = 0.73f,
    };
    const glm::vec4 packed = packSurfaceChunkGeologicalStructureWord(sampleInput);
    const std::uint32_t fabricBits = std::bit_cast<std::uint32_t>(packed.z);
    const std::uint32_t coherenceDipBits = std::bit_cast<std::uint32_t>(packed.w);
    if (!std::isfinite(packed.x) || !std::isfinite(packed.y) || !std::isfinite(packed.z) || !std::isfinite(packed.w) ||
        (fabricBits & 0x60000000U) != safeGeologicalStructureExponentTagBits ||
        (coherenceDipBits & 0x60000000U) != safeGeologicalStructureExponentTagBits) {
        std::fprintf(stderr, "[FAIL] PlanetSurfaceTests: packed Word 1 violated safe-float bit tag\n");
        return false;
    }

    const auto unpacked = unpackSurfaceChunkGeologicalStructureWord(packed);
    constexpr float sixBitTolerance = 0.51f / 63.0f;
    constexpr float twelveBitTolerance = 0.51f / 4095.0f;
    if (std::abs(unpacked.strikeEastSouthChart.x - 0.6f) > 1.0e-5f ||
        std::abs(unpacked.strikeEastSouthChart.y - 0.8f) > 1.0e-5f ||
        std::abs(unpacked.sedimentaryBeddingWeight - sampleInput.sedimentaryBeddingWeight) > sixBitTolerance ||
        std::abs(unpacked.columnarBasaltWeight - sampleInput.columnarBasaltWeight) > sixBitTolerance ||
        std::abs(unpacked.metamorphicFoliationWeight - sampleInput.metamorphicFoliationWeight) > sixBitTolerance ||
        std::abs(unpacked.evaporitePolygonsWeight - sampleInput.evaporitePolygonsWeight) > sixBitTolerance ||
        std::abs(unpacked.strikeCoherence - sampleInput.strikeCoherence) > twelveBitTolerance ||
        std::abs(unpacked.beddingDipRadians - sampleInput.beddingDipRadians) >
            twelveBitTolerance * static_cast<float>(0.5 * std::numbers::pi)) {
        std::fprintf(stderr, "[FAIL] PlanetSurfaceTests: Word 1 pack/unpack roundtrip exceeded tolerance\n");
        return false;
    }

    // Verify 180-degree nematic strike canonicalization and shortest-arc blending across the 0/180 degree seam.
    auto negatedInput = sampleInput;
    negatedInput.strikeEastSouthChart = -sampleInput.strikeEastSouthChart;
    if (packSurfaceChunkGeologicalStructureWord(negatedInput) != packed) {
        std::fprintf(stderr, "[FAIL] PlanetSurfaceTests: nematic strike canonicalization failed\n");
        return false;
    }
    const glm::vec4 seamFirst = packSurfaceChunkGeologicalStructureWord({.strikeEastSouthChart = {0.98f, 0.20f}});
    const glm::vec4 seamSecond = packSurfaceChunkGeologicalStructureWord({.strikeEastSouthChart = {-0.98f, 0.20f}});
    const auto midpoint =
        unpackSurfaceChunkGeologicalStructureWord(blendPackedGeologicalStructureWords(seamFirst, seamSecond, 0.5f));
    if (std::abs(midpoint.strikeEastSouthChart.x) < 0.99f || std::abs(midpoint.strikeEastSouthChart.y) > 0.05f) {
        std::fprintf(stderr, "[FAIL] PlanetSurfaceTests: nematic strike blend took long arc (%.3f, %.3f)\n",
                     static_cast<double>(midpoint.strikeEastSouthChart.x),
                     static_cast<double>(midpoint.strikeEastSouthChart.y));
        return false;
    }

    // Verify non-finite and out-of-range inputs sanitize cleanly into safe normal floats.
    const float quietNotANumber = std::numeric_limits<float>::quiet_NaN();
    const glm::vec4 sanitized = packSurfaceChunkGeologicalStructureWord({
        .strikeEastSouthChart = {0.0f, 0.0f},
        .sedimentaryBeddingWeight = quietNotANumber,
        .columnarBasaltWeight = -5.0f,
        .metamorphicFoliationWeight = 9.0f,
        .evaporitePolygonsWeight = std::numeric_limits<float>::infinity(),
        .strikeCoherence = quietNotANumber,
        .beddingDipRadians = 100.0f,
    });
    const auto unpackedSanitized = unpackSurfaceChunkGeologicalStructureWord(sanitized);
    if (!std::isfinite(sanitized.x) || !std::isfinite(sanitized.y) || !std::isfinite(sanitized.z) ||
        !std::isfinite(sanitized.w) || unpackedSanitized.sedimentaryBeddingWeight != 0.0f ||
        unpackedSanitized.columnarBasaltWeight != 0.0f || unpackedSanitized.metamorphicFoliationWeight != 1.0f ||
        unpackedSanitized.evaporitePolygonsWeight != 0.0f) {
        std::fprintf(stderr, "[FAIL] PlanetSurfaceTests: non-finite Word 1 sanitization failed\n");
        return false;
    }
    return true;
}

} // namespace

bool verifyPlanetSurface(render::device::GraphicsDevice&) {
    if (!verifyTranslucentWaterPassGeometryContract() || !verifyChunkGeologicalStructurePackingContract() ||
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
        std::optional<core::Vector3Double> nightSite{};
        if (preparedOrbital) {
            const auto sunDirection = (*preparedOrbital)->spaceSky.sunDirectionAndIrradianceScale;
            sunlitSite = core::Vector3Double{sunDirection.x, sunDirection.y, sunDirection.z};
            nightSite = core::Vector3Double{-sunDirection.x, -sunDirection.y, -sunDirection.z};
        }
        passed &= scene.planet.enterLocalSurface(sunlitSite, true, 120.0, 0.45, -0.20).has_value();
        if (const auto preparedLanded = scene.planet.prepare(false);
            preparedLanded && (*preparedLanded)->status.snapshot && (*preparedLanded)->status.snapshot->columns()) {
            const double expectedPressureScale =
                (*preparedLanded)->status.snapshot->columns()->atmosphere.surfacePressurePascals /
                simulation::columnAtmosphere::standardAtmospherePascals;
            passed &= expectedPressureScale > 0.0 &&
                      std::abs((*preparedLanded)->surfaceAtmosphericRendering.surfaceAtmosphericPressureScale -
                               expectedPressureScale) < 1.0e-9;
        } else {
            passed = false;
        }
        passed &= verifyWorkQueueBatchDeterminism(scene.planet);
        const auto renderStart = std::chrono::steady_clock::now();
        const auto landed = renderFrame("surface-landing");
        const double landedMs =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - renderStart).count();
        // Toggling orbital/flat-map daylight OFF must preserve full 3D sunlight and atmospheric sky.
        passed &= scene.planet.setDaylight(false).has_value();
        const auto landedWithFlatMapDaylight = renderFrame("surface-landing-flat-map-daylight");
        passed &= !scene.planet.view().daylight;
        passed &= scene.planet.setDaylight(true).has_value();
        // Landing on the antisolar night hemisphere must darken the surface relative to the sunlit hemisphere.
        passed &= scene.planet.enterLocalSurface(nightSite, true, 120.0, 0.45, -0.20).has_value();
        const auto landedNightSide = renderFrame("surface-landing-night-side");
        passed &= scene.planet.enterLocalSurface(sunlitSite, true, 120.0, 0.45, -0.20).has_value();
        if (landed != nullptr && landedWithFlatMapDaylight != nullptr && landedNightSide != nullptr) {
            const double groundLuminance = sampleMeanLuminance(*landed, 160, 210, 320, 120);
            const double skyLuminance = sampleMeanLuminance(*landed, 160, 20, 320, 80);
            const double flatMapDaylightGroundLuminance =
                sampleMeanLuminance(*landedWithFlatMapDaylight, 160, 210, 320, 120);
            const double flatMapDaylightSkyLuminance =
                sampleMeanLuminance(*landedWithFlatMapDaylight, 160, 20, 320, 80);
            const double nightGroundLuminance = sampleMeanLuminance(*landedNightSide, 160, 210, 320, 120);
            const std::size_t visibleChunks = scene.planet.surfaceVisibleChunkCount();
            std::printf("[planet-surface-test] landed %.1fms groundLum=%.2f skyLum=%.2f mapFlatOffGround=%.2f "
                        "mapFlatOffSky=%.2f nightGroundLum=%.2f visibleChunks=%zu heightfields=%u\n",
                        landedMs, groundLuminance, skyLuminance, flatMapDaylightGroundLuminance,
                        flatMapDaylightSkyLuminance, nightGroundLuminance, visibleChunks,
                        scene.planet.surfaceHeightfieldChunkCount());
            passed &= (visibleChunks > 20U) && (groundLuminance > 15.0) && (skyLuminance > 15.0) &&
                      (flatMapDaylightGroundLuminance > 15.0) && (flatMapDaylightSkyLuminance > 15.0) &&
                      (std::abs(flatMapDaylightGroundLuminance - groundLuminance) < 2.0) &&
                      (std::abs(flatMapDaylightSkyLuminance - skyLuminance) < 2.0) &&
                      (groundLuminance > nightGroundLuminance + 8.0);
        } else {
            passed = false;
        }

        // 2. Climb above 500 m AGL while flying laterally at bounded 120 m/s cruise.
        passed &= scene.planet.setSurfaceOrientation(0.45, 0.0).has_value();
        engine::surfaceExplorer::SurfaceMotion flight{};
        flight.forward = 1.0;
        flight.vertical = 1.0;
        flight.accelerated = true;
        passed &= scene.planet.setSurfaceCruiseSpeed(120.0).has_value();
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
    passed &= verifySurfaceStreamingStabilityAndZeroArenaChurn(headless);
    headless.shutdown();
    return passed;
}

} // namespace derivean::application::test
