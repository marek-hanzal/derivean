// Cohesive GPU contract verification suite for GPU-instanced geological surface clutter (boulders, talus blocks,
// river cobbles, cliff slabs, and rooted pebble clusters): verifies 32-byte safe-float packing, activation with
// <= 48 instanced draw batches, visible rendering delta vs bare terrain, high-altitude zero-cost early-out,
// 360-degree camera-rotation zero GPU upload, failed-submission rollback with pixel-exact recovery, and < 0.75 ms
// median GPU overhead at 1280x720.
#include "GpuContractTests.hpp"
#include "OffscreenGpuReadbackTarget.hpp"
#include "SurfaceLightingFixtures.hpp"

#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-clutter/fn/PackSurfaceClutterGpuInstances.hpp"
#include "surface-clutter/service/SurfaceClutterRenderer.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/gtc/quaternion.hpp>
#include <memory>
#include <numbers>
#include <vector>

namespace derivean::application::test {
namespace {

using namespace derivean::engine::surfaceClutter;
using namespace derivean::engine::surfaceExplorer;
using namespace derivean::render::world;

constexpr double surfaceClutterTestPlanetRadiusMeters = 6'371'000.0;

[[nodiscard]] SurfaceExplorer makeClutterTestExplorer(glm::dvec2 chartMeters, double altitudeMeters, double yawRadians,
                                                      double pitchRadians, bool flying) noexcept {
    SurfaceExplorer explorer{};
    explorer.up = glm::normalize(glm::dvec3{0.58, 0.50, 0.64});
    glm::dvec3 eastAxis{};
    glm::dvec3 northAxis{};
    engine::surfaceExplorer::detail::computeSphericalEastNorthAxes(explorer.up, eastAxis, northAxis);
    explorer.east = eastAxis;
    explorer.south = -northAxis;
    explorer.chartMeters = chartMeters;
    explorer.altitudeMeters = altitudeMeters;
    explorer.yawRadians = yawRadians;
    explorer.pitchRadians = pitchRadians;
    explorer.flying = flying;
    return explorer;
}

[[nodiscard]] SurfaceRelief buildRockyTalusGpuTestRelief(std::uint64_t revision) {
    auto sharedGrid = derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        1U, surfaceClutterTestPlanetRadiusMeters);
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = sharedGrid;
    const std::size_t cellCount = sharedGrid->totalCellCount;
    planetary->referenceRadiusMeters = surfaceClutterTestPlanetRadiusMeters;
    planetary->characteristicCellSpacingMeters = 1.0e6;
    planetary->planetSeed = 7717U;
    planetary->sourceRunIdentity = 1U;
    planetary->sourceMatterRevision = revision;
    planetary->interpolateDelaunay = true;

    constexpr double baseElevationMeters = 180.0;
    constexpr float brittleDamage = 0.55f;
    constexpr float rockySlope = 0.22f;
    planetary->cellElevationsMeters.assign(cellCount, baseElevationMeters);
    planetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(baseElevationMeters));
    planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 282.0f);
    planetary->cellMatteAlbedoRgb.assign(cellCount, glm::vec3{0.31f, 0.28f, 0.24f});
    planetary->cellPlasticDamages.assign(cellCount, brittleDamage);
    planetary->cellLiquidMassFractions.assign(cellCount, 0.0f);
    planetary->hasPlasticDamage = true;

    auto& fields = planetary->processFields;
    fields.valid = true;
    fields.hasActiveMultiscaleLandforms = true;
    fields.hasAtmosphere = true;
    fields.hasSurfaceHydrosphere = true;
    fields.referenceBaseElevationMeters = 0.0;
    fields.deformation.felsicSilicateFraction.assign(cellCount, 0.72f);
    fields.deformation.crustalThicknessMeters.assign(cellCount, 38'000.0f);
    fields.deformation.maximumIncidentEdgeDamage.assign(cellCount, brittleDamage);
    fields.deformation.signedConvergencePerSecond.assign(cellCount, 0.0f);
    fields.deformation.deviatoricShearRatePerSecond.assign(cellCount, 0.0f);
    fields.deformation.principalStrikeEast.assign(cellCount, 1.0f);
    fields.deformation.principalStrikeNorth.assign(cellCount, 0.0f);
    fields.deformation.scarpPolarityCrossStrike.assign(cellCount, 0.0f);
    fields.deformation.topographicGradientEast.assign(cellCount, rockySlope);
    fields.deformation.topographicGradientNorth.assign(cellCount, 0.0f);
    fields.cellSurfaceIronMassFraction.assign(cellCount, 0.04f);
    fields.cellBasaltFreshness.assign(cellCount, 0.0f);
    fields.cellCoarseSiliciclasticThicknessMeters.assign(cellCount, 12.0f);
    fields.cellFineSiliciclasticThicknessMeters.assign(cellCount, 2.0f);
    fields.cellCarbonateThicknessMeters.assign(cellCount, 0.0f);
    fields.cellBiogenicCarbonateThicknessMeters.assign(cellCount, 0.0f);
    fields.cellEvaporiteThicknessMeters.assign(cellCount, 0.0f);
    fields.cellSedimentLithificationFraction.assign(cellCount, 0.45f);
    fields.cellMaficVolcanicEdificeThicknessMeters.assign(cellCount, 0.0f);
    fields.cellFelsicVolcanicEdificeThicknessMeters.assign(cellCount, 0.0f);
    fields.cellGlacialErosionDepthMeters.assign(cellCount, 0.0f);
    fields.cellSoilThicknessMeters.assign(cellCount, 0.0f);
    fields.cellVegetationBiomassKilogramsPerSquareMeter.assign(cellCount, 0.0f);
    fields.cellTopographicReliefSlope.assign(cellCount, rockySlope);
    fields.cellTopographicLaplacianPerMeter.assign(cellCount, 0.0f);
    fields.cellDrainageAreaRatio.assign(cellCount, 2.0f);
    fields.drainage.grossPrecipitationMetersPerSecond.assign(cellCount, 1.5e-8f);
    fields.drainage.budykoAridityIndex.assign(cellCount, 1.4f);
    fields.drainage.runoffDischargeCubicMetersPerSecond.assign(cellCount, 0.5f);
    fields.drainage.closedBasinEvaporiteIndex.assign(cellCount, 0.0f);
    fields.drainage.equilibriumSnowIceFraction.assign(cellCount, 0.0f);
    fields.drainage.equilibriumGlacierFraction.assign(cellCount, 0.0f);
    fields.drainage.downhillFlowEast.assign(cellCount, 1.0f);
    fields.drainage.downhillFlowNorth.assign(cellCount, 0.0f);
    fields.aeolian.sandAccumulationPotential.assign(cellCount, 0.0f);
    fields.aeolian.deflationLagPotential.assign(cellCount, 0.35f);
    fields.aeolian.aerodynamicDragLengthMeters.assign(cellCount, 0.25f);
    fields.surfaceWind.windSpeedTenMetersPerSecond.assign(cellCount, 5.0f);
    fields.surfaceWind.windEastMetersPerSecond.assign(cellCount, 5.0f);
    fields.surfaceWind.windNorthMetersPerSecond.assign(cellCount, 0.0f);
    refreshPlanetarySurfaceReliefBounds(*planetary);

    SurfaceRelief relief{};
    relief.reference = makeSurfaceVoxelColumn(baseElevationMeters);
    relief.planetaryCells = std::move(planetary);
    relief.sourceRunIdentity = 1U;
    relief.sourceMatterRevision = revision;
    relief.baseRevision = revision;
    relief.revision = revision;
    return relief;
}

[[nodiscard]] bool verifyGpuInstancePackingContract() noexcept {
    SurfaceClutterInstance sampleInstance{};
    sampleInstance.chartPositionMeters = {14.25, 181.5, -9.75};
    sampleInstance.orientationChart = glm::quat{-0.8f, 0.36f, -0.48f, 0.0f};
    sampleInstance.mineralAlbedoRgb = {0.25f, 0.64f, 0.09f};
    sampleInstance.uniformScaleMeters = 1.35f;
    sampleInstance.snowCoverFraction = 0.8f;
    sampleInstance.wetnessFraction = 0.5f;
    sampleInstance.dustOrMossCollarFraction = 0.7f;
    sampleInstance.detailLayerIndex = 2U;
    sampleInstance.collarMaterialMode = 1U;

    const SurfaceClutterGpuInstance packed = packSurfaceClutterGpuInstance(sampleInstance);
    const float packedMaterialFloat = packed.orientationAndMaterial.w;
    const std::uint32_t materialBits = std::bit_cast<std::uint32_t>(packedMaterialFloat);
    const bool safeFloatValid = std::isfinite(packedMaterialFloat) && packedMaterialFloat > 0.0f &&
                                (materialBits & 0xE0000000U) == surfaceClutterMaterialSafeFloatTagBits;

    const glm::vec3 imaginary{packed.orientationAndMaterial.x, packed.orientationAndMaterial.y,
                              packed.orientationAndMaterial.z};
    const float reconstructedW = std::sqrt(std::max(1.0f - glm::dot(imaginary, imaginary), 0.0f));
    const bool quaternionCanonical = std::abs(reconstructedW - 0.8f) < 1.0e-5f &&
                                     std::abs(imaginary.x + 0.36f) < 1.0e-5f && std::abs(imaginary.y - 0.48f) < 1.0e-5f;

    const std::uint32_t unpackedLayer = (materialBits >> 22U) & 3U;
    const std::uint32_t unpackedCollarMode = (materialBits >> 27U) & 1U;
    const bool fieldsValid = unpackedLayer == 2U && unpackedCollarMode == 1U && ((materialBits >> 15U) & 15U) == 12U;

    const bool passed = safeFloatValid && quaternionCanonical && fieldsValid;
    if (!passed) {
        std::fprintf(stderr, "[surface-clutter-gpu] FAILED 32-byte safe-float packing contract.\n");
    }
    return passed;
}

[[nodiscard]] bool renderSurfaceClutterFrame(render::device::GraphicsDevice& graphicsDevice,
                                             OffscreenGpuReadbackTarget& target, PlanetSurfaceRenderer& renderer,
                                             const SpaceSkyTextures& skyTextures, const SurfaceExplorer& explorer,
                                             const SurfaceRelief& relief, const SpaceSkyLayout& skyLayout,
                                             bool clutterVisible, bool allowProgressiveStreaming) {
    SurfaceChunkStream stream{};
    updateSurfaceChunkStream(stream, explorer.chartMeters, explorer.altitudeMeters);
    PlanetSurfaceDrawOptions options{};
    options.surfaceClutterVisible = clutterVisible;
    options.allowProgressiveChunkStreaming = allowProgressiveStreaming;
    options.exposureAdaptationDeltaSeconds = 0.0f;
    options.depthTargetWidthPixels = target.widthPixels();
    options.depthTargetHeightPixels = target.heightPixels();

    auto* commands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commands == nullptr) {
        return false;
    }
    const float aspectRatio = static_cast<float>(target.widthPixels()) / static_cast<float>(target.heightPixels());
    if (!renderer.draw(commands, target.colorTexture(), target.depthTexture(), skyTextures, explorer, stream,
                       surfaceClutterTestPlanetRadiusMeters, aspectRatio, skyLayout, &relief, options)) {
        SDL_CancelGPUCommandBuffer(commands);
        renderer.finishSubmission(false);
        return false;
    }
    bool submitted = false;
    const bool completed = target.submitAndWait(commands, nullptr, &submitted);
    renderer.finishSubmission(submitted);
    return completed;
}

[[nodiscard]] std::vector<std::uint8_t> readTargetRgbBytes(const OffscreenGpuReadbackTarget& target) {
    const std::uint8_t* pixels = target.downloadAndMapPixels();
    if (pixels == nullptr) {
        return {};
    }
    std::vector<std::uint8_t> rgbBytes;
    rgbBytes.reserve(static_cast<std::size_t>(target.widthPixels()) * target.heightPixels() * 3U);
    for (std::uint32_t row = 0U; row < target.heightPixels(); ++row) {
        for (std::uint32_t column = 0U; column < target.widthPixels(); ++column) {
            const auto rgb = target.readRgb(pixels, column, row);
            rgbBytes.push_back(static_cast<std::uint8_t>(rgb[0]));
            rgbBytes.push_back(static_cast<std::uint8_t>(rgb[1]));
            rgbBytes.push_back(static_cast<std::uint8_t>(rgb[2]));
        }
    }
    target.unmapPixels();
    return rgbBytes;
}

[[nodiscard]] bool verifyCameraRotationZeroUpload(render::device::GraphicsDevice& graphicsDevice,
                                                  OffscreenGpuReadbackTarget& target, const SurfaceRelief& relief) {
    SurfaceClutterRenderer rotationRenderer{};
    if (!rotationRenderer.initialize(graphicsDevice)) {
        return false;
    }
    core::WorkQueue workerQueue{4U};

    const auto prepareAndSubmitOrientation = [&](double yawRadians, double pitchRadians,
                                                 std::size_t& uploadedBytesOut) -> bool {
        const SurfaceExplorer cameraExplorer = makeClutterTestExplorer({0.0, 0.0}, 2.5, yawRadians, pitchRadians, true);
        const SurfaceExplorerView cameraView =
            readSurfaceExplorerView(cameraExplorer, surfaceClutterTestPlanetRadiusMeters, &relief);
        auto* commands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commands == nullptr) {
            return false;
        }
        if (!rotationRenderer.prepareAndUpload(commands, cameraExplorer, cameraView,
                                               surfaceClutterTestPlanetRadiusMeters, &relief, &workerQueue, false,
                                               uploadedBytesOut)) {
            SDL_CancelGPUCommandBuffer(commands);
            rotationRenderer.finishSubmission(false);
            return false;
        }
        bool submitted = false;
        const bool completed = target.submitAndWait(commands, nullptr, &submitted);
        rotationRenderer.finishSubmission(submitted);
        return completed;
    };

    std::size_t initialUploadedBytes = 0U;
    if (!prepareAndSubmitOrientation(0.0, -0.25, initialUploadedBytes)) {
        return false;
    }
    const std::uint32_t initialInstances = rotationRenderer.uploadedInstanceCount();
    const std::size_t initialBatches = rotationRenderer.drawBatchCount();

    std::size_t rotationUploadedBytes = 0U;
    bool steadyCountsPreserved = true;
    for (int stepIndex = 0; stepIndex < 12; ++stepIndex) {
        const double yawRadians = static_cast<double>(stepIndex) * (std::numbers::pi / 6.0);
        if (!prepareAndSubmitOrientation(yawRadians, -0.25, rotationUploadedBytes)) {
            return false;
        }
        steadyCountsPreserved = steadyCountsPreserved && rotationRenderer.uploadedInstanceCount() == initialInstances &&
                                rotationRenderer.drawBatchCount() == initialBatches;
    }
    if (!prepareAndSubmitOrientation(0.25, 1.45, rotationUploadedBytes) ||
        !prepareAndSubmitOrientation(0.25, -1.45, rotationUploadedBytes)) {
        return false;
    }

    const bool passed = initialUploadedBytes > 0U && initialInstances > 0U && initialBatches > 0U &&
                        initialBatches <= surfaceClutterMaximumDrawBatchCount && rotationUploadedBytes == 0U &&
                        steadyCountsPreserved;
    std::printf("  [surface-clutter-gpu] camera-rotation-zero-upload %s instances=%u batches=%zu initUpload=%zu B "
                "rotationUpload=%zu B\n",
                passed ? "PASS" : "FAIL", initialInstances, initialBatches, initialUploadedBytes,
                rotationUploadedBytes);
    if (!passed) {
        std::fprintf(stderr, "[surface-clutter-gpu] FAILED 360-degree camera-rotation zero-GPU-upload contract.\n");
    }
    return passed;
}

[[nodiscard]] bool verifySubmissionRollbackRecovery(render::device::GraphicsDevice& graphicsDevice,
                                                    OffscreenGpuReadbackTarget& target,
                                                    const SpaceSkyTextures& skyTextures,
                                                    const SurfaceExplorer& viewExplorer, const SurfaceRelief& relief,
                                                    const SpaceSkyLayout& skyLayout) {
    PlanetSurfaceRenderer rollbackRenderer{};
    PlanetSurfaceRenderer referenceRenderer{};
    if (!rollbackRenderer.initialize(graphicsDevice) || !referenceRenderer.initialize(graphicsDevice)) {
        return false;
    }

    SurfaceChunkStream stream{};
    updateSurfaceChunkStream(stream, viewExplorer.chartMeters, viewExplorer.altitudeMeters);
    PlanetSurfaceDrawOptions options{};
    options.surfaceClutterVisible = true;
    options.allowProgressiveChunkStreaming = false;
    options.exposureAdaptationDeltaSeconds = 0.0f;
    options.depthTargetWidthPixels = target.widthPixels();
    options.depthTargetHeightPixels = target.heightPixels();
    const float aspectRatio = static_cast<float>(target.widthPixels()) / static_cast<float>(target.heightPixels());

    auto* canceledCommands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (canceledCommands == nullptr ||
        !rollbackRenderer.draw(canceledCommands, target.colorTexture(), target.depthTexture(), skyTextures,
                               viewExplorer, stream, surfaceClutterTestPlanetRadiusMeters, aspectRatio, skyLayout,
                               &relief, options)) {
        if (canceledCommands != nullptr) {
            SDL_CancelGPUCommandBuffer(canceledCommands);
        }
        rollbackRenderer.finishSubmission(false);
        return false;
    }
    SDL_CancelGPUCommandBuffer(canceledCommands);
    rollbackRenderer.finishSubmission(false);
    const bool rolledBackCleanly = rollbackRenderer.uploadedSurfaceClutterInstanceCount() == 0U &&
                                   rollbackRenderer.surfaceClutterDrawBatchCount() == 0U;

    if (!renderSurfaceClutterFrame(graphicsDevice, target, rollbackRenderer, skyTextures, viewExplorer, relief,
                                   skyLayout, true, false)) {
        return false;
    }
    const auto recoveredRgb = readTargetRgbBytes(target);
    const std::uint32_t recoveredInstances = rollbackRenderer.uploadedSurfaceClutterInstanceCount();
    const std::size_t recoveredBatches = rollbackRenderer.surfaceClutterDrawBatchCount();

    if (!renderSurfaceClutterFrame(graphicsDevice, target, referenceRenderer, skyTextures, viewExplorer, relief,
                                   skyLayout, true, false)) {
        return false;
    }
    const auto referenceRgb = readTargetRgbBytes(target);

    int maximumChannelDifference = 0;
    if (recoveredRgb.size() == referenceRgb.size() && !recoveredRgb.empty()) {
        for (std::size_t index = 0U; index < recoveredRgb.size(); ++index) {
            maximumChannelDifference =
                std::max(maximumChannelDifference,
                         std::abs(static_cast<int>(recoveredRgb[index]) - static_cast<int>(referenceRgb[index])));
        }
    } else {
        maximumChannelDifference = 255;
    }

    const bool passed = rolledBackCleanly && recoveredInstances > 0U &&
                        recoveredInstances == referenceRenderer.uploadedSurfaceClutterInstanceCount() &&
                        recoveredBatches == referenceRenderer.surfaceClutterDrawBatchCount() &&
                        maximumChannelDifference == 0;
    std::printf("  [surface-clutter-gpu] submission-rollback %s rolledBack=%d instances=%u batches=%zu "
                "maxChannelDiff=%d\n",
                passed ? "PASS" : "FAIL", rolledBackCleanly ? 1 : 0, recoveredInstances, recoveredBatches,
                maximumChannelDifference);
    if (!passed) {
        std::fprintf(stderr, "[surface-clutter-gpu] FAILED submission rollback pixel-exact recovery.\n");
    }
    return passed;
}

[[nodiscard]] bool verifyGpuOverhead1280By720(render::device::GraphicsDevice& graphicsDevice,
                                              const SpaceSkyTextures& skyTextures, const SurfaceExplorer& viewExplorer,
                                              const SurfaceRelief& relief, const SpaceSkyLayout& skyLayout) {
    OffscreenGpuReadbackTarget benchmarkTarget{};
    PlanetSurfaceRenderer bareRenderer{};
    PlanetSurfaceRenderer clutterRenderer{};
    if (!benchmarkTarget.initialize(graphicsDevice, 1280U, 720U, true) || !bareRenderer.initialize(graphicsDevice) ||
        !clutterRenderer.initialize(graphicsDevice)) {
        return false;
    }

    SurfaceChunkStream stream{};
    updateSurfaceChunkStream(stream, viewExplorer.chartMeters, viewExplorer.altitudeMeters);
    const float aspectRatio =
        static_cast<float>(benchmarkTarget.widthPixels()) / static_cast<float>(benchmarkTarget.heightPixels());

    const auto measurePipelinedMilliseconds = [&](PlanetSurfaceRenderer& benchmarkRenderer, bool clutterVisible,
                                                  int frameCount) -> double {
        PlanetSurfaceDrawOptions options{};
        options.surfaceClutterVisible = clutterVisible;
        options.allowProgressiveChunkStreaming = false;
        options.exposureAdaptationDeltaSeconds = 0.0f;
        options.depthTargetWidthPixels = benchmarkTarget.widthPixels();
        options.depthTargetHeightPixels = benchmarkTarget.heightPixels();

        SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
        SDL_GPUFence* lastFence = nullptr;
        const auto started = std::chrono::steady_clock::now();
        for (int frameIndex = 0; frameIndex < frameCount; ++frameIndex) {
            auto* commands = SDL_AcquireGPUCommandBuffer(gpuDevice);
            if (commands == nullptr ||
                !benchmarkRenderer.draw(commands, benchmarkTarget.colorTexture(), benchmarkTarget.depthTexture(),
                                        skyTextures, viewExplorer, stream, surfaceClutterTestPlanetRadiusMeters,
                                        aspectRatio, skyLayout, &relief, options)) {
                if (commands != nullptr) {
                    SDL_CancelGPUCommandBuffer(commands);
                }
                benchmarkRenderer.finishSubmission(false);
                if (lastFence != nullptr) {
                    SDL_ReleaseGPUFence(gpuDevice, lastFence);
                }
                return 999.0;
            }
            if (frameIndex + 1 == frameCount) {
                lastFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
                benchmarkRenderer.finishSubmission(lastFence != nullptr);
            } else {
                const bool submitted = SDL_SubmitGPUCommandBuffer(commands);
                benchmarkRenderer.finishSubmission(submitted);
                if (!submitted) {
                    return 999.0;
                }
            }
        }
        if (lastFence == nullptr || !SDL_WaitForGPUFences(gpuDevice, true, &lastFence, 1U)) {
            if (lastFence != nullptr) {
                SDL_ReleaseGPUFence(gpuDevice, lastFence);
            }
            return 999.0;
        }
        const double elapsedMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
        SDL_ReleaseGPUFence(gpuDevice, lastFence);
        return elapsedMilliseconds / static_cast<double>(frameCount);
    };

    if (measurePipelinedMilliseconds(bareRenderer, false, 4) > 500.0 ||
        measurePipelinedMilliseconds(clutterRenderer, true, 4) > 500.0 ||
        measurePipelinedMilliseconds(clutterRenderer, true, 16) > 500.0) {
        return false;
    }

    std::array<double, 9U> bareSamples{};
    std::array<double, 9U> clutterSamples{};
    for (std::size_t sampleIndex = 0U; sampleIndex < bareSamples.size(); ++sampleIndex) {
        bareSamples[sampleIndex] = measurePipelinedMilliseconds(bareRenderer, false, 8);
        clutterSamples[sampleIndex] = measurePipelinedMilliseconds(clutterRenderer, true, 8);
    }
    std::ranges::sort(bareSamples);
    std::ranges::sort(clutterSamples);

    const double bareMedianMilliseconds = bareSamples[bareSamples.size() / 2U];
    const double clutterMedianMilliseconds = clutterSamples[clutterSamples.size() / 2U];
    const double clutterOverheadMedianMilliseconds = clutterMedianMilliseconds - bareMedianMilliseconds;
    const std::uint32_t instances = clutterRenderer.uploadedSurfaceClutterInstanceCount();
    const std::size_t batches = clutterRenderer.surfaceClutterDrawBatchCount();

    const bool passed = instances > 0U && batches > 0U && batches <= surfaceClutterMaximumDrawBatchCount &&
                        clutterOverheadMedianMilliseconds < 0.75;
    std::printf("  [surface-clutter-gpu] perf-1280x720 %s bareMed=%.3f ms clutterMed=%.3f ms medianDelta=%+.3f ms "
                "(instances=%u batches=%zu encode=%.3f ms)\n",
                passed ? "PASS" : "FAIL", bareMedianMilliseconds, clutterMedianMilliseconds,
                clutterOverheadMedianMilliseconds, instances, batches, clutterRenderer.lastGpuEncodeMilliseconds());
    if (!passed) {
        std::fprintf(stderr, "[surface-clutter-gpu] FAILED < 0.75 ms median GPU overhead budget (delta=%.3f ms).\n",
                     clutterOverheadMedianMilliseconds);
    }
    return passed;
}

} // namespace

bool verifySurfaceClutterGpu(render::device::GraphicsDevice& graphicsDevice) {
    if (graphicsDevice.deviceHandle() == nullptr || !verifyGpuInstancePackingContract()) {
        return false;
    }

    constexpr std::uint32_t inspectionWidthPixels = 640U;
    constexpr std::uint32_t inspectionHeightPixels = 360U;
    OffscreenGpuReadbackTarget inspectionTarget{};
    PlanetSurfaceRenderer renderer{};
    SpaceSkyTextures skyTextures{};
    if (!inspectionTarget.initialize(graphicsDevice, inspectionWidthPixels, inspectionHeightPixels, true) ||
        !renderer.initialize(graphicsDevice) || !skyTextures.initialize(graphicsDevice)) {
        return false;
    }

    const SurfaceRelief rockyRelief = buildRockyTalusGpuTestRelief(41U);
    const SurfaceExplorer groundExplorer = makeClutterTestExplorer({0.0, 0.0}, 2.5, 0.35, -0.28, true);
    const double sunElevationRadians = 32.0 * std::numbers::pi / 180.0;
    const glm::dvec3 obliqueSun = glm::normalize(groundExplorer.east * std::cos(sunElevationRadians) * 0.85 -
                                                 groundExplorer.south * std::cos(sunElevationRadians) * 0.52 +
                                                 groundExplorer.up * std::sin(sunElevationRadians));
    const SpaceSkyLayout obliqueSky = makeDirectionalSunSkyLayout(obliqueSun);

    // 1. Bare terrain vs active clutter visual delta + <= 48 batch contract + steady zero-upload check.
    if (!renderSurfaceClutterFrame(graphicsDevice, inspectionTarget, renderer, skyTextures, groundExplorer, rockyRelief,
                                   obliqueSky, false, false)) {
        return false;
    }
    const auto bareRgb = readTargetRgbBytes(inspectionTarget);

    if (!renderSurfaceClutterFrame(graphicsDevice, inspectionTarget, renderer, skyTextures, groundExplorer, rockyRelief,
                                   obliqueSky, true, false)) {
        return false;
    }
    const std::uint32_t activeInstances = renderer.uploadedSurfaceClutterInstanceCount();
    const std::size_t activeBatches = renderer.surfaceClutterDrawBatchCount();
    const std::size_t activeTiles = renderer.visibleSurfaceClutterTileCount();
    const auto clutterRgb = readTargetRgbBytes(inspectionTarget);

    if (!renderSurfaceClutterFrame(graphicsDevice, inspectionTarget, renderer, skyTextures, groundExplorer, rockyRelief,
                                   obliqueSky, true, false)) {
        return false;
    }
    const std::size_t steadyUploadedBytes = renderer.lastUploadedGeometryBytes();

    double meanAbsoluteLuminanceDelta = 0.0;
    if (bareRgb.size() == clutterRgb.size() && !bareRgb.empty()) {
        double sumDelta = 0.0;
        const std::size_t pixelCount = bareRgb.size() / 3U;
        for (std::size_t pixelIndex = 0U; pixelIndex < pixelCount; ++pixelIndex) {
            const std::size_t offset = pixelIndex * 3U;
            const double bareLuminance =
                0.2126 * bareRgb[offset] + 0.7152 * bareRgb[offset + 1U] + 0.0722 * bareRgb[offset + 2U];
            const double clutterLuminance =
                0.2126 * clutterRgb[offset] + 0.7152 * clutterRgb[offset + 1U] + 0.0722 * clutterRgb[offset + 2U];
            sumDelta += std::abs(clutterLuminance - bareLuminance);
        }
        meanAbsoluteLuminanceDelta = sumDelta / static_cast<double>(pixelCount);
    }

    // 2. High-altitude (> 260 m) zero-cost early-out check.
    const SurfaceExplorer highAltitudeExplorer = makeClutterTestExplorer({0.0, 0.0}, 320.0, 0.35, -0.45, true);
    if (!renderSurfaceClutterFrame(graphicsDevice, inspectionTarget, renderer, skyTextures, highAltitudeExplorer,
                                   rockyRelief, obliqueSky, true, false)) {
        return false;
    }
    const bool highAltitudeZeroCost = renderer.uploadedSurfaceClutterInstanceCount() == 0U &&
                                      renderer.surfaceClutterDrawBatchCount() == 0U &&
                                      renderer.visibleSurfaceClutterTileCount() == 0U;

    const bool activationPassed =
        activeInstances > 0U && activeBatches > 0U && activeBatches <= surfaceClutterMaximumDrawBatchCount &&
        activeTiles > 0U && steadyUploadedBytes == 0U && meanAbsoluteLuminanceDelta > 0.05 && highAltitudeZeroCost;
    std::printf("  [surface-clutter-gpu] activation %s tiles=%zu instances=%u batches=%zu steadyUpload=%zu B "
                "deltaVsBare=%.3f highAltZero=%d\n",
                activationPassed ? "PASS" : "FAIL", activeTiles, activeInstances, activeBatches, steadyUploadedBytes,
                meanAbsoluteLuminanceDelta, highAltitudeZeroCost ? 1 : 0);
    if (!activationPassed) {
        std::fprintf(stderr, "[surface-clutter-gpu] FAILED clutter activation, visual delta, or high-altitude gate.\n");
        return false;
    }

    // 3. Pure 360-degree camera rotation zero upload, failed-submission rollback, and 1280x720 GPU budget.
    return verifyCameraRotationZeroUpload(graphicsDevice, inspectionTarget, rockyRelief) &&
           verifySubmissionRollbackRecovery(graphicsDevice, inspectionTarget, skyTextures, groundExplorer, rockyRelief,
                                            obliqueSky) &&
           verifyGpuOverhead1280By720(graphicsDevice, skyTextures, groundExplorer, rockyRelief, obliqueSky);
}

} // namespace derivean::application::test
