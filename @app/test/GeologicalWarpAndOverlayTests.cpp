// Cohesive Metal GPU contract suite for Slice 4.4 (#97): rate-independent bit-identical geological time-warp across warp speeds and
// frame budgets, authoritative GPU diagnostic map overlays (3D globe & 2:1 flat map), area-weighted elevation histogram
// invariants, same-seed GPU A/B ablation comparison (#144), orbital warp rollback (#107), and Pass 2 macOS arm64 / Metal performance profiling (2177 lines).
#include "frame/fn/ResolveGpuFrameSubmission.hpp"
#include "AblationExperimentDurationContractTests.hpp"
#include "GpuContractTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "camera/type/OrbitalDiagnosticOverlayMode.hpp"
#include "gpu/type/GpuPlanetCellState.hpp"
#include "gpu/type/GpuPlanetMantleLayerState.hpp"
#include "planet/fn/ComputeElevationHistogram.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/type/PlanetDiagnostics.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"
#include "world/inspection/fn/BuildFrameDiagnosticReport.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "world/type/FrameDiagnosticReport.hpp"
#include "world/service/WorldRenderer.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <glm/geometric.hpp>
#include <span>
#include <utility>
#include <vector>

namespace derivean::application::test {

namespace {

constexpr double kSecondsPerJulianYear = 365.25 * 86400.0;

struct OrbitalOverlayPixelSummary {
    double meanRed = 0.0;
    double meanGreen = 0.0;
    double meanBlue = 0.0;
    double colorStandardDeviation = 0.0;
    double meanChromaSpread = 0.0;
    std::uint32_t nonBackgroundPixelCount = 0U;
};

struct AblationArmSnapshot {
    simulation::planet::PlanetDiagnostics diagnostics{};
    simulation::planet::FieldDistributionSummary chemicalCrustMeters{};
    simulation::planet::FieldDistributionSummary lithosphereMeters{};
    simulation::planet::FieldDistributionSummary upperMantleTemperatureKelvin{};
    simulation::planet::FieldDistributionSummary crustDensityKilogramsPerCubicMeter{};
    simulation::planet::FieldDistributionSummary surfaceElevationMeters{};
};

engine::world::SimulationWorldState createOrbitalWorldWithSeed(std::uint64_t randomSeed) {
    engine::world::SimulationWorldState worldState = engine::world::createInitialSimulationWorld(randomSeed);
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::OrbitalGlobe);
    worldState.cameraState.orbitalDistanceUnits = 16.0f;
    worldState.cameraState.orbitalAzimuthRadians = 0.45f;
    worldState.cameraState.orbitalElevationRadians = 0.25f;
    worldState.cameraState.orbitalFlatMapEnabled = false;
    worldState.cameraState.orbitalUnlitEnabled = false;
    worldState.cameraState.orbitalDiagnosticOverlayMode = engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface;
    worldState.isSimulationPaused = true;
    return worldState;
}

bool advanceDiscreteGeologicalDuration(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    double durationYears,
    std::uint32_t maximumMacroStepsPerFrame
) {
    worldState.isSimulationPaused = true;
    worldState.orbitalWarpRateSecondsPerRealSecond = 0.0;
    engine::world::queueOrbitalTimeWarpDuration(worldState, durationYears * kSecondsPerJulianYear);
    while (worldState.pendingOrbitalWarpSeconds > 1.0e-6) {
        const double remainingBeforeDispatch = worldState.pendingOrbitalWarpSeconds;
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            return false;
        }
        const std::uint32_t dispatchedSteps = simulationEngine.dispatchOrbitalTimeWarpBudget(
            commandBuffer, worldState, 0.0, maximumMacroStepsPerFrame
        );
        SDL_GPUFence* submittedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        simulationEngine.trackSubmittedFence(submittedFence, false, &worldState);
        if (submittedFence == nullptr) {
            return false;
        }
        if (dispatchedSteps == 0U || worldState.pendingOrbitalWarpSeconds >= remainingBeforeDispatch) {
            // Sub-quantum geological credit is intentionally held in pendingOrbitalWarpSeconds until
            // a full canonical epoch quantum accumulates (e.g. +100y beyond 10 ky).
            break;
        }
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    return true;
}

bool advanceContinuousOrbitalWarp(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    double warpRateYearsPerRealSecond,
    double frameDeltaSeconds,
    std::uint32_t frameCount,
    std::uint32_t maximumMacroStepsPerFrame
) {
    worldState.isSimulationPaused = false;
    engine::world::setOrbitalWarpRate(worldState, warpRateYearsPerRealSecond * kSecondsPerJulianYear);
    for (std::uint32_t frameIndex = 0U; frameIndex < frameCount; ++frameIndex) {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            return false;
        }
        simulationEngine.dispatchOrbitalTimeWarpBudget(
            commandBuffer, worldState, frameDeltaSeconds, maximumMacroStepsPerFrame
        );
        if (!SDL_SubmitGPUCommandBuffer(commandBuffer)) {
            return false;
        }
    }
    while (worldState.pendingOrbitalWarpSeconds > 1.0e-3) {
        const double remainingBeforeDispatch = worldState.pendingOrbitalWarpSeconds;
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            return false;
        }
        const std::uint32_t dispatchedSteps = simulationEngine.dispatchOrbitalTimeWarpBudget(
            commandBuffer, worldState, 0.0, maximumMacroStepsPerFrame
        );
        if (!SDL_SubmitGPUCommandBuffer(commandBuffer)) {
            return false;
        }
        if (dispatchedSteps == 0U || worldState.pendingOrbitalWarpSeconds >= remainingBeforeDispatch) {
            break;
        }
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    return true;
}

struct PlanetBufferComparisonMetrics {
    std::uint32_t differingPlanetCellCount = 0U;
    std::uint32_t differingMantleColumnCount = 0U;
    double maximumSurfaceTemperatureDifferenceKelvin = 0.0;
    bool isBitIdentical = false;
};

PlanetBufferComparisonMetrics comparePlanetAndMantleBuffersDetailed(
    const std::vector<engine::gpu::GpuPlanetCellState>& firstPlanetStates,
    const std::vector<engine::gpu::GpuPlanetMantleLayerState>& firstMantleStates,
    const std::vector<engine::gpu::GpuPlanetCellState>& secondPlanetStates,
    const std::vector<engine::gpu::GpuPlanetMantleLayerState>& secondMantleStates
) noexcept {
    PlanetBufferComparisonMetrics metrics{};
    if (firstPlanetStates.size() != secondPlanetStates.size() ||
        firstMantleStates.size() != secondMantleStates.size() ||
        firstPlanetStates.empty() || firstMantleStates.empty()) {
        return metrics;
    }
    const bool planetBuffersEqual =
        std::memcmp(
            firstPlanetStates.data(),
            secondPlanetStates.data(),
            firstPlanetStates.size() * sizeof(engine::gpu::GpuPlanetCellState)
        ) == 0;
    const bool mantleBuffersEqual =
        std::memcmp(
            firstMantleStates.data(),
            secondMantleStates.data(),
            firstMantleStates.size() * sizeof(engine::gpu::GpuPlanetMantleLayerState)
        ) == 0;
    metrics.isBitIdentical = planetBuffersEqual && mantleBuffersEqual;
    for (std::size_t cellIndex = 0U; cellIndex < firstPlanetStates.size(); ++cellIndex) {
        if (std::memcmp(
                &firstPlanetStates[cellIndex],
                &secondPlanetStates[cellIndex],
                sizeof(engine::gpu::GpuPlanetCellState)
            ) != 0) {
            ++metrics.differingPlanetCellCount;
        }
        if (std::memcmp(
                &firstMantleStates[cellIndex],
                &secondMantleStates[cellIndex],
                sizeof(engine::gpu::GpuPlanetMantleLayerState)
            ) != 0) {
            ++metrics.differingMantleColumnCount;
        }
        const double temperatureDifferenceKelvin = std::abs(
            static_cast<double>(firstPlanetStates[cellIndex].temperatureKelvin) -
            static_cast<double>(secondPlanetStates[cellIndex].temperatureKelvin)
        );
        metrics.maximumSurfaceTemperatureDifferenceKelvin =
            std::max(metrics.maximumSurfaceTemperatureDifferenceKelvin, temperatureDifferenceKelvin);
    }
    return metrics;
}

bool comparePlanetAndMantleBuffersBitIdentical(
    const std::vector<engine::gpu::GpuPlanetCellState>& firstPlanetStates,
    const std::vector<engine::gpu::GpuPlanetMantleLayerState>& firstMantleStates,
    const std::vector<engine::gpu::GpuPlanetCellState>& secondPlanetStates,
    const std::vector<engine::gpu::GpuPlanetMantleLayerState>& secondMantleStates
) noexcept {
    return comparePlanetAndMantleBuffersDetailed(
        firstPlanetStates, firstMantleStates, secondPlanetStates, secondMantleStates
    ).isBitIdentical;
}

bool verifyElevationHistogramInvariants(
    const simulation::planet::ElevationHistogram& histogram,
    const char* stageLabel
) noexcept {
    double binFractionSum = 0.0;
    for (std::uint32_t binIndex = 0U; binIndex < simulation::planet::kElevationHistogramBinCount; ++binIndex) {
        const double binFraction = histogram.binAreaFractions[binIndex];
        if (!std::isfinite(binFraction) || binFraction < -1.0e-12 || binFraction > 1.0 + 1.0e-12) {
            std::fprintf(stderr, "[test-gpu] FAILED (#97 histogram %s): invalid bin fraction %.6f\n", stageLabel, binFraction);
            return false;
        }
        binFractionSum += binFraction;
    }
    const bool areaConserved =
        std::abs(histogram.totalSurfaceAreaFraction - 1.0) < 1.0e-9 &&
        std::abs(binFractionSum - 1.0) < 1.0e-9;
    const bool quantilesOrdered =
        std::isfinite(histogram.minimumElevationMeters) &&
        std::isfinite(histogram.maximumElevationMeters) &&
        std::isfinite(histogram.meanElevationMeters) &&
        histogram.minimumElevationMeters <= histogram.percentile10ElevationMeters + 1.0e-9 &&
        histogram.percentile10ElevationMeters <= histogram.percentile50ElevationMeters + 1.0e-9 &&
        histogram.percentile50ElevationMeters <= histogram.percentile90ElevationMeters + 1.0e-9 &&
        histogram.percentile90ElevationMeters <= histogram.maximumElevationMeters + 1.0e-9 &&
        histogram.minimumElevationMeters <= histogram.meanElevationMeters + 1.0e-9 &&
        histogram.meanElevationMeters <= histogram.maximumElevationMeters + 1.0e-9;
    if (!areaConserved || !quantilesOrdered) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#97 histogram %s): areaSum=%.12f min=%.2f p10=%.2f p50=%.2f mean=%.2f p90=%.2f max=%.2f\n",
            stageLabel,
            binFractionSum,
            histogram.minimumElevationMeters,
            histogram.percentile10ElevationMeters,
            histogram.percentile50ElevationMeters,
            histogram.meanElevationMeters,
            histogram.percentile90ElevationMeters,
            histogram.maximumElevationMeters
        );
        return false;
    }
    return true;
}

bool renderOrbitalOverlayAndSummarize(
    const render::device::GraphicsDevice& graphicsDevice,
    render::world::WorldRenderer& worldRenderer,
    const render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    SDL_GPUTexture* offscreenColorTexture,
    SDL_GPUTexture* offscreenDepthTexture,
    SDL_GPUTransferBuffer* downloadTransferBuffer,
    std::uint32_t imageWidth,
    std::uint32_t imageHeight,
    bool isFlatMap,
    engine::camera::OrbitalDiagnosticOverlayMode overlayMode,
    OrbitalOverlayPixelSummary& outputSummary
) {
    worldState.cameraState.orbitalFlatMapEnabled = isFlatMap;
    worldState.cameraState.orbitalDiagnosticOverlayMode = overlayMode;

    const float aspectRatio = static_cast<float>(imageWidth) / static_cast<float>(imageHeight);
    const glm::mat4 projectionMatrix = engine::camera::computeReversedZProjectionMatrix(
        worldState.cameraState.verticalFieldOfViewRadians, aspectRatio, 0.08f, 400000.0f
    );
    const glm::mat4 viewMatrix =
        engine::camera::computeCameraViewMatrix(worldState.cameraState, engine::camera::ViewMode::OrbitalGlobe);
    const glm::vec3 cameraPosition =
        engine::camera::computeActiveCameraPosition(worldState.cameraState, engine::camera::ViewMode::OrbitalGlobe);

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr) {
        return false;
    }
    worldRenderer.drawWorld(
        commandBuffer,
        offscreenColorTexture,
        offscreenDepthTexture,
        {imageWidth, imageHeight},
        simulationEngine,
        worldState,
        projectionMatrix * viewMatrix,
        cameraPosition,
        glm::normalize(glm::vec3{0.55f, 0.72f, 0.42f})
    );

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    SDL_GPUTextureRegion sourceRegion{};
    sourceRegion.texture = offscreenColorTexture;
    sourceRegion.w = imageWidth;
    sourceRegion.h = imageHeight;
    sourceRegion.d = 1U;
    SDL_GPUTextureTransferInfo destinationTransfer{};
    destinationTransfer.transfer_buffer = downloadTransferBuffer;
    destinationTransfer.pixels_per_row = imageWidth;
    destinationTransfer.rows_per_layer = imageHeight;
    SDL_DownloadFromGPUTexture(copyPass, &sourceRegion, &destinationTransfer);
    SDL_EndGPUCopyPass(copyPass);

    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    worldRenderer.resolveHorizonSubmission(commandBuffer, fence != nullptr);
    if (fence == nullptr) {
        return false;
    }
    SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
    SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);

    const auto* mappedBytes = static_cast<const std::uint8_t*>(
        SDL_MapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadTransferBuffer, false)
    );
    if (mappedBytes == nullptr) {
        return false;
    }

    const bool isBlueGreenRedAlpha =
        (graphicsDevice.swapchainFormat() == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM ||
         graphicsDevice.swapchainFormat() == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM_SRGB);

    // Sample central orbital viewport region (excluding outer space corners on 3D globe).
    const std::uint32_t startColumn = isFlatMap ? (imageWidth / 8U) : (imageWidth * 5U / 16U);
    const std::uint32_t endColumn = isFlatMap ? (imageWidth * 7U / 8U) : (imageWidth * 11U / 16U);
    const std::uint32_t startRow = isFlatMap ? (imageHeight / 8U) : (imageHeight * 3U / 16U);
    const std::uint32_t endRow = isFlatMap ? (imageHeight * 7U / 8U) : (imageHeight * 13U / 16U);

    double sumRed = 0.0;
    double sumGreen = 0.0;
    double sumBlue = 0.0;
    double sumRedSquared = 0.0;
    double sumGreenSquared = 0.0;
    double sumBlueSquared = 0.0;
    double sumChroma = 0.0;
    std::uint32_t nonBackgroundCount = 0U;

    for (std::uint32_t rowIndex = startRow; rowIndex < endRow; ++rowIndex) {
        for (std::uint32_t columnIndex = startColumn; columnIndex < endColumn; ++columnIndex) {
            const std::size_t pixelOffset = (static_cast<std::size_t>(rowIndex) * imageWidth + columnIndex) * 4U;
            const double redValue = static_cast<double>(
                isBlueGreenRedAlpha ? mappedBytes[pixelOffset + 2U] : mappedBytes[pixelOffset + 0U]
            );
            const double greenValue = static_cast<double>(mappedBytes[pixelOffset + 1U]);
            const double blueValue = static_cast<double>(
                isBlueGreenRedAlpha ? mappedBytes[pixelOffset + 0U] : mappedBytes[pixelOffset + 2U]
            );
            const double channelMaximum = std::max(redValue, std::max(greenValue, blueValue));
            const double channelMinimum = std::min(redValue, std::min(greenValue, blueValue));
            if (channelMaximum < 8.0) {
                continue;
            }
            sumRed += redValue;
            sumGreen += greenValue;
            sumBlue += blueValue;
            sumRedSquared += redValue * redValue;
            sumGreenSquared += greenValue * greenValue;
            sumBlueSquared += blueValue * blueValue;
            sumChroma += (channelMaximum - channelMinimum);
            ++nonBackgroundCount;
        }
    }
    SDL_UnmapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadTransferBuffer);

    outputSummary = OrbitalOverlayPixelSummary{};
    outputSummary.nonBackgroundPixelCount = nonBackgroundCount;
    if (nonBackgroundCount > 0U) {
        const double reciprocalCount = 1.0 / static_cast<double>(nonBackgroundCount);
        outputSummary.meanRed = sumRed * reciprocalCount;
        outputSummary.meanGreen = sumGreen * reciprocalCount;
        outputSummary.meanBlue = sumBlue * reciprocalCount;
        const double varianceRed = std::max(0.0, sumRedSquared * reciprocalCount - outputSummary.meanRed * outputSummary.meanRed);
        const double varianceGreen = std::max(0.0, sumGreenSquared * reciprocalCount - outputSummary.meanGreen * outputSummary.meanGreen);
        const double varianceBlue = std::max(0.0, sumBlueSquared * reciprocalCount - outputSummary.meanBlue * outputSummary.meanBlue);
        outputSummary.colorStandardDeviation = std::sqrt((varianceRed + varianceGreen + varianceBlue) / 3.0);
        outputSummary.meanChromaSpread = sumChroma * reciprocalCount;
    }
    return true;
}

double computeColorDistanceRgb(
    const OrbitalOverlayPixelSummary& firstSummary,
    const OrbitalOverlayPixelSummary& secondSummary
) noexcept {
    const double deltaRed = firstSummary.meanRed - secondSummary.meanRed;
    const double deltaGreen = firstSummary.meanGreen - secondSummary.meanGreen;
    const double deltaBlue = firstSummary.meanBlue - secondSummary.meanBlue;
    return std::sqrt(deltaRed * deltaRed + deltaGreen * deltaGreen + deltaBlue * deltaBlue);
}

bool runAblationArmForTest(
    const render::device::GraphicsDevice& graphicsDevice,
    std::uint64_t randomSeed,
    double durationYears,
    bool enableDifferentiationAndIsostasy,
    bool enableMantleConvectionAndPlumes,
    AblationArmSnapshot& outputSnapshot
) {
    engine::world::SimulationWorldState worldState = createOrbitalWorldWithSeed(randomSeed);
    worldState.planetConfiguration.interiorConfiguration.enableDifferentiationAndIsostasy = enableDifferentiationAndIsostasy;
    worldState.planetConfiguration.physicsToggles.enableDifferentiationAndIsostasy = enableDifferentiationAndIsostasy;
    worldState.planetConfiguration.interiorConfiguration.enableMantleConvectionAndPlumes = enableMantleConvectionAndPlumes;
    worldState.planetConfiguration.physicsToggles.enableMantleConvectionAndPlumes = enableMantleConvectionAndPlumes;
    worldState.initialPlanetState =
        simulation::planet::initializePlanetState(worldState.planetGrid, worldState.planetConfiguration);
    worldState.currentPlanetState = worldState.initialPlanetState;

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }
    const bool evolved = advanceDiscreteGeologicalDuration(graphicsDevice, simulationEngine, worldState, durationYears, 128U);
    const bool synced = evolved && simulationEngine.syncCurrentPlanetStateBlocking(worldState);
    simulationEngine.shutdown();
    if (!synced) {
        return false;
    }

    const std::size_t cellCount = worldState.planetGrid.totalCellCount;
    const auto cellAreasSpan = std::span<const double>(worldState.planetGrid.cellAreasSquareMeters.data(), cellCount);
    const auto& currentState = worldState.currentPlanetState;
    const double initialMantleTemperatureKelvin =
        worldState.planetConfiguration.interiorConfiguration.initialMantlePotentialTemperatureKelvin;
    const double referenceFluidDepthMeters = worldState.planetConfiguration.referenceFluidDepthMeters;
    std::vector<double> upperMantleTemperaturesKelvin(cellCount, initialMantleTemperatureKelvin);
    std::vector<double> surfaceElevationsMeters(cellCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        upperMantleTemperaturesKelvin[cellIndex] =
            initialMantleTemperatureKelvin + currentState.mantleTemperatureDeltaKelvin[cellIndex];
        surfaceElevationsMeters[cellIndex] =
            (currentState.bedrockElevationMeters[cellIndex] + currentState.fluidDepthMeters[cellIndex]) -
            referenceFluidDepthMeters;
    }

    outputSnapshot = AblationArmSnapshot{};
    outputSnapshot.diagnostics = worldState.latestPlanetDiagnostics;
    outputSnapshot.chemicalCrustMeters = simulation::planet::computeAreaWeightedFieldSummary(
        currentState.chemicalCrustThicknessMeters, cellAreasSpan
    );
    outputSnapshot.lithosphereMeters = simulation::planet::computeAreaWeightedFieldSummary(
        currentState.lithosphereThicknessMeters, cellAreasSpan
    );
    outputSnapshot.upperMantleTemperatureKelvin = simulation::planet::computeAreaWeightedFieldSummary(
        upperMantleTemperaturesKelvin, cellAreasSpan
    );
    outputSnapshot.crustDensityKilogramsPerCubicMeter = simulation::planet::computeAreaWeightedFieldSummary(
        currentState.crustBulkDensityKilogramsPerCubicMeter, cellAreasSpan
    );
    outputSnapshot.surfaceElevationMeters = simulation::planet::computeAreaWeightedFieldSummary(
        surfaceElevationsMeters, cellAreasSpan
    );
    return true;
}

bool verifyOrbitalTimeWarpSubmissionRollback107(const render::device::GraphicsDevice& graphicsDevice) {
    // 1) Discrete orbital warp (+100y, 8 macro steps per frame): cancel a mid-warp command buffer via
    // SDL_CancelGPUCommandBuffer + trackSubmittedFence(nullptr, false, &worldState), verify host clock,
    // pendingOrbitalWarpSeconds, orbitalMacroEpoch, and active GPU planet buffer roll back atomically,
    // then retry and verify bit-identical planet + mantle buffers against a clean uninterrupted warp run.
    {
        render::simulation::GpuSimulationEngine cleanDiscreteEngine;
        engine::world::SimulationWorldState cleanDiscreteWorld = createOrbitalWorldWithSeed(42ULL);
        render::simulation::GpuSimulationEngine cancelledDiscreteEngine;
        engine::world::SimulationWorldState cancelledDiscreteWorld = createOrbitalWorldWithSeed(42ULL);
        if (!cleanDiscreteEngine.initialize(graphicsDevice, cleanDiscreteWorld) ||
            !cancelledDiscreteEngine.initialize(graphicsDevice, cancelledDiscreteWorld)) {
            cleanDiscreteEngine.shutdown();
            cancelledDiscreteEngine.shutdown();
            std::fprintf(stderr, "[test-gpu] FAILED (#107 orbital warp discrete rollback): initialize failed.\n");
            return false;
        }

        constexpr double targetDiscreteYears = 100.0;
        engine::world::queueOrbitalTimeWarpDuration(cleanDiscreteWorld, targetDiscreteYears * kSecondsPerJulianYear);
        engine::world::queueOrbitalTimeWarpDuration(cancelledDiscreteWorld, targetDiscreteYears * kSecondsPerJulianYear);

        while (cleanDiscreteWorld.pendingOrbitalWarpSeconds > 1.0e-6) {
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            const std::uint32_t executedSteps =
                cleanDiscreteEngine.dispatchOrbitalTimeWarpBudget(commandBuffer, cleanDiscreteWorld, 0.0, 8U);
            SDL_GPUFence* submittedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            cleanDiscreteEngine.trackSubmittedFence(submittedFence, false, &cleanDiscreteWorld);
            if (executedSteps == 0U || submittedFence == nullptr) {
                cleanDiscreteEngine.shutdown();
                cancelledDiscreteEngine.shutdown();
                std::fprintf(stderr, "[test-gpu] FAILED (#107 orbital warp discrete rollback): clean warp stalled.\n");
                return false;
            }
        }

        bool cancelledDiscreteBatch = false;
        int submittedDiscreteFrames = 0;
        int totalDiscreteAttempts = 0;
        while (cancelledDiscreteWorld.pendingOrbitalWarpSeconds > 1.0e-6 && totalDiscreteAttempts < 200) {
            const double preBatchElapsedSeconds = cancelledDiscreteWorld.elapsedSimulationSeconds;
            const std::uint64_t preBatchCompletedSteps = cancelledDiscreteWorld.completedSimulationSteps;
            const double preBatchPendingWarpSeconds = cancelledDiscreteWorld.pendingOrbitalWarpSeconds;
            const std::uint64_t preBatchOrbitalMacroEpoch = cancelledDiscreteWorld.orbitalMacroEpoch;
            const SDL_GPUBuffer* preBatchPlanetBuffer = cancelledDiscreteEngine.activePlanetCellStateBuffer();

            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            const std::uint32_t executedSteps =
                cancelledDiscreteEngine.dispatchOrbitalTimeWarpBudget(commandBuffer, cancelledDiscreteWorld, 0.0, 8U);
            if (executedSteps == 0U) {
                SDL_CancelGPUCommandBuffer(commandBuffer);
                cancelledDiscreteEngine.trackSubmittedFence(nullptr, false, &cancelledDiscreteWorld);
                break;
            }

            if (!cancelledDiscreteBatch && submittedDiscreteFrames == 1) {
                const bool mutatedBeforeCancel =
                    (cancelledDiscreteWorld.completedSimulationSteps > preBatchCompletedSteps) &&
                    (cancelledDiscreteWorld.elapsedSimulationSeconds > preBatchElapsedSeconds) &&
                    (cancelledDiscreteWorld.pendingOrbitalWarpSeconds < preBatchPendingWarpSeconds) &&
                    (cancelledDiscreteWorld.orbitalMacroEpoch == preBatchOrbitalMacroEpoch + 1ULL);
                SDL_CancelGPUCommandBuffer(commandBuffer);
                cancelledDiscreteEngine.trackSubmittedFence(nullptr, false, &cancelledDiscreteWorld);

                const bool rolledBackExact =
                    mutatedBeforeCancel &&
                    (cancelledDiscreteWorld.completedSimulationSteps == preBatchCompletedSteps) &&
                    (std::abs(cancelledDiscreteWorld.elapsedSimulationSeconds - preBatchElapsedSeconds) < 1.0e-12) &&
                    (std::abs(cancelledDiscreteWorld.pendingOrbitalWarpSeconds - preBatchPendingWarpSeconds) < 1.0e-12) &&
                    (cancelledDiscreteWorld.orbitalMacroEpoch == preBatchOrbitalMacroEpoch) &&
                    (cancelledDiscreteEngine.activePlanetCellStateBuffer() == preBatchPlanetBuffer);
                if (!rolledBackExact) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#107 orbital warp discrete cancel): mutated=%d steps=%llu/%llu "
                        "elapsed=%.3f/%.3f pending=%.3f/%.3f epoch=%llu/%llu bufferRestored=%d\n",
                        mutatedBeforeCancel ? 1 : 0,
                        static_cast<unsigned long long>(cancelledDiscreteWorld.completedSimulationSteps),
                        static_cast<unsigned long long>(preBatchCompletedSteps),
                        cancelledDiscreteWorld.elapsedSimulationSeconds,
                        preBatchElapsedSeconds,
                        cancelledDiscreteWorld.pendingOrbitalWarpSeconds,
                        preBatchPendingWarpSeconds,
                        static_cast<unsigned long long>(cancelledDiscreteWorld.orbitalMacroEpoch),
                        static_cast<unsigned long long>(preBatchOrbitalMacroEpoch),
                        (cancelledDiscreteEngine.activePlanetCellStateBuffer() == preBatchPlanetBuffer) ? 1 : 0
                    );
                    cleanDiscreteEngine.shutdown();
                    cancelledDiscreteEngine.shutdown();
                    return false;
                }
                cancelledDiscreteBatch = true;
                ++totalDiscreteAttempts;
                continue;
            }

            SDL_GPUFence* submittedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            cancelledDiscreteEngine.trackSubmittedFence(submittedFence, false, &cancelledDiscreteWorld);
            if (submittedFence == nullptr) {
                cleanDiscreteEngine.shutdown();
                cancelledDiscreteEngine.shutdown();
                return false;
            }
            ++submittedDiscreteFrames;
            ++totalDiscreteAttempts;
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

        std::vector<engine::gpu::GpuPlanetCellState> cleanDiscretePlanetStates;
        std::vector<engine::gpu::GpuPlanetMantleLayerState> cleanDiscreteMantleStates;
        std::vector<engine::gpu::GpuPlanetCellState> cancelledDiscretePlanetStates;
        std::vector<engine::gpu::GpuPlanetMantleLayerState> cancelledDiscreteMantleStates;
        const bool discreteDownloaded =
            cancelledDiscreteBatch &&
            cleanDiscreteEngine.syncCurrentPlanetStateBlocking(cleanDiscreteWorld) &&
            cancelledDiscreteEngine.syncCurrentPlanetStateBlocking(cancelledDiscreteWorld) &&
            cleanDiscreteEngine.downloadActivePlanetAndMantleStates(cleanDiscretePlanetStates, cleanDiscreteMantleStates) &&
            cancelledDiscreteEngine.downloadActivePlanetAndMantleStates(
                cancelledDiscretePlanetStates, cancelledDiscreteMantleStates
            );
        cleanDiscreteEngine.shutdown();
        cancelledDiscreteEngine.shutdown();

        const bool discreteBitIdentical =
            discreteDownloaded &&
            (cleanDiscreteWorld.completedSimulationSteps == cancelledDiscreteWorld.completedSimulationSteps) &&
            (cleanDiscreteWorld.orbitalMacroEpoch == cancelledDiscreteWorld.orbitalMacroEpoch) &&
            (std::abs(cleanDiscreteWorld.elapsedSimulationSeconds - cancelledDiscreteWorld.elapsedSimulationSeconds) < 1.0e-9) &&
            (std::abs(cleanDiscreteWorld.pendingOrbitalWarpSeconds - cancelledDiscreteWorld.pendingOrbitalWarpSeconds) < 1.0e-9) &&
            (cleanDiscreteWorld.currentPlanetState.completedStepCount == cancelledDiscreteWorld.currentPlanetState.completedStepCount) &&
            (std::abs(cleanDiscreteWorld.currentPlanetState.elapsedTimeSeconds - cancelledDiscreteWorld.currentPlanetState.elapsedTimeSeconds) < 1.0e-9) &&
            comparePlanetAndMantleBuffersBitIdentical(
                cleanDiscretePlanetStates, cleanDiscreteMantleStates,
                cancelledDiscretePlanetStates, cancelledDiscreteMantleStates
            );
        if (!discreteBitIdentical) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#107 orbital warp discrete parity): downloaded=%d steps=%llu/%llu epoch=%llu/%llu elapsed=%.3f/%.3f\n",
                discreteDownloaded ? 1 : 0,
                static_cast<unsigned long long>(cancelledDiscreteWorld.completedSimulationSteps),
                static_cast<unsigned long long>(cleanDiscreteWorld.completedSimulationSteps),
                static_cast<unsigned long long>(cancelledDiscreteWorld.orbitalMacroEpoch),
                static_cast<unsigned long long>(cleanDiscreteWorld.orbitalMacroEpoch),
                cancelledDiscreteWorld.elapsedSimulationSeconds,
                cleanDiscreteWorld.elapsedSimulationSeconds
            );
            return false;
        }
        std::printf(
            "[test-gpu] #107 orbital discrete warp rollback: cancelled=1 steps=%llu epoch=%llu elapsed=%.1fy | planetAndMantleBitExact=1\n",
            static_cast<unsigned long long>(cancelledDiscreteWorld.completedSimulationSteps),
            static_cast<unsigned long long>(cancelledDiscreteWorld.orbitalMacroEpoch),
            cancelledDiscreteWorld.elapsedSimulationSeconds / kSecondsPerJulianYear
        );
    }

    // 2) Continuous orbital warp (10 y/s, 20 ms frame delta -> 2.4 Julian months/frame): cancel a mid-warp
    // frame via SDL_CancelGPUCommandBuffer + trackSubmittedFence(nullptr, false, &worldState), verify that
    // the frame's added continuous warp time in pendingOrbitalWarpSeconds, elapsedSimulationSeconds,
    // completedSimulationSteps, orbitalMacroEpoch, and GPU planet buffer ALL mutate before cancel and roll
    // back cleanly, and retrying matches a clean uninterrupted continuous warp run bit-for-bit.
    {
        render::simulation::GpuSimulationEngine cleanContinuousEngine;
        engine::world::SimulationWorldState cleanContinuousWorld = createOrbitalWorldWithSeed(42ULL);
        render::simulation::GpuSimulationEngine cancelledContinuousEngine;
        engine::world::SimulationWorldState cancelledContinuousWorld = createOrbitalWorldWithSeed(42ULL);
        if (!cleanContinuousEngine.initialize(graphicsDevice, cleanContinuousWorld) ||
            !cancelledContinuousEngine.initialize(graphicsDevice, cancelledContinuousWorld)) {
            cleanContinuousEngine.shutdown();
            cancelledContinuousEngine.shutdown();
            std::fprintf(stderr, "[test-gpu] FAILED (#107 orbital warp continuous rollback): initialize failed.\n");
            return false;
        }

        constexpr double warpRateSecondsPerRealSecond = 10.0 * kSecondsPerJulianYear;
        constexpr double continuousFrameDeltaSeconds = 0.02;
        constexpr int totalSubmittedContinuousFrames = 6;
        cleanContinuousWorld.isSimulationPaused = false;
        cancelledContinuousWorld.isSimulationPaused = false;
        engine::world::setOrbitalWarpRate(cleanContinuousWorld, warpRateSecondsPerRealSecond);
        engine::world::setOrbitalWarpRate(cancelledContinuousWorld, warpRateSecondsPerRealSecond);

        for (int frameIndex = 0; frameIndex < totalSubmittedContinuousFrames; ++frameIndex) {
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            cleanContinuousEngine.dispatchOrbitalTimeWarpBudget(
                commandBuffer, cleanContinuousWorld, continuousFrameDeltaSeconds, 16U
            );
            SDL_GPUFence* submittedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            cleanContinuousEngine.trackSubmittedFence(submittedFence, false, &cleanContinuousWorld);
            if (submittedFence == nullptr) {
                cleanContinuousEngine.shutdown();
                cancelledContinuousEngine.shutdown();
                return false;
            }
        }

        bool cancelledContinuousFrame = false;
        int submittedContinuousFrames = 0;
        while (submittedContinuousFrames < totalSubmittedContinuousFrames) {
            const double preFrameElapsedSeconds = cancelledContinuousWorld.elapsedSimulationSeconds;
            const std::uint64_t preFrameCompletedSteps = cancelledContinuousWorld.completedSimulationSteps;
            const double preFramePendingWarpSeconds = cancelledContinuousWorld.pendingOrbitalWarpSeconds;
            const std::uint64_t preFrameOrbitalMacroEpoch = cancelledContinuousWorld.orbitalMacroEpoch;
            const SDL_GPUBuffer* preFramePlanetBuffer = cancelledContinuousEngine.activePlanetCellStateBuffer();

            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            const std::uint32_t executedSteps = cancelledContinuousEngine.dispatchOrbitalTimeWarpBudget(
                commandBuffer, cancelledContinuousWorld, continuousFrameDeltaSeconds, 16U
            );

            if (!cancelledContinuousFrame && submittedContinuousFrames == 2) {
                const bool mutatedBeforeCancel =
                    (executedSteps > 0U) &&
                    (cancelledContinuousWorld.completedSimulationSteps > preFrameCompletedSteps) &&
                    (cancelledContinuousWorld.elapsedSimulationSeconds > preFrameElapsedSeconds) &&
                    (std::abs(cancelledContinuousWorld.pendingOrbitalWarpSeconds - preFramePendingWarpSeconds) > 1.0) &&
                    (cancelledContinuousWorld.orbitalMacroEpoch == preFrameOrbitalMacroEpoch + 1ULL);
                SDL_CancelGPUCommandBuffer(commandBuffer);
                cancelledContinuousEngine.trackSubmittedFence(nullptr, false, &cancelledContinuousWorld);

                const bool rolledBackExact =
                    mutatedBeforeCancel &&
                    (cancelledContinuousWorld.completedSimulationSteps == preFrameCompletedSteps) &&
                    (std::abs(cancelledContinuousWorld.elapsedSimulationSeconds - preFrameElapsedSeconds) < 1.0e-12) &&
                    (std::abs(cancelledContinuousWorld.pendingOrbitalWarpSeconds - preFramePendingWarpSeconds) < 1.0e-12) &&
                    (cancelledContinuousWorld.orbitalMacroEpoch == preFrameOrbitalMacroEpoch) &&
                    (cancelledContinuousEngine.activePlanetCellStateBuffer() == preFramePlanetBuffer);
                if (!rolledBackExact) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#107 orbital warp continuous cancel): mutated=%d executed=%u "
                        "steps=%llu/%llu elapsed=%.3f/%.3f pending=%.3f/%.3f epoch=%llu/%llu bufferRestored=%d\n",
                        mutatedBeforeCancel ? 1 : 0,
                        executedSteps,
                        static_cast<unsigned long long>(cancelledContinuousWorld.completedSimulationSteps),
                        static_cast<unsigned long long>(preFrameCompletedSteps),
                        cancelledContinuousWorld.elapsedSimulationSeconds,
                        preFrameElapsedSeconds,
                        cancelledContinuousWorld.pendingOrbitalWarpSeconds,
                        preFramePendingWarpSeconds,
                        static_cast<unsigned long long>(cancelledContinuousWorld.orbitalMacroEpoch),
                        static_cast<unsigned long long>(preFrameOrbitalMacroEpoch),
                        (cancelledContinuousEngine.activePlanetCellStateBuffer() == preFramePlanetBuffer) ? 1 : 0
                    );
                    cleanContinuousEngine.shutdown();
                    cancelledContinuousEngine.shutdown();
                    return false;
                }
                cancelledContinuousFrame = true;
                continue;
            }

            SDL_GPUFence* submittedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            cancelledContinuousEngine.trackSubmittedFence(submittedFence, false, &cancelledContinuousWorld);
            if (submittedFence == nullptr) {
                cleanContinuousEngine.shutdown();
                cancelledContinuousEngine.shutdown();
                return false;
            }
            ++submittedContinuousFrames;
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

        std::vector<engine::gpu::GpuPlanetCellState> cleanContinuousPlanetStates;
        std::vector<engine::gpu::GpuPlanetMantleLayerState> cleanContinuousMantleStates;
        std::vector<engine::gpu::GpuPlanetCellState> cancelledContinuousPlanetStates;
        std::vector<engine::gpu::GpuPlanetMantleLayerState> cancelledContinuousMantleStates;
        const bool continuousDownloaded =
            cancelledContinuousFrame &&
            cleanContinuousEngine.syncCurrentPlanetStateBlocking(cleanContinuousWorld) &&
            cancelledContinuousEngine.syncCurrentPlanetStateBlocking(cancelledContinuousWorld) &&
            cleanContinuousEngine.downloadActivePlanetAndMantleStates(
                cleanContinuousPlanetStates, cleanContinuousMantleStates
            ) &&
            cancelledContinuousEngine.downloadActivePlanetAndMantleStates(
                cancelledContinuousPlanetStates, cancelledContinuousMantleStates
            );
        cleanContinuousEngine.shutdown();
        cancelledContinuousEngine.shutdown();

        const bool continuousBitIdentical =
            continuousDownloaded &&
            (cleanContinuousWorld.completedSimulationSteps == cancelledContinuousWorld.completedSimulationSteps) &&
            (cleanContinuousWorld.orbitalMacroEpoch == cancelledContinuousWorld.orbitalMacroEpoch) &&
            (std::abs(cleanContinuousWorld.elapsedSimulationSeconds - cancelledContinuousWorld.elapsedSimulationSeconds) < 1.0e-9) &&
            (std::abs(cleanContinuousWorld.pendingOrbitalWarpSeconds - cancelledContinuousWorld.pendingOrbitalWarpSeconds) < 1.0e-9) &&
            (cleanContinuousWorld.currentPlanetState.completedStepCount == cancelledContinuousWorld.currentPlanetState.completedStepCount) &&
            (std::abs(cleanContinuousWorld.currentPlanetState.elapsedTimeSeconds - cancelledContinuousWorld.currentPlanetState.elapsedTimeSeconds) < 1.0e-9) &&
            comparePlanetAndMantleBuffersBitIdentical(
                cleanContinuousPlanetStates, cleanContinuousMantleStates,
                cancelledContinuousPlanetStates, cancelledContinuousMantleStates
            );
        if (!continuousBitIdentical) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#107 orbital warp continuous parity): downloaded=%d steps=%llu/%llu "
                "epoch=%llu/%llu elapsed=%.3f/%.3f pending=%.3f/%.3f\n",
                continuousDownloaded ? 1 : 0,
                static_cast<unsigned long long>(cancelledContinuousWorld.completedSimulationSteps),
                static_cast<unsigned long long>(cleanContinuousWorld.completedSimulationSteps),
                static_cast<unsigned long long>(cancelledContinuousWorld.orbitalMacroEpoch),
                static_cast<unsigned long long>(cleanContinuousWorld.orbitalMacroEpoch),
                cancelledContinuousWorld.elapsedSimulationSeconds,
                cleanContinuousWorld.elapsedSimulationSeconds,
                cancelledContinuousWorld.pendingOrbitalWarpSeconds,
                cleanContinuousWorld.pendingOrbitalWarpSeconds
            );
            return false;
        }
        std::printf(
            "[test-gpu] #107 orbital continuous warp rollback: cancelled=1 steps=%llu epoch=%llu elapsed=%.1fy "
            "pendingRemainder=%.3fs | planetAndMantleBitExact=1\n",
            static_cast<unsigned long long>(cancelledContinuousWorld.completedSimulationSteps),
            static_cast<unsigned long long>(cancelledContinuousWorld.orbitalMacroEpoch),
            cancelledContinuousWorld.elapsedSimulationSeconds / kSecondsPerJulianYear,
            cancelledContinuousWorld.pendingOrbitalWarpSeconds
        );
    }

    return true;
}

} // namespace

bool verifyGeologicalWarpOverlaysAndAblation97(
    const render::device::GraphicsDevice& graphicsDevice
) {
    if (!verifyOrbitalWarpWorkBudget(graphicsDevice)) {
        return false;
    }

    // 1a. Direct cross-rate bit-identical GPU contract (#97 P2 regression):
    //     Seed 42, default initial state, budget 32 steps/frame -> advance via production dispatchOrbitalTimeWarpBudget
    //     to exact +1,000.000000000 years at 100y/s, 1ky/s, 100ky/s, 1My/s, discrete +1ky, 10 x +100y,
    //     mid-run speed switch (100y/s -> 1ky/s), and across budgets (2, 8, 32).
    //     Every path must execute the exact same 1,209-step sequence with 0/40,962 cell diffs and 0.000 K max dT.
    {
        struct WarpRunResult {
            std::vector<engine::gpu::GpuPlanetCellState> planetStates;
            std::vector<engine::gpu::GpuPlanetMantleLayerState> mantleStates;
            double elapsedYears = 0.0;
            std::uint64_t completedSteps = 0ULL;
            double wallClockMilliseconds = 0.0;
        };

        auto runContinuousToTarget = [&](
            double warpRateYearsPerRealSecond,
            double frameDeltaSeconds,
            std::uint32_t frameCount,
            std::uint32_t maximumMacroStepsPerFrame,
            WarpRunResult& outputResult
        ) -> bool {
            engine::world::SimulationWorldState worldState = createOrbitalWorldWithSeed(42ULL);
            render::simulation::GpuSimulationEngine simulationEngine;
            if (!simulationEngine.initialize(graphicsDevice, worldState)) {
                return false;
            }
            const auto startClock = std::chrono::steady_clock::now();
            const bool advanced = advanceContinuousOrbitalWarp(
                graphicsDevice,
                simulationEngine,
                worldState,
                warpRateYearsPerRealSecond,
                frameDeltaSeconds,
                frameCount,
                maximumMacroStepsPerFrame
            );
            const auto endClock = std::chrono::steady_clock::now();
            const bool downloaded =
                advanced &&
                simulationEngine.downloadActivePlanetAndMantleStates(outputResult.planetStates, outputResult.mantleStates);
            simulationEngine.shutdown();
            outputResult.elapsedYears = worldState.elapsedSimulationSeconds / kSecondsPerJulianYear;
            outputResult.completedSteps = worldState.completedSimulationSteps;
            outputResult.wallClockMilliseconds =
                std::chrono::duration<double, std::milli>(endClock - startClock).count();
            return downloaded;
        };

        WarpRunResult resultRate100Years{};
        WarpRunResult resultRate1Kiloyear{};
        WarpRunResult resultRate100Kiloyears{};
        WarpRunResult resultRate1Megayear{};
        WarpRunResult resultBudget2{};
        WarpRunResult resultBudget8{};
        WarpRunResult resultDiscrete1Kiloyear{};
        WarpRunResult resultTenCenturies{};
        WarpRunResult resultMidRunRateSwitch{};

        const bool continuousRunsSucceeded =
            runContinuousToTarget(100.0, 1.0 / 60.0, 600U, 32U, resultRate100Years) &&
            runContinuousToTarget(1000.0, 1.0 / 60.0, 60U, 32U, resultRate1Kiloyear) &&
            runContinuousToTarget(100000.0, 0.01, 1U, 32U, resultRate100Kiloyears) &&
            runContinuousToTarget(1000000.0, 0.001, 1U, 32U, resultRate1Megayear) &&
            runContinuousToTarget(1000.0, 1.0 / 60.0, 60U, 2U, resultBudget2) &&
            runContinuousToTarget(1000.0, 1.0 / 60.0, 60U, 8U, resultBudget8);

        bool discreteRunsSucceeded = continuousRunsSucceeded;
        if (discreteRunsSucceeded) {
            engine::world::SimulationWorldState discreteWorld = createOrbitalWorldWithSeed(42ULL);
            render::simulation::GpuSimulationEngine discreteEngine;
            discreteRunsSucceeded =
                discreteEngine.initialize(graphicsDevice, discreteWorld) &&
                advanceDiscreteGeologicalDuration(graphicsDevice, discreteEngine, discreteWorld, 1000.0, 32U) &&
                discreteEngine.downloadActivePlanetAndMantleStates(
                    resultDiscrete1Kiloyear.planetStates, resultDiscrete1Kiloyear.mantleStates
                );
            discreteEngine.shutdown();
            resultDiscrete1Kiloyear.elapsedYears = discreteWorld.elapsedSimulationSeconds / kSecondsPerJulianYear;
            resultDiscrete1Kiloyear.completedSteps = discreteWorld.completedSimulationSteps;
        }
        if (discreteRunsSucceeded) {
            engine::world::SimulationWorldState tenCenturiesWorld = createOrbitalWorldWithSeed(42ULL);
            render::simulation::GpuSimulationEngine tenCenturiesEngine;
            discreteRunsSucceeded = tenCenturiesEngine.initialize(graphicsDevice, tenCenturiesWorld);
            for (int centuryIndex = 0; centuryIndex < 10 && discreteRunsSucceeded; ++centuryIndex) {
                discreteRunsSucceeded = advanceDiscreteGeologicalDuration(
                    graphicsDevice, tenCenturiesEngine, tenCenturiesWorld, 100.0, 32U
                );
            }
            if (discreteRunsSucceeded) {
                discreteRunsSucceeded = tenCenturiesEngine.downloadActivePlanetAndMantleStates(
                    resultTenCenturies.planetStates, resultTenCenturies.mantleStates
                );
            }
            tenCenturiesEngine.shutdown();
            resultTenCenturies.elapsedYears = tenCenturiesWorld.elapsedSimulationSeconds / kSecondsPerJulianYear;
            resultTenCenturies.completedSteps = tenCenturiesWorld.completedSimulationSteps;
        }
        if (discreteRunsSucceeded) {
            // Switch rate mid-run: 100y/s for 3.0 s (300 y), then 1ky/s for 0.7 s (700 y) -> total 1,000.0 y.
            engine::world::SimulationWorldState switchedWorld = createOrbitalWorldWithSeed(42ULL);
            render::simulation::GpuSimulationEngine switchedEngine;
            discreteRunsSucceeded =
                switchedEngine.initialize(graphicsDevice, switchedWorld) &&
                advanceContinuousOrbitalWarp(graphicsDevice, switchedEngine, switchedWorld, 100.0, 1.0 / 60.0, 180U, 32U) &&
                advanceContinuousOrbitalWarp(graphicsDevice, switchedEngine, switchedWorld, 1000.0, 1.0 / 60.0, 42U, 32U) &&
                switchedEngine.downloadActivePlanetAndMantleStates(
                    resultMidRunRateSwitch.planetStates, resultMidRunRateSwitch.mantleStates
                );
            switchedEngine.shutdown();
            resultMidRunRateSwitch.elapsedYears = switchedWorld.elapsedSimulationSeconds / kSecondsPerJulianYear;
            resultMidRunRateSwitch.completedSteps = switchedWorld.completedSimulationSteps;
        }

        const std::array<std::pair<const char*, const WarpRunResult*>, 8> candidateRuns = {{
            {"1ky/s(b=32)", &resultRate1Kiloyear},
            {"100ky/s(b=32)", &resultRate100Kiloyears},
            {"1My/s(b=32)", &resultRate1Megayear},
            {"1ky/s(b=2)", &resultBudget2},
            {"1ky/s(b=8)", &resultBudget8},
            {"discrete+1ky", &resultDiscrete1Kiloyear},
            {"10x+100y", &resultTenCenturies},
            {"100y/s->1ky/s", &resultMidRunRateSwitch},
        }};

        bool allCrossRateMatchesExact =
            discreteRunsSucceeded &&
            resultRate100Years.completedSteps == 1209ULL &&
            std::abs(resultRate100Years.elapsedYears - 1000.0) < 1.0e-9;

        for (const auto& [label, candidate] : candidateRuns) {
            const PlanetBufferComparisonMetrics comparison = comparePlanetAndMantleBuffersDetailed(
                resultRate100Years.planetStates,
                resultRate100Years.mantleStates,
                candidate->planetStates,
                candidate->mantleStates
            );
            const bool candidateMatches =
                candidate->completedSteps == 1209ULL &&
                std::abs(candidate->elapsedYears - 1000.0) < 1.0e-9 &&
                comparison.isBitIdentical &&
                comparison.differingPlanetCellCount == 0U &&
                comparison.differingMantleColumnCount == 0U &&
                comparison.maximumSurfaceTemperatureDifferenceKelvin == 0.0;
            if (!candidateMatches) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#97 1a cross-rate 100y/s vs %s at +1000y): steps=(%llu vs %llu) "
                    "elapsed=(%.9f vs %.9f y) diffCells=%u diffMantle=%u maxDeltaT=%.6f K\n",
                    label,
                    static_cast<unsigned long long>(resultRate100Years.completedSteps),
                    static_cast<unsigned long long>(candidate->completedSteps),
                    resultRate100Years.elapsedYears,
                    candidate->elapsedYears,
                    comparison.differingPlanetCellCount,
                    comparison.differingMantleColumnCount,
                    comparison.maximumSurfaceTemperatureDifferenceKelvin
                );
                allCrossRateMatchesExact = false;
            }
        }
        if (!allCrossRateMatchesExact) {
            return false;
        }
        std::printf(
            "[test-gpu] #97 P2 Cross-Rate +1000.000000000y Bit-Identity (100y/s vs 1ky/s vs 100ky/s vs 1My/s vs +1ky vs 10x+100y vs midSwitch vs b=2/8/32): "
            "PASS | steps=1209 diffCells=0/%zu diffMantle=0/%zu maxDeltaT=0.000 K | wallMs(100y=%.1f 1ky=%.1f 100ky=%.1f 1My=%.1f)\n",
            resultRate100Years.planetStates.size(),
            resultRate100Years.mantleStates.size(),
            resultRate100Years.wallClockMilliseconds,
            resultRate1Kiloyear.wallClockMilliseconds,
            resultRate100Kiloyears.wallClockMilliseconds,
            resultRate1Megayear.wallClockMilliseconds
        );
    }

    // 1a-deep. Post-10,000y deep-epoch boundary regression (#97 P2 review):
    //          Advance identical seed-42 planet instances to exact +10,000.000000000 y (1,299 steps),
    //          then advance +1,000.0 y with budget=32 via:
    //            - 1 x (+1,000 y) discrete
    //            - 10 x (+100 y) discrete (verifying sub-quantum credit holding on requests 1..9 and single 1 ky step on request 10)
    //            - continuous 100y/s, 1ky/s, 100ky/s, 1My/s
    //            - paused continuous 100y/s mid-quantum (3 s = 300 y held while paused) + 7 x (+100 y)
    //          All must finish at exact +11,000.000000000 y with 1,300 steps (+1 step), 0/40,962 diffs, and 0.000 K max dT.
    {
        struct DeepBoundaryRunResult {
            std::vector<engine::gpu::GpuPlanetCellState> planetStates;
            std::vector<engine::gpu::GpuPlanetMantleLayerState> mantleStates;
            double elapsedYears = 0.0;
            double pendingYears = 0.0;
            std::uint64_t completedSteps = 0ULL;
        };

        auto initializeAtTenKiloyears = [&](
            engine::world::SimulationWorldState& worldState,
            render::simulation::GpuSimulationEngine& simulationEngine
        ) -> bool {
            worldState = createOrbitalWorldWithSeed(42ULL);
            if (!simulationEngine.initialize(graphicsDevice, worldState)) {
                return false;
            }
            if (!advanceDiscreteGeologicalDuration(graphicsDevice, simulationEngine, worldState, 10000.0, 256U)) {
                return false;
            }
            return worldState.completedSimulationSteps == 1299ULL &&
                   std::abs(worldState.elapsedSimulationSeconds / kSecondsPerJulianYear - 10000.0) < 1.0e-9 &&
                   worldState.pendingOrbitalWarpSeconds == 0.0;
        };

        auto captureDeepBoundaryResult = [&](
            render::simulation::GpuSimulationEngine& simulationEngine,
            const engine::world::SimulationWorldState& worldState,
            DeepBoundaryRunResult& outputResult
        ) -> bool {
            outputResult.elapsedYears = worldState.elapsedSimulationSeconds / kSecondsPerJulianYear;
            outputResult.pendingYears = worldState.pendingOrbitalWarpSeconds / kSecondsPerJulianYear;
            outputResult.completedSteps = worldState.completedSimulationSteps;
            return simulationEngine.downloadActivePlanetAndMantleStates(
                outputResult.planetStates, outputResult.mantleStates
            );
        };

        DeepBoundaryRunResult resultSingleKiloyear{};
        DeepBoundaryRunResult resultTenCenturies{};
        DeepBoundaryRunResult resultContinuous100Years{};
        DeepBoundaryRunResult resultContinuous1Kiloyear{};
        DeepBoundaryRunResult resultContinuous100Kiloyears{};
        DeepBoundaryRunResult resultContinuous1Megayear{};
        DeepBoundaryRunResult resultPausedMidQuantumResumed{};
        bool deepRunsSucceeded = true;

        // 1) 1 x (+1,000 y) from +10,000 y
        {
            engine::world::SimulationWorldState worldState{};
            render::simulation::GpuSimulationEngine simulationEngine;
            deepRunsSucceeded =
                initializeAtTenKiloyears(worldState, simulationEngine) &&
                advanceDiscreteGeologicalDuration(graphicsDevice, simulationEngine, worldState, 1000.0, 32U) &&
                captureDeepBoundaryResult(simulationEngine, worldState, resultSingleKiloyear);
            simulationEngine.shutdown();
        }

        // 2) 10 x (+100 y) from +10,000 y (verify sub-quantum holding on calls 1..9 and single 1 ky commit on call 10)
        bool subQuantumHoldVerified = true;
        if (deepRunsSucceeded) {
            engine::world::SimulationWorldState worldState{};
            render::simulation::GpuSimulationEngine simulationEngine;
            deepRunsSucceeded = initializeAtTenKiloyears(worldState, simulationEngine);
            for (int centuryIndex = 0; centuryIndex < 10 && deepRunsSucceeded; ++centuryIndex) {
                deepRunsSucceeded = advanceDiscreteGeologicalDuration(
                    graphicsDevice, simulationEngine, worldState, 100.0, 32U
                );
                if (centuryIndex < 9) {
                    const double expectedPendingYears = static_cast<double>(centuryIndex + 1) * 100.0;
                    const bool heldCleanly =
                        worldState.completedSimulationSteps == 1299ULL &&
                        std::abs(worldState.elapsedSimulationSeconds / kSecondsPerJulianYear - 10000.0) < 1.0e-9 &&
                        std::abs(worldState.pendingOrbitalWarpSeconds / kSecondsPerJulianYear - expectedPendingYears) < 1.0e-9;
                    if (!heldCleanly) {
                        std::fprintf(
                            stderr,
                            "[test-gpu] FAILED (#97 1a-deep hold step %d/9): steps=%llu elapsed=%.6fy pending=%.6fy (expected %.1fy)\n",
                            centuryIndex + 1,
                            static_cast<unsigned long long>(worldState.completedSimulationSteps),
                            worldState.elapsedSimulationSeconds / kSecondsPerJulianYear,
                            worldState.pendingOrbitalWarpSeconds / kSecondsPerJulianYear,
                            expectedPendingYears
                        );
                        subQuantumHoldVerified = false;
                    }
                }
            }
            if (deepRunsSucceeded) {
                deepRunsSucceeded = captureDeepBoundaryResult(simulationEngine, worldState, resultTenCenturies);
            }
            simulationEngine.shutdown();
        }

        // 3) Continuous 100y/s, 1ky/s, 100ky/s, 1My/s from +10,000 y
        auto runDeepContinuous = [&](
            double warpRateYearsPerSecond,
            double frameDeltaSeconds,
            std::uint32_t frameCount,
            DeepBoundaryRunResult& outputResult
        ) -> bool {
            engine::world::SimulationWorldState worldState{};
            render::simulation::GpuSimulationEngine simulationEngine;
            const bool succeeded =
                initializeAtTenKiloyears(worldState, simulationEngine) &&
                advanceContinuousOrbitalWarp(
                    graphicsDevice, simulationEngine, worldState, warpRateYearsPerSecond, frameDeltaSeconds, frameCount, 32U
                ) &&
                captureDeepBoundaryResult(simulationEngine, worldState, outputResult);
            simulationEngine.shutdown();
            return succeeded;
        };

        if (deepRunsSucceeded) {
            deepRunsSucceeded =
                runDeepContinuous(100.0, 1.0 / 60.0, 600U, resultContinuous100Years) &&
                runDeepContinuous(1000.0, 1.0 / 60.0, 60U, resultContinuous1Kiloyear) &&
                runDeepContinuous(100000.0, 0.01, 1U, resultContinuous100Kiloyears) &&
                runDeepContinuous(1000000.0, 0.001, 1U, resultContinuous1Megayear);
        }

        // 4) Paused continuous 100y/s mid-quantum (3 s = 300 y) + verify pause holds cleanly + 7 x (+100 y)
        //    plus verify returning to live 1x clears held sub-quantum credit cleanly.
        bool pauseAndLiveResetVerified = true;
        if (deepRunsSucceeded) {
            engine::world::SimulationWorldState worldState{};
            render::simulation::GpuSimulationEngine simulationEngine;
            deepRunsSucceeded = initializeAtTenKiloyears(worldState, simulationEngine);
            if (deepRunsSucceeded) {
                worldState.isSimulationPaused = false;
                engine::world::setOrbitalWarpRate(worldState, 100.0 * kSecondsPerJulianYear);
                for (int frameIndex = 0; frameIndex < 180; ++frameIndex) {
                    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                    if (commandBuffer == nullptr) {
                        deepRunsSucceeded = false;
                        break;
                    }
                    const std::uint32_t executedSteps =
                        simulationEngine.dispatchOrbitalTimeWarpBudget(commandBuffer, worldState, 1.0 / 60.0, 32U);
                    if (!SDL_SubmitGPUCommandBuffer(commandBuffer) || executedSteps != 0U) {
                        deepRunsSucceeded = false;
                        break;
                    }
                }
                // Pause mid-quantum (300 y accumulated): dispatching while paused must execute 0 steps and retain 300 y.
                worldState.isSimulationPaused = true;
                if (deepRunsSucceeded) {
                    SDL_GPUCommandBuffer* pausedCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                    const std::uint32_t pausedSteps =
                        simulationEngine.dispatchOrbitalTimeWarpBudget(pausedCommandBuffer, worldState, 1.0 / 60.0, 32U);
                    deepRunsSucceeded = SDL_SubmitGPUCommandBuffer(pausedCommandBuffer);
                    pauseAndLiveResetVerified =
                        pausedSteps == 0U &&
                        worldState.completedSimulationSteps == 1299ULL &&
                        std::abs(worldState.elapsedSimulationSeconds / kSecondsPerJulianYear - 10000.0) < 1.0e-9 &&
                        std::abs(worldState.pendingOrbitalWarpSeconds / kSecondsPerJulianYear - 300.0) < 1.0e-6;
                }
                for (int centuryIndex = 0; centuryIndex < 7 && deepRunsSucceeded; ++centuryIndex) {
                    deepRunsSucceeded = advanceDiscreteGeologicalDuration(
                        graphicsDevice, simulationEngine, worldState, 100.0, 32U
                    );
                }
                if (deepRunsSucceeded) {
                    deepRunsSucceeded = captureDeepBoundaryResult(
                        simulationEngine, worldState, resultPausedMidQuantumResumed
                    );
                }
                // Verify queuing +100y at 11,000y holds credit and setOrbitalWarpRate(0.0) clears it cleanly.
                if (deepRunsSucceeded) {
                    deepRunsSucceeded = advanceDiscreteGeologicalDuration(
                        graphicsDevice, simulationEngine, worldState, 100.0, 32U
                    );
                    const bool heldAfterElevenKiloyears =
                        std::abs(worldState.pendingOrbitalWarpSeconds / kSecondsPerJulianYear - 100.0) < 1.0e-9 &&
                        worldState.completedSimulationSteps == 1300ULL;
                    engine::world::setOrbitalWarpRate(worldState, 0.0);
                    pauseAndLiveResetVerified =
                        pauseAndLiveResetVerified &&
                        heldAfterElevenKiloyears &&
                        worldState.pendingOrbitalWarpSeconds == 0.0 &&
                        worldState.orbitalWarpRateSecondsPerRealSecond == 0.0;
                }
            }
            simulationEngine.shutdown();
        }

        const std::array<std::pair<const char*, const DeepBoundaryRunResult*>, 6> deepCandidateRuns = {{
            {"10x+100y", &resultTenCenturies},
            {"100y/s", &resultContinuous100Years},
            {"1ky/s", &resultContinuous1Kiloyear},
            {"100ky/s", &resultContinuous100Kiloyears},
            {"1My/s", &resultContinuous1Megayear},
            {"pause100y/s+7x+100y", &resultPausedMidQuantumResumed},
        }};

        bool allDeepBoundaryMatchesExact =
            deepRunsSucceeded &&
            subQuantumHoldVerified &&
            pauseAndLiveResetVerified &&
            resultSingleKiloyear.completedSteps == 1300ULL &&
            std::abs(resultSingleKiloyear.elapsedYears - 11000.0) < 1.0e-9 &&
            resultSingleKiloyear.pendingYears == 0.0;

        for (const auto& [label, candidate] : deepCandidateRuns) {
            const PlanetBufferComparisonMetrics comparison = comparePlanetAndMantleBuffersDetailed(
                resultSingleKiloyear.planetStates,
                resultSingleKiloyear.mantleStates,
                candidate->planetStates,
                candidate->mantleStates
            );
            const bool candidateMatches =
                candidate->completedSteps == 1300ULL &&
                std::abs(candidate->elapsedYears - 11000.0) < 1.0e-9 &&
                candidate->pendingYears == 0.0 &&
                comparison.isBitIdentical &&
                comparison.differingPlanetCellCount == 0U &&
                comparison.differingMantleColumnCount == 0U &&
                comparison.maximumSurfaceTemperatureDifferenceKelvin == 0.0;
            if (!candidateMatches) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#97 1a-deep +10ky->+11ky 1x+1ky vs %s): steps=(%llu vs %llu) "
                    "elapsed=(%.9f vs %.9f y) pending=(%.6f vs %.6f y) diffCells=%u diffMantle=%u maxDeltaT=%.6f K\n",
                    label,
                    static_cast<unsigned long long>(resultSingleKiloyear.completedSteps),
                    static_cast<unsigned long long>(candidate->completedSteps),
                    resultSingleKiloyear.elapsedYears,
                    candidate->elapsedYears,
                    resultSingleKiloyear.pendingYears,
                    candidate->pendingYears,
                    comparison.differingPlanetCellCount,
                    comparison.differingMantleColumnCount,
                    comparison.maximumSurfaceTemperatureDifferenceKelvin
                );
                allDeepBoundaryMatchesExact = false;
            }
        }
        if (!allDeepBoundaryMatchesExact) {
            return false;
        }
        std::printf(
            "[test-gpu] #97 P2 Post-10ky Boundary (+10,000y -> +11,000y: 1x+1ky vs 10x+100y vs 100y/s..1My/s vs pausedMidQuantum): "
            "PASS | steps=1300 (+1) diffCells=0/%zu diffMantle=0/%zu maxDeltaT=0.000 K\n",
            resultSingleKiloyear.planetStates.size(),
            resultSingleKiloyear.mantleStates.size()
        );
    }

    // 1a-cross. Unaligned epoch-boundary crossing regression (#97 P2 review):
    //           Advance identical seed-42 planet instances to exact +9,999.000000000 y via production
    //           +100 y, +10 y, and +1 y steps (2,486 steps), then queue 1,000 y with budget=32 via:
    //             - 1 x (+1,000 y) discrete
    //             - 10 x (+100 y) discrete (verifying clamping +100 y to 1 y at 10,000 y retains
    //               isPendingOrbitalWarpGeological=true so the 99 y remainder does NOT fall back to 1-month steps)
    //             - continuous 100 y/s and 1 ky/s
    //           All four must stop at exact +10,000.000000000 y with +1 step (2,487 total), 999.0 y pending credit,
    //           and 0/40,962 diffs (0.000 K max dT). Topping off both discrete paths with +1 y must execute one
    //           1,000 y step to +11,000.0 y bit-identically and reset isPendingOrbitalWarpGeological=false.
    {
        struct CrossingRunResult {
            std::vector<engine::gpu::GpuPlanetCellState> planetStates;
            std::vector<engine::gpu::GpuPlanetMantleLayerState> mantleStates;
            double elapsedYears = 0.0;
            double pendingYears = 0.0;
            bool isPendingGeological = false;
            std::uint64_t completedSteps = 0ULL;
        };

        auto initializeAtNineThousandNineHundredNinetyNineYears = [&](
            engine::world::SimulationWorldState& worldState,
            render::simulation::GpuSimulationEngine& simulationEngine
        ) -> bool {
            worldState = createOrbitalWorldWithSeed(42ULL);
            if (!simulationEngine.initialize(graphicsDevice, worldState)) {
                return false;
            }
            if (!advanceDiscreteGeologicalDuration(graphicsDevice, simulationEngine, worldState, 9900.0, 256U)) {
                return false;
            }
            for (int decadeIndex = 0; decadeIndex < 9; ++decadeIndex) {
                if (!advanceDiscreteGeologicalDuration(graphicsDevice, simulationEngine, worldState, 10.0, 256U)) {
                    return false;
                }
            }
            for (int yearIndex = 0; yearIndex < 9; ++yearIndex) {
                if (!advanceDiscreteGeologicalDuration(graphicsDevice, simulationEngine, worldState, 1.0, 256U)) {
                    return false;
                }
            }
            return worldState.completedSimulationSteps == 2486ULL &&
                   std::abs(worldState.elapsedSimulationSeconds / kSecondsPerJulianYear - 9999.0) < 1.0e-9 &&
                   worldState.pendingOrbitalWarpSeconds == 0.0 &&
                   !worldState.isPendingOrbitalWarpGeological;
        };

        auto captureCrossingResult = [&](
            render::simulation::GpuSimulationEngine& simulationEngine,
            const engine::world::SimulationWorldState& worldState,
            CrossingRunResult& outputResult
        ) -> bool {
            outputResult.elapsedYears = worldState.elapsedSimulationSeconds / kSecondsPerJulianYear;
            outputResult.pendingYears = worldState.pendingOrbitalWarpSeconds / kSecondsPerJulianYear;
            outputResult.isPendingGeological = worldState.isPendingOrbitalWarpGeological;
            outputResult.completedSteps = worldState.completedSimulationSteps;
            return simulationEngine.downloadActivePlanetAndMantleStates(
                outputResult.planetStates, outputResult.mantleStates
            );
        };

        CrossingRunResult crossingSingleKiloyear{};
        CrossingRunResult crossingTenCenturies{};
        CrossingRunResult crossingContinuous100Years{};
        CrossingRunResult crossingContinuous1Kiloyear{};
        CrossingRunResult toppedOffSingleKiloyear{};
        CrossingRunResult toppedOffTenCenturies{};
        bool crossingRunsSucceeded = true;
        bool boundaryModePreserved = true;
        bool seasonalResumeVerified = true;

        // 1) 1 x (+1,000 y) from +9,999 y, then top off +1 y -> +11,000 y
        {
            engine::world::SimulationWorldState worldState{};
            render::simulation::GpuSimulationEngine simulationEngine;
            crossingRunsSucceeded =
                initializeAtNineThousandNineHundredNinetyNineYears(worldState, simulationEngine) &&
                advanceDiscreteGeologicalDuration(graphicsDevice, simulationEngine, worldState, 1000.0, 32U) &&
                captureCrossingResult(simulationEngine, worldState, crossingSingleKiloyear) &&
                advanceDiscreteGeologicalDuration(graphicsDevice, simulationEngine, worldState, 1.0, 32U) &&
                captureCrossingResult(simulationEngine, worldState, toppedOffSingleKiloyear);
            if (crossingRunsSucceeded) {
                // Once the held geological credit drains to 0, a fresh +1 y jump must run seasonally (12 x 1 mo).
                const std::uint64_t stepsBeforeSeasonal = worldState.completedSimulationSteps;
                crossingRunsSucceeded = advanceDiscreteGeologicalDuration(
                    graphicsDevice, simulationEngine, worldState, 1.0, 32U
                );
                seasonalResumeVerified =
                    crossingRunsSucceeded &&
                    worldState.completedSimulationSteps == stepsBeforeSeasonal + 12ULL &&
                    std::abs(worldState.elapsedSimulationSeconds / kSecondsPerJulianYear - 11001.0) < 1.0e-9 &&
                    worldState.pendingOrbitalWarpSeconds == 0.0 &&
                    !worldState.isPendingOrbitalWarpGeological;
            }
            simulationEngine.shutdown();
        }

        // 2) 10 x (+100 y) from +9,999 y (including #107 rollback verification on the boundary-crossing step),
        //    then top off +1 y -> +11,000 y
        if (crossingRunsSucceeded) {
            engine::world::SimulationWorldState worldState{};
            render::simulation::GpuSimulationEngine simulationEngine;
            crossingRunsSucceeded = initializeAtNineThousandNineHundredNinetyNineYears(worldState, simulationEngine);
            if (crossingRunsSucceeded) {
                // Cancel the very first +100 y crossing command buffer and confirm rollback restores
                // elapsed=9999y, pending=100y, and isPendingOrbitalWarpGeological=true atomically.
                worldState.isSimulationPaused = true;
                worldState.orbitalWarpRateSecondsPerRealSecond = 0.0;
                engine::world::queueOrbitalTimeWarpDuration(worldState, 100.0 * kSecondsPerJulianYear);
                SDL_GPUCommandBuffer* cancelBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                const std::uint32_t cancelledSteps =
                    simulationEngine.dispatchOrbitalTimeWarpBudget(cancelBuffer, worldState, 0.0, 32U);
                SDL_CancelGPUCommandBuffer(cancelBuffer);
                simulationEngine.trackSubmittedFence(nullptr, false, &worldState);
                boundaryModePreserved =
                    cancelledSteps == 1U &&
                    worldState.completedSimulationSteps == 2486ULL &&
                    std::abs(worldState.elapsedSimulationSeconds / kSecondsPerJulianYear - 9999.0) < 1.0e-9 &&
                    std::abs(worldState.pendingOrbitalWarpSeconds / kSecondsPerJulianYear - 100.0) < 1.0e-9 &&
                    worldState.isPendingOrbitalWarpGeological;

                // Drain that first +100 y request cleanly (must clamp to 1 y -> +10,000 y and hold 99 y as geological).
                SDL_GPUCommandBuffer* firstCommitBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                const std::uint32_t firstCommitSteps =
                    simulationEngine.dispatchOrbitalTimeWarpBudget(firstCommitBuffer, worldState, 0.0, 32U);
                SDL_GPUFence* firstCommitFence = SDL_SubmitGPUCommandBufferAndAcquireFence(firstCommitBuffer);
                simulationEngine.trackSubmittedFence(firstCommitFence, false, &worldState);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
                boundaryModePreserved =
                    boundaryModePreserved &&
                    firstCommitSteps == 1U &&
                    firstCommitFence != nullptr &&
                    worldState.completedSimulationSteps == 2487ULL &&
                    std::abs(worldState.elapsedSimulationSeconds / kSecondsPerJulianYear - 10000.0) < 1.0e-9 &&
                    std::abs(worldState.pendingOrbitalWarpSeconds / kSecondsPerJulianYear - 99.0) < 1.0e-9 &&
                    worldState.isPendingOrbitalWarpGeological;

                // Queue the remaining 9 x (+100 y) requests: all must stay at +10,000 y and accumulate to 999 y.
                for (int centuryIndex = 1; centuryIndex < 10 && crossingRunsSucceeded; ++centuryIndex) {
                    crossingRunsSucceeded = advanceDiscreteGeologicalDuration(
                        graphicsDevice, simulationEngine, worldState, 100.0, 32U
                    );
                    const double expectedPendingYears = 99.0 + static_cast<double>(centuryIndex) * 100.0;
                    if (worldState.completedSimulationSteps != 2487ULL ||
                        std::abs(worldState.elapsedSimulationSeconds / kSecondsPerJulianYear - 10000.0) >= 1.0e-9 ||
                        std::abs(worldState.pendingOrbitalWarpSeconds / kSecondsPerJulianYear - expectedPendingYears) >= 1.0e-9 ||
                        !worldState.isPendingOrbitalWarpGeological) {
                        boundaryModePreserved = false;
                    }
                }
                if (crossingRunsSucceeded) {
                    crossingRunsSucceeded =
                        captureCrossingResult(simulationEngine, worldState, crossingTenCenturies) &&
                        advanceDiscreteGeologicalDuration(graphicsDevice, simulationEngine, worldState, 1.0, 32U) &&
                        captureCrossingResult(simulationEngine, worldState, toppedOffTenCenturies);
                }
            }
            simulationEngine.shutdown();
        }

        // 3) Continuous 100 y/s (10 s) and 1 ky/s (1 s) from +9,999 y
        auto runCrossingContinuous = [&](
            double warpRateYearsPerSecond,
            double frameDeltaSeconds,
            std::uint32_t frameCount,
            CrossingRunResult& outputResult
        ) -> bool {
            engine::world::SimulationWorldState worldState{};
            render::simulation::GpuSimulationEngine simulationEngine;
            const bool succeeded =
                initializeAtNineThousandNineHundredNinetyNineYears(worldState, simulationEngine) &&
                advanceContinuousOrbitalWarp(
                    graphicsDevice, simulationEngine, worldState, warpRateYearsPerSecond, frameDeltaSeconds, frameCount, 32U
                ) &&
                captureCrossingResult(simulationEngine, worldState, outputResult);
            simulationEngine.shutdown();
            return succeeded;
        };

        if (crossingRunsSucceeded) {
            crossingRunsSucceeded =
                runCrossingContinuous(100.0, 1.0 / 60.0, 600U, crossingContinuous100Years) &&
                runCrossingContinuous(1000.0, 1.0 / 60.0, 60U, crossingContinuous1Kiloyear);
        }

        const std::array<std::pair<const char*, const CrossingRunResult*>, 3> crossingCandidates = {{
            {"10x+100y", &crossingTenCenturies},
            {"100y/s", &crossingContinuous100Years},
            {"1ky/s", &crossingContinuous1Kiloyear},
        }};

        bool allCrossingMatchesExact =
            crossingRunsSucceeded &&
            boundaryModePreserved &&
            seasonalResumeVerified &&
            crossingSingleKiloyear.completedSteps == 2487ULL &&
            std::abs(crossingSingleKiloyear.elapsedYears - 10000.0) < 1.0e-9 &&
            std::abs(crossingSingleKiloyear.pendingYears - 999.0) < 1.0e-6 &&
            crossingSingleKiloyear.isPendingGeological;

        for (const auto& [label, candidate] : crossingCandidates) {
            const PlanetBufferComparisonMetrics comparison = comparePlanetAndMantleBuffersDetailed(
                crossingSingleKiloyear.planetStates,
                crossingSingleKiloyear.mantleStates,
                candidate->planetStates,
                candidate->mantleStates
            );
            const bool candidateMatches =
                candidate->completedSteps == 2487ULL &&
                std::abs(candidate->elapsedYears - 10000.0) < 1.0e-9 &&
                std::abs(candidate->pendingYears - 999.0) < 1.0e-5 &&
                candidate->isPendingGeological &&
                comparison.isBitIdentical &&
                comparison.differingPlanetCellCount == 0U &&
                comparison.differingMantleColumnCount == 0U &&
                comparison.maximumSurfaceTemperatureDifferenceKelvin == 0.0;
            if (!candidateMatches) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#97 1a-cross +9999y->+10ky 1x+1ky vs %s): steps=(%llu vs %llu) "
                    "elapsed=(%.9f vs %.9f y) pending=(%.6f vs %.6f y) geo=(%d vs %d) diffCells=%u diffMantle=%u maxDeltaT=%.6f K\n",
                    label,
                    static_cast<unsigned long long>(crossingSingleKiloyear.completedSteps),
                    static_cast<unsigned long long>(candidate->completedSteps),
                    crossingSingleKiloyear.elapsedYears,
                    candidate->elapsedYears,
                    crossingSingleKiloyear.pendingYears,
                    candidate->pendingYears,
                    crossingSingleKiloyear.isPendingGeological ? 1 : 0,
                    candidate->isPendingGeological ? 1 : 0,
                    comparison.differingPlanetCellCount,
                    comparison.differingMantleColumnCount,
                    comparison.maximumSurfaceTemperatureDifferenceKelvin
                );
                allCrossingMatchesExact = false;
            }
        }

        const PlanetBufferComparisonMetrics toppedOffComparison = comparePlanetAndMantleBuffersDetailed(
            toppedOffSingleKiloyear.planetStates,
            toppedOffSingleKiloyear.mantleStates,
            toppedOffTenCenturies.planetStates,
            toppedOffTenCenturies.mantleStates
        );
        const bool toppedOffExact =
            toppedOffSingleKiloyear.completedSteps == 2488ULL &&
            toppedOffTenCenturies.completedSteps == 2488ULL &&
            std::abs(toppedOffSingleKiloyear.elapsedYears - 11000.0) < 1.0e-9 &&
            std::abs(toppedOffTenCenturies.elapsedYears - 11000.0) < 1.0e-9 &&
            toppedOffSingleKiloyear.pendingYears == 0.0 &&
            toppedOffTenCenturies.pendingYears == 0.0 &&
            !toppedOffSingleKiloyear.isPendingGeological &&
            !toppedOffTenCenturies.isPendingGeological &&
            toppedOffComparison.isBitIdentical &&
            toppedOffComparison.differingPlanetCellCount == 0U &&
            toppedOffComparison.differingMantleColumnCount == 0U &&
            toppedOffComparison.maximumSurfaceTemperatureDifferenceKelvin == 0.0;

        if (!allCrossingMatchesExact || !toppedOffExact) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#97 1a-cross): allCrossing=%d toppedOff=%d boundaryMode=%d seasonalResume=%d\n",
                allCrossingMatchesExact ? 1 : 0,
                toppedOffExact ? 1 : 0,
                boundaryModePreserved ? 1 : 0,
                seasonalResumeVerified ? 1 : 0
            );
            return false;
        }
        std::printf(
            "[test-gpu] #97 P2 Unaligned 10ky Crossing (+9,999y -> +10,000y[+999y held] -> +11,000y: 1x+1ky vs 10x+100y vs 100y/s vs 1ky/s): "
            "PASS | steps=2487/2488 diffCells=0/%zu diffMantle=0/%zu maxDeltaT=0.000 K\n",
            crossingSingleKiloyear.planetStates.size(),
            crossingSingleKiloyear.mantleStates.size()
        );

        // 4) Paused +9,999 y discrete +100 y with stored live 1x vs stored seasonal 1 y/s (and diurnal 1 d/s):
        //    Preserving the geological tier over a stored seasonal/diurnal warp rate while paused (#97 P2 review).
        CrossingRunResult pausedLiveHundredYears{};
        CrossingRunResult pausedSeasonalOneYearRateHundredYears{};
        CrossingRunResult pausedDiurnalOneDayRateHundredYears{};
        auto runPausedHundredYearAtStoredRate = [&](
            double storedWarpRateSecondsPerSecond,
            CrossingRunResult& outputResult
        ) -> bool {
            engine::world::SimulationWorldState worldState{};
            render::simulation::GpuSimulationEngine simulationEngine;
            bool succeeded = initializeAtNineThousandNineHundredNinetyNineYears(worldState, simulationEngine);
            if (succeeded) {
                if (storedWarpRateSecondsPerSecond > 0.0) {
                    engine::world::setOrbitalWarpRate(worldState, storedWarpRateSecondsPerSecond);
                } else {
                    engine::world::setOrbitalWarpRate(worldState, 0.0);
                }
                worldState.isSimulationPaused = true;
                engine::world::queueOrbitalTimeWarpDuration(worldState, 100.0 * kSecondsPerJulianYear);
                while (worldState.pendingOrbitalWarpSeconds > 1.0e-6) {
                    const double remainingBeforeDispatch = worldState.pendingOrbitalWarpSeconds;
                    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                    if (commandBuffer == nullptr) {
                        succeeded = false;
                        break;
                    }
                    const std::uint32_t dispatchedSteps =
                        simulationEngine.dispatchOrbitalTimeWarpBudget(commandBuffer, worldState, 1.0 / 60.0, 32U);
                    SDL_GPUFence* submittedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
                    simulationEngine.trackSubmittedFence(submittedFence, false, &worldState);
                    if (submittedFence == nullptr) {
                        succeeded = false;
                        break;
                    }
                    if (dispatchedSteps == 0U || worldState.pendingOrbitalWarpSeconds >= remainingBeforeDispatch) {
                        break;
                    }
                }
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
                if (succeeded) {
                    succeeded = captureCrossingResult(simulationEngine, worldState, outputResult);
                }
            }
            simulationEngine.shutdown();
            return succeeded;
        };

        const bool pausedStoredRateRunsSucceeded =
            runPausedHundredYearAtStoredRate(0.0, pausedLiveHundredYears) &&
            runPausedHundredYearAtStoredRate(kSecondsPerJulianYear, pausedSeasonalOneYearRateHundredYears) &&
            runPausedHundredYearAtStoredRate(86400.0, pausedDiurnalOneDayRateHundredYears);
        const PlanetBufferComparisonMetrics pausedSeasonalComparison = comparePlanetAndMantleBuffersDetailed(
            pausedLiveHundredYears.planetStates,
            pausedLiveHundredYears.mantleStates,
            pausedSeasonalOneYearRateHundredYears.planetStates,
            pausedSeasonalOneYearRateHundredYears.mantleStates
        );
        const PlanetBufferComparisonMetrics pausedDiurnalComparison = comparePlanetAndMantleBuffersDetailed(
            pausedLiveHundredYears.planetStates,
            pausedLiveHundredYears.mantleStates,
            pausedDiurnalOneDayRateHundredYears.planetStates,
            pausedDiurnalOneDayRateHundredYears.mantleStates
        );
        const bool pausedStoredRateMatchesExact =
            pausedStoredRateRunsSucceeded &&
            pausedLiveHundredYears.completedSteps == 2487ULL &&
            pausedSeasonalOneYearRateHundredYears.completedSteps == 2487ULL &&
            pausedDiurnalOneDayRateHundredYears.completedSteps == 2487ULL &&
            std::abs(pausedLiveHundredYears.elapsedYears - 10000.0) < 1.0e-9 &&
            std::abs(pausedSeasonalOneYearRateHundredYears.elapsedYears - 10000.0) < 1.0e-9 &&
            std::abs(pausedDiurnalOneDayRateHundredYears.elapsedYears - 10000.0) < 1.0e-9 &&
            std::abs(pausedLiveHundredYears.pendingYears - 99.0) < 1.0e-9 &&
            std::abs(pausedSeasonalOneYearRateHundredYears.pendingYears - 99.0) < 1.0e-9 &&
            std::abs(pausedDiurnalOneDayRateHundredYears.pendingYears - 99.0) < 1.0e-9 &&
            pausedLiveHundredYears.isPendingGeological &&
            pausedSeasonalOneYearRateHundredYears.isPendingGeological &&
            pausedDiurnalOneDayRateHundredYears.isPendingGeological &&
            pausedSeasonalComparison.isBitIdentical &&
            pausedDiurnalComparison.isBitIdentical &&
            pausedSeasonalComparison.differingPlanetCellCount == 0U &&
            pausedSeasonalComparison.differingMantleColumnCount == 0U &&
            pausedSeasonalComparison.maximumSurfaceTemperatureDifferenceKelvin == 0.0 &&
            pausedDiurnalComparison.differingPlanetCellCount == 0U &&
            pausedDiurnalComparison.differingMantleColumnCount == 0U &&
            pausedDiurnalComparison.maximumSurfaceTemperatureDifferenceKelvin == 0.0;
        if (!pausedStoredRateMatchesExact) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#97 paused +100y at +9999y live 1x vs 1y/s vs 1d/s): "
                "steps=(%llu vs %llu vs %llu) elapsed=(%.3f vs %.3f vs %.3f y) pending=(%.3f vs %.3f vs %.3f y) "
                "diff1y=%u/%u maxDeltaT1y=%.6f K diff1d=%u/%u maxDeltaT1d=%.6f K\n",
                static_cast<unsigned long long>(pausedLiveHundredYears.completedSteps),
                static_cast<unsigned long long>(pausedSeasonalOneYearRateHundredYears.completedSteps),
                static_cast<unsigned long long>(pausedDiurnalOneDayRateHundredYears.completedSteps),
                pausedLiveHundredYears.elapsedYears,
                pausedSeasonalOneYearRateHundredYears.elapsedYears,
                pausedDiurnalOneDayRateHundredYears.elapsedYears,
                pausedLiveHundredYears.pendingYears,
                pausedSeasonalOneYearRateHundredYears.pendingYears,
                pausedDiurnalOneDayRateHundredYears.pendingYears,
                pausedSeasonalComparison.differingPlanetCellCount,
                pausedSeasonalComparison.differingMantleColumnCount,
                pausedSeasonalComparison.maximumSurfaceTemperatureDifferenceKelvin,
                pausedDiurnalComparison.differingPlanetCellCount,
                pausedDiurnalComparison.differingMantleColumnCount,
                pausedDiurnalComparison.maximumSurfaceTemperatureDifferenceKelvin
            );
            return false;
        }
        std::printf(
            "[test-gpu] #97 P2 Paused +9,999y +100y Stored-Rate Parity (live 1x vs paused 1y/s vs paused 1d/s): "
            "PASS | steps=2487 (+1 -> +10,000y, 99y held) diffCells=0/%zu diffMantle=0/%zu maxDeltaT=0.000 K\n",
            pausedLiveHundredYears.planetStates.size(),
            pausedLiveHundredYears.mantleStates.size()
        );
    }

    // 1b. Cross-epoch +100,000 y bit-identity across 100ky/s (budget=8), 1My/s (budget=32), and discrete +100ky (budget=16),
    //     plus 100y/s continuous vs discrete +10y within the [0, 100y) seasonal/nucleation epoch.
    {
        engine::world::SimulationWorldState worldRate100Kiloyears = createOrbitalWorldWithSeed(42ULL);
        engine::world::SimulationWorldState worldRate1Megayear = createOrbitalWorldWithSeed(42ULL);
        engine::world::SimulationWorldState worldDiscrete100Kiloyears = createOrbitalWorldWithSeed(42ULL);
        render::simulation::GpuSimulationEngine engineRate100Kiloyears;
        render::simulation::GpuSimulationEngine engineRate1Megayear;
        render::simulation::GpuSimulationEngine engineDiscrete100Kiloyears;
        if (!engineRate100Kiloyears.initialize(graphicsDevice, worldRate100Kiloyears) ||
            !engineRate1Megayear.initialize(graphicsDevice, worldRate1Megayear) ||
            !engineDiscrete100Kiloyears.initialize(graphicsDevice, worldDiscrete100Kiloyears)) {
            std::fprintf(stderr, "[test-gpu] FAILED (#97 1b): +100ky engine initialization failed\n");
            return false;
        }
        const bool advanced100Kiloyears = advanceContinuousOrbitalWarp(
            graphicsDevice, engineRate100Kiloyears, worldRate100Kiloyears, 100000.0, 0.05, 20U, 8U
        );
        const bool advanced1Megayear = advanceContinuousOrbitalWarp(
            graphicsDevice, engineRate1Megayear, worldRate1Megayear, 1000000.0, 0.05, 2U, 32U
        );
        const bool advancedDiscrete100Kiloyears = advanceDiscreteGeologicalDuration(
            graphicsDevice, engineDiscrete100Kiloyears, worldDiscrete100Kiloyears, 100000.0, 16U
        );
        std::vector<engine::gpu::GpuPlanetCellState> planet100Kiloyears, planet1Megayear, planetDiscrete100Kiloyears;
        std::vector<engine::gpu::GpuPlanetMantleLayerState> mantle100Kiloyears, mantle1Megayear, mantleDiscrete100Kiloyears;
        const bool downloadedDeep =
            advanced100Kiloyears && advanced1Megayear && advancedDiscrete100Kiloyears &&
            engineRate100Kiloyears.downloadActivePlanetAndMantleStates(planet100Kiloyears, mantle100Kiloyears) &&
            engineRate1Megayear.downloadActivePlanetAndMantleStates(planet1Megayear, mantle1Megayear) &&
            engineDiscrete100Kiloyears.downloadActivePlanetAndMantleStates(planetDiscrete100Kiloyears, mantleDiscrete100Kiloyears);
        engineRate100Kiloyears.shutdown();
        engineRate1Megayear.shutdown();
        engineDiscrete100Kiloyears.shutdown();

        if (!downloadedDeep ||
            worldRate100Kiloyears.completedSimulationSteps != 1389ULL ||
            worldRate1Megayear.completedSimulationSteps != 1389ULL ||
            worldDiscrete100Kiloyears.completedSimulationSteps != 1389ULL ||
            !comparePlanetAndMantleBuffersBitIdentical(
                planet100Kiloyears, mantle100Kiloyears, planet1Megayear, mantle1Megayear
            ) ||
            !comparePlanetAndMantleBuffersBitIdentical(
                planet100Kiloyears, mantle100Kiloyears, planetDiscrete100Kiloyears, mantleDiscrete100Kiloyears
            )) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#97 1b): +100ky cross-epoch bit-identity failed (steps: %llu, %llu, %llu)\n",
                static_cast<unsigned long long>(worldRate100Kiloyears.completedSimulationSteps),
                static_cast<unsigned long long>(worldRate1Megayear.completedSimulationSteps),
                static_cast<unsigned long long>(worldDiscrete100Kiloyears.completedSimulationSteps)
            );
            return false;
        }

        engine::world::SimulationWorldState worldRate100Years = createOrbitalWorldWithSeed(42ULL);
        engine::world::SimulationWorldState worldDiscrete10Years = createOrbitalWorldWithSeed(42ULL);
        render::simulation::GpuSimulationEngine engineRate100Years;
        render::simulation::GpuSimulationEngine engineDiscrete10Years;
        if (!engineRate100Years.initialize(graphicsDevice, worldRate100Years) ||
            !engineDiscrete10Years.initialize(graphicsDevice, worldDiscrete10Years)) {
            std::fprintf(stderr, "[test-gpu] FAILED (#97 1b): +10y engine initialization failed\n");
            return false;
        }

        const bool advanced100Years = advanceContinuousOrbitalWarp(
            graphicsDevice, engineRate100Years, worldRate100Years, 100.0, 0.02, 5U, 4U
        );
        const bool advancedDiscrete = advanceDiscreteGeologicalDuration(
            graphicsDevice, engineDiscrete10Years, worldDiscrete10Years, 10.0, 32U
        );

        std::vector<engine::gpu::GpuPlanetCellState> planetContinuous, planetDiscrete;
        std::vector<engine::gpu::GpuPlanetMantleLayerState> mantleContinuous, mantleDiscrete;
        const bool downloaded =
            advanced100Years && advancedDiscrete &&
            engineRate100Years.downloadActivePlanetAndMantleStates(planetContinuous, mantleContinuous) &&
            engineDiscrete10Years.downloadActivePlanetAndMantleStates(planetDiscrete, mantleDiscrete);

        engineRate100Years.shutdown();
        engineDiscrete10Years.shutdown();

        if (!downloaded ||
            worldRate100Years.completedSimulationSteps != 120ULL ||
            worldDiscrete10Years.completedSimulationSteps != 120ULL ||
            !comparePlanetAndMantleBuffersBitIdentical(
                planetContinuous, mantleContinuous, planetDiscrete, mantleDiscrete
            )) {
            std::fprintf(stderr, "[test-gpu] FAILED (#97 1b): 100y/s continuous vs discrete +10y bit-identity failed\n");
            return false;
        }
    }

    // 1c + 2 + 3. Multi-timescale conservation (100y, 1ky, 100ky, 1My), histogram invariants, and GPU overlay rendering.
    engine::world::SimulationWorldState initialWorld = createOrbitalWorldWithSeed(42ULL);
    render::simulation::GpuSimulationEngine initialEngine;
    engine::world::SimulationWorldState evolvedWorld = createOrbitalWorldWithSeed(42ULL);
    render::simulation::GpuSimulationEngine evolvedEngine;
    render::world::WorldRenderer worldRenderer;
    application::ui::DiagnosticHud diagnosticHud;
    if (!initialEngine.initialize(graphicsDevice, initialWorld) ||
        !evolvedEngine.initialize(graphicsDevice, evolvedWorld) ||
        !worldRenderer.initialize(graphicsDevice) ||
        !diagnosticHud.initialize(graphicsDevice, 640U, 360U, 1.0f)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#97): renderer or engine initialization failed\n");
        diagnosticHud.shutdown();
        worldRenderer.shutdown();
        evolvedEngine.shutdown();
        initialEngine.shutdown();
        return false;
    }

    if (!initialEngine.syncCurrentPlanetStateBlocking(initialWorld) ||
        !verifyElevationHistogramInvariants(initialWorld.latestPlanetDiagnostics.elevationHistogram, "initial")) {
        diagnosticHud.shutdown();
        worldRenderer.shutdown();
        evolvedEngine.shutdown();
        initialEngine.shutdown();
        return false;
    }

    // Check conservation closure at 100y, 1ky, 100ky, and 1My milestones.
    constexpr std::array<double, 4> kMilestoneIncrementsYears = {100.0, 900.0, 99000.0, 900000.0};
    constexpr std::array<const char*, 4> kMilestoneLabels = {"+100y", "+1ky", "+100ky", "+1My"};
    for (std::size_t milestoneIndex = 0U; milestoneIndex < kMilestoneIncrementsYears.size(); ++milestoneIndex) {
        if (!advanceDiscreteGeologicalDuration(
                graphicsDevice, evolvedEngine, evolvedWorld, kMilestoneIncrementsYears[milestoneIndex], 256U
            ) ||
            !evolvedEngine.syncCurrentPlanetStateBlocking(evolvedWorld)) {
            std::fprintf(stderr, "[test-gpu] FAILED (#97 1c): failed to evolve milestone %s\n", kMilestoneLabels[milestoneIndex]);
            diagnosticHud.shutdown();
            worldRenderer.shutdown();
            evolvedEngine.shutdown();
            initialEngine.shutdown();
            return false;
        }
        const auto& diagnostics = evolvedWorld.latestPlanetDiagnostics;
        const bool milestoneHealthy =
            std::isfinite(diagnostics.relativeMassDrift) &&
            std::isfinite(diagnostics.relativeEnergyBudgetDrift) &&
            std::isfinite(diagnostics.relativeCrustMantleMassDrift) &&
            std::abs(diagnostics.relativeMassDrift) < 1.0e-6 &&
            std::abs(diagnostics.relativeEnergyBudgetDrift) < 1.0e-6 &&
            std::abs(diagnostics.relativeCrustMantleMassDrift) < 1.0e-5 &&
            verifyElevationHistogramInvariants(diagnostics.elevationHistogram, kMilestoneLabels[milestoneIndex]);
        if (!milestoneHealthy) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#97 1c %s): dM=%+.3e dE=%+.3e cmDrift=%+.3e\n",
                kMilestoneLabels[milestoneIndex],
                diagnostics.relativeMassDrift,
                diagnostics.relativeEnergyBudgetDrift,
                diagnostics.relativeCrustMantleMassDrift
            );
            diagnosticHud.shutdown();
            worldRenderer.shutdown();
            evolvedEngine.shutdown();
            initialEngine.shutdown();
            return false;
        }
    }

    // Verify 1My evolved relief and multi-bin hypsometric distribution.
    const auto& evolvedHistogram = evolvedWorld.latestPlanetDiagnostics.elevationHistogram;
    const double evolvedReliefMeters =
        evolvedHistogram.maximumElevationMeters - evolvedHistogram.minimumElevationMeters;
    std::uint32_t populatedBinCount = 0U;
    for (double fraction : evolvedHistogram.binAreaFractions) {
        if (fraction > 1.0e-4) {
            ++populatedBinCount;
        }
    }
    if (evolvedReliefMeters < 500.0 || populatedBinCount < 4U) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#97 histogram 1My): relief=%.2f m populatedBins=%u\n",
            evolvedReliefMeters,
            populatedBinCount
        );
        diagnosticHud.shutdown();
        worldRenderer.shutdown();
        evolvedEngine.shutdown();
        initialEngine.shutdown();
        return false;
    }

    // 2. Render offscreen Metal frames for all 6 active overlays + reserved Slice 5 baseline on 3D globe AND 2:1 flat map.
    constexpr std::uint32_t kOffscreenWidth = 640U;
    constexpr std::uint32_t kOffscreenHeight = 360U;
    SDL_GPUTextureCreateInfo colorTargetInfo{};
    colorTargetInfo.type = SDL_GPU_TEXTURETYPE_2D;
    colorTargetInfo.format = graphicsDevice.swapchainFormat();
    colorTargetInfo.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET;
    colorTargetInfo.width = kOffscreenWidth;
    colorTargetInfo.height = kOffscreenHeight;
    colorTargetInfo.layer_count_or_depth = 1U;
    colorTargetInfo.num_levels = 1U;
    colorTargetInfo.sample_count = SDL_GPU_SAMPLECOUNT_1;
    SDL_GPUTexture* offscreenColorTexture = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &colorTargetInfo);

    SDL_GPUTextureCreateInfo depthTargetInfo = colorTargetInfo;
    depthTargetInfo.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    depthTargetInfo.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET;
    SDL_GPUTexture* offscreenDepthTexture = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &depthTargetInfo);

    SDL_GPUTransferBufferCreateInfo transferBufferInfo{};
    transferBufferInfo.usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD;
    transferBufferInfo.size = kOffscreenWidth * kOffscreenHeight * 4U;
    SDL_GPUTransferBuffer* downloadTransferBuffer =
        SDL_CreateGPUTransferBuffer(graphicsDevice.deviceHandle(), &transferBufferInfo);

    if (offscreenColorTexture == nullptr || offscreenDepthTexture == nullptr || downloadTransferBuffer == nullptr) {
        if (downloadTransferBuffer != nullptr) {
            SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadTransferBuffer);
        }
        if (offscreenDepthTexture != nullptr) {
            SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), offscreenDepthTexture);
        }
        if (offscreenColorTexture != nullptr) {
            SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), offscreenColorTexture);
        }
        diagnosticHud.shutdown();
        worldRenderer.shutdown();
        evolvedEngine.shutdown();
        initialEngine.shutdown();
        return false;
    }

    using engine::camera::OrbitalDiagnosticOverlayMode;
    constexpr std::array<OrbitalDiagnosticOverlayMode, 7> kTestedOverlayModes = {
        OrbitalDiagnosticOverlayMode::NaturalSurface,
        OrbitalDiagnosticOverlayMode::CrustAndLithosphereThickness,
        OrbitalDiagnosticOverlayMode::ThermalState,
        OrbitalDiagnosticOverlayMode::BulkDensity,
        OrbitalDiagnosticOverlayMode::CrustAge,
        OrbitalDiagnosticOverlayMode::GeothermalFlux,
        OrbitalDiagnosticOverlayMode::LithosphericStress,
    };

    bool overlaysPassed = true;
    for (int projectionIndex = 0; projectionIndex < 2 && overlaysPassed; ++projectionIndex) {
        const bool isFlatMap = (projectionIndex == 1);
        std::array<OrbitalOverlayPixelSummary, 7> evolvedSummaries{};
        std::array<OrbitalOverlayPixelSummary, 7> initialSummaries{};
        for (std::size_t modeIndex = 0U; modeIndex < kTestedOverlayModes.size(); ++modeIndex) {
            if (!renderOrbitalOverlayAndSummarize(
                    graphicsDevice,
                    worldRenderer,
                    evolvedEngine,
                    evolvedWorld,
                    offscreenColorTexture,
                    offscreenDepthTexture,
                    downloadTransferBuffer,
                    kOffscreenWidth,
                    kOffscreenHeight,
                    isFlatMap,
                    kTestedOverlayModes[modeIndex],
                    evolvedSummaries[modeIndex]
                ) ||
                !renderOrbitalOverlayAndSummarize(
                    graphicsDevice,
                    worldRenderer,
                    initialEngine,
                    initialWorld,
                    offscreenColorTexture,
                    offscreenDepthTexture,
                    downloadTransferBuffer,
                    kOffscreenWidth,
                    kOffscreenHeight,
                    isFlatMap,
                    kTestedOverlayModes[modeIndex],
                    initialSummaries[modeIndex]
                )) {
                overlaysPassed = false;
                break;
            }
        }
        if (!overlaysPassed) {
            break;
        }

        // Every mode must render substantial visible pixels.
        for (std::size_t modeIndex = 0U; modeIndex < kTestedOverlayModes.size(); ++modeIndex) {
            if (evolvedSummaries[modeIndex].nonBackgroundPixelCount < 2000U) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#97 overlay proj=%d mode=%zu): too few visible pixels (%u)\n",
                    projectionIndex,
                    modeIndex,
                    evolvedSummaries[modeIndex].nonBackgroundPixelCount
                );
                overlaysPassed = false;
            }
        }

        // Active diagnostic overlays (modes 1..5) must be pairwise distinct and distinct from NaturalSurface (0).
        for (std::size_t firstMode = 0U; firstMode < 6U; ++firstMode) {
            for (std::size_t secondMode = firstMode + 1U; secondMode < 6U; ++secondMode) {
                const double colorDistance = computeColorDistanceRgb(evolvedSummaries[firstMode], evolvedSummaries[secondMode]);
                if (colorDistance < 12.0) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#97 overlay proj=%d): modes %zu and %zu too similar (dRGB=%.2f)\n",
                        projectionIndex,
                        firstMode,
                        secondMode,
                        colorDistance
                    );
                    overlaysPassed = false;
                }
            }
        }

        // Authoritative GPU buffer causal response: every active overlay (1..5) must change materially from t=0 to +1My.
        for (std::size_t modeIndex = 1U; modeIndex <= 5U; ++modeIndex) {
            const double evolutionColorDelta =
                computeColorDistanceRgb(initialSummaries[modeIndex], evolvedSummaries[modeIndex]);
            if (evolutionColorDelta < 15.0) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#97 overlay causal proj=%d mode=%zu): t=0 vs +1My delta too small (dRGB=%.2f)\n",
                    projectionIndex,
                    modeIndex,
                    evolutionColorDelta
                );
                overlaysPassed = false;
            }
        }

        // Reserved Slice 5 slot (index 6 = LithosphericStress) must be clean neutral slate (low chroma, identical t=0 vs +1My mean).
        const OrbitalOverlayPixelSummary& reservedSummary = evolvedSummaries[6];
        if (reservedSummary.meanChromaSpread > 35.0 ||
            reservedSummary.meanRed < 25.0 ||
            reservedSummary.meanBlue < reservedSummary.meanRed) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#97 reserved Slice 5 proj=%d): RGB=(%.1f,%.1f,%.1f) chroma=%.1f\n",
                projectionIndex,
                reservedSummary.meanRed,
                reservedSummary.meanGreen,
                reservedSummary.meanBlue,
                reservedSummary.meanChromaSpread
            );
            overlaysPassed = false;
        }
    }

    // Verify RmlUi HUD telemetry + overlay selector + elevation histogram update & render cleanly.
    if (overlaysPassed) {
        for (std::size_t modeIndex = 0U; modeIndex < 6U; ++modeIndex) {
            evolvedWorld.cameraState.orbitalDiagnosticOverlayMode = kTestedOverlayModes[modeIndex];
            const engine::world::FrameDiagnosticReport orbitalReport = engine::world::buildFrameDiagnosticReport(
                evolvedWorld,
                evolvedEngine.latestProbeResult(),
                640.0f / 360.0f,
                0.5f,
                0.5f,
                60.0
            );
            diagnosticHud.updateTelemetry(orbitalReport);
        }
        SDL_GPUCommandBuffer* hudCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (hudCommandBuffer != nullptr) {
            diagnosticHud.renderOverlay(hudCommandBuffer, offscreenColorTexture);
            diagnosticHud.finishFrameSubmission(SDL_SubmitGPUCommandBuffer(hudCommandBuffer));
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        } else {
            overlaysPassed = false;
        }
    }

    // Pass 2 Profiling: measure real Metal GPU timings across active geological warp rates & orbital overlay rendering.
    auto benchmarkWarpRateMilliseconds = [&](
        render::simulation::GpuSimulationEngine& targetEngine,
        engine::world::SimulationWorldState& targetWorld,
        double warpRateYearsPerSecond,
        std::uint32_t benchmarkFrames
    ) -> double {
        engine::world::setOrbitalWarpRate(targetWorld, 0.0);
        engine::world::setOrbitalWarpRate(targetWorld, warpRateYearsPerSecond * kSecondsPerJulianYear);
        const auto startClock = std::chrono::steady_clock::now();
        for (std::uint32_t frameIndex = 0U; frameIndex < benchmarkFrames; ++frameIndex) {
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            targetEngine.dispatchOrbitalTimeWarpBudget(commandBuffer, targetWorld, 1.0 / 60.0, 32U);
            SDL_SubmitGPUCommandBuffer(commandBuffer);
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        const auto endClock = std::chrono::steady_clock::now();
        return std::chrono::duration<double, std::milli>(endClock - startClock).count() /
               static_cast<double>(benchmarkFrames);
    };

    auto benchmarkOverlayRenderMilliseconds =
        [&](bool isFlatMap, OrbitalDiagnosticOverlayMode overlayMode, std::uint32_t benchmarkFrames) -> double {
        evolvedWorld.cameraState.orbitalFlatMapEnabled = isFlatMap;
        evolvedWorld.cameraState.orbitalDiagnosticOverlayMode = overlayMode;
        const float aspectRatio = static_cast<float>(kOffscreenWidth) / static_cast<float>(kOffscreenHeight);
        const glm::mat4 projectionMatrix = engine::camera::computeReversedZProjectionMatrix(
            evolvedWorld.cameraState.verticalFieldOfViewRadians, aspectRatio, 0.08f, 400000.0f
        );
        const glm::mat4 viewMatrix =
            engine::camera::computeCameraViewMatrix(evolvedWorld.cameraState, engine::camera::ViewMode::OrbitalGlobe);
        const glm::vec3 cameraPosition =
            engine::camera::computeActiveCameraPosition(evolvedWorld.cameraState, engine::camera::ViewMode::OrbitalGlobe);

        const auto startClock = std::chrono::steady_clock::now();
        for (std::uint32_t frameIndex = 0U; frameIndex < benchmarkFrames; ++frameIndex) {
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            worldRenderer.drawWorld(
                commandBuffer,
                offscreenColorTexture,
                offscreenDepthTexture,
                {kOffscreenWidth, kOffscreenHeight},
                evolvedEngine,
                evolvedWorld,
                projectionMatrix * viewMatrix,
                cameraPosition,
                glm::normalize(glm::vec3{0.55f, 0.72f, 0.42f})
            );
            worldRenderer.resolveHorizonSubmission(commandBuffer, SDL_SubmitGPUCommandBuffer(commandBuffer));
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        const auto endClock = std::chrono::steady_clock::now();
        return std::chrono::duration<double, std::milli>(endClock - startClock).count() /
               static_cast<double>(benchmarkFrames);
    };

    const double compute100YearsMilliseconds = benchmarkWarpRateMilliseconds(initialEngine, initialWorld, 100.0, 30U);
    if (!advanceDiscreteGeologicalDuration(graphicsDevice, initialEngine, initialWorld, 50.0, 256U)) {
        overlaysPassed = false;
    }
    const double compute1KiloyearMilliseconds = benchmarkWarpRateMilliseconds(initialEngine, initialWorld, 1000.0, 60U);
    const double compute100KiloyearsMilliseconds = benchmarkWarpRateMilliseconds(evolvedEngine, evolvedWorld, 100000.0, 30U);
    const double compute1MegayearMilliseconds = benchmarkWarpRateMilliseconds(evolvedEngine, evolvedWorld, 1000000.0, 30U);

    const double renderGlobeNaturalMilliseconds =
        benchmarkOverlayRenderMilliseconds(false, OrbitalDiagnosticOverlayMode::NaturalSurface, 40U);
    const double renderGlobeThicknessMilliseconds =
        benchmarkOverlayRenderMilliseconds(false, OrbitalDiagnosticOverlayMode::CrustAndLithosphereThickness, 40U);
    const double renderGlobeThermalMilliseconds =
        benchmarkOverlayRenderMilliseconds(false, OrbitalDiagnosticOverlayMode::ThermalState, 40U);
    const double renderFlatThermalMilliseconds =
        benchmarkOverlayRenderMilliseconds(true, OrbitalDiagnosticOverlayMode::ThermalState, 40U);

    const auto histogramStartClock = std::chrono::steady_clock::now();
    for (std::uint32_t repeatIndex = 0U; repeatIndex < 10U; ++repeatIndex) {
        const auto benchmarkHistogram = simulation::planet::computePlanetElevationHistogram(
            evolvedWorld.planetGrid, evolvedWorld.planetConfiguration, evolvedWorld.currentPlanetState
        );
        if (benchmarkHistogram.totalSurfaceAreaFraction <= 0.0) {
            overlaysPassed = false;
        }
    }
    const double histogramCpuMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - histogramStartClock).count() / 10.0;

    SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadTransferBuffer);
    SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), offscreenDepthTexture);
    SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), offscreenColorTexture);
    diagnosticHud.shutdown();
    worldRenderer.shutdown();
    evolvedEngine.shutdown();
    initialEngine.shutdown();

    if (!overlaysPassed) {
        return false;
    }

    // 4. Same-seed A/B ablation comparison on GPU with conservation closure and distinct physical outcomes.
    AblationArmSnapshot baselineArm{};
    AblationArmSnapshot noDifferentiationArm{};
    AblationArmSnapshot noConvectionArm{};
    if (!runAblationArmForTest(graphicsDevice, 42ULL, 10000.0, true, true, baselineArm) ||
        !runAblationArmForTest(graphicsDevice, 42ULL, 10000.0, false, true, noDifferentiationArm) ||
        !runAblationArmForTest(graphicsDevice, 42ULL, 10000.0, true, false, noConvectionArm)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#97 4): A/B ablation GPU run failed\n");
        return false;
    }

    auto isArmConserved = [](const AblationArmSnapshot& arm) noexcept -> bool {
        return std::abs(arm.diagnostics.relativeMassDrift) < 1.0e-6 &&
               std::abs(arm.diagnostics.relativeEnergyBudgetDrift) < 1.0e-6 &&
               std::abs(arm.diagnostics.relativeCrustMantleMassDrift) < 1.0e-5 &&
               std::abs(arm.diagnostics.elevationHistogram.totalSurfaceAreaFraction - 1.0) < 1.0e-9;
    };

    const double baselineRelief =
        baselineArm.surfaceElevationMeters.maximumValue - baselineArm.surfaceElevationMeters.minimumValue;
    const double noDifferentiationRelief =
        noDifferentiationArm.surfaceElevationMeters.maximumValue - noDifferentiationArm.surfaceElevationMeters.minimumValue;
    const double mantleTemperatureDeltaKelvin =
        std::abs(noConvectionArm.upperMantleTemperatureKelvin.meanValue - baselineArm.upperMantleTemperatureKelvin.meanValue);

    const bool ablationPassed =
        isArmConserved(baselineArm) &&
        isArmConserved(noDifferentiationArm) &&
        isArmConserved(noConvectionArm) &&
        baselineArm.chemicalCrustMeters.meanValue > 1000.0 &&
        noDifferentiationArm.chemicalCrustMeters.maximumValue < 1.0e-6 &&
        std::abs(noDifferentiationArm.crustDensityKilogramsPerCubicMeter.meanValue - 3300.0) < 1.0e-3 &&
        (baselineRelief - noDifferentiationRelief) > 500.0 &&
        mantleTemperatureDeltaKelvin > 200.0;

    if (!ablationPassed) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#97 4): baselineCrust=%.1f noDiffCrust=%.1f reliefDelta=%.1f mantleTDelta=%.1f\n",
            baselineArm.chemicalCrustMeters.meanValue,
            noDifferentiationArm.chemicalCrustMeters.maximumValue,
            baselineRelief - noDifferentiationRelief,
            mantleTemperatureDeltaKelvin
        );
        return false;
    }

    if (!verifyOrbitalTimeWarpSubmissionRollback107(graphicsDevice)) {
        return false;
    }

    if (!verifyAblationExperimentDurationAndReporting144(graphicsDevice)) {
        return false;
    }

    std::printf(
        "[test-gpu] #97 Geological Warp, Overlays, Histogram & A/B Lab: PASS | "
        "1My(dM=%+.2e dE=%+.2e cm=%+.2e relief=%.0fm bins=%u) | "
        "warpMs(100y=%.3f 1ky=%.3f 100ky=%.3f 1My=%.3f) | "
        "renderMs(nat=%.3f thick=%.3f therm=%.3f flatTherm=%.3f) | histCpu=%.3fms | "
        "AB(dRelief=%.0fm dMantleT=%.1fK)\n",
        evolvedWorld.latestPlanetDiagnostics.relativeMassDrift,
        evolvedWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift,
        evolvedWorld.latestPlanetDiagnostics.relativeCrustMantleMassDrift,
        evolvedReliefMeters,
        populatedBinCount,
        compute100YearsMilliseconds,
        compute1KiloyearMilliseconds,
        compute100KiloyearsMilliseconds,
        compute1MegayearMilliseconds,
        renderGlobeNaturalMilliseconds,
        renderGlobeThicknessMilliseconds,
        renderGlobeThermalMilliseconds,
        renderFlatThermalMilliseconds,
        histogramCpuMilliseconds,
        baselineRelief - noDifferentiationRelief,
        mantleTemperatureDeltaKelvin
    );
    return true;
}

} // namespace derivean::application::test
