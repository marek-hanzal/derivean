#include "HorizonSubmissionTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "world/service/WorldRenderer.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <memory>

namespace derivean::application::test {

namespace {

constexpr std::uint32_t imageSide = 128U;
constexpr std::uint32_t sampleSide = 16U;
constexpr std::uint32_t colorChannelCount = 3U;
constexpr std::uint32_t texturePixelBytes = 4U;
using CenterColors = std::array<std::uint8_t, sampleSide * sampleSide * colorChannelCount>;

struct HorizonRenderTargets {
    SDL_GPUTexture* color;
    SDL_GPUTexture* depth;
    SDL_GPUTransferBuffer* download;
};

bool recordHorizonFrame(
    SDL_GPUDevice* device,
    render::world::WorldRenderer& renderer,
    const render::simulation::GpuSimulationEngine& simulationEngine,
    const engine::world::SimulationWorldState& worldState,
    const HorizonRenderTargets& targets,
    CenterColors* outputColors
) {
    const auto viewProjection = engine::camera::computeReversedZProjectionMatrix(
        worldState.cameraState.verticalFieldOfViewRadians, 1.0f, 0.08f, 2'000'000.0f
    ) * engine::camera::computeCameraViewMatrix(worldState.cameraState, worldState.activeViewMode);
    const auto cameraPosition = engine::camera::computeActiveCameraPosition(worldState.cameraState, worldState.activeViewMode);
    auto* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
    if (commandBuffer == nullptr) {
        return false;
    }
    renderer.drawWorld(
        commandBuffer, targets.color, targets.depth, {imageSide, imageSide}, simulationEngine, worldState,
        viewProjection, cameraPosition, {0.0f, 1.0f, 0.0f}
    );
    if (outputColors == nullptr) {
        const bool cancelled = SDL_CancelGPUCommandBuffer(commandBuffer);
        renderer.resolveHorizonSubmission(commandBuffer, false);
        return cancelled;
    }

    auto* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        renderer.resolveHorizonSubmission(commandBuffer, false);
        return false;
    }
    SDL_GPUTextureRegion source{};
    source.texture = targets.color;
    source.x = source.y = (imageSide - sampleSide) / 2U;
    source.w = source.h = sampleSide;
    source.d = 1U;
    SDL_GPUTextureTransferInfo destination{};
    destination.transfer_buffer = targets.download;
    destination.pixels_per_row = imageSide;
    destination.rows_per_layer = sampleSide;
    SDL_DownloadFromGPUTexture(copyPass, &source, &destination);
    SDL_EndGPUCopyPass(copyPass);
    auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    renderer.resolveHorizonSubmission(commandBuffer, fence != nullptr);
    if (fence == nullptr) {
        return false;
    }
    const bool ready = SDL_WaitForGPUFences(device, true, &fence, 1U);
    SDL_ReleaseGPUFence(device, fence);
    if (!ready) {
        return false;
    }
    const auto* pixels = static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(device, targets.download, false));
    if (pixels == nullptr) {
        return false;
    }
    for (std::uint32_t row = 0U; row < sampleSide; ++row) {
        for (std::uint32_t column = 0U; column < sampleSide; ++column) {
            const auto* sourcePixel = pixels + (row * imageSide + column) * texturePixelBytes;
            auto* destinationPixel = outputColors->data() + (row * sampleSide + column) * colorChannelCount;
            std::copy_n(sourcePixel, colorChannelCount, destinationPixel);
        }
    }
    SDL_UnmapGPUTransferBuffer(device, targets.download);
    return true;
}

double meanColor(const CenterColors& colors) {
    double sum = 0.0;
    for (const auto channel : colors) {
        sum += channel;
    }
    return sum / static_cast<double>(colors.size());
}

int maximumColorDifference(const CenterColors& first, const CenterColors& second) {
    int maximumDifference = 0;
    for (std::size_t channelIndex = 0U; channelIndex < first.size(); ++channelIndex) {
        maximumDifference = std::max(maximumDifference, std::abs(static_cast<int>(first[channelIndex]) - second[channelIndex]));
    }
    return maximumDifference;
}

} // namespace

bool verifyHorizonSubmissionRecovery(const render::device::GraphicsDevice& graphicsDevice) {
    auto worldState = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
    worldState.isSimulationPaused = true;
    worldState.cameraState.isWalkModeEnabled = false;
    worldState.cameraState.surfacePitchRadians = -1.55f;

    const auto device = graphicsDevice.deviceHandle();
    SDL_GPUTextureCreateInfo colorInformation{};
    colorInformation.type = SDL_GPU_TEXTURETYPE_2D;
    colorInformation.format = graphicsDevice.swapchainFormat();
    colorInformation.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET;
    colorInformation.width = colorInformation.height = imageSide;
    colorInformation.layer_count_or_depth = colorInformation.num_levels = 1U;
    colorInformation.sample_count = SDL_GPU_SAMPLECOUNT_1;
    auto depthInformation = colorInformation;
    depthInformation.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    depthInformation.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET;
    const auto releaseTexture = [device](SDL_GPUTexture* texture) { SDL_ReleaseGPUTexture(device, texture); };
    const std::unique_ptr<SDL_GPUTexture, decltype(releaseTexture)> colorTarget(
        SDL_CreateGPUTexture(device, &colorInformation), releaseTexture
    );
    const std::unique_ptr<SDL_GPUTexture, decltype(releaseTexture)> depthTarget(
        SDL_CreateGPUTexture(device, &depthInformation), releaseTexture
    );
    const SDL_GPUTransferBufferCreateInfo transferInformation{
        SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, imageSide * sampleSide * texturePixelBytes, 0U
    };
    const auto releaseTransfer = [device](SDL_GPUTransferBuffer* transfer) { SDL_ReleaseGPUTransferBuffer(device, transfer); };
    const std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseTransfer)> download(
        SDL_CreateGPUTransferBuffer(device, &transferInformation), releaseTransfer
    );
    const HorizonRenderTargets targets{colorTarget.get(), depthTarget.get(), download.get()};
    render::simulation::GpuSimulationEngine simulationEngine;
    render::world::WorldRenderer renderer;
    if (!colorTarget || !depthTarget || !download ||
        !simulationEngine.initialize(graphicsDevice, worldState) || !renderer.initialize(graphicsDevice)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#270 horizon setup): %s\n", SDL_GetError());
        return false;
    }

    // Allocate the full-sphere capacity before testing two disjoint 55-degree caps at 85 km.
    CenterColors warmColors{};
    worldState.cameraState.surfacePositionMeters = {0.0f, 500'000.0f, 0.0f};
    if (!recordHorizonFrame(device, renderer, simulationEngine, worldState, targets, &warmColors)) {
        return false;
    }
    CenterColors firstRegionColors{};
    worldState.cameraState.surfacePositionMeters.y = 85'000.0f;
    if (!recordHorizonFrame(device, renderer, simulationEngine, worldState, targets, &firstRegionColors)) {
        return false;
    }

    const auto oppositeDirection = simulation::math::scaleVector(worldState.surfaceAnchor.anchorDirection, -1.0);
    worldState.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(worldState.planetGrid, oppositeDirection);
    CenterColors recoveredColors{};
    CenterColors reusedColors{};
    if (!recordHorizonFrame(device, renderer, simulationEngine, worldState, targets, nullptr) ||
        !recordHorizonFrame(device, renderer, simulationEngine, worldState, targets, &recoveredColors) ||
        !recordHorizonFrame(device, renderer, simulationEngine, worldState, targets, &reusedColors)) {
        return false;
    }

    render::world::WorldRenderer referenceRenderer;
    CenterColors referenceColors{};
    if (!referenceRenderer.initialize(graphicsDevice) ||
        !recordHorizonFrame(device, referenceRenderer, simulationEngine, worldState, targets, &referenceColors)) {
        return false;
    }

    // Each control must show the planet, and both recovery frames must match a fresh renderer.
    constexpr double minimumVisiblePlanetColor = 32.0;
    constexpr int colorToleranceLevels = 2;
    const int recoveredDifference = maximumColorDifference(recoveredColors, referenceColors);
    const int reusedDifference = maximumColorDifference(reusedColors, referenceColors);
    const bool passed = meanColor(warmColors) > minimumVisiblePlanetColor &&
        meanColor(firstRegionColors) > minimumVisiblePlanetColor &&
        meanColor(referenceColors) > minimumVisiblePlanetColor &&
        recoveredDifference <= colorToleranceLevels && reusedDifference <= colorToleranceLevels;
    std::printf(
        "[test-gpu] #270 horizon RGB means: warm=%.1f first=%.1f recovered=%.1f reused=%.1f reference=%.1f "
        "max differences=%d/%d (%s)\n",
        meanColor(warmColors), meanColor(firstRegionColors), meanColor(recoveredColors),
        meanColor(reusedColors), meanColor(referenceColors),
        recoveredDifference, reusedDifference, passed ? "PASS" : "FAIL"
    );
    return passed;
}

} // namespace derivean::application::test
