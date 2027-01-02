#include "application/service/SandboxApplication.hpp"

#include "device/fn/WriteSurfacePngFile.hpp"
#include "gpu-fluid/constant/GpuFluidConstants.hpp"
#include "planet-surface/fn/PackSurfaceThermalCycleUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceDrawOptions.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cstdio>
#include <format>
#include <string>

namespace derivean::sandbox {
namespace {

bool clearTargetSurface(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTarget) {
    SDL_GPUColorTargetInfo colorTargetInfo{};
    colorTargetInfo.texture = colorTarget;
    colorTargetInfo.clear_color = {0.043f, 0.067f, 0.090f, 1.0f};
    colorTargetInfo.load_op = SDL_GPU_LOADOP_CLEAR;
    colorTargetInfo.store_op = SDL_GPU_STOREOP_STORE;
    SDL_GPURenderPass* renderPass = SDL_BeginGPURenderPass(commandBuffer, &colorTargetInfo, 1U, nullptr);
    if (renderPass == nullptr) {
        return false;
    }
    SDL_EndGPURenderPass(renderPass);
    return true;
}

} // namespace

bool SandboxApplication::recordSurfaceAndOverlayCommands(SDL_GPUCommandBuffer* commandBuffer,
                                                         SDL_GPUTexture* colorTarget, std::uint32_t widthPixels,
                                                         std::uint32_t heightPixels, bool hideUserInterface,
                                                         bool allowProgressiveStreaming) {
    SDL_GPUTexture* depthTarget = graphicsDevice_.prepareDepthTarget(widthPixels, heightPixels);
    if (depthTarget == nullptr || !world_.isInitialized()) {
        return false;
    }

    const SDL_Rect stageViewport =
        userInterfaceInitialized_
            ? userInterface_.computeSurfaceViewportPixels(widthPixels, heightPixels, hideUserInterface)
            : SDL_Rect{0, 0, static_cast<int>(widthPixels), static_cast<int>(heightPixels)};
    const float aspectRatio =
        stageViewport.h > 0 ? (static_cast<float>(stageViewport.w) / static_cast<float>(stageViewport.h)) : 1.6f;

    if (stageViewport.x > 0 && !clearTargetSurface(commandBuffer, colorTarget)) {
        return false;
    }

    surfaceRenderer_.setSurfaceLandingGeneration(world_.surfaceLandingGeneration());
    const auto& atmosphere = world_.atmosphericRendering();
    render::world::PlanetSurfaceDrawOptions drawOptions{
        .allowProgressiveChunkStreaming = allowProgressiveStreaming,
        .allowStaggeredClipmapReset = allowProgressiveStreaming,
        .clayGeometryMode = world_.clayGeometryMode(),
        .flashlightMode = world_.flashlightMode(),
        .surfaceAtmosphericPressureScale = static_cast<float>(atmosphere.surfaceAtmosphericPressureScale),
        .atmosphericScaleHeightMeters = static_cast<float>(atmosphere.atmosphericScaleHeightMeters),
        .atmosphericOptics = atmosphere.atmosphericOptics,
        .viewport = stageViewport,
        .exposureAdaptationDeltaSeconds = pendingImmediateExposureSnap_ ? 0.0f : -1.0f,
        .dynamicVoxels = world_.activeDynamicVoxels(),
        .volumetricPlumes = world_.activeVolumetricPlumes(),
        .liveSurfaceElapsedSeconds = world_.localElapsedSeconds(),
        .enableGpuHistogramAutoExposure = true,
        .volumetricFogDensityMultiplier = world_.volumetricFogDensityMultiplier(),
    };
    render::world::applySurfaceThermalCycleToDrawOptions(drawOptions, world_.thermalCycle(),
                                                         world_.thermalCycleActive());
    const render::world::SpaceSkyLayout skyLayout = world_.buildSpaceSkyLayout();
    if (!surfaceRenderer_.draw(commandBuffer, colorTarget, depthTarget, skyTextures_, world_.explorer(),
                               world_.planetRadiusMeters(), aspectRatio, skyLayout, world_.relief().get(),
                               drawOptions)) {
        return false;
    }

    const auto& fluid = surfaceRenderer_.gpuFluidRenderer();
    const auto& sparseSdf = surfaceRenderer_.sparseSignedDistanceRenderer();
    world_.recordRenderStatistics(SandboxRenderStatistics{
        .visibleChunkCount = surfaceRenderer_.visibleChunkCount(),
        .activeVolumetricTileCount = sparseSdf.activeBrickCount(),
        .activeFluidTileCount = (fluid.hasDrawableOpaqueFluid() || fluid.hasDrawableTranslucentFluid())
                                    ? render::gpuFluid::gpuFluidMeshletTotalCount
                                    : 0U,
        .activeTerrainTriangleCount = surfaceRenderer_.activeTerrainTriangleCount(),
        .activeTerrainDrawCallCount = surfaceRenderer_.activeTerrainDrawCallCount(),
        .lastTileBakeMilliseconds = surfaceRenderer_.lastTileBakeMilliseconds(),
        .lastGpuEncodeMilliseconds = surfaceRenderer_.lastGpuEncodeMilliseconds(),
    });

    if (!hideUserInterface && userInterfaceInitialized_) {
        if (surfaceInspectorVisible_ && surfaceInspectionReport_.has_value()) {
            userInterface_.updateSurfaceInspector(&*surfaceInspectionReport_, true, surfaceInspectionReportRevision_,
                                                  world_, hideUserInterface);
        }
        return userInterface_.renderOverlay(commandBuffer, colorTarget);
    }
    return true;
}

bool SandboxApplication::submitCommandBufferAndFinalize(SDL_GPUCommandBuffer* commandBuffer, bool drawSucceeded,
                                                        bool acquiredSwapchainTexture) {
    bool submitted = false;
    if (drawSucceeded) {
        submitted = SDL_SubmitGPUCommandBuffer(commandBuffer);
    } else if (acquiredSwapchainTexture) {
        // SDL3 forbids canceling a command buffer once a swapchain texture has been acquired on it.
        static_cast<void>(SDL_SubmitGPUCommandBuffer(commandBuffer));
    } else {
        SDL_CancelGPUCommandBuffer(commandBuffer);
    }
    surfaceRenderer_.finishSubmission(submitted);
    if (userInterfaceInitialized_) {
        userInterface_.finishFrameSubmission(submitted);
    }
    if (submitted) {
        pendingImmediateExposureSnap_ = false;
        world_.updateLocalSignedDistanceCollisionField(surfaceRenderer_.latestCollisionField());
    }
    return submitted;
}

bool SandboxApplication::renderFrameToTexture(SDL_GPUTexture* colorTarget, std::uint32_t widthPixels,
                                              std::uint32_t heightPixels, bool hideUserInterface,
                                              bool allowProgressiveStreaming) {
    SDL_GPUDevice* gpuDevice = graphicsDevice_.deviceHandle();
    if (gpuDevice == nullptr || colorTarget == nullptr) {
        return false;
    }
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    if (commandBuffer == nullptr) {
        return false;
    }
    const bool drawSucceeded = recordSurfaceAndOverlayCommands(commandBuffer, colorTarget, widthPixels, heightPixels,
                                                               hideUserInterface, allowProgressiveStreaming);
    return submitCommandBufferAndFinalize(commandBuffer, drawSucceeded, false);
}

bool SandboxApplication::renderToSwapchain(SDL_Window* window, bool hideUserInterface) {
    SDL_GPUDevice* gpuDevice = graphicsDevice_.deviceHandle();
    if (gpuDevice == nullptr || window == nullptr) {
        return false;
    }

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    if (commandBuffer == nullptr) {
        return false;
    }
    SDL_GPUTexture* swapchainTexture = nullptr;
    std::uint32_t swapchainWidth = 0U;
    std::uint32_t swapchainHeight = 0U;
    if (!SDL_WaitAndAcquireGPUSwapchainTexture(commandBuffer, window, &swapchainTexture, &swapchainWidth,
                                               &swapchainHeight)) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return false;
    }
    if (swapchainTexture == nullptr || swapchainWidth == 0U || swapchainHeight == 0U) {
        return SDL_SubmitGPUCommandBuffer(commandBuffer);
    }

    if (userInterfaceInitialized_ && (swapchainWidth != userInterface_.viewportWidthPixels() ||
                                      swapchainHeight != userInterface_.viewportHeightPixels())) {
        userInterface_.resizeViewport(swapchainWidth, swapchainHeight,
                                      std::max(SDL_GetWindowPixelDensity(window), 1.0f));
    }

    const bool drawSucceeded = recordSurfaceAndOverlayCommands(commandBuffer, swapchainTexture, swapchainWidth,
                                                               swapchainHeight, hideUserInterface, true);
    return submitCommandBufferAndFinalize(commandBuffer, drawSucceeded, true);
}

void SandboxApplication::triggerInteractiveScreenshot(bool hideUserInterface) {
    std::uint32_t widthPixels = 1U;
    std::uint32_t heightPixels = 1U;
    resolveActiveTargetPixelDimensions(widthPixels, heightPixels);
    SDL_GPUTexture* colorTarget = offscreenTarget_.prepare(
        graphicsDevice_.deviceHandle(), graphicsDevice_.swapchainFormat(), widthPixels, heightPixels);
    if (colorTarget == nullptr ||
        !renderFrameToTexture(colorTarget, widthPixels, heightPixels, hideUserInterface, false)) {
        showToast("Screenshot capture failed.", true);
        return;
    }
    const auto surface = offscreenTarget_.downloadRgb24();
    if (!surface) {
        showToast("Screenshot GPU download failed.", true);
        return;
    }
    const std::filesystem::path outputDirectory = std::filesystem::path(".out") / "sandbox" / "screenshots";
    const std::filesystem::path outputPath =
        outputDirectory / std::format("{}_{}.png", world_.activeSceneDescriptor().identifier, ++mcpScreenshotSequence_);
    std::string errorMessage;
    if (!render::device::writeSurfaceToPngFile(surface.get(), outputPath, &errorMessage)) {
        showToast("Save failed: " + errorMessage, true);
        return;
    }
    showToast("Saved " + outputPath.filename().string());
}

} // namespace derivean::sandbox
