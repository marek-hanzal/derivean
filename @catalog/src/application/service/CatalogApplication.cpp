// Cohesive CatalogApplication orchestration (322 lines): owns subsystem lifecycle, specimen & Clay Mode switching,
// runtime CLI camera/lighting overrides, live shader hot-reload, screenshot export, and frame dispatch across both
// turntable specimens and the adaptive macro landscape renderer.
#include "application/service/CatalogApplication.hpp"

#include "image-export/fn/CatalogImageExport.hpp"
#include "macro-landscape/fn/CatalogMacroLandscapeMath.hpp"
#include "specimen/constant/CatalogSpecimenTable.hpp"
#include "specimen/fn/CatalogSpecimenRecipes.hpp"
#include "turntable/fn/CatalogCameraMath.hpp"
#include "turntable/fn/CatalogLightingMath.hpp"
#include "turntable/fn/CatalogUniformPacking.hpp"

#include <algorithm>
#include <cstdio>
#include <format>
#include <numbers>
#include <string>

namespace derivean::catalog {

CatalogApplication::CatalogApplication(std::chrono::steady_clock::time_point processStartClock)
    : processStartClock_(processStartClock) {
    cameraState_ = frameCameraForSpecimen(lookupCatalogSpecimen(activeSpecimen_));
}

bool CatalogApplication::initializeGraphicsAndSubsystems(SDL_Window* window, std::uint32_t viewportWidthPixels,
                                                         std::uint32_t viewportHeightPixels, float displayDensityScale,
                                                         bool hideUserInterface) {
    if (!graphicsDevice_.initialize(window)) {
        std::fprintf(stderr, "[catalog] GraphicsDevice initialization failed.\n");
        return false;
    }
    std::string errorMessage;
    if (!turntableRenderer_.initialize(graphicsDevice_, errorMessage)) {
        std::fprintf(stderr, "[catalog] Turntable renderer initialization failed: %s\n", errorMessage.c_str());
        shutdownSubsystems();
        return false;
    }
    if (!macroLandscapeRenderer_.initialize(graphicsDevice_, errorMessage)) {
        std::fprintf(stderr, "[catalog] Macro landscape renderer initialization failed: %s\n", errorMessage.c_str());
        shutdownSubsystems();
        return false;
    }
    if (!hideUserInterface) {
        CatalogUserInterfaceCallbacks callbacks{
            .onSelectSpecimen =
                [this](CatalogSpecimenKind kind) {
                    selectSpecimen(kind);
                },
            .onSelectLightingPreset =
                [this](CatalogLightingPreset preset) {
                    applyCatalogLightingPreset(lightingState_, preset);
                    userInterface_.synchronizeControls(activeSpecimen_, lightingState_);
                },
            .onChangeSunAzimuthDegrees =
                [this](float degrees) {
                    lightingState_.sunAzimuthDegrees = std::clamp(degrees, 0.0f, 360.0f);
                    lightingState_.activePreset = CatalogLightingPreset::Custom;
                    userInterface_.synchronizeControls(activeSpecimen_, lightingState_);
                },
            .onChangeSunElevationDegrees =
                [this](float degrees) {
                    lightingState_.sunElevationDegrees = std::clamp(degrees, 5.0f, 85.0f);
                    lightingState_.activePreset = CatalogLightingPreset::Custom;
                    userInterface_.synchronizeControls(activeSpecimen_, lightingState_);
                },
            .onChangeSurfaceWetness =
                [this](float wetness) {
                    lightingState_.surfaceWetness = std::clamp(wetness, 0.0f, 1.0f);
                    userInterface_.synchronizeControls(activeSpecimen_, lightingState_);
                },
            .onSelectMaterialOverride =
                [this](std::uint32_t matterClass) {
                    lightingState_.materialOverrideClass = matterClass;
                    userInterface_.synchronizeControls(activeSpecimen_, lightingState_);
                },
            .onRequestHotReload =
                [this]() {
                    triggerHotReload(false);
                },
            .onRequestScreenshot =
                [this]() {
                    captureCurrentWindowScreenshot();
                },
            .onRequestFrameCamera =
                [this]() {
                    cameraState_ = frameCameraForSpecimen(lookupCatalogSpecimen(activeSpecimen_));
                },
            .onToggleClayGeometryMode =
                [this]() {
                    toggleClayGeometryMode();
                },
        };
        const std::filesystem::path interfaceDirectory = shaderCompiler_.hasRepositoryRoot()
                                                             ? (shaderCompiler_.repositoryRoot() / "@catalog/ui")
                                                             : std::filesystem::path{};
        if (!userInterface_.initialize(graphicsDevice_, interfaceDirectory, viewportWidthPixels, viewportHeightPixels,
                                       displayDensityScale, std::move(callbacks))) {
            std::fprintf(stderr, "[catalog] RmlUi initialization failed.\n");
            shutdownSubsystems();
            return false;
        }
        userInterface_.synchronizeControls(activeSpecimen_, lightingState_);
    }

    startupMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - processStartClock_).count();
    if (!hideUserInterface) {
        userInterface_.updateTelemetry(smoothedFramesPerSecond_, smoothedFrameMilliseconds_, startupMilliseconds_);
    }
    return true;
}

void CatalogApplication::shutdownSubsystems() noexcept {
    userInterface_.shutdown();
    macroLandscapeRenderer_.shutdown();
    turntableRenderer_.shutdown();
    graphicsDevice_.shutdown();
}

void CatalogApplication::selectSpecimen(CatalogSpecimenKind kind) {
    activeSpecimen_ = kind;
    const CatalogSpecimenDescriptor& descriptor = lookupCatalogSpecimen(activeSpecimen_);
    cameraState_ = frameCameraForSpecimen(descriptor);
    if (descriptor.isMacroLandscape) {
        lightingState_.clayGeometryMode = true;
        lightingState_.sunAzimuthDegrees = 58.0f;
        lightingState_.sunElevationDegrees = 19.0f;
        lightingState_.activePreset = CatalogLightingPreset::Custom;
        macroLandscapeRenderer_.invalidateQuadtreeCache();
    }
    userInterface_.synchronizeControls(activeSpecimen_, lightingState_);
}

void CatalogApplication::applyRuntimeCameraAndLightingOverrides(const CatalogRuntimeOptions& options) {
    constexpr float degreesToRadians = std::numbers::pi_v<float> / 180.0f;
    if (options.cameraDistanceOverrideMeters) {
        cameraState_.distanceMeters = std::max(0.55f, *options.cameraDistanceOverrideMeters);
    }
    if (options.cameraAzimuthOverrideDegrees) {
        cameraState_.azimuthRadians = *options.cameraAzimuthOverrideDegrees * degreesToRadians;
    }
    if (options.cameraElevationOverrideDegrees) {
        cameraState_.elevationRadians =
            std::clamp(*options.cameraElevationOverrideDegrees * degreesToRadians, -0.18f, 1.44f);
    }
    if (options.cameraTargetXOverrideMeters) {
        cameraState_.targetMeters.x = *options.cameraTargetXOverrideMeters;
    }
    if (options.cameraTargetHeightOverrideMeters) {
        cameraState_.targetMeters.y = *options.cameraTargetHeightOverrideMeters;
    }
    if (options.cameraTargetZOverrideMeters) {
        cameraState_.targetMeters.z = *options.cameraTargetZOverrideMeters;
    }
    if (options.sunAzimuthOverrideDegrees) {
        lightingState_.sunAzimuthDegrees = std::clamp(*options.sunAzimuthOverrideDegrees, 0.0f, 360.0f);
        lightingState_.activePreset = CatalogLightingPreset::Custom;
    }
    if (options.sunElevationOverrideDegrees) {
        lightingState_.sunElevationDegrees = std::clamp(*options.sunElevationOverrideDegrees, 4.0f, 88.0f);
        lightingState_.activePreset = CatalogLightingPreset::Custom;
    }
    if (options.clayGeometryMode) {
        lightingState_.clayGeometryMode = true;
    }
    userInterface_.synchronizeControls(activeSpecimen_, lightingState_);
}

void CatalogApplication::toggleClayGeometryMode() {
    lightingState_.clayGeometryMode = !lightingState_.clayGeometryMode;
    userInterface_.synchronizeControls(activeSpecimen_, lightingState_);
    showToast(lightingState_.clayGeometryMode ? "Clay mode: On" : "Clay mode: Off", false, 2.0);
}

void CatalogApplication::showToast(std::string_view message, bool isError, double durationSeconds) {
    toastState_.message = std::string(message);
    toastState_.isError = isError;
    toastState_.visible = true;
    toastState_.expiresAt =
        std::chrono::steady_clock::now() + std::chrono::milliseconds(static_cast<int>(durationSeconds * 1000.0));
    userInterface_.updateToast(toastState_);
}

void CatalogApplication::updateToastExpiry() {
    if (toastState_.visible && std::chrono::steady_clock::now() >= toastState_.expiresAt) {
        toastState_.visible = false;
        userInterface_.updateToast(toastState_);
    }
}

void CatalogApplication::triggerHotReload(bool forceAllStages) {
    const CatalogShaderCompileOutcome outcome = shaderCompiler_.compileFromDisk(forceAllStages);
    if (!outcome.succeeded) {
        std::string condensedError = outcome.diagnosticMessage;
        if (condensedError.size() > 280U) {
            condensedError.resize(280U);
            condensedError += "...";
        }
        std::fprintf(stderr, "[catalog-reload] Shader compile failed (%.1f ms):\n%s\n", outcome.elapsedMilliseconds,
                     outcome.diagnosticMessage.c_str());
        showToast(std::format("Shader error ({:.0f} ms): {}", outcome.elapsedMilliseconds, condensedError), true, 8.0);
        return;
    }
    std::string pipelineError;
    if (!turntableRenderer_.applyHotReload(outcome, pipelineError) ||
        !macroLandscapeRenderer_.applyHotReload(outcome, pipelineError)) {
        std::fprintf(stderr, "[catalog-reload] Pipeline rebuild failed: %s\n", pipelineError.c_str());
        showToast(std::format("Pipeline error: {}", pipelineError), true, 8.0);
        return;
    }
    shaderCompiler_.commitCompiledTimestamps(outcome);
    std::fprintf(stdout, "[catalog-reload] Reloaded shaders in %.1f ms.\n", outcome.elapsedMilliseconds);
    showToast(std::format("Shaders reloaded in {:.0f} ms", outcome.elapsedMilliseconds), false, 3.0);
}

void CatalogApplication::triggerInteractiveScreenshot(std::uint32_t viewportWidthPixels,
                                                      std::uint32_t viewportHeightPixels, bool hideUserInterface) {
    render::device::OffscreenColorTarget captureTarget;
    if (!renderToOffscreenFrame(captureTarget, viewportWidthPixels, viewportHeightPixels, hideUserInterface)) {
        showToast("Screenshot capture failed.", true, 4.0);
        return;
    }
    auto surface = captureTarget.downloadRgb24();
    if (!surface) {
        showToast("Screenshot readback failed.", true, 4.0);
        return;
    }
    const CatalogSpecimenDescriptor& specimen = lookupCatalogSpecimen(activeSpecimen_);
    std::error_code currentPathError;
    const std::filesystem::path outputDirectory =
        shaderCompiler_.hasRepositoryRoot() ? (shaderCompiler_.repositoryRoot() / ".out/catalog")
                                            : (std::filesystem::current_path(currentPathError) / "catalog-screenshots");
    const std::filesystem::path outputPath = allocateUniqueCatalogScreenshotPath(outputDirectory, specimen.identifier);
    std::string writeError;
    if (!writeCatalogSurfaceToPngFile(surface.get(), outputPath, writeError)) {
        showToast(std::format("Save failed: {}", writeError), true, 5.0);
        return;
    }
    std::fprintf(stdout, "[catalog] Saved screenshot: %s\n", outputPath.string().c_str());
    showToast(std::format("Saved {}", outputPath.filename().string()), false, 3.5);
}

bool CatalogApplication::recordTurntableAndOverlay(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTarget,
                                                   std::uint32_t targetWidthPixels, std::uint32_t targetHeightPixels,
                                                   bool hideUserInterface) {
    if (!hideUserInterface && (targetWidthPixels != userInterface_.viewportWidthPixels() ||
                               targetHeightPixels != userInterface_.viewportHeightPixels())) {
        userInterface_.resizeViewport(targetWidthPixels, targetHeightPixels, userInterface_.displayDensityScale());
    }
    const SDL_Rect turntableRectangle = userInterface_.computeTurntableViewportPixelsForTarget(
        targetWidthPixels, targetHeightPixels, hideUserInterface);
    bool recorded = false;
    const CatalogSpecimenDescriptor& activeDescriptor = lookupCatalogSpecimen(activeSpecimen_);
    if (activeDescriptor.isMacroLandscape) {
        const CatalogMacroLandscapeUniforms macroUniforms = packCatalogMacroLandscapeUniforms(
            cameraState_, lightingState_, static_cast<float>(turntableRectangle.x),
            static_cast<float>(turntableRectangle.y), static_cast<float>(turntableRectangle.w),
            static_cast<float>(turntableRectangle.h), activeDescriptor.macroReliefRegimeIndex);
        recorded = macroLandscapeRenderer_.recordFrame(commandBuffer, colorTarget, targetWidthPixels,
                                                       targetHeightPixels, macroUniforms, turntableRectangle);
    } else {
        const CatalogSpecimenGeologicalPayload geologicalPayload =
            buildCatalogSpecimenGeologicalPayload(activeSpecimen_, lightingState_);
        const CatalogTurntableFrameUniforms frameUniforms = packCatalogTurntableFrameUniforms(
            activeSpecimen_, cameraState_, lightingState_, static_cast<float>(turntableRectangle.x),
            static_cast<float>(turntableRectangle.y), static_cast<float>(turntableRectangle.w),
            static_cast<float>(turntableRectangle.h), &geologicalPayload.geometryContributions);
        recorded = turntableRenderer_.recordFrame(commandBuffer, colorTarget, frameUniforms, geologicalPayload.uniforms,
                                                  geologicalPayload.stratigraphy, turntableRectangle);
    }
    if (recorded && !hideUserInterface) {
        recorded = userInterface_.renderOverlay(commandBuffer, colorTarget);
    }
    const bool submitted = recorded && SDL_SubmitGPUCommandBuffer(commandBuffer);
    if (!recorded) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
    }
    turntableRenderer_.finishFrameSubmission(submitted);
    macroLandscapeRenderer_.finishFrameSubmission(submitted);
    if (!hideUserInterface) {
        userInterface_.finishFrameSubmission(submitted);
    }
    return submitted;
}

bool CatalogApplication::renderToOffscreenFrame(render::device::OffscreenColorTarget& colorTarget,
                                                std::uint32_t widthPixels, std::uint32_t heightPixels,
                                                bool hideUserInterface) {
    SDL_GPUDevice* device = graphicsDevice_.deviceHandle();
    SDL_GPUTexture* targetTexture =
        colorTarget.prepare(device, graphicsDevice_.swapchainFormat(), widthPixels, heightPixels);
    SDL_GPUCommandBuffer* commandBuffer = targetTexture != nullptr ? SDL_AcquireGPUCommandBuffer(device) : nullptr;
    return commandBuffer != nullptr &&
           recordTurntableAndOverlay(commandBuffer, targetTexture, widthPixels, heightPixels, hideUserInterface);
}

bool CatalogApplication::renderToSwapchain(SDL_Window* window, bool hideUserInterface) {
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice_.deviceHandle());
    if (commandBuffer == nullptr) {
        return false;
    }
    SDL_GPUTexture* swapchainTexture = nullptr;
    Uint32 swapchainWidth = 0U;
    Uint32 swapchainHeight = 0U;
    if (!SDL_WaitAndAcquireGPUSwapchainTexture(commandBuffer, window, &swapchainTexture, &swapchainWidth,
                                               &swapchainHeight) ||
        swapchainTexture == nullptr || swapchainWidth == 0U || swapchainHeight == 0U) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return true;
    }
    if (!hideUserInterface && (swapchainWidth != userInterface_.viewportWidthPixels() ||
                               swapchainHeight != userInterface_.viewportHeightPixels())) {
        const float pixelDensity = std::max(SDL_GetWindowPixelDensity(window), 1.0f);
        userInterface_.resizeViewport(swapchainWidth, swapchainHeight, pixelDensity);
    }
    return recordTurntableAndOverlay(commandBuffer, swapchainTexture, swapchainWidth, swapchainHeight,
                                     hideUserInterface);
}

} // namespace derivean::catalog
