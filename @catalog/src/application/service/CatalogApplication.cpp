// Cohesive CatalogApplication lifecycle and specimen/lighting state owner (255 lines): manages GPU/UI/renderer
// initialization, shutdown, specimen switching, and single-frame turntable/macro-landscape command submission.
#include "application/service/CatalogApplication.hpp"

#include "macro-landscape/fn/CatalogMacroLandscapeMath.hpp"
#include "reference-grid/fn/CatalogReferenceGridMath.hpp"
#include "specimen/constant/CatalogSpecimenTable.hpp"
#include "specimen/fn/CatalogSpecimenRecipes.hpp"
#include "turntable/fn/CatalogCameraMath.hpp"
#include "turntable/fn/CatalogLightingMath.hpp"
#include "turntable/fn/CatalogUniformPacking.hpp"

#include <algorithm>
#include <cstdio>
#include <numbers>
#include <string>

namespace derivean::catalog {

CatalogApplication::CatalogApplication(std::chrono::steady_clock::time_point processStartClock)
    : processStartClock_(processStartClock) {
    cameraState_ = frameCameraForSpecimen(lookupCatalogSpecimen(activeSpecimen_));
}

bool CatalogApplication::initializeGraphicsAndSubsystems(SDL_Window* window, std::uint32_t viewportWidthPixels,
                                                         std::uint32_t viewportHeightPixels, float displayDensityScale,
                                                         const CatalogRuntimeOptions& options) {
    if (!graphicsDevice_.initialize(window)) {
        std::fprintf(stderr, "[catalog] GraphicsDevice initialization failed.\n");
        return false;
    }
    std::string errorMessage;
    if (!turntableRenderer_.initialize(graphicsDevice_, errorMessage) ||
        !macroLandscapeRenderer_.initialize(graphicsDevice_, errorMessage) ||
        !referenceGridRenderer_.initialize(graphicsDevice_, errorMessage)) {
        std::fprintf(stderr, "[catalog] Renderer initialization failed: %s\n", errorMessage.c_str());
        shutdownSubsystems();
        return false;
    }
    if (!options.hideUserInterface) {
        CatalogUserInterfaceCallbacks callbacks{
            .onSelectSpecimen =
                [this](CatalogSpecimenKind kind) {
                    selectSpecimen(kind);
                },
            .onSelectLightingPreset =
                [this](CatalogLightingPreset preset) {
                    applyCatalogLightingPreset(lightingState_, preset);
                    userInterface_.synchronizeControls(activeSpecimen_, lightingState_, referenceGridEnabled_);
                },
            .onChangeSunAzimuthDegrees =
                [this](float degrees) {
                    lightingState_.sunAzimuthDegrees = std::clamp(degrees, 0.0f, 360.0f);
                    lightingState_.activePreset = CatalogLightingPreset::Custom;
                    userInterface_.synchronizeControls(activeSpecimen_, lightingState_, referenceGridEnabled_);
                },
            .onChangeSunElevationDegrees =
                [this](float degrees) {
                    lightingState_.sunElevationDegrees = std::clamp(degrees, 5.0f, 85.0f);
                    lightingState_.activePreset = CatalogLightingPreset::Custom;
                    userInterface_.synchronizeControls(activeSpecimen_, lightingState_, referenceGridEnabled_);
                },
            .onChangeSurfaceWetness =
                [this](float wetness) {
                    lightingState_.surfaceWetness = std::clamp(wetness, 0.0f, 1.0f);
                    userInterface_.synchronizeControls(activeSpecimen_, lightingState_, referenceGridEnabled_);
                },
        };
        if (!userInterface_.initialize(graphicsDevice_, viewportWidthPixels, viewportHeightPixels, displayDensityScale,
                                       std::move(callbacks))) {
            std::fprintf(stderr, "[catalog] RmlUi initialization failed.\n");
            shutdownSubsystems();
            return false;
        }
        userInterface_.setActiveTab(options.initialSidebarTab);
        userInterface_.setSidebarVisible(!options.hideSidebarPanel);
        userInterface_.synchronizeControls(activeSpecimen_, lightingState_, referenceGridEnabled_);
    }

    startupMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - processStartClock_).count();
    if (!options.hideUserInterface) {
        userInterface_.updateTelemetry(smoothedFramesPerSecond_, smoothedFrameMilliseconds_, startupMilliseconds_);
    }
    return true;
}

void CatalogApplication::shutdownSubsystems() noexcept {
    userInterface_.shutdown();
    referenceGridRenderer_.shutdown();
    macroLandscapeRenderer_.shutdown();
    turntableRenderer_.shutdown();
    graphicsDevice_.shutdown();
}

void CatalogApplication::selectSpecimen(CatalogSpecimenKind kind) {
    activeSpecimen_ = kind;
    const CatalogSpecimenDescriptor& descriptor = lookupCatalogSpecimen(activeSpecimen_);
    cameraState_ = frameCameraForSpecimen(descriptor);
    if (descriptor.isMacroLandscape) {
        lightingState_.sunAzimuthDegrees = 58.0f;
        lightingState_.sunElevationDegrees = 19.0f;
        lightingState_.activePreset = CatalogLightingPreset::Custom;
        macroLandscapeRenderer_.invalidateQuadtreeCache();
    }
    userInterface_.synchronizeControls(activeSpecimen_, lightingState_, referenceGridEnabled_);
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
    if (options.matterClassOverride) {
        matterClassOverride_ = options.matterClassOverride;
    }
    userInterface_.synchronizeControls(activeSpecimen_, lightingState_, referenceGridEnabled_);
}

void CatalogApplication::showToast(std::string_view message, double durationSeconds) {
    toastState_.message = std::string(message);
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

bool CatalogApplication::recordTurntableAndOverlay(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTarget,
                                                   std::uint32_t targetWidthPixels, std::uint32_t targetHeightPixels,
                                                   bool hideUserInterface, bool acquiredSwapchainTexture) {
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
            buildCatalogSpecimenGeologicalPayload(activeSpecimen_, lightingState_, matterClassOverride_);
        const CatalogTurntableFrameUniforms frameUniforms = packCatalogTurntableFrameUniforms(
            activeSpecimen_, cameraState_, lightingState_, static_cast<float>(turntableRectangle.x),
            static_cast<float>(turntableRectangle.y), static_cast<float>(turntableRectangle.w),
            static_cast<float>(turntableRectangle.h), &geologicalPayload.geometryContributions, matterClassOverride_);
        recorded = turntableRenderer_.recordFrame(commandBuffer, colorTarget, frameUniforms, geologicalPayload.uniforms,
                                                  geologicalPayload.stratigraphy, turntableRectangle);
    }
    if (recorded && referenceGridEnabled_) {
        const float pixelDensityScale = hideUserInterface ? 1.0f : userInterface_.displayDensityScale();
        const CatalogReferenceGridUniforms referenceGridUniforms = packCatalogReferenceGridUniforms(
            activeDescriptor, cameraState_, static_cast<float>(turntableRectangle.x),
            static_cast<float>(turntableRectangle.y), static_cast<float>(turntableRectangle.w),
            static_cast<float>(turntableRectangle.h), pixelDensityScale);
        recorded =
            referenceGridRenderer_.recordOverlay(commandBuffer, colorTarget, referenceGridUniforms, turntableRectangle);
    }
    if (recorded && !hideUserInterface) {
        recorded = userInterface_.renderOverlay(commandBuffer, colorTarget);
    }
    bool submitted = false;
    if (recorded) {
        submitted = SDL_SubmitGPUCommandBuffer(commandBuffer);
    } else if (acquiredSwapchainTexture) {
        // SDL3 forbids canceling a command buffer once a swapchain texture has been acquired on it.
        static_cast<void>(SDL_SubmitGPUCommandBuffer(commandBuffer));
    } else {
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
           recordTurntableAndOverlay(commandBuffer, targetTexture, widthPixels, heightPixels, hideUserInterface, false);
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
                                               &swapchainHeight)) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return false;
    }
    if (swapchainTexture == nullptr || swapchainWidth == 0U || swapchainHeight == 0U) {
        return SDL_SubmitGPUCommandBuffer(commandBuffer);
    }
    if (!hideUserInterface && (swapchainWidth != userInterface_.viewportWidthPixels() ||
                               swapchainHeight != userInterface_.viewportHeightPixels())) {
        const float pixelDensity = std::max(SDL_GetWindowPixelDensity(window), 1.0f);
        userInterface_.resizeViewport(swapchainWidth, swapchainHeight, pixelDensity);
    }
    return recordTurntableAndOverlay(commandBuffer, swapchainTexture, swapchainWidth, swapchainHeight,
                                     hideUserInterface, true);
}

} // namespace derivean::catalog
