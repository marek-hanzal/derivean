#pragma once

#include "temporal-super-resolution/constant/TemporalSuperResolutionConstants.hpp"
#include "temporal-super-resolution/fn/EvaluateHaltonJitter.hpp"
#include "temporal-super-resolution/fn/TemporalSuperResolutionGovernor.hpp"
#include "temporal-super-resolution/schema/CommittedTemporalHistoryState.hpp"
#include "temporal-super-resolution/schema/TemporalSuperResolutionFramePlan.hpp"
#include "temporal-super-resolution/schema/TemporalSuperResolutionFrameRequest.hpp"
#include "temporal-super-resolution/schema/TemporalSuperResolutionTelemetry.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <optional>

namespace derivean::render::temporalSuperResolution {

[[nodiscard]] inline SDL_Rect resolveClampedDisplayViewport(std::uint32_t backingWidthPixels,
                                                            std::uint32_t backingHeightPixels,
                                                            const std::optional<SDL_Rect>& requestedViewport) noexcept {
    if (!requestedViewport || requestedViewport->w <= 0 || requestedViewport->h <= 0) {
        return SDL_Rect{0, 0, static_cast<int>(backingWidthPixels), static_cast<int>(backingHeightPixels)};
    }
    const int clampedOriginX = std::clamp(requestedViewport->x, 0, static_cast<int>(backingWidthPixels) - 1);
    const int clampedOriginY = std::clamp(requestedViewport->y, 0, static_cast<int>(backingHeightPixels) - 1);
    const int clampedWidth = std::clamp(requestedViewport->w, 1, static_cast<int>(backingWidthPixels) - clampedOriginX);
    const int clampedHeight =
        std::clamp(requestedViewport->h, 1, static_cast<int>(backingHeightPixels) - clampedOriginY);
    return SDL_Rect{clampedOriginX, clampedOriginY, clampedWidth, clampedHeight};
}

[[nodiscard]] inline bool evaluateTemporalHistoryContinuity(const CommittedTemporalHistoryState& committedHistory,
                                                            bool historyResetQueued,
                                                            const TemporalSuperResolutionFrameRequest& request,
                                                            const SDL_Rect& displayViewport) noexcept {
    if (!committedHistory.valid || historyResetQueued || request.settings.resetHistoryRequested) {
        return false;
    }
    if (committedHistory.mode != request.settings.mode || committedHistory.flashlightMode != request.flashlightMode ||
        committedHistory.clayGeometryMode != request.clayGeometryMode ||
        committedHistory.displayViewport.x != displayViewport.x ||
        committedHistory.displayViewport.y != displayViewport.y ||
        committedHistory.displayViewport.w != displayViewport.w ||
        committedHistory.displayViewport.h != displayViewport.h) {
        return false;
    }
    if (!committedHistory.surfaceFrameIdentity.matchesSolidSurface(request.surfaceFrameIdentity)) {
        return false;
    }
    if (std::abs(request.aspectRatio - committedHistory.aspectRatio) >
        temporalHistoryCameraCutMaximumAspectRatioDelta) {
        return false;
    }
    const float sunDirectionAlignment = glm::dot(request.sunDirectionWorldUnit, committedHistory.sunDirectionWorldUnit);
    if (sunDirectionAlignment < 0.99f) {
        return false;
    }
    const float translationMeters = glm::length(request.eyeProjectedMeters - committedHistory.eyeProjectedMeters);
    const float lookAlignment = glm::dot(request.cameraLookUnit, committedHistory.cameraLookUnit);
    const float rightAlignment = glm::dot(request.cameraRightUnit, committedHistory.cameraRightUnit);
    return translationMeters <= temporalHistoryCameraCutMaximumTranslationMeters &&
           lookAlignment >= temporalHistoryCameraCutMinimumDirectionAlignment &&
           rightAlignment >= temporalHistoryCameraCutMinimumDirectionAlignment;
}

inline void buildNativePassthroughTemporalFramePlan(const TemporalSuperResolutionFrameRequest& request,
                                                    const SDL_Rect& displayViewport,
                                                    const TemporalSuperResolutionGovernorState& governorState,
                                                    std::uint32_t textureAllocationCount,
                                                    TemporalSuperResolutionFramePlan& framePlanOut,
                                                    TemporalSuperResolutionTelemetry& telemetryOut) noexcept {
    const auto displayWidthPixels = static_cast<std::uint32_t>(displayViewport.w);
    const auto displayHeightPixels = static_cast<std::uint32_t>(displayViewport.h);
    framePlanOut = TemporalSuperResolutionFramePlan{
        .active = false,
        .historyValid = false,
        .mode = TemporalResolutionMode::Native,
        .activeRenderScale = maximumTemporalRenderScale,
        .previousRenderScale = maximumTemporalRenderScale,
        .sharpeningStrength = 0.0f,
        .backingWidthPixels = request.backingWidthPixels,
        .backingHeightPixels = request.backingHeightPixels,
        .displayViewport = displayViewport,
        .internalViewport = displayViewport,
        .previousInternalWidthPixels = displayWidthPixels,
        .previousInternalHeightPixels = displayHeightPixels,
        .jitterPhaseIndex = 0U,
        .jitterPhaseCount = 1U,
        .accumulatedFrameCount = 0U,
        .unjitteredViewProjection = request.unjitteredViewProjection,
        .jitteredViewProjection = request.unjitteredViewProjection,
        .previousUnjitteredViewProjection = request.unjitteredViewProjection,
        .nearPlaneMeters = request.nearPlaneMeters,
        .farPlaneMeters = request.farPlaneMeters,
        .internalSceneColorTarget = nullptr,
    };
    telemetryOut = TemporalSuperResolutionTelemetry{
        .mode = TemporalResolutionMode::Native,
        .activeRenderScale = maximumTemporalRenderScale,
        .targetRenderScale = maximumTemporalRenderScale,
        .internalWidthPixels = displayWidthPixels,
        .internalHeightPixels = displayHeightPixels,
        .displayWidthPixels = displayWidthPixels,
        .displayHeightPixels = displayHeightPixels,
        .slidingAverageGpuMilliseconds = governorState.slidingAverageGpuMilliseconds,
        .lastFrameGpuMilliseconds = governorState.lastFrameGpuMilliseconds,
        .jitterPhaseIndex = 0U,
        .jitterPhaseCount = 1U,
        .accumulatedFrameCount = 0U,
        .textureAllocationCount = textureAllocationCount,
        .historyValid = false,
    };
}

inline void buildActiveTemporalFramePlan(
    const TemporalSuperResolutionFrameRequest& request, const SDL_Rect& displayViewport,
    std::uint32_t backingWidthPixels, std::uint32_t backingHeightPixels, SDL_GPUTexture* internalSceneColorTexture,
    const TemporalSuperResolutionGovernorState& governorState, const CommittedTemporalHistoryState& committedHistory,
    bool historyValid, std::uint32_t jitterFrameCounter, std::uint32_t accumulatedFrameCount,
    std::uint32_t textureAllocationCount, TemporalSuperResolutionFramePlan& framePlanOut,
    CommittedTemporalHistoryState& pendingHistoryOut, TemporalSuperResolutionTelemetry& telemetryOut) noexcept {
    const auto displayWidthPixels = static_cast<std::uint32_t>(displayViewport.w);
    const auto displayHeightPixels = static_cast<std::uint32_t>(displayViewport.h);
    const float activeRenderScale = governorState.activeRenderScale;
    const SDL_Rect internalViewport = computeInternalViewportForScale(displayViewport, activeRenderScale);
    const auto internalWidthPixels = static_cast<std::uint32_t>(internalViewport.w);
    const auto internalHeightPixels = static_cast<std::uint32_t>(internalViewport.h);
    const std::uint32_t effectiveFrameCounter = historyValid ? jitterFrameCounter : 0U;
    const TemporalSubpixelJitterSample jitterSample = evaluateTemporalSubpixelJitter(
        effectiveFrameCounter, activeRenderScale, internalWidthPixels, internalHeightPixels);

    const glm::vec3 viewLookUnit = glm::normalize(request.cameraLookUnit);
    const glm::vec3 viewRightUnit = glm::normalize(glm::cross(viewLookUnit, request.cameraUpUnit));
    const glm::vec3 viewTrueUpUnit = glm::cross(viewRightUnit, viewLookUnit);
    const float tangentHalfVertical = std::tan(0.5f * std::max(request.verticalFieldOfViewRadians, 0.05f));
    const float tangentHalfHorizontal = tangentHalfVertical * std::clamp(request.aspectRatio, 0.25f, 8.0f);

    framePlanOut = TemporalSuperResolutionFramePlan{
        .active = true,
        .historyValid = historyValid,
        .mode = request.settings.mode,
        .activeRenderScale = activeRenderScale,
        .previousRenderScale = historyValid ? committedHistory.renderScale : activeRenderScale,
        .sharpeningStrength = std::clamp(request.settings.sharpeningStrength, 0.0f, 1.0f),
        .backingWidthPixels = backingWidthPixels,
        .backingHeightPixels = backingHeightPixels,
        .displayViewport = displayViewport,
        .internalViewport = internalViewport,
        .previousInternalWidthPixels = historyValid ? committedHistory.internalWidthPixels : internalWidthPixels,
        .previousInternalHeightPixels = historyValid ? committedHistory.internalHeightPixels : internalHeightPixels,
        .jitterPhaseIndex = jitterSample.phaseIndex,
        .jitterPhaseCount = jitterSample.phaseCount,
        .accumulatedFrameCount = historyValid ? (accumulatedFrameCount + 1U) : 1U,
        .jitterPixels = jitterSample.jitterPixels,
        .jitterViewportCoordinates = jitterSample.jitterViewportCoordinates,
        .jitterNormalizedDeviceCoordinates = jitterSample.jitterNormalizedDeviceCoordinates,
        .unjitteredViewProjection = request.unjitteredViewProjection,
        .jitteredViewProjection = applyTemporalProjectionJitter(request.unjitteredViewProjection,
                                                                jitterSample.jitterNormalizedDeviceCoordinates),
        .previousUnjitteredViewProjection =
            historyValid ? committedHistory.unjitteredViewProjection : request.unjitteredViewProjection,
        .cameraDisplacementProjectedMeters =
            historyValid ? (request.eyeProjectedMeters - committedHistory.eyeProjectedMeters) : glm::vec3{0.0f},
        .unjitteredViewLookUnit = viewLookUnit,
        .viewRightScaled = viewRightUnit * tangentHalfHorizontal,
        .viewUpScaled = viewTrueUpUnit * tangentHalfVertical,
        .previousCameraLookUnit = historyValid ? committedHistory.cameraLookUnit : viewLookUnit,
        .nearPlaneMeters = request.nearPlaneMeters,
        .farPlaneMeters = request.farPlaneMeters,
        .internalSceneColorTarget = internalSceneColorTexture,
    };

    pendingHistoryOut = CommittedTemporalHistoryState{
        .valid = true,
        .mode = request.settings.mode,
        .flashlightMode = request.flashlightMode,
        .clayGeometryMode = request.clayGeometryMode,
        .displayViewport = displayViewport,
        .internalWidthPixels = internalWidthPixels,
        .internalHeightPixels = internalHeightPixels,
        .renderScale = activeRenderScale,
        .aspectRatio = request.aspectRatio,
        .unjitteredViewProjection = request.unjitteredViewProjection,
        .eyeProjectedMeters = request.eyeProjectedMeters,
        .cameraLookUnit = viewLookUnit,
        .cameraRightUnit = viewRightUnit,
        .sunDirectionWorldUnit = request.sunDirectionWorldUnit,
        .surfaceFrameIdentity = request.surfaceFrameIdentity,
    };

    telemetryOut = TemporalSuperResolutionTelemetry{
        .mode = request.settings.mode,
        .activeRenderScale = activeRenderScale,
        .targetRenderScale = governorState.targetRenderScale,
        .internalWidthPixels = internalWidthPixels,
        .internalHeightPixels = internalHeightPixels,
        .displayWidthPixels = displayWidthPixels,
        .displayHeightPixels = displayHeightPixels,
        .slidingAverageGpuMilliseconds = governorState.slidingAverageGpuMilliseconds,
        .lastFrameGpuMilliseconds = governorState.lastFrameGpuMilliseconds,
        .jitterPhaseIndex = jitterSample.phaseIndex,
        .jitterPhaseCount = jitterSample.phaseCount,
        .accumulatedFrameCount = framePlanOut.accumulatedFrameCount,
        .textureAllocationCount = textureAllocationCount,
        .historyValid = historyValid,
    };
}

} // namespace derivean::render::temporalSuperResolution
