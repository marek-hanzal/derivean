#pragma once

#include "planet-surface/schema/PlanetSurfaceDrawOptions.hpp"
#include "planet-surface/schema/PlanetSurfacePreparedFrame.hpp"
#include "planet-surface/schema/PlanetSurfaceSkyUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "temporal-antialiasing/fn/HaltonSubPixelJitter.hpp"
#include "temporal-antialiasing/service/TemporalAntialiasingRenderer.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::world {

// Prepares per-frame Temporal Antialiasing state and applies exact matching Halton(2, 3) sub-pixel jitter to
// hardware viewProjection and planetary sky rays while leaving Frame 0 / TAA-off frames strictly unjittered.
[[nodiscard]] inline temporalAntialiasing::TemporalAntialiasingPreparedFrame prepareAndApplyPlanetSurfaceTemporalJitter(
    temporalAntialiasing::TemporalAntialiasingRenderer* temporalRenderer,
    const PlanetSurfacePreparedFrame& preparedFrame, const PlanetSurfaceDrawOptions& options, bool useLinearHdrPipeline,
    float nearPlaneMeters, float farPlaneMeters, std::uint32_t targetWidthPixels, std::uint32_t targetHeightPixels,
    PlanetSurfaceUniforms& surfaceUniformsInOut, PlanetSurfaceSkyUniforms& skyUniformsInOut) noexcept {
    if (temporalRenderer == nullptr) {
        return {};
    }
    const bool enableTemporalPass = useLinearHdrPipeline && options.temporalAntialiasingEnabled;
    const temporalAntialiasing::TemporalAntialiasingCameraSnapshot cameraSnapshot{
        .valid = enableTemporalPass && targetWidthPixels > 0U && targetHeightPixels > 0U,
        .planetSeed = preparedFrame.planetSeed,
        .sourceRunIdentity = preparedFrame.sourceRunIdentity,
        .sourceMatterRevision = preparedFrame.sourceMatterRevision,
        .reliefBaseRevision = preparedFrame.reliefBaseRevision,
        .landingGeneration = preparedFrame.landingGeneration,
        .planetRadiusMeters = preparedFrame.planetRadiusMeters,
        .chartEastAxis = preparedFrame.chartEastAxis,
        .chartUpAxis = preparedFrame.chartUpAxis,
        .chartSouthAxis = preparedFrame.chartSouthAxis,
        .eyeProjectedChartMeters = preparedFrame.explorerView.eyeMeters,
        .cameraLookUnit = preparedFrame.explorerView.look,
        .cameraViewUpUnit = preparedFrame.cameraViewUp,
        .sunDirectionWorldUnit = preparedFrame.sunDirectionWorldUnit,
        .surfaceAtmosphericPressureScale = options.surfaceAtmosphericPressureScale,
        .flashlightModeCode = static_cast<std::uint8_t>(options.flashlightMode),
        .verticalFieldOfViewRadians = preparedFrame.verticalFieldOfViewRadians,
        .aspectRatio = preparedFrame.aspectRatio,
        .nearPlaneMeters = nearPlaneMeters,
        .farPlaneMeters = farPlaneMeters,
        .targetWidthPixels = targetWidthPixels,
        .targetHeightPixels = targetHeightPixels,
        .viewport = options.viewport,
    };
    const temporalAntialiasing::TemporalAntialiasingPreparedFrame temporalFrame =
        temporalRenderer->prepareFrame(cameraSnapshot, enableTemporalPass);
    if (!temporalFrame.active) {
        return temporalFrame;
    }

    surfaceUniformsInOut.viewProjection = temporalAntialiasing::applySubPixelJitterToViewProjection(
        surfaceUniformsInOut.viewProjection, temporalFrame.subPixelJitterNormalizedDevice);
    if (temporalFrame.subPixelJitterNormalizedDevice.x != 0.0f ||
        temporalFrame.subPixelJitterNormalizedDevice.y != 0.0f) {
        const glm::vec3 jitteredWorldLook =
            glm::vec3(skyUniformsInOut.worldLookAndExposure) -
            glm::vec3(skyUniformsInOut.worldRight) * temporalFrame.subPixelJitterNormalizedDevice.x -
            glm::vec3(skyUniformsInOut.worldUp) * temporalFrame.subPixelJitterNormalizedDevice.y;
        skyUniformsInOut.worldLookAndExposure = {jitteredWorldLook, skyUniformsInOut.worldLookAndExposure.w};
    }
    return temporalFrame;
}

} // namespace derivean::render::world
