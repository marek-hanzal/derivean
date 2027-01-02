#pragma once

#include "aurora-airglow/constant/AuroraAirglowConstants.hpp"
#include "aurora-airglow/schema/AuroraAirglowUniforms.hpp"
#include "planet-surface/schema/PlanetSurfacePreparedFrame.hpp"
#include "planet-surface/schema/PlanetSurfaceSkyUniforms.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::auroraAirglow {

struct AuroraTemporalCameraState {
    glm::vec3 previousWorldLook{0.0f, 0.0f, -1.0f};
    glm::vec3 previousWorldRight{1.0f, 0.0f, 0.0f};
    glm::vec3 previousWorldUp{0.0f, 1.0f, 0.0f};
    glm::vec3 previousObserverPositionMeters{0.0f, 0.0f, 0.0f};
    std::uint64_t landingGeneration = 0U;
    std::uint32_t layerWidthPixels = 0U;
    std::uint32_t layerHeightPixels = 0U;
    std::uint32_t frameIndex = 0U;
    bool valid = false;
};

// Returns true strictly when the planet has an emission-eligible atmosphere and the observer is in twilight or night
// (ensuring strictly 0.00 ms GPU dispatch cost on vacuum worlds and sunlit daytime frames).
[[nodiscard]] inline bool shouldDispatchAuroraAirglow(const world::PlanetSurfaceSkyUniforms& skyUniforms) noexcept {
    const float atmospherePressureScale = skyUniforms.atmosphericShellParameters.x;
    const float upperAtmosphereEmissionScale = skyUniforms.atmosphericOptics.stratosphericOzoneAndUpperAtmosphere.w;
    if (!(atmospherePressureScale > 0.0f) || !(upperAtmosphereEmissionScale > 1.0e-4f)) {
        return false;
    }
    const glm::vec3 observerPosition{skyUniforms.observerPositionMeters.x, skyUniforms.observerPositionMeters.y,
                                     skyUniforms.observerPositionMeters.z};
    const float observerRadiusMeters = glm::length(observerPosition);
    if (!(observerRadiusMeters > 1.0f)) {
        return false;
    }
    const glm::vec3 observerUpUnit = observerPosition / observerRadiusMeters;
    const glm::vec3 sunDirection{skyUniforms.layout.sunDirectionAndIrradianceScale.x,
                                 skyUniforms.layout.sunDirectionAndIrradianceScale.y,
                                 skyUniforms.layout.sunDirectionAndIrradianceScale.z};
    const float sunDirectionLength = glm::length(sunDirection);
    const float solarZenithCosine =
        sunDirectionLength > 1.0e-5f ? glm::dot(observerUpUnit, sunDirection / sunDirectionLength) : -1.0f;
    return solarZenithCosine <= auroraDaytimeSkipSolarZenithCosine;
}

[[nodiscard]] inline bool isAuroraTemporalHistoryCompatible(const AuroraTemporalCameraState& historyState,
                                                            const world::PlanetSurfacePreparedFrame& preparedFrame,
                                                            const world::PlanetSurfaceSkyUniforms& skyUniforms,
                                                            std::uint32_t layerWidthPixels,
                                                            std::uint32_t layerHeightPixels) noexcept {
    if (!historyState.valid || historyState.landingGeneration != preparedFrame.landingGeneration ||
        historyState.layerWidthPixels != layerWidthPixels || historyState.layerHeightPixels != layerHeightPixels) {
        return false;
    }
    const glm::vec3 currentObserverPosition{skyUniforms.observerPositionMeters.x, skyUniforms.observerPositionMeters.y,
                                            skyUniforms.observerPositionMeters.z};
    const float observerDisplacementMeters =
        glm::length(currentObserverPosition - historyState.previousObserverPositionMeters);
    if (!(observerDisplacementMeters <= 2500.0f)) {
        return false;
    }
    const glm::vec3 currentLook = glm::normalize(glm::vec3{
        skyUniforms.worldLookAndExposure.x, skyUniforms.worldLookAndExposure.y, skyUniforms.worldLookAndExposure.z});
    const glm::vec3 previousLook = glm::normalize(historyState.previousWorldLook);
    return glm::dot(currentLook, previousLook) > 0.80f;
}

[[nodiscard]] inline AuroraAirglowPassUniforms buildAuroraAirglowPassUniforms(
    const world::PlanetSurfacePreparedFrame& preparedFrame, const world::PlanetSurfaceSkyUniforms& skyUniforms,
    const AuroraTemporalCameraState& historyState, std::uint32_t layerWidthPixels, std::uint32_t layerHeightPixels,
    bool temporalHistoryValid) noexcept {
    const float elapsedSeconds =
        std::isfinite(preparedFrame.displayTimeSeconds)
            ? static_cast<float>(std::fmod(std::max(preparedFrame.displayTimeSeconds, 0.0), 86400.0))
            : 0.0f;
    const float cloudCoverage =
        std::clamp(skyUniforms.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction.z, 0.0f, 1.0f);
    const float verticalTransmittance =
        std::clamp(skyUniforms.atmosphericOptics.multiScatterTintAndSurfaceSunTransmittance.w, 0.0f, 1.0f);
    const float emissionScale =
        std::clamp(skyUniforms.atmosphericOptics.stratosphericOzoneAndUpperAtmosphere.w, 0.0f, 1.0f);
    const float planetRadiusMeters = std::max(skyUniforms.atmosphericShellParameters.z, 1.0f);
    const float occluderRadiusMeters =
        skyUniforms.observerPositionMeters.w > 0.0f ? skyUniforms.observerPositionMeters.w : planetRadiusMeters;
    const glm::vec3 currentLook{skyUniforms.worldLookAndExposure.x, skyUniforms.worldLookAndExposure.y,
                                skyUniforms.worldLookAndExposure.z};
    const glm::vec3 currentRight{skyUniforms.worldRight.x, skyUniforms.worldRight.y, skyUniforms.worldRight.z};
    const glm::vec3 currentUp{skyUniforms.worldUp.x, skyUniforms.worldUp.y, skyUniforms.worldUp.z};
    return AuroraAirglowPassUniforms{
        .worldLookAndElapsedSeconds = {currentLook, elapsedSeconds},
        .worldRightAndScaleHeightMeters = {currentRight, std::max(skyUniforms.atmosphericShellParameters.y, 1000.0f)},
        .worldUpAndEmissionScale = {currentUp, emissionScale},
        .observerPositionAndPlanetRadiusMeters = {skyUniforms.observerPositionMeters.x,
                                                  skyUniforms.observerPositionMeters.y,
                                                  skyUniforms.observerPositionMeters.z, planetRadiusMeters},
        .sunDirectionAndOccluderRadiusMeters = {skyUniforms.layout.sunDirectionAndIrradianceScale.x,
                                                skyUniforms.layout.sunDirectionAndIrradianceScale.y,
                                                skyUniforms.layout.sunDirectionAndIrradianceScale.z,
                                                occluderRadiusMeters},
        .previousWorldLookAndCloudCoverage = {temporalHistoryValid ? historyState.previousWorldLook : currentLook,
                                              cloudCoverage},
        .previousWorldRightAndVerticalTransmittance = {temporalHistoryValid ? historyState.previousWorldRight
                                                                            : currentRight,
                                                       verticalTransmittance},
        .previousWorldUpAndHistoryValid = {temporalHistoryValid ? historyState.previousWorldUp : currentUp,
                                           temporalHistoryValid ? 1.0f : 0.0f},
        .chartEastWorldAndReserved = {glm::vec3(preparedFrame.chartEastAxis), 0.0f},
        .chartUpWorldAndReserved = {glm::vec3(preparedFrame.chartUpAxis), 0.0f},
        .chartSouthWorldAndReserved = {glm::vec3(preparedFrame.chartSouthAxis), 0.0f},
        .dimensionsAndFrameIndex = {layerWidthPixels, layerHeightPixels, auroraHemisphereMapDimensionPixels,
                                    historyState.frameIndex},
    };
}

} // namespace derivean::render::auroraAirglow
