#pragma once

#include "planet-surface/schema/PlanetSurfaceDrawOptions.hpp"
#include "space-sky/schema/SpaceSkyLayout.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "world/fn/PhysicalCameraExposure.hpp"
#include "world/schema/CameraExposureAdaptationState.hpp"

#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world::detail {

// Interactive-frame (frameDeltaSeconds > 0) exposure metering reuse thresholds (~12 Hz, <= 12 m, <= 10 deg);
// cold teleports, tests, and showcases pass frameDeltaSeconds == 0 and always meter immediately.
inline constexpr double steadyExposureMaximumDistanceMeters = 12.0;
inline constexpr double steadyExposureMaximumDurationSeconds = 0.08;
inline constexpr double steadyExposureAmbientTemperatureToleranceKelvin = 2.0;
inline constexpr double steadyExposureDirectionDotThreshold = 0.984807753012208; // cos(10 deg)

struct CachedSurfaceExposureMetering {
    const CameraExposureAdaptationState* stateAddress = nullptr;
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t reliefBaseRevision = 0U;
    std::uint64_t bolideLedgerRevision = 0U;
    std::uint64_t bolideThermalRevision = 0U;
    std::uint64_t seismicLedgerRevision = 0U;
    std::uint64_t seismicThermalRevision = 0U;
    bool hasLocalFlow = false;
    engine::surfaceExplorer::SurfaceFlowFluidKind localFlowFluidKind =
        engine::surfaceExplorer::SurfaceFlowFluidKind::Magma;
    double localFlowAmbientSkinKelvin = 0.0;
    double planetRadiusMeters = 0.0;
    float tangentHalfFieldOfView = 0.0f;
    float aspectRatio = 0.0f;
    float surfaceAtmosphericPressureScale = 0.0f;
    float atmosphericScaleHeightMeters = 0.0f;
    glm::vec4 sunDirectionAndIrradianceScale{};
    float solarDiscAngularRadiusSine = 0.0f;
    float solarEclipseShadowPossible = 0.0f;
    glm::vec4 moonCenterAndRadiusInPlanetRadii{};
    glm::vec4 rayleighOpticalDepthAndMieAsymmetry{};
    glm::vec4 mieOpticalDepthAndMultiScatterWeight{};
    glm::vec4 absorptionOpticalDepthAndSkyIrradianceBoost{};
    glm::vec4 multiScatterTintAndSurfaceSunTransmittance{};
    glm::vec4 lowerBoundaryThermalRadianceAndFogExtinction{};
    glm::vec4 groundFogAlbedoAndScaleHeightMeters{};
    glm::vec4 cloudDeckAltitudeCoverageAndExtinction{};
    glm::dvec3 observerWorldPositionMeters{0.0};
    glm::dvec3 worldLookUnit{0.0, 0.0, 1.0};
    glm::dvec3 worldUpUnit{0.0, 1.0, 0.0};
    double elapsedSinceMeterSeconds = 0.0;
    float targetExposureScale = nominalCameraExposureScale;
    float maximumExposureScale = nominalCameraExposureScale;
    bool valid = false;
};

[[nodiscard]] inline CachedSurfaceExposureMetering captureExposureMeteringKey(
    const CameraExposureAdaptationState& adaptationState, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceExplorerView& view, const glm::dvec3& viewUp,
    const glm::dvec3& observerWorldPositionMeters, double planetRadiusMeters, float tangentHalfFieldOfView,
    float aspectRatio, const SpaceSkyLayout& skyLayout, const engine::surfaceExplorer::SurfaceRelief* relief,
    const PlanetSurfaceDrawOptions& options) noexcept {
    const auto* localFlow = relief != nullptr ? relief->localFlow.get() : nullptr;
    const auto* bolideLedger = relief != nullptr ? relief->liveBolideCraters.get() : nullptr;
    const auto* seismicLedger = relief != nullptr ? relief->liveSeismicEdits.get() : nullptr;
    return CachedSurfaceExposureMetering{
        .stateAddress = &adaptationState,
        .sourceRunIdentity = relief != nullptr ? relief->sourceRunIdentity : 0U,
        .sourceMatterRevision = relief != nullptr ? relief->sourceMatterRevision : 0U,
        .reliefBaseRevision = relief != nullptr ? relief->baseRevision : 0U,
        .bolideLedgerRevision = bolideLedger != nullptr ? bolideLedger->ledgerRevision : 0U,
        .bolideThermalRevision = bolideLedger != nullptr ? bolideLedger->thermalBucketRevision : 0U,
        .seismicLedgerRevision = seismicLedger != nullptr ? seismicLedger->ledgerRevision : 0U,
        .seismicThermalRevision = seismicLedger != nullptr ? seismicLedger->thermalBucketRevision : 0U,
        .hasLocalFlow = localFlow != nullptr,
        .localFlowFluidKind =
            localFlow != nullptr ? localFlow->fluidKind : engine::surfaceExplorer::SurfaceFlowFluidKind::Magma,
        .localFlowAmbientSkinKelvin = localFlow != nullptr ? localFlow->ambientSkinTemperatureKelvin : 0.0,
        .planetRadiusMeters = planetRadiusMeters,
        .tangentHalfFieldOfView = tangentHalfFieldOfView,
        .aspectRatio = aspectRatio,
        .surfaceAtmosphericPressureScale = options.surfaceAtmosphericPressureScale,
        .atmosphericScaleHeightMeters = options.atmosphericScaleHeightMeters,
        .sunDirectionAndIrradianceScale = skyLayout.sunDirectionAndIrradianceScale,
        .solarDiscAngularRadiusSine = skyLayout.solarDiscAndEclipseModes.x,
        .solarEclipseShadowPossible = skyLayout.solarDiscAndEclipseModes.w,
        .moonCenterAndRadiusInPlanetRadii = skyLayout.eclipseGeometry.moonCenterAndRadius,
        .rayleighOpticalDepthAndMieAsymmetry = options.atmosphericOptics.rayleighOpticalDepthAndMieAsymmetry,
        .mieOpticalDepthAndMultiScatterWeight = options.atmosphericOptics.mieOpticalDepthAndMultiScatterWeight,
        .absorptionOpticalDepthAndSkyIrradianceBoost =
            options.atmosphericOptics.absorptionOpticalDepthAndSkyIrradianceBoost,
        .multiScatterTintAndSurfaceSunTransmittance =
            options.atmosphericOptics.multiScatterTintAndSurfaceSunTransmittance,
        .lowerBoundaryThermalRadianceAndFogExtinction =
            options.atmosphericOptics.lowerBoundaryThermalRadianceAndFogExtinction,
        .groundFogAlbedoAndScaleHeightMeters = options.atmosphericOptics.groundFogAlbedoAndScaleHeightMeters,
        .cloudDeckAltitudeCoverageAndExtinction = options.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction,
        .observerWorldPositionMeters = observerWorldPositionMeters,
        .worldLookUnit = glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(explorer, view.look)),
        .worldUpUnit = glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(explorer, viewUp)),
        .valid = true,
    };
}

[[nodiscard]] inline bool canReuseCachedSurfaceExposure(const CachedSurfaceExposureMetering& cached,
                                                        const CachedSurfaceExposureMetering& current,
                                                        double frameDeltaSeconds) noexcept {
    return cached.valid && cached.stateAddress == current.stateAddress &&
           cached.sourceRunIdentity == current.sourceRunIdentity &&
           cached.sourceMatterRevision == current.sourceMatterRevision &&
           cached.reliefBaseRevision == current.reliefBaseRevision &&
           cached.bolideLedgerRevision == current.bolideLedgerRevision &&
           cached.bolideThermalRevision == current.bolideThermalRevision &&
           cached.seismicLedgerRevision == current.seismicLedgerRevision &&
           cached.seismicThermalRevision == current.seismicThermalRevision &&
           cached.hasLocalFlow == current.hasLocalFlow && cached.localFlowFluidKind == current.localFlowFluidKind &&
           std::abs(cached.localFlowAmbientSkinKelvin - current.localFlowAmbientSkinKelvin) <
               steadyExposureAmbientTemperatureToleranceKelvin &&
           cached.planetRadiusMeters == current.planetRadiusMeters &&
           cached.tangentHalfFieldOfView == current.tangentHalfFieldOfView &&
           cached.aspectRatio == current.aspectRatio &&
           cached.surfaceAtmosphericPressureScale == current.surfaceAtmosphericPressureScale &&
           cached.atmosphericScaleHeightMeters == current.atmosphericScaleHeightMeters &&
           cached.sunDirectionAndIrradianceScale == current.sunDirectionAndIrradianceScale &&
           cached.solarDiscAngularRadiusSine == current.solarDiscAngularRadiusSine &&
           cached.solarEclipseShadowPossible == current.solarEclipseShadowPossible &&
           (cached.solarEclipseShadowPossible <= 0.5f ||
            cached.moonCenterAndRadiusInPlanetRadii == current.moonCenterAndRadiusInPlanetRadii) &&
           cached.rayleighOpticalDepthAndMieAsymmetry == current.rayleighOpticalDepthAndMieAsymmetry &&
           cached.mieOpticalDepthAndMultiScatterWeight == current.mieOpticalDepthAndMultiScatterWeight &&
           cached.absorptionOpticalDepthAndSkyIrradianceBoost == current.absorptionOpticalDepthAndSkyIrradianceBoost &&
           cached.multiScatterTintAndSurfaceSunTransmittance == current.multiScatterTintAndSurfaceSunTransmittance &&
           cached.lowerBoundaryThermalRadianceAndFogExtinction ==
               current.lowerBoundaryThermalRadianceAndFogExtinction &&
           cached.groundFogAlbedoAndScaleHeightMeters == current.groundFogAlbedoAndScaleHeightMeters &&
           cached.cloudDeckAltitudeCoverageAndExtinction == current.cloudDeckAltitudeCoverageAndExtinction &&
           (cached.elapsedSinceMeterSeconds + frameDeltaSeconds) < steadyExposureMaximumDurationSeconds &&
           glm::length(cached.observerWorldPositionMeters - current.observerWorldPositionMeters) <
               steadyExposureMaximumDistanceMeters &&
           glm::dot(cached.worldLookUnit, current.worldLookUnit) >= steadyExposureDirectionDotThreshold &&
           glm::dot(cached.worldUpUnit, current.worldUpUnit) >= steadyExposureDirectionDotThreshold;
}

} // namespace derivean::render::world::detail
