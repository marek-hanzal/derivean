#pragma once

#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "seismic-mechanics/schema/VolumetricPlumeInstance.hpp"
#include "surface-bolides/schema/DynamicSurfaceVoxelInstance.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "volumetric-fog/constant/VolumetricFogConstants.hpp"
#include "volumetric-fog/schema/VolumetricFogLocalLight.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <span>

namespace derivean::render::volumetricFog {

// Evaluates approximate linear Rec.709 thermal blackbody emission radiance from surface/plume temperature [K]
// using Wien's visible-band exponential scaling (Planck 1901; docs/credits.md) for local volumetric fog point lights.
[[nodiscard]] inline glm::vec3 evaluateLocalVolumetricBlackbodyRadiance(float temperatureKelvin) noexcept {
    if (!(temperatureKelvin > 750.0f) || !std::isfinite(temperatureKelvin)) {
        return glm::vec3{0.0f, 0.0f, 0.0f};
    }
    const float clampedTemperatureKelvin = std::clamp(temperatureKelvin, 750.0f, 6500.0f);
    // Relative RGB spectral radiance at 650 nm, 540 nm, 450 nm normalized against 1500 K silicate incandescence.
    constexpr float referenceTemperatureKelvin = 1500.0f;
    constexpr float secondRadiationConstantMicrometerKelvin = 14387.76877f;
    const auto bandFactor = [clampedTemperatureKelvin](float wavelengthMicrometers) noexcept -> float {
        const float exponentCurrent =
            secondRadiationConstantMicrometerKelvin / (wavelengthMicrometers * clampedTemperatureKelvin);
        const float exponentReference =
            secondRadiationConstantMicrometerKelvin / (wavelengthMicrometers * referenceTemperatureKelvin);
        return std::exp(std::clamp(exponentReference - exponentCurrent, -24.0f, 10.0f));
    };
    const float redChannel = bandFactor(0.65f);
    const float greenChannel = bandFactor(0.54f) * 0.42f;
    const float blueChannel = bandFactor(0.45f) * 0.14f;
    const float thermalGate = std::clamp((clampedTemperatureKelvin - 750.0f) / 350.0f, 0.0f, 1.0f);
    return glm::vec3{redChannel, greenChannel, blueChannel} * (thermalGate * 6.0f);
}

// Collects up to volumetricFogMaximumLocalLights (32) active local volumetric lights in eye-relative chart coordinates:
//   1. Explicit caller dynamic lights (flares, sulfur flames, lightning line segments),
//   2. Handheld flashlight cone from PlanetSurfaceUniforms,
//   3. Incandescent dynamic bolide / ejecta voxels (> 750 K),
//   4. Incandescent impact / volcanic plumes (> 750 K).
[[nodiscard]] inline std::uint32_t buildVolumetricFogLocalLights(
    const world::PlanetSurfaceUniforms& surfaceUniforms, const engine::surfaceExplorer::SurfaceExplorer* explorer,
    const engine::surfaceExplorer::SurfaceExplorerView* explorerView, double planetRadiusMeters,
    std::span<const engine::surfaceBolides::DynamicSurfaceVoxelInstance> dynamicVoxels,
    std::span<const engine::seismicMechanics::VolumetricPlumeInstance> volumetricPlumes,
    std::span<const VolumetricFogLocalLight> explicitLocalLights,
    std::array<VolumetricFogLocalLight, volumetricFogMaximumLocalLights>& lightsOut) noexcept {
    lightsOut.fill(VolumetricFogLocalLight{});
    std::uint32_t lightCount = 0U;

    const auto appendLight = [&](const VolumetricFogLocalLight& light) noexcept {
        if (lightCount >= volumetricFogMaximumLocalLights) {
            return;
        }
        const float rangeMeters = light.positionStartAndRangeMeters.w;
        const float peakRadiance = std::max(
            {light.radianceColorAndLightKind.x, light.radianceColorAndLightKind.y, light.radianceColorAndLightKind.z});
        if (!(rangeMeters > 0.05f) || !(peakRadiance > 1.0e-5f) || !std::isfinite(rangeMeters) ||
            !std::isfinite(peakRadiance)) {
            return;
        }
        lightsOut[lightCount++] = light;
    };

    // 1. Explicit caller-supplied local lights (flares, sulfur flames, lightning line segments).
    for (const VolumetricFogLocalLight& explicitLight : explicitLocalLights) {
        appendLight(explicitLight);
    }

    // 2. Active handheld flashlight spotlight cone (Pocket / Searchlight / Flood).
    const float flashlightPower = surfaceUniforms.flashlightDirectionAndPower.w;
    const float flashlightRangeMeters = surfaceUniforms.flashlightOriginOffsetAndRangeMeters.w;
    if (flashlightPower > 0.001f && flashlightRangeMeters > 0.5f) {
        const glm::vec3 rawDirection{surfaceUniforms.flashlightDirectionAndPower.x,
                                     surfaceUniforms.flashlightDirectionAndPower.y,
                                     surfaceUniforms.flashlightDirectionAndPower.z};
        const float directionLength = glm::length(rawDirection);
        const glm::vec3 spotDirectionUnit =
            directionLength > 1.0e-5f ? (rawDirection / directionLength) : glm::vec3{0.0f, 0.0f, -1.0f};
        const glm::vec3 flashlightOrigin{surfaceUniforms.flashlightOriginOffsetAndRangeMeters.x,
                                         surfaceUniforms.flashlightOriginOffsetAndRangeMeters.y,
                                         surfaceUniforms.flashlightOriginOffsetAndRangeMeters.z};
        const float referenceDistanceMeters = std::max(surfaceUniforms.flashlightConeAndReferenceDistance.z, 1.0f);
        const glm::vec3 warmFlashlightRadiance =
            glm::vec3{1.0f, 0.96f, 0.88f} *
            (flashlightPower * referenceDistanceMeters * referenceDistanceMeters * 0.45f);
        appendLight(VolumetricFogLocalLight{
            .positionStartAndRangeMeters = {flashlightOrigin,
                                            std::min(flashlightRangeMeters, volumetricFogFarPlaneMeters)},
            .positionEndAndCoreRadiusMeters = {flashlightOrigin, std::max(0.35f, referenceDistanceMeters * 0.35f)},
            .radianceColorAndLightKind = {warmFlashlightRadiance, volumetricFogLocalLightKindSpotCone},
            .spotDirectionAndInnerCosine = {spotDirectionUnit, surfaceUniforms.flashlightConeAndReferenceDistance.x},
            .spotOuterCosineAndScatteringParameters = {surfaceUniforms.flashlightConeAndReferenceDistance.y,
                                                       volumetricFogDefaultDropletDiameterMicrometers, 1.0f, 0.0f},
        });
    }

    if (explorer == nullptr || explorerView == nullptr || !(planetRadiusMeters > 0.0)) {
        return lightCount;
    }

    const glm::dvec3 observerWorldMeters = engine::surfaceExplorer::surfaceDirectionToWorld(
        *explorer, explorerView->eyeMeters + glm::dvec3{0.0, planetRadiusMeters, 0.0});
    const auto worldToEyeRelativeChartMeters = [&](const glm::dvec3& worldPositionMeters) noexcept -> glm::vec3 {
        const glm::dvec3 deltaWorldMeters = worldPositionMeters - observerWorldMeters;
        return glm::vec3{
            static_cast<float>(glm::dot(deltaWorldMeters, explorer->east)),
            static_cast<float>(glm::dot(deltaWorldMeters, explorer->up)),
            static_cast<float>(glm::dot(deltaWorldMeters, explorer->south)),
        };
    };

    // 3. Incandescent volumetric plumes (impact plasma curtains and molten volcanic fissures).
    for (const auto& plume : volumetricPlumes) {
        if (lightCount >= volumetricFogMaximumLocalLights) {
            break;
        }
        if (!(plume.elapsedAgeSeconds >= 0.0f && plume.elapsedAgeSeconds < plume.totalLifetimeSeconds &&
              plume.totalLifetimeSeconds > 0.0f)) {
            continue;
        }
        const float effectiveTemperatureKelvin =
            std::max(plume.peakTemperatureKelvin, plume.emergentMeltGlowTemperatureKelvin);
        if (!(effectiveTemperatureKelvin > 750.0f)) {
            continue;
        }
        const glm::vec3 eyeRelativeCenter = worldToEyeRelativeChartMeters(plume.worldCenterMeters);
        const float influenceRangeMeters = std::clamp(
            std::max(plume.characteristicRadiusMeters, plume.characteristicHeightMeters) * 4.5f, 18.0f, 260.0f);
        if (glm::length(eyeRelativeCenter) > volumetricFogFarPlaneMeters + influenceRangeMeters) {
            continue;
        }
        const float lifeFraction = plume.totalLifetimeSeconds > 1.0e-3f
                                       ? std::clamp(plume.elapsedAgeSeconds / plume.totalLifetimeSeconds, 0.0f, 1.0f)
                                       : 0.0f;
        const float thermalDecay = std::max(0.0f, 1.0f - lifeFraction * 0.75f);
        const glm::vec3 radiance = evaluateLocalVolumetricBlackbodyRadiance(effectiveTemperatureKelvin) *
                                   (thermalDecay * std::max(plume.characteristicRadiusMeters, 2.0f) * 3.0f);
        appendLight(VolumetricFogLocalLight{
            .positionStartAndRangeMeters = {eyeRelativeCenter, influenceRangeMeters},
            .positionEndAndCoreRadiusMeters = {eyeRelativeCenter,
                                               std::max(plume.characteristicRadiusMeters * 0.5f, 1.0f)},
            .radianceColorAndLightKind = {radiance, volumetricFogLocalLightKindPoint},
            .spotDirectionAndInnerCosine = {0.0f, 1.0f, 0.0f, 0.0f},
            .spotOuterCosineAndScatteringParameters = {0.0f, volumetricFogDefaultDropletDiameterMicrometers, 1.0f,
                                                       0.0f},
        });
    }

    // 4. Incandescent incoming bolide / ejecta dynamic voxels (> 750 K).
    for (const auto& voxel : dynamicVoxels) {
        if (lightCount >= volumetricFogMaximumLocalLights) {
            break;
        }
        if (!(voxel.temperatureKelvin > 750.0f)) {
            continue;
        }
        const glm::vec3 eyeRelativePosition = worldToEyeRelativeChartMeters(voxel.worldPositionMeters);
        const float voxelRadiusMeters = std::max(voxel.voxelEdgeMeters * 0.5f, 0.12f);
        const float influenceRangeMeters = std::clamp(voxelRadiusMeters * 45.0f, 12.0f, 180.0f);
        if (glm::length(eyeRelativePosition) > volumetricFogFarPlaneMeters + influenceRangeMeters) {
            continue;
        }
        const glm::vec3 radiance = evaluateLocalVolumetricBlackbodyRadiance(voxel.temperatureKelvin) *
                                   std::clamp(voxelRadiusMeters * voxelRadiusMeters * 18.0f, 1.5f, 400.0f);
        appendLight(VolumetricFogLocalLight{
            .positionStartAndRangeMeters = {eyeRelativePosition, influenceRangeMeters},
            .positionEndAndCoreRadiusMeters = {eyeRelativePosition, std::max(voxelRadiusMeters, 0.35f)},
            .radianceColorAndLightKind = {radiance, volumetricFogLocalLightKindPoint},
            .spotDirectionAndInnerCosine = {0.0f, 1.0f, 0.0f, 0.0f},
            .spotOuterCosineAndScatteringParameters = {0.0f, volumetricFogDefaultDropletDiameterMicrometers, 1.0f,
                                                       0.0f},
        });
    }

    return lightCount;
}

} // namespace derivean::render::volumetricFog
