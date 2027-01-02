#include "checklist/fn/ResolveSandboxChecklistPose.hpp"

#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>

namespace derivean::sandbox {

ResolvedSandboxChecklistParameters resolveSandboxChecklistParameters(const SandboxChecklistItemDescriptor& item,
                                                                     std::size_t variantIndex) noexcept {
    ResolvedSandboxChecklistParameters resolved{
        .weatherPreset = item.weatherPreset,
        .volumetricFogDensityMultiplier = item.volumetricFogDensityMultiplier,
        .lightingPreset = item.lightingPreset,
        .targetSolarElevationDegrees = item.targetSolarElevationDegrees,
        .preferWesternHemisphereSun = item.preferWesternHemisphereSun,
        .seasonalDayOffset = item.seasonalDayOffset,
        .eclipseMode = item.eclipseMode,
        .cameraAimMode = item.cameraAimMode,
        .aimPitchOffsetRadians = item.aimPitchOffsetRadians,
        .altitudeMeters = item.defaultAltitudeMeters,
        .pitchRadians = item.defaultPitchRadians,
        .underwaterSubmersion = false,
        .clayGeometryMode = item.clayGeometryMode,
        .flashlightMode = item.flashlightMode,
        .emissiveBasaltFissure = item.emissiveBasaltFissure,
        .liveTimePlaying = item.liveTimePlaying,
        .highDynamicRangePreferenceOverride = std::nullopt,
    };
    if (variantIndex < item.variants.size()) {
        const SandboxChecklistVariantDescriptor& variant = item.variants[variantIndex];
        if (variant.weatherPresetOverride) {
            resolved.weatherPreset = *variant.weatherPresetOverride;
        }
        if (variant.volumetricFogDensityMultiplierOverride) {
            resolved.volumetricFogDensityMultiplier = *variant.volumetricFogDensityMultiplierOverride;
        }
        if (variant.lightingPresetOverride) {
            resolved.lightingPreset = *variant.lightingPresetOverride;
        }
        if (variant.targetSolarElevationDegreesOverride) {
            resolved.targetSolarElevationDegrees = variant.targetSolarElevationDegreesOverride;
        } else if (variant.lightingPresetOverride) {
            resolved.targetSolarElevationDegrees = std::nullopt;
        }
        if (variant.preferWesternHemisphereSunOverride) {
            resolved.preferWesternHemisphereSun = *variant.preferWesternHemisphereSunOverride;
        }
        if (variant.seasonalDayOffsetOverride) {
            resolved.seasonalDayOffset = *variant.seasonalDayOffsetOverride;
        }
        if (variant.eclipseModeOverride) {
            resolved.eclipseMode = *variant.eclipseModeOverride;
        }
        if (variant.cameraAimModeOverride) {
            resolved.cameraAimMode = *variant.cameraAimModeOverride;
        }
        if (variant.aimPitchOffsetRadiansOverride) {
            resolved.aimPitchOffsetRadians = *variant.aimPitchOffsetRadiansOverride;
        }
        if (variant.altitudeMetersOverride) {
            resolved.altitudeMeters = *variant.altitudeMetersOverride;
        }
        if (variant.pitchRadiansOverride) {
            resolved.pitchRadians = *variant.pitchRadiansOverride;
        }
        if (variant.underwaterSubmersionOverride) {
            resolved.underwaterSubmersion = *variant.underwaterSubmersionOverride;
        }
        if (variant.clayGeometryModeOverride) {
            resolved.clayGeometryMode = *variant.clayGeometryModeOverride;
        }
        if (variant.flashlightModeOverride) {
            resolved.flashlightMode = *variant.flashlightModeOverride;
        }
        if (variant.emissiveBasaltFissureOverride) {
            resolved.emissiveBasaltFissure = *variant.emissiveBasaltFissureOverride;
        }
        if (variant.highDynamicRangePreferenceOverride) {
            resolved.highDynamicRangePreferenceOverride = variant.highDynamicRangePreferenceOverride;
        }
    }
    return resolved;
}

void buildSandboxEmissiveFissureEmitters(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                         const engine::surfaceExplorer::SurfaceRelief& relief,
                                         double planetRadiusMeters, float surfaceAtmosphericPressureScale,
                                         std::vector<engine::seismicMechanics::VolumetricPlumeInstance>& plumesOut,
                                         std::vector<engine::surfaceBolides::DynamicSurfaceVoxelInstance>& voxelsOut) {
    plumesOut.clear();
    voxelsOut.clear();

    const auto explorerView = engine::surfaceExplorer::readSurfaceExplorerView(explorer, planetRadiusMeters, &relief);
    const glm::dvec3 horizontalForward = glm::normalize(glm::dvec3{explorerView.look.x, 0.0, explorerView.look.z});
    const glm::dvec3 horizontalRight = glm::normalize(glm::cross(horizontalForward, glm::dvec3{0.0, 1.0, 0.0}));
    const glm::dvec3 observerWorldUnit =
        engine::surfaceExplorer::surfaceExplorerDirection(explorer, planetRadiusMeters);

    const auto sampleWorldPointOnSurface = [&](double forwardMeters, double rightMeters,
                                               double extraHeightMeters) noexcept -> glm::dvec3 {
        auto probeExplorer = explorer;
        probeExplorer.chartMeters += glm::dvec2{
            horizontalForward.x * forwardMeters + horizontalRight.x * rightMeters,
            horizontalForward.z * forwardMeters + horizontalRight.z * rightMeters,
        };
        const double sculptedGroundElevationMeters = engine::surfaceExplorer::readSurfaceExplorerGroundElevationMeters(
            probeExplorer, planetRadiusMeters, &relief);
        const glm::dvec3 worldOffset = engine::surfaceExplorer::surfaceDirectionToWorld(
            explorer, horizontalForward * forwardMeters + horizontalRight * rightMeters);
        const glm::dvec3 surfaceUnit = glm::normalize(observerWorldUnit + worldOffset / planetRadiusMeters);
        return surfaceUnit * (planetRadiusMeters + sculptedGroundElevationMeters + extraHeightMeters);
    };

    const glm::dvec3 plumeWorldCenter = sampleWorldPointOnSurface(22.0, 0.0, 1.2);
    const glm::dvec3 plumeUpUnit = glm::normalize(plumeWorldCenter);
    const glm::dvec3 plumeEastUnit = glm::normalize(glm::cross(
        std::abs(plumeUpUnit.y) < 0.99 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0}, plumeUpUnit));
    const glm::dvec3 plumeSouthUnit = glm::normalize(glm::cross(plumeEastUnit, plumeUpUnit));

    plumesOut.push_back(engine::seismicMechanics::VolumetricPlumeInstance{
        .worldCenterMeters = plumeWorldCenter,
        .localUpUnit = plumeUpUnit,
        .localEastUnit = plumeEastUnit,
        .localSouthUnit = plumeSouthUnit,
        .plumeKind = engine::seismicMechanics::VolumetricPlumeKind::FissureDustAndVapor,
        .elapsedAgeSeconds = 1.1f,
        .totalLifetimeSeconds = 30.0f,
        .characteristicRadiusMeters = 4.5f,
        .characteristicHeightMeters = 9.5f,
        .peakTemperatureKelvin = 1620.0f,
        .surfaceGravityMetersPerSecondSquared = 9.81f,
        .atmosphericPressureScale = surfaceAtmosphericPressureScale,
        .dustDensityScale = 0.65f,
        .emergentMeltGlowTemperatureKelvin = 1580.0f,
        .dustMatteAlbedoRgb = {0.14f, 0.13f, 0.12f},
        .randomSeed = 87501U,
    });

    constexpr std::array<std::array<double, 3U>, 4U> glowingBlockOffsets{{
        {17.5, -2.4, 1.0},
        {19.5, 0.2, 1.25},
        {18.5, 2.5, 0.95},
        {21.5, -0.8, 1.35},
    }};
    constexpr std::array<float, 4U> blockTemperaturesKelvin{{1540.0f, 1680.0f, 1480.0f, 1610.0f}};
    for (std::size_t blockIndex = 0U; blockIndex < glowingBlockOffsets.size(); ++blockIndex) {
        voxelsOut.push_back(engine::surfaceBolides::DynamicSurfaceVoxelInstance{
            .worldPositionMeters =
                sampleWorldPointOnSurface(glowingBlockOffsets[blockIndex][0U], glowingBlockOffsets[blockIndex][1U],
                                          glowingBlockOffsets[blockIndex][2U]),
            .worldOrientation = glm::quat{1.0f, 0.0f, 0.0f, 0.0f},
            .voxelEdgeMeters = 1.95f,
            .matteAlbedoRgb = {0.12f, 0.11f, 0.10f},
            .temperatureKelvin = blockTemperaturesKelvin[blockIndex],
            .materialSeed = static_cast<std::uint32_t>(87510U + blockIndex),
        });
    }
}

} // namespace derivean::sandbox
