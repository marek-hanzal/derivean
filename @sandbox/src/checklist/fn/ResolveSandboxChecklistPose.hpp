#pragma once

#include "checklist/schema/SandboxChecklistItemDescriptor.hpp"
#include "device/schema/DisplayOutputMode.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "seismic-mechanics/schema/VolumetricPlumeInstance.hpp"
#include "surface-bolides/schema/DynamicSurfaceVoxelInstance.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cstddef>
#include <glm/vec3.hpp>
#include <optional>
#include <vector>

namespace derivean::sandbox {

// Flattened effective parameters for one Checklist item combined with its active variant (if any).
struct ResolvedSandboxChecklistParameters {
    SandboxWeatherPreset weatherPreset = SandboxWeatherPreset::CumulusHigh;
    float volumetricFogDensityMultiplier = 1.0f;
    SandboxLightingPreset lightingPreset = SandboxLightingPreset::Morning;
    std::optional<double> targetSolarElevationDegrees{};
    bool preferWesternHemisphereSun = false;
    double seasonalDayOffset = 0.0;
    SandboxEclipseMode eclipseMode = SandboxEclipseMode::None;
    SandboxChecklistCameraAimMode cameraAimMode = SandboxChecklistCameraAimMode::PresetAngles;
    double aimPitchOffsetRadians = -0.06;
    double altitudeMeters = 42.0;
    double pitchRadians = -0.14;
    bool underwaterSubmersion = false;
    bool clayGeometryMode = false;
    render::world::SurfaceFlashlightMode flashlightMode = render::world::SurfaceFlashlightMode::Off;
    bool emissiveBasaltFissure = false;
    bool liveTimePlaying = true;
    std::optional<render::device::HighDynamicRangePreference> highDynamicRangePreferenceOverride{};
};

// Resolved physical surface location & orientation on real Sandbox planetary columns.
struct ResolvedSandboxChecklistAnchor {
    glm::dvec3 unitDirection{0.0, 1.0, 0.0};
    double yawRadians = 0.45;
    double pitchRadians = -0.14;
    bool hasWaterSurface = false;
    double seabedElevationMeters = 0.0;
    double waterSurfaceElevationMeters = 0.0;
};

[[nodiscard]] ResolvedSandboxChecklistParameters resolveSandboxChecklistParameters(
    const SandboxChecklistItemDescriptor& item, std::size_t variantIndex) noexcept;

[[nodiscard]] ResolvedSandboxChecklistAnchor resolveSandboxChecklistAnchor(
    const SandboxChecklistItemDescriptor& item, const ResolvedSandboxChecklistParameters& parameters,
    const engine::planetRun::Snapshot& snapshot, const engine::surfaceExplorer::SurfaceRelief& relief) noexcept;

// Builds physical incandescent basalt-fissure plume and glowing rock-block emitters anchored directly onto the terrain
// ahead of the camera for the High-Contrast Cave / Emissive Radiance Cascades GI & AgX Veiling Glare test.
void buildSandboxEmissiveFissureEmitters(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                         const engine::surfaceExplorer::SurfaceRelief& relief,
                                         double planetRadiusMeters, float surfaceAtmosphericPressureScale,
                                         std::vector<engine::seismicMechanics::VolumetricPlumeInstance>& plumesOut,
                                         std::vector<engine::surfaceBolides::DynamicSurfaceVoxelInstance>& voxelsOut);

} // namespace derivean::sandbox
