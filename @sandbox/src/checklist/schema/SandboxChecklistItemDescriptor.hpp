#pragma once

#include "checklist/schema/SandboxChecklistAnchorKind.hpp"
#include "checklist/schema/SandboxChecklistVariantDescriptor.hpp"
#include "planet-surface/schema/SurfaceFlashlightMode.hpp"
#include "scene/schema/SandboxEclipseMode.hpp"
#include "scene/schema/SandboxLightingPreset.hpp"
#include "scene/schema/SandboxWeatherPreset.hpp"

#include <span>
#include <string_view>

namespace derivean::sandbox {

// Data-driven composite visual QA preset anchored strictly to real Sandbox planetary columns and deterministic optics.
struct SandboxChecklistItemDescriptor {
    std::string_view identifier;
    std::string_view displayName;
    std::string_view watchHint;
    std::string_view issueTags;
    std::string_view showcaseSceneIdentifier;
    SandboxChecklistAnchorKind anchorKind = SandboxChecklistAnchorKind::GeographicCoordinate;
    double latitudeDegrees = 0.0;
    double longitudeDegrees = 0.0;
    double searchRadiusDegrees = 6.0;
    double targetCoastalWaterDepthMeters = 14.0;
    bool defaultFlying = true;
    double defaultAltitudeMeters = 42.0;
    double defaultYawRadians = 0.45;
    double defaultPitchRadians = -0.14;
    SandboxChecklistCameraAimMode cameraAimMode = SandboxChecklistCameraAimMode::PresetAngles;
    double aimPitchOffsetRadians = -0.06;
    SandboxLightingPreset lightingPreset = SandboxLightingPreset::Morning;
    std::optional<double> targetSolarElevationDegrees{};
    bool preferWesternHemisphereSun = false;
    double seasonalDayOffset = 0.0;
    SandboxWeatherPreset weatherPreset = SandboxWeatherPreset::CumulusHigh;
    float volumetricFogDensityMultiplier = 1.0f;
    SandboxEclipseMode eclipseMode = SandboxEclipseMode::None;
    bool clayGeometryMode = false;
    render::world::SurfaceFlashlightMode flashlightMode = render::world::SurfaceFlashlightMode::Off;
    bool emissiveBasaltFissure = false;
    bool liveTimePlaying = true;
    std::span<const SandboxChecklistVariantDescriptor> variants{};
};

} // namespace derivean::sandbox
