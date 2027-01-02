#pragma once

#include "checklist/schema/SandboxChecklistAnchorKind.hpp"
#include "device/schema/DisplayOutputMode.hpp"
#include "planet-surface/schema/SurfaceFlashlightMode.hpp"
#include "scene/schema/SandboxEclipseMode.hpp"
#include "scene/schema/SandboxLightingPreset.hpp"
#include "scene/schema/SandboxWeatherPreset.hpp"

#include <optional>
#include <string_view>

namespace derivean::sandbox {

// Optional sub-mode override chip attached to a composite Checklist item (e.g., Clouds Matrix regimes, Eclipse phases,
// Surface vs Underwater dive, Winter/Summer thermal states, PBR vs Clay, Auto HDR vs Force SDR).
struct SandboxChecklistVariantDescriptor {
    std::string_view identifier;
    std::string_view label;
    std::optional<SandboxWeatherPreset> weatherPresetOverride{};
    std::optional<float> volumetricFogDensityMultiplierOverride{};
    std::optional<SandboxLightingPreset> lightingPresetOverride{};
    std::optional<double> targetSolarElevationDegreesOverride{};
    std::optional<bool> preferWesternHemisphereSunOverride{};
    std::optional<double> seasonalDayOffsetOverride{};
    std::optional<SandboxEclipseMode> eclipseModeOverride{};
    std::optional<SandboxChecklistCameraAimMode> cameraAimModeOverride{};
    std::optional<double> aimPitchOffsetRadiansOverride{};
    std::optional<double> altitudeMetersOverride{};
    std::optional<double> pitchRadiansOverride{};
    std::optional<bool> underwaterSubmersionOverride{};
    std::optional<bool> clayGeometryModeOverride{};
    std::optional<render::world::SurfaceFlashlightMode> flashlightModeOverride{};
    std::optional<bool> emissiveBasaltFissureOverride{};
    std::optional<render::device::HighDynamicRangePreference> highDynamicRangePreferenceOverride{};
};

} // namespace derivean::sandbox
