#pragma once

#include "checklist/schema/SandboxChecklistVariantDescriptor.hpp"

#include <array>

namespace derivean::sandbox {

inline constexpr std::array<SandboxChecklistVariantDescriptor, 2U> highDynamicRangeChecklistVariants{{
    SandboxChecklistVariantDescriptor{
        .identifier = "auto-hdr",
        .label = "Auto HDR",
        .highDynamicRangePreferenceOverride = render::device::HighDynamicRangePreference::Automatic,
    },
    SandboxChecklistVariantDescriptor{
        .identifier = "force-sdr",
        .label = "Force SDR",
        .highDynamicRangePreferenceOverride = render::device::HighDynamicRangePreference::ForceSdr,
    },
}};

inline constexpr std::array<SandboxChecklistVariantDescriptor, 7U> cloudsMatrixChecklistVariants{{
    SandboxChecklistVariantDescriptor{
        .identifier = "clear",
        .label = "Clear",
        .weatherPresetOverride = SandboxWeatherPreset::Clear,
        .volumetricFogDensityMultiplierOverride = 0.85f,
    },
    SandboxChecklistVariantDescriptor{
        .identifier = "cumulus-high",
        .label = "Cumulus High",
        .weatherPresetOverride = SandboxWeatherPreset::CumulusHigh,
        .volumetricFogDensityMultiplierOverride = 1.0f,
    },
    SandboxChecklistVariantDescriptor{
        .identifier = "alpine-low",
        .label = "Alpine Low",
        .weatherPresetOverride = SandboxWeatherPreset::AlpineLow,
        .volumetricFogDensityMultiplierOverride = 1.45f,
    },
    SandboxChecklistVariantDescriptor{
        .identifier = "d6-overcast",
        .label = "D6 Overcast",
        .weatherPresetOverride = SandboxWeatherPreset::OvercastD6,
        .volumetricFogDensityMultiplierOverride = 1.15f,
    },
    SandboxChecklistVariantDescriptor{
        .identifier = "cirrus",
        .label = "Cirrus",
        .weatherPresetOverride = SandboxWeatherPreset::Cirrus,
        .volumetricFogDensityMultiplierOverride = 0.85f,
    },
    SandboxChecklistVariantDescriptor{
        .identifier = "multi-layer-combo",
        .label = "Multi-Layer",
        .weatherPresetOverride = SandboxWeatherPreset::MultiLayerCombo,
        .volumetricFogDensityMultiplierOverride = 1.0f,
    },
    SandboxChecklistVariantDescriptor{
        .identifier = "terrain-bounce",
        .label = "Terrain Bounce",
        .weatherPresetOverride = SandboxWeatherPreset::TerrainBounce,
        .volumetricFogDensityMultiplierOverride = 1.0f,
        .pitchRadiansOverride = 0.22,
    },
}};

inline constexpr std::array<SandboxChecklistVariantDescriptor, 2U> coralLagoonChecklistVariants{{
    SandboxChecklistVariantDescriptor{
        .identifier = "surface",
        .label = "Surface",
        .altitudeMetersOverride = 14.0,
        .pitchRadiansOverride = -0.24,
        .underwaterSubmersionOverride = false,
    },
    SandboxChecklistVariantDescriptor{
        .identifier = "underwater",
        .label = "Underwater",
        .pitchRadiansOverride = -0.18,
        .underwaterSubmersionOverride = true,
    },
}};

inline constexpr std::array<SandboxChecklistVariantDescriptor, 3U> eclipseChecklistVariants{{
    SandboxChecklistVariantDescriptor{
        .identifier = "solar-totality",
        .label = "Totality",
        .lightingPresetOverride = SandboxLightingPreset::Morning,
        .targetSolarElevationDegreesOverride = 24.0,
        .preferWesternHemisphereSunOverride = false,
        .eclipseModeOverride = SandboxEclipseMode::SolarTotality,
        .cameraAimModeOverride = SandboxChecklistCameraAimMode::TowardSun,
        .aimPitchOffsetRadiansOverride = -0.05,
    },
    SandboxChecklistVariantDescriptor{
        .identifier = "diamond-ring",
        .label = "Diamond Ring",
        .lightingPresetOverride = SandboxLightingPreset::Morning,
        .targetSolarElevationDegreesOverride = 24.0,
        .preferWesternHemisphereSunOverride = false,
        .eclipseModeOverride = SandboxEclipseMode::SolarDiamondRing,
        .cameraAimModeOverride = SandboxChecklistCameraAimMode::TowardSun,
        .aimPitchOffsetRadiansOverride = -0.03,
    },
    SandboxChecklistVariantDescriptor{
        .identifier = "blood-moon",
        .label = "Blood Moon",
        .lightingPresetOverride = SandboxLightingPreset::Night,
        .targetSolarElevationDegreesOverride = -26.0,
        .preferWesternHemisphereSunOverride = false,
        .eclipseModeOverride = SandboxEclipseMode::LunarBloodMoon,
        .cameraAimModeOverride = SandboxChecklistCameraAimMode::TowardEclipsedMoon,
        .aimPitchOffsetRadiansOverride = -0.05,
    },
}};

inline constexpr std::array<SandboxChecklistVariantDescriptor, 2U> caveEmissiveChecklistVariants{{
    SandboxChecklistVariantDescriptor{
        .identifier = "sunlit-emissive",
        .label = "Sunlit + Emissive",
        .lightingPresetOverride = SandboxLightingPreset::GoldenHour,
        .targetSolarElevationDegreesOverride = 9.0,
        .preferWesternHemisphereSunOverride = true,
        .altitudeMetersOverride = 12.0,
        .pitchRadiansOverride = -0.14,
        .flashlightModeOverride = render::world::SurfaceFlashlightMode::Off,
        .emissiveBasaltFissureOverride = true,
    },
    SandboxChecklistVariantDescriptor{
        .identifier = "night-flashlight",
        .label = "Night Flashlight",
        .lightingPresetOverride = SandboxLightingPreset::Night,
        .targetSolarElevationDegreesOverride = -18.0,
        .preferWesternHemisphereSunOverride = false,
        .altitudeMetersOverride = 10.0,
        .pitchRadiansOverride = -0.12,
        .flashlightModeOverride = render::world::SurfaceFlashlightMode::Searchlight,
        .emissiveBasaltFissureOverride = false,
    },
}};

inline constexpr std::array<SandboxChecklistVariantDescriptor, 2U> clayTransitionChecklistVariants{{
    SandboxChecklistVariantDescriptor{
        .identifier = "pbr-surface",
        .label = "PBR Surface",
        .clayGeometryModeOverride = false,
    },
    SandboxChecklistVariantDescriptor{
        .identifier = "clay-mode",
        .label = "Clay [F4]",
        .clayGeometryModeOverride = true,
    },
}};

inline constexpr std::array<SandboxChecklistVariantDescriptor, 4U> thermalCycleChecklistVariants{{
    SandboxChecklistVariantDescriptor{
        .identifier = "winter-dawn",
        .label = "Winter Dawn",
        .lightingPresetOverride = SandboxLightingPreset::Morning,
        .targetSolarElevationDegreesOverride = 6.0,
        .preferWesternHemisphereSunOverride = false,
        .seasonalDayOffsetOverride = 295.0,
    },
    SandboxChecklistVariantDescriptor{
        .identifier = "winter-noon",
        .label = "Winter Noon",
        .lightingPresetOverride = SandboxLightingPreset::Noon,
        .seasonalDayOffsetOverride = 295.0,
    },
    SandboxChecklistVariantDescriptor{
        .identifier = "summer-dawn",
        .label = "Summer Dawn",
        .lightingPresetOverride = SandboxLightingPreset::Morning,
        .targetSolarElevationDegreesOverride = 8.0,
        .preferWesternHemisphereSunOverride = false,
        .seasonalDayOffsetOverride = 115.0,
    },
    SandboxChecklistVariantDescriptor{
        .identifier = "summer-noon",
        .label = "Summer Noon",
        .lightingPresetOverride = SandboxLightingPreset::Noon,
        .seasonalDayOffsetOverride = 115.0,
    },
}};

} // namespace derivean::sandbox
