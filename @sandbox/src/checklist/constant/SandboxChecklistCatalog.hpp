// Cohesive single-owner data-driven visual QA Checklist registry (322 lines): defines all 13 deduplicated composite
// scenes covering every Sandbox showcase & Done visual feature, plus compile-time unique identifier verification.
#pragma once

#include "checklist/constant/SandboxChecklistVariantTables.hpp"
#include "checklist/schema/SandboxChecklistItemDescriptor.hpp"
#include "string-identifier/fn/StringIdentifierOperations.hpp"

#include <array>
#include <cstddef>
#include <optional>
#include <string_view>

namespace derivean::sandbox {

inline constexpr std::size_t sandboxChecklistItemCount = 13U;

// Single extensible data-driven QA & Lookdev Checklist registry: each entry anchors to real Sandbox planetary columns
// and verifies 2-4 coupled visual systems simultaneously with zero fake cheats.
inline constexpr std::array<SandboxChecklistItemDescriptor, sandboxChecklistItemCount> sandboxChecklistCatalog{{
    SandboxChecklistItemDescriptor{
        .identifier = "greenland-cumulus-high",
        .displayName = "Greenland + Cumulus High",
        .watchHint = "Check stable LOD glacier silhouette, SVT rock/snow detail, crisp VSM shadows, 3D Worley cumulus "
                     "volume & Beer cloud shadows on terrain.",
        .issueTags = "LOD · SVT · VSM · Clouds · Beer",
        .showcaseSceneIdentifier = "glacial-cryosphere-trough",
        .anchorKind = SandboxChecklistAnchorKind::GeographicCoordinate,
        .latitudeDegrees = 42.0,
        .longitudeDegrees = 34.0,
        .defaultAltitudeMeters = 105.0,
        .defaultYawRadians = 0.28,
        .defaultPitchRadians = -0.05,
        .lightingPreset = SandboxLightingPreset::Morning,
        .targetSolarElevationDegrees = 28.0,
        .weatherPreset = SandboxWeatherPreset::CumulusHigh,
        .volumetricFogDensityMultiplier = 1.0f,
    },
    SandboxChecklistItemDescriptor{
        .identifier = "arenite-pillars-zero-growth-lod",
        .displayName = "Arenite Pillars — Zero-Growth LOD",
        .watchHint = "Fly forward/backward (W/S) across monoliths: verify zero silhouette growth or pulsing (#867), "
                     "clean 3D SDF overhangs, SVT & VSM shadows.",
        .issueTags = "#867 · LOD · SDF · SVT · VSM",
        .showcaseSceneIdentifier = "jointed-arenite-pillars",
        .anchorKind = SandboxChecklistAnchorKind::GeographicCoordinate,
        .latitudeDegrees = -40.0,
        .longitudeDegrees = -72.0,
        .defaultAltitudeMeters = 58.0,
        .defaultYawRadians = 0.52,
        .defaultPitchRadians = -0.10,
        .lightingPreset = SandboxLightingPreset::Morning,
        .targetSolarElevationDegrees = 24.0,
        .weatherPreset = SandboxWeatherPreset::Clear,
        .volumetricFogDensityMultiplier = 0.85f,
    },
    SandboxChecklistItemDescriptor{
        .identifier = "alpine-peaks-orographic-fog",
        .displayName = "Alpine Peaks + Low Clouds & Fog",
        .watchHint = "Check low orographic clouds wrapping peaks, 3D Froxel valley wisps deflecting on cliffs (#622), "
                     "Epipolar God Rays, Contact Shadows & VBAO.",
        .issueTags = "#622 · Clouds · God Rays · VBAO",
        .showcaseSceneIdentifier = "orogenic-fold-belt",
        .anchorKind = SandboxChecklistAnchorKind::AlpineValleyVantage,
        .latitudeDegrees = 28.0,
        .longitudeDegrees = -34.0,
        .defaultAltitudeMeters = 135.0,
        .defaultYawRadians = 0.35,
        .defaultPitchRadians = -0.02,
        .cameraAimMode = SandboxChecklistCameraAimMode::TowardSun,
        .aimPitchOffsetRadians = -0.14,
        .lightingPreset = SandboxLightingPreset::Morning,
        .targetSolarElevationDegrees = 13.0,
        .weatherPreset = SandboxWeatherPreset::AlpineLow,
        .volumetricFogDensityMultiplier = 1.60f,
    },
    SandboxChecklistItemDescriptor{
        .identifier = "alpine-summit-horizon-hdr",
        .displayName = "Alpine Horizon (50–250 km) & HDR",
        .watchHint =
            "Verify 50–250 km Horizon Panoramic Cache silhouettes & seamless 50 km handoff (#711); toggle Auto "
            "HDR vs Force SDR on bright sun & snow (#858).",
        .issueTags = "#711 · #858 · Horizon · HDR/EDR",
        .showcaseSceneIdentifier = "orogenic-fold-belt",
        .anchorKind = SandboxChecklistAnchorKind::AlpineSummitVista,
        .latitudeDegrees = 28.0,
        .longitudeDegrees = -34.0,
        .defaultAltitudeMeters = 920.0,
        .defaultYawRadians = 0.42,
        .defaultPitchRadians = -0.04,
        .cameraAimMode = SandboxChecklistCameraAimMode::TowardSun,
        .aimPitchOffsetRadians = -0.14,
        .lightingPreset = SandboxLightingPreset::Morning,
        .targetSolarElevationDegrees = 14.0,
        .weatherPreset = SandboxWeatherPreset::Clear,
        .volumetricFogDensityMultiplier = 0.65f,
        .variants = highDynamicRangeChecklistVariants,
    },
    SandboxChecklistItemDescriptor{
        .identifier = "clouds-matrix",
        .displayName = "Clouds Matrix (7 Regimes)",
        .watchHint = "Switch all 7 regimes: Clear, Cumulus High, Alpine Low, Overcast (Beer VSM + Eddington), Cirrus, "
                     "Multi-Layer Combo & Terrain Bounce (Ice Blink).",
        .issueTags = "#624 · #805 · #807 · #811",
        .showcaseSceneIdentifier = "glacial-cryosphere-trough",
        .anchorKind = SandboxChecklistAnchorKind::CoastalShelfBisection,
        .latitudeDegrees = 42.0,
        .longitudeDegrees = 34.0,
        .searchRadiusDegrees = 9.0,
        .targetCoastalWaterDepthMeters = 20.0,
        .defaultAltitudeMeters = 120.0,
        .defaultYawRadians = 0.30,
        .defaultPitchRadians = 0.14,
        .lightingPreset = SandboxLightingPreset::Morning,
        .targetSolarElevationDegrees = 26.0,
        .weatherPreset = SandboxWeatherPreset::CumulusHigh,
        .volumetricFogDensityMultiplier = 1.0f,
        .variants = cloudsMatrixChecklistVariants,
    },
    SandboxChecklistItemDescriptor{
        .identifier = "coral-lagoon-coastal-arch",
        .displayName = "Coral Lagoon / Coastal Arch",
        .watchHint = "Check 8-band spectral water, Shoreline Wavelets, chromatic refractive caustics, underwater "
                     "god-rays & smooth anti-banding depth gradients (#860).",
        .issueTags = "#724 · #730 · #860 · Water",
        .showcaseSceneIdentifier = "coral-shoal-lagoon",
        .anchorKind = SandboxChecklistAnchorKind::CoastalShelfBisection,
        .latitudeDegrees = -12.0,
        .longitudeDegrees = -38.0,
        .searchRadiusDegrees = 10.0,
        .targetCoastalWaterDepthMeters = 10.0,
        .defaultAltitudeMeters = 14.0,
        .defaultYawRadians = 0.25,
        .defaultPitchRadians = -0.24,
        .lightingPreset = SandboxLightingPreset::Noon,
        .targetSolarElevationDegrees = 56.0,
        .weatherPreset = SandboxWeatherPreset::CumulusHigh,
        .volumetricFogDensityMultiplier = 0.85f,
        .variants = coralLagoonChecklistVariants,
    },
    SandboxChecklistItemDescriptor{
        .identifier = "mountain-river-rapids",
        .displayName = "Mountain River / Rapids",
        .watchHint = "Inspect Unified Multi-Scale GPU Fluid (2D shallow-water + 3D splash particles), whitewater foam, "
                     "glossy wet travertine rock & river mist (#622).",
        .issueTags = "#789 · #622 · GPU Fluid · Foam",
        .showcaseSceneIdentifier = "carbonate-cascade-terrace",
        .anchorKind = SandboxChecklistAnchorKind::ActiveRiverCascade,
        .latitudeDegrees = -12.0,
        .longitudeDegrees = -38.0,
        .defaultAltitudeMeters = 11.0,
        .defaultYawRadians = 0.42,
        .defaultPitchRadians = -0.24,
        .lightingPreset = SandboxLightingPreset::Morning,
        .targetSolarElevationDegrees = 34.0,
        .weatherPreset = SandboxWeatherPreset::CumulusHigh,
        .volumetricFogDensityMultiplier = 1.25f,
    },
    SandboxChecklistItemDescriptor{
        .identifier = "subpolar-fjord-night-aurora",
        .displayName = "Subpolar Fjord (Night) — Aurora",
        .watchHint = "Verify 557.7/630.0/427.8 nm Aurora Borealis at 66.5°N, fjord water reflection, emerald snow GI, "
                     "night froxel mist (#622) & anti-banding dither (#860).",
        .issueTags = "#736 · #860 · #622 · Aurora",
        .showcaseSceneIdentifier = "glacial-cryosphere-trough",
        .anchorKind = SandboxChecklistAnchorKind::CoastalShelfBisection,
        .latitudeDegrees = 66.5,
        .longitudeDegrees = -38.0,
        .searchRadiusDegrees = 8.0,
        .targetCoastalWaterDepthMeters = 18.0,
        .defaultAltitudeMeters = 26.0,
        .defaultYawRadians = 0.0,
        .defaultPitchRadians = 0.14,
        .cameraAimMode = SandboxChecklistCameraAimMode::TowardNorthAuroralOval,
        .aimPitchOffsetRadians = 0.14,
        .lightingPreset = SandboxLightingPreset::Night,
        .targetSolarElevationDegrees = -16.0,
        .weatherPreset = SandboxWeatherPreset::Clear,
        .volumetricFogDensityMultiplier = 1.20f,
    },
    SandboxChecklistItemDescriptor{
        .identifier = "twilight-horizon-belt-of-venus",
        .displayName = "Twilight Horizon — Belt of Venus",
        .watchHint = "Facing anti-solar horizon: verify pink Belt of Venus arch above dark Earth's Shadow, converging "
                     "anticrepuscular rays (#738) & AgX Eye Adaptation.",
        .issueTags = "#738 · Belt of Venus · AgX",
        .showcaseSceneIdentifier = "stratified-fluvial-canyon",
        .anchorKind = SandboxChecklistAnchorKind::GeographicCoordinate,
        .latitudeDegrees = 26.0,
        .longitudeDegrees = 72.0,
        .defaultAltitudeMeters = 240.0,
        .defaultYawRadians = 0.0,
        .defaultPitchRadians = 0.04,
        .cameraAimMode = SandboxChecklistCameraAimMode::AntiSolarHorizon,
        .aimPitchOffsetRadians = 0.05,
        .lightingPreset = SandboxLightingPreset::Twilight,
        .targetSolarElevationDegrees = 0.35,
        .preferWesternHemisphereSun = true,
        .weatherPreset = SandboxWeatherPreset::CumulusHigh,
        .volumetricFogDensityMultiplier = 1.0f,
    },
    SandboxChecklistItemDescriptor{
        .identifier = "solar-eclipse-blood-moon",
        .displayName = "Total Solar Eclipse / Blood Moon",
        .watchHint = "Switch Totality (K-corona + 360° sunset ring + stars), 2nd-contact Diamond Ring & Baily's Beads, "
                     "and Blood Moon copper umbra + ozone fringe.",
        .issueTags = "Eclipse · Corona · Blood Moon",
        .showcaseSceneIdentifier = "jointed-arenite-pillars",
        .anchorKind = SandboxChecklistAnchorKind::GeographicCoordinate,
        .latitudeDegrees = -40.0,
        .longitudeDegrees = -72.0,
        .defaultAltitudeMeters = 160.0,
        .defaultYawRadians = 0.35,
        .defaultPitchRadians = 0.25,
        .cameraAimMode = SandboxChecklistCameraAimMode::TowardSun,
        .aimPitchOffsetRadians = -0.05,
        .lightingPreset = SandboxLightingPreset::Morning,
        .targetSolarElevationDegrees = 24.0,
        .weatherPreset = SandboxWeatherPreset::Clear,
        .volumetricFogDensityMultiplier = 0.70f,
        .eclipseMode = SandboxEclipseMode::SolarTotality,
        .liveTimePlaying = false,
        .variants = eclipseChecklistVariants,
    },
    SandboxChecklistItemDescriptor{
        .identifier = "high-contrast-cave-emissive",
        .displayName = "High-Contrast Cave / Emissive",
        .watchHint = "Check 4-level Radiance Cascades GI bounce from hot fissure & sunlit rim, AgX + Veiling Glare, "
                     "HDR emissive peak (#858) & dark ↔ sunlit adaptation.",
        .issueTags = "#825 · #858 · GI · AgX · Glare",
        .showcaseSceneIdentifier = "jointed-arenite-pillars",
        .anchorKind = SandboxChecklistAnchorKind::ShadowedBasaltEscarpment,
        .latitudeDegrees = -40.0,
        .longitudeDegrees = -72.0,
        .defaultAltitudeMeters = 12.0,
        .defaultYawRadians = 0.52,
        .defaultPitchRadians = -0.14,
        .lightingPreset = SandboxLightingPreset::GoldenHour,
        .targetSolarElevationDegrees = 9.0,
        .preferWesternHemisphereSun = true,
        .weatherPreset = SandboxWeatherPreset::Clear,
        .volumetricFogDensityMultiplier = 1.35f,
        .emissiveBasaltFissure = true,
        .variants = caveEmissiveChecklistVariants,
    },
    SandboxChecklistItemDescriptor{
        .identifier = "archetype-transition-zones",
        .displayName = "Archetype Transition Zones & Clay",
        .watchHint = "Inspect smooth continuous vector blending across canyon, travertine terrace, woodland & coast; "
                     "switch Clay [F4] to audit pure geometry seams.",
        .issueTags = "Archetypes · Blend · Clay [F4]",
        .showcaseSceneIdentifier = "equatorial-transition-island",
        .anchorKind = SandboxChecklistAnchorKind::GeographicCoordinate,
        .latitudeDegrees = 0.0,
        .longitudeDegrees = 2.4,
        .defaultAltitudeMeters = 75.0,
        .defaultYawRadians = 1.15,
        .defaultPitchRadians = -0.22,
        .lightingPreset = SandboxLightingPreset::Morning,
        .targetSolarElevationDegrees = 32.0,
        .weatherPreset = SandboxWeatherPreset::CumulusHigh,
        .volumetricFogDensityMultiplier = 1.0f,
        .variants = clayTransitionChecklistVariants,
    },
    SandboxChecklistItemDescriptor{
        .identifier = "diurnal-seasonal-thermal-cycle",
        .displayName = "Diurnal & Seasonal Thermal (#747)",
        .watchHint = "Switch Winter/Summer × Dawn/Noon on mid-latitude highland: verify winter snowline advance, "
                     "nocturnal hoarfrost, summer thaw & live temperature.",
        .issueTags = "#747 · Seasonal · Diurnal · Frost",
        .showcaseSceneIdentifier = "orogenic-fold-belt",
        .anchorKind = SandboxChecklistAnchorKind::GeographicCoordinate,
        .latitudeDegrees = 30.8,
        .longitudeDegrees = -34.0,
        .defaultAltitudeMeters = 68.0,
        .defaultYawRadians = 0.48,
        .defaultPitchRadians = -0.18,
        .lightingPreset = SandboxLightingPreset::Morning,
        .targetSolarElevationDegrees = 6.0,
        .seasonalDayOffset = 295.0,
        .weatherPreset = SandboxWeatherPreset::CumulusHigh,
        .volumetricFogDensityMultiplier = 1.10f,
        .liveTimePlaying = false,
        .variants = thermalCycleChecklistVariants,
    },
}};

[[nodiscard]] constexpr const SandboxChecklistItemDescriptor& lookupSandboxChecklistItem(
    std::size_t itemIndex) noexcept {
    return sandboxChecklistCatalog[itemIndex < sandboxChecklistItemCount ? itemIndex : 0U];
}

[[nodiscard]] constexpr std::optional<std::size_t> findSandboxChecklistItemIndexByIdentifier(
    std::string_view identifier) noexcept {
    for (std::size_t itemIndex = 0U; itemIndex < sandboxChecklistItemCount; ++itemIndex) {
        if (sandboxChecklistCatalog[itemIndex].identifier == identifier) {
            return itemIndex;
        }
    }
    return std::nullopt;
}

[[nodiscard]] constexpr std::optional<std::size_t> findSandboxChecklistVariantIndexByIdentifier(
    const SandboxChecklistItemDescriptor& item, std::string_view variantIdentifier) noexcept {
    for (std::size_t variantIndex = 0U; variantIndex < item.variants.size(); ++variantIndex) {
        if (item.variants[variantIndex].identifier == variantIdentifier) {
            return variantIndex;
        }
    }
    return std::nullopt;
}

static_assert(engine::stringIdentifier::verifyUniqueStringIdentifierTable(
    sandboxChecklistCatalog,
    [](const SandboxChecklistItemDescriptor& descriptor) noexcept {
        return engine::stringIdentifier::hashStringIdentifier(descriptor.identifier);
    },
    [](const SandboxChecklistItemDescriptor& descriptor) noexcept {
        return descriptor.identifier;
    }));

} // namespace derivean::sandbox
