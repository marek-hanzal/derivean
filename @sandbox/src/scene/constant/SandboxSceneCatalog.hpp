#pragma once

#include "scene/schema/SandboxSceneDescriptor.hpp"
#include "string-identifier/fn/StringIdentifierOperations.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"

#include <array>
#include <cstddef>
#include <optional>
#include <string_view>

namespace derivean::sandbox {

inline constexpr std::size_t sandboxSceneCount = 10U;

// Deterministic showcase island catalog aligned with @engine/src/sandbox-planet/constant/SandboxPlanetLayout.hpp.
inline constexpr std::array<SandboxSceneDescriptor, sandboxSceneCount> sandboxSceneCatalog{{
    SandboxSceneDescriptor{
        .identifier = "jointed-arenite-pillars",
        .displayName = "Jointed Arenite Pillar Field",
        .subtitle = "Lithified quartz-arenite monolith towers and fractured bedding planes",
        .category = "Sedimentary & Karst",
        .archetype = engine::terrainArchetypes::ArchetypeIdentifier::JointedArenitePillarField,
        .latitudeDegrees = -40.0,
        .longitudeDegrees = -72.0,
        .defaultFlying = true,
        .defaultAltitudeMeters = 28.0,
        .defaultYawRadians = 0.55,
        .defaultPitchRadians = -0.16,
        .defaultLightingPreset = SandboxLightingPreset::Morning,
    },
    SandboxSceneDescriptor{
        .identifier = "carbonate-cascade-terrace",
        .displayName = "Carbonate Cascade Terrace",
        .subtitle = "Humid travertine karst terraces with pore-fed rimstone pools",
        .category = "Sedimentary & Karst",
        .archetype = engine::terrainArchetypes::ArchetypeIdentifier::CarbonateCascadeTerrace,
        .latitudeDegrees = -12.0,
        .longitudeDegrees = -38.0,
        .defaultFlying = true,
        .defaultAltitudeMeters = 24.0,
        .defaultYawRadians = 0.42,
        .defaultPitchRadians = -0.18,
        .defaultLightingPreset = SandboxLightingPreset::Morning,
    },
    SandboxSceneDescriptor{
        .identifier = "stratified-fluvial-canyon",
        .displayName = "Stratified Fluvial Canyon",
        .subtitle = "Arid multi-horizon sedimentary plateau carved by incised gorges",
        .category = "Sedimentary & Karst",
        .archetype = engine::terrainArchetypes::ArchetypeIdentifier::StratifiedFluvialIncision,
        .latitudeDegrees = 26.0,
        .longitudeDegrees = 72.0,
        .defaultFlying = true,
        .defaultAltitudeMeters = 44.0,
        .defaultYawRadians = -0.35,
        .defaultPitchRadians = -0.18,
        .defaultLightingPreset = SandboxLightingPreset::GoldenHour,
    },
    SandboxSceneDescriptor{
        .identifier = "prismatic-basalt-outcrop",
        .displayName = "Prismatic Basalt Columns",
        .subtitle = "Solidified mafic extrusive cooling-column escarpments and cliff megablocks",
        .category = "Alpine, Igneous & Glacial",
        .archetype = engine::terrainArchetypes::ArchetypeIdentifier::OrogenicFoldBelt,
        .latitudeDegrees = -14.0,
        .longitudeDegrees = 44.0,
        .defaultFlying = true,
        .defaultAltitudeMeters = 36.0,
        .defaultYawRadians = -0.48,
        .defaultPitchRadians = -0.18,
        .defaultLightingPreset = SandboxLightingPreset::GoldenHour,
    },
    SandboxSceneDescriptor{
        .identifier = "orogenic-fold-belt",
        .displayName = "Orogenic Fold Belt",
        .subtitle = "High-relief alpine cordillera massif with thickened crust and brittle ridges",
        .category = "Alpine, Igneous & Glacial",
        .archetype = engine::terrainArchetypes::ArchetypeIdentifier::OrogenicFoldBelt,
        .latitudeDegrees = 28.0,
        .longitudeDegrees = -34.0,
        .defaultFlying = true,
        .defaultAltitudeMeters = 84.0,
        .defaultYawRadians = 0.35,
        .defaultPitchRadians = -0.16,
        .defaultLightingPreset = SandboxLightingPreset::Morning,
    },
    SandboxSceneDescriptor{
        .identifier = "glacial-cryosphere-trough",
        .displayName = "Glacial Cryosphere Trough",
        .subtitle = "Sub-polar firn snowfields, blue-ice troughs, and frost-shattered cirques",
        .category = "Alpine, Igneous & Glacial",
        .archetype = engine::terrainArchetypes::ArchetypeIdentifier::GlacialCryosphereTrough,
        .latitudeDegrees = 42.0,
        .longitudeDegrees = 34.0,
        .defaultFlying = true,
        .defaultAltitudeMeters = 38.0,
        .defaultYawRadians = 0.25,
        .defaultPitchRadians = -0.16,
        .defaultLightingPreset = SandboxLightingPreset::Noon,
    },
    SandboxSceneDescriptor{
        .identifier = "bolide-impact-field",
        .displayName = "Bolide Impact Field",
        .subtitle = "Dry heavily damaged mafic-anorthositic cratered highland and ejecta blankets",
        .category = "Impact, Biosphere & Coast",
        .archetype = engine::terrainArchetypes::ArchetypeIdentifier::BolideImpactField,
        .latitudeDegrees = -28.0,
        .longitudeDegrees = 0.0,
        .defaultFlying = true,
        .defaultAltitudeMeters = 32.0,
        .defaultYawRadians = 0.30,
        .defaultPitchRadians = -0.18,
        .defaultLightingPreset = SandboxLightingPreset::GoldenHour,
    },
    SandboxSceneDescriptor{
        .identifier = "humus-canopy-floor",
        .displayName = "Humus Canopy Floor",
        .subtitle = "Moist temperate woodland soil, moss-covered boulders, and tributary gullies",
        .category = "Impact, Biosphere & Coast",
        .archetype = engine::terrainArchetypes::ArchetypeIdentifier::HumusCanopyFloor,
        .latitudeDegrees = -44.0,
        .longitudeDegrees = 36.0,
        .defaultFlying = true,
        .defaultAltitudeMeters = 20.0,
        .defaultYawRadians = 0.45,
        .defaultPitchRadians = -0.14,
        .defaultLightingPreset = SandboxLightingPreset::Morning,
    },
    SandboxSceneDescriptor{
        .identifier = "equatorial-transition-island",
        .displayName = "Equatorial Transition Island",
        .subtitle = "Multi-zone terrestrial transect blending five archetypes into a coral shelf",
        .category = "Impact, Biosphere & Coast",
        .archetype = engine::terrainArchetypes::ArchetypeIdentifier::StratifiedFluvialIncision,
        .latitudeDegrees = 0.0,
        .longitudeDegrees = 0.0,
        .defaultFlying = true,
        .defaultAltitudeMeters = 36.0,
        .defaultYawRadians = 0.60,
        .defaultPitchRadians = -0.18,
        .defaultLightingPreset = SandboxLightingPreset::Morning,
    },
    SandboxSceneDescriptor{
        .identifier = "coral-shoal-lagoon",
        .displayName = "Coral Shoal Lagoon",
        .subtitle = "Shallow tropical biogenic carbonate shelf under translucent ocean water",
        .category = "Impact, Biosphere & Coast",
        .archetype = engine::terrainArchetypes::ArchetypeIdentifier::LiquidWaterOcean,
        .latitudeDegrees = -26.0,
        .longitudeDegrees = 72.0,
        .defaultFlying = true,
        .defaultAltitudeMeters = 22.0,
        .defaultYawRadians = 0.20,
        .defaultPitchRadians = -0.22,
        .defaultLightingPreset = SandboxLightingPreset::Noon,
    },
}};

[[nodiscard]] constexpr const SandboxSceneDescriptor& lookupSandboxScene(std::size_t sceneIndex) noexcept {
    return sandboxSceneCatalog[sceneIndex < sandboxSceneCount ? sceneIndex : 0U];
}

[[nodiscard]] constexpr std::optional<std::size_t> findSandboxSceneIndexByStringIdentifier(
    engine::stringIdentifier::StringIdentifier identifier) noexcept {
    using engine::stringIdentifier::makeCompileTimeStringIdentifier;
    switch (identifier.value) {
    case makeCompileTimeStringIdentifier("jointed-arenite-pillars").value:
        return 0U;
    case makeCompileTimeStringIdentifier("carbonate-cascade-terrace").value:
        return 1U;
    case makeCompileTimeStringIdentifier("stratified-fluvial-canyon").value:
        return 2U;
    case makeCompileTimeStringIdentifier("prismatic-basalt-outcrop").value:
        return 3U;
    case makeCompileTimeStringIdentifier("orogenic-fold-belt").value:
        return 4U;
    case makeCompileTimeStringIdentifier("glacial-cryosphere-trough").value:
        return 5U;
    case makeCompileTimeStringIdentifier("bolide-impact-field").value:
        return 6U;
    case makeCompileTimeStringIdentifier("humus-canopy-floor").value:
        return 7U;
    case makeCompileTimeStringIdentifier("equatorial-transition-island").value:
        return 8U;
    case makeCompileTimeStringIdentifier("coral-shoal-lagoon").value:
        return 9U;
    default:
        return std::nullopt;
    }
}

[[nodiscard]] constexpr std::optional<std::size_t> findSandboxSceneIndexByIdentifier(
    std::string_view identifier) noexcept {
    const auto matched =
        findSandboxSceneIndexByStringIdentifier(engine::stringIdentifier::hashStringIdentifier(identifier));
    if (matched.has_value() && sandboxSceneCatalog[*matched].identifier == identifier) {
        return matched;
    }
    return std::nullopt;
}

static_assert(engine::stringIdentifier::verifyUniqueStringIdentifierTable(
    sandboxSceneCatalog,
    [](const SandboxSceneDescriptor& descriptor) noexcept {
        return engine::stringIdentifier::hashStringIdentifier(descriptor.identifier);
    },
    [](const SandboxSceneDescriptor& descriptor) noexcept {
        return descriptor.identifier;
    }));

} // namespace derivean::sandbox
