#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string_view>

namespace derivean::engine::terrainArchetypes {

// Era-1 chronological terrain archetype identifiers projected strictly from authoritative simulation state.
enum class ArchetypeIdentifier : std::uint8_t {
    Fallback = 0U,
    MoltenSilicateOcean = 1U,
    LiquidWaterOcean = 2U,
    OrogenicFoldBelt = 3U,
    StratifiedFluvialIncision = 4U,
    GlacialCryosphereTrough = 5U,
    JointedArenitePillarField = 6U,
    CarbonateCascadeTerrace = 7U,
    HumusCanopyFloor = 8U,
    BolideImpactField = 9U,
};

inline constexpr std::size_t archetypeIdentifierCount = 10U;

inline constexpr std::array<ArchetypeIdentifier, archetypeIdentifierCount> orderedArchetypeIdentifiers{{
    ArchetypeIdentifier::Fallback,
    ArchetypeIdentifier::MoltenSilicateOcean,
    ArchetypeIdentifier::LiquidWaterOcean,
    ArchetypeIdentifier::OrogenicFoldBelt,
    ArchetypeIdentifier::StratifiedFluvialIncision,
    ArchetypeIdentifier::GlacialCryosphereTrough,
    ArchetypeIdentifier::JointedArenitePillarField,
    ArchetypeIdentifier::CarbonateCascadeTerrace,
    ArchetypeIdentifier::HumusCanopyFloor,
    ArchetypeIdentifier::BolideImpactField,
}};

[[nodiscard]] constexpr std::size_t archetypeIdentifierIndex(ArchetypeIdentifier identifier) noexcept {
    return static_cast<std::size_t>(identifier);
}

[[nodiscard]] constexpr std::uint32_t archetypeIdentifierBitmaskBit(ArchetypeIdentifier identifier) noexcept {
    return std::uint32_t{1U} << static_cast<std::uint32_t>(identifier);
}

inline constexpr std::uint32_t allArchetypesEnabledBitmask =
    archetypeIdentifierBitmaskBit(ArchetypeIdentifier::Fallback) |
    archetypeIdentifierBitmaskBit(ArchetypeIdentifier::MoltenSilicateOcean) |
    archetypeIdentifierBitmaskBit(ArchetypeIdentifier::LiquidWaterOcean) |
    archetypeIdentifierBitmaskBit(ArchetypeIdentifier::OrogenicFoldBelt) |
    archetypeIdentifierBitmaskBit(ArchetypeIdentifier::StratifiedFluvialIncision) |
    archetypeIdentifierBitmaskBit(ArchetypeIdentifier::GlacialCryosphereTrough) |
    archetypeIdentifierBitmaskBit(ArchetypeIdentifier::JointedArenitePillarField) |
    archetypeIdentifierBitmaskBit(ArchetypeIdentifier::CarbonateCascadeTerrace) |
    archetypeIdentifierBitmaskBit(ArchetypeIdentifier::HumusCanopyFloor) |
    archetypeIdentifierBitmaskBit(ArchetypeIdentifier::BolideImpactField);

[[nodiscard]] constexpr std::string_view archetypeIdentifierStableKey(ArchetypeIdentifier identifier) noexcept {
    switch (identifier) {
    case ArchetypeIdentifier::Fallback:
        return "fallback";
    case ArchetypeIdentifier::MoltenSilicateOcean:
        return "molten-silicate-ocean";
    case ArchetypeIdentifier::LiquidWaterOcean:
        return "liquid-water-ocean";
    case ArchetypeIdentifier::OrogenicFoldBelt:
        return "orogenic-fold-belt";
    case ArchetypeIdentifier::StratifiedFluvialIncision:
        return "stratified-fluvial-incision";
    case ArchetypeIdentifier::GlacialCryosphereTrough:
        return "glacial-cryosphere-trough";
    case ArchetypeIdentifier::JointedArenitePillarField:
        return "jointed-arenite-pillar-field";
    case ArchetypeIdentifier::CarbonateCascadeTerrace:
        return "carbonate-cascade-terrace";
    case ArchetypeIdentifier::HumusCanopyFloor:
        return "humus-canopy-floor";
    case ArchetypeIdentifier::BolideImpactField:
        return "bolide-impact-field";
    }
    return "fallback";
}

[[nodiscard]] constexpr std::string_view archetypeIdentifierDisplayLabel(ArchetypeIdentifier identifier) noexcept {
    switch (identifier) {
    case ArchetypeIdentifier::Fallback:
        return "Fallback";
    case ArchetypeIdentifier::MoltenSilicateOcean:
        return "Molten Silicate Ocean";
    case ArchetypeIdentifier::LiquidWaterOcean:
        return "Liquid Water Ocean";
    case ArchetypeIdentifier::OrogenicFoldBelt:
        return "Alpine Mountain Range";
    case ArchetypeIdentifier::StratifiedFluvialIncision:
        return "Stratified Canyon";
    case ArchetypeIdentifier::GlacialCryosphereTrough:
        return "Glacial Icefield";
    case ArchetypeIdentifier::JointedArenitePillarField:
        return "Rock Pillar Field";
    case ArchetypeIdentifier::CarbonateCascadeTerrace:
        return "Cascade Terraces";
    case ArchetypeIdentifier::HumusCanopyFloor:
        return "Forest Floor";
    case ArchetypeIdentifier::BolideImpactField:
        return "Bolide Impact Field";
    }
    return "Fallback";
}

[[nodiscard]] constexpr std::optional<ArchetypeIdentifier> archetypeIdentifierFromKey(std::string_view key) noexcept {
    for (const ArchetypeIdentifier identifier : orderedArchetypeIdentifiers) {
        if (archetypeIdentifierStableKey(identifier) == key) {
            return identifier;
        }
    }
    return std::nullopt;
}

} // namespace derivean::engine::terrainArchetypes
