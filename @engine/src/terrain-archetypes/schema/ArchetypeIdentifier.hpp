#pragma once

#include "string-identifier/fn/StringIdentifierOperations.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"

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

[[nodiscard]] constexpr stringIdentifier::StringIdentifier archetypeIdentifierStringIdentifier(
    ArchetypeIdentifier identifier) noexcept {
    switch (identifier) {
    case ArchetypeIdentifier::Fallback:
        return stringIdentifier::makeCompileTimeStringIdentifier("fallback");
    case ArchetypeIdentifier::MoltenSilicateOcean:
        return stringIdentifier::makeCompileTimeStringIdentifier("molten-silicate-ocean");
    case ArchetypeIdentifier::LiquidWaterOcean:
        return stringIdentifier::makeCompileTimeStringIdentifier("liquid-water-ocean");
    case ArchetypeIdentifier::OrogenicFoldBelt:
        return stringIdentifier::makeCompileTimeStringIdentifier("orogenic-fold-belt");
    case ArchetypeIdentifier::StratifiedFluvialIncision:
        return stringIdentifier::makeCompileTimeStringIdentifier("stratified-fluvial-incision");
    case ArchetypeIdentifier::GlacialCryosphereTrough:
        return stringIdentifier::makeCompileTimeStringIdentifier("glacial-cryosphere-trough");
    case ArchetypeIdentifier::JointedArenitePillarField:
        return stringIdentifier::makeCompileTimeStringIdentifier("jointed-arenite-pillar-field");
    case ArchetypeIdentifier::CarbonateCascadeTerrace:
        return stringIdentifier::makeCompileTimeStringIdentifier("carbonate-cascade-terrace");
    case ArchetypeIdentifier::HumusCanopyFloor:
        return stringIdentifier::makeCompileTimeStringIdentifier("humus-canopy-floor");
    case ArchetypeIdentifier::BolideImpactField:
        return stringIdentifier::makeCompileTimeStringIdentifier("bolide-impact-field");
    }
    return stringIdentifier::makeCompileTimeStringIdentifier("fallback");
}

[[nodiscard]] constexpr std::optional<ArchetypeIdentifier> archetypeIdentifierFromStringIdentifier(
    stringIdentifier::StringIdentifier identifier) noexcept {
    switch (identifier.value) {
    case stringIdentifier::makeCompileTimeStringIdentifier("fallback").value:
        return ArchetypeIdentifier::Fallback;
    case stringIdentifier::makeCompileTimeStringIdentifier("molten-silicate-ocean").value:
        return ArchetypeIdentifier::MoltenSilicateOcean;
    case stringIdentifier::makeCompileTimeStringIdentifier("liquid-water-ocean").value:
        return ArchetypeIdentifier::LiquidWaterOcean;
    case stringIdentifier::makeCompileTimeStringIdentifier("orogenic-fold-belt").value:
        return ArchetypeIdentifier::OrogenicFoldBelt;
    case stringIdentifier::makeCompileTimeStringIdentifier("stratified-fluvial-incision").value:
        return ArchetypeIdentifier::StratifiedFluvialIncision;
    case stringIdentifier::makeCompileTimeStringIdentifier("glacial-cryosphere-trough").value:
        return ArchetypeIdentifier::GlacialCryosphereTrough;
    case stringIdentifier::makeCompileTimeStringIdentifier("jointed-arenite-pillar-field").value:
        return ArchetypeIdentifier::JointedArenitePillarField;
    case stringIdentifier::makeCompileTimeStringIdentifier("carbonate-cascade-terrace").value:
        return ArchetypeIdentifier::CarbonateCascadeTerrace;
    case stringIdentifier::makeCompileTimeStringIdentifier("humus-canopy-floor").value:
        return ArchetypeIdentifier::HumusCanopyFloor;
    case stringIdentifier::makeCompileTimeStringIdentifier("bolide-impact-field").value:
        return ArchetypeIdentifier::BolideImpactField;
    default:
        return std::nullopt;
    }
}

[[nodiscard]] constexpr std::optional<ArchetypeIdentifier> archetypeIdentifierFromKey(std::string_view key) noexcept {
    const auto matched = archetypeIdentifierFromStringIdentifier(stringIdentifier::hashStringIdentifier(key));
    if (matched.has_value() && archetypeIdentifierStableKey(*matched) == key) {
        return matched;
    }
    return std::nullopt;
}

static_assert(stringIdentifier::verifyUniqueStringIdentifierTable(orderedArchetypeIdentifiers,
                                                                  archetypeIdentifierStringIdentifier,
                                                                  archetypeIdentifierStableKey));

} // namespace derivean::engine::terrainArchetypes
