#pragma once

#include <cstdint>

namespace derivean::simulation::material {

// Full 51-material planetary lithology, fluid, granular, and organic palette matching DeRivean's
// geological catalog. Append new materials only; never reorder existing identifiers.
// Bit 7 (moltenPhaseBit = 0x80) encodes the molten liquid state of any base lithology while
// preserving its underlying rock chemistry so cooling solidifies back into the parent rock.
enum class MaterialIdentifier : std::uint8_t {
    Air = 0U,
    Moss = 1U,
    Soil = 2U,
    Clay = 3U,
    Shale = 4U,
    Chalk = 5U,
    Basalt = 6U,
    Timber = 7U,
    Leaf = 8U,
    Bedrock = 9U,
    Sand = 10U,
    Water = 11U,
    Granite = 12U,
    Gneiss = 13U,
    Schist = 14U,
    Quartzite = 15U,
    Marble = 16U,
    Andesite = 17U,
    Tuff = 18U,
    Peridotite = 19U,
    Sandstone = 20U,
    Conglomerate = 21U,
    Mudstone = 22U,
    Limestone = 23U,
    RockSalt = 24U,
    Coal = 25U,
    Scree = 26U,
    Gravel = 27U,
    Silt = 28U,
    Till = 29U,
    Regolith = 30U,
    Snow = 31U,
    Ice = 32U,
    SilicateMagma = 33U,
    Kimberlite = 34U,
    IronFormation = 35U,
    OreVein = 36U,
    Sinter = 37U,
    Travertine = 38U,
    Ignimbrite = 39U,
    Hyaloclastite = 40U,
    PillowLava = 41U,
    LapilliTuff = 42U,
    VolcanicAsh = 43U,
    BakedEarth = 44U,
    Hornfels = 45U,
    BasalticAndesite = 46U,
    Dacite = 47U,
    Rhyolite = 48U,
    Komatiite = 49U,
    Eclogite = 50U,
    BaseMaterialCount = 51U,
};

inline constexpr std::uint8_t moltenPhaseBit = 0x80U;
inline constexpr std::uint32_t maximumBaseMaterialSlots = 64U;
inline constexpr std::uint32_t gpuMaterialTableSlotCount = 128U; // [0..63] native phase, [64..127] molten phase

constexpr MaterialIdentifier extractBaseMaterial(MaterialIdentifier identifier) noexcept {
    return static_cast<MaterialIdentifier>(static_cast<std::uint8_t>(identifier) &
                                           static_cast<std::uint8_t>(~moltenPhaseBit));
}

constexpr bool isMoltenMaterial(MaterialIdentifier identifier) noexcept {
    return (static_cast<std::uint8_t>(identifier) & moltenPhaseBit) != 0U ||
           identifier == MaterialIdentifier::SilicateMagma;
}

constexpr MaterialIdentifier makeMoltenMaterial(MaterialIdentifier baseLithology) noexcept {
    return static_cast<MaterialIdentifier>(static_cast<std::uint8_t>(extractBaseMaterial(baseLithology)) |
                                           moltenPhaseBit);
}

// Maps any MaterialIdentifier (native or molten) into a dense [0..127] GPU material table index.
constexpr std::uint32_t computeGpuMaterialTableIndex(MaterialIdentifier identifier) noexcept {
    const std::uint32_t baseIndex = static_cast<std::uint32_t>(extractBaseMaterial(identifier)) & 63U;
    return isMoltenMaterial(identifier) ? (baseIndex + maximumBaseMaterialSlots) : baseIndex;
}

// Inverse map from a GPU [0..127] material table slot back to the authoritative MaterialIdentifier.
constexpr MaterialIdentifier decodeGpuMaterialTableIndex(std::uint32_t gpuMaterialTableIndex) noexcept {
    const std::uint32_t baseIndex = gpuMaterialTableIndex & 63U;
    const std::uint32_t baseCount = static_cast<std::uint32_t>(MaterialIdentifier::BaseMaterialCount);
    const MaterialIdentifier baseMaterial =
        (baseIndex < baseCount) ? static_cast<MaterialIdentifier>(baseIndex) : MaterialIdentifier::SilicateMagma;
    const bool isMoltenSlot = (gpuMaterialTableIndex >= maximumBaseMaterialSlots);
    return isMoltenSlot ? makeMoltenMaterial(baseMaterial) : baseMaterial;
}

} // namespace derivean::simulation::material
