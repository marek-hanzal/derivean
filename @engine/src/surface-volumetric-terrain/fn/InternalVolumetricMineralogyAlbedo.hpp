#pragma once

#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnContext.hpp"

#include <cstdint>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

[[nodiscard]] inline std::uint8_t resolveBedrockMatterClass(const VolumetricTerrainColumnContext& column,
                                                            double bedResistance) noexcept {
    using namespace surfaceExplorer;
    if (column.stratigraphyContext.sedimentaryStratigraphyWeight > 0.35 &&
        column.layerStack.lithologyFamily != surfaceLithologyFamilyEvaporite) {
        if (bedResistance < 0.36 && column.stratigraphyContext.shaleShare > 0.12) {
            return volumetricMatterShaleFine;
        }
        if (column.stratigraphyContext.carbonateShare > column.stratigraphyContext.sandstoneShare &&
            column.stratigraphyContext.carbonateShare > 0.25) {
            return volumetricMatterCarbonateLimestone;
        }
        return volumetricMatterSandstoneSedimentary;
    }
    switch (column.layerStack.lithologyFamily) {
    case surfaceLithologyFamilySandstoneSedimentary:
        return volumetricMatterSandstoneSedimentary;
    case surfaceLithologyFamilyBasaltMafic:
        return volumetricMatterMaficCrystalline;
    case surfaceLithologyFamilyLimestoneCarbonate:
        return volumetricMatterCarbonateLimestone;
    case surfaceLithologyFamilyShaleFine:
        return volumetricMatterShaleFine;
    case surfaceLithologyFamilyEvaporite:
        return volumetricMatterEvaporiteSalt;
    default:
        return volumetricMatterIgneousGranite;
    }
}

[[nodiscard]] inline float resolveBedrockRoughness(std::uint8_t matterClass, float fallbackRoughness) noexcept {
    using namespace surfaceExplorer;
    switch (matterClass) {
    case volumetricMatterIgneousGranite:
        return felsicGraniteRoughness;
    case volumetricMatterSandstoneSedimentary:
        return aridSandstoneOchreRoughness;
    case volumetricMatterMaficCrystalline:
        return freshMaficBasaltRoughness;
    case volumetricMatterCarbonateLimestone:
        return limestoneBedrockRoughness;
    case volumetricMatterShaleFine:
        return sedimentaryShaleRoughness;
    case volumetricMatterEvaporiteSalt:
        return evaporiteSaltPolygonMinimumRoughness;
    default:
        return fallbackRoughness;
    }
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
