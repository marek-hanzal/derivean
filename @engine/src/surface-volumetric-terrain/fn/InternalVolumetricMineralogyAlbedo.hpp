#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnContext.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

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
        return volumetricMatterBasaltMafic;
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
    case volumetricMatterBasaltMafic:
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

[[nodiscard]] inline glm::vec3 computeStratifiedBedrockAlbedoRgb(const VolumetricTerrainColumnContext& column,
                                                                 std::uint8_t bedrockMatterClass, double bedResistance,
                                                                 double stratigraphicBandPhase,
                                                                 double fractureCarveWeight) noexcept {
    using namespace surfaceExplorer;
    glm::vec3 substrate = column.layerStack.mineralSubstrateAlbedoRgb;
    if (glm::dot(substrate, substrate) < 1.0e-6f) {
        substrate = column.matteAlbedoRgb;
    }
    const double oxygenation =
        simulation::math::evaluateSmoothStep(redbedOxygenationLowerPascals, redbedOxygenationUpperPascals,
                                             static_cast<double>(column.processPoint.oxygenPartialPressurePascals));
    const glm::vec3 ironBandAnchor =
        glm::mix(volumetricIronReducedSiltBandAlbedoRgb, volumetricIronOxideHematiteBandAlbedoRgb,
                 static_cast<float>(oxygenation));
    const float ironBandStrength =
        static_cast<float>(std::clamp(0.18 + 0.42 * column.stratigraphyContext.sedimentaryStratigraphyWeight +
                                          0.30 * static_cast<double>(column.processPoint.surfaceIronMassFraction),
                                      0.0, 0.72));
    const float bandWave = static_cast<float>(stratigraphicBandPhase);
    glm::vec3 bandedAlbedo = glm::mix(substrate * (0.76f + 0.40f * static_cast<float>(bedResistance)), ironBandAnchor,
                                      ironBandStrength * std::abs(2.0f * bandWave - 1.0f));
    if (bedrockMatterClass == volumetricMatterShaleFine) {
        bandedAlbedo = glm::mix(bandedAlbedo, humidDarkShaleAlbedoRgb, 0.35f);
    } else if (bedrockMatterClass == volumetricMatterCarbonateLimestone) {
        bandedAlbedo = glm::mix(bandedAlbedo, weatheredKarstLimestoneAlbedoRgb, 0.30f);
    }
    const float cleftDarkening = 1.0f - 0.34f * static_cast<float>(std::clamp(fractureCarveWeight, 0.0, 1.0));
    return glm::clamp(bandedAlbedo * cleftDarkening, glm::vec3{0.02f}, glm::vec3{0.92f});
}

[[nodiscard]] inline glm::vec3 resolveSoilMantleAlbedoRgb(const VolumetricTerrainColumnContext& column,
                                                          std::uint8_t soilMatterClass) noexcept {
    using namespace surfaceExplorer;
    if (soilMatterClass == volumetricMatterOrganicTurfMoss) {
        switch (column.layerStack.vegetationRegime) {
        case surfaceVegetationRegimeTundraMossLichen:
            return tundraMossLichenAlbedoRgb;
        case surfaceVegetationRegimeDrySteppeGrass:
            return semiAridSteppeGrassAlbedoRgb;
        case surfaceVegetationRegimeBorealConiferFloor:
            return borealConiferCanopyAlbedoRgb;
        case surfaceVegetationRegimeTemperateWoodlandFloor:
            return temperateWoodlandCanopyAlbedoRgb;
        default:
            return humidMeadowGrassAlbedoRgb;
        }
    }
    if (soilMatterClass == volumetricMatterSandAeolian) {
        return column.layerStack.lithologyFamily == surfaceLithologyFamilyBasaltMafic ? maficVolcanicBlackSandAlbedoRgb
                                                                                      : quartzArkosicSandAlbedoRgb;
    }
    switch (column.layerStack.soilRegime) {
    case surfaceSoilRegimeOchreAridClayLaterite:
        return aridSandstoneOchreAlbedoRgb * 0.78f;
    case surfaceSoilRegimeGlacialRockFlour:
        return glacialMoraineFlourAlbedoRgb;
    case surfaceSoilRegimeWetRiparianSilt:
        return humidAlluvialLoamAlbedoRgb * 0.85f;
    case surfaceSoilRegimeIronDeflationRegolith:
        return deflationIronLagAlbedoRgb;
    default:
        return glm::mix(humidAlluvialLoamAlbedoRgb, organicHumusSoilAlbedoRgb,
                        std::clamp(column.layerStack.soilCoverFraction * 0.55f, 0.0f, 0.75f));
    }
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
