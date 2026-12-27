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

[[nodiscard]] inline glm::vec3 computeStratifiedBedrockAlbedoRgb(const VolumetricTerrainColumnContext& column,
                                                                 std::uint8_t bedrockMatterClass, double bedResistance,
                                                                 double stratigraphicBandPhase,
                                                                 double fractureCarveWeight,
                                                                 double horizontalSlope) noexcept {
    using namespace surfaceExplorer;
    const bool isSubmergedSeabed = column.hasWater && !column.consolidatedSeaIce;
    glm::vec3 substrate = isSubmergedSeabed ? column.matteAlbedoRgb : column.layerStack.mineralSubstrateAlbedoRgb;
    if (glm::dot(substrate, substrate) < 1.0e-6f) {
        substrate = column.matteAlbedoRgb;
    }
    const float solidSeabedVisibility =
        isSubmergedSeabed
            ? static_cast<float>(1.0 - simulation::math::evaluateSmoothStep(
                                           volumetricAbyssalSeabedBlendStartDepthMeters,
                                           volumetricOpaqueSeabedMaximumDepthMeters, column.waterDepthMeters))
            : 1.0f;
    // Exposed cross-bed iron-oxide & resistance color bands emerge on slopes/cliffs where erosion cuts across strata;
    // gentle flats and deep submerged seabeds stay faithful to authoritative substrate/abyssal albedo for 0-seam
    // handoff.
    const double slopeCrossSection =
        simulation::math::evaluateSmoothStep(0.18, 0.50, horizontalSlope) * static_cast<double>(solidSeabedVisibility);
    const double oxygenation =
        simulation::math::evaluateSmoothStep(redbedOxygenationLowerPascals, redbedOxygenationUpperPascals,
                                             static_cast<double>(column.processPoint.oxygenPartialPressurePascals));
    const glm::vec3 ironBandAnchor =
        glm::mix(volumetricIronReducedSiltBandAlbedoRgb, volumetricIronOxideHematiteBandAlbedoRgb,
                 static_cast<float>(oxygenation));
    const float ironBandStrength = static_cast<float>(
        slopeCrossSection * std::clamp(0.14 + 0.48 * column.stratigraphyContext.sedimentaryStratigraphyWeight +
                                           0.30 * static_cast<double>(column.processPoint.surfaceIronMassFraction),
                                       0.0, 0.72));
    const float bandWave = static_cast<float>(stratigraphicBandPhase);
    const float resistanceShade =
        1.0f + static_cast<float>(slopeCrossSection) * (-0.20f + 0.36f * static_cast<float>(bedResistance));
    glm::vec3 bandedAlbedo =
        glm::mix(substrate * resistanceShade, ironBandAnchor, ironBandStrength * std::abs(2.0f * bandWave - 1.0f));
    if (bedrockMatterClass == volumetricMatterShaleFine && slopeCrossSection > 0.05) {
        bandedAlbedo = glm::mix(bandedAlbedo, humidDarkShaleAlbedoRgb, static_cast<float>(0.32 * slopeCrossSection));
    } else if (bedrockMatterClass == volumetricMatterCarbonateLimestone && slopeCrossSection > 0.05) {
        bandedAlbedo =
            glm::mix(bandedAlbedo, weatheredKarstLimestoneAlbedoRgb, static_cast<float>(0.26 * slopeCrossSection));
    }
    const float cleftDarkening =
        1.0f - 0.34f * solidSeabedVisibility * static_cast<float>(std::clamp(fractureCarveWeight, 0.0, 1.0));
    const glm::vec3 minimumAlbedoRgb = isSubmergedSeabed ? glm::vec3{0.0015f} : glm::vec3{0.02f};
    return glm::clamp(bandedAlbedo * cleftDarkening, minimumAlbedoRgb, glm::vec3{0.92f});
}

[[nodiscard]] inline glm::vec3 resolveSoilMantleAlbedoRgb(const VolumetricTerrainColumnContext& column,
                                                          std::uint8_t soilMatterClass,
                                                          double macroVariation) noexcept {
    using namespace surfaceExplorer;
    if (soilMatterClass == volumetricMatterOrganicTurfMoss) {
        switch (column.layerStack.vegetationRegime) {
        case surfaceVegetationRegimeTundraMossLichen:
            return glm::vec3{0.112f, 0.115f, 0.076f};
        case surfaceVegetationRegimeDrySteppeGrass:
            return glm::vec3{0.158f, 0.132f, 0.068f};
        case surfaceVegetationRegimeBorealConiferFloor:
            return glm::vec3{0.036f, 0.052f, 0.032f};
        case surfaceVegetationRegimeTemperateWoodlandFloor:
            return glm::vec3{0.042f, 0.064f, 0.028f};
        default: {
            const float warmMeadowShift = std::clamp(0.5f + 0.5f * static_cast<float>(macroVariation), 0.0f, 1.0f);
            return glm::mix(glm::vec3{0.056f, 0.084f, 0.032f}, glm::vec3{0.105f, 0.098f, 0.046f},
                            warmMeadowShift * 0.55f);
        }
        }
    }
    if (soilMatterClass == volumetricMatterSandAeolian) {
        return column.layerStack.lithologyFamily == surfaceLithologyFamilyBasaltMafic ? maficVolcanicBlackSandAlbedoRgb
                                                                                      : quartzArkosicSandAlbedoRgb;
    }
    switch (column.layerStack.soilRegime) {
    case surfaceSoilRegimeOchreAridClayLaterite:
        return glm::vec3{0.270f, 0.165f, 0.100f};
    case surfaceSoilRegimeGlacialRockFlour:
        return glacialMoraineFlourAlbedoRgb;
    case surfaceSoilRegimeAeolianBeachSand:
        return quartzArkosicSandAlbedoRgb;
    case surfaceSoilRegimeWetRiparianSilt:
        return glm::vec3{0.110f, 0.092f, 0.072f};
    case surfaceSoilRegimeIronDeflationRegolith:
        return deflationIronLagAlbedoRgb;
    case surfaceSoilRegimeDarkHumusLoam: {
        const glm::vec3 substrate = glm::max(column.layerStack.mineralSubstrateAlbedoRgb, glm::vec3{0.03f});
        const float humicPresence = static_cast<float>(simulation::math::evaluateSmoothStep(
            0.08, 0.55, static_cast<double>(column.layerStack.vegetationCoverFraction)));
        return glm::mix(substrate * 0.72f, organicHumusSoilAlbedoRgb, humicPresence);
    }
    default:
        return glm::mix(humidAlluvialLoamAlbedoRgb, organicHumusSoilAlbedoRgb,
                        std::clamp(column.layerStack.soilCoverFraction * 0.55f, 0.0f, 0.75f));
    }
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
