#pragma once

#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/constant/GeologicalVolumeStackConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalDomainWarp3D.hpp"
#include "terrain-archetypes/fn/InternalGeologicalRecipeConstants.hpp"
#include "terrain-archetypes/fn/InternalSurficialMantleLayers3D.hpp"
#include "terrain-archetypes/schema/GeologicalFieldSample.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>

namespace derivean::engine::terrainArchetypes::detail {

// Pass 5b helper: 3D root-bound soil/humus mantle cap with organic forest-floor mottling and stratified O->A->B bank
// exposure (Roering et al. 1999; Schaetzl et al. 1989; Bonan 2008; docs/credits.md).
inline void depositSoilAndTurfMantleLayer3D(const core::Vector3Double& worldPositionMeters, double localMacroSlope,
                                            double localTemperatureKelvin, double fluidExclusion,
                                            const PreparedGeologicalColumnStack& preparedColumn,
                                            const PreparedGeologicalRecipeConstants& constants,
                                            GeologicalFieldSample& sampleInOut, bool computeOptics,
                                            GeologicalDomainWarpLatticeCache* latticeCache = nullptr) noexcept {
    const double soilThicknessMeters = static_cast<double>(preparedColumn.soilThicknessMeters);
    const double retentionFactor =
        sanitizeClampedUnitDouble(static_cast<double>(preparedColumn.localSoilMantleRetentionFactor)) * fluidExclusion;
    if (!(constants.soilRecipeCapMeters > 1.0e-4) || !(retentionFactor > 1.0e-4) || !(soilThicknessMeters > 0.01) ||
        localTemperatureKelvin < geologicalStackSoilThermalLowerKelvin ||
        localTemperatureKelvin > geologicalStackSoilThermalUpperKelvin) {
        return;
    }
    const double stratificationContrast = constants.soilStratificationContrast;
    const double soilSlopeRetention = stratificationContrast > 0.01
                                          ? (1.0 - evaluateHermiteSmoothStep(1.25, 3.20, localMacroSlope))
                                          : (1.0 - evaluateHermiteSmoothStep(0.28, 0.98, localMacroSlope));
    const double poreMoisture = sanitizeClampedUnitDouble(static_cast<double>(preparedColumn.poreMoistureFraction));
    const double vegetationCover = static_cast<double>(preparedColumn.vegetationCoverFactor);
    const double soilMoistureSupply = evaluateHermiteSmoothStep(0.01, 0.24, soilThicknessMeters) *
                                      (0.55 + 0.45 * std::max(poreMoisture, vegetationCover));
    const double baseSoilThicknessMeters = std::min(constants.soilRecipeCapMeters, soilThicknessMeters) *
                                           soilSlopeRetention * soilMoistureSupply * retentionFactor;
    const double lipMarginGate = evaluateHermiteSmoothStep(0.22, 0.55, localMacroSlope) *
                                 (1.0 - evaluateHermiteSmoothStep(0.95, 1.85, localMacroSlope));
    const double lipVerticalWindow =
        1.0 - evaluateHermiteSmoothStep(0.05, std::max(0.35, baseSoilThicknessMeters + 0.25),
                                        std::abs(sampleInOut.signedDistanceMeters));
    const double turfLipOverhangMeters = constants.soilLipOverhangMeters * lipMarginGate * lipVerticalWindow *
                                         retentionFactor * std::max(vegetationCover, 0.50 * poreMoisture) *
                                         constants.threeDimensionalLodGate;
    const float floraWeight = static_cast<float>(
        std::clamp(vegetationCover * evaluateHermiteSmoothStep(271.8, 274.8, localTemperatureKelvin), 0.0, 1.0));
    glm::vec3 soilAlbedoRgb =
        glm::mix(surfaceExplorer::organicHumusSoilAlbedoRgb, surfaceExplorer::humidMeadowGrassAlbedoRgb, floraWeight);
    float soilRoughness = std::lerp(surfaceExplorer::organicHumusSoilRoughness,
                                    surfaceExplorer::vegetationGroundcoverRoughness, floraWeight);
    std::uint8_t soilMatterClass = floraWeight > 0.35f ? surfaceVolumetricTerrain::volumetricMatterOrganicTurfMoss
                                                       : surfaceVolumetricTerrain::volumetricMatterSoilClayLoam;

    if (computeOptics && stratificationContrast > 0.01) {
        const double mesoNoise = 0.5 + 0.5 * evaluateSmoothLatticeNoiseSignedCached(
                                                 worldPositionMeters, 14.0, preparedColumn.planetSeed ^ 0x534F494C31ULL,
                                                 latticeCache != nullptr ? &latticeCache->soilMesoCache : nullptr);
        const double fineNoise = 0.5 + 0.5 * evaluateSmoothLatticeNoiseSignedCached(
                                                 worldPositionMeters, 4.5, preparedColumn.planetSeed ^ 0x534F494C32ULL,
                                                 latticeCache != nullptr ? &latticeCache->soilFineCache : nullptr);
        const glm::vec3 espressoHumusRgb = surfaceExplorer::organicHumusSoilAlbedoRgb * 0.72f;
        const glm::vec3 emeraldBryophyteRgb = glm::mix(
            glm::vec3{0.054f, 0.132f, 0.042f}, glm::vec3{0.118f, 0.174f, 0.052f}, static_cast<float>(fineNoise));
        const double litterPocketWeight = evaluateHermiteSmoothStep(0.32, 0.76, 0.60 * mesoNoise + 0.40 * fineNoise);
        const glm::vec3 mottledCanopyFloorRgb =
            glm::mix(emeraldBryophyteRgb, espressoHumusRgb, static_cast<float>(0.52 * litterPocketWeight));
        const double cutBankSubsoilWeight =
            evaluateHermiteSmoothStep(0.45, 1.15, localMacroSlope) * stratificationContrast;
        const double deepRegolithWeight =
            evaluateHermiteSmoothStep(0.95, 1.85, localMacroSlope) * stratificationContrast;
        constexpr glm::vec3 illuvialSubsoilOchreRgb{0.215f, 0.130f, 0.070f};
        constexpr glm::vec3 weatheredUmberRegolithRgb{0.140f, 0.114f, 0.088f};
        soilAlbedoRgb =
            glm::mix(soilAlbedoRgb, mottledCanopyFloorRgb, static_cast<float>(stratificationContrast * floraWeight));
        soilAlbedoRgb =
            glm::mix(soilAlbedoRgb, illuvialSubsoilOchreRgb, static_cast<float>(0.80 * cutBankSubsoilWeight));
        soilAlbedoRgb =
            glm::mix(soilAlbedoRgb, weatheredUmberRegolithRgb, static_cast<float>(0.55 * deepRegolithWeight));
        soilRoughness = std::lerp(soilRoughness, 0.88f, static_cast<float>(cutBankSubsoilWeight));
        if (cutBankSubsoilWeight > 0.45) {
            soilMatterClass = surfaceVolumetricTerrain::volumetricMatterSoilClayLoam;
        }
    }

    (void)applySurfaceMantleCapLayer(baseSoilThicknessMeters + turfLipOverhangMeters, 0.18, 2.5,
                                     surficialDepositKindSoilMantle, soilMatterClass, soilAlbedoRgb, soilRoughness,
                                     sampleInOut, computeOptics);
}

} // namespace derivean::engine::terrainArchetypes::detail
