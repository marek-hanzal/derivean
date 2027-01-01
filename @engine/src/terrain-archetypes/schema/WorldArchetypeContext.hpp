#pragma once

#include "surface-relief/schema/SurfaceOpticalProperties.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes {

// World layer (Layer 1): read-only snapshot of authoritative simulation column state plus live DayTime surficial
// state for a single coordinate or planetary column.
struct WorldArchetypeContext {
    core::Vector3Double unitDirection{0.0, 1.0, 0.0};
    core::Vector3Double worldPositionMeters{0.0, 6'371'000.0, 0.0};
    double planetRadiusMeters = 6'371'000.0;
    double elevationMeters = 0.0;
    double seaLevelReferenceMeters = 0.0;
    double solidSeabedElevationMeters = 0.0;
    double surfaceTemperatureKelvin = 288.15;
    double surfaceLiquidFraction = 0.0;
    double waterDepthMeters = 0.0;
    double waterSurfaceReferenceElevationMeters = 0.0;
    double surfaceIceFraction = 0.0;
    double seaIceFreeboardDeltaMeters = 0.0;
    float seaIceBlendWeight = 0.0f;
    float oceanSignificantWaveHeightMeters = 0.0f;
    float oceanPeakWavePeriodSeconds = 0.0f;
    core::Vector3Double oceanDominantWaveDirectionUnit{0.0, 0.0, 0.0};
    bool hasWater = false;
    bool hasNearbyWaterSurface = false;
    double snowMassKilogramsPerSquareMeter = 0.0;
    double soilThicknessMeters = 0.0;
    double poreMoistureFraction = 0.0;
    double lithosphereThicknessMeters = 0.0;
    double crustalTotalThicknessMeters = 0.0;
    double basaltFraction = 0.0;
    double felsicFraction = 0.0;
    double carbonateFraction = 0.0;
    double biogenicCarbonateFraction = 0.0;
    double surfaceIronFraction = 0.0;
    double brittleDamage = 0.0;
    double strainRatePerSecond = 0.0;
    double localSlopeGradient = 0.0;
    double coarseSiliciclasticThicknessMeters = 0.0;
    double fineSiliciclasticThicknessMeters = 0.0;
    double carbonateThicknessMeters = 0.0;
    double evaporiteThicknessMeters = 0.0;
    double sedimentLithificationFraction = 0.0;
    double glacialErosionDepthMeters = 0.0;
    double vegetationCarbonKilogramsPerSquareMeter = 0.0;
    double extrusiveEdificeThicknessMeters = 0.0;
    double signedConvergencePerSecond = 0.0;
    double budykoAridityIndex = 1.0;
    double runoffDischargeCubicMetersPerSecond = 0.0;
    core::Vector3Double tectonicStrikeWorldUnit{1.0, 0.0, 0.0};
    double lithosphereFabricStrength = 0.0;
    core::Vector3Double prevailingWindWorldVectorMetersPerSecond{0.0, 0.0, 0.0};
    bool hasGeologicalStackRecipeOverride = false;
    const GeologicalStackRecipe* geologicalStackRecipeOverride = nullptr;
    double livePrecipitationRateMetersPerSecond = 0.0;
    double liveDepositedThicknessMeters = 0.0;
    double liveThermalFluxWattsPerSquareMeter = 0.0;
    double liveFlowVelocityMetersPerSecond = 0.0;
    bool hasLiveDepositedMaterialOverride = false;
    glm::vec3 liveDepositedLinearAlbedoRgb{0.0f, 0.0f, 0.0f};
    float liveDepositedRoughness = 0.85f;
    bool hasExplicitSurfaceOpticalOverride = false;
    glm::vec3 explicitSurfaceLinearAlbedoRgb{0.0f, 0.0f, 0.0f};
    surfaceExplorer::SurfaceOpticalProperties explicitSurfaceOpticalProperties{};
    float liveWaveExposureFraction = 1.0f;
    float liveBreakingFoamFraction = 0.0f;
    std::uint64_t planetSeed = 0U;
    std::uint64_t sourceRevision = 0U;
    std::uint32_t columnIndex = 0U;

    [[nodiscard]] bool operator==(const WorldArchetypeContext& other) const noexcept {
        const bool recipesEqual =
            (geologicalStackRecipeOverride == other.geologicalStackRecipeOverride) ||
            (geologicalStackRecipeOverride != nullptr && other.geologicalStackRecipeOverride != nullptr &&
             *geologicalStackRecipeOverride == *other.geologicalStackRecipeOverride);
        return unitDirection == other.unitDirection && worldPositionMeters == other.worldPositionMeters &&
               planetRadiusMeters == other.planetRadiusMeters && elevationMeters == other.elevationMeters &&
               seaLevelReferenceMeters == other.seaLevelReferenceMeters &&
               solidSeabedElevationMeters == other.solidSeabedElevationMeters &&
               surfaceTemperatureKelvin == other.surfaceTemperatureKelvin &&
               surfaceLiquidFraction == other.surfaceLiquidFraction && waterDepthMeters == other.waterDepthMeters &&
               waterSurfaceReferenceElevationMeters == other.waterSurfaceReferenceElevationMeters &&
               surfaceIceFraction == other.surfaceIceFraction &&
               seaIceFreeboardDeltaMeters == other.seaIceFreeboardDeltaMeters &&
               seaIceBlendWeight == other.seaIceBlendWeight &&
               oceanSignificantWaveHeightMeters == other.oceanSignificantWaveHeightMeters &&
               oceanPeakWavePeriodSeconds == other.oceanPeakWavePeriodSeconds &&
               oceanDominantWaveDirectionUnit == other.oceanDominantWaveDirectionUnit && hasWater == other.hasWater &&
               hasNearbyWaterSurface == other.hasNearbyWaterSurface &&
               snowMassKilogramsPerSquareMeter == other.snowMassKilogramsPerSquareMeter &&
               soilThicknessMeters == other.soilThicknessMeters && poreMoistureFraction == other.poreMoistureFraction &&
               lithosphereThicknessMeters == other.lithosphereThicknessMeters &&
               crustalTotalThicknessMeters == other.crustalTotalThicknessMeters &&
               basaltFraction == other.basaltFraction && felsicFraction == other.felsicFraction &&
               carbonateFraction == other.carbonateFraction &&
               biogenicCarbonateFraction == other.biogenicCarbonateFraction &&
               surfaceIronFraction == other.surfaceIronFraction && brittleDamage == other.brittleDamage &&
               strainRatePerSecond == other.strainRatePerSecond && localSlopeGradient == other.localSlopeGradient &&
               coarseSiliciclasticThicknessMeters == other.coarseSiliciclasticThicknessMeters &&
               fineSiliciclasticThicknessMeters == other.fineSiliciclasticThicknessMeters &&
               carbonateThicknessMeters == other.carbonateThicknessMeters &&
               evaporiteThicknessMeters == other.evaporiteThicknessMeters &&
               sedimentLithificationFraction == other.sedimentLithificationFraction &&
               glacialErosionDepthMeters == other.glacialErosionDepthMeters &&
               vegetationCarbonKilogramsPerSquareMeter == other.vegetationCarbonKilogramsPerSquareMeter &&
               extrusiveEdificeThicknessMeters == other.extrusiveEdificeThicknessMeters &&
               signedConvergencePerSecond == other.signedConvergencePerSecond &&
               budykoAridityIndex == other.budykoAridityIndex &&
               runoffDischargeCubicMetersPerSecond == other.runoffDischargeCubicMetersPerSecond &&
               tectonicStrikeWorldUnit == other.tectonicStrikeWorldUnit &&
               lithosphereFabricStrength == other.lithosphereFabricStrength &&
               prevailingWindWorldVectorMetersPerSecond == other.prevailingWindWorldVectorMetersPerSecond &&
               hasGeologicalStackRecipeOverride == other.hasGeologicalStackRecipeOverride && recipesEqual &&
               livePrecipitationRateMetersPerSecond == other.livePrecipitationRateMetersPerSecond &&
               liveDepositedThicknessMeters == other.liveDepositedThicknessMeters &&
               liveThermalFluxWattsPerSquareMeter == other.liveThermalFluxWattsPerSquareMeter &&
               liveFlowVelocityMetersPerSecond == other.liveFlowVelocityMetersPerSecond &&
               hasLiveDepositedMaterialOverride == other.hasLiveDepositedMaterialOverride &&
               liveDepositedLinearAlbedoRgb == other.liveDepositedLinearAlbedoRgb &&
               liveDepositedRoughness == other.liveDepositedRoughness &&
               hasExplicitSurfaceOpticalOverride == other.hasExplicitSurfaceOpticalOverride &&
               explicitSurfaceLinearAlbedoRgb == other.explicitSurfaceLinearAlbedoRgb &&
               explicitSurfaceOpticalProperties == other.explicitSurfaceOpticalProperties &&
               liveWaveExposureFraction == other.liveWaveExposureFraction &&
               liveBreakingFoamFraction == other.liveBreakingFoamFraction && planetSeed == other.planetSeed &&
               sourceRevision == other.sourceRevision && columnIndex == other.columnIndex;
    }
};

} // namespace derivean::engine::terrainArchetypes
