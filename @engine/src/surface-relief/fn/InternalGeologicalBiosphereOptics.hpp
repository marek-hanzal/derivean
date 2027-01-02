#pragma once

#include "branchless-math/fn/BranchlessSelection.hpp"
#include "column-biosphere/fn/EvaluateColumnVegetationTraits.hpp"
#include "math/fn/Smoothstep.hpp"
#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/schema/GeologicalSurfaceOpticsQuery.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer::detail {

struct GeologicalBiosphereOpticsResult {
    double borealCanopySnowMaskFraction = 0.0;
    double organicSoilCoverFraction = 0.0;
    double vegetationCoverFraction = 0.0;
    std::uint8_t vegetationRegime = surfaceVegetationRegimeNone;
};

// Blends continuous pedogenic organic soil darkening and matte terrestrial groundcover optics strictly from committed
// column soil thickness and vegetation carbon density (zero biome enums, zero 3D foliage). Returns the boreal woody
// canopy snow-masking fraction [0, 1] used by cryosphere optics per Betts (2000) / Bonan (2008) alongside authoritative
// un-smeared soil/vegetation layer fractions and groundcover regime for SurfaceMaterialLayerStack.
[[nodiscard]] inline GeologicalBiosphereOpticsResult applyPedogenicSoilAndVegetationGroundcoverOptics(
    const GeologicalSurfaceOpticsQuery& query, double effectiveSlope, double aridity, double evaporiteWeight,
    double coastalBeachWeight, double mineralNoise, const glm::vec3& mineralTintRgb, glm::vec3& surfaceAlbedoInOut,
    double& surfaceRoughnessInOut, double& surfaceGrainScaleInOut, double& exposedBedrockStrataInOut) noexcept {
    GeologicalBiosphereOpticsResult result{};
    const double soilThicknessMeters = std::max(0.0, static_cast<double>(query.process.soilThicknessMeters));
    const double biomassDensity =
        std::max(0.0, static_cast<double>(query.process.vegetationBiomassKilogramsPerSquareMeter));
    if (!(soilThicknessMeters > 1.0e-4) && !(biomassDensity > 1.0e-4)) {
        return result;
    }

    const double thermalGuard =
        1.0 - simulation::math::evaluateSmoothStep(340.0, 420.0, query.surfaceTemperatureKelvin);
    if (!(thermalGuard > 1.0e-4)) {
        return result;
    }

    const double slopeRetention =
        1.0 - simulation::math::evaluateSmoothStep(vegetationCliffSuppressionSlopeLowerGradient,
                                                   vegetationCliffSuppressionSlopeUpperGradient, effectiveSlope);
    const double canyonSuppression =
        1.0 - 0.95 * std::clamp(static_cast<double>(query.landform.canyonWallExposure), 0.0, 1.0);
    const double seaCliffSuppression =
        1.0 - 0.95 * std::clamp(static_cast<double>(query.landform.seaCliffExposureWeight), 0.0, 1.0);
    const double bedrockSuppression = 1.0 - 0.92 * std::clamp(exposedBedrockStrataInOut, 0.0, 1.0);
    const double waterlineRetention =
        query.hasNearbyWetBasin ? simulation::math::evaluateSmoothStep(0.0, 2.5, query.heightAboveWaterlineMeters)
                                : 1.0;
    const double sandAndShoreWeight =
        std::clamp(std::max({coastalBeachWeight, static_cast<double>(query.landform.beachSandWeight),
                             static_cast<double>(query.landform.duneSandWeight),
                             static_cast<double>(query.landform.shorePlatformWeight)}),
                   0.0, 1.0);
    const double sandAndShoreSuppression = 1.0 - simulation::math::evaluateSmoothStep(0.10, 0.75, sandAndShoreWeight);
    const double evaporiteSuppression =
        1.0 - simulation::math::evaluateSmoothStep(0.15, 0.75, std::clamp(evaporiteWeight, 0.0, 1.0));
    const double groundcoverMask =
        std::clamp(slopeRetention * canyonSuppression * seaCliffSuppression * bedrockSuppression *
                       sandAndShoreSuppression * evaporiteSuppression * waterlineRetention * thermalGuard,
                   0.0, 1.0);
    if (!(groundcoverMask > 0.0)) {
        return result;
    }

    const auto mixDouble = [](double first, double second, double weight) noexcept -> double {
        return first + weight * (second - first);
    };
    const simulation::columnBiosphere::ColumnVegetationTraits traits =
        simulation::columnBiosphere::evaluateColumnVegetationTraits(biomassDensity);

    // 1. Pedogenic organic humus loam darkening scaled by soil thickness and organic canopy litter supply.
    if (soilThicknessMeters > 1.0e-4) {
        const double soilDepthWeight = simulation::math::evaluateSmoothStep(0.02, 0.85, soilThicknessMeters);
        const double organicSoilBlend =
            std::clamp(soilDepthWeight * (0.20 + 0.65 * traits.canopyCoverFraction) * groundcoverMask, 0.0, 0.78);
        if (organicSoilBlend > 0.0) {
            surfaceAlbedoInOut = glm::mix(surfaceAlbedoInOut, organicHumusSoilAlbedoRgb * mineralTintRgb,
                                          static_cast<float>(organicSoilBlend));
            surfaceRoughnessInOut = mixDouble(surfaceRoughnessInOut, organicHumusSoilRoughness, organicSoilBlend);
            surfaceGrainScaleInOut = mixDouble(surfaceGrainScaleInOut, organicHumusSoilGrainScale, organicSoilBlend);
            result.organicSoilCoverFraction = organicSoilBlend;
        }
    }

    if (!(biomassDensity > 1.0e-4)) {
        return result;
    }

    // 2. Continuous physical groundcover color: tundra moss/lichen -> humid meadow or sun-cured steppe grass ->
    //    boreal conifer or deep matte temperate/tropical woodland canopy.
    const double subCellReliefAboveMacroMeters =
        std::max(0.0, query.localElevationMeters - query.macroBaseElevationMeters);
    const double localTemperatureKelvin =
        query.surfaceTemperatureKelvin -
        std::max(0.0, query.environmentalLapseRateKelvinPerMeter) * subCellReliefAboveMacroMeters;
    const double drySteppeFactor = simulation::math::evaluateSmoothStep(0.95, 2.10, aridity);
    const glm::vec3 herbaceousAlbedo =
        glm::mix(humidMeadowGrassAlbedoRgb, semiAridSteppeGrassAlbedoRgb, static_cast<float>(drySteppeFactor));
    const double tundraToMeadowBlend = simulation::math::evaluateSmoothStep(0.12, 0.65, biomassDensity);
    const glm::vec3 openGroundcoverAlbedo =
        glm::mix(tundraMossLichenAlbedoRgb, herbaceousAlbedo, static_cast<float>(tundraToMeadowBlend));

    const double borealColdFactor = 1.0 - simulation::math::evaluateSmoothStep(271.0, 282.0, localTemperatureKelvin);
    const glm::vec3 woodlandAlbedo =
        glm::mix(temperateWoodlandCanopyAlbedoRgb, borealConiferCanopyAlbedoRgb, static_cast<float>(borealColdFactor));
    const float noiseModulation = static_cast<float>(1.0 + 0.08 * std::clamp(mineralNoise, -1.0, 1.0));
    const glm::vec3 canopyAlbedo =
        glm::mix(openGroundcoverAlbedo, woodlandAlbedo, static_cast<float>(traits.woodyFraction)) * noiseModulation;

    const double biomassVisibility = simulation::math::evaluateSmoothStep(0.02, 0.15, biomassDensity);
    const double vegetationCoverWeight =
        std::clamp(traits.canopyCoverFraction * biomassVisibility * groundcoverMask, 0.0, 0.92);
    if (vegetationCoverWeight > 0.0) {
        surfaceAlbedoInOut = glm::mix(surfaceAlbedoInOut, canopyAlbedo, static_cast<float>(vegetationCoverWeight));
        surfaceRoughnessInOut = mixDouble(surfaceRoughnessInOut, vegetationGroundcoverRoughness, vegetationCoverWeight);
        surfaceGrainScaleInOut =
            mixDouble(surfaceGrainScaleInOut, vegetationGroundcoverGrainScale, vegetationCoverWeight);
        exposedBedrockStrataInOut *= (1.0 - 0.55 * vegetationCoverWeight);
        result.vegetationCoverFraction = vegetationCoverWeight;
        const std::uint8_t woodyRegime =
            branchlessMath::selectBranchlessUint8(borealColdFactor >= 0.50, surfaceVegetationRegimeBorealConiferFloor,
                                                  surfaceVegetationRegimeTemperateWoodlandFloor);
        const std::uint8_t herbaceousRegime = branchlessMath::selectBranchlessUint8(
            drySteppeFactor >= 0.50, surfaceVegetationRegimeDrySteppeGrass, surfaceVegetationRegimeHumidMeadowGrass);
        const std::uint8_t openRegime = branchlessMath::selectBranchlessUint8(
            tundraToMeadowBlend < 0.50, surfaceVegetationRegimeTundraMossLichen, herbaceousRegime);
        const std::uint8_t activeRegime =
            branchlessMath::selectBranchlessUint8(traits.woodyFraction >= 0.50, woodyRegime, openRegime);
        result.vegetationRegime =
            branchlessMath::selectBranchlessUint8(vegetationCoverWeight >= 0.02, activeRegime, result.vegetationRegime);
    }

    result.borealCanopySnowMaskFraction =
        std::clamp(traits.woodyFraction * traits.canopyCoverFraction * groundcoverMask, 0.0, 1.0);
    return result;
}

} // namespace derivean::engine::surfaceExplorer::detail
