#include "surface-relief/fn/EvaluateGeologicalSurfaceOptics.hpp"

#include "branchless-math/fn/BranchlessSelection.hpp"
#include "math/fn/Smoothstep.hpp"
#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/fn/InternalGeologicalBiosphereOptics.hpp"
#include "surface-relief/fn/InternalGeologicalCryosphereOptics.hpp"
#include "surface-relief/fn/InternalGeologicalLandformOptics.hpp"
#include "surface-relief/fn/InternalGeologicalLayerStack.hpp"
#include "surface-relief/fn/InternalGeologicalLithologyOptics.hpp"
#include "surface-relief/fn/InternalGeologicalMantleOptics.hpp"
#include "surface-relief/fn/InternalGeologicalMineralNoise.hpp"
#include "surface-relief/fn/SurfaceAccessibleMeltFraction.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>

namespace derivean::engine::surfaceExplorer {

GeologicalSurfaceOpticsSample evaluateGeologicalSurfaceOptics(const GeologicalSurfaceOpticsQuery& query) noexcept {
    GeologicalSurfaceOpticsSample output{};
    if (!std::isfinite(query.surfaceTemperatureKelvin) || !std::isfinite(query.lithosphereThicknessMeters) ||
        !std::isfinite(query.liquidMassFraction)) {
        return output;
    }
    const double effectiveLiquidFraction = evaluateEffectiveSurfaceLiquidFraction(
        query.surfaceTemperatureKelvin, query.lithosphereThicknessMeters, query.liquidMassFraction);
    if (query.surfaceTemperatureKelvin > geologicalOpticsHotGuardUpperKelvin ||
        effectiveLiquidFraction > geologicalOpticsLiquidGuardUpperFraction) {
        return output;
    }

    const double temperatureFade =
        1.0 - simulation::math::evaluateSmoothStep(geologicalOpticsHotGuardLowerKelvin,
                                                   geologicalOpticsHotGuardUpperKelvin, query.surfaceTemperatureKelvin);
    const double meltFade =
        1.0 - simulation::math::evaluateSmoothStep(geologicalOpticsLiquidGuardLowerFraction,
                                                   geologicalOpticsLiquidGuardUpperFraction, effectiveLiquidFraction);
    const double solidGeologyWeight = std::clamp(temperatureFade * meltFade, 0.0, 1.0);
    if (!(solidGeologyWeight > 1.0e-5)) {
        return output;
    }

    const SurfaceProcessPointSample& process = query.process;
    const bool useSlopeOverride = (query.localSlopeMagnitudeOverride >= 0.0) &
                                  branchlessMath::isFiniteDoubleBranchless(query.localSlopeMagnitudeOverride);
    const double effectiveSlope = branchlessMath::selectBranchlessDouble(
        useSlopeOverride, branchlessMath::maximumBranchlessDouble(0.0, query.localSlopeMagnitudeOverride),
        branchlessMath::maximumBranchlessDouble(0.0, static_cast<double>(process.macroSlopeMagnitude)));
    const double felsicFraction =
        branchlessMath::clampBranchlessDouble(static_cast<double>(process.felsicSilicateFraction), 0.0, 1.0);
    const double felsicOpticalWeight = std::pow(felsicFraction, 1.35);
    const double felsicSedimentFraction = simulation::math::evaluateSmoothStep(0.15, 0.70, felsicFraction);
    const double ironFraction =
        branchlessMath::clampBranchlessDouble(static_cast<double>(process.surfaceIronMassFraction), 0.0, 1.0);
    const detail::BandLimitedMineralNoiseSample mineralNoiseSample = detail::evaluateBandLimitedMineralNoise(query);

    const double precipitation = branchlessMath::selectBranchlessDouble(
        query.hasSurfaceHydrosphere,
        branchlessMath::maximumBranchlessDouble(0.0, static_cast<double>(process.grossPrecipitationMetersPerSecond)),
        0.0);
    const bool hasActiveRainfall = precipitation > 1.0e-12;
    const double aridity = branchlessMath::selectBranchlessDouble(
        hasActiveRainfall,
        branchlessMath::clampBranchlessDouble(static_cast<double>(process.budykoAridityIndex), 0.0, 100.0), 100.0);
    const double precipitationSupply = simulation::math::evaluateSmoothStep(
        snowPrecipitationSupplyLowerMetersPerSecond, snowPrecipitationSupplyUpperMetersPerSecond, precipitation);
    const double humidFactor = branchlessMath::selectBranchlessDouble(
        hasActiveRainfall, (1.0 - simulation::math::evaluateSmoothStep(0.7, 2.5, aridity)) * precipitationSupply, 0.0);
    const double aridFactor = branchlessMath::selectBranchlessDouble(
        query.hasAtmosphere, simulation::math::evaluateSmoothStep(1.2, 4.0, aridity), 0.0);
    const double runoffDischarge = branchlessMath::selectBranchlessDouble(
        query.hasSurfaceHydrosphere,
        branchlessMath::maximumBranchlessDouble(0.0, static_cast<double>(process.runoffDischargeCubicMetersPerSecond)),
        0.0);
    const double runoffNormalized = branchlessMath::clampBranchlessDouble(
        std::log1p(runoffDischarge / riparianReferenceRunoffDischargeCubicMetersPerSecond) / std::log1p(200.0), 0.0,
        1.0);
    const double sandPotential = branchlessMath::selectBranchlessDouble(
        query.hasAtmosphere,
        branchlessMath::clampBranchlessDouble(static_cast<double>(process.sandAccumulationPotential), 0.0, 1.0), 0.0);
    const double deflationPotential = branchlessMath::selectBranchlessDouble(
        query.hasAtmosphere,
        branchlessMath::clampBranchlessDouble(static_cast<double>(process.deflationLagPotential), 0.0, 1.0), 0.0);

    const double flatness = 1.0 - simulation::math::evaluateSmoothStep(0.12, 0.42, effectiveSlope);
    const double slopeExposure = simulation::math::evaluateSmoothStep(
        bedrockExposureSlopeLowerGradient, bedrockExposureSlopeUpperGradient, effectiveSlope);
    const double tectonicStrainSignal = simulation::math::evaluateSmoothStep(
        0.15, 1.20,
        std::abs(static_cast<double>(process.signedConvergencePerSecond)) / tectonicConvergenceExposureScalePerSecond);
    const double damageSignal = std::max(std::clamp(static_cast<double>(process.brittleDamage), 0.0, 1.0),
                                         std::clamp(static_cast<double>(process.maximumIncidentEdgeDamage), 0.0, 1.0));
    const double tectonicExposure = std::clamp(0.45 * damageSignal + 0.35 * tectonicStrainSignal, 0.0, 0.75);
    const double rawBedrockExposure = std::clamp(
        std::max(slopeExposure, 0.55 * slopeExposure + 0.45 * std::max(tectonicExposure, 0.40 * deflationPotential)),
        0.0, 1.0);
    const double evaporiteThicknessMeters = std::max(0.0, static_cast<double>(process.evaporiteThicknessMeters));
    const double thicknessEvaporiteWeight = simulation::math::evaluateSmoothStep(0.2, 4.0, evaporiteThicknessMeters);
    const double burialSuppression = flatness * std::clamp(0.85 * sandPotential + 0.90 * thicknessEvaporiteWeight +
                                                               0.45 * humidFactor * runoffNormalized,
                                                           0.0, 0.92);
    const double landformBedrockBoost = std::clamp(static_cast<double>(query.landform.exposedBedrockBoost), 0.0, 1.0);
    const double landformYardangScour = std::clamp(static_cast<double>(query.landform.yardangScourWeight), 0.0, 1.0);
    const double landformShorePlatform = std::clamp(static_cast<double>(query.landform.shorePlatformWeight), 0.0, 1.0);
    double exposedBedrockStrata =
        std::clamp(std::max({rawBedrockExposure * (1.0 - burialSuppression), landformBedrockBoost,
                             0.85 * landformShorePlatform, 0.80 * landformYardangScour}),
                   0.0, 1.0);

    const detail::GeologicalLithologyBedrockAndSand lithology = detail::evaluateGeologicalLithologyBedrockAndSand(
        query, mineralNoiseSample, felsicOpticalWeight, felsicSedimentFraction, ironFraction, humidFactor, aridFactor,
        exposedBedrockStrata);
    if (query.isSubmerged) {
        return detail::evaluateSubmergedGeologicalOptics(
            query, effectiveSlope, solidGeologyWeight, lithology.baseBedrockAlbedo, lithology.baseBedrockRoughness,
            lithology.baseBedrockGrainScale, lithology.waveSortedSandAlbedo, lithology.waveSortedSandRoughness,
            lithology.waveSortedSandGrainScale, lithology.dominantLithologyFamily);
    }

    detail::SubaerialMantleOpticsEvaluation mantle = detail::evaluateSubaerialMantleAndBeachOptics(
        query, lithology, mineralNoiseSample, effectiveSlope, flatness, felsicOpticalWeight, felsicSedimentFraction,
        ironFraction, humidFactor, aridFactor, runoffNormalized, sandPotential, deflationPotential,
        thicknessEvaporiteWeight, landformShorePlatform, exposedBedrockStrata);

    const detail::MultiscaleLandformSubaerialWeights landformWeights = detail::applyMultiscaleLandformSubaerialOptics(
        query, lithology.baseBedrockAlbedo, lithology.cliffBedrockAlbedo, lithology.baseBedrockGrainScale,
        lithology.waveSortedSandAlbedo, lithology.waveSortedSandRoughness, mantle.humidLoamTarget, mantle.surfaceAlbedo,
        mantle.pureMineralSurfaceAlbedo, mantle.surfaceRoughness, mantle.surfaceGrainScale, exposedBedrockStrata);
    const double preBiosphereExposedBedrockStrata = exposedBedrockStrata;
    const detail::GeologicalBiosphereOpticsResult biosphere = detail::applyPedogenicSoilAndVegetationGroundcoverOptics(
        query, effectiveSlope, aridity, mantle.evaporiteWeight, mantle.coastalBeachWeight,
        mineralNoiseSample.mineralNoise, lithology.mineralTintRgb, mantle.surfaceAlbedo, mantle.surfaceRoughness,
        mantle.surfaceGrainScale, exposedBedrockStrata);

    double surfaceWetness = 0.0, snowIceCover = 0.0, glacialBlueIceFraction = 0.0;
    detail::applyRiparianAndTerrestrialCryosphereOptics(
        query, effectiveSlope, flatness, humidFactor, runoffNormalized, precipitationSupply, mantle.evaporiteWeight,
        hasActiveRainfall, mineralNoiseSample.snowPatchNoise, mineralNoiseSample.snowPatchVisibility,
        mantle.surfaceAlbedo, mantle.surfaceRoughness, mantle.surfaceGrainScale, exposedBedrockStrata, surfaceWetness,
        snowIceCover, glacialBlueIceFraction, biosphere.borealCanopySnowMaskFraction);

    output.matteAlbedoRgb = glm::clamp(mantle.surfaceAlbedo, glm::vec3{0.015f}, glm::vec3{0.95f});
    output.opticalProperties = sanitizeSurfaceOpticalProperties(
        SurfaceOpticalProperties{
            .roughness = static_cast<float>(mantle.surfaceRoughness),
            .wetness = static_cast<float>(surfaceWetness),
            .exposedBedrockStrata = static_cast<float>(exposedBedrockStrata),
            .snowIceCover = static_cast<float>(snowIceCover),
            .mineralGrainScale = static_cast<float>(mantle.surfaceGrainScale),
        },
        static_cast<float>(query.surfaceTemperatureKelvin));
    output.layerStack = detail::buildSubaerialSurfaceMaterialLayerStack(detail::SubaerialSurfaceLayerWeights{
        .mineralSubstrateAlbedoRgb = mantle.pureMineralSurfaceAlbedo,
        .exposedBedrockStrata = preBiosphereExposedBedrockStrata,
        .flatness = flatness,
        .evaporiteWeight = mantle.evaporiteWeight,
        .aridOchreWeight = mantle.aridOchreWeight,
        .humidClayWeight = mantle.humidClayWeight,
        .moraineWeight = mantle.moraineWeight,
        .aeolianSandWeight = mantle.aeolianSandWeight,
        .deflationLagWeight = mantle.deflationLagWeight,
        .coastalBeachWeight = mantle.coastalBeachWeight,
        .talusWeight = landformWeights.talusWeight,
        .brecciaWeight = landformWeights.brecciaWeight,
        .alluvialWeight = landformWeights.alluvialWeight,
        .sandOverlayWeight = landformWeights.sandOverlayWeight,
        .seaCliffWeight = landformWeights.seaCliffWeight,
        .shorePlatformWeight = landformWeights.shorePlatformWeight,
        .organicSoilCoverFraction = biosphere.organicSoilCoverFraction,
        .vegetationCoverFraction = biosphere.vegetationCoverFraction,
        .surfaceWetness = surfaceWetness,
        .snowIceCover = snowIceCover,
        .glacialBlueIceFraction = glacialBlueIceFraction,
        .lithologyFamily = branchlessMath::selectBranchlessUint8(
            mantle.evaporiteWeight >= 0.35, surfaceLithologyFamilyEvaporite, lithology.dominantLithologyFamily),
        .vegetationRegime = biosphere.vegetationRegime,
    });
    output.blendWeight = static_cast<float>(solidGeologyWeight);
    output.applied = true;
    return output;
}

} // namespace derivean::engine::surfaceExplorer
